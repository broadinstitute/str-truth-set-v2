"""Generate per-tool repeat catalogs from a filter_vcf_to_tandem_repeats genotype output.

This is a str-truth-set-v2 port of
str-truth-set/tool_comparison/scripts/convert_truth_set_to_variant_catalogs.py, adapted to
read the new-format truth set table (<sample>.tandem_repeat_genotypes.tsv.gz) directly.

It extracts the positive (variant) loci -- those where the genotyped short or long allele
repeat count differs from the reference -- and writes EHv5, GangSTR, HipSTR, TRGT, and LongTR
catalogs plus a plain positive_loci.bed.gz (consumed by inquiSTR). With --hom-ref-loci N, it writes
the same catalogs for a random sample of N loci where the sample matches the reference instead, for
measuring false calls. Output filenames match the globs that run_genotyping_tools.py expects under
--filter-vcf-dir/<sample>/:

    <prefix>.EHv5.001_of_001.json
    <prefix>.GangSTR.{NNN}_of_{NNN}.bed
    <prefix>.HipSTR.{NNN}_of_{NNN}.bed
    <prefix>.LongTR.001_of_001.bed
    <prefix>.TRGT_repeat_catalog.bed
    <prefix>.bed.gz                       (inquiSTR)
"""

import argparse
import json
import numpy as np
import os
import pandas as pd

from str_analysis.utils.canonical_repeat_unit import compute_canonical_motif

# Primary assembly contigs kept in the catalogs. Loci on chrEBV and alt/random/unplaced contigs are dropped,
# since a tool's reference FASTA may not contain them (e.g. ExpansionHunter aborts on "Invalid contig name").
PRIMARY_CONTIGS = {f"chr{c}" for c in list(range(1, 23)) + ["X", "Y"]}

# Hom-ref loci closer than this (in bp) to a variant or no-call locus aren't used for measuring false calls. In a 5Mb
# test region, TRGT's false call rate was 65% within 25bp of such loci and leveled off beyond 50bp.
MIN_DISTANCE_FROM_NON_HOM_REF_LOCI = 50


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output-dir", default=".", help="Directory where to write the catalogs")
    p.add_argument("--output-filename-prefix", help="Output filename prefix (defaults to the input "
                   "filename up to the first '.', e.g. 'HG002')")
    p.add_argument("--only", choices=["eh", "gangstr", "hipstr", "trgt", "longtr"], action="append",
                   help="Only generate catalogs for the specified tool(s). Can be repeated.")
    p.add_argument("--gangstr-loci-per-run", type=int, default=100000, help="GangSTR/HipSTR shard size. "
                   "The positive loci are split into bed files of this size.")
    p.add_argument("--expansion-hunter-loci-per-run", type=int, default=1000, help="Deprecated and unused: the "
                   "ExpansionHunter catalog is no longer sharded -- a single 001_of_001.json is always written. "
                   "Kept for backward compatibility.")
    p.add_argument("--hom-ref-loci", type=int, metavar="N", help="Write catalogs of N randomly sampled loci where "
                   "both alleles match the reference, instead of the variant loci (see sample_hom_ref_loci).")
    p.add_argument("genotypes_tsv_path", help="Path of a local <sample>.tandem_repeat_genotypes.tsv(.gz) file "
                   "produced by 'filter_vcf_to_tandem_repeats genotype'")
    return p.parse_args()


def generate_set_of_positive_loci(df):
    """Return the set of (chrom, start_0based, end_1based, motif) tuples for variant loci.

    A locus is positive (variant) when its genotyped short or long allele repeat count differs
    from the reference repeat count. Rows whose repeat counts can't be parsed as numbers, or whose
    genotype is missing (no-call: empty repeat-count cells, read by pandas as NaN), are skipped.

    Args:
        df (pandas.DataFrame): rows from a *.tandem_repeat_genotypes.tsv(.gz) table.

    Returns:
        set: tuples of (chrom, start_0based, end_1based, motif).
    """
    positive_loci = set()
    skipped = 0
    for _, row in df.iterrows():
        try:
            ref = float(row.NumRepeatsInReference)
            short = float(row.NumRepeatsShortAllele)
            long = float(row.NumRepeatsLongAllele)
        except (ValueError, TypeError):
            skipped += 1
            continue
        if pd.isna(ref) or pd.isna(short) or pd.isna(long):
            skipped += 1  # no-call / missing genotype (empty cells parse to NaN, which float() doesn't reject)
            continue
        if short == ref and long == ref:
            continue  # hom-ref -> not a positive locus
        # Note: unlike the v1 truth set, the new format allows loci that span a non-integer number
        # of repeats (partial repeats in VNTRs), so no integer-multiple check is applied here.
        positive_loci.add((row.Chrom, int(row.Start0Based), int(row.End), row.Motif))

    if skipped:
        print(f"Skipped {skipped:,d} rows with unparseable repeat counts")
    return positive_loci


def sample_hom_ref_loci(df, num_loci):
    """Randomly sample loci where both alleles match the reference in repeat count and in size.

    Half of the loci are homopolymers and half have longer motifs, because homopolymers are most of the hom-ref loci
    but are scored separately. Within each half the sample is uniform, so that a motif-size bin that combines several
    motif sizes keeps their true proportions. A half with too few loci is included in full.

    Two kinds of loci are left out:
    - loci with at most 1 repeat in the reference, since TRGT rejects empty ones and the LongTR catalog skips all of them
    - loci within MIN_DISTANCE_FROM_NON_HOM_REF_LOCI of a locus that is variant or no-call in the truth set (often one
      with a different motif that contains this locus). There, a tool can correctly report a change that the truth set
      assigned to the other locus, and it would be counted as a false call.

    Args:
        df (pandas.DataFrame): rows from a *.tandem_repeat_genotypes.tsv(.gz) table.
        num_loci (int): number of loci to sample.

    Returns:
        set: tuples of (chrom, start_0based, end_1based, motif).
    """
    locus_size = df.End - df.Start0Based
    # comparisons with a missing (no-call) value are False, so no-calls are left out
    is_hom_ref = ((df.NumRepeatsShortAllele == df.NumRepeatsInReference)
                  & (df.NumRepeatsLongAllele == df.NumRepeatsInReference)
                  & (df.RepeatSizeShortAlleleBp == locus_size) & (df.RepeatSizeLongAlleleBp == locus_size))
    non_hom_ref_loci = df[~is_hom_ref].sort_values("Start0Based")

    subsets = []
    for chrom, subset in df[is_hom_ref & (locus_size > df.Motif.str.len())].groupby("Chrom"):
        neighbors = non_hom_ref_loci[non_hom_ref_loci.Chrom == chrom]
        # The first n neighbors start before the end of the window around a hom-ref locus, so at least one neighbor
        # reaches into the window if the largest of those n end coordinates is past the start of the window.
        n = neighbors.Start0Based.searchsorted(subset.End + MIN_DISTANCE_FROM_NON_HOM_REF_LOCI)
        max_end = np.concatenate([[-np.inf], neighbors.End.cummax()])[n]
        subsets.append(subset[max_end <= subset.Start0Based - MIN_DISTANCE_FROM_NON_HOM_REF_LOCI])

    df = pd.concat(subsets).sort_values(["Chrom", "Start0Based", "End", "Motif"])
    is_homopolymer = df.Motif.str.len() == 1
    sampled = pd.concat([subset.sample(n=min(num_loci // 2, len(subset)), random_state=0)
                         for subset in (df[is_homopolymer], df[~is_homopolymer])])
    return set(zip(sampled.Chrom, sampled.Start0Based.astype(int), sampled.End.astype(int), sampled.Motif))


def write_expansion_hunter_variant_catalogs(locus_set, output_path_prefix, loci_per_run):
    """Write the EHv5 variant catalog json, sorted by canonical motif.

    Writes a single unsharded `<prefix>.001_of_001.json` used by both ExpansionHunter variants
    (EHv5-bw2-optimized, IlluminaEHv5) and by vamos. Sharding was dropped because each variant genotypes
    the whole catalog in one multi-threaded job (sharding would re-scan the full CRAM once per shard).
    loci_per_run is accepted but unused.
    """
    variant_catalog = []
    for unmodified_chrom, start_0based, end_1based, motif in sorted(
            locus_set, key=lambda x: (compute_canonical_motif(x[3], include_reverse_complement=True), x)):
        chrom = unmodified_chrom.replace("chr", "")
        variant_catalog.append({
            "LocusId": f"{chrom}-{start_0based}-{end_1based}-{motif}",
            "ReferenceRegion": f"{unmodified_chrom}:{start_0based}-{end_1based}",
            "LocusStructure": f"({motif})*",
            "VariantType": "Repeat",
        })

    # Both ExpansionHunter variants genotype this single unsharded catalog in one job, so it is never sharded.
    with open(f"{output_path_prefix}.001_of_001.json", "wt") as f:
        json.dump(variant_catalog, f, indent=3)
    print(f"Wrote 1 ExpansionHunter variant catalog ({len(variant_catalog):,d} loci) to "
          f"{output_path_prefix}.001_of_001.json")


def write_gangstr_hipstr_or_longtr_repeat_specs(locus_set, output_path_prefix, tool, loci_per_run=None):
    """Write GangSTR/HipSTR/LongTR repeat-spec bed files (sharded into loci_per_run-sized batches)."""
    if tool not in ("gangstr", "hipstr", "longtr"):
        raise ValueError(f"Invalid tool arg: '{tool}'. Must be 'gangstr', 'hipstr', or 'longtr'")

    locus_list = list(sorted(locus_set))
    batches = [locus_list] if loci_per_run is None else [
        locus_list[i:i+loci_per_run] for i in range(0, len(locus_list), loci_per_run)]

    for batch_i, current_repeat_specs in enumerate(batches):
        with open(f"{output_path_prefix}.{batch_i+1:03d}_of_{len(batches):03d}.bed", "wt") as f:
            for chrom, start_0based, end_1based, motif in current_repeat_specs:
                if tool in ("hipstr", "longtr") and (end_1based - start_0based) / len(motif) <= 1:
                    # only 1 repeat in the reference -> HipSTR/LongTR error out on these (GangSTR tolerates them)
                    continue
                if tool == "gangstr":
                    output_fields = [chrom, start_0based + 1, end_1based, len(motif), motif]
                elif tool == "hipstr":
                    if len(motif) > 9:
                        continue  # HipSTR doesn't support motifs longer than 9bp
                    output_fields = [chrom, start_0based + 1, end_1based, len(motif),
                                     int((end_1based - start_0based)/len(motif)),
                                     f"{chrom}-{start_0based}-{end_1based}-{motif}"]
                else:  # longtr
                    # LongTR's region bed expects the repeat motif *sequence* in column 4
                    # (chrom, start_1based, end, motif, name). The HipSTR-style period/num-copies bed
                    # makes LongTR reject the file with "Region has a MOTIF with invalid character".
                    output_fields = [chrom, start_0based + 1, end_1based, motif,
                                     f"{chrom}-{start_0based}-{end_1based}-{motif}"]
                f.write("\t".join(map(str, output_fields)) + "\n")

    print(f"Wrote {len(batches):,d} {tool} repeat spec bed file(s) to {output_path_prefix}*.bed")


def write_trgt_catalog(locus_set, output_path):
    """Write a TRGT catalog bed (ID=..;MOTIFS=..;STRUC=(motif)n)."""
    with open(output_path, "wt") as f:
        for unmodified_chrom, start_0based, end_1based, motif in sorted(locus_set):
            chrom = unmodified_chrom.replace("chr", "")
            column4 = f"ID={chrom}-{start_0based}-{end_1based}-{motif};MOTIFS={motif};STRUC=({motif})n"
            f.write("\t".join(map(str, [unmodified_chrom, start_0based, end_1based, column4])) + "\n")
    print(f"Wrote {len(locus_set):,d} loci to {output_path}")


def write_loci_bed(locus_set, output_path):
    """Write the plain loci bed (chrom, start0, end1, motif, motif_len), then bgzip+tabix.

    This file is consumed directly by inquiSTR.
    """
    with open(output_path, "wt") as f:
        for chrom, start_0based, end_1based, motif in sorted(locus_set):
            f.write("\t".join(map(str, [chrom, start_0based, end_1based, motif, len(motif)])) + "\n")
    os.system(f"bgzip -f {output_path}")
    os.system(f"tabix -f {output_path}.gz")
    print(f"Wrote {len(locus_set):,d} loci to {output_path}.gz")


def main():
    args = parse_args()
    prefix = args.output_filename_prefix or os.path.basename(args.genotypes_tsv_path).split(".")[0]

    df = pd.read_table(args.genotypes_tsv_path, dtype={"Chrom": str, "Motif": str})
    print(f"Parsed {len(df):,d} rows from {args.genotypes_tsv_path}")

    # Drop loci on non-primary contigs (chrEBV, alt/random/unplaced) up front, before any tool catalogs are
    # written, so downstream genotyping never references a contig that may be absent from a tool's reference.
    rows_before = len(df)
    df = df[df.Chrom.isin(PRIMARY_CONTIGS)]
    if len(df) < rows_before:
        print(f"Dropped {rows_before - len(df):,d} rows on non-primary contigs; kept {len(df):,d}")

    if args.hom_ref_loci:
        locus_set = sample_hom_ref_loci(df, args.hom_ref_loci)
        print(f"Sampled {len(locus_set):,d} hom-ref loci")
    else:
        locus_set = generate_set_of_positive_loci(df)
        print(f"Generated {len(locus_set):,d} positive (variant) loci")

    os.makedirs(args.output_dir, exist_ok=True)
    out = lambda name: os.path.join(args.output_dir, f"{prefix}.{name}")

    if not args.only or "eh" in args.only:
        write_expansion_hunter_variant_catalogs(locus_set, out("EHv5"),
                                                loci_per_run=args.expansion_hunter_loci_per_run)
    if not args.only or "gangstr" in args.only:
        write_gangstr_hipstr_or_longtr_repeat_specs(locus_set, out("GangSTR"), "gangstr",
                                                    loci_per_run=args.gangstr_loci_per_run)
    if not args.only or "hipstr" in args.only:
        write_gangstr_hipstr_or_longtr_repeat_specs(locus_set, out("HipSTR"), "hipstr",
                                                    loci_per_run=args.gangstr_loci_per_run)
    if not args.only or "longtr" in args.only:
        write_gangstr_hipstr_or_longtr_repeat_specs(locus_set, out("LongTR"), "longtr", loci_per_run=None)
    if not args.only or "trgt" in args.only:
        write_trgt_catalog(locus_set, out("TRGT_repeat_catalog.bed"))

    # always write the plain loci bed (used by inquiSTR)
    write_loci_bed(locus_set, os.path.join(args.output_dir, f"{prefix}.bed"))

    print("Done")


if __name__ == "__main__":
    main()
