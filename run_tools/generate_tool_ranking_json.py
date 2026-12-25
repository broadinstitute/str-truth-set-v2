"""Generate the rankings.json files that power the per-bin tool-ranking row in the tool-comparison viewer.

For every bin combination the viewer exposes (motif size x genotype x coverage x purity x chromosome class x
"Hide No Call loci"), this recomputes each tool's accuracy -- the "% green" of the stacked histograms, i.e. the
"...got N out of M alleles (P%) within ±1 repeat of the truth" number in the plot titles -- and writes one JSON per
(sample, sequencing data type) that the front-end loads to render the ranking row. Green alleles are within ±1
repeat of the truth (±2-4 repeats for alleles over 120 repeats), except that a reference call paired with a
non-reference true allele is counted as Called Het Ref / Called Hom Ref instead. It also computes the percent of
alleles with exactly the true repeat count (the darker of the plots' two green bins). Loci where the sample matches the
reference are scored separately, from the --hom-ref-loci results, under the HOMREF genotype.

The scored-allele filters, the hue/bin classification, the chromosome-class x purity subsets, the motif-size and
genotype filters and the HipSTR motif-size rule are imported from
str-truth-set/figures_and_tables/plot_tool_accuracy_by_allele_size.py. The loop over motif/genotype bins, the no-call
exclusion and the <10-allele skip are reimplemented in score_bins and must be kept in sync with that script's
generate_all_plots, so that each pct equals the value it bakes into the SVG title.

generate_seq_tool_ranking_json.py reuses this module's bins, score_bins and its GCS scan/upload loop
(generate_rankings).

Input  (already produced by run_genotyping_tools.py):
    gs://.../tool_results/{sample}/{dtype}/{tool}/{cov}_coverage/*.with_{tool}_vs_Truth_columns.alleles.tsv.gz
    gs://.../tool_results/{sample}/{dtype}/{tool}/{cov}_coverage/hom_ref_loci/*.with_{tool}_vs_Truth_columns.alleles.tsv.gz
Output (one per sample x dtype):
    gs://.../tool_results/{sample}/{dtype}/rankings.json

JSON shape -- keyed by the SVG filename "middle" (everything between the
"tool_accuracy_by_true_allele_size." prefix and the ".{tool}.svg" suffix), which is exactly the key the
viewer builds from its controls (see buildBinKey() in docs/tool_comparison_viewer.html). Each value is the
tools sorted by descending percent (tie-broken by tool name for determinism). "exact" is the number of green
alleles (as defined above), "pct" is the percent of alleles that are green, and "pct_exact" is the percent with exactly
the true repeat count. "pct_locus" and "pct_exact_locus" are the same two percents for whole loci out of "total_loci",
where a locus counts only if all of its alleles do (see score_loci):

    {"<bin key>": [{"tool": "TRGTv5", "pct": 96.2, "exact": 12345, "total": 12834, "pct_exact": 93.1,
                    "total_loci": 6417, "pct_locus": 93.5, "pct_exact_locus": 88.9}, ...], ...}

NOTE: the front-end fetch()es these cross-origin from storage.googleapis.com, so the bucket needs a CORS
policy that allows GET from the viewer's origin (the SVGs load via <img> and don't need it, but fetch() does).
"""

import argparse
import json
import os
import subprocess
import sys
import tempfile

# Headless matplotlib: importing the plot module pulls in matplotlib/seaborn, which we never draw with here.
os.environ.setdefault("MPLBACKEND", "Agg")
import pandas as pd

# Reuse the plot script's bin-defining logic so the ranking matches the plotted percent.
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "str-truth-set", "figures_and_tables"))
import plot_tool_accuracy_by_allele_size as P

DEFAULT_TOOL_RESULTS_ROOT = "gs://str-truth-set-v2/tool_results"

# Motif-size bins surfaced by the viewer == run_genotyping_tools.py MOTIF_SIZE_BINS (each emitted by a
# --min/--max plot invocation) plus the "all_motifs" default-mode bin (2 <= MotifSize <= 50). The token is the
# ".{...}_motifs" filename segment; (min, max) None means the unstratified all_motifs filter.
MOTIF_BINS = [
    ("all_motifs", None, None),
    ("1to1bp_motifs", 1, 1),
    ("2to2bp_motifs", 2, 2),
    ("3to3bp_motifs", 3, 3),
    ("4to4bp_motifs", 4, 4),
    ("5to5bp_motifs", 5, 5),
    ("6to6bp_motifs", 6, 6),
    ("2to6bp_motifs", 2, 6),
    ("7to24bp_motifs", 7, 24),
    ("25to1000bp_motifs", 25, 1000),
]

# Genotype subset == the plot script's genotype_subset loop; token is the filename segment.
GENOTYPE_BINS = [("all_genotypes", "all"), ("HET", "HET"), ("HOM", "HOM")]
# The only genotype bin of the tables in HOM_REF_LOCI_SUBDIR (== run_genotyping_tools.py HOM_REF_LOCI_SUBDIR).
HOM_REF_GENOTYPE_BINS = [(P.HOM_REF_GENOTYPE, P.HOM_REF_GENOTYPE)]
HOM_REF_LOCI_SUBDIR = "hom_ref_loci"


def build_bin_key(motif_token, genotype_token, coverage_label, purity_name, chrom_class, hide_no_call):
    """Returns the SVG filename between the "tool_accuracy_by_true_allele_size." prefix and ".{tool}.svg".

    Mirrors plot_tool_accuracy_by_allele_size.py output_image_filename (minus the tool/extension) and the
    viewer's buildBinKey(), so the front-end looks each combination up directly.
    """
    key = f"{motif_token}.{genotype_token}.{coverage_label}"
    if purity_name and purity_name != "all":
        key += f".purity_{purity_name}"
    if chrom_class and chrom_class != "all":
        key += f".{chrom_class}"
    if hide_no_call:
        key += ".exclude_no_call_loci"
    return key


def compute_tool_accuracy(tsv_path, tool, coverage_label, genotype_bins=GENOTYPE_BINS):
    """Recomputes one tool's accuracy (% of green alleles, see the module docstring) over every viewer bin combination.

    Replicates the filter/skip chain in plot_tool_accuracy_by_allele_size.py for the way the pipeline invokes
    it (q-threshold forced to 0 -> no Filtered loci; both no-call-kept and no-call-excluded variants), so each
    returned pct equals the plotted percent.

    Args:
        tsv_path (str): local path to a *.with_{tool}_vs_Truth_columns.alleles.tsv.gz table.
        tool (str): the tool name (also the suffix of its per-allele columns).
        coverage_label (str): coverage token (e.g. "30x", "24G"), used as the Coverage value and bin key.
        genotype_bins (list): the (filename token, genotype subset) pairs to score.

    Returns:
        dict: {bin_key: {"exact": int, "total": int, "pct": float, "pct_exact": float, "total_loci": int,
            "pct_locus": float, "pct_exact_locus": float}}
    """
    df = P.select_scored_alleles(pd.read_table(tsv_path))
    if "Coverage" not in df.columns:
        df["Coverage"] = coverage_label  # single-coverage table; matches the plot script's fallback
    df = df[df["Coverage"] == coverage_label]

    P.define_hue_column(df, tool)  # adds the "DiffRepeats: Allele: {tool} - Truth (bin)" hue column
    bin_column = f"DiffRepeats: Allele: {tool} - Truth (bin)"
    is_no_call = lambda d: d[bin_column] == P.NO_CALL_LABEL
    is_exact = lambda d: d[bin_column].isin([P.NO_DIFFERENCE_LABEL, P.WITHIN_TOLERANCE_LABEL])
    is_exact_repeat_count = lambda d: d[bin_column] == P.NO_DIFFERENCE_LABEL

    # Each locus's flags come from all of its alleles, before the purity subsets (which are per allele) drop any of them
    locus_flags = pd.DataFrame({"no_call": is_no_call(df), "right": is_exact(df), "exact": is_exact_repeat_count(df)}).groupby(
        df["LocusId"]).agg(no_call=("no_call", "any"), right=("right", "all"), exact=("exact", "all"))

    result = {}
    for chrom_class, purity_name, df_purity in P.iter_chrom_and_purity_subsets(df):
        result.update(score_bins(
            df_purity, tool, coverage_label, is_no_call=is_no_call, is_exact=is_exact,
            is_exact_repeat_count=is_exact_repeat_count, locus_flags=locus_flags,
            purity_name=purity_name, chrom_class=chrom_class, genotype_bins=genotype_bins))
    return result


def compute_tool_accuracy_at_hom_ref_loci(tsv_path, tool, coverage_label):
    """Same as compute_tool_accuracy, for a table from a run_genotyping_tools.py --hom-ref-loci run."""
    return compute_tool_accuracy(tsv_path, tool, coverage_label, genotype_bins=HOM_REF_GENOTYPE_BINS)


def score_bins(df, tool, coverage_label, is_no_call, is_exact, is_exact_repeat_count=None, locus_flags=None,
               purity_name="all", chrom_class="all", genotype_bins=GENOTYPE_BINS):
    """Scores one tool over every motif-size x genotype bin of df, with and without its no-call alleles.

    Shared by this script and generate_seq_tool_ranking_json.py, which differ only in what counts as a no-call and as
    exact. Mirrors the plot scripts: HipSTR's >9bp motif bins and bins with fewer than 10 alleles get a placeholder
    image with no percent, so they're omitted.

    Args:
        df (pd.DataFrame): the tool's scored allele rows for one coverage (and purity bin / chromosome class).
        tool (str): the tool name.
        coverage_label (str): coverage token used in the bin key.
        is_no_call (function): df -> boolean Series of the alleles dropped by the Hide "No Call" loci variant.
        is_exact (function): df -> boolean Series of the alleles counted as right.
        is_exact_repeat_count (function): if given, df -> boolean Series of the alleles to also report as "pct_exact".
        locus_flags (pd.DataFrame): if given, the flags of every locus (see score_loci), indexed by LocusId, used to also
            score the loci of each bin as whole loci.
        purity_name (str): purity bin name used in the bin key ("all" for the unstratified bin).
        chrom_class (str): chromosome class used in the bin key ("all" for the unstratified class).
        genotype_bins (list): the (filename token, genotype subset) pairs to score.

    Returns:
        dict: {bin_key: {"exact": int, "total": int, "pct": float}}, plus "pct_exact" if is_exact_repeat_count is given
            and score_loci's whole-locus fields if locus_flags is given
    """
    result = {}
    for motif_token, min_motif, max_motif in MOTIF_BINS:
        if tool == "HipSTR" and P.hipstr_skips_motif_bin(min_motif, max_motif):
            continue
        df_motif = P.select_motif_sizes(df, min_motif, max_motif)
        for genotype_token, genotype in genotype_bins:
            df_geno = P.select_genotype_subset(df_motif, genotype)
            for hide_no_call in (False, True):
                df_plot = df_geno[~is_no_call(df_geno)] if hide_no_call else df_geno
                if len(df_plot) < 10:
                    continue
                exact = int(is_exact(df_plot).sum())
                stats = {"exact": exact, "total": len(df_plot), "pct": round(100.0 * exact / len(df_plot), 1)}
                if is_exact_repeat_count is not None:
                    stats["pct_exact"] = round(100.0 * int(is_exact_repeat_count(df_plot).sum()) / len(df_plot), 1)
                if locus_flags is not None:
                    stats.update(score_loci(locus_flags.loc[df_geno["LocusId"].unique()], hide_no_call))
                result[build_bin_key(motif_token, genotype_token, coverage_label, purity_name, chrom_class, hide_no_call)] = stats
    return result


def score_loci(loci, hide_no_call):
    """Scores whole loci: a locus counts as right only if all of its alleles are right.

    The flags come from all of each locus's alleles, so in a purity bin (a per-allele subset) a locus with an allele in
    the bin is scored on all of its alleles. A no-call allele makes its locus wrong, and the Hide "No Call" loci variant
    drops every locus with a no-call allele.

    Args:
        loci (pd.DataFrame): one row per locus of a bin, with boolean columns "no_call" (an allele is a no-call), "right"
            (all alleles are counted as right) and "exact" (all alleles have exactly the true repeat count).
        hide_no_call (bool): whether to drop the loci that have a no-call allele.

    Returns:
        dict: {"total_loci": int, "pct_locus": float, "pct_exact_locus": float}, or {} if no locus is left
    """
    if hide_no_call:
        loci = loci[~loci["no_call"]]
    if loci.empty:
        return {}
    return {"total_loci": len(loci), "pct_locus": round(100.0 * int(loci["right"].sum()) / len(loci), 1),
            "pct_exact_locus": round(100.0 * int(loci["exact"].sum()) / len(loci), 1)}


def gcs_ls(gcs_dir):
    """Lists immediate children of a gs:// "directory"; returns full gs:// URIs (empty on a missing path).

    Raises:
        RuntimeError: if the listing fails for any other reason, so that an error can't silently drop tools.
    """
    result = subprocess.run(["gcloud", "storage", "ls", gcs_dir.rstrip("/") + "/"], capture_output=True, text=True)
    if result.returncode != 0:
        if "matched no objects" in result.stderr:
            return []
        raise RuntimeError(f"Listing {gcs_dir} failed: {result.stderr.strip()}")
    return [line.strip() for line in result.stdout.splitlines() if line.strip().startswith("gs://")]


def basename(uri):
    """Last path segment of a gs:// URI, ignoring any trailing slash."""
    return uri.rstrip("/").split("/")[-1]


def generate_for_sample_data_type(sample, dtype_uri, tmp_dir, dry_run, compute_fn_by_subdir, json_name, tools=None):
    """Builds and uploads json_name for one (sample, data type) by scanning every tool/coverage under it.

    Args:
        sample (str): sample id.
        dtype_uri (str): gs:// directory of the sample's sequencing data type.
        tmp_dir (str): local directory for downloaded tables and the json before upload.
        dry_run (bool): compute and report sizes but don't upload.
        compute_fn_by_subdir (dict): maps a subdirectory of the coverage directories ("" for the coverage directory
            itself) to the function that scores its alleles table:
            (alleles tsv path, tool, coverage label) -> {bin_key: {exact, total, pct, ...}}.
        json_name (str): output filename, written next to the tool directories.
        tools (collection): if given, only these tools are scored.

    A directory without an alleles table is skipped, but a failed download or scoring raises, so that json_name is
    never replaced by one that silently lacks a tool.
    """
    dtype = basename(dtype_uri)
    rankings = {}  # bin_key -> {tool -> {exact, total, pct}}
    for tool_uri in [u for u in gcs_ls(dtype_uri) if u.endswith("/")]:
        tool = basename(tool_uri)
        if tools is not None and tool not in tools:
            continue
        for cov_uri in [u for u in gcs_ls(tool_uri) if u.rstrip("/").endswith("_coverage")]:
            coverage_label = basename(cov_uri)[:-len("_coverage")]
            for subdir, compute_fn in compute_fn_by_subdir.items():
                label = os.path.join(sample, dtype, tool, coverage_label, subdir).rstrip("/")
                alleles_uris = [u for u in gcs_ls(os.path.join(cov_uri, subdir))
                                if u.endswith(f".with_{tool}_vs_Truth_columns.alleles.tsv.gz")]
                if not alleles_uris:
                    print(f"  {label}: no alleles tsv; skipping")
                    continue
                local_tsv = os.path.join(tmp_dir, f"{sample}.{dtype}.{tool}.{coverage_label}.alleles.tsv.gz")
                try:
                    subprocess.run(["gcloud", "storage", "cp", alleles_uris[0], local_tsv], check=True, capture_output=True, text=True)
                    per_bin = compute_fn(local_tsv, tool, coverage_label)
                finally:
                    if os.path.exists(local_tsv):
                        os.remove(local_tsv)
                for key, stats in per_bin.items():
                    rankings.setdefault(key, {})[tool] = stats
                print(f"  {label}: {len(per_bin):,d} bins")

    if not rankings:
        print(f"{sample}/{dtype}: no data; not writing {json_name}")
        return

    output = {
        key: [{"tool": t, **s}
              for t, s in sorted(tool_stats.items(), key=lambda kv: (-kv[1]["pct"], kv[0]))]
        for key, tool_stats in rankings.items()
    }
    local_json = os.path.join(tmp_dir, f"{sample}.{dtype}.{json_name}")
    with open(local_json, "w") as f:
        json.dump(output, f, separators=(",", ":"), sort_keys=True)
    dest = f"{dtype_uri.rstrip('/')}/{json_name}"
    if dry_run:
        print(f"{sample}/{dtype}: [dry-run] {len(output):,d} bins -> {dest} ({os.path.getsize(local_json):,d} bytes)")
    else:
        # no-cache so the public storage.googleapis.com edge revalidates every fetch; otherwise the default
        # "public, max-age=3600" makes a regenerated json invisible to the viewer for up to an hour.
        subprocess.run(["gcloud", "storage", "cp", "--content-type", "application/json",
                        "--cache-control", "no-cache, max-age=0", local_json, dest], check=True)
        print(f"{sample}/{dtype}: wrote {len(output):,d} bins -> {dest}")
    os.remove(local_json)


def generate_rankings(description, compute_fn_by_subdir, json_name, tools=None):
    """Parses the command line and writes json_name for each requested (sample, data type).

    Args:
        description (str): the command-line help text.
        compute_fn_by_subdir (dict): see generate_for_sample_data_type.
        json_name (str): output filename, e.g. "rankings.json".
        tools (collection): if given, only these tools are scored.
    """
    p = argparse.ArgumentParser(description=description, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--tool-results-root", default=DEFAULT_TOOL_RESULTS_ROOT,
                   help="gs:// root the genotyping pipeline writes to (default: %(default)s)")
    p.add_argument("--sample", action="append", help="Sample id to process (repeatable; default: HG002)")
    p.add_argument("--data-type", action="append",
                   help="Restrict to this sequencing data type (repeatable; default: all found under the sample)")
    p.add_argument("--dry-run", action="store_true", help=f"Compute and report sizes but don't upload {json_name}")
    args = p.parse_args()

    samples = args.sample or ["HG002"]
    root = args.tool_results_root.rstrip("/")
    with tempfile.TemporaryDirectory() as tmp_dir:
        for sample in samples:
            for dtype_uri in [u for u in gcs_ls(f"{root}/{sample}") if u.endswith("/")]:
                if args.data_type and basename(dtype_uri) not in args.data_type:
                    continue
                generate_for_sample_data_type(sample, dtype_uri, tmp_dir, args.dry_run, compute_fn_by_subdir, json_name, tools)


if __name__ == "__main__":
    generate_rankings(__doc__, {"": compute_tool_accuracy, HOM_REF_LOCI_SUBDIR: compute_tool_accuracy_at_hom_ref_loci},
                      "rankings.json")
