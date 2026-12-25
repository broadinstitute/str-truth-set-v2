import os
import sys
import tempfile
import unittest

import pandas as pd

sys.path.append(os.path.dirname(os.path.abspath(__file__)))

from generate_tool_ranking_json import compute_tool_accuracy, compute_tool_accuracy_at_hom_ref_loci

TOOL = "TRGTv6"


def write_alleles_table(path, truth_diffs, tool_diffs, is_hom_ref, locus_numbers=None, purities=None):
    """Writes one CAG allele per (truth, tool) pair of differences from a 10-repeat reference, in repeats.

    Each allele is its own locus unless locus_numbers gives the locus of each allele. purities, if given, are the
    alleles' true repeat purities.
    """
    df = pd.DataFrame({
        "LocusId": [f"1-{1000*i}-{1000*i + 30}-CAG" for i in (locus_numbers or range(len(truth_diffs)))],
        "MotifSize": 3,
        "SummaryString": "RU3:CAG:HOM:10/10",
        "IsFoundInReference": True,
        "ReferenceLocusSize (bp)": 30,
        "IsHomRef: Truth": is_hom_ref,
        "DiffFromRefRepeats: Allele: Truth": truth_diffs,
        f"DiffFromRefRepeats: Allele: {TOOL}": tool_diffs,
        f"IsHomRef: {TOOL}": False,
        "Coverage": "30x",
    })
    df["RepeatSize (bp): Allele: Truth"] = 30 + 3*df["DiffFromRefRepeats: Allele: Truth"]
    df[f"NumRepeats: Allele: {TOOL}"] = 10 + df[f"DiffFromRefRepeats: Allele: {TOOL}"]
    df[f"IsRef: Allele: {TOOL}"] = df[f"DiffFromRefRepeats: Allele: {TOOL}"] == 0
    df[f"DiffRepeats: Allele: {TOOL} - Truth"] = (
        df[f"DiffFromRefRepeats: Allele: {TOOL}"] - df["DiffFromRefRepeats: Allele: Truth"])
    if purities is not None:
        df["RepeatPurity: Allele: Truth"] = purities
    df.to_csv(path, sep="\t", index=False)


class ComputeToolAccuracyTests(unittest.TestCase):

    def compute(self, compute_fn, *args, **kwargs):
        with tempfile.TemporaryDirectory() as tmp_dir:
            path = os.path.join(tmp_dir, "alleles.tsv")
            write_alleles_table(path, *args, **kwargs)
            return compute_fn(path, TOOL, "30x")

    def test_exact_and_within_1_repeat(self):
        # truth alleles are +2: 6 exact calls, 3 off by 1, 2 off by 2, 1 reference call and 2 no-calls
        tool_diffs = [2]*6 + [3]*3 + [4]*2 + [0] + [None]*2
        result = self.compute(compute_tool_accuracy, [2]*len(tool_diffs), tool_diffs, is_hom_ref=False)
        self.assertEqual(result["3to3bp_motifs.all_genotypes.30x"], {
            "exact": 9, "total": 14, "pct": 64.3, "pct_exact": 42.9, "total_loci": 14, "pct_locus": 64.3, "pct_exact_locus": 42.9})
        self.assertEqual(result["3to3bp_motifs.all_genotypes.30x.exclude_no_call_loci"], {
            "exact": 9, "total": 12, "pct": 75.0, "pct_exact": 50.0, "total_loci": 12, "pct_locus": 75.0, "pct_exact_locus": 50.0})
        self.assertFalse(any("HOMREF" in key for key in result))

    def test_hom_ref_loci(self):
        tool_diffs = [0]*7 + [1, -1, 5]
        result = self.compute(compute_tool_accuracy_at_hom_ref_loci, [0]*10, tool_diffs, is_hom_ref=True)
        self.assertEqual(result["3to3bp_motifs.HOMREF.30x"], {
            "exact": 9, "total": 10, "pct": 90.0, "pct_exact": 70.0, "total_loci": 10, "pct_locus": 90.0, "pct_exact_locus": 70.0})
        self.assertTrue(all(".HOMREF." in key for key in result))

    def test_whole_locus_scores(self):
        # 6 loci with two +2 alleles each: loci 0, 4 and 5 are called exactly, locus 1 has a wrong allele, locus 2 a
        # no-call allele and locus 3 an allele off by 1. The wrong and no-call alleles have a lower purity than the rest.
        tool_diffs = [2, 2,  2, 5,  2, None,  2, 3,  2, 2,  2, 2]
        purities = [1.0, 1.0,  1.0, 0.5,  1.0, 0.5,  1.0, 1.0,  1.0, 1.0,  1.0, 1.0]
        result = self.compute(compute_tool_accuracy, [2]*12, tool_diffs, is_hom_ref=False,
                              locus_numbers=[0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5], purities=purities)
        whole_locus_fields = lambda key: {k: result[key][k] for k in ("total_loci", "pct_locus", "pct_exact_locus")}
        self.assertEqual(whole_locus_fields("3to3bp_motifs.all_genotypes.30x"),
                         {"total_loci": 6, "pct_locus": 66.7, "pct_exact_locus": 50.0})
        self.assertEqual(whole_locus_fields("3to3bp_motifs.all_genotypes.30x.exclude_no_call_loci"),
                         {"total_loci": 5, "pct_locus": 80.0, "pct_exact_locus": 60.0})
        # loci 1 and 2 are in the high-purity bin through their other allele, and are still scored on both alleles
        self.assertEqual(whole_locus_fields("3to3bp_motifs.all_genotypes.30x.purity_0.95_to_1.00"),
                         {"total_loci": 6, "pct_locus": 66.7, "pct_exact_locus": 50.0})
        self.assertEqual(whole_locus_fields("3to3bp_motifs.all_genotypes.30x.purity_0.95_to_1.00.exclude_no_call_loci"),
                         {"total_loci": 5, "pct_locus": 80.0, "pct_exact_locus": 60.0})


if __name__ == "__main__":
    unittest.main()
