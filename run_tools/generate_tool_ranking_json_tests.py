import os
import sys
import tempfile
import unittest

import pandas as pd

sys.path.append(os.path.dirname(os.path.abspath(__file__)))

from generate_tool_ranking_json import compute_tool_accuracy, compute_tool_accuracy_at_hom_ref_loci

TOOL = "TRGTv6"


def write_alleles_table(path, truth_diffs, tool_diffs, is_hom_ref):
    """Writes one CAG allele per (truth, tool) pair of differences from a 10-repeat reference, in repeats."""
    df = pd.DataFrame({
        "LocusId": [f"1-{1000*i}-{1000*i + 30}-CAG" for i in range(len(truth_diffs))],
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
        self.assertEqual(result["3to3bp_motifs.all_genotypes.30x"], {"exact": 9, "total": 14, "pct": 64.3, "pct_exact": 42.9})
        self.assertEqual(result["3to3bp_motifs.all_genotypes.30x.exclude_no_call_loci"],
                         {"exact": 9, "total": 12, "pct": 75.0, "pct_exact": 50.0})
        self.assertFalse(any("HOMREF" in key for key in result))

    def test_hom_ref_loci(self):
        tool_diffs = [0]*7 + [1, -1, 5]
        result = self.compute(compute_tool_accuracy_at_hom_ref_loci, [0]*10, tool_diffs, is_hom_ref=True)
        self.assertEqual(result["3to3bp_motifs.HOMREF.30x"], {"exact": 9, "total": 10, "pct": 90.0, "pct_exact": 70.0})
        self.assertTrue(all(".HOMREF." in key for key in result))


if __name__ == "__main__":
    unittest.main()
