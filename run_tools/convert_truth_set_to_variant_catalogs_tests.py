import os
import sys
import unittest

import pandas as pd

sys.path.append(os.path.dirname(os.path.abspath(__file__)))

from convert_truth_set_to_variant_catalogs import generate_set_of_positive_loci, sample_hom_ref_loci


def make_locus(start, motif, num_short, num_long, long_allele_extra_bp=0, num_ref=10):
    """One genotypes-table row, at a locus with num_ref repeats in the reference."""
    return {
        "Chrom": "chr1", "Start0Based": start, "End": start + num_ref*len(motif), "Motif": motif,
        "NumRepeatsInReference": num_ref,
        "NumRepeatsShortAllele": num_short, "NumRepeatsLongAllele": num_long,
        "RepeatSizeShortAlleleBp": num_short*len(motif), "RepeatSizeLongAlleleBp": num_long*len(motif) + long_allele_extra_bp,
    }


class SampleHomRefLociTests(unittest.TestCase):

    def test_only_hom_ref_loci_are_sampled(self):
        df = pd.DataFrame([
            make_locus(1000, "A", 10, 10),
            make_locus(2000, "AC", 10, 10),
            make_locus(3000, "AC", 10, 11),
            make_locus(4000, "AC", 11, 11),
            make_locus(5000, "ACG", 10, 10, long_allele_extra_bp=1),
            make_locus(6000, "AC", float("nan"), float("nan")),
            make_locus(7000, "AC", 0, 0, num_ref=0),
            make_locus(8000, "AC", 1, 1, num_ref=1),
            make_locus(9000, "AC", 2, 2, num_ref=2),
        ])
        hom_ref_loci = sample_hom_ref_loci(df, 100)
        self.assertEqual(hom_ref_loci, {
            ("chr1", 1000, 1010, "A"), ("chr1", 2000, 2020, "AC"), ("chr1", 9000, 9004, "AC")})
        self.assertFalse(hom_ref_loci & generate_set_of_positive_loci(df))

    def test_loci_near_variant_or_no_call_loci_are_left_out(self):
        df = pd.DataFrame([
            make_locus(1000, "AAAAC", 10, 11),    # variant locus at 1000-1050, with a shorter one inside it
            make_locus(1010, "AC", 9, 9),
            make_locus(1031, "A", 10, 10),        # inside the first variant locus, but past the end of the second
            make_locus(1099, "A", 10, 10),        # 49bp after the first variant locus
            make_locus(1100, "A", 10, 10),        # 50bp after the first variant locus
            make_locus(4940, "A", 10, 10),        # 50bp before the no-call locus
            make_locus(4941, "A", 10, 10),        # 49bp before the no-call locus
            make_locus(5000, "AC", float("nan"), float("nan")),
            {**make_locus(5000, "ACG", 10, 10), "Chrom": "chr2"},
        ])
        self.assertEqual(sample_hom_ref_loci(df, 100), {
            ("chr1", 1100, 1110, "A"), ("chr1", 4940, 4950, "A"), ("chr2", 5000, 5030, "ACG")})

    def test_sample_is_half_homopolymers_and_deterministic(self):
        df = pd.DataFrame([make_locus(1000*i, "A" if i % 4 else "AC", 10, 10) for i in range(1, 401)])
        hom_ref_loci = sample_hom_ref_loci(df, 50)
        self.assertEqual(len(hom_ref_loci), 50)
        self.assertEqual(sum(motif == "A" for *_, motif in hom_ref_loci), 25)
        self.assertEqual(hom_ref_loci, sample_hom_ref_loci(df.sample(frac=1, random_state=1), 50))


if __name__ == "__main__":
    unittest.main()
