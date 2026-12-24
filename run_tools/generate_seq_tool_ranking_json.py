"""Generate the seq_rankings.json files that power the Accuracy Summary row in the tool-comparison viewer's
Sequence Accuracy section.

For every bin combination that section exposes (motif size x genotype x coverage x "Hide No Call loci"), this
recomputes each sequence-reporting tool's exact-match rate -- the "% green" of the stacked histograms, i.e. the
"...got N out of M allele sequences (P%) exactly right" number in the plot titles -- and writes one JSON per
(sample, sequencing data type) that the front-end loads to render the row.

Sibling of generate_tool_ranking_json.py (same idea, for the repeat-count Accuracy section above it), whose bins and
GCS scan/upload loop it reuses. This one has a narrower bin space -- no purity or chromosome-class facets, since the
sequence-accuracy plots don't expose those -- and no metric dimension, since exact-match (edit distance == 0) is
identical whether it's read off the raw or the normalized distance column.

Input  (already produced by run_genotyping_tools.py):
    gs://.../tool_results/{sample}/{dtype}/{tool}/{cov}_coverage/*.with_{tool}_vs_Truth_columns.alleles.tsv.gz
Output (one per sample x dtype):
    gs://.../tool_results/{sample}/{dtype}/seq_rankings.json

JSON shape -- keyed by "{motif_token}.{genotype_token}.{coverage_label}", with a trailing
".exclude_no_call_loci" on the Hide "No Call" loci variant (see buildSeqRankingKey() in
docs/tool_comparison_viewer.html). Each value is the tools sorted by descending exact-match percent (tie-
broken by tool name for determinism):

    {"<bin key>": [{"tool": "TRGTv5", "pct": 88.2, "exact": 12345, "total": 13985}, ...], ...}
"""

import pandas as pd

import generate_tool_ranking_json as R
from plot_tool_sequence_accuracy import SEQUENCE_ACCURACY_TOOLS


def compute_tool_accuracy(tsv_path, tool, coverage_label):
    """Recomputes exact-match accuracy for one tool over every viewer bin combination.

    Replicates the filter chain in plot_tool_sequence_accuracy.py's main()/generate_all_plots() (drop rows
    with no true allele size, restrict to this coverage, motif/genotype filters, HipSTR's >9bp skip, the
    <10-alleles skip) so each returned pct equals the plotted "% exactly right". Exact-match is
    `distance == 0`, which NaN (no-call / unscored) never satisfies -- the same classification
    bin_edit_distance() gives it via NO_CALL_LABEL, just without the row-wise apply.

    Args:
        tsv_path (str): local path to a *.with_{tool}_vs_Truth_columns.alleles.tsv.gz table.
        tool (str): the tool name (also the suffix of its per-allele columns).
        coverage_label (str): coverage token (e.g. "30x", "37x"), used as the Coverage value and bin key.

    Returns:
        dict: {bin_key: {"exact": int, "total": int, "pct": float}}
    """
    df = pd.read_table(tsv_path)
    df = df[~df["DiffFromRefRepeats: Allele: Truth"].isna()]
    if "Coverage" not in df.columns:
        df["Coverage"] = coverage_label
    df = df[df["Coverage"] == coverage_label]

    distance_column = f"SequenceEditDistance: Allele: {tool}"
    if distance_column not in df.columns or len(df) == 0:
        return {}

    # Both no-call variants, matching the plot script's exclude_no_call_loci loop. Dropping the unscored (NaN) alleles
    # shrinks the denominator but never the numerator, so the two keys report different percentages for the same loci.
    return R.score_bins(df, tool, coverage_label,
                        is_no_call=lambda d: d[distance_column].isna(),
                        is_exact=lambda d: d[distance_column] == 0)


if __name__ == "__main__":
    R.generate_rankings(__doc__, {"": compute_tool_accuracy}, "seq_rankings.json", tools=SEQUENCE_ACCURACY_TOOLS)
