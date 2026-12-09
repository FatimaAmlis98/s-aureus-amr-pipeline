"""Recompute every quantitative claim in README.md from the committed tables.

Three of the README's claims were wrong at one point while every script passed its
own tests, because nothing compared the prose to the data. This module does that:
it derives each number from results/ and asserts that the README states it. A
change to the pipeline that moves a number now fails here until the text is updated.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
MEC_COMPLEX = {"mecA", "mecB", "mecC", "mecR1", "mecI"}
META_COLS = {"accession", "mec_status", "metadata_mrsa_label",
             "total_amr_determinants", "non_mec_amr_determinants"}
INTACT_MIN_COVERAGE = 90.0


def _require(path: Path) -> Path:
    if not path.exists():
        pytest.skip(f"{path.relative_to(ROOT)} not committed in this checkout")
    return path


@pytest.fixture(scope="module")
def readme() -> str:
    return _require(ROOT / "README.md").read_text()


@pytest.fixture(scope="module")
def long_df() -> pd.DataFrame:
    return pd.read_csv(_require(ROOT / "results/amr_long.tsv"), sep="\t")


@pytest.fixture(scope="module")
def matrix_df() -> pd.DataFrame:
    return pd.read_csv(_require(ROOT / "results/amr_matrix.tsv"), sep="\t")


def _bh(pvals: np.ndarray) -> np.ndarray:
    pvals = np.asarray(pvals, dtype=float)
    n = pvals.size
    order = np.argsort(pvals)
    ranked = pvals[order] * n / np.arange(1, n + 1)
    q = np.empty(n)
    q[order] = np.minimum.accumulate(ranked[::-1])[::-1]
    return np.minimum(q, 1.0)


def test_cohort_totals(readme, long_df, matrix_df):
    assert f"{len(matrix_df)} assemblies" in readme
    assert f"{len(long_df):,} AMR determinant calls" in readme
    assert f"{long_df.gene_symbol.nunique()} determinants" in readme


def test_prevalence_table_is_the_actual_top_eight(readme, long_df, matrix_df):
    """The table claims to be the eight most prevalent. Verify that it is."""
    prevalence = long_df.groupby("gene_symbol").accession.nunique().sort_values(ascending=False)
    n = len(matrix_df)
    for gene, count in prevalence.head(8).items():
        pct = round(100 * count / n)
        bare = gene.strip("*`")
        assert any(f"| {m} | {count} | {pct}% |" in readme
                   for m in (f"`{bare}`", f"*{bare}*")), (
            f"{gene} is in the true top eight ({count}/{n}, {pct}%) "
            "but is not a row of the README table")
    ninth = prevalence.iloc[8]
    assert prevalence.iloc[7] > ninth or f"joint" in readme, (
        "eighth and ninth are tied, so 'the eight most prevalent' is ambiguous")


def test_mec_complex_classes(readme, long_df):
    def carriers(gene, intact=False):
        sub = long_df[long_df.gene_symbol == gene]
        if intact:
            sub = sub[sub.pct_coverage.astype(float) >= INTACT_MIN_COVERAGE]
        return set(sub.accession)

    mec_ac = carriers("mecA") | carriers("mecC")
    r1_intact, r1_any, mec_i = carriers("mecR1", True), carriers("mecR1"), carriers("mecI")
    class_a = len(mec_ac & r1_intact & mec_i)
    class_b = len((mec_ac - r1_intact - mec_i) & r1_any)
    only = len(mec_ac - r1_any - mec_i)

    assert len((mec_ac & r1_intact) - mec_i) == 0
    assert len((mec_ac & mec_i) - r1_intact) == 0
    assert len((mec_i | r1_intact) - mec_ac) == 0
    assert class_a + class_b + only == len(mec_ac)
    assert f"{class_a} carry an intact *mecR1* together with *mecI*" in readme
    assert f"{class_b} carry a *mecR1* truncated" in readme
    assert f"{only} carry *mecA* with no *mecR1* call" in readme


def test_point_mutation_count(readme, long_df):
    point = set(long_df.loc[long_df.subtype.astype(str).str.startswith("POINT"), "gene_symbol"])
    assert f"{len(point)} of them are point mutations" in readme


def test_acquired_burden_statistics(readme):
    summary = pd.read_csv(_require(ROOT / "results/determinant_class_summary.tsv"), sep="\t")
    pos = summary.loc[summary.mec_status == "mec_positive", "acquired_non_mec"]
    neg = summary.loc[summary.mec_status == "mec_negative", "acquired_non_mec"]
    u, p = stats.mannwhitneyu(pos, neg, alternative="two-sided")
    r = 2 * u / (len(pos) * len(neg)) - 1
    assert f"U = {u:.1f}" in readme
    assert f"r = {r:+.3f}" in readme
    assert f"median {pos.median():.0f}, IQR {pos.quantile(.25):.1f} to {pos.quantile(.75):.1f}" in readme
    assert f"(n = {len(pos)})" in readme and f"(n = {len(neg)})" in readme


def test_fisher_significant_genes_are_listed(readme, matrix_df):
    """The README used to claim this test resolved nothing. Verify what it resolves."""
    genes = [c for c in matrix_df.columns if c not in META_COLS and c not in MEC_COMPLEX]
    pos = matrix_df[matrix_df.mec_status == "mec_positive"]
    neg = matrix_df[matrix_df.mec_status == "mec_negative"]
    rows = []
    for gene in genes:
        a = int(pos[gene].sum()); c = int(neg[gene].sum())
        b, d = len(pos) - a, len(neg) - c
        if (a + c) == 0 or (b + d) == 0:
            continue
        rows.append((gene, 100 * a / len(pos), 100 * c / len(neg),
                     stats.fisher_exact([[a, b], [c, d]])[1]))
    tested = pd.DataFrame(rows, columns=["gene", "pct_pos", "pct_neg", "p"])
    tested["q"] = _bh(tested.p.values)
    assert f"across the {len(tested)} non-*mec* determinants" in readme

    significant = tested[tested.q < 0.05]
    for row in significant.itertuples():
        assert f"| `{row.gene}` | {row.pct_pos:.0f}% | {row.pct_neg:.0f}% |" in readme, (
            f"{row.gene} is FDR-significant (q={row.q:.3g}) but is not in the README table")
    assert f"Seven survive at q < 0.05" in readme, (
        f"{len(significant)} determinants are FDR-significant; the README says 'Seven'")
    assert len(significant) == 7, (
        f"{len(significant)} are now FDR-significant, so the README wording must change")


def test_low_coverage_and_internal_stop_counts(readme, long_df):
    low = int((long_df.pct_coverage.astype(float) < 90).sum())
    stops = int((long_df.method.astype(str) == "INTERNAL_STOP").sum())
    assert f"{low} of the {len(long_df):,} calls fall below 90% reference coverage" in readme
    assert f"{stops} carry an internal stop codon" in readme


def test_cohort_temporal_skew(readme):
    acc = pd.read_csv(_require(ROOT / "config/accessions_main.tsv"), sep="\t",
                      dtype=str, keep_default_na=False)
    years = acc.release_date.str[:4].astype(int)
    assert f"{int((years == 2014).sum())} of the {len(acc)} assemblies were released in 2014" in readme
    assert f"{int((years >= 2017).sum())} in 2017 or later" in readme
    assert acc.bioproject.nunique() == len(acc)
    assert f"all {len(acc)} assemblies come from {acc.bioproject.nunique()} distinct BioProjects" in readme


def test_layout_block_lists_every_test_file(readme):
    """The layout section has drifted out of date twice."""
    for path in sorted((ROOT / "tests").glob("test_*.py")):
        assert path.name in readme, (
            f"{path.name} exists but the README's repository layout does not list it")


def test_no_em_or_en_dashes(readme):
    assert "\u2014" not in readme and "\u2013" not in readme
