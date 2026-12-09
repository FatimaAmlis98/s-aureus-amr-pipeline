"""Recompute every quantitative claim in README.md from the committed tables.

Three of the README's claims were once wrong while every script passed its own
tests, because nothing compared the prose to the data. This module does that: it
derives each number from results/ and asserts that the README states it. A change
to the pipeline that moves a number fails here until the text is updated.

An audit of an earlier version of this file found twelve wrong-number mutations
that it let through, including any q value and the whole point-mutation row. Those
gaps are closed below, and the Fisher table is now checked for exactness in both
directions: every significant determinant must appear, and no row may appear that
is not significant.
"""
from __future__ import annotations

import re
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


@pytest.fixture(scope="module")
def qc_df() -> pd.DataFrame:
    return pd.read_csv(_require(ROOT / "results/qc_summary.tsv"), sep="\t")


@pytest.fixture(scope="module")
def stats_df() -> pd.DataFrame:
    return pd.read_csv(_require(ROOT / "results/determinant_class_stats.tsv"), sep="\t")


def _bh(pvals: np.ndarray) -> np.ndarray:
    pvals = np.asarray(pvals, dtype=float)
    n = pvals.size
    order = np.argsort(pvals)
    ranked = pvals[order] * n / np.arange(1, n + 1)
    q = np.empty(n)
    q[order] = np.minimum.accumulate(ranked[::-1])[::-1]
    return np.minimum(q, 1.0)


def _fisher_table(matrix_df: pd.DataFrame) -> pd.DataFrame:
    genes = [c for c in matrix_df.columns if c not in META_COLS and c not in MEC_COMPLEX]
    pos = matrix_df[matrix_df.mec_status == "mec_positive"]
    neg = matrix_df[matrix_df.mec_status == "mec_negative"]
    rows = []
    for gene in genes:
        a = int(pos[gene].sum())
        c = int(neg[gene].sum())
        b, d = len(pos) - a, len(neg) - c
        if (a + c) == 0 or (b + d) == 0:
            continue
        rows.append((gene, 100 * a / len(pos), 100 * c / len(neg),
                     stats.fisher_exact([[a, b], [c, d]])[1]))
    out = pd.DataFrame(rows, columns=["gene", "pct_pos", "pct_neg", "p"])
    out["q"] = _bh(out.p.values)
    return out.sort_values("p")


# --------------------------------------------------------------------------- totals

def test_cohort_totals(readme, long_df, matrix_df):
    assert f"{len(matrix_df)} assemblies" in readme
    assert f"{len(long_df):,} AMR determinant calls" in readme
    assert f"{long_df.gene_symbol.nunique()} determinants" in readme


def test_blaz_merge_is_applied_and_explained(readme, long_df):
    """blaPC1 is an alternate symbol for blaZ and must not be a separate column."""
    assert "blaPC1" not in set(long_df.gene_symbol), (
        "blaPC1 is still a distinct gene_symbol; the alias in build_amr_tables.py "
        "did not run, so the determinant count and beta-lactamase prevalence are wrong")
    blaz = long_df.loc[long_df.gene_symbol == "blaZ", "accession"].nunique()
    blai = long_df.loc[long_df.gene_symbol == "blaI", "accession"].nunique()
    assert f"merged they are {blaz}" in readme
    assert blaz == blai, (
        f"blaZ is {blaz} and blaI is {blai}; the README's claim that merging makes "
        "them equal no longer holds and the explanation must be rewritten")


def test_erm_a_calls_versus_assemblies(readme, long_df):
    sub = long_df[long_df.gene_symbol == "erm(A)"]
    assert f"produced {len(sub)} calls across {sub.accession.nunique()} assemblies" in readme


# ---------------------------------------------------------------------- prevalence

def test_prevalence_table_is_the_actual_top_eight(readme, long_df, matrix_df):
    prevalence = long_df.groupby("gene_symbol").accession.nunique().sort_values(ascending=False)
    n = len(matrix_df)
    for gene, count in prevalence.head(8).items():
        pct = round(100 * count / n)
        bare = gene.strip("*`")
        assert any(f"| {m} | {count} | {pct}% |" in readme
                   for m in (f"`{bare}`", f"*{bare}*")), (
            f"{gene} is in the true top eight ({count}/{n}, {pct}%) "
            "but is not a row of the README table")


def test_near_miss_ordinals(readme, long_df):
    """The README names three determinants just outside the table, with ranks."""
    prevalence = long_df.groupby("gene_symbol").accession.nunique().sort_values(ascending=False)
    ranks = {g: i for i, g in enumerate(prevalence.index, 1)}
    total = len(prevalence)
    ordinals = {9: "ninth", 10: "tenth", 11: "eleventh", 15: "fifteenth"}
    for gene in ("blaR1", "erm(A)", "mecI"):
        rank = ranks[gene]
        word = ordinals.get(rank)
        assert word is not None, f"{gene} is rank {rank}; add an ordinal word for it"
        assert word in readme, f"{gene} is {word} ({rank} of {total}) and the README does not say so"
    assert f"fifteenth of {total}" in readme


# ------------------------------------------------------------------- mec structure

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


def test_truncated_mecr1_coverage_range(readme, long_df):
    trunc = long_df[(long_df.gene_symbol == "mecR1")
                    & (long_df.pct_coverage.astype(float) < INTACT_MIN_COVERAGE)]
    lo, hi = trunc.pct_coverage.min(), trunc.pct_coverage.max()
    assert f"{len(trunc)} calls truncated to between {lo:.1f}% and {hi:.2f}%" in readme


def test_point_mutation_count(readme, long_df):
    point = set(long_df.loc[long_df.subtype.astype(str).str.startswith("POINT"), "gene_symbol"])
    assert f"{len(point)} of them are point mutations" in readme


# ------------------------------------------------------------------------ burdens

@pytest.mark.parametrize("klass", ["acquired", "point"])
def test_burden_statistics_both_classes(readme, stats_df, klass):
    """Earlier this checked only the positive group of the acquired row."""
    row = stats_df.loc[stats_df.determinant_class == klass].iloc[0]
    assert f"U = {row.mann_whitney_u:.1f}" in readme
    assert f"r = {row.rank_biserial_r:+.3f}" in readme
    for side in ("positive", "negative"):
        median = row[f"median_mec_{side}"]
        lo, hi = row[f"iqr_low_mec_{side}"], row[f"iqr_high_mec_{side}"]
        assert f"median {median:.0f}, IQR {lo:.1f} to {hi:.1f}" in readme, (
            f"{klass} {side}: median {median:.0f}, IQR {lo:.1f} to {hi:.1f} is not in the README")
    assert f"(n = {int(row.n_mec_positive)})" in readme
    assert f"(n = {int(row.n_mec_negative)})" in readme


@pytest.mark.parametrize("klass", ["acquired", "point"])
def test_burden_p_values(readme, stats_df, klass):
    p = float(stats_df.loc[stats_df.determinant_class == klass, "p_value"].iloc[0])
    candidates = [f"p = {p:.1e}", f"p = {p:.2g}", f"p = {p:.2f}", f"p = {p:.3g}"]
    assert any(c in readme for c in candidates), (
        f"{klass} p value is {p:.4g}; none of {candidates} appears in the README")


# ------------------------------------------------------------------------- Fisher

def test_fisher_table_is_exact_in_both_directions(readme, matrix_df):
    """Every significant determinant must be listed, and nothing else may be."""
    tested = _fisher_table(matrix_df)
    assert f"across the {len(tested)} non-*mec* determinants" in readme

    significant = tested[tested.q < 0.05]
    counts = {1: "One", 2: "Two", 3: "Three", 4: "Four", 5: "Five",
              6: "Six", 7: "Seven", 8: "Eight", 9: "Nine", 10: "Ten"}
    assert f"{counts[len(significant)]} survive at q < 0.05" in readme

    listed = set(re.findall(r"^\| `([^`]+)` \| \d+% \| \d+% \| [\d.]+ \|", readme, re.M))
    expected = set(significant.gene)
    assert listed == expected, (
        f"README Fisher table lists {sorted(listed)}; FDR-significant set is {sorted(expected)}")

    for row in significant.itertuples():
        q = f"{row.q:.4f}".rstrip("0") if row.q < 0.01 else f"{row.q:.3f}".rstrip("0")
        line = f"| `{row.gene}` | {row.pct_pos:.0f}% | {row.pct_neg:.0f}% | {q}"
        assert line in readme, (
            f"expected row {line!r} for q={row.q:.6f}; the README's q column disagrees")


def test_linkage_numbers_quoted_in_the_readme(readme):
    """The circularity argument rests on measured distances, so check them."""
    linkage = pd.read_csv(_require(ROOT / "results/mec_linkage.tsv"), sep="\t")
    by_gene = linkage.set_index("gene_symbol")
    for gene in ("aadD1", "bleO"):
        kb = float(by_gene.loc[gene, "median_distance_bp"]) / 1000.0
        assert f"{kb:.1f} kb" in readme, (
            f"{gene} median distance from mecA is {kb:.1f} kb and the README does not say so")
    for gene, label in (("mecR1", "*mecR1*"), ("mecI", "*mecI*")):
        kb = float(by_gene.loc[gene, "median_distance_bp"]) / 1000.0
        assert f"{label} {kb:.1f} kb" in readme


# --------------------------------------------------------------------- QC and meta

def test_gc_range(readme, qc_df):
    assert f"{qc_df.gc_percent.min():.2f}% to {qc_df.gc_percent.max():.2f}%" in readme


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
    assert f"all {len(acc)} come from {acc.bioproject.nunique()} distinct BioProjects" in readme


# ---------------------------------------------------------------- figure captions

def test_figure_caption_counts(readme, long_df, matrix_df):
    n = len(matrix_df)
    prevalence = long_df.groupby("gene_symbol").accession.nunique()
    in_band = int(((prevalence / n >= 0.05) & (prevalence / n <= 0.95)).sum())
    assert f"{in_band} determinants fall in the 5% to 95% prevalence band" in readme
    assert f"of the {long_df.gene_symbol.nunique()} detected determinants" in readme


def test_validation_table_matches_the_committed_control_run(readme):
    """The validation table is the repository's load-bearing claim; check it."""
    long_df = pd.read_csv(_require(ROOT / "results_test/amr_long.tsv"), sep="\t")
    usa300 = long_df[long_df.accession == "GCF_000013465.1"]
    mecr1 = usa300.loc[usa300.gene_symbol == "mecR1", "pct_coverage"]
    assert len(mecr1) == 1, "expected exactly one mecR1 call in USA300"
    assert f"{mecr1.iloc[0]:.2f}% coverage" in readme
    assert usa300.loc[usa300.gene_symbol == "mecI"].empty, "USA300 should carry no mecI"
    mu50 = long_df[long_df.accession == "GCF_000009665.1"]
    for gene in ("mecA", "mecR1", "mecI"):
        calls = mu50[mu50.gene_symbol == gene]
        assert len(calls) >= 1, f"Mu50 should carry {gene}"
        assert calls.pct_coverage.min() >= INTACT_MIN_COVERAGE, f"Mu50 {gene} should be complete"


# -------------------------------------------------------------------- layout, prose

def test_layout_block_lists_every_test_file(readme):
    for path in sorted((ROOT / "tests").glob("test_*.py")):
        assert path.name in readme, (
            f"{path.name} exists but the README's repository layout does not list it")


def test_layout_block_lists_every_script(readme):
    """The layout block has drifted three times, twice for scripts/."""
    for path in sorted((ROOT / "scripts").glob("*.py")):
        assert path.name in readme, (
            f"{path.name} exists but the README's repository layout does not list it")


def test_no_em_or_en_dashes(readme):
    assert "—" not in readme and "–" not in readme
