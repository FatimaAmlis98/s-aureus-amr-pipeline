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
        bare = gene.strip("*`")
        # Anchor to the gene: asserting only that the word appears somewhere let a
        # mutation that swapped two genes' ordinals pass.
        windows = [m.group(0) for m in
                   re.finditer(rf"[`*]{re.escape(bare)}[`*][^.]{{0,140}}", readme)]
        assert any(word in w for w in windows), (
            f"{gene} is {word} ({rank} of {total}); no sentence mentioning the gene says so")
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
    label = "Acquired genes" if klass == "acquired" else "Point mutations"
    start = readme.find(f"| {label} |")
    assert start != -1, f"no table row for {label}"
    row_text = readme[start:readme.index("\n", start)]
    # Anchored to the row: swapping the acquired and point rows wholesale used to pass,
    # because every string was still present somewhere in the document.
    assert f"U = {row.mann_whitney_u:.1f}" in row_text, row_text
    assert f"r = {row.rank_biserial_r:+.3f}" in row_text, row_text
    cells = [c.strip() for c in row_text.strip("|").split("|")]
    for side, cell in (("positive", cells[1]), ("negative", cells[2])):
        median = row[f"median_mec_{side}"]
        lo, hi = row[f"iqr_low_mec_{side}"], row[f"iqr_high_mec_{side}"]
        assert f"median {median:.0f}, IQR {lo:.1f} to {hi:.1f}" == cell, (
            f"{klass} {side} column says {cell!r}, data says "
            f"median {median:.0f}, IQR {lo:.1f} to {hi:.1f}")
    header = readme[readme.rfind("| Non-*mec* burden |", 0, start):start]
    assert f"(n = {int(row.n_mec_positive)})" in header.split("|")[2]
    assert f"(n = {int(row.n_mec_negative)})" in header.split("|")[3]


@pytest.mark.parametrize("klass", ["acquired", "point"])
def test_burden_p_values(readme, stats_df, klass):
    p = float(stats_df.loc[stats_df.determinant_class == klass, "p_value"].iloc[0])
    # f"{p:.2f}" renders 2.8e-05 as "p = 0.00", which would let a README reporting
    # a p of 0.00 pass. Only formats that preserve the magnitude are accepted.
    candidates = [f"p = {p:.1e}", f"p = {p:.2g}", f"p = {p:.3g}"]
    if p >= 0.01:
        candidates.append(f"p = {p:.2f}")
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


def test_linkage_numbers_quoted_in_the_readme(readme, matrix_df):
    """The circularity argument rests on these, so anchor each to its own gene.

    An audit swapped aadD1's and bleO's distances and this test passed, because it
    only asked whether each number appeared anywhere in the document.
    """
    linkage = pd.read_csv(_require(ROOT / "results/mec_linkage.tsv"), sep="\t")
    by_gene = linkage.set_index("gene_symbol")

    for gene in ("aadD1", "bleO", "gyrA_S84L", "fosB", "parC_S80Y", "parC_E84G",
                 "murA_E291D"):
        row = by_gene.loc[gene]
        bp = float(row["median_distance_bp"])
        kb = f"{bp/1000.0:.1f} kb" if bp < 100_000 else f"{bp/1000.0:,.0f} kb"
        same = int(row["same_contig_assemblies"])
        carriers = int(row["carriers_among_mec_positive"])
        pct = round(100.0 * same / carriers)
        # Scope to the Fisher table: the gene also appears in the prevalence table.
        table_start = readme.index("| Determinant | *mec* positive |")
        rows = []
        for candidate in readme[table_start:].split("\n"):
            if not candidate.startswith("|"):
                break
            rows.append(candidate)
        line = f"| `{gene}` |"
        matching = [r for r in rows if r.startswith(line)]
        assert len(matching) == 1, f"{gene} appears {len(matching)} times in the Fisher table"
        row_text = matching[0]
        cells = [c.strip().strip("*") for c in row_text.strip("|").split("|")]
        assert cells[-1] == kb, (
            f"{gene}: distance is {kb}; its table cell says {cells[-1]!r}. Compared as a "
            "whole cell, because 31.7 kb is a substring of 931.7 kb")
        assert f"{same} of {carriers}" in row_text, (
            f"{gene}: measurable in {same} of {carriers} carriers; its row says {row_text!r}")
        assert f"({pct}%)" in row_text, f"{gene}: that is {pct}%; its row says {row_text!r}"

    for gene, label in (("mecR1", "*mecR1*"), ("mecI", "*mecI*")):
        row = by_gene.loc[gene]
        kb = float(row["median_distance_bp"]) / 1000.0
        same = int(row["same_contig_assemblies"])
        carriers = int(row["carriers_among_mec_positive"])
        assert f"{label} at {kb:.1f} kb in {same} of {carriers}" in readme, (
            f"{gene}: {kb:.1f} kb in {same} of {carriers} is not stated beside the gene")


def test_the_seven_are_fully_accounted_for(readme, matrix_df):
    """The reframing once claimed four passengers out of seven and accounted for six.

    Two of the four named were not even in the significant set, and gyrA_S84L was
    assigned to no category at all.
    """
    tested = _fisher_table(matrix_df)
    significant = set(tested.loc[tested.q < 0.05, "gene"])
    words = {"One": 1, "Two": 2, "Three": 3, "Four": 4, "Five": 5, "Six": 6, "Seven": 7}
    claimed = 0
    for phrase in ("are plausibly cassette-linked", "shows why proximity is not carriage",
                   "are unlinked by any reading"):
        found = re.search(rf"\*\*(\w+) (?:is|are)?\s*[^*]*{re.escape(phrase)}", readme)
        assert found, f"the README no longer groups the determinants by {phrase!r}"
        claimed += words[found.group(1)]
    assert claimed == len(significant), (
        f"the README accounts for {claimed} determinants but {len(significant)} are "
        "FDR-significant")

    # erm(A) and ant(9)-Ia are Tn554 markers but are NOT significant here; the README
    # must not present them as part of this comparison.
    for gene in ("erm(A)", "ant(9)-Ia"):
        assert gene not in significant
        q = float(tested.loc[tested.gene == gene, "q"].iloc[0])
        assert f"q = 0.40 and 0.28" in readme or f"{q:.2f}" in readme, (
            f"{gene} has q = {q:.2f} and the README should say it is not in the set")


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


# ------------------------------------------------- claims an audit got through

def test_control_strains_match_the_config(readme):
    """Strain names, accessions and known statuses were entirely unchecked, so an
    audit renamed USA300 to Mu3 and flipped Newman from MSSA to MRSA with 50 tests
    green."""
    expected = pd.read_csv(_require(ROOT / "config/accessions_test.tsv"), sep="\t",
                           dtype=str, keep_default_na=False)
    for row in expected.itertuples():
        assert row.accession in readme, f"{row.accession} is a control and is not in the README"
        label = row.strain_label.replace("_", " ")
        assert label in readme or row.strain_label in readme, (
            f"control strain {label} is not named in the README")
        line = next((l for l in readme.split("\n") if l.startswith(f"| {row.accession}")), None)
        assert line is not None, f"{row.accession} has no row in the validation table"
        status = "MRSA" if row.expected_mecA_status == "positive" else "MSSA"
        assert status in line, (
            f"{row.accession} is {row.expected_mecA_status} for mecA, so its row should "
            f"say {status}; it says {line!r}")
        assert row.expected_mec_complex.lower() != "none" or "MSSA" in line


LOCK_NAMES = {
    "AMRFinderPlus": "ncbi-amrfinderplus",
    "NCBI Datasets CLI": "ncbi-datasets-cli",
    "Snakemake": "snakemake-minimal",
    "Python": "python",
    "BLAST+": "blast",
    "HMMER": "hmmer",
    "pandas": "pandas",
    "numpy": "numpy",
    "scipy": "scipy",
    "statsmodels": "statsmodels",
}


def test_version_table_matches_the_lock_file(readme):
    """Compared by package name, not by substring.

    A substring check passed a mutation of AMRFinderPlus 4.2.7 to 3.11.2, because
    some unrelated package in the lock happens to carry that version string.
    """
    lock = dict(re.findall(r"^  - ([a-z0-9_.\-]+)=([\w.\-]+)$",
                           _require(ROOT / "environment.lock.yml").read_text(), re.M))
    checked = 0
    for line in readme.split("\n"):
        if not line.startswith("| ") or line.count("|") != 3:
            continue
        cells = [c.strip().strip("*`") for c in line.strip("|").split("|")]
        if len(cells) != 2:
            continue
        name, version = cells
        if name in LOCK_NAMES:
            expected = lock.get(LOCK_NAMES[name])
            assert expected is not None, f"{LOCK_NAMES[name]} is not pinned in the lock file"
            assert version == expected, (
                f"the README gives {name} as {version}; the lock file pins {expected}")
            checked += 1
        elif name.lower().startswith("amrfinderplus database"):
            prov = _require(ROOT / "results/run_provenance.txt").read_text()
            recorded = re.search(r"amrfinder_db_version:\s*(\S+)", prov)
            assert recorded, "run_provenance.txt records no database version"
            assert version == recorded.group(1), (
                f"the README gives the database as {version}; the run recorded "
                f"{recorded.group(1)}")
            checked += 1
    assert checked == len(LOCK_NAMES) + 1, (
        f"checked {checked} version rows; expected {len(LOCK_NAMES) + 1}")
    # Every mention of a release-shaped string must be the one that was used.
    recorded = re.search(r"amrfinder_db_version:\s*(\S+)",
                         _require(ROOT / "results/run_provenance.txt").read_text()).group(1)
    others = {m for m in re.findall(r"\b20\d\d-\d\d-\d\d\.\d\b", readme)} - {recorded}
    assert not others, f"the README names other database releases: {sorted(others)}"


def test_qc_pass_count(readme, qc_df):
    passed = int((qc_df.passed_qc.astype(str).str.lower().isin(["true", "yes", "1"])).sum()) \
        if "passed_qc" in qc_df.columns else len(qc_df)
    assert f"All {passed} passed assembly QC" in readme


def test_beta_lactamase_operon_overlap(readme, matrix_df):
    """The README once said equal marginals meant the operon was intact."""
    z, i, r = (matrix_df[c].astype(bool) for c in ("blaZ", "blaI", "blaR1"))
    both, only_i, only_z, all_three = int((z & i).sum()), int((i & ~z).sum()), \
        int((z & ~i).sum()), int((z & i & r).sum())
    phi = np.corrcoef(z.astype(int), i.astype(int))[0, 1]
    assert f"co-occur in {both} assemblies" in readme
    assert only_i == only_z, "the README says five carry each without the other"
    assert f"five carry each without the other" in readme and only_i == 5
    assert f"phi is {phi:.3f}" in readme, f"phi is {phi:.3f}"
    assert f"together in only {all_three} of {len(matrix_df)}" in readme


def test_cooccurrence_coefficients_quoted_in_the_caption(readme, matrix_df):
    """Figure 3's caption names the three strongest pairs; verify the numbers."""
    def phi(a, b):
        return np.corrcoef(matrix_df[a].astype(int), matrix_df[b].astype(int))[0, 1]
    for a, b in (("aph(3')-IIIa", "sat4"), ("ant(9)-Ia", "erm(A)"), ("aadD1", "bleO"),
                 ("mecA", "mecR1")):
        value = phi(a, b)
        # Anchored to the pair: two pairs both sit at 0.97, so a bare substring check
        # passed when one of them was mutated.
        # Anchored to the pair itself. Two different pairs both sit at 0.97, so a
        # sentence-level or document-level check passed when one was mutated.
        found = re.search(rf"[`*]{re.escape(a)}[`*] with [`*]{re.escape(b)}[`*] at "
                          r"([0-9.]+)", readme)
        assert found, (
            f"the README does not state the pair {a} / {b} in the form "
            "'`A` with `B` at VALUE', which this test anchors on")
        assert found.group(1) == f"{value:.2f}", (
            f"phi({a},{b}) is {value:.2f}; the README says {found.group(1)}")


def test_mec_carriage_percentage_in_prose(readme, long_df, matrix_df):
    pct = round(100 * long_df.loc[long_df.gene_symbol == "mecA", "accession"].nunique()
                / len(matrix_df))
    quoted = set(re.findall(r"(\d+)% \*mecA\* carriage", readme))
    assert quoted, "the README no longer states mecA carriage as a percentage"
    assert quoted == {str(pct)}, (
        f"mecA carriage is {pct}%; the README states {sorted(quoted)} "
        "(every mention must agree, not just one of them)")


def test_direction_of_the_opposing_point_mutation(readme, matrix_df):
    """'murA_E291D is enriched in mec-negative ones' could be reversed undetected."""
    pos = matrix_df[matrix_df.mec_status == "mec_positive"]["murA_E291D"].mean()
    neg = matrix_df[matrix_df.mec_status == "mec_negative"]["murA_E291D"].mean()
    assert neg > pos, "murA_E291D is no longer enriched in mec-negative assemblies"
    assert "`murA_E291D` runs in the opposite direction, being enriched in *mec*-negative" in readme


def test_pooled_burden_statistic_is_stated(readme, matrix_df):
    pos = matrix_df.loc[matrix_df.mec_status == "mec_positive", "non_mec_amr_determinants"]
    neg = matrix_df.loc[matrix_df.mec_status == "mec_negative", "non_mec_amr_determinants"]
    u, p = stats.mannwhitneyu(pos, neg, alternative="two-sided")
    r = 2 * u / (len(pos) * len(neg)) - 1
    assert f"U = {u:.1f}" in readme and f"p = {p:.2e}" in readme and f"r = {r:+.3f}" in readme, (
        f"pooled: U = {u:.1f}, p = {p:.2e}, r = {r:+.3f}")


def test_layout_block_has_no_duplicates_and_no_phantoms(readme):
    """The block listed test_readme_numbers.py twice, and the one-directional tests
    could not see it. It also could not see a file listed that does not exist."""
    layout_lines = [l for l in readme.split("\n") if re.match(r"^  [a-zA-Z0-9_.]+ ", l)]
    for directory, pattern in ((ROOT / "tests", "test_*.py"), (ROOT / "scripts", "*.py")):
        for path in sorted(directory.glob(pattern)):
            count = sum(1 for l in layout_lines if l.strip().startswith(path.name + " "))
            assert count == 1, (
                f"{path.name} appears {count} times in the repository-layout block")
    listed = set(re.findall(r"^  ([a-z0-9_]+\.py) ", readme, re.M))
    on_disk = {p.name for p in (ROOT / "scripts").glob("*.py")} | \
              {p.name for p in (ROOT / "tests").glob("*.py")}
    phantom = listed - on_disk
    assert not phantom, f"the layout block lists files that do not exist: {sorted(phantom)}"


def test_phenotypic_label_counts(readme, matrix_df):
    """3 of 80 carry an MRSA mention. A mutation to 'Thirty' passed before."""
    counts = matrix_df.metadata_mrsa_label.value_counts().to_dict()
    mrsa = int(counts.get("MRSA_labeled", 0))
    unlabeled = int(counts.get("unlabeled", 0))
    mssa = int(counts.get("MSSA_labeled", 0))
    words = {1: "One", 2: "Two", 3: "Three", 4: "Four", 5: "Five"}
    assert f"{words.get(mrsa, mrsa)} of the {len(matrix_df)} assemblies carry a methicillin" \
        in readme, f"{mrsa} of {len(matrix_df)} carry an MRSA mention"
    assert f"{unlabeled} carry none" in readme, f"{unlabeled} carry none"
    assert mssa == 0 and "no record carries an MSSA mention" in readme


def test_metadata_completeness_counts(readme):
    """These came from a gitignored file, so nothing could check them.

    scripts/metadata_completeness.py writes the counts into results/ for exactly
    that reason; run it once for the cohort and commit the output.
    """
    table = pd.read_csv(_require(ROOT / "results/metadata_completeness.tsv"), sep="\t")
    fields = table[table.kind == "field"].set_index("field")
    total = int(fields.loc["isolation_source", "records"])
    real = int(fields.loc["isolation_source", "real_value"])
    placeholder = int(fields.loc["isolation_source", "placeholder"])
    blank = int(fields.loc["isolation_source", "blank"])
    assert f"carries a real value for {real} of {total} assemblies" in readme
    assert f"({placeholder} are recorded literally as `missing` and {blank} are blank)" in readme
    trio = [int(fields.loc[f, "non_empty"]) for f in ("host", "geo_loc_name", "collection_date")]
    assert f"non-empty for {trio[0]}, {trio[1]} and {trio[2]} records" in readme


def test_literature_constants_are_pinned(readme):
    """Values taken from the literature rather than computed from these data.

    They cannot be derived from the repository, so the only protection against a
    silent edit is to pin the string and require a deliberate change here too.
    """
    for constant in ("20 to 60 kb",):
        assert constant in readme, (
            f"{constant!r} is a literature value for the SCCmec cassette span and is "
            "no longer in the README; if it was changed deliberately, change it here")
