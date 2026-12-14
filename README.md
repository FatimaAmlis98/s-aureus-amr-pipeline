# Antimicrobial resistance determinants across public *Staphylococcus aureus* genome assemblies

[![tests](https://github.com/FatimaAmlis98/s-aureus-amr-pipeline/actions/workflows/tests.yml/badge.svg)](https://github.com/FatimaAmlis98/s-aureus-amr-pipeline/actions/workflows/tests.yml)

A reproducible Snakemake workflow that calls antimicrobial resistance (AMR) determinants in public *Staphylococcus aureus* RefSeq assemblies using NCBI AMRFinderPlus, then summarises their prevalence, co-occurrence, and distribution relative to *mec* carriage.

**Research question.** Which AMR determinants are present across a defined set of public *S. aureus* RefSeq assemblies, how do they co-occur, and how does the non-*mec* resistance gene complement differ between *mecA*/*mecC*-positive and *mecA*/*mecC*-negative isolates?

## Validation

The workflow is checked against four complete reference genomes with independently known methicillin status before being applied to the main cohort. Run it with `bash run_all.sh test`.

`scripts/check_controls.py` compares the calls against the expected statuses recorded in `config/accessions_test.tsv` and exits non-zero on any mismatch, so a test run fails loudly rather than relying on the table below being checked by eye.

| Accession | Strain | Known status | Called by this workflow |
|---|---|---|---|
| GCF_000013465.1 | USA300_FPR3757 | MRSA, SCC*mec* IVa | *mecA* at 100% identity and 100% coverage; *mecR1* partial, 55.56% coverage; *mecI* absent |
| GCF_000009665.1 | Mu50 | MRSA/VISA, SCC*mec* II | *mecA*, *mecR1* and *mecI*, all complete |
| GCF_000013425.1 | NCTC 8325 | MSSA | no *mec* determinants |
| GCF_000010465.1 | Newman | MSSA | no *mec* determinants |

The positives and negatives fall where they should. The difference between the two positives is also informative rather than noise: SCC*mec* type II carries a complete class A *mec* complex, with *mecA* and both regulators intact, while SCC*mec* type IVa carries a class B complex in which an IS*1272* insertion has truncated *mecR1* and deleted *mecI*. The 55.56% coverage figure reported for *mecR1* in USA300 is that truncation, measured. Coverage and identity values therefore carry interpretable signal here, not just a pass or fail.

## Main cohort results

80 assemblies, selected as described below. All 80 passed assembly QC. 1,234 AMR determinant calls were made in total.

AMRFinderPlus curates `blaZ` and `blaPC1` as separate symbols for the same staphylococcal penicillinase, and `scripts/build_amr_tables.py` merges them into `blaZ` before anything is counted. Keeping them apart inflated the determinant total and understated beta-lactamase carriage: separately they were 46 and 11 assemblies, overlapping in 2, and merged they are 55. The merge also removes an artefact: before it, the regulator `blaI` (55) appeared more prevalent than the enzyme it regulates (46), which is not a thing that happens to a single operon. The two marginals are now equal at 55, but equal marginals are not the same set, and the operon is not uniformly intact: `blaZ` and `blaI` co-occur in 50 assemblies, five carry each without the other, phi is 0.709, and all three of *blaI*, *blaR1* and *blaZ* are called together in only 39 of 80. Partial calls at contig ends account for some of that and real operon disruption may account for the rest; this cohort cannot separate the two.

Prevalence is counted as the number of distinct assemblies carrying a determinant, not the number of calls. This matters: several genes are called more than once in a single genome, so call counts overstate prevalence. `erm(A)`, for example, produced 66 calls across 46 assemblies.

The eight most prevalent of the 76 determinants detected are shown below; the full set is in `results/amr_long.tsv` and `results/amr_matrix.tsv`.

| Determinant | Assemblies (of 80) | Prevalence |
|---|---|---|
| `tet(38)` | 80 | 100% |
| `mepA` | 80 | 100% |
| *mecA* | 68 | 85% |
| `fosB` | 65 | 81% |
| *mecR1* | 62 | 78% |
| `gyrA_S84L` | 57 | 71% |
| `blaZ` | 55 | 69% |
| `blaI` | 55 | 69% |

`tet(38)` and `mepA` are tied at 80, and `blaZ` and `blaI` are tied at 55, so the ordering within those pairs is arbitrary. Three determinants discussed below sit just outside the set: `blaR1` at 48 assemblies (60%, ninth), `erm(A)` at 46 (58%, eleventh, behind `ant(9)-Ia` at 47) and *mecI* at 40 (50%, fifteenth of 76).

Three observations worth stating plainly.

**`tet(38)` and `mepA` are present in every assembly.** Both are chromosomal efflux pumps belonging to the *S. aureus* core genome rather than acquired resistance elements; TetA(38) is tetracycline-specific and MepA is a multidrug transporter. Including them in a resistance gene burden count inflates every isolate equally. The co-occurrence analysis in figure 3 excludes determinants outside 5% to 95% prevalence, so they drop out there automatically, but they appear in figure 2 and should be read as intrinsic rather than acquired.

**The *mec* complex splits cleanly into class A and class B, and only coverage reveals it.** *mecR1* coverage is bimodal rather than graded: 40 calls at full coverage and 23 calls truncated to between 52.1% and 55.56%, which is the same truncation measured in the USA300 control. A presence/absence matrix records both as present, so the apparent gradient from *mecA* (68) through *mecR1* (62) to *mecI* (40) is an artefact of discarding the coverage column. Stratifying the 68 *mecA*-positive assemblies on the intact/truncated distinction instead gives a clean split: 40 carry an intact *mecR1* together with *mecI*, a complete class A complex; 22 carry a *mecR1* truncated to roughly half coverage and no *mecI*, the class B signature of SCC*mec* type IV elements typical of community-associated lineages; and 6 carry *mecA* with no *mecR1* call at all, which assembly-based calling cannot distinguish between a larger deletion and a contig break. No assembly carries *mecI* without an intact *mecR1*, none carries an intact *mecR1* without *mecI*, and neither gene occurs outside the *mecA*-positive set. The structural distinction seen in the two control strains therefore holds across the cohort with no discordant isolates. `scripts/mec_complex_classes.py` recomputes this from `results/amr_long.tsv` and writes `results/mec_complex_classes.tsv`.

**85% *mecA* carriage is a property of the sample, not of the species.** Methicillin resistance is nowhere near that prevalent among *S. aureus* isolates in any real population. Public genome databases over-represent outbreak investigations, reference strains and multidrug-resistant lineages, and this figure quantifies that bias rather than describing *S. aureus* epidemiology. See Limitations.

## Acquired genes versus chromosomal point mutations

AMRFinderPlus reports two different kinds of determinant under the same `AMR` element type, separated by subtype: acquired genes, and curated chromosomal point mutations. Across this cohort 76 distinct determinants were detected, and 33 of them are point mutations (32 reported as subtype `POINT` and one as `POINT_DISRUPT`, a curated frameshift). Pooling the two into one burden count therefore mixes horizontal acquisition with chromosomal substitution in roughly equal measure, and those are not comparable units.

The non-*mec* complement here excludes the whole *mec* gene complex, *mecA*, *mecB*, *mecC*, *mecR1* and *mecI*, rather than only *mecA* and *mecC*. *mecR1* and *mecI* are SCC*mec* components and are reported as acquired genes, so leaving them in adds roughly 1.5 determinants per isolate to the *mec*-positive group and almost none to the *mec*-negative group, which would inflate the comparison with parts of the element that defines it.

`scripts/determinant_classes.py` separates them and writes `results/determinant_class_summary.tsv`. Repeating the *mec*-stratified comparison on each class separately:

| Non-*mec* burden | *mec* positive (n = 68) | *mec* negative (n = 12) | Test |
|---|---|---|---|
| Acquired genes | median 10, IQR 8.0 to 11.0 | median 5, IQR 2.0 to 7.2 | U = 717.5, p = 2.8e-05, rank-biserial r = +0.759 |
| Point mutations | median 4, IQR 3.0 to 4.0 | median 3, IQR 0.0 to 4.0 | U = 497.0, p = 0.22, rank-biserial r = +0.218 |

The *aggregate* difference is carried by acquired genes: the point mutation burden does not differ between the groups. That equality is a property of the totals and not of the distribution, and reading it as evidence that point mutations are independent of genetic background would be wrong. Four of the seven determinants that survive FDR correction in figure 4 are point mutations, and they run in both directions: `gyrA_S84L`, `parC_S80Y` and `parC_E84G` are enriched in *mec*-positive assemblies while `murA_E291D` is enriched in *mec*-negative ones. Individual point mutations are therefore strongly associated with *mec* status here, which is what lineage structure looks like, and the opposing directions cancel in a per-isolate count. The acquired-gene difference is consistent with SCC*mec* being a mobile element carried by lineages that also carry other mobile resistance elements, but neither result separates acquisition from shared ancestry.

Caveats. Only 12 of the 80 assemblies are *mec* negative, so that group is small and its interquartile range correspondingly wide, and every interval and p value reported here assumes the isolates are independent, which a clonal sample is not: see Limitations. Figure 4's left panel is computed from the pooled counts in `results/amr_matrix.tsv`, so it reflects acquired genes and point mutations together: pooled, the comparison gives U = 670.0, p = 3.95e-04 and r = +0.642, with medians 14 against 6.5. The table above is the separated version, which is the one to quote. The right panel plots the ten lowest-p determinants, of which seven clear q < 0.05. All ten carry their q value on the figure, so the three that do not clear it are identifiable; there is no significance line drawn.

Figure 4's right-hand panel reports per-gene Fisher exact enrichment with Benjamini-Hochberg correction across the 71 non-*mec* determinants that are testable at this sample size. Seven survive at q < 0.05. The last two columns are the reason this section is framed the way it is:

| Determinant | *mec* positive | *mec* negative | q | Measurable in | Median distance to *mecA* |
|---|---|---|---|---|---|
| `aadD1` | 65% | 0% | 0.0011 | 8 of 44 carriers (18%) | **3.2 kb** |
| `gyrA_S84L` | 81% | 17% | 0.0011 | 30 of 55 (55%) | 31.7 kb |
| `bleO` | 62% | 0% | 0.0011 | 8 of 42 (19%) | **3.8 kb** |
| `parC_S80Y` | 60% | 0% | 0.0012 | 2 of 41 (5%) | 1,421 kb |
| `fosB` | 88% | 42% | 0.014 | 8 of 60 (13%) | 460 kb |
| `murA_E291D` | 13% | 58% | 0.019 | 2 of 9 (22%) | 696 kb |
| `parC_E84G` | 44% | 0% | 0.027 | 2 of 30 (7%) | 1,421 kb |

For comparison, the cassette's own components are measurable in every carrier: *mecR1* at 2.1 kb in 62 of 62, *mecI* at 3.9 kb in 40 of 40.

Distances are measured the shorter way round the chromosome, which is circular. Three assemblies in the cohort are single closed contigs, and without that correction a locus 696 kb from *mecA* in a 2.97 Mb genome is reported at 2.28 Mb, which is not a distance two loci can be at. The correction moved `murA_E291D` from 1,488 kb to 696 kb and `fosB` from 462 kb to 460 kb; it needs one replicon's length, so `scripts/mec_linkage.py` applies it only to single-contig assemblies and records how many values it corrected.

**Excluding the five genes of the *mec* complex is not the same as excluding SCC*mec*.** The cassette is 20 to 60 kb and its J regions carry resistance determinants of their own, so a determinant can pass a gene-level exclusion and still sit inside the element. `scripts/mec_linkage.py` measures proximity directly from the contig and coordinate columns of `results/amr_long.tsv`, and the seven split three ways.

**Two are plausibly cassette-linked.** `aadD1` is called a median 3.2 kb from *mecA* and `bleO` 3.8 kb, which is the neighbourhood of the cassette's own regulators, and both are markers of plasmid pUB110, which is integrated in the J3 region of SCC*mec* type II. Stratifying on contiguity removes the visibility confound and sharpens this: in the two closed single-contig genomes carrying `aadD1` it sits 2,045 and 4,133 bp from *mecA*, with no separate plasmid contig for it to be on, and among carriers with three contigs or fewer it is co-located in 3 of 4. So integration is the majority configuration wherever the question is resolvable at all. The honest form of the claim is that `aadD1` and `bleO` are integrated in most assemblies where that can be determined, and free or unresolvable in the rest, which is enough to make their enrichment partly an artefact of detecting the element twice rather than a second, independent signal. pUB110 exists both free and integrated, and a plasmid-borne copy is indistinguishable from a fragmented cassette in a draft assembly.

**One shows why proximity is not carriage.** `gyrA_S84L` sits a median 31.7 kb from *mecA*, inside the span quoted above, and is measurable in more of its carriers than any other of the seven, with the least contiguity bias of any row in the table. Two other *gyrA* alleles in the cohort land on the same offset: `gyrA_E88K` at a median 31,686 bp in 9 of 13 carriers and `gyrA_E88A` at 31,686 bp, the identical figure. Three independent alleles at one offset is a fact about where *gyrA* sits on the chromosome, not a property of any allele. It is also DNA gyrase: a core chromosomal gene that cannot be in SCC*mec*. The explanation is that SCC*mec* integrates at *orfX*/*rlmH*, and *gyrA* lies a short distance away on the chromosome, so "near *mecA*" and "inside the cassette" are different claims. Read the distance column with that in mind.

**Four are unlinked by any reading**: `parC_S80Y` and `parC_E84G` at 1,421 kb, `murA_E291D` at 696 kb and `fosB` at 460 kb. None is carried by the cassette, so their association with *mec* status is not an artefact of detecting SCC*mec* twice. That is a narrower statement than independence: three of the four are point mutations which, as noted above, track clonal background, so they can be lineage markers without being inside the element. `murA_E291D` runs in the opposite direction, being enriched in *mec*-negative assemblies.

**A caveat that limits all of this.** A distance can only be measured where both genes landed on one contig, and the "measurable in" column shows how rarely that is. `aadD1` is co-located with *mecA* in 8 of its 44 carriers; the cassette's own *mecR1* is co-located in 62 of 62. A gene genuinely 3.2 kb from *mecA* should behave like *mecR1*, so the 3.2 kb figure describes the assemblies where the configuration is visible rather than the modal configuration. Those assemblies are also the most contiguous in the cohort: a median of 5.5 contigs against 43 for the rest. The pUB110 conclusion rests on that measurement plus the known biology of the element, not on the measurement alone.

**The honest summary is therefore narrower than "*mec*-positive isolates carry more resistance genes" and narrower than a blanket reframing.** Two of the seven are cassette passengers, one is a chromosomal neighbour of the integration site, and four are independent. `erm(A)` and `ant(9)-Ia` are also Tn*554* markers that sit 10.9 and 11.8 kb from *mecA* and dominate figure 3, but they are **not** in the significant set here (q = 0.40 and 0.28), so they bear on the co-occurrence figure rather than on this comparison.

With 12 *mec*-negative assemblies the test has little power, so determinants absent from this list are not shown to be evenly carried; the list is a floor on what is detectable here, not a complete account.

## Figures

![Assembly QC overview](results/figures/fig1_qc_overview.png)

Figure 1. Assembly length against contig N50, and the contig-count distribution, relative to the length, N50 and contig-count thresholds. The GC and ambiguous-base gates are applied but not plotted. Every assembly in the cohort passed, so the panel documents the gates rather than discriminating between assemblies.

![AMR determinant prevalence](results/figures/fig2_gene_prevalence.png)

Figure 2. Prevalence of the 25 most prevalent of the 76 detected determinants across QC-passed assemblies, with 95% Wilson confidence intervals. Ranks 25 and 26 are tied at 14 assemblies, so the cut is arbitrary at the boundary. Colours are AMRFinderPlus's own class strings taken verbatim, and some are composite (`MACROLIDE`, `MACROLIDE/STREPTOGRAMIN` and `LINCOSAMIDE/MACROLIDE` are three separate entries), so the legend does not aggregate to a per-drug total. The intervals assume independent isolates: see Limitations.

![AMR co-occurrence](results/figures/fig3_cooccurrence_heatmap.png)

Figure 3. Pairwise phi coefficient co-occurrence matrix. 37 determinants fall in the 5% to 95% prevalence band and the 16 most prevalent of those are shown. **The three strongest coefficients on the plot are all same-element artefacts rather than findings**: `aph(3')-IIIa` with `sat4` at 0.97 (the Tn*5405*-like aminoglycoside cluster), `ant(9)-Ia` with `erm(A)` at 0.97 (Tn*554*) and `aadD1` with `bleO` at 0.90 (plasmid pUB110). *mecA*, *mecR1* and *mecI* are also included, so the strongest beta-lactam signal, *mecA* with *mecR1* at 0.78, is likewise two components of one cassette. Genes carried on one mobile element co-occur by construction; read this figure for the pairs that are not already known to be linked.

![mec-stratified comparison](results/figures/fig4_meca_comparison.png)

Figure 4. Non-*mec* determinant burden in *mecA*/*mecC*-positive against *mecA*/*mecC*-negative assemblies, by two-sided Mann-Whitney U with rank-biserial effect size, alongside per-gene Fisher exact enrichment with Benjamini-Hochberg false discovery rate correction.

## How the cohort was chosen

NCBI holds 21,172 RefSeq *S. aureus* assemblies at the time of writing. `scripts/select_accessions.py` draws a deterministic sample from these with a fixed seed, excluding assemblies NCBI flags as atypical or suppressed, keeping only one assembly per BioSample so that re-assemblies of a single isolate cannot appear twice, and capping the number taken from any single BioProject:

```
python scripts/select_accessions.py --n 80 --seed 42 --max-per-bioproject 2
```

The BioProject cap matters because a single outbreak study can contribute dozens of near-identical genomes, which would inflate apparent co-occurrence and distort the *mec*-stratified comparison. Capping reduces that effect but does not remove the underlying population structure. Two properties of the realised sample follow from it and should be stated. The cap binds hard, but at pool construction rather than at sampling: `select_accessions.py` shuffles each BioProject's eligible assemblies with the seeded generator and keeps two of them before drawing, so a modern multi-thousand-genome project contributes the same two candidates as a single-isolate submission from 2013. No two selected genomes share a BioProject, and in fact all 80 come from 80 distinct BioProjects, but that is a consequence of the cap applying at pool construction and not evidence that it was inactive. The consequence is a temporal skew: 55 of the 80 assemblies were released in 2014 and 19 in 2017 or later, making this closer to a sample of the mid-2010s deposited record than of current *S. aureus* genomes. That bears on the 85% *mecA* figure and on the gene content observed. The resulting accession list is committed as `config/accessions_main.tsv` so the cohort is fixed, and `scripts/download_genomes.py` retrieves those exact accessions rather than querying for current assemblies.

**The seed alone does not make the cohort reproducible.** Sampling is deterministic given the same candidate pool, but NCBI adds assemblies continuously, so re-running the selection at a later date draws from a larger pool and yields a different 80 genomes. The cohort in this repository is defined by the committed `config/accessions_main.tsv`, drawn on 2026-12-09 from 21,172 RefSeq assemblies, and that file is what reproduces these results. To draw a comparable sample at a later date, pass `--released-before` with a fixed cutoff.

## Methods

**Assembly QC** (`scripts/qc_assemblies.py`). Thresholds, set in `config/config.yaml`: total length between 2.5 and 3.2 Mb, against an expected *S. aureus* chromosome of roughly 2.8 Mb, which rejects incomplete assemblies and obvious contamination; no more than 500 contigs; N50 of at least 20 kb, since highly fragmented assemblies split multi-gene cassettes such as SCC*mec* across contig boundaries; no more than 2% ambiguous bases; and GC content between 32.0 and 33.5%, since *S. aureus* occupies a narrow band near 32.8% and a GC shift is a sensitive and cheap indicator of contamination or a misassigned taxon. GC is computed over the full assembly length including ambiguous bases rather than over unambiguous bases only. That matters more than it looks: at the 2% N allowance the two conventions differ by 0.67 percentage points, which is enough to move an assembly across the 33.5% ceiling, and at this cohort's observed maximum N fraction of 0.0054 they differ by 0.18 points. The reported range is therefore on the inclusive convention and is not directly comparable with a tool that excludes ambiguous bases. All thresholds are required: a missing key raises rather than skipping a gate.

All 80 assemblies passed. That is a consequence of the selection step rather than of permissive thresholds: restricting to RefSeq and excluding NCBI-flagged atypical assemblies removes most of the material the QC gate is designed to catch before it reaches the gate. Observed GC across the cohort ran from 32.61% to 33.12%, comfortably inside the gate.

**AMR calling.** AMRFinderPlus in nucleotide mode:

```
amrfinder -n <assembly.fna> -d <database> --organism Staphylococcus_aureus --plus \
          --ident_min -1 --coverage_min 0.5 --threads 2
```

`--organism Staphylococcus_aureus` enables curated screening for chromosomal point mutations such as those in *gyrA*, *parC* (also called *grlA* in the older *S. aureus* literature; AMRFinderPlus uses *parC*), *rpoB* and *fusA*, which is why `gyrA_S84L` and `parC_S80Y` appear in the results.

`--ident_min -1` is deliberate. NCBI curates a per-gene identity cutoff for many determinants in the Reference Gene Catalog, and `-1` instructs AMRFinderPlus to use that curated cutoff where one exists. Supplying any other value overrides the curation and applies a single flat threshold to every gene, which the AMRFinderPlus documentation advises against without a specific reason.

`scripts/build_amr_tables.py` filters strictly to rows where `Element type` is `AMR`, so the stress response and virulence loci reported under `--plus` do not inflate resistance counts. It writes a long-format table and a binary presence or absence matrix.

## Reproducing this

Bioconda does not provide native Windows builds of AMRFinderPlus or Snakemake. On Windows, run this inside WSL2 on the Linux filesystem, for example `~/projects/s-aureus-amr-pipeline`, and not under `/mnt/c/`. AMRFinderPlus cannot create the symlink it needs on NTFS, and BLAST becomes very slow there.

The 22 minutes is a single measurement on one Windows laptop under WSL2, with `CORES=4` and `threads: 2` per AMRFinderPlus job, so two genomes run at a time. Treat it as an order of magnitude rather than a benchmark; download time dominates the control run and varies with the network.

`environment.yml` specifies minimum versions, so a fresh install will take current releases and may call genes differently. In particular the notebook's figure 4 uses a seaborn call that is valid in the pinned 0.13 and raises from 0.14 onwards. `environment.lock.yml` pins the exact versions used for the results reported here and is the file to use when reproducing them. It was exported on linux-64 and is platform specific.

```bash
mamba env create -f environment.yml
conda activate s-aureus-amr

bash run_all.sh test     # 4 control genomes
bash run_all.sh main     # 80 assemblies, measured at 22 minutes (see below)

jupyter lab notebooks/01_amr_analysis.ipynb
```

A mode is required. `run_all.sh` with no argument exits with status 2 rather than running, because an unqualified run would send whichever accession list `config/config.yaml` points at into `results/`. A test run writes to `results_test/`, not `results/`, so verifying the controls cannot overwrite a main run's committed results and figures. One caveat remains: both modes write `data/raw/metadata.tsv`, so after a test run the main tables should be rebuilt by a main run rather than from the leftover metadata.

Each run writes `run_provenance.txt` beside its results, recording the mode, the date, the AMRFinderPlus version and the resolved database release. The database release determines the calls, so pinning the software alone does not pin the result: `amrfinder_update` always fetches the current release, and a run against a later release will not reproduce these numbers exactly.

`run_all.sh` fetches the AMRFinderPlus database on first use. If that download stalls, which is a known problem with NCBI's FTP host on some networks, fetch it with a resumable client instead and then let AMRFinderPlus index it:

```bash
mkdir -p data/amrfinder_db/<version>
cd data/amrfinder_db/<version>
wget -4 -e robots=off -c --tries=0 -r -np -nd -R "index.html*" \
  "https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/<major>/<version>/"
```

`-e robots=off` is required because NCBI's `robots.txt` blocks recursive retrieval. A file is complete when its timestamp matches the server's rather than the current time.

## Versions used for the results above

Gene calls depend on both the software and the database release, so both are recorded.

| Component | Version |
|---|---|
| AMRFinderPlus | 4.2.7 |
| AMRFinderPlus database | 2026-10-29.1 |
| NCBI Datasets CLI | 18.42.0 |
| Snakemake | 9.27.2 |
| BLAST+ | 2.17.0 |
| HMMER | 3.4 |
| Python | 3.11.18 |
| pandas | 3.1.2 |
| numpy | 2.4.6 |
| scipy | 1.17.1 |
| statsmodels | 0.15.0 |

To record these from a working install:

```bash
amrfinder --version
datasets --version
snakemake --version
readlink -f data/amrfinder_db/latest
```

## Repository layout

```
.github/workflows/
  tests.yml                CI, unit tests on every push
config/
  config.yaml              QC thresholds and AMRFinderPlus parameters
  accessions_test.tsv      4 control assemblies
  accessions_main.tsv      the committed 80-assembly cohort
workflow/
  Snakefile                download, QC checkpoint, AMR calling, table building
scripts/
  select_accessions.py     deterministic BioProject-capped sampling
  download_genomes.py      NCBI Datasets retrieval plus BioSample metadata
  qc_assemblies.py         contig statistics, GC, and QC gating
  build_amr_tables.py      AMRFinderPlus output to long format and binary matrix
  determinant_classes.py   acquired genes versus chromosomal point mutations
  mec_genes.py             the single definition of the mec complex, imported everywhere
  mec_complex_classes.py   class A versus class B complexes, from mecR1 coverage
  mec_linkage.py           distance from each determinant to mecA, for circularity checks
  metadata_completeness.py BioSample field completeness, so the README's counts are checkable
  check_controls.py        asserts control mecA status and mec complex class, exits non-zero on mismatch
run_all.sh                 the entry point; requires main or test as an argument
tests/
  test_pipeline_logic.py      N50, QC thresholds, sampling determinism, matrix builder
  test_qc_gc_and_classes.py   GC gate and the acquired/point split
  test_mec_definition.py      notebook and scripts agree on the mec complex
  test_metadata_parsing.py    both NCBI metadata schemas, and a missing report
  test_guards.py              the filters, gates and control checks that must not fail open
  test_readme_numbers.py      every number in this README, recomputed from results/
notebooks/
  01_amr_analysis.ipynb    prevalence, co-occurrence, mec-stratified comparison
results/                   committed summary tables and figures
data/                      untracked downloads, database and intermediates
environment.yml            minimum versions
environment.lock.yml       exact versions used for the reported results
CITATION.cff               citation metadata
```

## Citing this work and the tools it depends on

A `CITATION.cff` file is included, so GitHub offers a formatted citation from the sidebar.

The analysis rests entirely on software written by other people, which should be cited in any write-up that uses these results:

- **AMRFinderPlus and the Reference Gene Catalog.** Feldgarden M, Brover V, Gonzalez-Escalona N, et al. AMRFinderPlus and the Reference Gene Catalog facilitate examination of the genomic links among antimicrobial resistance, stress response, and virulence. *Scientific Reports* 2021; 11: 12728. doi:10.1038/s41598-021-91456-0
- **AMRFinderPlus database curation.** Feldgarden M, Brover V, Fedorov B, Haft DH, Prasad AB, Klimke W. Curation of the AMRFinderPlus databases: applications, functionality and impact. *Microbial Genomics* 2022; 8(6): mgen000832. doi:10.1099/mgen.0.000832
- **Snakemake.** Mölder F, Jablonski KP, Letcher B, et al. Sustainable data analysis with Snakemake. *F1000Research* 2021; 10: 33. doi:10.12688/f1000research.29032.3
- **BLAST+.** Camacho C, Coulouris G, Avagyan V, et al. BLAST+: architecture and applications. *BMC Bioinformatics* 2009; 10: 421. doi:10.1186/1471-2105-10-421
- **HMMER.** Eddy SR. Accelerated profile HMM searches. *PLoS Computational Biology* 2011; 7(10): e1002195. doi:10.1371/journal.pcbi.1002195
- **NCBI Datasets.** O'Leary NA, Cox E, Holmes JB, et al. Exploring and retrieving sequence and metadata for species across the tree of life with NCBI Datasets. *Scientific Data* 2024; 11: 732. doi:10.1038/s41597-024-03571-y

Each reference above was checked against its PubMed record on 2026-12-09. Titles, first authors, years, volumes and page numbers match, and none carried a retraction or correction notice in PubMed.

Genome assemblies were retrieved from NCBI RefSeq; the individual accessions are listed in `config/accessions_main.tsv`.

## Limitations

**The cohort is a convenience sample, not a probability sample.** RefSeq assemblies reflect what has been sequenced and deposited, which is driven by outbreak investigation, reference strain curation and sequencing capacity. High-income settings and multidrug-resistant lineages are over-represented. The 85% *mecA* carriage reported above is the clearest illustration. Capping per BioProject reduces clonal duplication but residual population structure remains, so the statistical tests describe associations within this sample and should not be read as population prevalence or as causal.

**Phenotypic metadata is sparse, and what exists is free text.** `scripts/download_genomes.py` audits each BioSample record's attributes for MRSA and MSSA mentions. Three of the 80 assemblies carry a methicillin-resistance mention in a free-text attribute, 77 carry none, and no record carries an MSSA mention or antimicrobial susceptibility testing results. None of the three mentions sits in a standardised field, so they do not constitute a phenotypic reference set against which the genotypic calls could be validated. Every *mec* assignment reported here is genotypic, with no phenotypic cross-check available from the public records. Other BioSample fields are better populated: `isolation_source` carries a real value for 60 of 80 assemblies (13 are recorded literally as `missing` and 7 are blank), and `host`, `geo_loc_name` and `collection_date` are non-empty for 74, 78 and 78 records respectively, of which 73, 76 and 66 carry a real value. `collection_date` is the weak one: twelve of its 78 non-empty values are the literal `missing`, so a reader taking non-emptiness for a date would be wrong about one record in six. `results/metadata_completeness.tsv` gives the full breakdown per field, counting blanks, the literal `missing` and other placeholder-like spellings separately. The audit column in `data/raw/metadata.tsv` makes the gap visible rather than hiding it.

**The statistical tests assume independent isolates, and these are not independent.** The Wilson intervals in figure 2 and every Fisher exact p value treat the 80 assemblies as independent draws. *S. aureus* is strongly clonal and public assemblies cluster by lineage, so the effective sample size is below 80, the confidence intervals are narrower than they should be and the p values are anticonservative. No multi-locus sequence typing or phylogenetic deduplication was performed. The BioProject cap does not address this either: it limits how many genomes one submission contributes, which is not the same as limiting how many belong to one clonal lineage, and lineages are shared across submissions. Read the significance levels as a descriptive ranking rather than as calibrated error rates.

**Partial and interrupted calls are counted as present.** 73 of the 1,234 calls fall below 90% reference coverage and 18 carry an internal stop codon, and all of them count as a determinant present in every prevalence, burden and enrichment figure above. For *mecR1* that is handled explicitly, because the truncation is the signal. Elsewhere it is not, so a determinant counted as present may be a fragment or a pseudogene.

**Genotype is not phenotype.** Detecting a determinant or point mutation indicates genetic potential, not a measured MIC. Promoter deletions, frameshifts, transcriptional silencing and differences in permeability or efflux all mean some genotype-positive isolates test susceptible, and some genotype-negative isolates do not.

**Assembly-based calling misses unassembled sequence.** AMRFinderPlus is run on assembled contigs, not reads. Determinants split across contig boundaries, collapsed in repeats, or lost when plasmids fail to assemble will be under-called or missed. The partial *mecR1* call in USA300 is a real truncation, but partial calls elsewhere may equally reflect assembly breaks rather than biology, and the two cannot be distinguished from assemblies alone.

**Core genome genes are not acquired resistance.** As above, `tet(38)` and `mepA` are intrinsic to the species. `fosB`, at 81% prevalence, is also chromosomally encoded and near-core in *S. aureus*, which makes its apparent enrichment (88% against 42%) suspect as a detection effect rather than differential carriage: a near-core gene is unlikely to be truly absent from 58% of the twelve *mec*-negative assemblies, and allelic divergence below the curated identity cutoff is the more parsimonious explanation. The 33 point mutations are also, by definition, variants of core genes, several of which behave here as lineage markers rather than as resistance determinants. The classification follows AMRFinderPlus's own element typing, which is defensible and auditable, but any aggregate burden figure that treats all of these as acquired determinants is not a count of horizontal acquisition.
