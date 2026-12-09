# Antimicrobial resistance determinants across public *Staphylococcus aureus* genome assemblies

[![tests](https://github.com/FatimaAmlis98/s-aureus-amr-pipeline/actions/workflows/tests.yml/badge.svg)](https://github.com/FatimaAmlis98/s-aureus-amr-pipeline/actions/workflows/tests.yml)

A reproducible Snakemake workflow that calls antimicrobial resistance (AMR) determinants in public *Staphylococcus aureus* RefSeq assemblies using NCBI AMRFinderPlus, then summarises their prevalence, co-occurrence, and distribution relative to *mec* carriage.

**Research question.** Which AMR determinants are present across a defined set of public *S. aureus* RefSeq assemblies, how do they co-occur, and how does the non-*mec* resistance gene complement differ between *mecA*/*mecC*-positive and *mecA*/*mecC*-negative isolates?

## Validation

The workflow is checked against four complete reference genomes with independently known methicillin status before being applied to the main cohort. Run it with `bash run_all.sh test`.

`scripts/check_controls.py` compares the calls against the expected statuses recorded in `config/accessions_test.tsv` and exits non-zero on any mismatch, so a test run fails loudly rather than relying on the table below being checked by eye.

| Accession | Strain | Known status | Called by this workflow |
|---|---|---|---|
| GCF_000013465.1 | USA300_FPR3757 | MRSA, SCC*mec* IVa | *mecA* at 100% identity and 100% coverage; *mecR1* partial, 55.6% coverage; *mecI* absent |
| GCF_000009665.1 | Mu50 | MRSA/VISA, SCC*mec* II | *mecA*, *mecR1* and *mecI*, all complete |
| GCF_000013425.1 | NCTC 8325 | MSSA | no *mec* determinants |
| GCF_000010465.1 | Newman | MSSA | no *mec* determinants |

The positives and negatives fall where they should. The difference between the two positives is also informative rather than noise: SCC*mec* type II carries a complete class A *mec* complex, with *mecA* and both regulators intact, while SCC*mec* type IVa carries a class B complex in which an IS*1272* insertion has truncated *mecR1* and deleted *mecI*. The 55.6% coverage figure reported for *mecR1* in USA300 is that truncation, measured. Coverage and identity values therefore carry interpretable signal here, not just a pass or fail.

## Main cohort results

80 assemblies, selected as described below. All 80 passed assembly QC. 1,234 AMR determinant calls were made in total.

Prevalence is counted as the number of distinct assemblies carrying a determinant, not the number of calls. This matters: several genes are called more than once in a single genome, so call counts overstate prevalence. `erm(A)`, for example, produced 66 calls across 46 assemblies.

The eight most prevalent of the 77 determinants detected are shown below; the full set is in `results/amr_long.tsv` and `results/amr_matrix.tsv`.

| Determinant | Assemblies (of 80) | Prevalence |
|---|---|---|
| `tet(38)` | 80 | 100% |
| `mepA` | 80 | 100% |
| *mecA* | 68 | 85% |
| *mecR1* | 62 | 78% |
| `gyrA_S84L` | 57 | 71% |
| `erm(A)` | 46 | 58% |
| `blaZ` | 46 | 58% |
| *mecI* | 40 | 50% |

Three observations worth stating plainly.

**`tet(38)` and `mepA` are present in every assembly.** Both are chromosomal multidrug efflux pumps belonging to the *S. aureus* core genome rather than acquired resistance elements. Including them in a resistance gene burden count inflates every isolate equally. The co-occurrence analysis in figure 3 excludes determinants outside 5% to 95% prevalence, so they drop out there automatically, but they appear in figure 2 and should be read as intrinsic rather than acquired.

**At least 28 of the 68 *mecA*-positive assemblies lack *mecI*.** The gradient from *mecA* (68) through *mecR1* (62) to *mecI* (40) is the signature of class B *mec* complexes, carried by the SCC*mec* type IV elements typical of community-associated lineages. The structural distinction seen in the two control strains is therefore present across the cohort, not an artefact of those two genomes.

**85% *mecA* carriage is a property of the sample, not of the species.** Methicillin resistance is nowhere near that prevalent among *S. aureus* isolates in any real population. Public genome databases over-represent outbreak investigations, reference strains and multidrug-resistant lineages, and this figure quantifies that bias rather than describing *S. aureus* epidemiology. See Limitations.

## Acquired genes versus chromosomal point mutations

AMRFinderPlus reports two different kinds of determinant under the same `AMR` element type, separated by subtype: acquired genes, and curated chromosomal point mutations. Across this cohort 77 distinct determinants were detected, and 32 of them are point mutations. Pooling the two into one burden count therefore mixes horizontal acquisition with chromosomal substitution in roughly equal measure, and those are not comparable units.

The non-*mec* complement here excludes the whole *mec* gene complex, *mecA*, *mecB*, *mecC*, *mecR1* and *mecI*, rather than only *mecA* and *mecC*. *mecR1* and *mecI* are SCC*mec* components and are reported as acquired genes, so leaving them in adds roughly 1.5 determinants per isolate to the *mec*-positive group and almost none to the *mec*-negative group, which would inflate the comparison with parts of the element that defines it.

`scripts/determinant_classes.py` separates them and writes `results/determinant_class_summary.tsv`. Repeating the *mec*-stratified comparison on each class separately:

| Non-*mec* burden | *mec* positive (n = 68) | *mec* negative (n = 12) | Test |
|---|---|---|---|
| Acquired genes | median 10, IQR 8.0 to 11.2 | median 5, IQR 2.0 to 7.2 | U = 718.0, p = 2.7e-05, rank-biserial r = +0.760 |
| Point mutations | median 4 | median 3 | difference negligible |

The *mec*-stratified difference is carried almost entirely by acquired genes rather than by point mutations. That is consistent with SCC*mec* being a mobile element: lineages that acquire it tend to carry other mobile resistance elements, whereas point mutations arise independently under drug exposure in any genetic background.

Two caveats. Only 12 of the 80 assemblies are *mec* negative, so that group is small and its interquartile range correspondingly wide. And figure 4 is computed from the pooled counts in `results/amr_matrix.tsv`, so it reflects acquired genes and point mutations together; the table above is the separated version. Figure 4's right-hand panel reports per-gene Fisher exact enrichment with Benjamini-Hochberg correction across roughly 75 determinants. With 12 *mec*-negative assemblies that test has very little power, so a sparse panel means the comparison cannot resolve per-gene differences at this sample size, not that no differences exist.

## Figures

![Assembly QC overview](results/figures/fig1_qc_overview.png)

Figure 1. Assembly length against contig N50, and the contig-count distribution, relative to the QC thresholds applied.

![AMR determinant prevalence](results/figures/fig2_gene_prevalence.png)

Figure 2. Prevalence of each detected determinant across QC-passed assemblies, with 95% Wilson confidence intervals, grouped by drug class.

![AMR co-occurrence](results/figures/fig3_cooccurrence_heatmap.png)

Figure 3. Pairwise phi coefficient co-occurrence matrix across determinants present in 5% to 95% of assemblies.

![mec-stratified comparison](results/figures/fig4_meca_comparison.png)

Figure 4. Non-*mec* determinant burden in *mecA*/*mecC*-positive against *mecA*/*mecC*-negative assemblies, by two-sided Mann-Whitney U with rank-biserial effect size, alongside per-gene Fisher exact enrichment with Benjamini-Hochberg false discovery rate correction.

## How the cohort was chosen

NCBI holds 21,172 RefSeq *S. aureus* assemblies at the time of writing. `scripts/select_accessions.py` draws a deterministic sample from these with a fixed seed, excluding assemblies NCBI flags as atypical, suppressed or replaced, and capping the number taken from any single BioProject:

```
python scripts/select_accessions.py --n 80 --seed 42 --max-per-bioproject 2
```

The BioProject cap matters because a single outbreak study can contribute dozens of near-identical genomes, which would inflate apparent co-occurrence and distort the *mec*-stratified comparison. Capping reduces that effect but does not remove the underlying population structure. The resulting accession list is committed as `config/accessions_main.tsv` so the cohort is fixed, and `scripts/download_genomes.py` retrieves those exact accessions rather than querying for current assemblies.

**The seed alone does not make the cohort reproducible.** Sampling is deterministic given the same candidate pool, but NCBI adds assemblies continuously, so re-running the selection at a later date draws from a larger pool and yields a different 80 genomes. The cohort in this repository is defined by the committed `config/accessions_main.tsv`, drawn on 2026-12-09 from 21,172 RefSeq assemblies, and that file is what reproduces these results. To draw a comparable sample at a later date, pass `--released-before` with a fixed cutoff.

## Methods

**Assembly QC** (`scripts/qc_assemblies.py`). Thresholds, set in `config/config.yaml`: total length between 2.5 and 3.2 Mb, against an expected *S. aureus* chromosome of roughly 2.8 Mb, which rejects incomplete assemblies and obvious contamination; no more than 500 contigs; N50 of at least 20 kb, since highly fragmented assemblies split multi-gene cassettes such as SCC*mec* across contig boundaries; no more than 2% ambiguous bases; and GC content between 32.0 and 33.5%, since *S. aureus* occupies a narrow band near 32.8% and a GC shift is a sensitive and cheap indicator of contamination or a misassigned taxon.

All 80 assemblies passed. That is a consequence of the selection step rather than of permissive thresholds: restricting to RefSeq and excluding NCBI-flagged atypical assemblies removes most of the material the QC gate is designed to catch before it reaches the gate. Observed GC across the cohort ran from 32.61% to 33.12%, comfortably inside the gate.

**AMR calling.** AMRFinderPlus in nucleotide mode:

```
amrfinder -n <assembly.fna> -d <database> --organism Staphylococcus_aureus --plus \
          --ident_min -1 --coverage_min 0.5 --threads 2
```

`--organism Staphylococcus_aureus` enables curated screening for chromosomal point mutations such as those in *gyrA*, *grlA*, *rpoB* and *fusA*, which is why `gyrA_S84L` and `parC_S80Y` appear in the results.

`--ident_min -1` is deliberate. NCBI curates a per-gene identity cutoff for many determinants in the Reference Gene Catalog, and `-1` instructs AMRFinderPlus to use that curated cutoff where one exists. Supplying any other value overrides the curation and applies a single flat threshold to every gene, which the AMRFinderPlus documentation advises against without a specific reason.

`scripts/build_amr_tables.py` filters strictly to rows where `Element type` is `AMR`, so the stress response and virulence loci reported under `--plus` do not inflate resistance counts. It writes a long-format table and a binary presence or absence matrix.

## Reproducing this

Bioconda does not provide native Windows builds of AMRFinderPlus or Snakemake. On Windows, run this inside WSL2 on the Linux filesystem, for example `~/projects/s-aureus-amr-pipeline`, and not under `/mnt/c/`. AMRFinderPlus cannot create the symlink it needs on NTFS, and BLAST becomes very slow there.

`environment.yml` specifies minimum versions, so a fresh install will take current releases and may call genes differently. `environment.lock.yml` pins the exact versions used for the results reported here and is the file to use when reproducing them. It was exported on linux-64 and is platform specific.

```bash
mamba env create -f environment.yml
conda activate s-aureus-amr

bash run_all.sh test     # 4 control genomes, about 3 minutes
bash run_all.sh main     # 80 assemblies, about 22 minutes on 4 cores

jupyter lab notebooks/01_amr_analysis.ipynb
```

A test run writes to `results_test/`, not `results/`, so verifying the controls cannot overwrite a main run's committed results and figures. One caveat remains: both modes write `data/raw/metadata.tsv`, so after a test run the main tables should be rebuilt by a main run rather than from the leftover metadata.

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
| AMRFinderPlus database | 2026-10-29.1 (798 HMMs) |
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
  check_controls.py        asserts controls match their known mecA status
tests/
  test_pipeline_logic.py   N50, QC thresholds, sampling determinism, matrix builder
  test_qc_gc_and_classes.py  GC gate and the acquired/point split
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

- **AMRFinderPlus and the Reference Gene Catalog.** Feldgarden M, Brover V, Gonzalez-Escalona N, et al. AMRFinderPlus and the Reference Gene Catalog facilitate examination of the genomic links among antimicrobial resistance, stress response, and virulence. *Scientific Reports* 2021; 11: 12728.
- **AMRFinderPlus database curation.** Curation of the AMRFinderPlus databases: applications, functionality and impact. *Microbial Genomics* 2022.
- **Snakemake.** Moelder F, Jablonski KP, Letcher B, et al. Sustainable data analysis with Snakemake. *F1000Research* 2021.
- **BLAST+.** Camacho C, Coulouris G, Avagyan V, et al. BLAST+: architecture and applications. *BMC Bioinformatics* 2009; 10: 421.
- **HMMER.** Eddy SR. Accelerated profile HMM searches. *PLoS Computational Biology* 2011; 7: e1002195.
- **NCBI Datasets.** O'Leary NA, Cooper PS, Brister JR, et al. Exploring and retrieving sequence and metadata for species across the tree of life with NCBI Datasets. *Scientific Data* 2024.

Verify author lists, volumes and page numbers against the publishers before using these in a manuscript.

Genome assemblies were retrieved from NCBI RefSeq; the individual accessions are listed in `config/accessions_main.tsv`.

## Limitations

**The cohort is a convenience sample, not a probability sample.** RefSeq assemblies reflect what has been sequenced and deposited, which is driven by outbreak investigation, reference strain curation and sequencing capacity. High-income settings and multidrug-resistant lineages are over-represented. The 85% *mecA* carriage reported above is the clearest illustration. Capping per BioProject reduces clonal duplication but residual population structure remains, so the statistical tests describe associations within this sample and should not be read as population prevalence or as causal.

**Phenotypic metadata is sparse, and what exists is free text.** `scripts/download_genomes.py` audits each BioSample record's attributes for MRSA and MSSA mentions. Three of the 80 assemblies carry a methicillin-resistance mention in a free-text attribute, 77 carry none, and no record carries an MSSA mention or antimicrobial susceptibility testing results. None of the three mentions sits in a standardised field, so they do not constitute a phenotypic reference set against which the genotypic calls could be validated. Every *mec* assignment reported here is genotypic, with no phenotypic cross-check available from the public records. Other BioSample fields are better populated: `isolation_source` carries a real value for 60 of 80 assemblies (13 are recorded literally as `missing` and 7 are blank), and `host`, `geo_loc_name` and `collection_date` are non-empty for 74, 78 and 78 records respectively, though these also contain placeholder values in places. The audit column in `data/raw/metadata.tsv` makes the gap visible rather than hiding it.

**Genotype is not phenotype.** Detecting a determinant or point mutation indicates genetic potential, not a measured MIC. Promoter deletions, frameshifts, transcriptional silencing and differences in permeability or efflux all mean some genotype-positive isolates test susceptible, and some genotype-negative isolates do not.

**Assembly-based calling misses unassembled sequence.** AMRFinderPlus is run on assembled contigs, not reads. Determinants split across contig boundaries, collapsed in repeats, or lost when plasmids fail to assemble will be under-called or missed. The partial *mecR1* call in USA300 is a real truncation, but partial calls elsewhere may equally reflect assembly breaks rather than biology, and the two cannot be distinguished from assemblies alone.

**Core genome genes are not acquired resistance.** As above, `tet(38)` and `mepA` are intrinsic to the species. Any aggregate burden figure that includes them is not a count of acquired determinants.
