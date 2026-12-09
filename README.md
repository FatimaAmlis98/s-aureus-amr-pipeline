# Antimicrobial resistance determinants across public *Staphylococcus aureus* genome assemblies

A reproducible Snakemake workflow that calls antimicrobial resistance (AMR) determinants in public *Staphylococcus aureus* RefSeq assemblies using NCBI AMRFinderPlus, then summarises their prevalence, co-occurrence, and distribution relative to *mec* carriage.

**Research question.** Which AMR determinants are present across a defined set of public *S. aureus* RefSeq assemblies, how do they co-occur, and how does the non-*mec* resistance gene complement differ between *mecA*/*mecC*-positive and *mecA*/*mecC*-negative isolates?

## Validation

The workflow is checked against four complete reference genomes with independently known methicillin status before being applied to the main cohort. Run it with `bash run_all.sh test`.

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

## Methods

**Assembly QC** (`scripts/qc_assemblies.py`). Thresholds, set in `config/config.yaml`: total length between 2.5 and 3.2 Mb, against an expected *S. aureus* chromosome of roughly 2.8 Mb, which rejects incomplete assemblies and obvious contamination; no more than 500 contigs; N50 of at least 20 kb, since highly fragmented assemblies split multi-gene cassettes such as SCC*mec* across contig boundaries; no more than 2% ambiguous bases.

All 80 assemblies passed. That is a consequence of the selection step rather than of permissive thresholds: restricting to RefSeq and excluding NCBI-flagged atypical assemblies removes most of the material the QC gate is designed to catch before it reaches the gate.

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

```bash
mamba env create -f environment.yml
conda activate s-aureus-amr

bash run_all.sh test     # 4 control genomes, about 3 minutes
bash run_all.sh main     # 80 assemblies, about 22 minutes on 4 cores

jupyter lab notebooks/01_amr_analysis.ipynb
```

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
config/
  config.yaml              QC thresholds and AMRFinderPlus parameters
  accessions_test.tsv      4 control assemblies
  accessions_main.tsv      the committed 80-assembly cohort
workflow/
  Snakefile                download, QC checkpoint, AMR calling, table building
scripts/
  select_accessions.py     deterministic BioProject-capped sampling
  download_genomes.py      NCBI Datasets retrieval plus BioSample metadata
  qc_assemblies.py         contig statistics and QC gating
  build_amr_tables.py      AMRFinderPlus output to long format and binary matrix
tests/
  test_pipeline_logic.py   N50, QC thresholds, sampling determinism, matrix builder
notebooks/
  01_amr_analysis.ipynb    prevalence, co-occurrence, mec-stratified comparison
results/                   committed summary tables and figures
data/                      untracked downloads, database and intermediates
```

## Limitations

**The cohort is a convenience sample, not a probability sample.** RefSeq assemblies reflect what has been sequenced and deposited, which is driven by outbreak investigation, reference strain curation and sequencing capacity. High-income settings and multidrug-resistant lineages are over-represented. The 85% *mecA* carriage reported above is the clearest illustration. Capping per BioProject reduces clonal duplication but residual population structure remains, so the statistical tests describe associations within this sample and should not be read as population prevalence or as causal.

**Metadata is sparse and inconsistent.** Most BioSample records carry no standardised phenotypic MRSA or MSSA label and no antimicrobial susceptibility testing data. `scripts/download_genomes.py` audits the free text for MRSA and MSSA mentions and records the outcome, including where it is absent or ambiguous, so this gap is visible in `data/raw/metadata.tsv` rather than hidden.

**Genotype is not phenotype.** Detecting a determinant or point mutation indicates genetic potential, not a measured MIC. Promoter deletions, frameshifts, transcriptional silencing and differences in permeability or efflux all mean some genotype-positive isolates test susceptible, and some genotype-negative isolates do not.

**Assembly-based calling misses unassembled sequence.** AMRFinderPlus is run on assembled contigs, not reads. Determinants split across contig boundaries, collapsed in repeats, or lost when plasmids fail to assemble will be under-called or missed. The partial *mecR1* call in USA300 is a real truncation, but partial calls elsewhere may equally reflect assembly breaks rather than biology, and the two cannot be distinguished from assemblies alone.

**Core genome genes are not acquired resistance.** As above, `tet(38)` and `mepA` are intrinsic to the species. Any aggregate burden figure that includes them is not a count of acquired determinants.
