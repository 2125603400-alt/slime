[README.md](https://github.com/user-attachments/files/36456437/README.md)
Slime moulds and their bacterial communities

**Do closely related slime moulds host similar bacterial communities?** The six hosts from study A cluster together in both trees, but their closest partners often differ.

<img width="1000" height="758" alt="download" src="https://github.com/user-attachments/assets/38764606-2d63-459f-a3c9-eb23adda62c5" />


**Follow sample 07.** On the host tree, *Dictyostelium citrinum* (07) pairs with *D. discoideum* (08). Its bacterial community clusters first with *Dictyostelium* sp. (09). Samples 07 and 09 were collected at the same site, so local conditions could also contribute to their similarity.

**Across all 13 samples**, the trees showed no stronger agreement than expected when labels were shuffled within each study (CID = 0.605, exact *p* = 0.620). Branches show grouping only. Their lengths do not measure genetic distance.

Study A comprises six plasmodial samples from [PRJNA600342](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA600342). Study B comprises seven fruiting-body samples from [PRJNA641140](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA641140). Host group and study coincide, which limits our ability to separate host effects from differences in sampling and sequencing.

## Repository layout

```text
.
├── README.md
├── host-community.svg    Comparison shown above
├── script/
│   ├── 01_reads.R       Check paired inputs or rebuild sequence tables
│   ├── 02_community.R   Calculate diversity, distances and trees
│   ├── 03_tests.py      Test within studies and collection sites
│   ├── cid.py           Score splits and count equivalent permutations
│   ├── 04_figures.R     Draw three figures and write the summary
│   ├── 05_global.py     Enumerate unrestricted label assignments
│   └── 06_support.R     Recount reference-tree bootstrap support
├── data/                Local inputs
├── figures/             Generated graphics
└── report/              Generated tables, summary and checkpoints
```

The repository includes analysis code, this guide, its SVG illustration and Git ignore rules. Each local directory contains a single .gitignore placeholder. Keep all research materials outside version control.

## Before running

Use R with **ape** and **vegan**, plus **dada2** from Bioconductor for step 01. Use Python 3.10 or later with **NumPy** and **SciPy**. The checkpoint analysis was run with R 4.4.3, ape 5.8-1, vegan 2.7-3, Python 3.12, NumPy 2.3.5 and SciPy 1.18.1. Run commands from the repository root with Rscript and python on your PATH.

Both routes require the following local files. Obtain the project-specific sample key and host topology separately from the study author. BioProject downloads alone do not specify the selected subset or its mapping to the host tree.

| Local path | Required format |
| --- | --- |
| data/samples.csv | UTF-8 CSV with headers **ID, SRR, host, family, project, BioSample, location**. Use unique run accessions. IDs 1–6 belong to A and 7–13 to B. Keep the original ID mapping because sensitivity tests refer to specific tips. Quote fields containing commas. Identical location strings define a site in B. |
| data/host.nwk | One rooted Newick topology ending in a semicolon. Use integer tips 1 through 13 without leading zeros, branch lengths, internal labels or comments. The two root subtrees must separate A and B. |

The host topology is a taxonomic hypothesis informed by a separate eight-reference 18S analysis. It does not represent a sequence-based inference for all 13 samples. The archive records which samples were used. The original rationale for choosing individual replicates remains uncertain.

## Run the analysis

Choose **one** input route, then continue with the common steps. Use a fresh working copy for each run to avoid retaining outputs from an earlier analysis.

### Route A · Start with reads

Place both mates of each selected run in **data/raw/** using the accession followed by **_1.fastq.gz** and **_2.fastq.gz**. Place the SILVA NR99 v138.2 DADA2 training set (silva_nr99_v138.2_toGenus_trainset.fa.gz) at **data/train.fa.gz**. Check the file paths before starting the slower build.

```sh
Rscript script/01_reads.R check
Rscript script/01_reads.R build
Rscript script/02_community.R rebuilt
```

Step 01 writes to **report/checkpoint/** and refuses to overwrite a populated directory. It processes the two amplicon regions separately. For A it compares reverse trims of 20 and 21 bases. B is held fixed. Reclassification can vary with software and reference versions. Record the versions when comparing a fresh build with archived results.

### Route B · Start with archived intermediates

Put a matched set of eight files in **data/checkpoint/**. Keep this directory separate from newly built checkpoints.

| Files | Contents |
| --- | --- |
| A20.rds, A21.rds, B.rds | Non-chimeric count matrices with run accessions as row names and full ASV sequences as column names |
| A20.csv, A21.csv, B.csv | Tracking tables with sample, input, filtered, merged and nonchim columns |
| tax20.rds, tax21.rds | Taxonomy matrices for the corresponding A and B combination, keyed by sequence with Phylum, Class, Order, Family and Genus columns |

```sh
Rscript script/02_community.R saved
```

### Common steps

```sh
python script/03_tests.py
Rscript script/04_figures.R
```

Open **report/summary.md** first. Trace each result through the files below.

| Question | Output |
| --- | --- |
| How many reads survived processing? | report/tracking.csv, report/trim_tracking.csv, report/summary.csv |
| How diverse was each sample? | report/alpha.csv includes ASV and grouped diversity plus means from 100 rarefactions to the minimum depth |
| Which taxa contributed most? | report/groups.csv, report/composition_pct.csv, report/simkaniaceae.csv and figures/01_composition.png |
| How did the libraries cluster? | report/bray_*.csv, report/nmds.csv, report/trees.csv, figures/02_nmds.png and figures/03_trees.png |
| How sensitive was the comparison? | report/tests.csv gives observed distance, strict lower counts, ties, assignment totals and inclusive lower-tail probabilities |

The baseline uses counts, Bray–Curtis dissimilarities and Ward.D2 clustering. Average linkage, relative abundances and named genera alone provide sensitivity checks. Unassigned labels pool sequences at the nearest available higher rank. Do not interpret these pools as identified genera. Pruning removes tips from an existing tree, whereas reclustering repeats the analysis after excluding libraries.

### Optional analyses

```sh
python script/05_global.py
Rscript script/06_support.R
```

Step 05 uses four workers and can take several minutes. It writes **report/global.csv**. Step 06 independently reads **data/core8_fit.rds**, an archived R object whose **bs** element contains bootstrap trees with accession-labelled tips. It writes **report/support.csv**. This step recounts support on existing trees and does not infer the original reference alignment or tree.

## Interpreting the tests

Clustering information distance (CID) decreases as the two unrooted trees share more information. The code matches internal splits by maximising mutual information and counts ties within a tolerance of 1e-10. Each exact probability divides the number of distances at or below the observed value by the number of permissible assignments.

Use **20_counts_ward.D2** in **report/tests.csv** for the main within-project comparison. **A_and_B_by_site** further limits exchanges in B to samples from the same site. The unrestricted test lets labels cross projects, so it can also detect separation between studies. These tests answer different questions
