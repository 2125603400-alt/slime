Slime moulds and their bacterial communities

Do closely related slime moulds host similar bacterial communities? Across the two trees, the six hosts from study A stay grouped together, though their nearest neighbours often differ.

<img width="1000" height="758" alt="download" src="https://github.com/user-attachments/assets/3594c2b8-4e79-40d5-83ea-e307dba4f86d" />

Follow sample 07. On the host tree, Dictyostelium citrinum (07) pairs with D. discoideum (08), while its bacterial community clusters first with Dictyostelium sp. (09). Samples 07 and 09 came from the same site, pointing to a local environmental effect.

Across all 13 samples, within-study label permutations showed no stronger agreement than chance (CID = 0.605, exact p = 0.620). Branch lengths only show tree hierarchy, not genetic distance.

Study A covers six plasmodial libraries from PRJNA600342, and study B covers seven fruiting-body libraries from PRJNA641140. Because host clade, life stage, collection site, and sequencing setup all differ between the two studies, host effects are confounded with study differences.

Repository layout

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

This repo contains the analysis scripts, this README, the SVG diagram, and .gitignore files. Local folders (data/, figures/, report/) each have a .gitignore placeholder so raw data and outputs stay out of git.

Before running

You will need R with ape and vegan (plus dada2 from Bioconductor if running step 01), and Python 3.10+ with NumPy and SciPy. I ran the checkpoint analysis with R 4.4.3, ape 5.8-1, vegan 2.7-3, Python 3.12, NumPy 2.3.5, and SciPy 1.18.1. Run all commands from the repo root with Rscript and python on your PATH.

Both routes expect two local files that are not part of the BioProject downloads—ask the author for the sample key and host tree for this subset:

Local path

Required format

data/samples.csv

UTF-8 CSV with headers ID, SRR, host, family, project, BioSample, location. Run accessions must be unique. IDs 1–6 are study A; 7–13 are study B. Keep the original IDs since sensitivity checks target specific tips. Quote strings with commas. Matching location strings in B define a site.

data/host.nwk

Single rooted Newick tree ending with ;. Use integer tips 1–13 with no leading zeros, branch lengths, internal labels, or comments. The two main branches below the root must separate A and B.

The host topology is a taxonomic tree informed by a separate eight-reference 18S analysis rather than a sequence phylogeny of all 13 samples. The archive records which runs were included, though the original selection criteria for specific replicates were not documented.

Run the analysis

Pick one input route below, then run the common steps. Use a clean working copy for each run so old outputs do not interfere.

Route A · Start with reads

Put paired FASTQ files for each selected run under data/raw/ as <ACCESSION>_1.fastq.gz and <ACCESSION>_2.fastq.gz, and save the SILVA NR99 v138.2 DADA2 training file (silva_nr99_v138.2_toGenus_trainset.fa.gz) as data/train.fa.gz. Check the paths before starting since this build takes a while.

Rscript script/01_reads.R check
Rscript script/01_reads.R build
Rscript script/02_community.R rebuilt

Step 01 writes to report/checkpoint/ and stops if the folder is already populated. It processes the two amplicon datasets separately, testing 20 nt and 21 nt reverse trimming on study A while leaving study B unchanged. Taxonomy assignments can shift across software or reference versions, so record your versions if comparing against archived outputs.

Route B · Start with archived intermediates

Put these eight files in data/checkpoint/, separate from any newly built checkpoints:

Files

Contents

A20.rds, A21.rds, B.rds

Non-chimeric count matrices (rows = run accessions, columns = full ASV sequences)

A20.csv, A21.csv, B.csv

Read-tracking tables with sample, input, filtered, merged, and nonchim columns

tax20.rds, tax21.rds

Taxonomy tables for the A + B combinations, keyed by ASV sequence with Phylum, Class, Order, Family, and Genus

Rscript script/02_community.R saved

Common steps

python script/03_tests.py
Rscript script/04_figures.R

Check report/summary.md first, then look through the output tables and figures:

Question

Output

How many reads survived processing?

report/tracking.csv, report/trim_tracking.csv, report/summary.csv

How diverse was each sample?

report/alpha.csv (ASV and grouped diversity, plus means over 100 rarefactions to the minimum read depth)

Which taxa contributed most?

report/groups.csv, report/composition_pct.csv, report/simkaniaceae.csv, figures/01_composition.png

How did the libraries cluster?

report/bray_*.csv, report/nmds.csv, report/trees.csv, figures/02_nmds.png, figures/03_trees.png

How sensitive was the comparison?

report/tests.csv (observed CID, strict lower counts, ties, total permutations, inclusive lower-tail p values)

Baseline clustering uses raw counts, Bray–Curtis dissimilarities, and Ward.D2 linkage; average linkage, relative abundances, and genus-only subsets serve as sensitivity checks. Reads without a genus assignment are pooled at the finest available higher rank rather than treated as named genera. Pruning drops tips from existing trees, whereas reclustering rebuilds trees after removing libraries.

Optional analyses

python script/05_global.py
Rscript script/06_support.R

05_global.py uses four workers, takes a few minutes, and writes report/global.csv. 06_support.R reads data/core8_fit.rds (using its bs element of accession-labelled bootstrap trees) to tally bootstrap support on existing trees and writes report/support.csv.

Interpreting the tests

Lower clustering information distance (CID) indicates higher split agreement between the two unrooted trees. The scripts match internal splits by maximizing mutual information and count ties within 1e-10; each exact p value is the proportion of allowed permutations with CID at or below the observed value.

Look at 20_counts_ward.D2 in report/tests.csv for the main within-project test, and A_and_B_by_site for permutations in B restricted to the same site. The global test allows swaps across projects and therefore picks up the between-study split as well.<img width="1000" height="758" alt="download" src="https://github.com/user-attachments/assets/b7b1be79-592a-45fd-81c3-f80314078d59" />
