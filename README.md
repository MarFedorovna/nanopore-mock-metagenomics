# nanopore-mock-metagenomics

![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)
![Bash](https://img.shields.io/badge/Bash-pipeline-4EAA25?logo=gnubash&logoColor=white)
![R](https://img.shields.io/badge/R-statistics-276DC3?logo=r&logoColor=white)
![Data: ENA](https://img.shields.io/badge/data-ENA%20API-orange)
[![Validate repository](https://github.com/MarFedorovna/nanopore-mock-metagenomics/actions/workflows/validate.yml/badge.svg)](https://github.com/MarFedorovna/nanopore-mock-metagenomics/actions/workflows/validate.yml)

A small, laptop-friendly **Oxford Nanopore shotgun-metagenomics pipeline** that
classifies reads from two ZymoBIOMICS mock communities and **benchmarks the
result against the known composition**. It covers the full path from public raw
reads to statistics: ENA download → read QC → Kraken2/Bracken → alpha/beta
diversity, compositional (CLR) analysis and PERMANOVA in R.

Browse the [results summary](showcase/SUMMARY.md), [parsed results](showcase/RESULTS.md)
and [figures](showcase/figures/) without downloading sequencing data. Rebuild the
parsed results with Python 3.10+ and its standard library:

```bash
python3 scripts/parse_results.py
python3 scripts/parse_results.py --check
```

The full pipeline requires a one-time download of the approximately 6 GB
Kraken2 database; runtime depends on the network and available hardware.

## Why a mock community?

A mock community is a mixture of known bacteria in known proportions, so every
number the pipeline produces can be checked against the truth:

| Run | ENA accession | Community | Expected composition |
|-----|---------------|-----------|----------------------|
| EVEN | [ERR3152364](https://www.ebi.ac.uk/ena/browser/view/ERR3152364) | Zymo-EVEN, GridION | 8 bacteria × 12 % (+ 2 yeasts × 2 %) |
| LOG  | [ERR3152366](https://www.ebi.ac.uk/ena/browser/view/ERR3152366) | Zymo-LOG, GridION  | 8 bacteria from 89.1 % down to 0.000089 % |

Data: Nicholls *et al.* (2019), [*GigaScience* 8:giz043](https://doi.org/10.1093/gigascience/giz043). The expected values are
in [`resources/zymo_expected.tsv`](resources/zymo_expected.tsv).

## Pipeline

| Step | Script | Tools | Output |
|------|--------|-------|--------|
| 1. Setup & download | `scripts/01_setup_and_download.sh` | conda/mamba, ENA Portal API, S3 listing API, curl | conda envs, first *N* reads of each run, Kraken2 Standard-8 DB |
| 2. QC | `scripts/02_run_analysis.sh` | NanoPlot | read length / quality report |
| 3. Replicates | 〃 | seqkit sample | *N_REPS* random sub-samples per run |
| 4. Classification | 〃 | Kraken2 → Bracken (genus) | per-replicate abundance |
| 5. Merge | 〃 | awk | `results/genus_counts_long.tsv` |
| 6. Statistics | `scripts/03_statistics.R` | R: vegan, ggplot2 | figures + tables |
| 7. Summary | `scripts/summarize_results.sh` | bash/awk | `showcase/SUMMARY.md` (generated) |
| 8. Parse curated results | `scripts/parse_results.py` | Python standard library | `showcase/RESULTS.md`, group metrics and genus deviations |

```
ENA API ──► 50k reads/run ──► NanoPlot
                         └─► 5 sub-samples ──► Kraken2 ──► Bracken ──► counts table ──► R:
                                                                   composition · accuracy vs truth
                                                                   alpha (Shannon, Wilcoxon)
                                                                   beta (Bray–Curtis PCoA, PERMANOVA)
                                                                   CLR + PCA (Aitchison)
```

### Statistics performed

* **Filtering** by prevalence (≥ 20 % of samples) and abundance (≥ 0.01 %).
* **Accuracy**: observed vs. expected abundance of the 8 mock bacteria.
* **Alpha diversity**: richness, Shannon, Simpson; EVEN vs. LOG with the
  Wilcoxon rank-sum test.
* **Beta diversity**: Bray–Curtis dissimilarity, PCoA, PERMANOVA (`adonis2`).
* **Compositional analysis**: centred log-ratio (CLR) transform, PCA,
  PERMANOVA on Aitchison distance.

> **Caveat.** The replicates are random sub-samples of the *same* sequencing run
> (technical replicates). They show how stable the classification is, but they
> are not independent biological samples, so the p-values illustrate the method
> rather than prove a biological effect.

## Results

Run on a laptop (WSL2, 12 threads) with 50 000 reads per community, 5 sub-samples
of ~25 000 reads each, Kraken2 Standard-8 (build 2025-04-02). Full,
code-generated table: [`showcase/SUMMARY.md`](showcase/SUMMARY.md). The
[parsed review](showcase/RESULTS.md) also reports ranges across sub-samples
and exports [group metrics](showcase/tables/group_summary.tsv) as TSV.

| Metric | EVEN | LOG |
|--------|-----:|----:|
| Mean read length / N50 | 4 212 / 5 348 nt | 4 563 / 5 390 nt |
| Mean read quality (2019 chemistry) | Q9.9 | Q9.6 |
| Reads classified by Kraken2 | 83.8 % | 88.0 % |
| Genus-level Bracken estimates in the 8 expected genera | 99.3 % | 99.8 % |
| Shannon index (median) | 2.03 | 0.31 |
| Expected bacterial genera detected (nonzero group mean) | 8 / 8 | 6 / 8 |
| Mean absolute abundance error within expected genera | 4.30 pp | 0.95 pp |

* **Most abundance is assigned to expected genera**: more than 99 % of
  genus-level Bracken estimates fall in the eight expected bacterial genera.
  This proportion is not a read-level specificity estimate. Low-abundance
  assignments to other genera do not independently establish contamination.
* **Abundance differs from the expected mixture**: EVEN has a mean absolute
  error of 4.30 percentage points after renormalization within the eight expected
  genera. *Bacillus*, *Listeria* and *Limosilactobacillus* are over-represented;
  *Pseudomonas*, *Escherichia* and *Salmonella* are under-represented. These
  results alone cannot identify the cause of the deviations.
* **Rare genera need care**: in LOG, *Limosilactobacillus* and *Staphylococcus*
  have zero estimates. *Enterococcus* is over-estimated (0.2004 % observed vs.
  0.0008983 % expected). These sub-samples do not establish a detection limit.
  Expected genomic-DNA proportions and observed read proportions also measure
  different quantities; the benchmark is descriptive and excludes the yeasts.
* **Diversity statistics** separate these technical sub-samples: Shannon EVEN > LOG
  (Wilcoxon p = 0.012), Bray–Curtis PERMANOVA R² = 1.00 (p = 0.008), Aitchison
  (CLR) PERMANOVA R² = 0.93 (p = 0.012).

| | |
|---|---|
| ![composition](showcase/figures/01_composition.png) | ![accuracy](showcase/figures/02_accuracy_vs_expected.png) |
| ![alpha](showcase/figures/03_alpha_diversity.png) | ![CLR PCA](showcase/figures/05_pca_clr.png) |

## Requirements

* Linux, or Windows 10/11 with **WSL2 (Ubuntu)**.
* [Miniforge](https://github.com/conda-forge/miniforge) (conda + mamba).
* ~15 GB free disk space (database: 6 GB download, 8 GB unpacked), ≥ 8 GB RAM.
* Internet connection for the first run.
* Python 3.10+ (`python3`) for the lightweight results parser.

## Installation

```bash
# Windows only: in PowerShell run `wsl --install -d Ubuntu`, restart, open Ubuntu.
# Inside Linux/WSL:
curl -L -O https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3-Linux-x86_64.sh -b && ~/miniforge3/bin/conda init bash && exec bash

git clone https://github.com/MarFedorovna/nanopore-mock-metagenomics.git
cd nanopore-mock-metagenomics
```

Keep the project in the Linux home folder (`~/`), not under `/mnt/c/...`: it is
much faster and avoids problems with non-ASCII Windows paths.

## Usage

```bash
bash run_all.sh                          # everything, with a log in logs/
# or step by step:
bash scripts/01_setup_and_download.sh
bash scripts/02_run_analysis.sh
conda run -n nmeta-r Rscript scripts/03_statistics.R results resources/zymo_expected.tsv
bash scripts/summarize_results.sh
```

Download, QC and classification stages skip existing outputs. Statistics and
summaries are rebuilt. To change sampling or classification parameters, use a
fresh checkout or remove the corresponding cached outputs first. All parameters live in [`config.sh`](config.sh) and can be
overridden from the command line:

```bash
THREADS=8 N_READS=20000 N_REPS=10 bash run_all.sh
KRAKEN_DB_URL=https://genome-idx.s3.amazonaws.com/kraken/k2_standard_08gb_20250402.tar.gz bash run_all.sh  # pin DB
```

| Parameter | Default | Meaning |
|-----------|---------|---------|
| `N_READS` | 50000 | reads streamed from the start of each ENA run |
| `N_REPS` | 5 | sub-samples per run |
| `SUBSAMPLE_FRACTION` | 0.5 | fraction of reads in each sub-sample |
| `THREADS` | 4 | CPU threads |
| `KRAKEN_DB_URL` | *(empty)* | empty = newest Standard-8 build found via the S3 API |
| `KRAKEN_MMAP` | 1 | `--memory-mapping`, so the DB does not have to fit in RAM |
| `BRACKEN_LEVEL` | G | genus; the supplied R analysis and benchmark expect this level |
| `DATA_DIR` | `./data` | where reads and the database go (keep it outside OneDrive/Dropbox) |

## Repository structure

```
├── run_all.sh                     # end-to-end runner
├── config.sh                      # all parameters
├── envs/                          # conda environments (tools, R)
├── resources/zymo_expected.tsv    # known mock composition (ground truth)
├── scripts/
│   ├── 01_setup_and_download.sh   # envs, ENA reads, Kraken2 DB
│   ├── 02_run_analysis.sh         # NanoPlot, seqkit, Kraken2, Bracken
│   ├── 03_statistics.R            # diversity, accuracy, CLR, PERMANOVA
│   ├── summarize_results.sh       # exports curated outputs and summaries
│   └── parse_results.py           # parses committed TSVs; no pipeline rerun
├── showcase/                      # small curated outputs (committed)
├── data/      (ignored)           # reads + database
└── results/   (ignored)           # all generated outputs
```

## Validation

GitHub Actions checks Bash syntax and validates that the generated review and
TSV summaries match the committed source tables. It does not run the full
sequencing workflow. The recorded R environment is available in
[`showcase/tables/sessionInfo.txt`](showcase/tables/sessionInfo.txt).

## License

MIT — see [LICENSE](LICENSE).
