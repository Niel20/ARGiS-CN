# ARGUS-CN -- Arm-level Recurrent Genomic Unbalance Scanner for Copy Number

A Python tool for copy number (CN) event classification, chromosome arm-level statistics, and visualization from tumour whole-genome or whole-exome sequencing data. It supports output from **Sequenza** and can process a single sample or a cohort via a metadata file.

---

## Table of Contents

- [Features](#features)
- [Requirements](#requirements)
- [Installation](#installation)
- [Repository Structure](#repository-structure)
- [Input Formats](#input-formats)
- [Usage](#usage)
  - [Single-Sample Mode](#single-sample-mode)
  - [Metadata (Multi-Sample) Mode](#metadata-multi-sample-mode)
- [Output](#output)
  - [Directory Structure](#directory-structure)
  - [TSV Output Files](#tsv-output-files)
  - [Visualization Plots](#visualization-plots)
- [CN Classification Logic](#cn-classification-logic)
- [Contributing](#contributing)
- [License](#license)

---

## Features

- Classifies copy number events (gain, loss, LOH, neutral, etc.) per segment for autosomal chromosomes and chrX (sex-aware)
- Computes chromosome arm-level CN percentages
- Generates per-sample plots:
  - Chromosome-level CN view
  - Chromosome arm CN statistics
  - Genome-wide CN view
- Generates a cohort-level filtered genome CN view across all samples
- Two run modes: **single-sample** (CLI arguments) and **manifest** (TSV metadata file)

---

## Requirements

- Python ≥ 3.8
- pandas
- matplotlib

Install dependencies:

```bash
pip install pandas matplotlib
```

---

## Installation

```bash
git clone https://github.com/Niel20/Long-RngR.git
cd pyLong-RngR
pip install pandas matplotlib
```

---

## Repository Structure

```
pyLong-RngR/
├── pyLong-RngR_main.py          # Entry point / CLI
└── utils/
    ├── core_function.py         # Main Long_RngR() orchestration function
    ├── chr_arm_cn_stats.py      # Chromosome arm CN percentage calculation
    ├── chr_cn_plot.py           # Plotting functions
    └── classify_cn_event.py     # CN event classification logic
```

---

## Input Formats

### Sequenza Segment File (TSV)

Required columns:

| column      | description                          |
|-------------|--------------------------------------|
| chromosome  | Chromosome name (`chrN` format)      |
| start.pos   | Segment start position               |
| end.pos     | Segment end position                 |
| CNt         | Total copy number                    |
| A           | Major allele copy number             |
| B           | Minor allele copy number             |

> **Note:** Chromosome names must follow the `chr` prefix format (e.g., `chr1`, `chrX`). Only chromosomes `chr1–chr22`, `chrX`, and `chrY` are retained.

### Metadata File (Multi-Sample Mode, TSV)

The metadata file is a tab-separated file where each row represents one sample. Required columns:

| column        | description                                      |
|---------------|--------------------------------------------------|
| sample_id     | Sample identifier                                |
| segment_file  | Path to the Sequenza segment file                |
| ploidy        | Ploidy value (float) from the CN caller          |
| sex           | `M` / `Male` or `F` / `Female`                  |

Example metadata file:

| sample_id | segment_file                            | ploidy | sex  |
|-----------|-----------------------------------------|--------|------|
| sample1   | src/test_infiles/sample1_segment.txt   | 1.9    | Male |
| sample2   | src/test_infiles/sample2_segment.txt   | 4.2    | Male |
| sample3   | src/test_infiles/sample3_segment.txt   | 3.1    | Male |
| sample4   | src/test_infiles/sample4_segment.txt   | 2.2    | Male |

---

## Usage

### Single-Sample Mode

```bash
python pyLong-RngR_main.py \
    --caller sequenza \
    --sample_id <sample_id> \
    --segment_file </path/to/segment_file> \
    --ploidy <ploidy_value> \
    --sex <M/F> \
    --outdir <output_directory>
```

### Metadata (Multi-Sample) Mode

```bash
python pyLong-RngR_main.py \
    --caller sequenza \
    --metadata <metadata_file.tsv> \
    --outdir <output_directory>
```

> `--metadata` cannot be combined with single-sample arguments (`--sample_id`, `--segment_file`, `--ploidy`, `--sex`).

---

## Output

### Directory Structure

For each sample, a dedicated subdirectory is created under `<outdir>`. When running in multi-sample mode, an additional cohort-level plot is written to the root of `<outdir>`:

```
<outdir>/
├── sample1/
│   ├── plots/
│   │   ├── sample1__chromosome_view.pdf
│   │   ├── sample1__chromosome_arm_CN_stats.pdf
│   │   └── sample1__genome_view.pdf
│   ├── sample1_CN_status.tsv
│   └── sample1_ChrArm_CN_percent.tsv
├── sample2/
│   ├── plots/
│   │   ├── sample2__chromosome_view.pdf
│   │   ├── sample2__chromosome_arm_CN_stats.pdf
│   │   └── sample2__genome_view.pdf
│   ├── sample2_CN_status.tsv
│   └── sample2_ChrArm_CN_percent.tsv
│   ...
└── filter_CN_status_genome_view.pdf    ← cohort-level combined plot (multi-sample only)
```

---

### TSV Output Files

#### `<sample_id>_CN_status.tsv`

Segment-level CN classification table, one row per genomic segment:

| column      | description                                      |
|-------------|--------------------------------------------------|
| Sample_name | Sample identifier                                |
| chromosome  | Chromosome                                       |
| start.pos   | Segment start position                           |
| end.pos     | Segment end position                             |
| CNt         | Total copy number                                |
| A           | Major allele copy number                         |
| B           | Minor allele copy number                         |
| CN_status   | Classified CN event (e.g., Gain, Loss, LOH)      |
| Ploidy      | Ploidy value used for classification             |

#### `<sample_id>_ChrArm_CN_percent.tsv`

Summarises the proportion of each chromosome arm covered by each CN status category. Useful for identifying arm-level events such as whole-arm gains or losses.

---

### Visualization Plots

All plots are saved as high-resolution PDFs (`dpi=400`) under `<outdir>/<sample_id>/plots/`.

#### `<sample_id>__chromosome_view.pdf`

[![Alt text](images/test_chromosome_view.png)](images/test_chromosome_view.png)

A per-chromosome segment plot showing the copy number status of each genomic segment across all chromosomes. Each chromosome is displayed individually with segments coloured by their CN status, making it straightforward to identify both focal and broad CN events within individual chromosomes.

#### `<sample_id>__chromosome_arm_CN_stats.pdf`

[![Alt text](images/test_chromosome_arm_CN_stats.png)](images/test_chromosome_arm_CN_stats.png)

A summary plot showing the percentage of each chromosome arm covered by each CN event category (e.g., gain, loss, neutral, LOH). This gives a high-level overview of arm-level copy number architecture across the whole genome for a single sample, and is particularly useful for identifying whole-arm or large-scale chromosomal events.

#### `<sample_id>__genome_view.pdf`

[![Alt text](images/test_genome_view.png)](images/test_genome_view.png)

A genome-wide plot displaying all segments across chromosomes `chr1–chr22`, `chrX`, and `chrY` in a single panel. Segments are coloured by CN status, providing a panoramic view of the full copy number landscape for the sample. This is the recommended plot for a quick first-pass QC or summary of a sample's CN profile.

#### `filter_CN_status_genome_view.pdf` *(multi-sample only)*

[![Alt text](images/test_filter_CN_status_genome_view.png)](images/test_filter_CN_status_genome_view.png)

A combined cohort-level genome view produced after all samples have been processed. It panels the CN profiles of all samples in the run side-by-side, enabling direct visual comparison of genome-wide CN patterns across the cohort. This makes it easy to identify recurrent CN events shared across samples as well as sample-specific alterations.

---

## CN Classification Logic

CN events are classified relative to the sample ploidy:

- **Autosomal chromosomes** — uses `classify_cn_event_autosomal()` for both male and female samples
- **chrX in male samples** — uses `classify_cn_event_chrX()` to account for hemizygosity
- Ploidy is rounded to the nearest integer before classification

---

## Contributors

- **divinewilson** ([@divinewilson](https://github.com/divinewilson)) - Key developer and maintainer

---

## Support

- 📧 Email: [divinewilson069@gmail.com]
- 🐛 Issues: [GitHub Issues](https://github.com/Niel20/D-AV-Plotter/issues)

---

## License

This project is licensed under the GNU General Public License v3.0 - see the [LICENSE](LICENSE) file for details.
