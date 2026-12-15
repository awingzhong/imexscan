<div align="center">

# IMEXSCAN

</div>

Identification and characterization of **I**ntegrative **M**obile **E**lements exploiting **X**er recombination (IMEXs)

![Version](https://img.shields.io/badge/version-0.2.0-527D89) ![Python](https://img.shields.io/badge/Python-%E2%89%A53.9-527D89) [![bioconda](https://img.shields.io/conda/vn/bioconda/imexscan?color=527D89)](https://bioconda.github.io/recipes/imexscan/README.html) [![DOI](https://img.shields.io/badge/DOI-10.1038%2Fs42003--025--09276--1-527D89)](https://doi.org/10.1038/s42003-025-09276-1)



IMEXscan is a bioinformatics tool designed to identify and characterize Xer-dependent inoviruses and double jelly-roll (DJR) prophages in bacterial genomes. By integrating **hallmark-gene detection** with **attachment-site evidence**, IMEXscan enables prophage boundary refinement, tandem array resolution, and targeted extraction of phage-encoded hypervariable regions (pHVRs).

**Current scope:** *Vibrio* (NCBI Taxonomy ID: [662](https://www.ncbi.nlm.nih.gov/datasets/taxonomy/662/)), with future extension to a broader range of bacterial taxa.

## Table of contents

- [🚀 Quick start](#-quick-start)
- [🧬 Background](#-background)
- [🔄 Workflow](#-workflow)
- [📦 Installation](#-installation)
- [📥 Input requirements](#-input-requirements)
- [🔧 Usage](#-usage)
  - [Main options](#main-options)
  - [Prediction and classification criteria](#prediction-and-classification-criteria)
    - [Prophage classification](#prophage-classification)
    - [Boundary delineation & Quality assessment](#boundary-delineation--quality-assessment)
- [📊 Output](#-output)
- [📝 Citation](#-citation)
- [📬 Contact](#-contact)

## 🚀 Quick start

After [installation](#-installation), run:

```bash
imexscan run -i INPUT_DIR -o OUTPUT_DIR -t 16 --prefix TASK_PREFIX
```

## 🧬 Background

### What are IMEXs?

Integrative mobile elements exploiting Xer recombination (IMEXs) co-opt the host Xer recombination machinery for chromosomal integration. These elements frequently target the chromosomal dif site, where successive integration events can generate complex tandem arrays. IMEXscan currently focuses on Xer-dependent inoviruses and dif-type DJR phages. Integrase-encoding (int-type) DJR prophage targets various chromosomal sites by encoding its own integrase and can optionally be reported.

### Why IMEXscan?

Accurate identification of IMEX prophages remains challenging, particularly when multiple elements are integrated in tandem at the same chromosomal dif locus. IMEXscan builds upon the prophage border curation strategy established by [Ma and Zhang (2025)](https://doi.org/10.1038/s42003-025-09276-1), integrating conserved phage markers with attachment-site evidence to refine prophage boundaries and resolve complex genomic arrangements. By automating this strategy, IMEXscan facilitates systematic investigation of IMEX diversity across bacterial genomes.

### Why pHVRs?

Phage-encoded hypervariable regions (pHVRs) are hotspots of genetic exchange and functional innovation. In certain inoviruses and DJR prophages, these regions occupy characteristic positions between conserved functional modules and frequently harbor accessory fitness genes. IMEXscan enables targeted extraction and optional functional annotation of pHVR-encoded proteins, facilitating studies of prophage-mediated host adaptation.

## 🔄 Workflow

<p align="center">
  <img src="docs/IMEXscan_workflow.png" alt="IMEXscan workflow: hallmark-gene detection and dif-like motif scanning, prophage unit resolution, and pHVR extraction" width="900">
</p>


## 📦 Installation

### Install IMEXscan

IMEXscan requires [Python](https://www.python.org/) ≥ 3.9, [Prodigal](https://github.com/hyattpd/Prodigal), and [HMMER](http://hmmer.org/). [DIAMOND](https://github.com/bbuchfink/diamond) is required for optional pHVR functional annotation.

```bash
git clone https://github.com/awingzhong/imexscan.git
cd imexscan

conda create -n imexscan -c conda-forge -c bioconda python=3.11 prodigal hmmer diamond
conda activate imexscan

pip install -e .
```

Verify the installation:

```bash
imexscan --version
```

### Install annotation databases (optional)

To enable functional annotation of pHVR-encoded proteins using the [VFDB](https://www.mgc.ac.cn/VFs/) and [CARD](https://card.mcmaster.ca/home) databases, as well as [DefenseFinder](https://github.com/mdmparis/defense-finder) HMM profiles, run:

```bash
imexscan install-db
```

The databases are stored in `~/.cache/imexscan/db` by default. Database installation is **not required** for prophage identification or pHVR extraction.

## 📥 Input requirements

Complete or chromosome-level genome assemblies are **strongly recommended**, as contig breaks may disrupt prophage integrity or separate prophages from their attachment sites, resulting in incomplete boundary predictions or fragmented prophage calls.

IMEXscan accepts a directory of genome FASTA files (`.fa`, `.fasta`, or `.fna`), including gzip-compressed files (`.gz`). The input directory is scanned **non-recursively**, and each file represents a single genome that may contain multiple contigs.

Genome identifiers are derived from filenames by removing the FASTA extension and optional `.gz` suffix. The resulting genome identifiers must be unique.

## 🔧 Usage

See the [quick start](#-quick-start) for a basic run.

By default, IMEXscan reports candidate Xer-dependent inoviruses and *dif*-type DJR prophages. To additionally report *int*-type DJR prophages, use `--include-int`.

To extract pHVR proteins without functional annotation, use `--skip-pHVR-annotation`.

### Main options

| Option | Type | Default | Description |
|---|---|---|---|
| `-i, --input` | Path | Required | Input genome directory |
| `-o, --output` | Path | Required | Output directory |
| `-t, --threads` | Integer | `4` | Number of genomes processed in parallel |
| `--prefix` | String | `imexscan` | Prefix for output tables |
| `--include-int` | Flag | Off | Also report *int*-type DJR prophages |
| `--skip-pHVR-annotation` | Flag | Off | Skip pHVR functional annotation |

Advanced options are available for customizing marker HMM profiles, detection thresholds, attachment-site scanning, database locations, and executable paths. For the full list of options, run:

```bash
imexscan run --help
```
### Prediction and classification criteria

#### Prophage classification

IMEXscan uses curated hallmark-gene profiles to identify prophage candidates and classify them according to their characteristic marker combinations.

**Inoviruses**

<p align="center">
  <img src="docs/Inovirus_markers.png" alt="Representative genomic architectures and markers of inoviruses" width="900">
</p>


**Double jelly-roll (DJR) prophages**

<p align="center">
  <img src="docs/DJR_markers.png" alt="Representative genomic architectures and markers of DJR prophages" width="900">
</p>


The figures illustrate representative genomic architectures based on [Ma and Zhang (2025)](https://doi.org/10.1038/s42003-025-09276-1). For the complete marker list, gene annotations, and profile identifiers, see [Marker profile reference](docs/marker_profiles.md).

#### Boundary delineation & Quality assessment
Prophage boundaries are determined using dif-like attachment sites or, for int-type DJR prophages, [flanking direct repeats](https://static-content.springer.com/esm/art%3A10.1038%2Fs42003-025-09276-1/MediaObjects/42003_2025_9276_MOESM7_ESM.zip). When suitable boundary evidence is missing, the prophage region is estimated from the hallmark-gene-containing core.

Prophage predictions are assigned one of three quality labels:

- **Complete:** ≥ 5 kb, with attachment-site evidence at both boundaries.
- **Incomplete:** ≥ 5 kb, with attachment-site evidence missing at one or both boundaries.
- **Fragment:** < 5 kb, regardless of attachment-site evidence.

## 📊 Output

IMEXscan generates the following primary outputs:

| Output | Description |
|---|---|
| `<prefix>_summary.tsv` | Prophage classification, genomic coordinates, boundary evidence, and quality assessment |
| `<prefix>_gene_annotation.tsv` | Gene-level information, hallmark markers, pHVR membership, and optional functional annotations |
| `<prefix>_pHVR.faa` | Protein sequences from predicted pHVRs |
| `<prefix>_tandem_arrays.tsv` | Predicted tandem arrays and their prophage composition |
| `sequences/` | Prophage nucleotide sequences in FASTA format |
| `run.log` | Run parameters, progress, and summary statistics |

Intermediate files are retained in `tmp/` for inspection and troubleshooting.

> Use a fresh output directory when changing input genomes, marker profiles, or detection parameters to avoid reusing outdated intermediate results.


## 📝 Citation

If you use IMEXscan in your research, please cite the following study, which provides the methodological foundation for IMEXscan:

Ma, R. & Zhang, R. (2025). Prophage border curation reveals horizontal transfer of lysogeny-related elements between filamentous and double jelly-roll phages. *Communications Biology*, **8**, 1786.
https://doi.org/10.1038/s42003-025-09276-1

Citation information for the dedicated IMEXscan publication will be added when available.

## 📬 Contact

For questions, bug reports, or feature requests, please open an [issue on GitHub](https://github.com/awingzhong/imexscan/issues) or contact:

**Huiying Zhong**  
Institute for Advanced Study, Shenzhen University  
Email: [awingzhong@gmail.com](mailto:awingzhong@gmail.com)
