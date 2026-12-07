<div align="center">

# IMEXscan

Mining integrative mobile elements exploiting Xer recombination from bacterial genomes


</div>

**Current version:** 0.2.0  
**Current scope:** *Vibrio* genomes  
**Planned scope:** broader screening across prokaryotes


## Quick start

```bash
imexscan run -i INPUT_DIR -o OUTPUT_DIR -t 16 --prefix PREFIX
```

## Overview

**IMEXscan** is a command-line tool for identifying and characterizing integrative mobile elements that exploit the host Xer recombination system. The current release is designed for *Vibrio* genomes, with a focus on filamentous inoviruses and double jelly-roll (DJR) phages.

IMEXscan combines phage hallmark-gene detection with the search for dif-like attachment sites. It uses these signals to identify candidate prophages, estimate their genomic boundaries, detect tandem arrays, and extract phage-encoded hypervariable regions (pHVRs).

## Table of contents

- [Background](#background)
- [Workflow and decision rules](#workflow-and-decision-rules)
- [Installation](#installation)
- [Input requirements](#input-requirements)
- [Usage](#usage)
- [Output](#output)
- [Citation](#citation)
- [Contact](#contact)

---

## Background

### What are IMEXs?

IMEX stands for **integrative mobile element exploiting Xer recombination**. Rather than encoding a complete integration system of its own, an IMEX uses the host's Xer site-specific recombination machinery to integrate into the chromosome ([Das et al., 2013](https://doi.org/10.1016/j.tim.2012.10.003)).

In many bacteria, the XerC and XerD recombinases act at a chromosomal site called *dif*. An IMEX carries a compatible attachment site that can recombine with the host site, producing *attL* and *attR* junctions at the integration boundaries. Repeated integration at the same locus can generate tandem arrays of mobile elements.

IMEX status is defined by the **integration mechanism**, not by phage taxonomy. In *Vibrio*, the current IMEXscan workflow focuses on two groups ([Ma and Zhang, 2025](https://doi.org/10.1038/s42003-025-09276-1)):

- **Inoviruses:** filamentous, single-stranded DNA phages. The *Vibrio* inoviruses targeted by the current marker set use Xer-dependent integration.
- **DJR phages:** double jelly-roll phages with double-stranded DNA genomes. They include Xer-dependent **dif-type** prophages and **int-type** prophages that encode their own integrase.

Only dif-type elements are classified as IMEXs. IMEXscan can also report int-type DJR prophages when `--include-int` is specified; these are included for comparison and are not classified as IMEXs.

### What does IMEXscan look for?

The program searches for characteristic protein markers of inoviruses and DJR phages, together with dif-like DNA motifs. The combination helps distinguish candidate phage regions from host sequence and, where possible, resolve individual prophages in tandem arrays.

IMEXscan also predicts pHVRs, accessory-gene-rich regions reported in some inoviruses and DJR prophages. These regions may contain genes associated with functions such as anti-phage defense or virulence. pHVR extraction is based on marker context, so not every prophage will produce a pHVR prediction.

## Workflow and decision rules

```text
Genome FASTA files (.fa/.fasta/.fna[.gz])
                    |
                    v
          Prodigal gene prediction
                    |
          +---------+----------+
          |                    |
          v                    v
 Marker HMM search       dif-like motif scan
      (HMMER)          full / left / right arm
          |                    |
          +---------+----------+
                    |
                    v
       Marker clustering within 10 kb
                    |
                    v
  dif-site splitting + repeated-anchor unit resolution
                    |
                    v
       Type/subtype classification and borders
                    |
          +---------+----------+
          |                    |
          v                    v
 Prophage FASTA files    Summary/gene tables
                               |
                               v
                    pHVR protein extraction
                               |
                               v
              Optional VFDB/CARD/DefenseFinder
                     homology annotation
```

In brief, IMEXscan:

1. Predicts protein-coding genes with Prodigal.
2. Searches predicted proteins against marker profile hidden Markov models (HMMs) using HMMER.
3. Scans both DNA strands for *Vibrio* dif-like motifs.
4. Groups nearby marker hits and uses internal attachment-site evidence and repeated markers to resolve candidate prophage units.
5. Assigns candidate types and subtypes, predicts boundaries, and identifies possible tandem arrays.
6. Exports prophage sequences, summary tables, gene annotations, and supported pHVR protein sequences.
7. Optionally annotates pHVR proteins against VFDB (Virulence Factor Database), CARD (Comprehensive Antibiotic Resistance Database), and DefenseFinder.

| Marker | Role | Profile |
|--------|------|---------|
| RstR | repressor (helix-turn-helix) | [IPR010982](https://www.ebi.ac.uk/interpro/entry/InterPro/IPR010982/), [IPR021096](https://www.ebi.ac.uk/interpro/entry/InterPro/IPR021096/) |
| RstA | replication | [IPR003491](https://www.ebi.ac.uk/interpro/entry/InterPro/IPR003491/), [IPR008766](https://www.ebi.ac.uk/interpro/entry/InterPro/IPR008766/) |
| RstB | morphogenesis | [IPR010008](https://www.ebi.ac.uk/interpro/entry/InterPro/IPR010008/), [IPR009712](https://www.ebi.ac.uk/interpro/entry/InterPro/IPR009712/) |
| G3P | minor coat | [IPR032014](https://www.ebi.ac.uk/interpro/entry/InterPro/IPR032014/) |
| G8P | major coat | [IPR008020](https://www.ebi.ac.uk/interpro/entry/InterPro/IPR008020/) |
| G2P | replication initiator (Ff/M13) | [IPR006516](https://www.ebi.ac.uk/interpro/entry/InterPro/IPR006516/) |
| G5P | single-stranded DNA-binding (Ff/M13) | [IPR003512](https://www.ebi.ac.uk/interpro/entry/InterPro/IPR003512/) |
| Zot | zonula occludens toxin | [IPR008900](https://www.ebi.ac.uk/interpro/entry/InterPro/IPR008900/) |
| Ace | accessory cholera enterotoxin | [IPR019670](https://www.ebi.ac.uk/interpro/entry/InterPro/IPR019670/) |
| CtxA / CtxB | cholera toxin subunits | [IPR001144](https://www.ebi.ac.uk/interpro/entry/InterPro/IPR001144/) / [IPR001835](https://www.ebi.ac.uk/interpro/entry/InterPro/IPR001835/) |
| XafT | Xer recombination activation factor (CTX−I subtype) | self-built |
| P2 capsid | DJR major capsid (anchor) | [IPR041377](https://www.ebi.ac.uk/interpro/entry/InterPro/IPR041377/) |
| P9 / P12 | DJR structural | [IPR027417](https://www.ebi.ac.uk/interpro/entry/InterPro/IPR027417/) / [IPR008766](https://www.ebi.ac.uk/interpro/entry/InterPro/IPR008766/) |
| P15 / P16 | DJR lysogeny module: regulator / repressor | [IPR021077](https://www.ebi.ac.uk/interpro/entry/InterPro/IPR021077/) / [IPR010982](https://www.ebi.ac.uk/interpro/entry/InterPro/IPR010982/) |
| Integrase | self-encoded recombinase (int-type) | [IPR050090](https://www.ebi.ac.uk/interpro/entry/InterPro/IPR050090/) |
| Repressor Arc / LexA | transcriptional repressor | [IPR005569](https://www.ebi.ac.uk/interpro/entry/InterPro/IPR005569/) / [IPR036286](https://www.ebi.ac.uk/interpro/entry/InterPro/IPR036286/) |
| Endolysins / Holins | lysis | [PHA02564](https://www.ebi.ac.uk/interpro/entry/pfam/PHA02564/), [IPR039561](https://www.ebi.ac.uk/interpro/entry/InterPro/IPR039561/), [IPR021497](https://www.ebi.ac.uk/interpro/entry/InterPro/IPR021497/) |

### Classification

Inovirus and DJR candidates are classified using their marker profiles. Inovirus subtype labels include **CTX+** (CtxA/B-positive), **CTX−I** (CtxA/B-negative, XafT-positive), **CTX−II** (CtxA/B-negative, XafT-negative, no G2P/G5P markers), and **other inovirus** (G2P/G5P-associated, meeting no preceding rule). DJR candidates are assigned as **dif-DJR** or **int-DJR** according to their lysogeny-related markers.

### Boundary prediction

For inovirus and dif-type DJR candidates, IMEXscan uses nearby dif-like motifs to infer prophage boundaries. If suitable attachment-site evidence is missing, it estimates the region from the marker-containing core. For int-type DJR candidates, the program searches for flanking direct repeats.

## Installation

Requirements: Python **3.9+**; [Prodigal](https://github.com/hyattpd/Prodigal) as `prodigal`; [HMMER](http://hmmer.org/) as `hmmsearch`; [DIAMOND](https://github.com/bbuchfink/diamond) for the optional annotation workflow and `install-db`; `hmmpress` for indexing DefenseFinder profiles.

```bash
git clone https://github.com/awingzhong/imexscan.git
cd imexscan

conda create -n imexscan -c conda-forge -c bioconda \
  python=3.11 prodigal hmmer diamond
conda activate imexscan

pip install -e .
imexscan install-db
```

Check the installation:

```bash
imexscan --version
imexscan --help
```

Executables outside `PATH` can be supplied with `--prodigal`, `--hmmsearch`, or `--diamond`.

## Input requirements

IMEXscan accepts a directory containing genome FASTA files in `.fa`, `.fasta`, or `.fna` format, including gzip-compressed files (`.gz`). The input directory is scanned **non-recursively**. Each file is treated as one genome and may contain multiple contigs.

The filename (excluding the FASTA extension and optional `.gz`) is used as the genome identifier, so input filenames must be unique. Contig identifiers should also be unique across the input dataset.

Complete or chromosome-level assemblies are recommended. Contig breaks can separate a prophage from its attachment sites and may lead to incomplete boundary predictions or fragmented calls.

## Usage

### Basic run

```bash
imexscan run -i INPUT_DIR -o OUTPUT_DIR -t 16
```

### Include int-type DJR prophages

By default, IMEXscan reports inoviruses and dif-type DJR prophages. To include int-type DJR prophages for comparison, use:

```bash
imexscan run -i INPUT_DIR -o OUTPUT_DIR -t 16 --include-int
```

### Main options

| Option | Default | Description |
|---|---:|---|
| `-i, --input DIR` | Required | Directory containing genome FASTA files |
| `-o, --output DIR` | Required | Output directory |
| `--prefix STR` | `imexscan` | Prefix for result-table filenames |
| `-t, --threads INT` | `4` | Number of genomes processed in parallel |
| `--hmm DIR` | Bundled profiles | Use custom marker HMM profiles; repeatable |
| `--min-hallmark INT` | `4` | Minimum marker evidence required for a candidate |
| `--evalue FLOAT` | `1e-5` | HMMER E-value threshold |
| `--include-int` | Off | Also report int-type DJR prophages |
| `--skip-dif` | Off | Skip dif-like motif scanning |
| `--prodigal PATH` | `prodigal` | Path to the Prodigal executable |
| `--hmmsearch PATH` | `hmmsearch` | Path to the HMMER executable |
| `--db-dir DIR` | `~/.cache/imexscan/db` | Directory for optional annotation databases |
| `--diamond PATH` | `diamond` | Path to the DIAMOND executable |
| `--skip-pHVR-annotation` | Off | Skip optional VFDB, CARD, and DefenseFinder annotation |

## Output

For `--prefix imexscan`, the output directory contains:

```text
OUTPUT_DIR/
├── imexscan_summary.tsv
├── imexscan_gene_annotation.tsv
├── imexscan_pHVR.faa
├── imexscan_tandem_arrays.tsv
├── sequences/
│   ├── inovirus/
│   │   └── *.fasta
│   └── djr/
│       └── *.fasta
├── tmp/
│   ├── prodigal/
│   ├── dom/
│   └── dif/
└── run.log
```

| Output | Description |
|---|---|
| `<prefix>_summary.tsv` | One row per retained prophage, including type, subtype, coordinates, boundary evidence, and quality label |
| `<prefix>_gene_annotation.tsv` | Gene-level information for retained prophage regions, including marker hits, pHVR membership, and optional functional annotations |
| `<prefix>_pHVR.faa` | Protein sequences extracted from predicted pHVR regions |
| `<prefix>_tandem_arrays.tsv` | Candidate tandem arrays and their prophage composition |
| `sequences/inovirus/` | Predicted inovirus nucleotide sequences |
| `sequences/djr/` | Predicted DJR nucleotide sequences |
| `run.log` | Run parameters, status, errors, and summary information |

Intermediate files are retained under `tmp/` to support inspection and troubleshooting. They may be reused on subsequent runs, so use a fresh output directory when changing input genomes, marker profiles, or key parameters.

### Interpreting the results

The summary table includes several fields that are useful when assessing a prediction:

| Field | Description |
|---|---|
| `type`, `is_IMEX`, `subtype` | Predicted element type, IMEX status, and subtype |
| `contig`, `start`, `end`, `length` | Predicted genomic coordinates and sequence length |
| `boundary`, `quality` | Boundary evidence and automated quality label (`complete`: ≥ 5 kb with attachment-site evidence at both boundaries; `incomplete`: ≥ 5 kb missing boundary evidence; `fragment`: < 5 kb) |
| `markers` | Detected hallmark markers |
| `attL_*`, `attR_*` | Predicted attachment-site information, where available |
| `has_pHVR`, `in_tandem` | pHVR and tandem-array flags |

## Citation

Ma, R. & Zhang, R. (2025). **Prophage border curation reveals horizontal transfer of lysogeny-related elements between filamentous and double jelly-roll phages.** *Communications Biology*, **8**, 1786. https://doi.org/10.1038/s42003-025-09276-1

## Contact

**Huiying Zhong**  
Institute for Advanced Study, Shenzhen University  
Email: awingzhong@gmail.com
