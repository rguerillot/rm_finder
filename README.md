<p align="center">
  <img src="rm_finder_logo.jpg" alt="RM Finder Logo" width="420"/>
</p>

# RM Finder

`rm_finder` is a command-line tool to identify, classify, and assess the completeness of Restriction-Modification (RM) system genes in annotated bacterial and archaeal genomes (GenBank `.gbk` / `.gbff` format) using a curated REBASE protein database and DIAMOND.

---

## Features

- **Automated REBASE database preparation and curation (`--prepare_database`)**:
  - Downloads `protein_seqs.txt` from REBASE and converts sequences to FASTA (`rebase_proteins_raw.faa`).
  - Runs `curate_rebase.py` to compute expected length bounds (median +/- 1.5 IQR), flag abnormally short (`possibly_truncated`) or long (`possibly_extended`) sequences, cluster sequences with CD-HIT at 98% identity, and select representative sequences per cluster (`rebase_proteins_curated.faa`).
  - Compiles a non-redundant DIAMOND protein database (`rebase_proteins.dmnd`).
- **Broad GenBank compatibility**:
  - Supports GenBank files from Prokka, Bakta, NCBI PGAP/RefSeq, and RAST (`.gbk`, `.gbff`, `.gb`, `.genbank`, including `.gz` compressed files), automatically translating CDS features if `/translation` qualifiers are absent.
- **Single-genome and multi-genome batch modes**:
  - Analyse a single genome or an entire folder/list of genomes in one command, loading the REBASE reference data once and automatically producing both per-sample tables (`<sample_id>_RM.tsv`) and a merged table (`combined_RM_results.tsv`).
- **Standardised RM type and subunit classification**:
  - Normalises heterogeneous REBASE headers into canonical RM classes (`TypeI`, `TypeII`, `TypeIIG`, `TypeIII`, `TypeIV`, `Other:ControlProtein`, `Other:HomingEndonuclease`, `Other:OrphanMethyltransferase`, or `Other`) and subunit roles (`Restriction`, `Methyltransferase`, `Specificity`, `MethylDirectedRestriction`, `Helicase`, `NickingEndonuclease`, `ControlProtein`, etc.).
- **Dual completeness metrics**:
  - **Genome-level completeness (`genome_complete`)**: Whether all required subunits for an RM system type are present anywhere in the genome.
  - **Proximity-level completeness (`proximity_complete`)**: Whether all required subunits for an RM system type occur within `--proximity_bp` (default: `10000` bp) on the same contig.

---

## Installation

### 1. Clone the repository

```bash
git clone git@github.com:rguerillot/rm_finder.git
cd rm_finder
```

### 2. Create and activate the conda environment

```bash
mamba env create -f environment.yml
conda activate rm_finder_env
```

*(Or with conda: `conda env create -f environment.yml`)*

### 3. Make the scripts executable

```bash
chmod +x rm_finder curate_rebase.py
```

---

## Usage

### Step 1: Prepare the REBASE database

Run once to download REBASE, curate protein sequences with CD-HIT, and build the DIAMOND database:

```bash
./rm_finder --prepare_database --db_folder rebase_db --threads 16
```

---

### Step 2: Annotate RM systems in genome(s)

#### Single genome

```bash
./rm_finder \
  --genome sample1.gbk \
  --db_folder rebase_db \
  --output_folder results \
  --cov 90 \
  --id 90 \
  --proximity_bp 10000 \
  --threads 8
```

Writes `results/sample1_RM.tsv` (you can also set a custom sample name with `--sample_id MY_SAMPLE`).

#### Multiple genomes (folder or multiple files)

Pass a directory of GenBank files with `--genome_folder` (or pass multiple files to `--genome`):

```bash
./rm_finder \
  --genome_folder /path/to/genomes_dir \
  --db_folder rebase_db \
  --output_folder results \
  --cov 90 \
  --id 90 \
  --proximity_bp 10000 \
  --threads 16
```

Or using a file glob:

```bash
./rm_finder \
  --genome /path/to/assemblies/*/*.gbk \
  --db_folder rebase_db \
  --output_folder results \
  --threads 16
```

In multi-genome mode, `rm_finder` writes each isolate's `<sample_id>_RM.tsv` into `results/` and automatically generates `results/combined_RM_results.tsv` containing all hits across all analysed genomes.

---

## Command-line Arguments

| Argument | Default | Description |
| :--- | :--- | :--- |
| `--prepare_database` | `False` | Download REBASE, curate sequences, and build the DIAMOND database in `--db_folder` |
| `--db_folder` | `rebase_db` | Path to the REBASE database folder |
| `--genome` | - | One or more input genome files in GenBank format (`.gbk`, `.gbff`, `.gb`, `.genbank`, or `.gz`) |
| `--genome_folder` | - | Folder containing GenBank genome files (searched recursively) |
| `--sample_id` | Filename stem | Custom sample ID (single-genome mode only) |
| `--output_folder` | Current dir | Output directory for `<sample_id>_RM.tsv` (and `combined_RM_results.tsv` in batch mode) |
| `--cov` | `90.0` | Minimum subject alignment coverage (%) |
| `--id` | `90.0` | Minimum amino acid sequence identity (%) |
| `--proximity_bp` | `10000` | Maximum distance (bp) on the same contig for proximity completeness |
| `--threads` | `4` | Number of CPU threads for CD-HIT and DIAMOND |

---

## RM System Completeness Rules

For each query CDS, `rm_finder` selects the best REBASE hit (`pct_cov * pct_id`) passing `--cov` and `--id`. Completeness is evaluated across the full genome (`genome_complete`) and within local gene clusters separated by at most `--proximity_bp` bp on the same contig (`proximity_complete`):

| RM System Type | Required Subunit Roles |
| :--- | :--- |
| **TypeI** | `Restriction` + `Methyltransferase` + `Specificity` |
| **TypeII** | `Restriction` + `Methyltransferase` |
| **TypeIIG** | `Restriction` + `Methyltransferase` |
| **TypeIII** | `Restriction` + `Methyltransferase` |
| **TypeIV** | `MethylDirectedRestriction` |

---

## Output Format

Each output TSV contains 19 columns:

| Column | Description |
| :--- | :--- |
| `sample_id` | Sample identifier |
| `locus_tag` | CDS identifier (`locus_tag`, `protein_id`, or `gene`) from the GenBank file |
| `contig` | Contig or replicon accession |
| `rm_type` | Normalised RM system type (`TypeI`, `TypeII`, `TypeIIG`, `TypeIII`, `TypeIV`, `Other:...`, `Other`) |
| `rm_subunit` | Canonical subunit role(s) (`/`-separated for hybrid proteins) |
| `rm_name` | Best-matching REBASE enzyme name |
| `pct_cov` | Alignment coverage (%) of the REBASE reference protein |
| `pct_id` | Amino acid identity (%) |
| `start` | CDS start position on the contig (1-based) |
| `end` | CDS end position on the contig |
| `genome_complete` | `True` if all required subunits for `rm_type` are present in the genome, else `False` |
| `proximity_complete` | `True` if all required subunits for `rm_type` occur within `--proximity_bp` on the same contig, else `False` |
| `putative_flag` | `putative` if annotated as putative in REBASE, else empty |
| `size_flag` | `possibly_truncated` or `possibly_extended` if flagged by the length model, else empty |
| `genome_gene_length` | Query protein length (aa) |
| `rebase_gene_length` | REBASE reference protein length (aa) |
| `predicted_recognised_sequence` | Predicted target recognition sequence (`RecSeq`) from REBASE, if available |
| `genome_gene_annotation` | Original CDS `/product` annotation from the GenBank file |
| `rebase_gene_annotation` | Full header description from the curated REBASE FASTA |

---

## Citations

If you use `rm_finder` in your work, please cite:

- **RM Finder**: [Citation to be added]
- **REBASE**: Roberts, R.J., Vincze, T., Posfai, J., & Macelis, D. (2023). REBASE: a database for DNA restriction and modification: enzymes, genes and genomes. *Nucleic Acids Research*, 51(D1), D629-D630.
- **DIAMOND**: Buchfink, B., Reuter, K., & Drost, H.-G. (2021). Sensitive protein alignments at tree-of-life scale using DIAMOND. *Nature Methods*, 18(4), 366-368.
- **CD-HIT**: Fu, L., Niu, B., Zhu, Z., Wu, S., & Li, W. (2012). CD-HIT: accelerated for clustering the next-generation sequencing data. *Bioinformatics*, 28(23), 3150-3152.
