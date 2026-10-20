<p align="center">
  <img src="rm_finder_logo.jpg" alt="RM Finder Logo" width="420"/>
</p>

# RM Finder

`rm_finder` identifies, classifies, and predicts target recognition site sequences for Restriction-Modification (RM) systems in bacterial and archaeal genomes (GenBank format) using a curated REBASE protein database and DIAMOND.

---

## Features

- **REBASE database preparation (`--prepare_database`)**: Downloads REBASE protein sequences, flags abnormal protein lengths, clusters sequences with CD-HIT to retain the best-annotated representative per cluster, and builds a DIAMOND database.
- **RM classification and recognition site prediction**: Classifies hits by RM type (`TypeI`, `TypeII`, `TypeIIG`, `TypeIII`, `TypeIV`) and subunit role (`Restriction`, `Methyltransferase`, `Specificity`), and predicts the recognised DNA target sequence (`RecSeq`) for specificity-determining subunits.
- **System completeness assessment**: Evaluates whether all required subunits of an RM system are present across the genome (`genome_complete`) or co-located within a defined distance on the same contig (`proximity_complete`).
- **Single-genome and batch modes**: Processes individual GenBank files or entire genome directories in parallel, outputting per-sample TSV files (`<sample_id>_RM.tsv`) and a combined table (`combined_RM_results.tsv`).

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
