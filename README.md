[![Build Status](https://github.com/tseemann/babykraken/actions/workflows/release.yml/badge.svg)](https://github.com/tseemann/babykraken/actions/workflows/release.yml)
[![License: GPL v3](https://img.shields.io/badge/License-GPL%20v3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)

# babykraken

Very small Kraken2 + Bracken database (<100 MB) for public-health microbiology pipelines

## Introduction

<img src="babykraken-logo.png" alt="babykraken logo" align="right" width="256">

[Kraken2](https://ccb.jhu.edu/software/kraken2/) and [Bracken](https://ccb.jhu.edu/software/bracken/) are widely used for taxonomic classification and species abundance estimation of sequencing reads. Standard pre-built databases such as [Minikraken](https://ccb.jhu.edu/software/kraken2/downloads.shtml) (5.5–8 GB) or [PlusPF](https://benlangmead.github.io/aws-indexes/k2) (8–70+ GB) are far too large to bundle directly with bioinformatics pipelines or use in fast CI / quick-start workflows.

**babykraken** provides a curated, self-contained **<100 MB** Kraken2 + Bracken database tailored specifically for **public-health microbiology laboratories**, covering **Bacteria**, **Viruses**, and **Fungi**, alongside sequencing controls, a human mtDNA host marker, and all known NGS sequencing adapters:

- **Fits under GitHub's 100 MB file-size limit** — both the unpacked database (`hash.k2d` ~98 MB) and the versioned `.tar.gz` release artifact (~72 MB) stay strictly under 100 MB (`100 MiB`).
- **Includes Bracken support** — pre-computed k-mer distributions for **100 bp** and **150 bp** reads (`database100mers.kmer_distrib`, `database150mers.kmer_distrib`).
- **Reproducible & transparent** — all plasmid-filtered source FASTA files (`genomes/*.fna.gz`), curation metadata (`metadata/genomes.tsv`), and build scripts (`scripts/`) live directly in this repository, while built binary databases are published as CalVer-versioned **GitHub Release artifacts** (`babykraken-db-<YYYY.MM.DD>.tar.gz`).

---

## Database Design & Curation

### 1. Public-Health Microbiology Panel (177 Taxa)

One representative genome is included for each major microbial species encountered in clinical and public-health reference laboratories, with primary emphasis on bacteria followed by viruses and fungi:

| Domain / Group | Taxa | Highlights & Clinical Scope |
| :--- | ---: | :--- |
| **Bacteria** | **121** | Foodborne & enteric (*Salmonella enterica*, *Escherichia coli*, all 4 *Shigella* spp., *Campylobacter* spp., *Listeria* spp., *Vibrio* spp., *Yersinia* spp., *Clostridioides difficile*), ESKAPE & AMR nosocomial pathogens (*S. aureus*, *E. faecium*, *K. pneumoniae*, *A. baumannii*, *P. aeruginosa*, *Enterobacter* spp.), respiratory & meningitis (*S. pneumoniae*, *S. pyogenes*, *S. agalactiae*, *N. meningitidis*, *H. influenzae*, *B. pertussis*, *L. pneumophila*, *C. diphtheriae*), *Mycobacterium* spp. (TB, leprosy, NTM), STI (*N. gonorrhoeae*, *C. trachomatis*, *T. pallidum*), zoonotic & high-consequence (*B. anthracis*, *Y. pestis*, *F. tularensis*, *B. pseudomallei*, *Brucella*, *Coxiella*, *Leptospira*, *Borreliella*, *Rickettsia*), and clinical anaerobes / HACEK |
| **Viruses** | **41** | Respiratory (SARS-CoV-2, MERS-CoV, seasonal HCoVs, Influenza A & B, RSV, hMPV, PIV-3, Enterovirus A & C, Rhinovirus A, Adenovirus C), vaccine-preventable & exanthem (Measles, Mumps, Rubella, VZV, Parvovirus B19), enteric & hepatitis (Norovirus, Rotavirus A, HAV, HBV, HCV, HEV), bloodborne & herpesviruses (HIV-1, HSV-1, HSV-2, CMV, EBV, HPV-16), arboviruses & outbreak pathogens (Mpox, Dengue, Zika, West Nile, Yellow fever, Chikungunya, Rabies, Ebola, Lassa), plus **PhiX174** (`NC_001422.1`) Illumina spike-in control |
| **Fungi** | **13** | Priority clinical yeasts, molds, and dermatophytes including ***Candidozyma auris*** (*Candida auris*), ***Nakaseomyces glabratus*** (*Candida glabrata*), *Candida albicans*, *Lodderomyces parapsilosis* (*Candida parapsilosis*), *Candida tropicalis*, *Pichia kudriavzevii* (*Candida krusei*), *Cryptococcus neoformans*, *Cryptococcus gattii*, *Aspergillus fumigatus*, *Aspergillus flavus*, *Trichophyton mentagrophytes*, *Pneumocystis jirovecii*, and *Saccharomyces cerevisiae* |
| **Host Marker** | **1** | Human mitochondrial DNA (`NC_012920.1`, rCRS, 16.6 kb) assigned to *Homo sapiens* (`taxid:9606`) to detect human host read carry-over |
| **Synthetic** | **1** | **All known NGS sequencing adapters, primers & linkers** (1,345 unique `>=35 bp` constructs across Illumina TruSeq/Nextera/NovaSeq polyG, Oxford Nanopore Ligation/Rapid/Barcoding, PacBio SMRTbell/Kinnex, MGI/BGI DNBSEQ, Element AVITI, Ion Torrent, FastQC, BBMap, and NCBI `UniVec_Core`) assigned to NCBI **`synthetic construct` (`taxid:32630`)** under `other sequences -> artificial sequences` |

Across all 177 entries, the repository bundles **647.74 Mbp** of sequence (`1,727` chromosomal, viral, mitochondrial, and adapter sequences in `180.96 MiB` of `.fna.gz` files), with **180 plasmids excluded**.

### 2. Key Technical Choices

- **Closed Genomes & GTDB Species Representatives**:
  - **100% (`121/121`)** of bacterial genomes and **100% (`41/41`)** of viral genomes are closed **`Complete Genome`** assemblies.
  - **12/13** fungal genomes are closed `Complete Genome` or `Chromosome`-level reference assemblies (only unculturable *Pneumocystis jirovecii* uses its RefSeq contig-level reference).
  - Bacterial selections are cross-referenced against **GTDB** species-cluster representatives, adopting the GTDB representative directly whenever it is a closed RefSeq genome (`77/121`) and upgrading draft/MAG GTDB representatives to closed NCBI RefSeq reference genomes.
- **Plasmid Exclusion**:
  - Mobile plasmids (and yeast 2-micron plasmids) are removed from bacterial and fungal assemblies (`180` plasmid sequences excluded) using both NCBI's `sequence_report.jsonl` (`assignedMoleculeLocationType == "Plasmid"`) and FASTA header screening, while preserving secondary bacterial chromosomes (e.g. *Vibrio*, *Burkholderia*, *Brucella*), multi-chromosome fungal genomes, and multi-segment viral genomes (Influenza A/B, Rotavirus A, Lassa).
  - Excluding promiscuous plasmids prevents horizontally transferred AMR/conjugative elements from causing false cross-species hits or pushing k-mers up to family/order LCAs.
- **Low-Complexity Masking**:
  - Low-complexity sequences in all biological genomes are masked during library construction (`k2mask` / `dustmasker`) to suppress false-positive k-mer hits in repetitive or homopolymeric regions, while synthetic sequencing adapters are added unmasked so repeat/homopolymer-bearing adapters (e.g. PacBio SMRTbell, 2-color polyG read-through) remain indexable.
- **Unified & Pruned NCBI Taxonomy**:
  - All domains share a single unified **NCBI Taxonomy** (since GTDB covers only Bacteria/Archaea).
  - During database construction, `nodes.dmp` and `names.dmp` are pruned to the exact ancestral lineages of the included TaxIDs, shrinking `taxo.k2d` from ~75 MB down to **<50 KB** so >99.8% of the 100 MB budget is dedicated to `hash.k2d` k-mers (`kraken2-build --max-db-size`).

---

## Quick Start (Using a Release Database)

Download the latest CalVer database release artifact from the [GitHub Releases](https://github.com/tseemann/babykraken/releases) page:

```bash
DB_VER="2027.01.01"
curl -fsSLO "https://github.com/tseemann/babykraken/releases/download/db-${DB_VER}/babykraken-db-${DB_VER}.tar.gz"
curl -fsSLO "https://github.com/tseemann/babykraken/releases/download/db-${DB_VER}/babykraken-db-${DB_VER}.tar.gz.sha256"
sha256sum -c "babykraken-db-${DB_VER}.tar.gz.sha256"

tar -xzf "babykraken-db-${DB_VER}.tar.gz"
```

Run **Kraken2** and **Bracken** (`100` or `150` bp reads):

```bash
kraken2 \
  --db "babykraken-db-${DB_VER}" \
  --threads 4 \
  --report sample.kreport \
  --paired R1.fastq.gz R2.fastq.gz > sample.kraken

bracken \
  -d "babykraken-db-${DB_VER}" \
  -i sample.kreport \
  -o sample.bracken \
  -w sample.breport \
  -r 150 \
  -l S
```

Each extracted `babykraken-db-<DB_VER>/` directory contains:

| File | Description |
| :--- | :--- |
| `hash.k2d`, `opts.k2d`, `taxo.k2d` | Core Kraken2 database index files |
| `database100mers.kmer_distrib` | Bracken k-mer distribution for ~100 bp reads |
| `database150mers.kmer_distrib` | Bracken k-mer distribution for ~150 bp reads |
| `inspect.txt` | Output of `kraken2-inspect` summarizing minimizer counts across all taxa |
| `genomes.tsv` | Complete metadata table of all assemblies included in the build |
| `VERSION` | Provenance manifest (`db_version`, `code_version`, `panel_sha256`, `taxdump_date`, build parameters) |

---

## Versioning: Database (CalVer) vs. Repository Code (SemVer)

To cleanly distinguish sequence/taxonomy database updates from repository script or documentation changes, **babykraken** maintains two separate version identifiers and git tag namespaces:

| Track | File | Format | Git Tag | When to Bump | Triggers DB Artifact Build? |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Database** | `DB_VERSION` | **CalVer** `YYYY.MM.DD` (optional `.N` same-day patch, e.g. `2027.01.01`) | `db-<CALVER>` (e.g. `db-2027.01.01`) | Genomes/adapters added, removed, or updated in `genomes/` or `metadata/genomes.tsv`; NCBI taxonomy refresh; k-mer/masking parameter changes | **Yes** — publishes `babykraken-db-<CALVER>.tar.gz` to GitHub Releases |
| **Code** | `VERSION` | **SemVer** `MAJOR.MINOR.PATCH` (e.g. `0.1.0`) | `v<SEMVER>` (e.g. `v0.1.0`) | Changes to `scripts/`, CI workflows, or documentation that do not alter the database content | **No** — runs fast validation CI only (`ci.yml`) |

Every built database records **both** `db_version` and `code_version`, along with a deterministic `panel_sha256` checksum across `metadata/genomes.tsv` and `genomes/*.fna.gz` plus `taxdump_date`, inside its `VERSION` file.

---

## Repository Structure

> **Note:** Built binary database files (`.k2d`, `.kmer_distrib`, `.tar.gz`) are **not** stored in git. Instead, the repository tracks the curated metadata, compressed plasmid-free FASTAs, and build scripts, and publishes CalVer-versioned database tarballs as GitHub Release artifacts.

```text
babykraken/
├── DB_VERSION                     # Database CalVer version (e.g. 2027.01.01 -> tag db-2027.01.01)
├── VERSION                        # Repository code SemVer version (e.g. 0.1.0 -> tag v0.1.0)
├── metadata/
│   └── genomes.tsv                # Curated metadata table for all 177 panel entries
├── genomes/
│   └── *.fna.gz                   # Plasmid-filtered, Kraken2-tagged (|kraken:taxid|<ID>) FASTAs
├── scripts/
│   ├── download_genomes.py        # Downloads genomes via NCBI datasets/efetch, strips plasmids, builds adapters
│   └── build_db.sh                # Builds Kraken2 + Bracken DB (<100 MB) and packages babykraken-db-<CALVER>.tar.gz
└── .github/workflows/
    ├── ci.yml                     # Fast script, version, and FASTA/TSV validation on pushes, PRs, and v* tags
    └── release.yml                # Automated DB build & GitHub Release artifact publisher on db-* tags
```

### Metadata Schema (`metadata/genomes.tsv`)

| Column | Description |
| :--- | :--- |
| `genome_id` | Unique slug matching `genomes/<genome_id>.fna.gz` |
| `domain` | `Bacteria`, `Viruses`, `Fungi`, `Eukaryota`, or `Synthetic` |
| `category` | Public-health functional category (e.g. `enteric`, `nosocomial_amr`, `clinical_yeast`, `sequencing_adapters`) |
| `ncbi_taxid` | Species-level NCBI Taxonomy ID embedded as `\|kraken:taxid\|<ID>` in FASTA headers |
| `scientific_name` | Current NCBI Taxonomy scientific name |
| `common_name` | Familiar clinical / historical name (e.g. *Candida auris*, *Candida glabrata*, *SARS-CoV-2*) |
| `source_type` | `ncbi_assembly`, `ncbi_nuccore`, or `synthetic_adapters` |
| `accession` | NCBI RefSeq/GenBank accession (`GCF_*`, `GCA_*`, `NC_*`) or `SYNTHETIC_ADAPTERS` |
| `assembly_level` | `Complete Genome`, `Chromosome`, `Contig`, or `Synthetic` |
| `gtdb_species` | Corresponding GTDB species cluster (`s__*`) for bacteria (`-` otherwise) |
| `is_gtdb_rep` | `yes` if the assembly is the exact GTDB species representative (`no` or `-` otherwise) |
| `exclude_plasmids` | `yes` if plasmids are stripped during preparation (`no` for viruses/controls/adapters) |
| `sequences_kept` | Number of chromosomal/viral/adapter sequences retained in `fasta_path` |
| `plasmids_removed` | Number of plasmid sequences excluded from the raw assembly |
| `sequence_length_bp` | Exact post-filtering sequence length (bp) stored in `fasta_path` |
| `fasta_path` | Relative repository path (`genomes/<genome_id>.fna.gz`) |

---

## Building or Customizing the Database Locally

### Prerequisites

- **Kraken2** (`>= 2.1.5`, recommended `>= 2.17.1`, including `kraken2`, `kraken2-build`, `kraken2-inspect`, and `k2mask` or `dustmasker` from `ncbi-blast+`; note Ubuntu's older `2.1.3-1` package has an upstream report rank-code bug fixed in `>= 2.1.5`)
- **Bracken** (`>= 2.9`, recommended `v3.1`, including `bracken` and `bracken-build`)
- **Python** (`>= 3.9`)
- **NCBI `datasets` CLI** (`>= 16`, only needed when re-downloading or adding new genomes via `scripts/download_genomes.py`)

### 1. Build from the Bundled Genomes

Because `genomes/*.fna.gz` are already included in this repository with `|kraken:taxid|<ID>` headers and plasmids removed, building the database requires only `kraken2`, `bracken`, and internet access (or `--taxdump`) for NCBI `taxdump.tar.gz`:

```bash
./scripts/build_db.sh --output-dir dist --threads 8
```

Key options for `scripts/build_db.sh`:
- `-v, --db-version CALVER` — Override database CalVer string (defaults to `DB_VERSION`; produces `dist/babykraken-db-<CALVER>.tar.gz` and `.sha256`).
- `--today` — Stamp today's UTC date (`YYYY.MM.DD`) as the database CalVer.
- `-s, --max-db-size BYTES` — Cap Kraken2 `hash.k2d` size in bytes (default: `99500000`, yielding `~98.2 MB` / `93.6 MiB` unpacked and `~71.6 MB` / `68.3 MiB` `.tar.gz`, keeping both unpacked DB and archive under 100 MB).
- `-r, --read-lengths LIST` — Comma-separated Bracken read lengths (default: `100,150`).
- `--taxdump FILE` — Path to a local NCBI `taxdump.tar.gz` for offline builds.
- `--full-taxonomy` — Retain the unpruned NCBI taxonomy tree (increases `taxo.k2d` by ~75 MB).
- `--no-masking` — Disable low-complexity masking (enabled by default).

### 2. Refresh or Modify Included Genomes

To add or swap genomes, edit `metadata/genomes.tsv` and run:

```bash
./scripts/download_genomes.py
```

Pass `--force` to re-download and re-filter all entries from scratch.

### 3. Publishing Releases

- **New Database Release (CalVer)**:
  1. Update `DB_VERSION` to the release date (e.g. `2027.01.01`, or `2027.01.01.1` for a same-day revision) and commit any sequence/metadata updates.
  2. Tag and push with the `db-` prefix:
     ```bash
     git tag db-2027.01.01
     git push origin master --tags
     ```
  3. GitHub Actions (`.github/workflows/release.yml`) automatically builds `babykraken-db-2027.01.01.tar.gz`, smoke-tests Kraken2 + Bracken classification, verifies the `<100 MB` limit, and attaches `babykraken-db-2027.01.01.tar.gz`, `.sha256`, and `-inspect.txt` to the GitHub Release.

- **Code-Only Release (SemVer)**:
  1. Bump `VERSION` (e.g. `0.1.1`) and commit script/workflow/doc changes.
  2. Tag `git tag v0.1.1 && git push origin master --tags` (runs validation CI in `.github/workflows/ci.yml` without rebuilding an unchanged database).

---

## License

babykraken is free software, released under the
[GPL 3.0](https://raw.githubusercontent.com/tseemann/babykraken/master/LICENSE).

## Issues

Please submit suggestions and bug reports to the
[Issue Tracker](https://github.com/tseemann/babykraken/issues).

## Author

[Torsten Seemann](https://twitter.com/torstenseemann)
