#!/usr/bin/env bash
# Build a compact, versioned Kraken2 + Bracken database (<100 MB) from babykraken genomes.
set -euo pipefail

export PATH="${HOME}/.local/bin:${PATH}"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"

GENOMES_DIR="${REPO_ROOT}/genomes"
METADATA_TSV="${REPO_ROOT}/metadata/genomes.tsv"
OUTPUT_DIR="${REPO_ROOT}/dist"
CODE_VERSION_FILE="${REPO_ROOT}/VERSION"
DB_VERSION_FILE="${REPO_ROOT}/DB_VERSION"
DB_VERSION=""
USE_TODAY=0
MAX_DB_SIZE=99500000
MAX_ARTIFACT_BYTES=100000000
READ_LENGTHS="100,150"
KMER_LEN=35
THREADS="$(nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 4)"
TAXDUMP_TAR=""
PRUNE_TAXONOMY=1
ENABLE_MASKING=1
WORKDIR=""
KEEP_WORKDIR=0

usage() {
  cat <<EOF
Usage: $(basename "$0") [OPTIONS]

Build the babykraken Kraken2 + Bracken database and package a CalVer-versioned <100 MB release artifact.

Versioning:
  - DB_VERSION (CalVer, e.g. 2027.01.01) versions the database sequences/taxonomy artifact.
  - VERSION    (SemVer, e.g. 0.1.0)      versions the repository scripts/code recorded in DB metadata.

Options:
  -g, --genomes-dir DIR       Directory containing *.fna.gz genome files (default: ${GENOMES_DIR})
  -m, --metadata FILE         Metadata TSV file (default: ${METADATA_TSV})
  -o, --output-dir DIR        Output directory for versioned release artifact (default: ${OUTPUT_DIR})
  -v, --db-version CALVER     Database CalVer string, e.g. YYYY.MM.DD (default: read from ${DB_VERSION_FILE})
      --today                 Use today's UTC date (YYYY.MM.DD) as --db-version
  -s, --max-db-size BYTES     Kraken2 --max-db-size hash table cap in bytes (default: ${MAX_DB_SIZE})
  -r, --read-lengths LIST     Comma-separated Bracken read lengths (default: ${READ_LENGTHS})
  -k, --kmer-len INT          Kraken2/Bracken k-mer length (default: ${KMER_LEN})
  -t, --threads INT           Number of CPU threads (default: ${THREADS})
      --taxdump FILE          Use local NCBI taxdump.tar.gz instead of downloading
      --full-taxonomy         Keep full NCBI taxonomy instead of pruning to included lineages
      --no-masking            Disable low-complexity masking (default: masking ENABLED)
  -w, --workdir DIR           Working directory (default: temporary directory)
      --keep-workdir          Keep temporary working directory after build
  -h, --help                  Show this help message and exit
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    -g|--genomes-dir)          GENOMES_DIR="$2"; shift 2 ;;
    -m|--metadata)             METADATA_TSV="$2"; shift 2 ;;
    -o|--output-dir)           OUTPUT_DIR="$2"; shift 2 ;;
    -v|--db-version|--version) DB_VERSION="$2"; shift 2 ;;
    --today)                   USE_TODAY=1; shift ;;
    -s|--max-db-size)          MAX_DB_SIZE="$2"; shift 2 ;;
    -r|--read-lengths)         READ_LENGTHS="$2"; shift 2 ;;
    -k|--kmer-len)             KMER_LEN="$2"; shift 2 ;;
    -t|--threads)              THREADS="$2"; shift 2 ;;
    --taxdump)                 TAXDUMP_TAR="$2"; shift 2 ;;
    --full-taxonomy)           PRUNE_TAXONOMY=0; shift ;;
    --no-masking)              ENABLE_MASKING=0; shift ;;
    -w|--workdir)              WORKDIR="$2"; shift 2 ;;
    --keep-workdir)            KEEP_WORKDIR=1; shift ;;
    -h|--help)                 usage; exit 0 ;;
    *) echo "ERROR: Unknown argument: $1" >&2; usage >&2; exit 1 ;;
  esac
done

if [[ "${USE_TODAY}" -eq 1 ]]; then
  DB_VERSION="$(date -u +"%Y.%m.%d")"
elif [[ -z "${DB_VERSION}" ]]; then
  if [[ -f "${DB_VERSION_FILE}" ]]; then
    DB_VERSION="$(tr -d '[:space:]' < "${DB_VERSION_FILE}")"
  else
    echo "ERROR: No --db-version specified and ${DB_VERSION_FILE} not found." >&2
    exit 1
  fi
fi
# Strip optional leading 'db-' or 'v' prefix (e.g. db-2027.01.01 -> 2027.01.01)
DB_VERSION="${DB_VERSION#db-}"
DB_VERSION="${DB_VERSION#v}"

if [[ ! "${DB_VERSION}" =~ ^[0-9]{4}\.[0-9]{2}(\.[0-9]{2})?(\.[0-9]+)?$ ]]; then
  echo "ERROR: DB version '${DB_VERSION}' must follow CalVer (YYYY.MM.DD, YYYY.MM, or YYYY.MM.DD.N)." >&2
  exit 1
fi

CODE_VERSION="unknown"
if [[ -f "${CODE_VERSION_FILE}" ]]; then
  CODE_VERSION="$(tr -d '[:space:]' < "${CODE_VERSION_FILE}")"
  CODE_VERSION="${CODE_VERSION#v}"
fi

DB_NAME="babykraken-db-${DB_VERSION}"

# Verify required tools
for cmd in kraken2 kraken2-build kraken2-inspect bracken-build python3 tar gzip sha256sum; do
  if ! command -v "${cmd}" >/dev/null 2>&1; then
    echo "ERROR: Required command '${cmd}' not found in PATH." >&2
    exit 1
  fi
done

if [[ "${ENABLE_MASKING}" -eq 1 ]]; then
  # Kraken2 >=2.1.3 uses k2mask (in Kraken2 libdir or PATH); older versions use dustmasker
  K2_LIBDIR="$(dirname "$(readlink -f "$(command -v kraken2-build)")")"
  if ! command -v k2mask >/dev/null 2>&1 && [[ ! -x "${K2_LIBDIR}/k2mask" ]] && ! command -v dustmasker >/dev/null 2>&1; then
    echo "ERROR: Low-complexity masking requires 'k2mask' (Kraken2) or 'dustmasker' (ncbi-blast+)." >&2
    exit 1
  fi
fi

if [[ ! -d "${GENOMES_DIR}" ]]; then
  echo "ERROR: Genomes directory not found: ${GENOMES_DIR}" >&2
  exit 1
fi
GENOMES_DIR="$(cd "${GENOMES_DIR}" && pwd)"
mkdir -p "${OUTPUT_DIR}"
OUTPUT_DIR="$(cd "${OUTPUT_DIR}" && pwd)"
[[ -f "${METADATA_TSV}" ]] && METADATA_TSV="$(realpath "${METADATA_TSV}")"
[[ -n "${TAXDUMP_TAR}" && -f "${TAXDUMP_TAR}" ]] && TAXDUMP_TAR="$(realpath "${TAXDUMP_TAR}")"

shopt -s nullglob
FASTA_GZ_FILES=("${GENOMES_DIR}"/*.fna.gz)
shopt -u nullglob
if [[ "${#FASTA_GZ_FILES[@]}" -eq 0 ]]; then
  echo "ERROR: No *.fna.gz files found in ${GENOMES_DIR}" >&2
  exit 1
fi

CREATED_TEMP=0
if [[ -z "${WORKDIR}" ]]; then
  WORKDIR="$(mktemp -d -t babykraken-build.XXXXXX)"
  CREATED_TEMP=1
else
  mkdir -p "${WORKDIR}"
  WORKDIR="$(cd "${WORKDIR}" && pwd)"
fi

cleanup() {
  if [[ "${CREATED_TEMP}" -eq 1 && "${KEEP_WORKDIR}" -eq 0 && -d "${WORKDIR}" ]]; then
    rm -rf "${WORKDIR}"
  fi
}
trap cleanup EXIT

DB_DIR="${WORKDIR}/${DB_NAME}"
STAGE_DIR="${WORKDIR}/staging"
TAX_RAW_DIR="${WORKDIR}/taxdump_raw"
mkdir -p "${DB_DIR}/taxonomy" "${DB_DIR}/library" "${STAGE_DIR}" "${TAX_RAW_DIR}"

echo "=== Building ${DB_NAME} ==="
echo "  Genomes dir   : ${GENOMES_DIR} (${#FASTA_GZ_FILES[@]} FASTA archives)"
echo "  Max DB size   : ${MAX_DB_SIZE} bytes"
echo "  Bracken reads : ${READ_LENGTHS} bp (k=${KMER_LEN})"
echo "  LC masking    : $([[ "${ENABLE_MASKING}" -eq 1 ]] && echo "ENABLED" || echo "DISABLED")"
echo "  Prune taxdump : $([[ "${PRUNE_TAXONOMY}" -eq 1 ]] && echo "ENABLED" || echo "DISABLED")"
echo "  Threads       : ${THREADS}"

# Step 1: Decompress genome FASTAs into staged biological + synthetic adapter FASTAs and extract included taxids
echo "[1/6] Staging genome FASTA sequences..."
COMBINED_FASTA="${STAGE_DIR}/babykraken_biological.fna"
ADAPTERS_FASTA="${STAGE_DIR}/babykraken_adapters.fna"
: > "${COMBINED_FASTA}"
: > "${ADAPTERS_FASTA}"
for fgz in "${FASTA_GZ_FILES[@]}"; do
  if [[ "$(basename "${fgz}")" == *synthetic*adapter* ]]; then
    gzip -dc "${fgz}" >> "${ADAPTERS_FASTA}"
  else
    gzip -dc "${fgz}" >> "${COMBINED_FASTA}"
  fi
done

python3 - "${COMBINED_FASTA}" "${ADAPTERS_FASTA}" "${STAGE_DIR}/included_taxids.txt" <<'PYEOF'
import os
import re
import sys

bio_path, adap_path, out_path = sys.argv[1], sys.argv[2], sys.argv[3]
taxids = set()
seq_count = 0
for p in (bio_path, adap_path):
    if not os.path.exists(p):
        continue
    with open(p) as fh:
        for line in fh:
            if line.startswith(">"):
                seq_count += 1
                m = re.search(r"(?:^|\|)kraken:taxid\|(\d+)", line.split()[0])
                if not m:
                    raise SystemExit(f"ERROR: Missing '|kraken:taxid|<ID>' in FASTA header: {line.strip()}")
                taxids.add(int(m.group(1)))

with open(out_path, "w") as out:
    for tid in sorted(taxids):
        out.write(f"{tid}\n")
print(f"  Staged {seq_count} sequences across {len(taxids)} distinct NCBI TaxIDs.")
PYEOF

# Step 2: Obtain and prepare NCBI taxonomy
echo "[2/6] Preparing NCBI taxonomy..."
if [[ -n "${TAXDUMP_TAR}" ]]; then
  if [[ ! -f "${TAXDUMP_TAR}" ]]; then
    echo "ERROR: Specified --taxdump file does not exist: ${TAXDUMP_TAR}" >&2
    exit 1
  fi
  cp "${TAXDUMP_TAR}" "${TAX_RAW_DIR}/taxdump.tar.gz"
else
  echo "  Downloading NCBI taxdump.tar.gz..."
  curl -fsSL "https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz" -o "${TAX_RAW_DIR}/taxdump.tar.gz"
fi
tar -xzf "${TAX_RAW_DIR}/taxdump.tar.gz" -C "${TAX_RAW_DIR}" nodes.dmp names.dmp merged.dmp

python3 - "${TAX_RAW_DIR}" "${STAGE_DIR}/included_taxids.txt" "${DB_DIR}/taxonomy" "${PRUNE_TAXONOMY}" "${COMBINED_FASTA}" "${ADAPTERS_FASTA}" <<'PYEOF'
import os
import sys

raw_dir, tids_file, out_dir = sys.argv[1], sys.argv[2], sys.argv[3]
prune = int(sys.argv[4]) == 1
fasta_paths = [p for p in sys.argv[5:] if os.path.exists(p) and os.path.getsize(p) > 0]

# Normalize 2025+ NCBI top-level rank names so Kraken2 emits classic D / R1 rank codes
# instead of bare digits ('1', '2') that break Bracken's KrakenUniq auto-detection heuristic.
RANK_COMPAT = {
    "domain": "superkingdom",
    "acellular root": "superkingdom",
    "cellular root": "no rank",
    "realm": "no rank",
}

def normalize_node_line(line: str) -> str:
    cols = line.split("\t|\t")
    if len(cols) >= 3:
        rnk = cols[2].strip()
        if rnk in RANK_COMPAT:
            cols[2] = RANK_COMPAT[rnk]
            return "\t|\t".join(cols)
    return line

merged = {}
with open(os.path.join(raw_dir, "merged.dmp")) as fh:
    for line in fh:
        parts = [p.strip() for p in line.split("|")]
        if len(parts) >= 2 and parts[0] and parts[1]:
            merged[int(parts[0])] = int(parts[1])

parents = {}
node_lines = {}
with open(os.path.join(raw_dir, "nodes.dmp")) as fh:
    for line in fh:
        parts = [p.strip() for p in line.split("|")]
        tid, pid = int(parts[0]), int(parts[1])
        parents[tid] = pid
        node_lines[tid] = normalize_node_line(line)

raw_tids = [int(x.strip()) for x in open(tids_file) if x.strip()]
remap = {}
target_tids = set()
for tid in raw_tids:
    if tid in parents:
        target_tids.add(tid)
    elif tid in merged and merged[tid] in parents:
        remap[tid] = merged[tid]
        target_tids.add(merged[tid])
    else:
        raise SystemExit(f"ERROR: TaxID {tid} not found in NCBI nodes.dmp or merged.dmp")

if remap:
    print(f"  Remapping {len(remap)} merged NCBI TaxIDs in staged FASTAs: {remap}")
    for fp in fasta_paths:
        tmp_fa = fp + ".remap"
        with open(fp) as fin, open(tmp_fa, "w") as fout:
            for line in fin:
                if line.startswith(">"):
                    for old_id, new_id in remap.items():
                        line = line.replace(f"kraken:taxid|{old_id}", f"kraken:taxid|{new_id}")
                fout.write(line)
        os.replace(tmp_fa, fp)

if prune:
    keep = {1}
    for tid in target_tids:
        cur = tid
        while cur not in keep:
            keep.add(cur)
            if cur not in parents:
                raise SystemExit(f"ERROR: Broken parent chain at TaxID {cur}")
            cur = parents[cur]
else:
    keep = set(node_lines.keys())

with open(os.path.join(out_dir, "nodes.dmp"), "w") as out_nodes:
    for tid in sorted(keep):
        out_nodes.write(node_lines[tid])

with open(os.path.join(raw_dir, "names.dmp")) as fh, open(os.path.join(out_dir, "names.dmp"), "w") as out_names:
    for line in fh:
        tid = int(line.split("|", 1)[0].strip())
        if not prune or tid in keep:
            out_names.write(line)

if prune:
    print(f"  Pruned NCBI taxonomy from {len(parents):,} nodes down to {len(keep):,} lineage nodes (ranks normalized for Bracken).")
else:
    print(f"  Prepared full NCBI taxonomy ({len(keep):,} nodes; ranks normalized for Bracken).")
PYEOF

# Step 3: Add sequences to Kraken2 library (low-complexity masking on biological genomes; adapters unmasked)
echo "[3/6] Adding genomes to Kraken2 library..."
if [[ -s "${COMBINED_FASTA}" ]]; then
  ADD_ARGS=(--add-to-library "${COMBINED_FASTA}" --db "${DB_DIR}" --threads "${THREADS}")
  if [[ "${ENABLE_MASKING}" -eq 0 ]]; then
    ADD_ARGS+=(--no-masking)
  fi
  kraken2-build "${ADD_ARGS[@]}"
fi
if [[ -s "${ADAPTERS_FASTA}" ]]; then
  kraken2-build --add-to-library "${ADAPTERS_FASTA}" --db "${DB_DIR}" --threads "${THREADS}" --no-masking
fi

# Step 4: Build Kraken2 database capped at --max-db-size
echo "[4/6] Building Kraken2 database (max-db-size=${MAX_DB_SIZE})..."
kraken2-build --build --db "${DB_DIR}" --max-db-size "${MAX_DB_SIZE}" --threads "${THREADS}" --kmer-len "${KMER_LEN}"

# Step 5: Build Bracken k-mer distribution files for requested read lengths
echo "[5/6] Building Bracken k-mer distributions for read lengths: ${READ_LENGTHS}..."
IFS=',' read -r -a RLEN_ARRAY <<< "${READ_LENGTHS}"
for rlen in "${RLEN_ARRAY[@]}"; do
  rlen="$(echo "${rlen}" | tr -d '[:space:]')"
  [[ -z "${rlen}" ]] && continue
  bracken-build -d "${DB_DIR}" -t "${THREADS}" -k "${KMER_LEN}" -l "${rlen}"
done

# Step 6: Clean temporary build files, generate inspect.txt + metadata, and package versioned tarball
echo "[6/6] Cleaning intermediate files and packaging release artifact..."
kraken2-build --clean --db "${DB_DIR}"
rm -f "${DB_DIR}/database.kraken" "${DB_DIR}"/database*mers.kraken "${DB_DIR}/seqid2taxid.map"
rm -rf "${DB_DIR}/library" "${DB_DIR}/taxonomy"

kraken2-inspect --db "${DB_DIR}" --threads "${THREADS}" > "${DB_DIR}/inspect.txt"

if [[ -f "${METADATA_TSV}" ]]; then
  cp "${METADATA_TSV}" "${DB_DIR}/genomes.tsv"
fi

BUILD_DATE="$(date -u +"%Y-%m-%dT%H:%M:%SZ")"
TAXDUMP_DATE="$(date -u -r "${TAX_RAW_DIR}/nodes.dmp" +"%Y-%m-%d" 2>/dev/null || echo "unknown")"
PANEL_SHA256="$(
  {
    [[ -f "${METADATA_TSV}" ]] && sha256sum "${METADATA_TSV}" | awk '{print $1}'
    sha256sum "${FASTA_GZ_FILES[@]}" | awk '{print $1}'
  } | sha256sum | awk '{print $1}'
)"

cat > "${DB_DIR}/VERSION" <<EOF
name=babykraken
db_version=${DB_VERSION}
code_version=${CODE_VERSION}
build_date=${BUILD_DATE}
taxdump_date=${TAXDUMP_DATE}
panel_sha256=${PANEL_SHA256}
kmer_len=${KMER_LEN}
max_db_size=${MAX_DB_SIZE}
bracken_read_lengths=${READ_LENGTHS}
low_complexity_masking=${ENABLE_MASKING}
pruned_taxonomy=${PRUNE_TAXONOMY}
genomes_count=${#FASTA_GZ_FILES[@]}
EOF

TARBALL="${OUTPUT_DIR}/${DB_NAME}.tar.gz"
COMPRESSOR="gzip"
if command -v pigz >/dev/null 2>&1; then
  COMPRESSOR="pigz"
fi
(
  cd "${WORKDIR}"
  tar -cf - "${DB_NAME}" | "${COMPRESSOR}" -9 > "${TARBALL}"
)
(
  cd "${OUTPUT_DIR}"
  sha256sum "$(basename "${TARBALL}")" > "$(basename "${TARBALL}").sha256"
)

UNPACKED_BYTES="$(du -sb "${DB_DIR}" | awk '{print $1}')"
TARBALL_BYTES="$(stat -c '%s' "${TARBALL}")"

echo ""
echo "=== Build Summary (${DB_NAME}) ==="
ls -lh "${DB_DIR}"
echo "  Unpacked DB total : ${UNPACKED_BYTES} bytes ($(awk "BEGIN {printf \"%.2f\", ${UNPACKED_BYTES}/1000000}") MB / $(awk "BEGIN {printf \"%.2f\", ${UNPACKED_BYTES}/1048576}") MiB)"
echo "  Release artifact  : ${TARBALL}"
echo "  Artifact size     : ${TARBALL_BYTES} bytes ($(awk "BEGIN {printf \"%.2f\", ${TARBALL_BYTES}/1000000}") MB / $(awk "BEGIN {printf \"%.2f\", ${TARBALL_BYTES}/1048576}") MiB)"
echo "  SHA256            : $(cat "${TARBALL}.sha256")"

if [[ "${TARBALL_BYTES}" -ge "${MAX_ARTIFACT_BYTES}" ]]; then
  echo "WARNING: Artifact size (${TARBALL_BYTES} bytes) exceeds 100 MB (${MAX_ARTIFACT_BYTES} bytes)!" >&2
  exit 2
fi
echo "SUCCESS: ${DB_NAME} built and verified under 100 MB."
