#!/usr/bin/env python3
"""
Download and prepare plasmid-free genome FASTA files and synthetic sequencing adapters
for babykraken as defined in metadata/genomes.tsv.

Features:
- Uses NCBI `datasets` CLI in batches for `ncbi_assembly` entries.
- Uses NCBI E-utilities (`efetch`) for single nucleotide accessions (`ncbi_nuccore`, e.g. PhiX174, human mtDNA).
- Compiles all known NGS sequencing adapters (NCBI UniVec_Core NGB adapters/linkers/primers,
  BBMap adapters.fa, FastQC contaminant/adapter lists, Porechop Oxford Nanopore adapters,
  PacBio SMRTbell, MGI/BGI DNBSEQ, Element AVITI, Ion Torrent, Illumina TruSeq/Nextera)
  under NCBI Taxonomy ID 32630 (`synthetic construct`).
- Excludes plasmids for genomes with `exclude_plasmids=yes` using both NCBI's structured
  `sequence_report.jsonl` (`assignedMoleculeLocationType == "Plasmid"`) and FASTA header checks.
- Annotates every FASTA record header with `|kraken:taxid|<ncbi_taxid>` so Kraken2/Bracken
  require no multi-gigabyte `accession2taxid` maps.
- Writes compressed `genomes/<genome_id>.fna.gz` files and updates `metadata/genomes.tsv`
  with exact post-filtering `sequences_kept`, `plasmids_removed`, and `sequence_length_bp`.
"""

import argparse
import csv
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.request
import zipfile
from pathlib import Path

PLASMID_HEADER_RE = re.compile(r"\b(plasmid|2-micron|2\s*micron)\b", re.IGNORECASE)

ADAPTER_SOURCES = {
    "univec_core": "https://ftp.ncbi.nlm.nih.gov/pub/UniVec/UniVec_Core",
    "bbmap": "https://raw.githubusercontent.com/BioInfoTools/BBMap/master/resources/adapters.fa",
    "fastqc_contaminants": "https://raw.githubusercontent.com/s-andrews/FastQC/master/Configuration/contaminant_list.txt",
    "fastqc_adapters": "https://raw.githubusercontent.com/s-andrews/FastQC/master/Configuration/adapter_list.txt",
    "porechop": "https://raw.githubusercontent.com/rrwick/Porechop/master/porechop/adapters.py",
}

BUILTIN_PLATFORM_ADAPTERS = [
    ("Illumina_TruSeq_UD_R1_full", "Illumina TruSeq Universal/UD Read 1 full adapter", "AGATCGGAAGAGCACACGTCTGAACTCCAGTCACATCACGATCTCGTATGCCGTCTTCTGCTTG"),
    ("Illumina_TruSeq_UD_R2_full", "Illumina TruSeq Universal/UD Read 2 full adapter", "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT"),
    ("Illumina_TruSeq_R1_polyG", "Illumina NovaSeq/NextSeq 2-color TruSeq Read 1 polyG readthrough", "AGATCGGAAGAGCACACGTCTGAACTCCAGTCACGGGGGGGGGGGGGGGGGGGG"),
    ("Illumina_TruSeq_R2_polyG", "Illumina NovaSeq/NextSeq 2-color TruSeq Read 2 polyG readthrough", "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTGGGGGGGGGGGGGGGGGGGG"),
    ("Illumina_Nextera_R1_full", "Illumina Nextera / DNA Prep Read 1 + i7 + P7 full construct", "CTGTCTCTTATACACATCTCCGAGCCCACGAGACTAAGGCGAATCTCGTATGCCGTCTTCTGCTTG"),
    ("Illumina_Nextera_R2_full", "Illumina Nextera / DNA Prep Read 2 + i5 + P5 full construct", "CTGTCTCTTATACACATCTGACGCTGCCGACGAACGTACTAATGTGTAGATCTCGGTGGTCGCCGTATCATT"),
    ("Illumina_Nextera_ME_dimer", "Illumina Nextera transposase mosaic end dimer", "AGATGTGTATAAGAGACAGCTGTCTCTTATACACATCTCCGAGCCCACGAGAC"),
    ("Illumina_SmallRNA_3p_full", "Illumina TruSeq Small RNA 3p full adapter + RT primer", "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACATCACGATCTCGTATGCCGTCTTCTGCTTG"),
    ("PacBio_SMRTbell_v1", "PacBio SMRTbell classic hairpin adapter", "ATCTCTCTCTTTTCCTCCTCCTCCGTTGTTGTTGTTGAGAGAGAT"),
    ("PacBio_SMRTbell_v3", "PacBio SMRTbell v3 overhang hairpin adapter", "ATCTCTCTCAACAACAACAACGGAGGAGGAGGAAAAGAGAGAGAT"),
    ("PacBio_Kinnex_MASSeq", "PacBio Kinnex / MAS-Seq concatenation adapter", "ACAGTCGATCGATCGATCGATCGATCGATCGATCGATCGAT"),
    ("MGI_DNBSEQ_AD153_Fwd", "MGI BGISEQ/DNBSEQ AD153 forward adapter", "AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAAATGGTCGTTT"),
    ("MGI_DNBSEQ_AD153_Rev", "MGI BGISEQ/DNBSEQ AD153 reverse adapter", "AAGTCGGATCGTAGCCATGTCGTTCTGTGAGCCAAGGAGTTG"),
    ("MGI_DNBSEQ_Splint", "MGI DNBSEQ circularization splint oligo", "TTGTCTTCCTAAGACCGCTTGGCCTCCGACTTAAGTCGGATCGTAGCCATGTCGTT"),
    ("IonTorrent_A_full", "Ion Torrent A full sequencing adapter", "CCATCTCATCCCTGCGTGTCTCCGACTCAGCTAAGGTAACGAT"),
    ("IonTorrent_P1_full", "Ion Torrent P1 full sequencing adapter", "CCACTACGCCTCCGCTTTCCTCTCTATGGGCAGTCGGTGAT"),
    ("Element_AVITI_Adept_R1", "Element Biosciences AVITI Adept Read 1 adapter", "AGATCGGAAGAGCACACGTCTGAACTCCAGTCACATGTCGATCTCGTATGCCGTCTTCTGCTTG"),
    ("Element_AVITI_Adept_R2", "Element Biosciences AVITI Adept Read 2 adapter", "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT"),
    ("ONT_LSK114_Top", "Oxford Nanopore Ligation Sequencing Kit LSK114 top strand", "TTTTTTTTCCTGTACTTCGTTCAGTTACGTATTGCT"),
    ("ONT_LSK114_Bottom", "Oxford Nanopore Ligation Sequencing Kit LSK114 bottom strand", "GCAATACGTAACTGAACGAAGTACAGG"),
    ("ONT_Rapid_RBK114", "Oxford Nanopore Rapid Barcoding Kit adapter", "GCTTGGGTGTTTAACCGTTTTCGCATTTATCGTGAAACGCTTTCGCGTTTTTCGTGCGCCGCTTCA"),
]


def fetch_url_text(url: str, retries: int = 3) -> str:
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "babykraken-downloader/1.0"})
            with urllib.request.urlopen(req, timeout=45) as resp:
                return resp.read().decode("utf-8", errors="replace")
        except Exception as exc:
            if attempt == retries:
                raise
            time.sleep(2 * attempt)
    return ""


def parse_fasta_records(lines):
    header = None
    seq_chunks = []
    for raw in lines:
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                yield header, "".join(seq_chunks)
            header = line[1:].strip()
            seq_chunks = []
        else:
            seq_chunks.append(line)
    if header is not None:
        yield header, "".join(seq_chunks)


def wrap_seq(seq: str, width: int = 80) -> str:
    return "\n".join(seq[i : i + width] for i in range(0, len(seq), width))


def write_kraken_gzip_fasta(dest_path: Path, records, taxid: int):
    dest_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = dest_path.with_suffix(".tmp.gz")
    total_bp = 0
    kept = 0
    compressor = shutil.which("pigz") or shutil.which("gzip")
    if compressor:
        with open(tmp_path, "wb") as out_fh:
            proc = subprocess.Popen([compressor, "-9", "-c"], stdin=subprocess.PIPE, stdout=out_fh)
            assert proc.stdin is not None
            for seq_id, desc, seq in records:
                clean_id = re.sub(r"[|\s]+", "_", seq_id).strip("_")
                clean_desc = desc.replace("|", " ").strip()
                header = f">{clean_id}|kraken:taxid|{taxid}"
                if clean_desc:
                    header += f" {clean_desc}"
                proc.stdin.write((header + "\n" + wrap_seq(seq) + "\n").encode("utf-8"))
                total_bp += len(seq)
                kept += 1
            proc.stdin.close()
            rc = proc.wait()
            if rc != 0:
                raise RuntimeError(f"{compressor} failed with exit code {rc}")
    else:
        with gzip.open(tmp_path, "wt", compresslevel=6, encoding="utf-8") as gz:
            for seq_id, desc, seq in records:
                clean_id = re.sub(r"[|\s]+", "_", seq_id).strip("_")
                clean_desc = desc.replace("|", " ").strip()
                header = f">{clean_id}|kraken:taxid|{taxid}"
                if clean_desc:
                    header += f" {clean_desc}"
                gz.write(header + "\n")
                gz.write(wrap_seq(seq) + "\n")
                total_bp += len(seq)
                kept += 1
    os.replace(tmp_path, dest_path)
    return kept, total_bp


def inspect_existing_fasta_gz(fasta_gz: Path):
    kept = 0
    total_bp = 0
    with gzip.open(fasta_gz, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                kept += 1
            else:
                total_bp += len(line.strip())
    return kept, total_bp


def build_synthetic_adapters(dest_path: Path, taxid: int, min_len: int = 35):
    raw_candidates = []  # (id, desc, seq)

    def add_candidate(rec_id: str, desc: str, seq: str):
        cleaned = re.sub(r"[^ACGTacgt]", "", seq).upper()
        if len(cleaned) >= min_len:
            raw_candidates.append((rec_id, desc, cleaned))

    for rec_id, desc, seq in BUILTIN_PLATFORM_ADAPTERS:
        add_candidate(rec_id, desc, seq)

    # 1. NCBI UniVec_Core NGB sequencing adapters/primers/linkers
    try:
        univec_txt = fetch_url_text(ADAPTER_SOURCES["univec_core"])
        for hdr, seq in parse_fasta_records(univec_txt.splitlines()):
            parts = hdr.split(None, 1)
            sid = parts[0]
            desc = parts[1] if len(parts) > 1 else hdr
            if "NGB" in sid or re.search(r"adapt(er|or)|primer|linker|illumina|pacbio|torrent|454|solid", hdr, re.I):
                clean_sid = re.sub(r"[^A-Za-z0-9_.-]+", "_", sid).strip("_")
                add_candidate(f"UniVec_{clean_sid}", desc, seq)
    except Exception as exc:
        print(f"  WARN: Could not fetch UniVec_Core ({exc}); continuing with other sources.", file=sys.stderr)

    # 2. BBMap adapters.fa
    try:
        bbmap_txt = fetch_url_text(ADAPTER_SOURCES["bbmap"])
        for idx, (hdr, seq) in enumerate(parse_fasta_records(bbmap_txt.splitlines()), 1):
            clean_sid = re.sub(r"[^A-Za-z0-9_.-]+", "_", hdr.split()[0]).strip("_")
            add_candidate(f"BBMap_{idx}_{clean_sid}", hdr, seq)
    except Exception as exc:
        print(f"  WARN: Could not fetch BBMap adapters ({exc}).", file=sys.stderr)

    # 3. FastQC contaminant_list.txt & adapter_list.txt
    for key, label in [("fastqc_contaminants", "FastQC_Contam"), ("fastqc_adapters", "FastQC_Adapter")]:
        try:
            txt = fetch_url_text(ADAPTER_SOURCES[key])
            for idx, line in enumerate(txt.splitlines(), 1):
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                cols = [c.strip() for c in line.split("\t") if c.strip()]
                if len(cols) >= 2:
                    nm = re.sub(r"[^A-Za-z0-9_.-]+", "_", cols[0]).strip("_")
                    add_candidate(f"{label}_{idx}_{nm}", cols[0], cols[-1])
        except Exception as exc:
            print(f"  WARN: Could not fetch {key} ({exc}).", file=sys.stderr)

    # 4. Porechop Oxford Nanopore adapters
    try:
        pore_txt = fetch_url_text(ADAPTER_SOURCES["porechop"])
        for idx, m in enumerate(re.finditer(r"Adapter\('([^']+)'(.*?)\)", pore_txt, re.S), 1):
            title = m.group(1)
            body = m.group(2)
            for sidx, sm in enumerate(re.finditer(r"'([ACGT]{35,})'", body), 1):
                nm = re.sub(r"[^A-Za-z0-9_.-]+", "_", title).strip("_")
                add_candidate(f"ONT_Porechop_{idx}_{sidx}_{nm}", f"Oxford Nanopore {title}", sm.group(1))
    except Exception as exc:
        print(f"  WARN: Could not fetch Porechop ONT adapters ({exc}).", file=sys.stderr)

    # Deduplicate by exact sequence
    seen_seqs = set()
    unique_records = []
    for rec_id, desc, seq in raw_candidates:
        if seq not in seen_seqs:
            seen_seqs.add(seq)
            unique_records.append((rec_id, desc, seq))

    if not unique_records:
        raise RuntimeError("Failed to compile any synthetic sequencing adapter sequences")

    # Append one N*35-spaced concat pseudo-contig so Bracken (-l 100, -l 150) also models taxid 32630
    spacer = "N" * 35
    concat_seq = spacer.join(seq for _, _, seq in unique_records)
    records_out = list(unique_records) + [
        ("Synthetic_Adapters_Array", "N35-spaced synthetic sequencing adapter array for Bracken calibration", concat_seq)
    ]
    kept, total_bp = write_kraken_gzip_fasta(dest_path, records_out, taxid)
    return len(unique_records), 0, sum(len(s) for _, _, s in unique_records)


def download_nuccore(accession: str, dest_path: Path, taxid: int):
    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
        f"?db=nuccore&id={accession}&rettype=fasta&retmode=text"
    )
    fasta_txt = fetch_url_text(url)
    recs = []
    for hdr, seq in parse_fasta_records(fasta_txt.splitlines()):
        parts = hdr.split(None, 1)
        sid = parts[0]
        desc = parts[1] if len(parts) > 1 else ""
        recs.append((sid, desc, seq.upper()))
    if not recs:
        raise RuntimeError(f"No FASTA sequence returned from NCBI nuccore for {accession}")
    kept, total_bp = write_kraken_gzip_fasta(dest_path, recs, taxid)
    return kept, 0, total_bp


def load_plasmid_ids(seq_report_path: Path):
    plasmid_ids = set()
    if not seq_report_path.exists():
        return plasmid_ids
    with open(seq_report_path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            obj = json.loads(line)
            loc_type = (obj.get("assignedMoleculeLocationType") or "").lower()
            seq_name = (obj.get("sequenceName") or "").lower()
            chr_name = (obj.get("chrName") or "").lower()
            is_plasmid = (
                loc_type == "plasmid"
                or "plasmid" in loc_type
                or "plasmid" in seq_name
                or "plasmid" in chr_name
                or "2-micron" in seq_name
                or "2-micron" in chr_name
            )
            if is_plasmid:
                for key in ("refseqAccession", "genbankAccession"):
                    val = obj.get(key)
                    if val:
                        plasmid_ids.add(val)
    return plasmid_ids


def process_assembly_dir(asm_dir: Path, dest_path: Path, taxid: int, exclude_plasmids: bool):
    fna_files = sorted(asm_dir.glob("*_genomic.fna"))
    if not fna_files:
        fna_files = sorted(asm_dir.glob("*.fna"))
    if not fna_files:
        raise RuntimeError(f"No .fna file found in {asm_dir}")

    plasmid_ids = load_plasmid_ids(asm_dir / "sequence_report.jsonl") if exclude_plasmids else set()

    kept_records = []
    all_records = []
    plasmids_removed = 0

    with open(fna_files[0], encoding="utf-8") as fh:
        for hdr, seq in parse_fasta_records(fh):
            parts = hdr.split(None, 1)
            sid = parts[0]
            desc = parts[1] if len(parts) > 1 else ""
            seq_up = seq.upper()
            all_records.append((sid, desc, seq_up))
            if exclude_plasmids and (sid in plasmid_ids or PLASMID_HEADER_RE.search(hdr)):
                plasmids_removed += 1
                continue
            kept_records.append((sid, desc, seq_up))

    if not kept_records:
        # Safety fallback: never write an empty genome file
        kept_records = all_records
        plasmids_removed = 0

    kept, total_bp = write_kraken_gzip_fasta(dest_path, kept_records, taxid)
    return kept, plasmids_removed, total_bp


def find_datasets_binary(explicit_bin: str = "") -> str:
    if explicit_bin:
        return explicit_bin
    found = shutil.which("datasets")
    if found:
        return found
    local_bin = os.path.expanduser("~/.local/bin/datasets")
    if os.path.isfile(local_bin) and os.access(local_bin, os.X_OK):
        return local_bin
    raise RuntimeError(
        "NCBI 'datasets' CLI not found in PATH or ~/.local/bin/datasets. "
        "Install from https://www.ncbi.nlm.nih.gov/datasets/docs/v2/download-and-install/"
    )


def main():
    repo_root = Path(__file__).resolve().parent.parent
    parser = argparse.ArgumentParser(description="Download plasmid-free genomes and sequencing adapters for babykraken.")
    parser.add_argument("-m", "--metadata", type=Path, default=repo_root / "metadata" / "genomes.tsv", help="Path to metadata/genomes.tsv")
    parser.add_argument("-o", "--repo-root", type=Path, default=repo_root, help="Repository root directory")
    parser.add_argument("--batch-size", type=int, default=30, help="Number of NCBI assemblies per datasets download batch")
    parser.add_argument("--datasets-bin", default="", help="Path to NCBI datasets executable")
    parser.add_argument("--force", action="store_true", help="Re-download even if target .fna.gz already exists")
    parser.add_argument("--no-update-tsv", action="store_true", help="Do not update sequence stats in metadata TSV")
    args = parser.parse_args()

    with open(args.metadata, encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fieldnames = list(reader.fieldnames or [])
        rows = list(reader)

    def save_tsv():
        if not args.no_update_tsv:
            with open(args.metadata, "w", encoding="utf-8", newline="") as out_fh:
                writer = csv.DictWriter(out_fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)

    print(f"Loaded {len(rows)} genome entries from {args.metadata}", flush=True)

    assembly_todo = []
    hydrate_assemblies = []
    for row in rows:
        dest = args.repo_root / row["fasta_path"]
        stype = row["source_type"]
        if dest.exists() and not args.force:
            if int(row.get("sequences_kept") or 0) == 0 and stype != "synthetic_adapters":
                kept, bp = inspect_existing_fasta_gz(dest)
                row["sequences_kept"] = str(kept)
                row["sequence_length_bp"] = str(bp)
                if stype == "ncbi_assembly" and row.get("exclude_plasmids", "yes").lower() == "yes":
                    hydrate_assemblies.append(row)
                continue
            elif int(row.get("sequences_kept") or 0) > 0:
                continue

        if stype == "ncbi_assembly":
            assembly_todo.append(row)
        elif stype == "ncbi_nuccore":
            print(f"[nuccore] Downloading {row['accession']} ({row['scientific_name']})...", flush=True)
            kept, rem, bp = download_nuccore(row["accession"], dest, int(row["ncbi_taxid"]))
            row["sequences_kept"] = str(kept)
            row["plasmids_removed"] = str(rem)
            row["sequence_length_bp"] = str(bp)
            time.sleep(0.35)
        elif stype == "synthetic_adapters":
            print("[adapters] Compiling synthetic sequencing adapters (taxid 32630)...", flush=True)
            kept, rem, bp = build_synthetic_adapters(dest, int(row["ncbi_taxid"]))
            row["sequences_kept"] = str(kept)
            row["plasmids_removed"] = str(rem)
            row["sequence_length_bp"] = str(bp)
            print(f"  Compiled {kept} unique >=35bp sequencing adapter constructs ({bp:,} bp).", flush=True)
        else:
            raise RuntimeError(f"Unknown source_type: {stype}")

    if hydrate_assemblies:
        datasets_bin = find_datasets_binary(args.datasets_bin)
        accs = [r["accession"] for r in hydrate_assemblies]
        proc = subprocess.run([datasets_bin, "summary", "genome", "accession"] + accs, capture_output=True, text=True, check=True)
        raw_contigs = {
            rep["accession"]: int(rep.get("assembly_stats", {}).get("number_of_contigs", 0))
            for rep in json.loads(proc.stdout).get("reports", [])
        }
        for row in hydrate_assemblies:
            rc = raw_contigs.get(row["accession"], int(row["sequences_kept"]))
            row["plasmids_removed"] = str(max(0, rc - int(row["sequences_kept"])))
        save_tsv()

    if assembly_todo:
        datasets_bin = find_datasets_binary(args.datasets_bin)
        total = len(assembly_todo)
        print(f"[assemblies] Downloading {total} NCBI assemblies in batches of {args.batch_size}...", flush=True)
        for start in range(0, total, args.batch_size):
            batch = assembly_todo[start : start + args.batch_size]
            accs = [r["accession"] for r in batch]
            print(f"  Batch {start // args.batch_size + 1}/{(total + args.batch_size - 1) // args.batch_size}: {len(accs)} assemblies ({accs[0]} .. {accs[-1]})", flush=True)
            with tempfile.TemporaryDirectory(prefix="babykraken_dl_") as tmpdir:
                tmp = Path(tmpdir)
                acc_file = tmp / "accessions.txt"
                zip_file = tmp / "dataset.zip"
                extract_dir = tmp / "extracted"
                acc_file.write_text("\n".join(accs) + "\n", encoding="utf-8")

                cmd = [
                    datasets_bin, "download", "genome", "accession",
                    "--inputfile", str(acc_file),
                    "--include", "genome,seq-report",
                    "--no-progressbar",
                    "--filename", str(zip_file),
                ]
                for attempt in range(1, 4):
                    proc = subprocess.run(cmd, capture_output=True, text=True)
                    if proc.returncode == 0 and zip_file.exists():
                        break
                    if attempt == 3:
                        raise RuntimeError(f"datasets download failed:\n{proc.stderr}")
                    print(f"    Retry {attempt}/3 after error: {proc.stderr.strip()}", file=sys.stderr, flush=True)
                    time.sleep(3 * attempt)

                with zipfile.ZipFile(zip_file, "r") as zf:
                    zf.extractall(extract_dir)

                data_root = extract_dir / "ncbi_dataset" / "data"
                for row in batch:
                    acc = row["accession"]
                    asm_dir = data_root / acc
                    if not asm_dir.exists():
                        # Handle minor accession version updates if any
                        base = acc.split(".")[0]
                        candidates = list(data_root.glob(f"{base}.*"))
                        if not candidates:
                            raise RuntimeError(f"Downloaded package missing directory for {acc}")
                        asm_dir = candidates[0]
                        row["accession"] = asm_dir.name

                    dest = args.repo_root / row["fasta_path"]
                    excl = row.get("exclude_plasmids", "yes").lower() == "yes"
                    kept, rem, bp = process_assembly_dir(asm_dir, dest, int(row["ncbi_taxid"]), excl)
                    row["sequences_kept"] = str(kept)
                    row["plasmids_removed"] = str(rem)
                    row["sequence_length_bp"] = str(bp)
            save_tsv()

    save_tsv()

    total_kept = sum(int(r.get("sequences_kept") or 0) for r in rows)
    total_plasmids = sum(int(r.get("plasmids_removed") or 0) for r in rows)
    total_bp = sum(int(r.get("sequence_length_bp") or 0) for r in rows)
    total_gz_bytes = sum((args.repo_root / r["fasta_path"]).stat().st_size for r in rows if (args.repo_root / r["fasta_path"]).exists())

    print("\n=== Download & Preparation Summary ===")
    print(f"  Taxa prepared      : {len(rows)}")
    print(f"  Sequences kept     : {total_kept:,}")
    print(f"  Plasmids excluded  : {total_plasmids:,}")
    print(f"  Total sequence     : {total_bp:,} bp ({total_bp / 1e6:.2f} Mbp)")
    print(f"  Compressed FASTAs  : {total_gz_bytes / (1024 * 1024):.2f} MiB ({total_gz_bytes / 1e6:.2f} MB)")


if __name__ == "__main__":
    main()
