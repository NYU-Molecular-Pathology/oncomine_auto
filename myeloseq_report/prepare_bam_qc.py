#!/usr/bin/env python3
"""Write tumor-BAM alignment counts next to the other QC JSON files.

Run this where the BAM is downloaded, before anything is copied to the HPC.
samtools idxstats supplies the alignment fraction. The NC-DNA normal is not
counted, and the API read count is not the denominator. The HPC refresh then
reads this JSON and does not need the BAM.

Each tumor BAM becomes one file in the same directory as the QC JSON:

    <DNA id>_bam_qc.json

The DNA id is the sample name with a trailing _v<N> removed. Control BAMs
(NC-DNA, NTC-DNA, SC-DNA) are skipped.

myelo_worker calls write_bam_qc after index_bam() when QC_INPUTS_DIR is set:

    qc_dir = self.qc_inputs_dir(run_id)
    if downloaded_bam and qc_dir:
        from prepare_bam_qc import write_bam_qc
        write_bam_qc(downloaded_bam, qc_dir, sample=sample_name)

From the shell, for BAMs already on disk:

    python3 prepare_bam_qc.py \\
      --bam-dir /path/to/BAM/26-MGMQv2Run5BR3 \\
      --out-dir /path/to/qc/26-MGMQv2Run5BR3
"""

from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
from pathlib import Path

VERSION_SUFFIX = re.compile(r"_v[0-9]+$")
ION_BAM = re.compile(r"IonXpress_[0-9]+_(.+?)(?:_v[0-9]+)?\.bam$", re.IGNORECASE)
TM = re.compile(r"^TM[0-9]+-[0-9]+-[0-9]+")
SPECIMEN = re.compile(r"^(.+)-([BQT][0-9].*)$")
CONTROL_PREFIX = re.compile(r"^(SC|NC|NTC)([-_]|$)", re.IGNORECASE)
CONTROL_MARKERS = ("SC-DNA", "NC-DNA", "NTC-DNA", "SC-RNA", "NC-RNA", "NTC-RNA")


def normalize(name) -> str:
    """Trim spaces, including a non-breaking space, so a padded name still matches."""
    return ("" if name is None else str(name)).replace("\xa0", " ").strip()


def is_control(name: str) -> bool:
    text = normalize(name)
    if not text:
        return False
    upper = text.upper()
    if CONTROL_PREFIX.match(upper):
        return True
    return any(marker in upper for marker in CONTROL_MARKERS)


def sample_id(name: str) -> str:
    """Bare accession, or empty for a blank name or a control."""
    text = normalize(name)
    if not text or is_control(text):
        return ""
    tm = TM.match(text)
    if tm:
        return tm.group(0)
    specimen = SPECIMEN.match(text)
    if specimen and not is_control(specimen.group(1)):
        return specimen.group(1)
    return text


def strip_version(sample: str) -> str:
    return VERSION_SUFFIX.sub("", normalize(sample))


def short_tm(dna_id: str) -> str | None:
    key = sample_id(dna_id)
    return key or None


def dna_id_from_bam(bam: Path) -> str | None:
    """DNA id embedded in an IonXpress tumor BAM name."""
    if is_control(bam.name):
        return None
    match = ION_BAM.search(bam.name)
    if match:
        return strip_version(match.group(1))
    key = sample_id(bam.name)
    return key or None


def idxstats_counts(bam: Path, samtools: str) -> tuple[int, int]:
    completed = subprocess.run([samtools, "idxstats", str(bam)], capture_output=True, text=True)
    if completed.returncode != 0:
        detail = (completed.stderr or "").strip() or "samtools idxstats failed"
        raise SystemExit(f"{bam}: {detail}")
    mapped = unmapped = 0
    for line in completed.stdout.splitlines():
        parts = line.split("\t")
        if len(parts) < 4:
            continue
        mapped += int(parts[2])
        unmapped += int(parts[3])
    return mapped + unmapped, mapped


def alignment_record(bam: Path, sample: str, samtools: str) -> dict:
    dna_id = strip_version(sample)
    tm = short_tm(dna_id)
    if not tm:
        raise SystemExit(f"{sample} is not a patient TM")
    total, mapped = idxstats_counts(bam, samtools)
    if total <= 0:
        raise SystemExit(f"{bam}: idxstats reported 0 reads")
    record = {
        "sample": strip_version(sample),
        "dna_id": dna_id,
        "tm": tm,
        "bam": bam.name,
        "total_reads": total,
        "mapped_reads": mapped,
        "unmapped_reads": total - mapped,
        "pf_reads_aligned": mapped,
    }
    fraction = mapped / total
    if fraction > 1:
        print(f"[bam-qc] WARNING {bam}: alignment fraction {fraction:.6f} is above 1; omitted", file=sys.stderr)
    else:
        record["fraction_of_reads_aligned"] = fraction
    return record


def write_bam_qc(bam: str | Path, out_dir: str | Path, sample: str | None = None, samtools: str = "samtools") -> Path | None:
    """Write <DNA id>_bam_qc.json. Returns the path, or None for a control BAM."""
    bam = Path(bam)
    out_dir = Path(out_dir)
    if not bam.is_file():
        raise SystemExit(f"BAM not found: {bam}")
    if is_control(bam.name) or (sample and is_control(sample)):
        print(f"[bam-qc] skip {bam.name}: control BAM", file=sys.stderr)
        return None
    chosen = normalize(sample) if sample else dna_id_from_bam(bam)
    if not chosen:
        raise SystemExit(f"{bam.name} has no TM id; pass --sample")
    record = alignment_record(bam, chosen, samtools)
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / f"{record['dna_id']}_bam_qc.json"
    path.write_text(json.dumps(record, indent=2) + "\n")
    print(f"[bam-qc] wrote {path}")
    return path


def bams_in(folder: Path) -> list[Path]:
    return sorted(path for path in folder.rglob("*.bam") if path.is_file() and not is_control(path.name))


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--bam", type=Path, action="append", default=[], help="One tumor BAM. Repeat for several.")
    parser.add_argument("--bam-dir", type=Path, help="Directory of tumor BAMs. Control BAMs are skipped.")
    parser.add_argument("--out-dir", type=Path, required=True, help="QC directory that already holds the QC JSON files")
    parser.add_argument("--sample", help="DNA sample name. Used only with a single --bam.")
    parser.add_argument("--samtools", default="samtools")
    args = parser.parse_args(argv)

    bams = list(args.bam)
    if args.bam_dir:
        if not args.bam_dir.is_dir():
            parser.error(f"--bam-dir is not a directory: {args.bam_dir}")
        bams.extend(bams_in(args.bam_dir))
    if not bams:
        parser.error("pass --bam or --bam-dir")
    if args.sample and len(bams) != 1:
        parser.error("--sample applies to one --bam")

    wrote = 0
    for bam in bams:
        path = write_bam_qc(bam, args.out_dir, sample=args.sample, samtools=args.samtools)
        if path is not None:
            wrote += 1
    print(f"[bam-qc] {wrote} tumor BAM QC file(s) in {args.out_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
