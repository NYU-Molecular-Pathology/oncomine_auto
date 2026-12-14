#!/usr/bin/env python3
"""Fetch Ion Reporter QC JSON and turn per-analysis QC PDFs into coverage CSVs.

myelo_worker.myeloseq calls prepare_case during BAM download. It does not read
BAMs and it does not write metadata.json. The output directory comes from
[MYELOSEQ] QC_INPUTS_DIR. Leave that blank to skip this step. A path may
include {run_id}, which the worker replaces with the worksheet run id.

    from prepare_qc_inputs import prepare_case

    # sample is the short TM id or the full DNA analysis name.
    prepare_case(self.HOST, self.TOKEN, sample, out_dir)

Each case then has:

    <out>/<name>_qc_metrics.json   raw /api/v1/qcreport body
    <out>/<name>_pdf.pdf           QC Report PDF, when the JSON links one
    <out>/<name>_coverage.csv      Coverage metrics table from that PDF

The CSV sample column is the DNA sample with a trailing _v<N> removed, which
is the key refresh_lifted_qc.py looks up later. On Target and Uniformity stay
as percents here; the metadata refresh divides them by 100.

The PDF parser matches gos-myeloseqer-processing-pipeline_simp
scripts/extract_qc_pdf_coverage.py. The API call matches
downloading_files_resolve.py --qc --qc_pdf: GET /api/v1/qcreport with
format=json, type=analysis, name=<resolved analysis>.

CLI, from a machine that can reach Ion Reporter and has pdftotext:

    python3 oncomine_auto/myeloseq_report/prepare_qc_inputs.py \\
      --config /path/to/ion_config_IR3.conf \\
      --sample TM26-327-0752 \\
      --out-dir /path/to/26-MGMQ182-1/qc

Already-downloaded PDFs, no API call:

    python3 oncomine_auto/myeloseq_report/prepare_qc_inputs.py \\
      --pdf-dir /path/to/qc_pdfs \\
      --out-dir /path/to/26-MGMQ182-1/qc
"""

from __future__ import annotations

import argparse
import configparser
import csv
import json
import re
import subprocess
import sys
from pathlib import Path

import requests
import urllib3

urllib3.disable_warnings(urllib3.exceptions.InsecureRequestWarning)

FULL_ANALYSIS_RE = re.compile(r"TM\d+-\d+-\d+-B\d+-\d+")
SHORT_TM_RE = re.compile(r"^TM\d+-\d+-\d+$")
HEADERS = ["Sample Name", "BarCode", "Mapped Reads", "On Target", "Mean Depth", "Uniformity"]
COLUMNS = ["sample", "barcode_name", "mapped_reads", "on_target", "mean_depth", "uniformity"]
PCT_RE = re.compile(r"^\d+(\.\d+)?%$")
INT_RE = re.compile(r"^[\d,]+$")
NUM_RE = re.compile(r"^[\d,]+(\.\d+)?$")


class QcPrepError(RuntimeError):
    pass


def load_ir_config(path: Path) -> dict:
    """Read HOST and TOKEN the same way myelo_worker.AutoMyeloseq does."""
    parser = configparser.ConfigParser()
    if not parser.read(path):
        raise QcPrepError(f"could not read config: {path}")
    section = parser["DEFAULT"]
    host = section.get("HOST", "").strip()
    token = section.get("TOKEN", "").strip().strip('"').strip("'")
    if not host or not token:
        raise QcPrepError(f"{path} is missing [DEFAULT] HOST or TOKEN")
    return {
        "HOST": host,
        "TOKEN": token,
        "REWRITE_FROM": section.get("REWRITE_FROM", "").strip() or "https://DPZNKD3:443",
        "REWRITE_TO": section.get("REWRITE_TO", "").strip() or None,
        "on_multiple": "error",
    }


def _headers(token: str) -> dict:
    return {
        "Content-Type": "application/x-www-form-urlencoded",
        "Authorization": token,
    }


def _rewrite(url: str, rewrite_from: str | None, rewrite_to: str | None) -> str:
    if rewrite_from and rewrite_to and rewrite_from in url:
        return url.replace(rewrite_from, rewrite_to, 1)
    return url


def resolve_analysis_name(host: str, token: str, sample: str, on_multiple: str = "error") -> str:
    """Short TM id -> full DNA analysis name. A full name is returned unchanged."""
    if FULL_ANALYSIS_RE.fullmatch(sample):
        return sample
    if not SHORT_TM_RE.fullmatch(sample):
        found = FULL_ANALYSIS_RE.search(sample)
        return found.group(0) if found else sample

    response = requests.get(
        f"https://{host}/api/v1/getvcf",
        headers=_headers(token),
        params={"name": sample, "format": "json"},
        verify=False,
        timeout=180,
    )
    if response.status_code != 200:
        raise QcPrepError(
            f"getvcf name search for {sample} returned {response.status_code}: {response.text[:200]}"
        )
    payload = response.json()
    entries = payload if isinstance(payload, list) else [payload]
    names = set()
    for entry in entries:
        if not isinstance(entry, dict):
            continue
        for field in (entry.get("name"), entry.get("data_links")):
            values = field if isinstance(field, list) else [field]
            for value in values:
                if not value:
                    continue
                match = FULL_ANALYSIS_RE.search(str(value))
                if match:
                    names.add(match.group(0))
    if not names:
        raise QcPrepError(f"no full analysis name for {sample}")
    ordered = sorted(names)
    if len(ordered) > 1:
        if on_multiple != "first":
            raise QcPrepError(
                f"{sample} matches {ordered}; pass --on-multiple first or the full analysis name"
            )
        print(f"[qc] {sample} matches {ordered}; using {ordered[0]}", file=sys.stderr)
    return ordered[0]


def fetch_qc_report(host: str, token: str, analysis_name: str, qc_type: str = "analysis") -> dict:
    """GET /api/v1/qcreport and return the report object. Save it unchanged."""
    last_error = None
    for attempt in range(1, 4):
        try:
            response = requests.get(
                f"https://{host}/api/v1/qcreport",
                headers=_headers(token),
                params={"format": "json", "type": qc_type, "name": analysis_name},
                verify=False,
                timeout=180,
            )
            print(f"[qcreport] {analysis_name} attempt {attempt}: {response.status_code}", file=sys.stderr)
            if response.status_code != 200:
                raise QcPrepError(
                    f"qcreport for {analysis_name} returned {response.status_code}: {response.text[:200]}"
                )
            payload = response.json()
            break
        except (requests.RequestException, QcPrepError, ValueError) as exc:
            last_error = exc
            print(f"[qcreport] {analysis_name} attempt {attempt} failed: {exc}", file=sys.stderr)
    else:
        raise QcPrepError(f"qcreport failed for {analysis_name}: {last_error}")
    if isinstance(payload, list):
        if not payload:
            raise QcPrepError(f"qcreport for {analysis_name} returned an empty list")
        payload = payload[0]
    if not isinstance(payload, dict):
        raise QcPrepError(f"qcreport for {analysis_name} was not a JSON object")
    return payload


def _download_pdf(url: str, dest: Path, host: str, token: str, rewrite_from: str | None, rewrite_to: str | None) -> Path:
    target = rewrite_to or f"https://{host}"
    url = _rewrite(url, rewrite_from, target)
    dest.parent.mkdir(parents=True, exist_ok=True)
    with requests.get(url, headers=_headers(token), stream=True, verify=False, timeout=300) as response:
        response.raise_for_status()
        with dest.open("wb") as handle:
            for chunk in response.iter_content(chunk_size=1024 * 1024):
                if chunk:
                    handle.write(chunk)
    return dest


def find_section(lines):
    for index, line in enumerate(lines):
        if line.strip() == "Coverage metrics":
            return index
    return None


def find_header(lines, start):
    for index in range(start, min(start + 20, len(lines))):
        if all(header in lines[index] for header in HEADERS):
            return index
    return None


def parse_coverage_text(text: str) -> list[dict]:
    """Parse pdftotext -layout output of one per-analysis QC Report PDF."""
    lines = text.split("\n")
    start = find_section(lines)
    if start is None:
        return []
    header_idx = find_header(lines, start)
    if header_idx is None:
        return []
    offsets = [(header, lines[header_idx].index(header)) for header in HEADERS]
    raw_rows = []
    current = None
    index = header_idx + 1
    while index < len(lines):
        line = lines[index]
        stripped = line.strip()
        if stripped.startswith("For Research Use Only") or stripped.startswith("Coverage Analysis Report"):
            break
        if not stripped:
            index += 1
            continue
        cells = {}
        for column, (header, pos) in enumerate(offsets):
            end = offsets[column + 1][1] if column + 1 < len(offsets) else len(line)
            cells[header] = line[pos:end].strip()
        has_other_data = any(cells[header] for header in HEADERS if header != "Sample Name")
        if has_other_data:
            if current is not None:
                raw_rows.append(current)
            current = cells
        elif current is not None and cells["Sample Name"]:
            current["Sample Name"] += cells["Sample Name"]
        index += 1
    if current is not None:
        raw_rows.append(current)

    rows = []
    for cells in raw_rows:
        warnings = []
        sample = re.sub(r"_v[0-9]+$", "", cells["Sample Name"].strip())
        if not sample:
            warnings.append("sample empty")
        barcode = cells["BarCode"].strip()
        if not re.match(r"^IonXpress[_ ]?\d+$|^No[Bb]arcode$", barcode):
            warnings.append(f"barcode_name unexpected: {barcode!r}")
        mapped_reads = cells["Mapped Reads"].strip().replace(",", "")
        if mapped_reads and not INT_RE.match(cells["Mapped Reads"].strip().replace(",", "")):
            warnings.append(f"mapped_reads not a clean integer: {cells['Mapped Reads']!r}")
        on_target = cells["On Target"].strip()
        if on_target and not PCT_RE.match(on_target):
            warnings.append(f"on_target not a clean percent: {on_target!r}")
        mean_depth = cells["Mean Depth"].strip().replace(",", "")
        if mean_depth and not NUM_RE.match(mean_depth.replace(",", "")):
            warnings.append(f"mean_depth not a clean number: {cells['Mean Depth']!r}")
        uniformity = cells["Uniformity"].strip()
        if uniformity and not PCT_RE.match(uniformity):
            warnings.append(f"uniformity not a clean percent: {uniformity!r}")
        rows.append({
            "sample": sample,
            "barcode_name": barcode,
            "mapped_reads": mapped_reads,
            "on_target": on_target,
            "mean_depth": mean_depth,
            "uniformity": uniformity,
            "parse_warnings": "; ".join(warnings),
        })
    return rows


def pdf_to_coverage_csv(pdf: Path, out_csv: Path, pdftotext: str = "pdftotext") -> list[dict]:
    """Run pdftotext -layout and write the Coverage metrics table."""
    completed = subprocess.run(
        [pdftotext, "-layout", str(pdf), "-"],
        capture_output=True,
        text=True,
    )
    if completed.returncode != 0:
        detail = (completed.stderr or completed.stdout or "").strip()
        raise QcPrepError(f"pdftotext failed on {pdf}: {detail}")
    rows = parse_coverage_text(completed.stdout)
    if not rows:
        raise QcPrepError(f"{pdf} has no Coverage metrics table")
    write_coverage_csv(rows, out_csv)
    return rows


def write_coverage_csv(rows: list[dict], out_csv: Path) -> None:
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with out_csv.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS + ["parse_warnings"])
        writer.writeheader()
        writer.writerows(rows)


def safe_stem(name: str) -> str:
    stem = re.sub(r"[^\w.\-]+", "_", name.strip())
    return stem or "qc"


def prepare_case(
    host: str,
    token: str,
    sample: str,
    out_dir: Path,
    *,
    on_multiple: str = "error",
    rewrite_from: str | None = "https://DPZNKD3:443",
    rewrite_to: str | None = None,
    download_pdf: bool = True,
    pdftotext: str = "pdftotext",
    qc_type: str = "analysis",
) -> dict:
    """Write one case's QC JSON and, when the report links a PDF, its coverage CSV."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    analysis = resolve_analysis_name(host, token, sample, on_multiple=on_multiple)
    report = fetch_qc_report(host, token, analysis, qc_type=qc_type)
    stem = safe_stem(str(report.get("name") or analysis))
    json_path = out_dir / f"{stem}_qc_metrics.json"
    json_path.write_text(json.dumps(report, indent=2) + "\n")
    result = {"analysis": analysis, "qc_json": json_path, "pdf": None, "coverage_csv": None}
    pdf_url = report.get("qc_report_pdf") if download_pdf else None
    if not pdf_url:
        print(f"[qc] {analysis}: {json_path.name} (no QC report PDF link)", file=sys.stderr)
        return result
    pdf_path = out_dir / f"{stem}_pdf.pdf"
    csv_path = out_dir / f"{stem}_coverage.csv"
    try:
        _download_pdf(str(pdf_url), pdf_path, host, token, rewrite_from, rewrite_to)
        pdf_to_coverage_csv(pdf_path, csv_path, pdftotext=pdftotext)
    except (QcPrepError, requests.RequestException, OSError) as exc:
        # The JSON is already on disk. A missing PDF leaves on-target and
        # uniformity unknown at refresh; it does not drop the API metrics.
        print(
            f"[qc] WARNING {analysis}: QC report PDF unavailable ({exc}); kept {json_path.name}",
            file=sys.stderr,
        )
        return result
    result["pdf"] = pdf_path
    result["coverage_csv"] = csv_path
    print(f"[qc] {analysis}: {json_path.name} {csv_path.name}", file=sys.stderr)
    return result


def prepare_pdf(pdf: Path, out_dir: Path, pdftotext: str = "pdftotext") -> Path:
    out_csv = Path(out_dir) / f"{safe_stem(pdf.stem)}_coverage.csv"
    rows = pdf_to_coverage_csv(pdf, out_csv, pdftotext=pdftotext)
    print(f"[qc] {pdf.name}: {len(rows)} coverage row(s) -> {out_csv}", file=sys.stderr)
    return out_csv


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", type=Path, help="Ion config with [DEFAULT] HOST and TOKEN")
    parser.add_argument("--host", help="Ion Reporter host. Used when --config is omitted")
    parser.add_argument("--token", help="Authorization header value from the Ion config")
    parser.add_argument("--sample", action="append", default=[], help="Short TM id or full analysis name. Repeatable")
    parser.add_argument("--sample-list", type=Path, help="One sample name per line")
    parser.add_argument("--on-multiple", choices=("error", "first"), default="error")
    parser.add_argument("--out-dir", type=Path, required=True, help="Where to write JSON and coverage CSV")
    parser.add_argument("--pdf", action="append", default=[], type=Path, help="Already downloaded QC Report PDF")
    parser.add_argument("--pdf-dir", type=Path, help="Directory of already downloaded QC Report PDFs")
    parser.add_argument("--no-pdf", action="store_true", help="Write the QC JSON and do not download or parse a PDF")
    parser.add_argument("--pdftotext", default="pdftotext")
    args = parser.parse_args(argv)

    samples = list(args.sample)
    if args.sample_list:
        for line in args.sample_list.read_text().splitlines():
            line = line.strip()
            if line and not line.startswith("#"):
                samples.append(line)
    pdfs = list(args.pdf)
    if args.pdf_dir:
        if not args.pdf_dir.is_dir():
            parser.error(f"--pdf-dir is not a directory: {args.pdf_dir}")
        pdfs.extend(sorted(path for path in args.pdf_dir.rglob("*.pdf") if path.is_file()))
    if not samples and not pdfs:
        parser.error("pass --sample and/or --pdf/--pdf-dir")

    host = token = rewrite_from = rewrite_to = None
    if samples:
        if args.config:
            loaded = load_ir_config(args.config)
            host, token = loaded["HOST"], loaded["TOKEN"]
            rewrite_from, rewrite_to = loaded["REWRITE_FROM"], loaded["REWRITE_TO"]
        elif args.host and args.token:
            host, token = args.host, args.token
            rewrite_from = "https://DPZNKD3:443"
        else:
            parser.error("--sample requires --config or both --host and --token")

    failed = 0
    for sample in samples:
        try:
            prepare_case(
                host, token, sample, args.out_dir,
                on_multiple=args.on_multiple,
                rewrite_from=rewrite_from,
                rewrite_to=rewrite_to,
                download_pdf=not args.no_pdf,
                pdftotext=args.pdftotext,
            )
        except (QcPrepError, requests.RequestException) as exc:
            failed += 1
            print(f"[qc] FAILED {sample}: {exc}", file=sys.stderr)
    for pdf in pdfs:
        try:
            prepare_pdf(pdf, args.out_dir, pdftotext=args.pdftotext)
        except QcPrepError as exc:
            failed += 1
            print(f"[qc] FAILED {pdf}: {exc}", file=sys.stderr)
    if failed:
        print(f"[qc] {failed} case(s) failed", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
