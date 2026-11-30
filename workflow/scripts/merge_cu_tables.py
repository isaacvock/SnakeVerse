#!/usr/bin/env python3
"""Concatenate per-sample EZbakR CSVs and merge/filter per-site cU mutation tables."""

from __future__ import annotations

import argparse
import csv
import gzip
from pathlib import Path
import shutil
import subprocess
import sys


def _open_gz_writer(path: Path, threads: int):
    path.parent.mkdir(parents=True, exist_ok=True)
    pigz = shutil.which("pigz")
    if pigz and threads > 1:
        fh = path.open("wb")
        proc = subprocess.Popen(
            [pigz, "-p", str(max(1, threads))],
            stdin=subprocess.PIPE,
            stdout=fh,
        )
        return proc, fh
    return None, gzip.open(path, "wt", encoding="utf-8", newline="\n", compresslevel=5)


def _close_gz_writer(proc, fh) -> None:
    if proc is not None:
        assert proc.stdin is not None
        proc.stdin.close()
        rc = proc.wait()
        fh.close()
        if rc != 0:
            raise RuntimeError(f"pigz exited with non-zero status {rc}")
    else:
        fh.close()


def concat_csv_to_gz(inputs: list[Path], output: Path, threads: int = 1) -> None:
    if not inputs:
        raise ValueError("No CSV inputs supplied for concatenation.")
    proc, handle = _open_gz_writer(output, threads)
    try:
        wrote_header = False
        for idx, src in enumerate(inputs):
            with src.open("r", encoding="utf-8", newline="") as in_fh:
                first_line = in_fh.readline()
                if not first_line:
                    continue
                if not wrote_header:
                    payload = first_line
                    if proc is not None:
                        assert proc.stdin is not None
                        proc.stdin.write(payload.encode("utf-8"))
                    else:
                        handle.write(payload)
                    wrote_header = True
                for line in in_fh:
                    if proc is not None:
                        assert proc.stdin is not None
                        proc.stdin.write(line.encode("utf-8"))
                    else:
                        handle.write(line)
    finally:
        _close_gz_writer(proc, handle)


def merge_site_cu_tables(
    samples: list[str],
    inputs: list[Path],
    out_mutpos: Path,
    out_filtered: Path,
    min_cov: int,
    max_cov: int,
    threads: int = 1,
) -> None:
    if len(samples) != len(inputs):
        raise ValueError(
            f"Length of --samples ({len(samples)}) must match --inputs ({len(inputs)})."
        )

    proc_all, fh_all = _open_gz_writer(out_mutpos, threads)
    proc_flt, fh_flt = _open_gz_writer(out_filtered, threads)

    def _emit(proc, fh, text: str) -> None:
        if proc is not None:
            assert proc.stdin is not None
            proc.stdin.write(text.encode("utf-8"))
        else:
            fh.write(text)

    try:
        header_line = "sample,rname,gloc,tp,trials,n\n"
        _emit(proc_all, fh_all, header_line)
        _emit(proc_flt, fh_flt, header_line)

        for sample, cu_path in zip(samples, inputs):
            opener = (
                (lambda p: gzip.open(p, "rt", encoding="utf-8", newline=""))
                if str(cu_path).endswith(".gz")
                else (lambda p: p.open("r", encoding="utf-8", newline=""))
            )
            with opener(cu_path) as in_fh:
                reader = csv.reader(in_fh)
                header = next(reader, None)
                if header is None:
                    continue
                for row in reader:
                    if len(row) < 5:
                        continue
                    out_line = f"{sample},{row[0]},{row[1]},{row[2]},{row[3]},{row[4]}\n"
                    _emit(proc_all, fh_all, out_line)
                    trials = int(row[3])
                    if min_cov <= trials <= max_cov:
                        _emit(proc_flt, fh_flt, out_line)
    finally:
        _close_gz_writer(proc_all, fh_all)
        _close_gz_writer(proc_flt, fh_flt)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Concatenate EZbakR CSV tables or merge/filter site-level cU tables."
    )
    parser.add_argument(
        "--mode",
        choices=["concat_csv", "merge_cu"],
        required=True,
        help="Operation mode.",
    )
    parser.add_argument(
        "--inputs",
        nargs="+",
        required=True,
        help="Input CSV or CSV.GZ files.",
    )
    parser.add_argument(
        "--samples",
        nargs="*",
        default=[],
        help="Sample names matching --inputs (required for --mode merge_cu).",
    )
    parser.add_argument(
        "--output",
        default="",
        help="Output .csv.gz path (for --mode concat_csv).",
    )
    parser.add_argument(
        "--out-mutpos",
        default="",
        help="Output unfiltered mutpos.csv.gz path (for --mode merge_cu).",
    )
    parser.add_argument(
        "--out-filtered",
        default="",
        help="Output coverage-filtered mutpos_filtered.csv.gz path (for --mode merge_cu).",
    )
    parser.add_argument(
        "--min-coverage",
        type=int,
        default=10,
        help="Minimum site trials coverage to retain in mutpos_filtered.csv.gz.",
    )
    parser.add_argument(
        "--max-coverage",
        type=int,
        default=1000000,
        help="Maximum site trials coverage to retain in mutpos_filtered.csv.gz.",
    )
    parser.add_argument(
        "-t",
        "--threads",
        type=int,
        default=1,
        help="Compression threads when pigz is available.",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    in_paths = [Path(p) for p in args.inputs]
    if args.mode == "concat_csv":
        if not args.output:
            raise ValueError("--output is required when --mode concat_csv.")
        concat_csv_to_gz(in_paths, Path(args.output), threads=args.threads)
    else:
        if not args.out_mutpos or not args.out_filtered:
            raise ValueError(
                "--out-mutpos and --out-filtered are required when --mode merge_cu."
            )
        merge_site_cu_tables(
            list(args.samples),
            in_paths,
            Path(args.out_mutpos),
            Path(args.out_filtered),
            min_cov=args.min_coverage,
            max_cov=args.max_coverage,
            threads=args.threads,
        )


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR in merge_cu_tables.py: {exc}", file=sys.stderr, flush=True)
        raise
