"""Command-line interface: `refcons` (pipeline) and `refcons-app` (Streamlit GUI)."""
from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

from refcons import __version__
from refcons.core import (Params, PipelineError, check_tools, discover_samples,
                          make_zip, run_batch)


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="refcons",
        description="Reference-guided consensus from Nanopore (or other) reads. The consensus is built "
                    "only from aligned reads; low coverage becomes N and reference sequences with "
                    "no read support are dropped. Works with single or multi-sequence references.")
    p.add_argument("-i", "--input", required=True, type=Path,
                   help="Folder containing one subfolder per sample (default pattern barcodeNN), or FASTQ files for a single sample.")
    p.add_argument("-r", "--ref", required=True, type=Path,
                   help="Reference FASTA with one or more sequences (.fasta/.fa/.txt).")
    p.add_argument("-o", "--out", required=True, type=Path, help="Output folder.")
    p.add_argument("-b", "--barcodes", nargs="+", metavar="NAME",
                   help="Only process these sample folders (default: all).")
    p.add_argument("--pattern", default=r"^barcode\d+$",
                   help="Regex for sample folder names (default: ^barcode\\d+$). Use '.' to take every folder.")
    p.add_argument("--preset", default="map-ont", choices=["map-ont", "lr:hq", "map-hifi", "sr"],
                   help="minimap2 preset (default map-ont).")
    p.add_argument("--min-depth", type=int, default=5, help="Mask bases below this depth as N (default 5).")
    p.add_argument("--max-n-pct", type=float, default=50.0,
                   help="Drop reference sequences with more than this %% of N (default 50).")
    p.add_argument("--min-af", type=float, default=0.8,
                   help="Min fraction of reads supporting a variant (default 0.8).")
    p.add_argument("--min-qual", type=float, default=30.0, help="Min variant QUAL (default 30).")
    p.add_argument("--include-indels", action="store_true",
                   help="Also call indels (default: SNPs only, to avoid Nanopore indel errors).")
    p.add_argument("-t", "--threads", type=int, default=8, help="CPU threads (default 8).")
    p.add_argument("--zip", action="store_true", help="Also write a ZIP of all outputs.")
    p.add_argument("-v", "--version", action="version", version=f"%(prog)s {__version__}")
    return p


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)

    missing = check_tools()
    if missing:
        print(f"ERROR: missing required tools on PATH: {', '.join(missing)}\n"
              "Install with: conda install -c bioconda -c conda-forge minimap2 samtools bcftools",
              file=sys.stderr)
        return 2
    if not args.input.is_dir():
        print(f"ERROR: input folder not found: {args.input}", file=sys.stderr)
        return 2

    samples = discover_samples(args.input, args.pattern)
    if args.barcodes:
        unknown = [b for b in args.barcodes if b not in samples]
        if unknown:
            print(f"ERROR: sample folder(s) not found or empty: {', '.join(unknown)}", file=sys.stderr)
            return 2
        samples = {b: samples[b] for b in args.barcodes}
    if not samples:
        print("ERROR: no sample folders matching the pattern, or FASTQ files, found.", file=sys.stderr)
        return 2

    params = Params(min_depth=args.min_depth, max_n_pct=args.max_n_pct, min_af=args.min_af,
                    min_qual=args.min_qual, snps_only=not args.include_indels, threads=args.threads, preset=args.preset)

    print(f"refcons {__version__}: {len(samples)} sample(s): {', '.join(samples)}")

    def progress(i, total, name):
        if name:
            print(f"[{i + 1}/{total}] {name} ...", flush=True)

    try:
        results = run_batch(samples, args.ref, args.out, params, progress=progress)
    except PipelineError as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 1

    print(f"\n{'sample':<14}{'mapped':>10}{'rate':>9}{'kept':>8}  status")
    for r in results:
        print(f"{r.sample:<14}{r.mapped_reads:>10}{r.mapping_rate:>9}"
              f"{len(r.kept):>4}/{len(r.kept) + len(r.dropped):<3}  {r.status}")
    if args.zip:
        print(f"\nZIP: {make_zip(args.out)}")
    print(f"\nResults in: {args.out}  (summary.tsv, all_samples_consensus.fasta, per-sample folders)")
    return 0 if any(r.status == "OK" for r in results) else 1


def app_main() -> int:
    """Launch the Streamlit GUI. Extra arguments are passed to `streamlit run`."""
    ui = Path(__file__).with_name("ui.py")
    return subprocess.call([sys.executable, "-m", "streamlit", "run", str(ui), *sys.argv[1:]])


if __name__ == "__main__":
    raise SystemExit(main())
