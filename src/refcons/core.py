"""Core pipeline logic (no UI dependencies).

Workflow per sample:
  merge FASTQ(.gz) files -> minimap2 -> keep primary mapped reads ->
  depth (incl. zero-coverage reference sequences) -> mask low coverage -> haploid variant
  calling with strict filters -> bcftools consensus (N where coverage < min_depth) ->
  drop reference sequences with too much missing data.
"""
from __future__ import annotations

import gzip
import os
import re
import shlex
import shutil
import subprocess
import zipfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Dict, List, Optional

BARCODE_RE = re.compile(r"^barcode\d+$", re.IGNORECASE)
READ_SUFFIXES = (".fastq.gz", ".fq.gz", ".fastq", ".fq")
REQUIRED_TOOLS = ("minimap2", "samtools", "bcftools")

Log = Optional[Callable[[str], None]]


class PipelineError(RuntimeError):
    """Raised when an external command or input check fails."""


@dataclass
class Params:
    min_depth: int = 5          # bases below this depth become N
    max_n_pct: float = 50.0     # drop reference sequences with more N% than this
    min_af: float = 0.8         # min fraction of reads supporting a variant
    min_qual: float = 30.0      # min variant QUAL
    snps_only: bool = True      # ignore indels (Nanopore homopolymer errors)
    threads: int = 8
    preset: str = "map-ont"     # minimap2 preset: map-ont, lr:hq, map-hifi, sr


@dataclass
class SampleResult:
    sample: str
    n_files: int
    status: str = "PENDING"
    mapped_reads: int = 0
    mapping_rate: str = "N/A"
    kept: List[str] = field(default_factory=list)
    dropped: List[str] = field(default_factory=list)
    consensus_path: Optional[str] = None
    sequences: List[dict] = field(default_factory=list)


# ---------------------------------------------------------------- utilities
def check_tools() -> List[str]:
    """Return the list of required external tools missing from PATH."""
    return [t for t in REQUIRED_TOOLS if shutil.which(t) is None]


def _q(path) -> str:
    return shlex.quote(str(path))


def run_shell(cmd: str, log: Log = None) -> None:
    """Run a shell command with pipefail; raise PipelineError on failure."""
    p = subprocess.run(
        f"set -o pipefail; {cmd}",
        shell=True, capture_output=True, text=True, executable="/bin/bash",
    )
    if log:
        log(f"$ {cmd}\n{p.stdout[-1500:]}{p.stderr[-1500:]}")
    if p.returncode != 0:
        raise PipelineError(f"Command failed: {cmd}\n{p.stderr[-1500:]}")


def list_read_files(directory: Path) -> List[Path]:
    return sorted(
        f for f in Path(directory).iterdir()
        if f.is_file() and f.name.lower().endswith(READ_SUFFIXES)
    )


def discover_samples(parent: Path, pattern: str = BARCODE_RE.pattern) -> Dict[str, List[Path]]:
    """Find samples under `parent`.

    - Subfolders whose name matches `pattern` (default: barcodeNN) and contain reads are
      samples; other folders are ignored.
    - If there are none but `parent` itself holds read files, it is a single sample.
    """
    parent = Path(parent)
    rx = re.compile(pattern, re.IGNORECASE)
    samples: Dict[str, List[Path]] = {}
    for d in sorted(parent.iterdir()):
        if d.is_dir() and rx.search(d.name):
            files = list_read_files(d)
            if files:
                samples[d.name] = files
    if not samples:
        files = list_read_files(parent)
        if files:
            samples[parent.resolve().name or "sample"] = files
    return samples


def merge_reads(files: List[Path], out_path: Path) -> None:
    """Merge FASTQ(.gz) files into one .fastq.gz (gzip members concatenate validly)."""
    with open(out_path, "wb") as out:
        for f in files:
            with open(f, "rb") as fin:
                if f.name.lower().endswith(".gz"):
                    shutil.copyfileobj(fin, out)
                else:
                    with gzip.GzipFile(fileobj=out, mode="wb") as gz:
                        shutil.copyfileobj(fin, gz)


def read_fasta(path) -> List[tuple]:
    records, name, seq = [], None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(seq)))
                name, seq = line[1:], []
            elif line:
                seq.append(line)
        if name is not None:
            records.append((name, "".join(seq)))
    return records


def write_fasta(records, path, mode="w", prefix="") -> None:
    with open(path, mode) as out:
        for name, s in records:
            out.write(f">{prefix}{name}\n")
            for i in range(0, len(s), 70):
                out.write(s[i:i + 70] + "\n")


def validate_reference(ref_path: Path) -> List[str]:
    if not Path(ref_path).is_file():
        raise PipelineError(f"Reference file not found: {ref_path}")
    records = read_fasta(ref_path)
    if not records:
        raise PipelineError("Reference contains no FASTA records.")
    names = [n.split()[0] for n, _ in records]
    if len(set(names)) != len(names):
        raise PipelineError("Reference contains duplicate sequence names.")
    return names


# ------------------------------------------------------------ masking & depth
def make_mask_bed(depth_path, bed_path, min_depth: int, fai_path) -> None:
    """Merge low-coverage positions into BED intervals (0-based, half-open).

    Reference sequences absent from the depth file (no reads at all) are masked over their full length.
    """
    chrom, start, end = None, None, None
    seen = set()
    with open(depth_path) as fin, open(bed_path, "w") as fout:
        for line in fin:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            c, pos, d = fields[0], int(fields[1]), int(fields[2])
            seen.add(c)
            if d < min_depth:
                if chrom == c and end == pos - 1:
                    end = pos
                else:
                    if chrom is not None:
                        fout.write(f"{chrom}\t{start}\t{end}\n")
                    chrom, start, end = c, pos - 1, pos
            else:
                if chrom is not None:
                    fout.write(f"{chrom}\t{start}\t{end}\n")
                    chrom = None
        if chrom is not None:
            fout.write(f"{chrom}\t{start}\t{end}\n")
        with open(fai_path) as fai:
            for line in fai:
                f = line.split("\t")
                if f[0] not in seen:
                    fout.write(f"{f[0]}\t0\t{f[1]}\n")


def mean_depth_by_sequence(depth_path) -> Dict[str, float]:
    sums: Dict[str, int] = {}
    counts: Dict[str, int] = {}
    with open(depth_path) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 3:
                continue
            sums[p[0]] = sums.get(p[0], 0) + int(p[2])
            counts[p[0]] = counts.get(p[0], 0) + 1
    return {k: round(sums[k] / counts[k], 1) for k in sums if counts[k]}


def filter_consensus(fasta_in, fasta_out, max_n_pct: float):
    """Keep reference sequences with N% <= max_n_pct. Returns (kept, dropped, n_pct_by_sequence)."""
    kept, dropped, n_by_seg, keep_records = [], [], {}, []
    for name, s in read_fasta(fasta_in):
        key = name.split()[0]
        n_pct = s.upper().count("N") / len(s) * 100 if s else 100.0
        n_by_seg[key] = round(n_pct, 2)
        if n_pct <= max_n_pct:
            keep_records.append((name, s))
            kept.append(key)
        else:
            dropped.append(key)
    write_fasta(keep_records, fasta_out)
    return kept, dropped, n_by_seg


def parse_flagstat(path) -> dict:
    metrics = {}
    content = Path(path).read_text()
    m_total = re.search(r"(\d+) \+ \d+ in total", content)
    m_mapped = re.search(r"(\d+) \+ \d+ mapped \(([\d.]+|N/A)%", content)
    if m_total:
        metrics["total"] = int(m_total.group(1))
    if m_mapped:
        metrics["mapped"] = int(m_mapped.group(1))
        metrics["rate"] = m_mapped.group(2)
    return metrics


def parse_idxstats(path) -> List[dict]:
    rows = []
    for line in Path(path).read_text().splitlines():
        f = line.split("\t")
        if len(f) >= 4 and f[0] != "*":
            rows.append({"Sequence": f[0], "Length (bp)": int(f[1]), "Mapped Reads": int(f[2])})
    return rows


# --------------------------------------------------------------- pipeline
def process_sample(name: str, files: List[Path], ref_path: Path, out_root: Path,
                   params: Params, log: Log = None) -> SampleResult:
    """Run the full pipeline for one sample."""
    workdir = Path(out_root) / name
    workdir.mkdir(parents=True, exist_ok=True)

    ref = workdir / "reference.fasta"
    shutil.copyfile(ref_path, ref)
    merged = workdir / f"{name}_merged.fastq.gz"
    merge_reads(files, merged)

    bam = workdir / f"{name}_sorted.bam"
    flagstat = workdir / f"{name}_flagstat.txt"
    idxstats = workdir / f"{name}_idxstats.txt"
    depth = workdir / f"{name}_depth.txt"
    bed = workdir / f"{name}_low_coverage_mask.bed"
    vcf = workdir / f"{name}_variants.vcf.gz"
    raw = workdir / f"{name}_raw_consensus.fasta"
    final = workdir / f"{name}_consensus.fasta"

    t = params.threads
    run_shell(f"samtools faidx {_q(ref)}", log)
    # -F 2308 = drop unmapped (4), secondary (256), supplementary (2048)
    run_shell(
        f"minimap2 -ax {params.preset} -t {t} {_q(ref)} {_q(merged)} | "
        f"samtools view -b -F 2308 -@ {t} | samtools sort -@ {t} -o {_q(bam)}", log)
    run_shell(f"samtools index {_q(bam)}", log)
    run_shell(f"samtools flagstat {_q(bam)} > {_q(flagstat)}", log)
    run_shell(f"samtools idxstats {_q(bam)} > {_q(idxstats)}", log)
    # -aa also reports reference sequences that received no reads at all
    run_shell(f"samtools depth -aa -J {_q(bam)} > {_q(depth)}", log)

    make_mask_bed(depth, bed, params.min_depth, Path(str(ref) + ".fai"))

    vfilter = (
        f"INFO/DP>={params.min_depth} && QUAL>={params.min_qual} && "
        f"(INFO/DP4[2]+INFO/DP4[3])/(INFO/DP4[0]+INFO/DP4[1]+INFO/DP4[2]+INFO/DP4[3])>={params.min_af}"
    )
    call_flag = "-V indels" if params.snps_only else ""
    run_shell(
        f"bcftools mpileup -Ou -f {_q(ref)} -d 10000 -L 10000 -B -Q 0 {_q(bam)} | "
        f"bcftools call --ploidy 1 -mv {call_flag} -Ou | "
        f"bcftools view -i {shlex.quote(vfilter)} -Oz -o {_q(vcf)}", log)
    run_shell(f"bcftools index {_q(vcf)}", log)
    run_shell(
        f"bcftools consensus -f {_q(ref)} -m {_q(bed)} --mask-with N {_q(vcf)} > {_q(raw)}", log)

    kept, dropped, n_by_seg = filter_consensus(raw, final, params.max_n_pct)
    try:
        os.remove(merged)  # large intermediate
    except OSError:
        pass

    stats = parse_flagstat(flagstat)
    depths = mean_depth_by_sequence(depth)
    sequences = []
    for row in parse_idxstats(idxstats):
        seg = row["Sequence"]
        row["Mean Depth"] = depths.get(seg, 0.0)
        row["Missing Data (N%)"] = n_by_seg.get(seg)
        row["Result"] = "Kept" if seg in kept else "Dropped"
        sequences.append(row)

    return SampleResult(
        sample=name, n_files=len(files),
        status="OK" if kept else "No sequence passed filter",
        mapped_reads=stats.get("mapped", 0),
        mapping_rate=(f"{stats['rate']}%" if stats.get("rate", "N/A") != "N/A" else "N/A"),
        kept=kept, dropped=dropped,
        consensus_path=str(final) if kept else None,
        sequences=sequences,
    )


def run_batch(samples: Dict[str, List[Path]], ref_path: Path, out_root: Path,
              params: Params, log: Log = None,
              progress: Optional[Callable[[int, int, str], None]] = None) -> List[SampleResult]:
    """Process many samples; one failure does not stop the rest."""
    missing = check_tools()
    if missing:
        raise PipelineError("Missing required tools on PATH: " + ", ".join(missing))
    validate_reference(ref_path)
    out_root = Path(out_root)
    out_root.mkdir(parents=True, exist_ok=True)

    results: List[SampleResult] = []
    for i, (name, files) in enumerate(samples.items()):
        if progress:
            progress(i, len(samples), name)
        try:
            results.append(process_sample(name, files, ref_path, out_root, params, log))
        except Exception as e:  # keep going with other samples
            results.append(SampleResult(sample=name, n_files=len(files),
                                        status=f"FAILED: {str(e).splitlines()[0][:120]}"))
    if progress:
        progress(len(samples), len(samples), "")

    # Combined FASTA (sample name in header) and summary table
    combined = out_root / "all_samples_consensus.fasta"
    combined.write_text("")
    for r in results:
        if r.consensus_path:
            write_fasta(read_fasta(r.consensus_path), combined, mode="a", prefix=f"{r.sample}|")
    with open(out_root / "summary.tsv", "w") as f:
        f.write("sample\tfastq_files\tmapped_reads\tmapping_rate\tsequences_kept\tsequences_total\tstatus\n")
        for r in results:
            f.write(f"{r.sample}\t{r.n_files}\t{r.mapped_reads}\t{r.mapping_rate}\t"
                    f"{len(r.kept)}\t{len(r.kept) + len(r.dropped)}\t{r.status}\n")
    return results


def make_zip(out_root: Path) -> Path:
    out_root = Path(out_root)
    zip_path = out_root / "refcons_results.zip"
    with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as z:
        for root, _, files in os.walk(out_root):
            for fn in files:
                fp = Path(root) / fn
                if fp != zip_path:
                    z.write(fp, arcname=str(fp.relative_to(out_root)))
    return zip_path
