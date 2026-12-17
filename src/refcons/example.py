"""Generate a simulated example dataset with KNOWN correct answers.

Creates a multi-sequence reference, several barcode folders of Nanopore-like reads
(substitution, insertion and deletion errors, extra homopolymer indels, both strands),
and the true sample sequences so results can be validated with `refcons-validate`.

Scenarios (each barcode has its own random true SNPs relative to the reference):
  barcode01  full coverage on all sequences            -> all sequences kept
  barcode02  no reads for seq3 (dropout)               -> seq3 dropped
  barcode03  only a handful of reads                   -> nothing passes the filter
  barcode04  coverage gap inside seq2 (positions 600-800) -> N-run in seq2, rest kept
"""
from __future__ import annotations

import argparse
import gzip
import random
from pathlib import Path

SEQ_LENGTHS = {"seq1": 2000, "seq2": 1600, "seq3": 1200, "seq4": 900, "seq5": 600}
GAP = ("seq2", 600, 800)            # 0-based half-open window with no reads (barcode04)
SNP_RATE = 0.015                    # ~1.5% divergence from the reference
_COMP = str.maketrans("ACGT", "TGCA")


def revcomp(s: str) -> str:
    return s.translate(_COMP)[::-1]


def rand_seq(n: int, rng: random.Random) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


def add_snps(seq: str, rng: random.Random):
    """Return (mutated sequence, list of (pos0, ref, alt))."""
    s, muts = list(seq), []
    for pos in sorted(rng.sample(range(len(seq)), max(1, int(len(seq) * SNP_RATE)))):
        alt = rng.choice([b for b in "ACGT" if b != s[pos]])
        muts.append((pos, s[pos], alt))
        s[pos] = alt
    return "".join(s), muts


def add_errors(read: str, rng: random.Random, sub=0.02, ins=0.01, dele=0.015) -> str:
    """Nanopore-like errors; indels are 3x more likely inside homopolymers."""
    out, prev = [], ""
    for b in read:
        homo = 3 if b == prev else 1
        r = rng.random()
        if r < dele * homo:
            prev = b
            continue
        if r < dele * homo + sub:
            out.append(rng.choice([x for x in "ACGT" if x != b]))
        else:
            out.append(b)
        if rng.random() < ins * homo:
            out.append(b)
        prev = b
    return "".join(out)


def sim_reads(name, seq, depth, rng, gap=None):
    """Simulate reads covering `seq` at roughly `depth`; optionally avoid a window."""
    reads, total, target = [], 0, depth * len(seq)
    while total < target:
        length = min(rng.randint(400, 1500), len(seq))
        start = max(0, min(rng.randint(-(length - 150), len(seq) - 150), len(seq) - 1))
        end = min(len(seq), start + length)
        if gap and gap[0] == name and start < gap[2] and end > gap[1]:
            continue  # read overlaps the dropout window
        frag = add_errors(seq[start:end], rng)
        if rng.random() < 0.5:
            frag = revcomp(frag)
        reads.append(frag)
        total += end - start
    return reads


def write_fastq_parts(reads, folder: Path, n_parts: int = 3, prefix: str = "r"):
    folder.mkdir(parents=True, exist_ok=True)
    for p in range(n_parts):
        with gzip.open(folder / f"FAB{p:03d}_pass_{prefix}.fastq.gz", "wt") as f:
            for i, r in enumerate(reads[p::n_parts]):
                f.write(f"@{prefix}_{p}_{i}\n{r}\n+\n{'5' * len(r)}\n")


def write_fasta(path: Path, records):
    with open(path, "w") as f:
        for name, s in records:
            f.write(f">{name}\n")
            for i in range(0, len(s), 70):
                f.write(s[i:i + 70] + "\n")


def make_example(out_dir, depth: int = 40, seed: int = 7) -> dict:
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    rng = random.Random(seed)
    ref = {n: rand_seq(L, rng) for n, L in SEQ_LENGTHS.items()}
    write_fasta(out / "reference.fasta", ref.items())
    (out / "truth").mkdir(parents=True, exist_ok=True)

    scenarios = {
        "barcode01": dict(depth={n: depth for n in ref}),
        "barcode02": dict(depth={**{n: depth for n in ref}, "seq3": 0}),
        "barcode03": dict(depth={n: 0 for n in ref}, few=6),
        "barcode04": dict(depth={n: depth for n in ref}, gap=GAP),
    }
    mut_rows = ["sample\tsequence\tposition_1based\tref\talt"]
    for bc, sc in scenarios.items():
        truth, reads = {}, []
        for n, s in ref.items():
            t, muts = add_snps(s, rng)
            truth[n] = t
            mut_rows += [f"{bc}\t{n}\t{p + 1}\t{a}\t{b}" for p, a, b in muts]
            if sc["depth"][n] > 0:
                reads += sim_reads(n, t, sc["depth"][n], rng, sc.get("gap"))
        if sc.get("few"):
            reads = [add_errors(truth["seq1"][i:i + 800], rng) for i in range(0, 6 * 100, 100)]
        rng.shuffle(reads)
        write_fastq_parts(reads, out / "reads" / bc, prefix=bc)
        write_fasta(out / "truth" / f"{bc}_truth.fasta", truth.items())

    (out / "truth" / "true_snps.tsv").write_text("\n".join(mut_rows) + "\n")
    ignored = out / "reads" / "other_folder"       # must be ignored by the pipeline
    write_fastq_parts(["ACGT" * 100], ignored, n_parts=1, prefix="ignored")
    (out / "README.txt").write_text(__doc__ + "\nRun:\n"
        "  refcons -i example_data/reads -r example_data/reference.fasta -o example_out -t 4\n"
        "  refcons-validate -c example_out/barcode01/barcode01_consensus.fasta "
        "-t example_data/truth/barcode01_truth.fasta\n")
    return {"reference": ref, "scenarios": list(scenarios)}


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog="refcons-example",
                                description="Write a simulated example dataset with known answers.")
    p.add_argument("-o", "--out", default="example_data", help="Output folder (default example_data)")
    p.add_argument("--depth", type=int, default=40, help="Simulated depth per sequence (default 40)")
    p.add_argument("--seed", type=int, default=7)
    a = p.parse_args(argv)
    make_example(a.out, a.depth, a.seed)
    print(f"Example data written to {a.out}/ (see {a.out}/README.txt)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
