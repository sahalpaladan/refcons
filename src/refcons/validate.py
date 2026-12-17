"""Compare a consensus FASTA with a known (truth) FASTA.

Each consensus sequence is aligned to the truth sequences with minimap2 (-x asm5 --cs), so it also
works for real known sequences (e.g. Sanger) whose coordinates differ from the reference.
`N` bases are counted separately and are NOT treated as mismatches.
"""
from __future__ import annotations

import argparse
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from refcons.core import PipelineError, read_fasta

_CS = re.compile(r"(:\d+|\*[a-z]{2}|\+[a-z]+|-[a-z]+)")


def parse_cs(cs: str) -> dict:
    m = mm = n = ins = dele = 0
    for tok in _CS.findall(cs):
        if tok[0] == ":":
            m += int(tok[1:])
        elif tok[0] == "*":
            if tok[2] == "n":
                n += 1
            else:
                mm += 1
        elif tok[0] == "+":
            ins += len(tok) - 1
        else:
            dele += len(tok) - 1
    return {"matches": m, "mismatches": mm, "n_aligned": n, "ins": ins, "del": dele}


def validate(consensus_fa, truth_fa, threads: int = 2) -> list:
    if shutil.which("minimap2") is None:
        raise PipelineError("minimap2 not found on PATH")
    cons = {n.split()[0]: s for n, s in read_fasta(consensus_fa)}
    truth = {n.split()[0]: s for n, s in read_fasta(truth_fa)}
    cmd = ["minimap2", "-x", "asm5", "-c", "--cs=short", "-t", str(threads), str(truth_fa), str(consensus_fa)]
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0:
        raise PipelineError(p.stderr[-500:])

    agg = {}
    for line in p.stdout.splitlines():
        f = line.split("\t")
        tags = {t.split(":")[0]: t.split(":", 2)[2] for t in f[12:]}
        if tags.get("tp") in ("S", "I"):
            continue
        q, t = f[0], f[5]
        a = agg.setdefault(q, {"target": t, "matches": 0, "mismatches": 0, "n_aligned": 0, "ins": 0, "del": 0})
        if a["target"] != t:
            continue  # keep the first (best) target only
        for k, v in parse_cs(tags.get("cs", "")).items():
            a[k] += v

    rows, hit = [], set()
    for q, s in cons.items():
        n_total = s.upper().count("N")
        a = agg.get(q)
        if not a:
            rows.append({"sequence": q, "truth": "-", "consensus_len": len(s), "truth_len": "-",
                         "N_pct": round(100 * n_total / len(s), 2), "mismatches": "-", "indel_bp": "-",
                         "identity_pct": "-", "result": "NO ALIGNMENT"})
            continue
        hit.add(a["target"])
        errors = a["mismatches"] + a["ins"] + a["del"]
        denom = a["matches"] + errors
        ident = round(100 * a["matches"] / denom, 3) if denom else 0.0
        rows.append({"sequence": q, "truth": a["target"], "consensus_len": len(s),
                     "truth_len": len(truth[a["target"]]), "N_pct": round(100 * n_total / len(s), 2),
                     "mismatches": a["mismatches"], "indel_bp": a["ins"] + a["del"],
                     "identity_pct": ident, "result": "OK" if errors == 0 else "DIFFERENCES"})
    for t in truth:
        if t not in hit:
            rows.append({"sequence": "-", "truth": t, "consensus_len": "-", "truth_len": len(truth[t]),
                         "N_pct": "-", "mismatches": "-", "indel_bp": "-", "identity_pct": "-",
                         "result": "ABSENT FROM CONSENSUS (dropped)"})
    return rows


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="refcons-validate",
                                 description="Compare a consensus FASTA with a known (truth) FASTA.")
    ap.add_argument("-c", "--consensus", required=True, type=Path)
    ap.add_argument("-t", "--truth", required=True, type=Path)
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--tsv", type=Path, help="Also write the table to this TSV file.")
    args = ap.parse_args(argv)
    try:
        rows = validate(args.consensus, args.truth, args.threads)
    except PipelineError as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 1
    cols = ["sequence", "truth", "consensus_len", "truth_len", "N_pct", "mismatches", "indel_bp",
            "identity_pct", "result"]
    print("\t".join(cols))
    for r in rows:
        print("\t".join(str(r[c]) for c in cols))
    if args.tsv:
        args.tsv.write_text("\t".join(cols) + "\n" + "\n".join(
            "\t".join(str(r[c]) for c in cols) for r in rows) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
