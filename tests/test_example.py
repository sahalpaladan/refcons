"""Regression test on the simulated example dataset (known answers)."""
import re

import pytest

from refcons.core import Params, check_tools, discover_samples, read_fasta, run_batch
from refcons.example import GAP, make_example
from refcons.validate import validate

pytestmark = pytest.mark.skipif(bool(check_tools()), reason="external tools not installed")


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    d = tmp_path_factory.mktemp("ex")
    make_example(d, depth=40, seed=7)
    samples = discover_samples(d / "reads")
    results = run_batch(samples, d / "reference.fasta", d / "out", Params(threads=2))
    snps = {}
    for line in (d / "truth" / "true_snps.tsv").read_text().splitlines()[1:]:
        s, n, p, _, _ = line.split("\t")
        snps.setdefault((s, n), set()).add(int(p) - 1)
    return d, samples, {r.sample: r for r in results}, snps


def test_other_folder_ignored(run):
    _, samples, _, _ = run
    assert list(samples) == ["barcode01", "barcode02", "barcode03", "barcode04"]


def test_expected_kept_sequences(run):
    _, _, res, _ = run
    assert res["barcode01"].kept == ["seq1", "seq2", "seq3", "seq4", "seq5"]
    assert res["barcode02"].dropped == ["seq3"]          # no reads -> never copied from reference
    assert res["barcode03"].kept == [] and res["barcode03"].status != "OK"
    assert res["barcode04"].kept == ["seq1", "seq2", "seq3", "seq4", "seq5"]


def test_no_false_variants(run):
    d, _, res, snps = run
    ref = dict(read_fasta(d / "reference.fasta"))
    for bc in ("barcode01", "barcode02", "barcode04"):
        truth = dict(read_fasta(d / "truth" / f"{bc}_truth.fasta"))
        cons = dict(read_fasta(res[bc].consensus_path))
        for name, c in cons.items():
            for i, (x, t, r) in enumerate(zip(c, truth[name], ref[name])):
                if x != "N" and x != t:
                    # the only allowed difference is a true SNP that stayed as the reference base
                    assert i in snps[(bc, name)] and x == r, (bc, name, i)


def test_most_true_snps_recovered(run):
    d, _, res, snps = run
    found = total = 0
    for bc in ("barcode01", "barcode02", "barcode04"):
        truth = dict(read_fasta(d / "truth" / f"{bc}_truth.fasta"))
        cons = dict(read_fasta(res[bc].consensus_path))
        for name, c in cons.items():
            for i in snps[(bc, name)]:
                if c[i] != "N":
                    total += 1
                    found += c[i] == truth[name][i]
    assert found / total > 0.97


def test_gap_is_masked(run):
    _, _, res, _ = run
    s = dict(read_fasta(res["barcode04"].consensus_path))[GAP[0]]
    assert s[GAP[1]:GAP[2]] == "N" * (GAP[2] - GAP[1])
    assert s[:300].count("N") == 0


def test_validate_tool(run):
    d, _, res, _ = run
    rows = validate(res["barcode01"].consensus_path, d / "truth" / "barcode01_truth.fasta", 2)
    assert all(float(r["identity_pct"]) > 99.5 for r in rows)
