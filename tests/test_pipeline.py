"""End-to-end test on simulated data. Skipped when minimap2/samtools/bcftools are absent."""
import gzip
import random

import pytest

from refcons.core import Params, check_tools, discover_samples, read_fasta, run_batch

pytestmark = pytest.mark.skipif(bool(check_tools()), reason="external tools not installed")


def rand_seq(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def test_end_to_end(tmp_path):
    rng = random.Random(1)
    seg1, seg2 = rand_seq(1500, rng), rand_seq(900, rng)
    ref = tmp_path / "ref.txt"  # .txt reference must work
    ref.write_text(f">ref1\n{seg1}\n>ref2\n{seg2}\n")

    # Sample reads come from ref1 only, all carrying a SNP at position 750
    snp_pos = 750
    alt = "A" if seg1[snp_pos] != "A" else "C"
    sample = seg1[:snp_pos] + alt + seg1[snp_pos + 1:]

    bc = tmp_path / "reads" / "barcode01"
    bc.mkdir(parents=True)
    for part in range(2):  # two FASTQ files in one barcode
        with gzip.open(bc / f"part{part}.fastq.gz", "wt") as f:
            for i in range(120):
                start = rng.randint(0, 1000)
                s = sample[start:start + 500]
                f.write(f"@r{part}_{i}\n{s}\n+\n{'I' * len(s)}\n")
    (tmp_path / "reads" / "other_folder").mkdir()  # must be ignored

    samples = discover_samples(tmp_path / "reads")
    assert list(samples) == ["barcode01"]

    res = run_batch(samples, ref, tmp_path / "out", Params(threads=2))[0]
    assert res.status == "OK"
    assert res.kept == ["ref1"]        # ref2 has zero reads -> dropped, never copied from reference
    assert "ref2" in res.dropped

    cons = dict(read_fasta(res.consensus_path))["ref1"]
    assert len(cons) == len(seg1)
    assert cons[snp_pos] == alt         # real SNP called
    # every non-N base equals the reference except the SNP (no false variants)
    diffs = [i for i, (a, b) in enumerate(zip(cons, seg1)) if a != "N" and a != b]
    assert diffs == [snp_pos]
