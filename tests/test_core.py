import gzip
from pathlib import Path

from refcons.core import (discover_samples, filter_consensus, make_mask_bed,
                          mean_depth_by_sequence, merge_reads, read_fasta, validate_reference)
import pytest


def test_make_mask_bed_merges_and_masks_missing_sequence(tmp_path):
    depth = tmp_path / "d.txt"
    depth.write_text("\n".join([
        "s1\t1\t0", "s1\t2\t0", "s1\t3\t9", "s1\t4\t1", "s1\t5\t9",
    ]) + "\n")
    fai = tmp_path / "r.fai"
    fai.write_text("s1\t5\t0\t0\t0\ns2\t100\t0\t0\t0\n")  # s2 has no depth rows
    bed = tmp_path / "m.bed"
    make_mask_bed(depth, bed, 5, fai)
    lines = bed.read_text().splitlines()
    assert lines == ["s1\t0\t2", "s1\t3\t4", "s2\t0\t100"]


def test_filter_consensus_drops_high_n(tmp_path):
    fa = tmp_path / "in.fa"
    fa.write_text(">good\nACGTACGTAC\n>bad\nNNNNNNNNAC\n")
    out = tmp_path / "out.fa"
    kept, dropped, n = filter_consensus(fa, out, 50)
    assert kept == ["good"] and dropped == ["bad"]
    assert n["bad"] == 80.0
    assert [r[0] for r in read_fasta(out)] == ["good"]


def test_merge_reads_gz_and_plain(tmp_path):
    a = tmp_path / "a.fastq.gz"
    b = tmp_path / "b.fastq"
    with gzip.open(a, "wt") as f:
        f.write("@r1\nACGT\n+\nIIII\n")
    b.write_text("@r2\nTTTT\n+\nIIII\n")
    out = tmp_path / "m.fastq.gz"
    merge_reads([a, b], out)
    with gzip.open(out, "rt") as f:
        text = f.read()
    assert "@r1" in text and "@r2" in text


def test_discover_samples_ignores_other_folders(tmp_path):
    for name in ["barcode01", "barcode03", "other_folder"]:
        d = tmp_path / name
        d.mkdir()
        (d / "x.fastq.gz").write_bytes(b"")
    (tmp_path / "barcode05").mkdir()  # empty -> ignored
    assert list(discover_samples(tmp_path)) == ["barcode01", "barcode03"]


def test_mean_depth(tmp_path):
    d = tmp_path / "d.txt"
    d.write_text("a\t1\t2\na\t2\t4\nb\t1\t0\n")
    assert mean_depth_by_sequence(d) == {"a": 3.0, "b": 0.0}


def test_validate_reference_duplicates(tmp_path):
    ref = tmp_path / "r.fa"
    ref.write_text(">s1\nACGT\n>s1\nACGT\n")
    with pytest.raises(Exception):
        validate_reference(ref)
