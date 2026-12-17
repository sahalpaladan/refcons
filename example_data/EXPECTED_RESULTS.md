# Example dataset: known answers

This data is **simulated** (`refcons-example`, seed 7, 40x). The true sample sequences are in `truth/`
and every true SNP is listed in `truth/true_snps.tsv`, so you can check the pipeline against a known answer.

Read simulation: ~2% substitutions, ~1% insertions and ~1.5% deletions per base (3x more indels inside
homopolymers), reads from both strands, lengths 400-1500 bp, split into 3 FASTQ.GZ files per barcode.
`reads/other_folder/` must be ignored by the pipeline.

## Run

```bash
refcons -i example_data/reads -r example_data/reference.fasta -o example_out -t 4
refcons-validate -c example_out/barcode01/barcode01_consensus.fasta -t example_data/truth/barcode01_truth.fasta
```

## What is expected, and what was measured

| Barcode | Scenario | Expected | Measured |
|---|---|---|---|
| barcode01 | full coverage, all 5 sequences | 5/5 kept, consensus = truth | 5/5 kept, 1 mismatch (missed SNP, see below) |
| barcode02 | **no reads** for seq3 | seq3 dropped (never copied from reference) | 4/5 kept, seq3 dropped, 1 missed SNP |
| barcode03 | only 6 reads | nothing passes the filter | 0/5 kept, "No sequence passed filter" |
| barcode04 | **coverage gap** in seq2 (positions 601-800) | an N-run over the gap, the rest = truth | 5/5 kept, N-run at 573-816, 0 mismatches |

## Accuracy against the known SNPs (barcodes 01, 02, 04)

| Settings | True SNPs (callable) | Recovered | Missed | **False variants** |
|---|---|---|---|---|
| default (`--min-af 0.8`, 40x) | 258 | 256 | 2 | **0** |
| `--min-af 0.7` (40x) | 258 | 257 | 1 | **0** |
| `--min-af 0.6` (40x) | 258 | 258 | 0 | **0** |
| default (`--min-af 0.8`, 12x) | 252 | 243 | 9 | **0** |
| `--min-af 0.6` (12x) | 252 | 249 | 3 | **0** |

Notes:

- No false variants were produced in any setting. When the pipeline is wrong it is conservative: a "missed"
  SNP means the reference base was kept, never an invented base.
- The 2 missed SNPs at 40x (barcode01 seq1 position 1924, barcode02 seq2 position 1421) had about 69% of reads
  supporting the SNP, just under the 0.8 cutoff, because simulated indel errors next to homopolymers disturb
  some alignments.
- The N-runs are slightly wider than the 200 bp gap (573-816 vs 601-800) because positions near the edge of
  the gap have fewer than `--min-depth` reads.
- These results come from one random simulation. Real data has systematic (non-random) errors, so validate on
  samples with a known sequence before relying on a threshold.
