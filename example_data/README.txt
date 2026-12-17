Generate a simulated example dataset with KNOWN correct answers.

Creates a multi-sequence reference, several barcode folders of Nanopore-like reads
(substitution, insertion and deletion errors, extra homopolymer indels, both strands),
and the true sample sequences so results can be validated with `refcons-validate`.

Scenarios (each barcode has its own random true SNPs relative to the reference):
  barcode01  full coverage on all sequences            -> all sequences kept
  barcode02  no reads for seq3 (dropout)               -> seq3 dropped
  barcode03  only a handful of reads                   -> nothing passes the filter
  barcode04  coverage gap inside seq2 (positions 600-800) -> N-run in seq2, rest kept

Run:
  refcons -i example_data/reads -r example_data/reference.fasta -o example_out -t 4
  refcons-validate -c example_out/barcode01/barcode01_consensus.fasta -t example_data/truth/barcode01_truth.fasta
