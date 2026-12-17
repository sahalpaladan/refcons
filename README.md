# refcons

**Reference-guided consensus sequences from Nanopore reads, built from aligned reads only.**

Many consensus workflows copy the reference wherever no reads cover a position, which silently
produces sequence that was never observed. `refcons` does not: positions without enough read support
become `N`, and reference sequences (segments, contigs, genes) that receive almost no reads are
removed from the output instead of being reported as a copy of the reference.

Works with any **haploid** target: viruses (including segmented genomes), bacteria, plasmids,
amplicon panels. The reference may contain one sequence or many.

## Features

* Batch mode: one run processes every sample folder (default pattern `barcodeNN`; other folders are ignored)
* Merges all `.fastq.gz` / `.fastq` files inside a sample folder automatically
* Primary alignments only (unmapped, secondary and supplementary alignments removed)
* Positions with depth below `--min-depth` become `N`, including whole reference sequences that received zero reads
* Strict variant filtering to avoid false variants: haploid calling plus QUAL, depth and allele-fraction filters, SNPs only by default
* Drops reference sequences with too much missing data
* Command-line tool **and** Streamlit GUI
* Built-in example dataset with known answers and a `refcons-validate` command to check any consensus against a known sequence

## Installation

External tools (`minimap2`, `samtools`, `bcftools`) are not pip-installable, so use conda/mamba:

```bash
git clone https://github.com/sahalpaladan/refcons.git
cd refcons
conda env create -f environment.yml
conda activate refcons
pip install -e ".\[app]"
```

### Docker

```bash
docker build -t refcons .
docker run --rm -v /path/to/data:/data refcons \\
    refcons -i /data/run\_folder -r /data/reference.fasta -o /data/refcons\_results
# GUI
docker run --rm -p 8501:8501 -v /path/to/data:/data refcons \\
    refcons-app --server.address 0.0.0.0
```

## Usage

### Expected input

```
run\_folder/
├── reference.fasta     # one or more reference sequences (.fasta/.fa/.txt)
├── barcode01/          # one or more FASTQ(.gz) files per sample
│   ├── a.fastq.gz
│   └── b.fastq.gz
├── barcode02/
└── other\_folder/       # ignored (does not match the sample pattern)
```

### Command line

```bash
refcons -i run\_folder -r reference.fasta -o results -t 8
refcons -i run\_folder -r reference.fasta -o results -b barcode01 barcode05   # selected samples only
refcons -i run\_folder -r reference.fasta -o results --pattern "^sample\_"     # custom folder names
refcons -i reads\_folder -r reference.fasta -o results                        # FASTQ files directly in one folder = one sample
```

### GUI

```bash
refcons-app
```

### Options

|Option|Default|Meaning|
|-|-|-|
|`--min-depth`|5|Bases covered by fewer reads become `N`|
|`--max-n-pct`|50|Drop reference sequences with more than this % of `N`|
|`--min-af`|0.8|Min fraction of reads supporting a variant|
|`--min-qual`|30|Min variant QUAL|
|`--include-indels`|off|Also call indels (default SNPs only)|
|`--pattern`|`^barcode\\d+$`|Regex for sample folder names|
|`--preset`|`map-ont`|minimap2 preset (`map-ont`, `lr:hq`, `map-hifi`, `sr`)|
|`-t, --threads`|8|CPU threads|
|`--zip`|off|Also write a ZIP of all outputs|

## Output

```
results/
├── summary.tsv                     # one row per sample
├── all\_samples\_consensus.fasta     # headers: >barcode01|sequence\_name
└── barcode01/
    ├── barcode01\_consensus.fasta   # final (filtered)
    ├── barcode01\_raw\_consensus.fasta
    ├── barcode01\_sorted.bam(.bai)
    ├── barcode01\_depth.txt, \_flagstat.txt, \_idxstats.txt
    ├── barcode01\_low\_coverage\_mask.bed
    └── barcode01\_variants.vcf.gz
```

## How it works

1. Merge the sample's FASTQ files
2. `minimap2 -ax <preset>`, then `samtools view -F 2308` (primary, mapped) and sort
3. `samtools depth -aa` (zero-coverage reference sequences included)
4. Merge low-depth positions into a BED mask (sequences with no reads are masked fully)
5. `bcftools mpileup | call --ploidy 1 | view -i` with depth, QUAL and allele-fraction filters
6. `bcftools consensus -m mask.bed --mask-with N`
7. Remove reference sequences above the `N` threshold

## Example data and validation

Simulated data with known answers is included in `example\_data/` (or regenerate it anywhere with
`refcons-example -o my\_example`). It has four barcodes: full coverage, a sequence with no reads, almost no reads,
and a coverage gap. The true sequences and true SNPs are provided.

```bash
refcons -i example\_data/reads -r example\_data/reference.fasta -o example\_out -t 4
refcons-validate -c example\_out/barcode01/barcode01\_consensus.fasta \\
                 -t example\_data/truth/barcode01\_truth.fasta
```

`refcons-validate` aligns a consensus to any known FASTA (for example a Sanger-confirmed sequence) and reports per-sequence
length, N%, mismatches, indel bases and identity. `N` bases are counted separately and are not mismatches.
Expected and measured results for the example data are in `example\_data/EXPECTED\_RESULTS.md`.

## Limitations

* **Haploid only.** Calling uses `--ploidy 1`; not intended for diploid/polyploid samples.
* Variant calling uses `bcftools`, not a Nanopore-specific model; for the highest accuracy, polish with a tool such as medaka.
* Real mixed populations / minor variants below `--min-af` are not represented.
* With SNPs only (default), true indels relative to the reference are not applied.
* Tested on simulated data only so far (0 false variants on the included example, but real errors are not random); validate on samples with a known sequence before relying on results.

## Development

```bash
pip install -e ".\[app,dev]"
pytest
```

The end-to-end test needs `minimap2`, `samtools` and `bcftools` (>=1.10); it is skipped if they are absent.

## Citation and license

See `CITATION.cff`. Released under the MIT license.

