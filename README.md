# HImprint

**HMM-based Imprinted DMR Detection from Long-read data**

[![License](https://img.shields.io/badge/License-PolyForm%20Noncommercial%201.0.0-green)](LICENSE)

HImprint is designed for detecting imprinted DMRs from haplotype-resolved long-read methylation data. It takes per-CpG methylation levels for haplotype 1 and haplotype 2 (or a pre-computed per-CpG difference, hap1 − hap2) and reports allele-specific DMRs between the two haplotypes. Each CpG is first observed in one of three states from the haplotype methylation difference and the cutoff `-c`: S0 "no allelic difference", S1 "haplotype 1 higher" or S2 "haplotype 2 higher". A 3-state HMM is then decoded along each chromosome (posterior/MAP decoding; chromosomes in parallel), and runs of S1 or S2 with at least `--length` CpGs are reported as calls. HImprint does not assign parental origin: a call states which haplotype has the higher methylation, not whether that haplotype is maternal or paternal.

---

## Installation

HImprint requires **Python 3.10 or later (tested with 3.10)** on Linux.

```bash
git clone https://github.com/SeonYeopKim98/HImprint.git
cd HImprint
conda env create -f environment.yml
conda activate himprint
pip install .
```

Alternatively, `pip install "git+https://github.com/SeonYeopKim98/HImprint.git"`.

> **Dependencies.** `pomegranate` (the HMM backend) depends on **PyTorch**, which `pip` installs automatically; this adds several hundred MB to the installation. A GPU is not required; HImprint runs on CPU.

## Quick start

```bash
himprint --hap1 test/example.hap1.bed --hap2 test/example.hap2.bed -s example -t 2 -o example.himprint.bed
```

The calls (lines not starting with `##`) should be the same as in `test/expected_output.bed`.

---

## Input

HImprint accepts two input modes.

### Mode A — two haplotype BED files (pb-CpG-tools format)

```bash
himprint --hap1 sample.hap1.bed.gz --hap2 sample.hap2.bed.gz -s sample -o sample.himprint.bed
```

Mode A expects pb-CpG-tools haplotype BED files (9 columns; columns 1, 2, 6, 9 = chrom, begin, coverage, methylation %). Plain or gzip-compressed files are accepted.

### Mode B — pre-computed methylation-difference table (`-i`)

The table must have a header line and columns `chrom`, `start` (or `startp`), `end` (or `endp`) and `meth_diff` (or `meth`; hap1 − hap2, from −1 to 1). Optional columns `cov1` and `cov2` (per-haplotype coverage) enable `--min_cov` in this mode. Without them, `--min_cov` greater than 1 stops with an error; because the default `--min_cov` is 4, a table without `cov1`/`cov2` needs `--min_cov 1`.

```bash
himprint -i sample.meth_diff.tsv -s sample --min_cov 1 -o sample.himprint.bed
```

### Supported inputs and tested versions

| Source | Tested version | Route |
|---|---|---|
| PacBio: pb-CpG-tools `aligned_bam_to_cpg_scores --hap-tag HP` (`*.hap1.bed.gz`, `*.hap2.bed.gz`) | 3.0.0 (model mode) | Mode A directly |
| ONT: modkit `pileup --partition-tag HP --combine-strands --cpg` (`1.bed`, `2.bed`) | 0.5.0 | `tools/modkit_to_hapbed.py <hap>.bed -o <hap>.pb.bed` → Mode A |
| ONT: modbam2bed haplotype bedMethyl (14 columns) | GIAB HG002 release files | `tools/modkit_to_hapbed.py` → Mode A |
| Any per-CpG difference table (`chrom start end meth_diff [cov1 cov2]`) | — | Mode B (`-i`) |

### Recommended route for ONT data

1. Reads with base modification calls (MM/ML tags; for example, from Dorado), aligned to the reference.
2. Phase and haplotag the reads (HP tag).
3. `modkit pileup --partition-tag HP --combine-strands --cpg` → one bedMethyl file per haplotype.
4. `python tools/modkit_to_hapbed.py <hap>.bed -o <hap>.pb.bed --type hap1` (and `--type hap2`) for each haplotype.
5. Run HImprint in Mode A on the two converted files (the coverage filter `--min_cov` applies).

`tools/modkit_to_hapbed.py` accepts only two bedMethyl layouts: modkit pileup (18 columns) and ONT modbam2bed (14 columns). The layout is fixed by the first data line; any other layout stops with an error and no output.

### Input checks

Each input file is checked before the HMM step. A file that does not match the expected format stops the run with an error message naming the file, line, and column.

| Input | Expected format | Main checks |
|---|---|---|
| `--hap1` / `--hap2` | pb-CpG-tools haplotype BED (9 columns; header optional) | 9 columns in every row; coverage in column 6; methylation in column 9 as a percentage (0–100) |
| `-i` | Tab-separated table with a header line: `chrom`, `start`, `end`, `meth_diff` (hap1 − hap2, −1 to 1); optional `cov1` and `cov2` | Required columns present; values in range. Without `cov1`/`cov2`, `--min_cov` greater than 1 (including the default 4) is an error |
| `tools/modkit_to_hapbed.py` | bedMethyl from modkit pileup (18 columns) or modbam2bed (14 columns) | Column count; counts and percentages in range |

---

## Options

| Option | Default | Description |
|---|---|---|
| `--hap1` | — | Haplotype 1 CpG methylation BED file (pb-CpG-tools format) |
| `--hap2` | — | Haplotype 2 CpG methylation BED file (pb-CpG-tools format) |
| `-i, --input` | — | Precomputed methylation difference file (columns: chrom, start, end, meth_diff, cov1, cov2) |
| `-c, --cutoff` | `0.9` | Per-CpG methylation-difference cutoff |
| `-l, --length` | `10` | Minimum number of CpGs in a detected DMR |
| `--pe` | `0.6` | Probability that a CpG in a given state shows the matching observation |
| `--pt` | `0.95` | Probability that the next CpG remains in the same state |
| `--min_cov` | `4` | Minimum number of reads per haplotype at a CpG |
| `--max-gap` | `5000` | Split calls at inter-CpG gaps larger than this distance (bp) |
| `-t, --threads` | `16` | Number of parallel processes (Dask workers) |
| `-s, --sample` | inferred | Sample name (used in output filename and header) |
| `-o, --output` | auto | Output BED file path |

Either `-i` or both `--hap1` and `--hap2` must be given. Run `himprint --help` for the full descriptions.

---

## Output

A tab-separated BED-like file. Lines starting with `##` record the run; the line starting with `#chrom` names the columns.

```
##HImprint v1.1.3
##Date: ...
##Sample: example
##Parameters: cutoff=0.9, min_length=10, pe=0.6, pt=0.95, min_cov=4, max_gap=5000
##Input CpGs: 669
##Runtime: ...
#chrom	start	end	state	n_cpg	dmr_length
chr15	24954888	24956615	hap1_methylated	106	1727
chr7	130490345	130493610	hap1_methylated	208	3265
```

| Column | Description |
|---|---|
| `chrom` | Chromosome |
| `start` | 0-based position of the first CpG in the call |
| `end` | Position of the last CpG in the call + 1 |
| `state` | `hap1_methylated`: haplotype 1 higher (S1); `hap2_methylated`: haplotype 2 higher (S2). Regions in S0 (no allelic difference) are not written |
| `n_cpg` | Number of CpGs in the call (CpGs measured on both haplotypes after the coverage filter) |
| `dmr_length` | `end` − `start` (bp) |

`##Input CpGs` is the number of CpGs measured on both haplotypes after the coverage filter.

---

## Notes on interpretation

- **Parental origin.** HImprint does not assign parental origin. Haplotype 1 and haplotype 2 are the labels of the phasing input.
- **chrX.** In female samples, calls on chromosome X can reflect X-chromosome inactivation.
- **Processes and memory (`-t`).** `-t` is the number of worker processes; peak memory increases with it.
- **Depth.** HImprint was evaluated on PacBio HiFi data with mean depth of 31–109×.
- **Coverage (`--min_cov`).** When sequencing depth permits, `--min_cov` can be set higher than the default.

---

## Example data

`test/example.hap1.bed` and `test/example.hap2.bed` contain 669 CpGs measured on both haplotypes from sample NA12891 (CEPH 1463; Kronenberg et al., 2025) on chromosomes 7 and 15. `test/expected_output.bed` is the output of the quick-start command above.

---

## Tests

```bash
python test/test_input_filter.py
python test/test_converter.py        # or: python -m pytest test/test_converter.py
```

---

## Citation

If you use HImprint, please cite the software using `CITATION.cff` (manuscript under revision).

## License

HImprint is released under the **PolyForm Noncommercial License 1.0.0**.
It is free to use for non-commercial purposes, including academic research, teaching, and evaluation.
Commercial use requires a separate license. See [LICENSE](LICENSE) for the full terms.
