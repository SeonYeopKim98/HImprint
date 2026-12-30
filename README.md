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

Each input file is checked in full before the HMM step. A file that does not meet the conditions below stops the run with exit code 1 and an error message naming the file, line and column (the first 5 problems of each kind are shown).

| Input | Format | Required columns | What is checked |
|---|---|---|---|
| `--hap1` / `--hap2` | pb-CpG-tools haplotype BED, tab-separated, 9 columns. Lines starting with `#` are comments. Header optional (`#chrom …` as written by pb-CpG-tools, or a first line without `#`) | 1 chrom, 2 begin, 3 end, 6 cov, 9 discretized_mod_score (0–100). Columns 4, 5, 7, 8 must be present but are not used | every row has 9 columns; if a header is present, columns 1/2/3/6/9 are named `chrom`, `begin` (or `start`), `end`, `cov`, `discretized_mod_score`; begin integer ≥ 0, end integer > begin; cov integer ≥ 0; methylation a number in 0–100, and not a 0–1 fraction (all values ≤ 1 with a fractional value → error); no empty or NA values; at least one data row; at least one CpG shared by both files with cov ≥ `--min_cov` in both. A chromosome with no CpG left after merging/filtering gives a warning only |
| `-i` | methylation-difference table, tab-separated, header line required (a leading `#` on the header is allowed) | columns found by name: `chrom`; `start` or `startp`; `end` or `endp`; `meth` or `meth_diff` (hap1 − hap2, −1 to 1); optional `cov1` and `cov2` (both or neither) | header present (a first line whose 2nd and 3rd fields are integers is reported as a missing header); each required name found exactly once; start integer ≥ 0, end integer > start; difference in −1 to 1; cov1/cov2 integers ≥ 0; no empty or NA values; at least one row before and after the coverage filter. Without `cov1`/`cov2`, `--min_cov` greater than 1 (including the default 4) is an error |
| `tools/modkit_to_hapbed.py` | bedMethyl | modkit pileup: 18 columns (10 Nvalid_cov, 11 percent_modified, 12 Nmod); ONT modbam2bed: 14 columns (10 coverage, 11 freq, 12 Ncanonical, 13 Nmod) | layout fixed by the first data line (18 → modkit, 14 → modbam2bed, anything else → error); every line has the same number of columns; start/end integers with end > start; strand `+`, `-` or `.`; counts integers ≥ 0; percent/freq in 0–100 (modbam2bed `nan` allowed); Nmod ≤ Nvalid_cov (modkit), Ncanonical + Nmod ≤ coverage (modbam2bed); at least one line with the requested mod code (default `m`). No output file is written when a check fails |

Limit: a hap file whose methylation column contains only 0 and 1 cannot be told apart from a 0–1 fraction file and is read as 0–100.

---

## Options

| Option | Default | Description |
|---|---|---|
| `-i, --input` | — | Pre-calculated methylation difference file (tab-separated, header line required). Columns found by name: chrom; start or startp; end or endp; meth or meth_diff (hap1 − hap2, −1..1); optional cov1 and cov2 (both or neither), required when `--min_cov` > 1 |
| `--hap1` | — | Haplotype 1 CpG methylation BED file (pb-CpG-tools 9-column format; column 6 cov, column 9 0–100) |
| `--hap2` | — | Haplotype 2 CpG methylation BED file (pb-CpG-tools 9-column format; column 6 cov, column 9 0–100) |
| `-s, --sample` | inferred from the input file name | Sample name (used in the output file name and header) |
| `--min_cov` | `4` | Minimum coverage per haplotype: CpGs with coverage < min_cov in either haplotype are removed |
| `-c, --cutoff` | `0.9` | Per-CpG methylation difference cutoff: a CpG with \|meth_diff\| ≥ cutoff is observed as hap1-higher or hap2-higher |
| `-l, --length` | `10` | Minimum number of CpGs in a detected DMR |
| `--pe` | `0.6` | HMM emission probability that an observed CpG state reflects the hidden state. Higher values make decoding follow single-CpG observations more closely; in our parameter grid, higher values generally increased the number of calls |
| `--max-gap` | `5000` | Split a DMR where two consecutive input CpGs are more than this many bp apart; pieces with fewer than `--length` CpGs are dropped. `0` = no split (v1.0.x behavior) |
| `--pt` | `0.95` | HMM transition probability for staying in the same state. Higher → longer, more contiguous DMRs |
| `-o, --output` | auto-generated | Output BED file path (default: `<sample>.himprint.c<cutoff>_l<length>_pe<pe>_pt<pt>.bed`) |
| `-t, --threads` | `16` | Number of parallel worker processes (Dask) for chromosome-level HMM |

Either `-i` or both `--hap1` and `--hap2` must be given. `himprint --help` prints the same descriptions.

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

- **Parental origin.** HImprint does not assign parental origin. Haplotype 1 and haplotype 2 are the labels of the phasing input; assigning them to the maternal or paternal chromosome needs other information (for example, parental genotypes).
- **chrX.** In female samples, calls on chromosome X can reflect X-chromosome inactivation.
- **Processes and memory (`-t`).** `-t` is the number of worker processes, and peak memory increases with it. For one CEPH 1463 sample (NA12877, PacBio HiFi, full depth; HImprint v1.1.0 with `-c 0.9 -l 10 --pe 0.6 --pt 0.95 --max-gap 5000`, which gives the same calls as v1.1.3 defaults for this input; median of 3 runs), wall time was 2,814 / 785 / 506 / 416 / 386 s and peak memory 8.5 / 21.7 / 37.5 / 66.5 / 91.5 GiB with 1 / 4 / 8 / 16 / 30 processes.
- **Depth.** HImprint was evaluated on PacBio HiFi data of 11 individuals from the CEPH 1463 pedigree with reported mean depth of 31–109×.
- **Coverage (`--min_cov`).** pb-CpG-tools 3.0.0 haplotype BED files contain only CpGs with coverage ≥ 4 (`##min-coverage=4` header), so for these inputs `--min_cov` 1 and 4 give the same calls. Use `--min_cov 1` to reproduce the default of v1.1.1 and earlier. When sequencing depth permits, `--min_cov` can be set higher than the default.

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
