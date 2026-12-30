# Changelog

## v1.1.3 (2026-12-29)
Wording, documentation and example only. No change to input reading, filtering, the HMM or call generation; calls are identical to v1.1.2.
- Help text: `-c` now reads "Per-CpG methylation difference cutoff: a CpG with |meth_diff| >= cutoff is observed as hap1-higher or hap2-higher"; `--min_cov` reads "Minimum coverage per haplotype: CpGs with coverage < min_cov in either haplotype are removed"; `--max-gap` "behaviour" → "behavior".
- Screen output: "Imprinted CpGs" → "CpGs with |meth_diff| >= cutoff"; "(N threads)" → "(N worker processes)". Output files are unchanged (same columns, same `state` values).
- Version 1.1.2 → 1.1.3 (`VERSION` in himprint.py, pyproject.toml).
- `test/expected_output.bed` regenerated with v1.1.3 defaults (header `##HImprint v1.1.3`, `min_cov=4, max_gap=5000`); the two calls are the same as in the v1.0.0 file.
- README rewritten (input routes, output columns, notes on interpretation, runtime and memory); CITATION.cff added.
- License stated as PolyForm Noncommercial 1.0.0 (LICENSE file as in the GitHub repository) in README, pyproject.toml and CITATION.cff.
- README: ONT route names Dorado as an example source of MM/ML tags; `--min_cov` note on raising the value when sequencing depth permits.
- environment.yml: Python pinned to 3.10 (`python=3.10`).
- Minimum Python 3.9 → 3.10 (`requires-python = ">=3.10"` in pyproject.toml; README): the pinned numpy 2.2.6 and dask 2026.1.2 require Python ≥ 3.10 (PyPI metadata).

Summary of behavior changes since v1.0.1 (details in the entries below):
- `--max-gap` (default 5,000 bp; v1.1.0).
- `--min_cov` default 1 → 4 (v1.1.2).
- `-i`: `--min_cov` is applied when `cov1`/`cov2` columns are present; without them, `--min_cov` > 1 (including the default 4) stops with exit code 1 and an error message; with `--min_cov 1` the file is used without a coverage filter (v1.1.0; default 4 from v1.1.2).
- `tools/modkit_to_hapbed.py`: modkit 0.5.0 pileup (18 columns) and ONT modbam2bed (14 columns) → pb-CpG-tools-style haplotype BED (v1.1.0; tests v1.1.1; input checks v1.1.2).
- Input checks: hap BEDs and converter inputs are identified by their number of columns and header; `-i` columns are found by header names; a file that does not match stops the run with exit code 1 (v1.1.2).
- Help corrections: `--pe` and `-t` (v1.1.1); `-c` and `--min_cov` (v1.1.3).

## v1.1.2 (2026-12-08)
Input checks and a new `--min_cov` default. No change to the HMM or call generation (`split_by_gap`, `imprinted`, `rle`, `run_hmm`, `run_hmm_chrom`, `main`, `write_output`, `build_output_path` unchanged). Code is based on v1.1.0; the v1.1.1 help, README and converter changes are carried over.
- Input checks (`--hap1`/`--hap2`, `-i`, `tools/modkit_to_hapbed.py`): the whole file is checked; a file that does not meet the documented format stops the run with exit code 1 and names the file, line and column. Previously, (1) a headerless `-i` file lost its first CpG, (2) a 6-column file given to `-i` had its coverage column read as the difference, (3) an unsupported converter input gave an empty output with exit code 0, and (4) an empty hap file gave 0 calls with exit code 0. See "Input checks (v1.1.2)" in README.
- `-i`: columns are found by name (`chrom`; `start`/`startp`; `end`/`endp`; `meth`/`meth_diff`; optional `cov1`, `cov2`) instead of position; a header line is required.
- `--min_cov` default 1 → 4 ("minimum coverage per haplotype"). For pb-CpG-tools 3.0.0 input (`##min-coverage=4`), calls are the same as with `--min_cov 1`.
- Converter: input layout fixed by the first data line (18 columns modkit, 14 columns modbam2bed); every line checked; converted records for supported inputs unchanged.
- `--pe` help: higher values make decoding follow single-CpG observations more closely; in the parameter grid, higher `--pe` gave more calls (CEPH 11, c0.9 l10, v1.1.0 `--max-gap 5000`; summed genome-wide calls at pe 0.4 / 0.5 / 0.6 / 0.7 / 0.8: pt 0.90 1,615 / 2,085 / 2,350 / 2,402 / 2,402; pt 0.93 1,223 / 1,871 / 2,267 / 2,426 / 2,470; pt 0.95 967 / 1,656 / 2,124 / 2,364 / 2,455; pt 0.97 700 / 1,317 / 1,919 / 2,276 / 2,436; pt 0.99 410 / 850 / 1,471 / 1,917 / 2,291; non-decreasing in `--pe` at every pt). (The v1.1.1 entry below quotes the same grid without `--max-gap`.)
- `-t/--threads` help: "Number of parallel worker processes (Dask) for chromosome-level HMM" (as in v1.1.1).
- `test/test_input_filter.py`: no row left after the `-i` coverage filter now expects exit code 1 (v1.1.0/v1.1.1 returned an empty table).
- Error message for a bedMethyl file given as hap input names `tools/modkit_to_hapbed.py`; converter output header `##source=modkit_to_hapbed.py` (as v1.1.1).
- Version 1.1.1 → 1.1.2.
- Regression vs v1.1.0 (same inputs and options, c0.9 l10 pe0.6 pt0.95 `--max-gap 5000`; call-file body md5): CEPH-1463 11/11 at `--min_cov 4` and with the new default vs the v1.1.0 default (2,124 calls); St. Louis 3 samples 3/3 at `--min_cov` 1 and 4 (323 calls); ONT HG002/NA12878 2/2 at `--min_cov` 1 (596) and 4 (411); 24 clinical samples 24/24 at `--min_cov 4` (1,005 calls). 37/37 input-check cases as expected. Wall time NA12877 (`-t 2`) 1,233.7 s → 1,247.1 s. Release checks (2026-12-08): NA12877 with this package, same options, identical to the regression run (95 calls); packaged example identical to `test/expected_output.bed` at `--max-gap` 0 and 5000 (`--min_cov 1`); `test_input_filter.py` pass, `test_converter.py` 6/6.

## v1.1.1 (2026-11-17)
No change to detection logic. Only the `##HImprint v…` header line of the output changes.
- `--pe` help and README: emission probability that an observed CpG state reflects the hidden state; higher values make decoding follow single-CpG observations more closely. Previous text ("higher → stricter") did not match the parameter grid (CEPH 11, c0.9 l10: summed genome-wide calls increase with `--pe` at every `--pt` 0.90–0.99, e.g. pt 0.95: 965 / 1,656 / 2,132 / 2,373 / 2,464 at pe 0.4–0.8; non-decreasing in 50/55 sample × pt series; the 5 exceptions are pe 0.7 → 0.8 at pt ≤ 0.93).
- `-t/--threads` help and README: "Number of parallel worker processes (Dask) for chromosome-level HMM". Option name unchanged.
- `test/test_converter.py` (unittest, also runs under pytest) for `tools/modkit_to_hapbed.py`: modkit 18 columns, modbam2bed 14 columns, `--no-combine-strands`; hand-computed inputs/expected outputs in `test/converter_data/`.
- `tools/modkit_to_hapbed.py`: output header line now names the tool as `##source=modkit_to_hapbed.py` (was `r1_modkit_to_hapbed.py`, a leftover of the internal script name); converted records unchanged. The converter test checks the new header.
- Version 1.1.0 → 1.1.1 (`VERSION` in himprint.py, pyproject.toml).
- Regression vs v1.1.0 (CEPH 11, c0.9 l10 pe0.6 pt0.95 mc1 `--max-gap 5000`; packaged example at `--max-gap` 0 and 5000): identical (call counts, coordinate md5, coordinate+state md5 and 6-column body md5; 11/11 samples, 2,124 calls; packaged example 2/2 at both settings). Re-run after the converter header change (2026-11-17): identical again (11/11, 2,124 calls; example 4/4); converter tests 6/6, `test_input_filter.py` pass. Final re-run before tagging (2026-11-17): identical (11/11, 2,124 calls; example 4/4); full `test/` under pytest 6 passed, unittest and `test_input_filter.py` pass.

## v1.1.0 (2026-11-11)
- `--max-gap G` (default 5000; 0 = off): DMR calls are split where consecutive input CpGs are more than G bp apart; pieces with fewer than `--length` CpGs are dropped.
- `-i` (pre-computed differences): `--min_cov` is applied when `cov1`/`cov2` columns are present; without them, `--min_cov` > 1 exits with an error.
- `tools/modkit_to_hapbed.py` (modkit 0.5.0 pileup → pb-CpG-tools-style hap BED) and a supported-input table in README.
- Regression (CEPH 11, c0.9 l10 pe0.6 pt0.95 mc1): `--max-gap 0` identical to v1.0.1 (coords md5 and state, 11/11; 2,132 calls); `--max-gap 5000` 2,124 calls, per-sample call counts, 13-ICR detection sets and coordinates identical to the post-hoc split rule (11/11). Packaged test identical at `--max-gap` 0 and 5000.

## v1.0.1 (2026-11-08)
- `dask.compute(..., chunksize=1)`: output identical (NA12877 c0.9 l10 mc1 coord md5 37ff7f62185a95cceb19522b4c21a4ea), wall 1020.9 → 546.7 s at -t 8 (worker 4 → 8).

## v1.0.0
- Initial release.
