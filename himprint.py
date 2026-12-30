import sys
import os
import gzip
import time
import argparse
import dask
import dask.multiprocessing
import numpy as np
import pandas as pd
from pomegranate.distributions import Categorical
from pomegranate.hmm import DenseHMM
from itertools import groupby
from datetime import datetime

dask.config.set(scheduler='processes')

VERSION = "1.1.3"

def get_args():
    parser = argparse.ArgumentParser(
        description="HImprint v{}: HMM-based Imprinted DMR Detection from Long-read data".format(VERSION),
        formatter_class=argparse.RawTextHelpFormatter,
        epilog="""
Examples:
  # From haplotype BED files:
  python himprint.py --hap1 sample.hap1.bed --hap2 sample.hap2.bed -o output.bed

  # From pre-calculated methylation difference file:
  python himprint.py -i sample.meth_diff.tsv -o output.bed

  # With custom parameters:
  python himprint.py --hap1 sample.hap1.bed --hap2 sample.hap2.bed \\
      -c 0.9 -l 10 --pe 0.6 --pt 0.95 -o output.bed
        """
    )

    input_group = parser.add_argument_group("Input options")
    input_group.add_argument(
        "-i", "--input",
        help="Pre-calculated methylation difference file (tab-separated, header line required).\n"
             "  Columns found by name: chrom; start or startp; end or endp; meth or meth_diff (hap1 - hap2, -1..1);\n"
             "  optional cov1 and cov2 (both or neither) — required when --min_cov > 1"
    )
    input_group.add_argument(
        "--hap1",
        help="Haplotype 1 CpG methylation BED file (pb-CpG-tools 9-column format; column 6 cov, column 9 0-100)"
    )
    input_group.add_argument(
        "--hap2",
        help="Haplotype 2 CpG methylation BED file (pb-CpG-tools 9-column format; column 6 cov, column 9 0-100)"
    )
    input_group.add_argument(
        "-s", "--sample",
        help="Sample name (used in output filename and header; default: inferred from input filename)"
    )

    filter_group = parser.add_argument_group("Filtering options")
    filter_group.add_argument(
        "--min_cov", type=int, default=4,
        help="Minimum coverage per haplotype: CpGs with coverage < min_cov\n"
             "  in either haplotype are removed (default: 4)"
    )
    filter_group.add_argument(
        "-c", "--cutoff", type=float, default=0.9,
        help="Per-CpG methylation difference cutoff: a CpG with |meth_diff| >= cutoff is observed as hap1-higher or hap2-higher\n"
             "  (default: 0.9)"
    )

    hmm_group = parser.add_argument_group("HMM parameters")
    hmm_group.add_argument(
        "-l", "--length", type=int, default=10,
        help="Minimum number of CpGs in a detected DMR (default: 10)"
    )
    hmm_group.add_argument(
        "--pe", type=float, default=0.6,
        help="HMM emission probability that an observed CpG state reflects the hidden state\n"
             "  Higher → decoding follows single-CpG observations more closely; in our parameter grid\n"
             "  higher values generally increased the number of calls (default: 0.6)"
    )
    hmm_group.add_argument(
        "--max-gap", dest="max_gap", type=int, default=5000,
        help="Split a DMR where two consecutive input CpGs are more than this many bp apart;\n"
             "  pieces with fewer than --length CpGs are dropped. 0 = no split (v1.0.x behavior) (default: 5000)"
    )
    hmm_group.add_argument(
        "--pt", type=float, default=0.95,
        help="HMM transition probability for staying in the same state\n"
             "  Higher → longer, more contiguous DMRs (default: 0.95)"
    )

    output_group = parser.add_argument_group("Output options")
    output_group.add_argument(
        "-o", "--output",
        help="Output BED file path (default: auto-generated from sample name and parameters)"
    )
    output_group.add_argument(
        "-t", "--threads", type=int, default=16,
        help="Number of parallel worker processes (Dask) for chromosome-level HMM (default: 16)"
    )

    args = parser.parse_args()

    if not args.input and (not args.hap1 or not args.hap2):
        parser.error("You must provide either -i/--input OR both --hap1 and --hap2.")
    if args.max_gap < 0:
        parser.error("--max-gap must be >= 0.")

    return args


MAX_SHOWN = 5
HAP_NCOL = 9
HAP_NAMES = {0: ('chrom',), 1: ('begin', 'start'), 2: ('end',), 5: ('cov',), 8: ('discretized_mod_score',)}
DIFF_ROLES = [('chrom', ('chrom',)), ('startp', ('start', 'startp')), ('endp', ('end', 'endp')),
              ('meth', ('meth', 'meth_diff'))]


def fail(msg):
    print(f"  Error: {msg}", file=sys.stderr)
    sys.exit(1)


def warn(msg):
    print(f"  Warning: {msg}", file=sys.stderr)


def open_text(path):
    return gzip.open(path, 'rt') if path.endswith('.gz') else open(path)


def is_int(s):
    try:
        int(s)
        return True
    except ValueError:
        return False


def first_lines(path, skip_prefix):
    """(index, fields) of the first line that is not blank and does not start with skip_prefix, plus the
    last '#chrom' line seen before it (fields, '#' removed) or None."""
    hash_header = None
    with open_text(path) as fh:
        for i, line in enumerate(fh):
            s = line.rstrip('\n').rstrip('\r')
            if not s.strip():
                continue
            if s.startswith('#chrom'):
                hash_header = s[1:].split('\t')
            if s.startswith(skip_prefix):
                continue
            return i, s.split('\t'), hash_header
    return None, None, hash_header


def data_line_numbers(path, row_idx, skip_lines):
    """1-based file line numbers of data rows row_idx (0-based, as read by pandas with comment='#')."""
    want, out, n = set(row_idx), {}, -1
    with open_text(path) as fh:
        for i, line in enumerate(fh, 1):
            if i - 1 in skip_lines or not line.strip() or line.startswith('#'):
                continue
            n += 1
            if n in want:
                out[n] = i
                if len(out) == len(want):
                    break
    return [out.get(r, '?') for r in row_idx]


def report_rows(path, df, bad, what, skip_lines, cols):
    idx = list(np.flatnonzero(bad.to_numpy()))
    if not idx:
        return False
    lines = data_line_numbers(path, idx[:MAX_SHOWN], skip_lines)
    print(f"  Error: {path}: {len(idx):,} row(s) with {what}; first {min(len(idx), MAX_SHOWN)}:", file=sys.stderr)
    for r, ln in zip(idx[:MAX_SHOWN], lines):
        vals = ", ".join(f"{c}={df[c].iloc[r]}" for c in cols)
        print(f"    line {ln}: {vals}", file=sys.stderr)
    return True


def check_int(path, df, col, label, skip_lines, min_value=None):
    """Column must hold integers (>= min_value). Returns True if errors were reported; converts to int64."""
    x = pd.to_numeric(df[col], errors='coerce')
    bad = x.isna() | (x != np.floor(x))
    if min_value is not None:
        bad |= x < min_value
    err = report_rows(path, df, bad, f"{label} not an integer" + (f" >= {min_value}" if min_value is not None else ""),
                      skip_lines, [col])
    if not err and not pd.api.types.is_integer_dtype(df[col]):
        df[col] = x.astype('int64')
    return err


def check_range(path, df, col, label, lo, hi, skip_lines):
    x = pd.to_numeric(df[col], errors='coerce')
    bad = x.isna() | (x < lo) | (x > hi)
    err = report_rows(path, df, bad, f"{label} not a number in [{lo}, {hi}]", skip_lines, [col])
    if not err and not pd.api.types.is_float_dtype(df[col]):
        df[col] = x
    return err


def read_hap_bed(path, hap):
    """One pb-CpG-tools haplotype BED, all rows checked. Returns columns chrom, startp, cov<hap>, meth<hap>."""
    if not os.path.isfile(path):
        fail(f"--hap{hap} {path}: file not found.")
    line_idx, fields, hash_header = first_lines(path, '#')
    if fields is None:
        fail(f"--hap{hap} {path}: no data rows.")
    skip_lines = set()
    header = hash_header
    if len(fields) < 3 or not (is_int(fields[1]) and is_int(fields[2])):
        header = fields
        skip_lines = {line_idx}
    if header is not None:
        if len(header) != HAP_NCOL:
            fail(f"--hap{hap} {path}: header has {len(header)} columns [{', '.join(header)}], expected {HAP_NCOL} "
                 f"(pb-CpG-tools: chrom begin end mod_score type cov est_mod_count est_unmod_count "
                 f"discretized_mod_score).")
        for pos, names in HAP_NAMES.items():
            got = header[pos] if pos < len(header) else '(missing)'
            if got not in names:
                fail(f"--hap{hap} {path}: header column {pos + 1} is '{got}', expected '{'/'.join(names)}' "
                     f"(pb-CpG-tools columns: chrom begin end mod_score type cov est_mod_count est_unmod_count "
                     f"discretized_mod_score).")
        if skip_lines:
            line_idx, fields, _ = first_lines_after(path, line_idx)
            if fields is None:
                fail(f"--hap{hap} {path}: header only, no data rows.")
    if len(fields) != HAP_NCOL:
        hint = ""
        if len(fields) in (14, 18):
            hint = " It looks like a bedMethyl file (modbam2bed 14 / modkit 18 columns): convert it with tools/modkit_to_hapbed.py."
        elif len(fields) == 6:
            hint = " A 6-column file (e.g. chrom start end coverage num_mod meth_frequency) must be converted to the 9-column layout."
        fail(f"--hap{hap} {path}: first data row (line {line_idx + 1}) has {len(fields)} columns, expected {HAP_NCOL} "
             f"(pb-CpG-tools).{hint}")
    try:
        h = pd.read_csv(
            path, sep='\t', comment='#', header=None, skiprows=sorted(skip_lines) or None,
            usecols=[0, 1, 2, 5, 8], names=['chrom', 'startp', 'endp_', f'cov{hap}', f'meth{hap}']
        )
    except Exception as e:
        fail(f"--hap{hap} {path}: cannot be read as a {HAP_NCOL}-column tab-separated file ({e}).")
    if len(h) == 0:
        fail(f"--hap{hap} {path}: no data rows.")
    cols = ['chrom', 'startp', 'endp_', f'cov{hap}', f'meth{hap}']
    err = report_rows(path, h, h[cols].isna().any(axis=1), f"fewer than {HAP_NCOL} columns or an empty/NA value",
                      skip_lines, cols)
    if err:
        sys.exit(1)
    err |= check_int(path, h, 'startp', 'column 2 (begin)', skip_lines, 0)
    err |= check_int(path, h, 'endp_', 'column 3 (end)', skip_lines)
    err |= check_int(path, h, f'cov{hap}', 'column 6 (cov)', skip_lines, 0)
    err |= check_range(path, h, f'meth{hap}', 'column 9 (discretized_mod_score, percent)', 0, 100, skip_lines)
    if not err:
        err |= report_rows(path, h, h['endp_'] <= h['startp'], "end <= begin", skip_lines, ['startp', 'endp_'])
    if err:
        sys.exit(1)
    m = h[f'meth{hap}']
    if m.max() <= 1 and (m != np.floor(m)).any():
        fail(f"--hap{hap} {path}: all column 9 values are <= 1 with fractional values; expected percent 0-100, "
             f"not fraction 0-1 (multiply by 100).")
    return h[['chrom', 'startp', f'cov{hap}', f'meth{hap}']]


def first_lines_after(path, after_idx):
    """(index, fields) of the first non-blank, non-'#' line after line after_idx."""
    with open_text(path) as fh:
        for i, line in enumerate(fh):
            if i <= after_idx:
                continue
            s = line.rstrip('\n').rstrip('\r')
            if not s.strip() or s.startswith('#'):
                continue
            return i, s.split('\t'), None
    return None, None, None


def warn_lost_chroms(before, after):
    lost = [c for c in before if c not in set(after)]
    if lost:
        shown = ", ".join(map(str, lost[:10])) + (" ..." if len(lost) > 10 else "")
        warn(f"{len(lost)} chromosome(s) have no CpG left after merging/filtering: {shown}")


def calculate_methylation_diff(hap1_path, hap2_path, min_cov=4):
    print("[1/4] Reading haplotype BED files...")

    h1 = read_hap_bed(hap1_path, 1)
    h2 = read_hap_bed(hap2_path, 2)

    merged = pd.merge(h1, h2, on=['chrom', 'startp'])
    initial_len = len(merged)

    merged = merged[(merged['cov1'] >= min_cov) & (merged['cov2'] >= min_cov)]
    filtered_len = len(merged)
    print(f"  Removed {initial_len - filtered_len:,} low-coverage CpGs → {filtered_len:,} retained")
    warn_lost_chroms(list(dict.fromkeys(list(h1['chrom'].unique()) + list(h2['chrom'].unique()))),
                     merged['chrom'].unique())
    if filtered_len == 0:
        fail(f"no CpG left: {initial_len:,} CpGs shared by both haplotype files, 0 with coverage >= {min_cov} "
             f"in both.")

    merged['meth'] = (merged['meth1'] - merged['meth2']) / 100
    merged['endp'] = merged['startp'] + 1

    result_df = merged[['chrom', 'startp', 'endp', 'meth']].sort_values(['chrom', 'startp'])
    return result_df


def read_diff_input(path, min_cov=4):
    """Mode B (-i). Header line required; chrom/start/end/meth_diff and optional cov1/cov2 are found by name
    (see --help). If cov1 and cov2 are present, CpGs with cov1 < min_cov or cov2 < min_cov are removed (same rule
    as Mode A). Without them, --min_cov > 1 is an error."""
    print(f"[1/4] Reading input file: {path}")
    if not os.path.isfile(path):
        fail(f"-i {path}: file not found.")
    line_idx, header, hash_header = first_lines(path, '#')
    if header is None and hash_header is None:
        fail(f"-i {path}: empty file (no header, no data rows).")
    if hash_header is not None:          # '#chrom ...' header line (skipped by comment='#' when reading)
        header, skiprows = hash_header, None
    else:                                # first non-'#' line must be the header
        if len(header) >= 3 and is_int(header[1]) and is_int(header[2]):
            fail(f"-i {path}: line {line_idx + 1} is a data row, but -i needs a header line naming the columns "
                 f"(chrom, start|startp, end|endp, meth|meth_diff[, cov1, cov2]).")
        skiprows = [line_idx]
    found, problems = {}, []
    for role, names in DIFF_ROLES:
        hits = [c for c in header if c in names]
        if len(hits) != 1:
            problems.append(f"{'/'.join(names)} ({'missing' if not hits else 'more than one: ' + ', '.join(hits)})")
        else:
            found[role] = hits[0]
    if len(set(header)) != len(header):
        problems.append("duplicate column names")
    has_cov = 'cov1' in header and 'cov2' in header
    if ('cov1' in header) != ('cov2' in header):
        problems.append("cov1 and cov2 must both be present or both absent")
    if problems:
        fail(f"-i {path}: header columns [{', '.join(header)}] — " + "; ".join(problems) + ".")
    skip_lines = set(skiprows or [])
    try:
        df = pd.read_csv(path, sep="\t", header=None, comment='#', skiprows=skiprows)
    except pd.errors.EmptyDataError:
        df = pd.DataFrame(columns=range(len(header)))
    except Exception as e:
        fail(f"-i {path}: cannot be read as a tab-separated file ({e}).")
    if len(df) == 0:
        fail(f"-i {path}: header only, no data rows.")
    if df.shape[1] != len(header):
        fail(f"-i {path}: data rows have {df.shape[1]} columns but the header has {len(header)}.")
    df.columns = header
    used = [found[r] for r, _ in DIFF_ROLES] + (['cov1', 'cov2'] if has_cov else [])
    err = report_rows(path, df, df[used].isna().any(axis=1), "a missing column or an empty/NA value", skip_lines, used)
    if err:
        sys.exit(1)
    err |= check_int(path, df, found['startp'], f"column '{found['startp']}'", skip_lines, 0)
    err |= check_int(path, df, found['endp'], f"column '{found['endp']}'", skip_lines)
    err |= check_range(path, df, found['meth'], f"column '{found['meth']}' (hap1 - hap2 difference)", -1, 1,
                       skip_lines)
    if has_cov:
        err |= check_int(path, df, 'cov1', "column 'cov1'", skip_lines, 0)
        err |= check_int(path, df, 'cov2', "column 'cov2'", skip_lines, 0)
    if not err:
        err |= report_rows(path, df, df[found['endp']] <= df[found['startp']], "end <= start", skip_lines,
                           [found['startp'], found['endp']])
    if err:
        sys.exit(1)
    order = [found[r] for r, _ in DIFF_ROLES]
    df = df[order + [c for c in header if c not in order]]
    df = df.rename(columns={found[r]: r for r, _ in DIFF_ROLES})
    chroms_before = list(df['chrom'].unique())
    if has_cov:
        initial_len = len(df)
        df = df[(df['cov1'] >= min_cov) & (df['cov2'] >= min_cov)]
        print(f"  Removed {initial_len - len(df):,} low-coverage CpGs → {len(df):,} retained")
    elif min_cov > 1:
        fail(f"--min_cov {min_cov} requested but {path} has no cov1/cov2 columns; "
             "add them or use --min_cov 1.")
    else:
        print("  No cov1/cov2 columns: coverage filter not applied (--min_cov 1).")
    warn_lost_chroms(chroms_before, df['chrom'].unique())
    if len(df) == 0:
        fail(f"-i {path}: no CpG left after the coverage filter (--min_cov {min_cov}).")
    return df


def split_by_gap(positions, s_idx, e_idx, max_gap, min_len):
    """[(s, e)] index pieces of positions[s_idx..e_idx] cut where consecutive positions differ by > max_gap,
    keeping pieces with >= min_len CpGs. max_gap 0 = no split."""
    if max_gap <= 0:
        return [(s_idx, e_idx)]
    seg = positions[s_idx:e_idx + 1]
    br = np.where(np.diff(seg) > max_gap)[0]
    starts = np.r_[0, br + 1]
    ends = np.r_[br, len(seg) - 1]
    return [(s_idx + int(a), s_idx + int(b)) for a, b in zip(starts, ends) if b - a + 1 >= min_len]


def imprinted(diff, cutoff):
    if diff >= cutoff:
        return 1
    elif diff <= -cutoff:
        return 2
    else:
        return 0


def rle(in_seq, min_len):
    out_dict = {'char': [], 'startp': [], 'endp': []}
    n = 0
    for char, group in groupby(in_seq):
        char_list = list(group)
        count = len(char_list)
        start_p, end_p = n, n + count - 1
        if char != '0' and count >= min_len:
            out_dict['char'].append(char)
            out_dict['startp'].append(start_p)
            out_dict['endp'].append(end_p)
        n += count
    return pd.DataFrame(out_dict)


def run_hmm(seq_in, pe1, pt1):
    pe2 = (1 - pe1) / 2
    pt2 = (1 - pt1) / 2

    d1 = Categorical([[pe1, pe2, pe2]])
    d2 = Categorical([[pe2, pe1, pe2]])
    d3 = Categorical([[pe2, pe2, pe1]])

    model = DenseHMM()
    model.add_distributions([d1, d2, d3])

    model.add_edge(model.start, d1, 1/3)
    model.add_edge(model.start, d2, 1/3)
    model.add_edge(model.start, d3, 1/3)

    model.add_edge(d1, d1, pt1)
    model.add_edge(d1, d2, pt2)
    model.add_edge(d1, d3, pt2)

    model.add_edge(d2, d1, pt2)
    model.add_edge(d2, d2, pt1)
    model.add_edge(d2, d3, pt2)

    model.add_edge(d3, d1, pt2)
    model.add_edge(d3, d2, pt2)
    model.add_edge(d3, d3, pt1)

    X = np.array([[[['0', '1', '2'].index(char)] for char in seq_in]])
    y_hat = model.predict(X)
    return "".join([str(y.item()) for y in y_hat[0]])


@dask.delayed()
def run_hmm_chrom(df, chrom, params):
    output_list = []

    df_data = df[df['chrom'] == chrom].copy()
    df_data = df_data.sort_values('startp').reset_index(drop=True)

    imp_list = list(map(str, df_data['imprint'].tolist()))
    pred = run_hmm(imp_list, params['pe'], params['pt'])
    df_pred = rle(pred, params['length'])

    positions = df_data['startp'].to_numpy()
    pieces = []
    for _, row in df_pred.iterrows():
        for s_idx, e_idx in split_by_gap(positions, int(row['startp']), int(row['endp']),
                                         params.get('max_gap', 0), params['length']):
            pieces.append((s_idx, e_idx, row['char']))

    for s_idx, e_idx, char in pieces:
        if s_idx < len(df_data) and e_idx < len(df_data):
            genome_s = int(df_data['startp'].iloc[s_idx])
            genome_e = int(df_data['startp'].iloc[e_idx]) + 1

            dmr_slice = df_data.iloc[s_idx:e_idx + 1]
            n_cpg = len(dmr_slice)
            dmr_length = genome_e - genome_s

            state_int = int(char)
            state_str = "hap1_methylated" if state_int == 1 else "hap2_methylated"

            output_list.append([
                chrom, genome_s, genome_e,
                state_str, n_cpg, dmr_length
            ])

    return output_list


def build_output_path(args):
    if args.output:
        return args.output

    if args.sample:
        sample = args.sample
    elif args.input:
        sample = os.path.basename(args.input).split(".")[0]
    else:
        sample = os.path.basename(args.hap1).split(".")[0]

    fname = (
        f"{sample}"
        f".himprint"
        f".c{args.cutoff}"
        f"_l{args.length}"
        f"_pe{args.pe}"
        f"_pt{args.pt}"
        f".bed"
    )
    return fname


def write_output(out_file, results, args, elapsed, total_input_cpgs):
    now = datetime.now().strftime("%Y-%m-%d %H:%M:%S")

    sample_name = args.sample or (
        os.path.basename(args.input).split(".")[0] if args.input
        else os.path.basename(args.hap1).split(".")[0]
    )

    header_lines = [
        f"##HImprint v{VERSION}",
        f"##Date: {now}",
        f"##Sample: {sample_name}",
        f"##Parameters: cutoff={args.cutoff}, min_length={args.length}, "
        f"pe={args.pe}, pt={args.pt}, min_cov={args.min_cov}, max_gap={args.max_gap}",
        f"##Input CpGs: {total_input_cpgs:,}",
        f"##Runtime: {elapsed:.2f}s",
        "#chrom\tstart\tend\tstate\tn_cpg\tdmr_length",
    ]

    count = 0
    with open(out_file, 'w') as f:
        for line in header_lines:
            f.write(line + "\n")
        for chrom_result in results[0]:
            if chrom_result:
                for row in chrom_result:
                    f.write("\t".join(str(v) for v in row) + "\n")
                    count += 1

    return count


def main():
    args = get_args()
    start_time = time.time()

    print(f"HImprint v{VERSION}")
    print("=" * 50)

    if args.input:
        df = read_diff_input(args.input, min_cov=args.min_cov)
    else:
        df = calculate_methylation_diff(
            args.hap1, args.hap2,
            min_cov=args.min_cov
        )

    if len(df.columns) >= 4:
        df.columns = ['chrom', 'startp', 'endp', 'meth'] + list(df.columns[4:])

    total_input_cpgs = len(df)

    print(f"[2/4] Classifying CpGs (cutoff={args.cutoff})...")
    df['imprint'] = df['meth'].apply(lambda x: imprinted(x, args.cutoff))
    n_imp = (df['imprint'] != 0).sum()
    print(f"  CpGs with |meth_diff| >= cutoff: {n_imp:,} / {total_input_cpgs:,} ({100*n_imp/total_input_cpgs:.1f}%)")

    chroms = list(df['chrom'].unique())
    print(f"[3/4] Running HMM on {len(chroms)} chromosomes ({args.threads} worker processes)...")

    params = {
        'cutoff': args.cutoff,
        'length': args.length,
        'pe': args.pe,
        'pt': args.pt,
        'max_gap': args.max_gap,
    }

    futures = [run_hmm_chrom(df, chrom, params) for chrom in chroms]
    results = dask.compute(futures, num_workers=args.threads, chunksize=1)

    out_file = build_output_path(args)

    end_time = time.time()
    elapsed = end_time - start_time

    print(f"[4/4] Writing output: {out_file}")
    count = write_output(out_file, results, args, elapsed, total_input_cpgs)

    print("=" * 50)
    print(f"Done. {count} DMRs detected → {out_file}")
    print(f"Runtime: {elapsed:.2f}s")


if __name__ == '__main__':
    main()
