#!/usr/bin/env python3
"""bedMethyl (modkit pileup, or ONT modbam2bed) -> pb-CpG-tools style 9-column BED.

Output columns (tab, header line like pb-CpG-tools):
  chrom begin end mod_score type cov est_mod_count est_unmod_count discretized_mod_score
HImprint --hap1/--hap2 reads columns 0,1,5(cov),8(discretized_mod_score, 0-100), so the
coverage filter (--min_cov) applies; MethBat --input-prefix reads the same layout.

Input layouts (fixed by the column count of the first data line; every line must match and is checked,
otherwise the program stops without writing output; columns are taken from the bedMethyl spec):
  modkit (18 cols):   1 chrom 2 start 3 end 4 mod_code 5 score 6 strand 7-8 thick 9 color
                      10 Nvalid_cov 11 percent_modified 12 Nmod 13 Ncanonical 14 Nother_mod ...
                      -> cov = Nvalid_cov, fraction = Nmod/Nvalid (other mods such as 5hmC count as
                         not-5mC; use modkit --combine-mods upstream for 5mC+5hmC)
  modbam2bed (14 cols): ... 10 coverage 11 freq 12 Ncanonical 13 Nmod 14 Nfiltered
Rows with mod code other than --mod-code (default m) are ignored (e.g. 5hmC 'h').
Unstranded/combined input is passed through; '+'/'-' rows are merged onto the CpG C position
(a '-' row at p is the CpG starting at p-1) unless --no-combine-strands.
"""
import argparse
import gzip
import sys


FORMATS = {18: "modkit", 14: "modbam2bed"}
MAX_SHOWN = 5


def fail(msg):
    print(f"Error: {msg}", file=sys.stderr)
    sys.exit(1)


def _int(s):
    try:
        return int(s)
    except ValueError:
        return None


def _num(s):
    try:
        return float(s)
    except ValueError:
        return None


def line_problem(f, fmt):
    """Reason the split line f is not a valid row of format fmt, or None."""
    s, e = _int(f[1]), _int(f[2])
    if s is None or e is None or s < 0:
        return "columns 2-3 (start, end) must be integers >= 0"
    if e <= s:
        return "column 3 (end) must be > column 2 (start)"
    if f[5] not in ("+", "-", "."):
        return f"column 6 (strand) is {f[5]!r}, expected +, - or ."
    if fmt == "modkit":
        counts = [_int(x) for x in [f[9]] + f[11:18]]
        if any(c is None or c < 0 for c in counts):
            return "columns 10 and 12-18 (Nvalid_cov, Nmod, ...) must be integers >= 0"
        pct = _num(f[10])
        if pct is None or not 0 <= pct <= 100:
            return "column 11 (percent_modified) must be a number in [0, 100]"
        if counts[1] > counts[0]:
            return "column 12 (Nmod) > column 10 (Nvalid_cov)"
    else:
        counts = [_int(x) for x in (f[9], f[11], f[12], f[13])]
        if any(c is None or c < 0 for c in counts):
            return "columns 10, 12-14 (coverage, Ncanonical, Nmod, Nfiltered) must be integers >= 0"
        if f[10].lower() != "nan":
            freq = _num(f[10])
            if freq is None or not 0 <= freq <= 100:
                return "column 11 (freq) must be a number in [0, 100] or nan"
        if counts[1] + counts[2] > counts[0]:
            return "column 12 (Ncanonical) + column 13 (Nmod) > column 10 (coverage)"
    return None


def rows(path, mod_code):
    """Format (modkit 18 / modbam2bed 14 columns) is fixed by the first data line; every line is checked, and
    the program stops after reading the whole file (before main writes any output), showing the first MAX_SHOWN
    problems, on an unsupported layout, or when no
    line carries mod_code."""
    op = gzip.open if path.endswith(".gz") else open
    fmt, ncol, errors, n_err, n_data, n_code = None, None, [], 0, 0, 0
    with op(path, "rt") as fh:
        for ln, line in enumerate(fh, 1):
            if line.startswith(("#", "track")) or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 14:
                f = line.split()
            n_data += 1
            if fmt is None:
                ncol = len(f)
                if ncol not in FORMATS:
                    fail(f"{path}: line {ln} has {ncol} columns; supported bedMethyl layouts are modkit pileup "
                         f"(18 columns) and modbam2bed (14 columns).")
                fmt = FORMATS[ncol]
            why = (f"{len(f)} columns, expected {ncol} ({fmt})" if len(f) != ncol else line_problem(f, fmt))
            if why:
                n_err += 1
                if len(errors) < MAX_SHOWN:
                    errors.append(f"  line {ln}: {why}")
                continue
            code = f[3]
            if code not in (mod_code, "5mC" if mod_code == "m" else mod_code):
                continue
            n_code += 1
            chrom, start, strand = f[0], int(f[1]), f[5]
            if fmt == "modkit":   # cov = Nvalid_cov (includes other mods, e.g. 5hmC), mod = Nmod
                nvalid, nmod = int(f[9]), int(f[11])
                ncan = nvalid - nmod
            else:                 # modbam2bed: Ncanonical, Nmod
                ncan, nmod = int(f[11]), int(f[12])
            yield chrom, start, strand, nmod, ncan
    if n_data == 0:
        fail(f"{path}: no data lines.")
    if n_err:
        print(f"Error: {path} ({fmt}): {n_err:,} invalid line(s); first {len(errors)}:", file=sys.stderr)
        print("\n".join(errors), file=sys.stderr)
        sys.exit(1)
    if n_code == 0:
        fail(f"{path} ({fmt}): {n_data:,} data lines but none with mod code {mod_code!r} (column 4).")
    print(f"input format: {fmt} ({ncol} columns), {n_code:,} lines with mod code {mod_code!r}", file=sys.stderr)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("bedmethyl")
    ap.add_argument("-o", "--output", required=True, help="output .bed (bgzip/tabix afterwards)")
    ap.add_argument("--type", default="hap1", help="value for the 'type' column (hap1/hap2/Total)")
    ap.add_argument("--mod-code", default="m")
    ap.add_argument("--no-combine-strands", action="store_true")
    a = ap.parse_args()

    acc = {}
    order = []
    for chrom, start, strand, nmod, ncan in rows(a.bedmethyl, a.mod_code):
        pos = start - 1 if (strand == "-" and not a.no_combine_strands) else start
        k = (chrom, pos)
        if k not in acc:
            acc[k] = [0, 0]
            order.append(k)
        acc[k][0] += nmod
        acc[k][1] += ncan
    order.sort(key=lambda k: (k[0], k[1]))
    with open(a.output, "w") as out:
        out.write(f"##source=modkit_to_hapbed.py input={a.bedmethyl} mod_code={a.mod_code} "
                  f"combine_strands={not a.no_combine_strands}\n")
        out.write("#chrom\tbegin\tend\tmod_score\ttype\tcov\test_mod_count\test_unmod_count\tdiscretized_mod_score\n")
        for chrom, pos in order:
            nmod, ncan = acc[(chrom, pos)]
            cov = nmod + ncan
            if cov == 0:
                continue
            pct = round(100.0 * nmod / cov, 1)
            out.write(f"{chrom}\t{pos}\t{pos + 1}\t{pct}\t{a.type}\t{cov}\t{nmod}\t{ncan}\t{pct}\n")
    print(f"wrote {len(order):,} CpGs -> {a.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
