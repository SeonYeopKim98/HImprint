"""v1.1.0 unit test: -i (Mode B) applies --min_cov when cov1/cov2 columns are present; errors when they are absent
and --min_cov > 1; no filter (unchanged rows) when absent and --min_cov 1.
v1.1.2: no row left after the coverage filter is an error (exit 1) instead of an empty table.
Run: python test/test_input_filter.py"""
import os
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import himprint as H  # noqa: E402

d = tempfile.mkdtemp()
with_cov = os.path.join(d, "with_cov.tsv")
no_cov = os.path.join(d, "no_cov.tsv")
with open(with_cov, "w") as f:
    f.write("chrom\tstartp\tendp\tmeth\tcov1\tcov2\n")
    for i, (c1, c2) in enumerate([(1, 1), (2, 9), (5, 5), (9, 3), (12, 7), (4, 5)]):
        f.write(f"chr1\t{100 + 2 * i}\t{101 + 2 * i}\t0.95\t{c1}\t{c2}\n")
with open(no_cov, "w") as f:
    f.write("chrom\tstartp\tendp\tmeth\nchr1\t100\t101\t0.95\nchr1\t102\t103\t-0.95\n")

assert len(H.read_diff_input(with_cov, 1)) == 6
df5 = H.read_diff_input(with_cov, 5)
assert list(df5["startp"]) == [104, 108], df5           # (5,5) and (12,7) kept; every cov < 5 removed
assert ((df5["cov1"] >= 5) & (df5["cov2"] >= 5)).all()
try:
    H.read_diff_input(with_cov, 13)
    raise AssertionError("expected exit when no row is left after --min_cov 13 (v1.1.2)")
except SystemExit as e:
    assert e.code == 1
assert len(H.read_diff_input(no_cov, 1)) == 2
try:
    H.read_diff_input(no_cov, 3)
    raise AssertionError("expected exit for --min_cov 3 without coverage columns")
except SystemExit as e:
    assert e.code == 1
# split_by_gap: positions 0..9 with a 6 kb jump after index 4
import numpy as np  # noqa: E402
pos = np.array([0, 10, 20, 30, 40, 6100, 6110, 6120, 6130, 6140, 6150, 6160, 6170, 6180, 6190])
assert H.split_by_gap(pos, 0, 14, 0, 5) == [(0, 14)]
assert H.split_by_gap(pos, 0, 14, 5000, 5) == [(0, 4), (5, 14)]
assert H.split_by_gap(pos, 0, 14, 5000, 6) == [(5, 14)]
print("test_input_filter: all assertions passed")
