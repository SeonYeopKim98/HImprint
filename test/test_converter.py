"""v1.1.1 unit test for tools/modkit_to_hapbed.py (bedMethyl -> pb-CpG-tools-style 9-column BED).

Inputs (test/converter_data/, expected outputs computed by hand from the converter's rules):
  modkit18_combined.bed        modkit pileup 18 columns, combined strands ('.'); includes a 5hmC 'h' row
                               (ignored), a row with Nother_mod > 0 (counted as not-5mC: cov = Nvalid_cov),
                               a zero-coverage row (dropped) and an unsorted chromosome order.
  modbam2bed14_stranded.bed    ONT modbam2bed 14 columns, mod code '5mC', '+'/'-' rows; Nfiltered not in cov.
  modkit18_stranded.bed        modkit pileup 18 columns, '+'/'-' rows.
Stranded inputs are run twice: default ('-' row at p merged onto the CpG at p-1) and --no-combine-strands.

Run: python -m pytest test/test_converter.py   or   python test/test_converter.py
"""
import os
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
TOOL = os.path.join(os.path.dirname(HERE), "tools", "modkit_to_hapbed.py")
DATA = os.path.join(HERE, "converter_data")


def convert(name, *extra):
    out = os.path.join(tempfile.mkdtemp(), "out.bed")
    subprocess.run([sys.executable, TOOL, os.path.join(DATA, name), "-o", out, *extra],
                   check=True, capture_output=True, text=True)
    with open(out) as fh:
        lines = fh.read().splitlines()
    return lines


def expected(name):
    with open(os.path.join(DATA, name)) as fh:
        return fh.read().splitlines()


class TestModkitToHapbed(unittest.TestCase):
    def check(self, inp, exp, extra, combine):
        got = convert(inp, *extra)
        self.assertTrue(got[0].startswith("##source=modkit_to_hapbed.py "), got[0])
        self.assertIn(f"combine_strands={combine}", got[0])
        self.assertEqual(got[1:], expected(exp))
        for line in got[2:]:
            self.assertEqual(len(line.split("\t")), 9)

    def test_modkit18_combined(self):
        self.check("modkit18_combined.bed", "modkit18_combined.expected.bed", [], True)

    def test_modbam2bed14_combine_default(self):
        self.check("modbam2bed14_stranded.bed", "modbam2bed14_stranded.combined.expected.bed",
                   ["--type", "hap2"], True)

    def test_modbam2bed14_no_combine_strands(self):
        self.check("modbam2bed14_stranded.bed", "modbam2bed14_stranded.nocombine.expected.bed",
                   ["--type", "hap2", "--no-combine-strands"], False)

    def test_modkit18_stranded_combine_default(self):
        self.check("modkit18_stranded.bed", "modkit18_stranded.combined.expected.bed", [], True)

    def test_modkit18_no_combine_strands(self):
        self.check("modkit18_stranded.bed", "modkit18_stranded.nocombine.expected.bed",
                   ["--no-combine-strands"], False)

    def test_mod_code_h_selects_5hmC_rows(self):
        got = convert("modkit18_combined.bed", "--mod-code", "h")
        # only the 'h' row: Nvalid 10, Nmod 0 -> cov 10, 0 mod, 10 unmod
        self.assertEqual(got[2:], ["chr1\t100\t101\t0.0\thap1\t10\t0\t10\t0.0"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
