"""Finite checks of the separate reader. No writes to the research record."""

from fractions import Fraction as F
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from finite_band_envelope import envelope
from verify_band import MAX_BYTES, verify


def encode(row):
    return json.dumps(row).encode()


def problem(n=1, q="3/50", k="78/25", sector="longitudinal", bits=3):
    return dict(mass=F(n), second=F(q), kmax=F(k), sector=sector, bits=bits)


class ReportChecks(unittest.TestCase):
    def test_original_example_from_outside(self):
        source = ROOT / "docs/presentation/evaluator.json"
        result = subprocess.run(
            [sys.executable, "-I", "-S", "-B", "-O", str(ROOT / "verify_band.py"),
             str(source), "--mass", "1", "--second", "1/3", "--kmax", "0.001",
             "--threshold", "1/50"],
            cwd=ROOT.parent, capture_output=True, check=True,
        )
        answer = json.loads(result.stdout)
        self.assertEqual(answer["sha256"], hashlib.sha256(source.read_bytes()).hexdigest())
        self.assertEqual(answer["maximum_vs_threshold"], "above")

    def test_exact_equality_inside_a_coarse_interval(self):
        # The cubic construction p=1/10, q=3/5, y=1/5 has pq=3/50, q-p=y+a/y.
        for scale in map(F, ("1", "1/7", "1e-50", "1e50")):
            for c, sector in ((1, "longitudinal"), (2, "transverse")):
                k = F(78, 25) * scale / c
                args = problem(scale, scale * F(3, 50), k, sector)
                saved = envelope(**args)
                self.assertEqual(saved["branch"], "cubic")
                for delta, relation in ((0, "equal"), (-1, "above"), (1, "below")):
                    threshold = k / 5 + delta * scale / 10**100
                    self.assertLess(F(saved["growth_lower"]), threshold)
                    self.assertLess(threshold, F(saved["growth_upper"]))
                    got = verify(encode(saved), threshold=threshold, **args)
                    self.assertEqual(got["maximum_vs_threshold"], relation)

    def test_transition_labels_and_enclosures(self):
        for y in map(F, ("1/10", "1/5", "1/3", "1/2", "2/3", "9/10")):
            a = y * (1-y) / (1+y)
            for c, sector in ((1, "longitudinal"), (2, "transverse")):
                k = a * (1+y*y) / (c*y*(a+y*y))
                branches = []
                for delta in (-1, 0, 1):
                    args = problem(1, a, k * (1 + F(delta, 10**18)), sector, 80)
                    decision = verify(encode(envelope(**args)), threshold=k*y, **args)
                    branches.append(decision["branch"])
                    self.assertEqual(decision["maximum_vs_threshold"],
                                     {-1: "below", 0: "equal", 1: "above"}[delta])
                self.assertEqual(branches[1], "endpoint")
                self.assertEqual(set(branches), {"endpoint", "cubic"})

    def test_corners_and_precision(self):
        for q, k in ((0, 1), (1, 1), ("1/3", 0)):
            args = problem(1, q, k)
            got = verify(encode(envelope(**args)), threshold=F(0), **args)
            self.assertEqual((got["branch"], got["maximum_vs_threshold"]), ("stable", "equal"))
        for c, sector in ((1, "longitudinal"), (2, "transverse")):
            for k in (F(2, c), F(3, c)):
                args = problem(1, "1/3", k, sector, 1)
                got = verify(encode(envelope(**args)), threshold=F(2, 3*c), **args)
                self.assertEqual(got["branch"], "plateau")
                self.assertEqual(got["maximum_vs_threshold"], "equal")
        args = problem(q="1/3", k="1/1000", bits=4096)
        self.assertTrue(verify(encode(envelope(**args)), **args)["verified"])

    def test_every_field_checked(self):
        for args in (problem(), problem(q="1/3", k=1, bits=1)):
            saved = envelope(**args)
            for key in saved:
                with self.subTest(key=key), self.assertRaises(ValueError):
                    verify(encode({**saved, key: "altered"}), **args)
            for bad in [dict(saved, enclosure_bits=True), dict(saved, extra=1)]:
                with self.assertRaises(ValueError):
                    verify(encode(bad), **args)
            raw = encode(saved)
            for bad in (b"[]", b"{}", raw[:-1], b'{"mass":"1",' + raw[1:], b" " * MAX_BYTES + raw):
                with self.assertRaises(ValueError):
                    verify(bad, **args)

    def test_consistent_but_false_enclosure(self):
        args = problem()
        saved = envelope(**args)
        saved.update(growth_lower="1/2", growth_upper="1/2",
                     growth_squared_lower="1/4", growth_squared_upper="1/4")
        with self.assertRaisesRegex(ValueError, "geometric maximum"):
            verify(encode(saved), **args)
        for mismatch in (dict(kmax=F(3)), dict(bits=80), dict(sector="transverse")):
            with self.assertRaises(ValueError):
                verify(encode(envelope(**args)), **{**args, **mismatch})


if __name__ == "__main__":
    unittest.main()
