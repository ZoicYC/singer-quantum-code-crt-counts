"""Regression tests for the paper; standard library only."""

import re
import subprocess
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

import verify_singer as v


ROOT = Path(__file__).resolve().parents[1]


def matrix_rank(rows, p):
    """Elementary elimination in F_p, independent of the verifier's spectra."""
    a = [row[:] for row in rows]
    r = 0
    for j in range(len(a[0])):
        pivot = next((k for k in range(r, len(a)) if a[k][j] % p), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        inv = pow(a[r][j], -1, p)
        a[r] = [x * inv % p for x in a[r]]
        for k in range(r+1, len(a)):
            c = a[k][j]
            a[k] = [(x-c*y) % p for x, y in zip(a[k], a[r])]
        r += 1
    return r


class SingerTests(unittest.TestCase):
    def test_direct_matrix_certificate_p3(self):
        s = v.build_instance(3)
        self.assertEqual(s.cubic, (0, 2, 1))
        self.assertEqual([j for j in range(13) if s.e[j]], [0, 1, 3, 9])
        self.assertEqual([j for j in range(13) if s.q[j]], [0, 7, 8, 11])
        def circulant(column):
            return [[column[(i-j) % 13] for j in range(13)] for i in range(13)]
        a, m = circulant(s.e), circulant(s.q)
        x = [[sum(m[i][k]*a[k][j] for k in range(13)) % 3 for j in range(13)]
             for i in range(13)]
        self.assertEqual(x, circulant(s.u))
        h = [r+t for r, t in zip(a, x)]
        ra, rx, rh = [matrix_rank(rows, 3) for rows in (a, x, h)]
        self.assertEqual((ra, rx, rh), (7, 4, 7))
        self.assertEqual((13-rx, rh-rx, (13-rx)-(rh-rx)), (9, 3, 6))

    def test_named_root_orbits_p3(self):
        records = v.orbit_measure(v.build_instance(3))
        self.assertEqual({o:(e, u) for o, e, u in records}, {
            (0,): (True, True), (1, 3, 9): (False, False),
            (2, 5, 6): (False, False), (4, 10, 12): (True, False),
            (7, 8, 11): (True, True)
        })

    def test_three_linear_factors_p7(self):
        linear = {o[0]:(e, u) for o, e, u in v.orbit_measure(v.build_instance(7))
                  if len(o) == 1}
        self.assertEqual(linear, {0:(True, True), 19:(False, False), 38:(True, False)})
        self.assertEqual(v.verify(7)[2:], ([10, 0, 4, 7], 19))

    def test_gcd_counts_do_not_assume_nested_support(self):
        # F_3, n=13: E=X-1, U=1. The E-zero/U-nonzero cell is populated.
        self.assertEqual(v.gcd_measure(3, 13, [-1, 1], [1]), ([0, 1, 0, 4], 13))
        self.assertEqual(v.gcd_measure(3, 13, [0], [0]), ([5, 0, 0, 0], 0))

    def test_independent_check_rejects_wrong_count_with_right_rank(self):
        with patch.object(v, "gcd_measure", return_value=([1, 1, 1, 2], 4)):
            with self.assertRaisesRegex(ArithmeticError, "disagree"):
                v.verify(3)

    def test_invalid_cli_arguments(self):
        for bad in ("-1", "2", "9", "bad"):
            with self.subTest(bad=bad):
                run = subprocess.run([sys.executable, "verify_singer.py", bad], cwd=ROOT,
                                     text=True, capture_output=True)
                self.assertEqual(run.returncode, 2)
                self.assertIn("not an odd prime", run.stderr)
                self.assertEqual(run.stdout, "")

    def test_published_transcript(self):
        out = subprocess.check_output([sys.executable, "verify_singer.py"], cwd=ROOT, text=True)
        self.assertEqual(out.splitlines(), (ROOT / "verification.txt").read_text().splitlines())

    def test_manuscript_table_matches_transcript(self):
        transcript = (ROOT / "verification.txt").read_text().splitlines()[1:]
        expected = []
        for line in transcript:
            prime, _, n, cells, rank = [field.strip() for field in line.split("|")]
            expected.append(list(map(int, [prime, n, *cells.split(), rank])))
        actual = []
        for line in (ROOT / "paper" / "instances.tex").read_text().splitlines():
            if re.match(r"^\s*\d+\s*&", line):
                row = list(map(int, re.findall(r"\d+", line)))
                self.assertEqual(len(row), 14)
                actual.extend([row[:7], row[7:]])
        self.assertEqual(sorted(actual), expected)
