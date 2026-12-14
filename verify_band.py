"""Check an equal-moment finite-band report against an explicit problem.

Only standard-library rational arithmetic. The written finite-band theorem is
assumed. This module neither imports the evaluator nor reconstructs a profile.
"""

import argparse
from fractions import Fraction as F
import hashlib
import json
from pathlib import Path
import re
import sys

MAX_BYTES = 65536
SCOPE = ("Sharp maximum over positive species completions,all real omega parts,"
         "0<=k<=kmax; not universal instability")


def rational(text, digits=256):
    """Bound exact operands before converting. In particular, never expand exponents."""
    if type(text) is not str or not re.fullmatch(r"[0-9]+(?:/[0-9]+|\.[0-9]+)?", text):
        raise ValueError("use a nonnegative integer, decimal or p/q")
    if max(map(len, re.split(r"[/.]", text))) > digits:
        raise ValueError("number too long")
    try:
        return F(text)
    except ZeroDivisionError:
        raise ValueError("denominator must be positive") from None


def unique(pairs):
    row = dict(pairs)
    if len(row) != len(pairs):
        raise ValueError("repeated JSON field")
    return row


def compare(a, kappa, growth, k):
    """Sign of maximum minus proposed growth, from horizontal disk diameters."""
    if not k or a in (0, 1):
        return -1 if growth else 0
    if not growth:
        return 1
    y = growth / k
    t = y * y
    # Squared radii and squared center distance, common denominator removed.
    r0 = ((1 - a) * (a + t)) ** 2
    r1 = (a * (1 + t)) ** 2
    d = (a * a + t) ** 2
    if r0 + d <= r1:
        width = (1 - a) / y
    elif r1 + d <= r0:
        width = a * (1 + t) / (y * (a + t))
    else:
        width = 2 * a * (1 - a) / (a * a + t)
    return (width > kappa) - (width < kappa)


def regime(a, kappa):
    if not kappa or a in (0, 1):
        return "stable"
    if a * kappa >= 1 - a:
        return "plateau"
    # The two transition wave numbers are the roots of this quadratic.
    # A tie with the endpoint formula uses the evaluator's endpoint label.
    if a * (kappa + 1) * (kappa + 2) < kappa:
        return "cubic"
    return "endpoint"


def verify(raw, *, mass, second, kmax, sector, bits, threshold=None):
    """Check the byte string received, without reading, writing or solving again."""
    values = (mass, second, kmax) + (() if threshold is None else (threshold,))
    if any(type(x) is not F or x < 0 for x in values) or not mass or second > mass:
        raise ValueError("require nonnegative fractions, N > 0 and Q <= N")
    if type(bits) is not int or not 1 <= bits <= 4096:
        raise ValueError("require 1 to 4096 bits")
    if sector not in ("longitudinal", "transverse"):
        raise ValueError("unknown sector")
    if len(raw) > MAX_BYTES:
        raise ValueError("report exceeds 64 KiB")
    report = json.loads(raw.decode("utf-8"), object_pairs_hook=unique)
    if not isinstance(report, dict):
        raise ValueError("expected one JSON object")
    n, q, k = mass, second, kmax
    c = {"longitudinal": 1, "transverse": 2}[sector]
    a, kappa = q / n, c * k / n
    branch = regime(a, kappa)
    try:
        lo, hi = (rational(report.get("growth_" + side), 2048)
                  for side in ("lower", "upper"))
    except ValueError:
        raise ValueError("invalid growth bounds") from None
    cap = (n - q) / c
    if not lo <= hi <= cap or (hi - lo) * 2**bits > cap:
        raise ValueError("bounds violate ordering, cap or requested precision")
    if compare(a, kappa, lo, k) < 0 or compare(a, kappa, hi, k) > 0:
        raise ValueError("growth interval misses the geometric maximum")

    expected = {
        "mass": str(n), "second": str(q), "kmax": str(k), "sector": sector,
        "normalized_second": str(a), "normalized_k": str(kappa),
        "branch": branch, "quantifier": SCOPE, "enclosure_bits": bits,
        "growth_lower": str(lo), "growth_upper": str(hi),
        "growth_squared_lower": str(lo * lo), "growth_squared_upper": str(hi * hi),
    }
    if branch == "cubic":
        term = a * kappa * kappa
        expected["normalized_root_polynomial"] = ["1", str(-a), str(term), str(-term)]
    else:
        if branch == "endpoint":
            square = (2 * cap - a * k) * a * k
        else:
            square = F(0) if branch == "stable" else cap * cap
            if lo != hi:
                raise ValueError("stable and plateau reports must give exact growth")
        expected["exact_growth_squared"] = str(square)
    if report.keys() != expected.keys():
        raise ValueError("missing or extra fields for the expected " + branch + " report")
    for name, value in expected.items():
        if type(report[name]) is not type(value) or report[name] != value:
            raise ValueError("inconsistent " + name)
    result = {
        "verified": True, "sha256": hashlib.sha256(raw).hexdigest(),
        "branch": branch, "sector": sector,
        "mass": str(n), "second": str(q), "kmax": str(k), "enclosure_bits": bits,
        "scope": "Maximum over compatible axial species, not an observed growth rate.",
    }
    if threshold is not None:
        sign = compare(a, kappa, threshold, k)
        result["threshold"] = str(threshold)
        result["maximum_vs_threshold"] = {-1: "below", 0: "equal", 1: "above"}[sign]
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", help="finite_band_envelope.py JSON, or - for stdin")
    for name in ("mass", "second", "kmax"):
        parser.add_argument("--" + name, required=True, type=rational, metavar="P/Q")
    parser.add_argument("--sector", choices=("longitudinal", "transverse"),
                        default="longitudinal")
    parser.add_argument("--bits", type=int, default=80, help="expected precision (default 80)")
    parser.add_argument("--threshold", type=rational, help="compare the maximum to exact growth")
    args = vars(parser.parse_args())
    if not args["mass"] or args["second"] > args["mass"] or not 1 <= args["bits"] <= 4096:
        parser.error("require mass > 0, second <= mass and bits from 1 to 4096")
    name = args.pop("report")
    try:
        if name == "-":
            raw = sys.stdin.buffer.read(MAX_BYTES + 1)
        else:
            with Path(name).open("rb") as f:
                raw = f.read(MAX_BYTES + 1)
    except OSError:
        parser.error("cannot read the report; pass a local JSON file or - for stdin")
    try:
        result = verify(raw, **args)
    except (ValueError, RecursionError) as err:
        print(json.dumps({"verified": False, "reason": str(err)}))
        return 1
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
