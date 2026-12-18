#!/usr/bin/env python3
"""Verify the mathematical changes in revised Magma Certificates 02 and 03.

This is an independent Python/Arb check, not a Magma execution log.
The unchanged closest-vector computation is cross-checked against the current
Certificate 03 log; the additional integer inequalities are checked here.
Run from any directory with python-flint 0.9.0 installed.
"""
from pathlib import Path
from fractions import Fraction
import hashlib
import platform
import re

import flint
from flint import arb, ctx

ctx.dps = 300
ROOT = Path(__file__).resolve().parent


def main():
    print("REVISION VERIFICATION: CERTIFICATES 02 AND 03")
    print("Python version =", platform.python_version())
    print("python-flint version =", flint.__version__)
    print("FLINT version =", flint.__FLINT_VERSION__)
    print("working precision (decimal digits) =", ctx.dps)
    print("This output is NOT a rerun of Magma.")
    for name in ("02_maps_height_david.m", "03_first_lll.m"):
        print("source SHA-256:", hashlib.sha256((ROOT / name).read_bytes()).hexdigest(), name)

    source03 = (ROOT / "03_first_lll.m").read_text()
    current03 = (ROOT / "03_first_lll.log").read_text().replace("\\\n", "")
    d2 = int(re.search(r"known_d2_first\s*:=\s*(\d+)\s*;", source03)[1])
    # Match the distance itself; later diagnostic lines may change.
    match = re.search(
        r"(?m)^first squared distance\s*=\s*\n([0-9]+)\s*$",
        current03,
    )
    if match is None:
        raise ValueError("Missing squared distance in Certificate 03 log")
    current_d2 = int(match.group(1))
    assert d2 == current_d2
    compact03 = re.sub(r"\s+", "", source03)
    assert "strong_distance_first:=d2_first-4*M0_first^2gt(7*10^117+4*M0_first+1)^2;" in compact03
    assert "assertstrong_distance_first;" in compact03
    assert "andstrong_distance_first" in compact03
    M0 = 2 * 10**116
    assert d2 > 20*M0*M0 + 8*M0 + 1
    gap = d2 - 4*M0*M0 - (7*10**117 + 4*M0 + 1)**2
    assert gap > 0
    print("Certificate 03: current log squared distance matches current source = true")
    print("Certificate 03: exact strong-distance gap =", gap)
    print("Certificate 03: delta_1 > 7*10^117 = true")

    assert arb(10).log() < arb(2303)/1000
    assert arb(7).log() > arb(194)/100
    bound = 473*Fraction(2303,1000) + 16 - Fraction(194,100)
    assert bound == Fraction(1103379,1000)
    assert bound < Fraction(81,100)*37**2
    print("Certificate 03: log(10)<2.303 and log(7)>1.94 certified = true")
    print("Certificate 03: 1103.379 < 0.81*37^2 exactly verified = true")
    print("Certificate 03: M < 37, hence M <= 36")

    source02 = (ROOT / "02_maps_height_david.m").read_text()
    compact02 = re.sub(r"\s+", "", source02)
    assert "david_denominator:=(RR_david!0.81)*M0_david^2-RR_david!16-Log(RR_david!2);" in compact02
    z = (arb(5)*M0).log()
    numerator = arb(541)/100 * arb(10)**218 * (z+arb(2099)/1000) * (z.log()+arb(36099)/1000)**7
    denominator = arb(81)/100*M0**2 - 16 - arb(2).log()
    assert denominator > 0
    ratio = numerator/denominator
    assert ratio > arb(993)/1000
    assert ratio < arb(994)/1000
    old_ratio = numerator/(arb(81)/100*M0**2 - 16)
    assert ratio-old_ratio > 0
    print("Certificate 02: source includes -log(2) = true")
    print("Certificate 02: corrected endpoint ratio =", ratio.str(50))
    print("Certificate 02: corrected minus old endpoint ratio =", (ratio-old_ratio).str(20))
    print("Certificate 02: 0.993 < corrected ratio < 0.994 certified = true")
    print("REVISION VERIFICATION PASSED: EXACT INTEGER AND ARB CHECKS")


if __name__ == "__main__":
    main()
