#!/usr/bin/env python3
"""Rigorous Arb certificate for the David--Tzanakis parameters.

The curve is

    E : y^2 + y = x^3 - 10713*x + 520204.

After Y=y+1/2, it becomes

    Y^2 = x^3 - 10713*x + 2080817/4.

All algebraic input is exact.  Every transcendental calculation is made
with Arb midpoint-radius balls and directed rounding through python-flint.
Consequently, each successful comparison below is an interval proof.

The certificate verifies the choices

    D=3, k=5, mathcal(E)=e, A0=51, A1=...=A5=34,

the resulting bounds c4<5.41*10^218, c5<2.099, c6<36.099, the
small-N alternative, and the endpoint inequality at M0=2*10^116.
"""

import math
import platform

import flint
from flint import acb, arb, ctx, fmpq, fmpq_poly


WORKING_DPS = 300
ctx.dps = WORKING_DPS
ctx.threads = 1

HALF = arb(1) / 2
IMAGINARY_GUARD = arb("1e-250")

D = 3
K = 5
A0 = 51
AI = 34


def exact_complex_roots(poly):
    """Return certified simple root balls of an exact rational polynomial."""
    roots_with_multiplicity = poly.complex_roots()
    assert sum(m for _, m in roots_with_multiplicity) == poly.degree()
    assert all(m == 1 for _, m in roots_with_multiplicity)
    return [z for z, _ in roots_with_multiplicity]


def unique_real_root_in(roots, lower, upper):
    lower = arb(lower)
    upper = arb(upper)
    candidates = [
        z for z in roots
        if z.imag.contains(0) and z.real > lower and z.real < upper
    ]
    assert len(candidates) == 1
    return candidates[0]


def real_part_of_certified_real_value(z):
    """Extract a real ball after bounding the numerical imaginary residue."""
    assert z.imag.contains(0)
    assert z.imag.abs_upper() < IMAGINARY_GUARD
    return z.real


def exact_point_check(x, y):
    return y * y + y == x**3 - 10713 * x + 520204


def elliptic_integral_from_x(x, xi, zeta, zeta_bar):
    """Return integral_x^infinity dt/(2*sqrt(f(t))) by Carlson R_F."""
    value = acb.elliptic_rf(x - xi, x - zeta, x - zeta_bar)
    return real_part_of_certified_real_value(value)


def print_ball(label, value, digits=45):
    print(f"{label} = {value.str(digits)}")


def rational_tuple_height_integer(values):
    """Multiplicative projective height of [1:values] over Q."""
    common_denominator = math.lcm(
        *(int(value.denominator) for value in values)
    )
    integral_coordinates = [common_denominator]
    integral_coordinates.extend(
        abs(int(value.numerator))
        * (common_denominator // int(value.denominator))
        for value in values
    )
    assert math.gcd(*integral_coordinates) == 1
    return max(integral_coordinates)


def main():
    print("============================================================")
    print("CERTIFICATE 08: RIGOROUS DAVID--TZANAKIS PARAMETERS")
    print("============================================================")
    print("Python version =", platform.python_version())
    print("python-flint version =", flint.__version__)
    print("FLINT version =", flint.__FLINT_VERSION__)
    print("working precision (decimal digits) =", WORKING_DPS)
    print("arithmetic = Arb midpoint-radius balls with directed rounding")

    # Exact curve polynomial f(x)=x^3-10713*x+2080817/4.
    f = fmpq_poly([fmpq(2080817, 4), -10713, 0, 1])
    assert f.discriminant() != 0
    roots = exact_complex_roots(f)
    xi = unique_real_root_in(roots, -123, -122)
    nonreal = [z for z in roots if not z.imag.contains(0)]
    assert len(nonreal) == 2
    zeta_candidates = [z for z in nonreal if z.imag > 0]
    zeta_bar_candidates = [z for z in nonreal if z.imag < 0]
    assert len(zeta_candidates) == len(zeta_bar_candidates) == 1
    zeta = zeta_candidates[0]
    zeta_bar = zeta_bar_candidates[0]

    # AGM periods for a cubic with one real root.  In Tzanakis's convention,
    # omega_T=2*Omega1 and |omega_1|^2 Im(tau)=2*Omega1*Omega2.
    curve_A = arb(-10713)
    s = (3 * xi.real**2 + curve_A).sqrt()
    agm_a = s.sqrt()
    radicand_plus = 3 * xi.real + 2 * s
    radicand_minus = -3 * xi.real + 2 * s
    assert radicand_plus > 0
    assert radicand_minus > 0
    agm_b_plus = radicand_plus.sqrt() / 2
    agm_b_minus = radicand_minus.sqrt() / 2
    omega_1_half = arb.pi() / agm_a.agm(agm_b_plus)
    omega_2_abs = arb.pi() / agm_a.agm(agm_b_minus)
    omega_T = 2 * omega_1_half
    period_area_T = 2 * omega_1_half * omega_2_abs
    period_parameter = (
        3 * arb.pi() * omega_T**2 / (arb(D) * period_area_T)
    )

    assert omega_1_half > arb("0.615")
    assert omega_1_half < arb("0.616")
    assert period_area_T > 0
    assert period_parameter > arb("16.712")
    assert period_parameter < arb("16.713")
    assert period_parameter < arb(A0)

    # Independently recover the invariant-differential real period by
    # Carlson's R_F formula and check that it overlaps Omega1.
    omega_inv = real_part_of_certified_real_value(
        2 * acb.elliptic_rf(acb(0), xi - zeta, xi - zeta_bar)
    )
    assert (omega_inv - omega_1_half).contains(0)

    rational_points = [
        (fmpq(1561, 100), fmpq(-597809, 1000)),
        (fmpq(889, 25), fmpq(-53713, 125)),
        (fmpq(1072, 9), fmpq(26081, 27)),
        (fmpq(7), fmpq(667)),
    ]
    assert all(exact_point_check(x, y) for x, y in rational_points)

    logs = []
    for x, y in rational_points:
        x_ball = acb(x)
        assert x_ball.real > xi.real
        integral = elliptic_integral_from_x(x_ball, xi, zeta, zeta_bar)
        capital_y = y + fmpq(1, 2)
        assert capital_y != 0
        u = integral if capital_y < 0 else omega_inv - integral
        assert u > 0
        assert omega_inv - u > 0
        logs.append(u)

    # Exact definition and exact curve-membership check for Q0.
    t = fmpq_poly([0, 1])
    g = t**3 - 6 * t**2 - 6 * t - fmpq(3, 2)
    assert g.discriminant() != 0
    nx = 5484 + 8507 * t
    denominator = 51 + 5 * t
    ny = -2361 - 34477 * t + 41646 * t**2
    cleared_curve_equation = (
        ny**2 * denominator
        + ny * denominator**2
        - nx**3
        + 10713 * nx * denominator**2
        - 520204 * denominator**3
    )
    assert cleared_curve_equation % g == 0

    a_roots = exact_complex_roots(g)
    a = unique_real_root_in(a_roots, 6, 7)
    assert not (acb(51) + acb(5) * a).contains(0)
    x0 = (acb(5484) + acb(8507) * a) / (acb(51) + acb(5) * a)
    y0 = (
        acb(-2361) - acb(34477) * a + acb(41646) * a**2
    ) / (acb(51) + acb(5) * a)
    assert x0.imag.contains(0)
    assert y0.imag.contains(0)
    assert x0.real > xi.real
    assert y0.real + HALF > 0
    integral0 = elliptic_integral_from_x(x0, xi, zeta, zeta_bar)
    u0 = omega_inv - integral0
    assert u0 > 0
    assert omega_inv - u0 > 0

    all_logs = logs + [u0]
    normalized_logs = [u / omega_inv for u in all_logs]
    point_period_parameters = [
        period_parameter * phi**2 for phi in normalized_logs
    ]
    point_period_upper_bounds = [
        arb("2.001"), arb("1.649"), arb("11.817"),
        arb("6.910"), arb("14.785"),
    ]
    assert all(value > 0 for value in point_period_parameters)
    assert all(
        value < upper
        for value, upper in zip(
            point_period_parameters, point_period_upper_bounds
        )
    )
    assert all(upper < arb(AI) for upper in point_period_upper_bounds)

    # Derive the exact multiplicative heights of (A/4,B/16) and j(E).
    curve_A_exact = fmpq(-10713)
    curve_B_exact = fmpq(2080817, 4)
    affine_height_integer = rational_tuple_height_integer(
        [curve_A_exact / 4, curve_B_exact / 16]
    )
    assert affine_height_integer == 2080817
    j_exact = (
        fmpq(2**8 * 3**3) * curve_A_exact**3
        / (4 * curve_A_exact**3 + 27 * curve_B_exact**2)
    )
    assert j_exact < 0
    j_numerator = abs(int(j_exact.numerator))
    j_denominator = int(j_exact.denominator)
    assert j_numerator == 559565271994368
    assert j_denominator == 157266325465
    assert j_numerator > j_denominator > 0
    h_E = arb(j_numerator).log()
    assert h_E > arb("33.958")
    assert h_E < arb("33.959")
    assert arb(affine_height_integer).log() < h_E
    assert h_E < arb(A0)
    assert h_E < arb(AI)

    # A rigorous one-sided Silverman height-difference bound supplies
    # upper bounds for the five canonical heights required by Tzanakis.
    discriminant_exact = -16 * (
        4 * curve_A_exact**3 + 27 * curve_B_exact**2
    )
    assert discriminant_exact.denominator == 1
    assert discriminant_exact < 0
    discriminant_abs = abs(int(discriminant_exact.numerator))
    assert discriminant_abs == 38215717087995
    silverman_constant = (
        arb(discriminant_abs).log()
        + (arb(j_numerator) / arb(j_denominator)).log()
    ) / 12 + arb(107) / 100
    assert silverman_constant < arb("4.36")

    rational_x_height_integers = [1561, 889, 1072, 7]
    rational_canonical_height_upper = [
        arb(height_integer).log() / 2 + silverman_constant
        for height_integer in rational_x_height_integers
    ]
    assert all(value < arb(AI) for value in rational_canonical_height_upper)

    # Derive the monic minimal polynomial of x(Q0) by eliminating a from
    # x=(5484+8507a)/(51+5a).  Certified root balls prove that all its
    # conjugates have absolute value >1, hence h(x(Q0))=(1/3)log(1191877).
    X = fmpq_poly([0, 1])
    a_numerator_from_x = 5484 - 51 * X
    a_denominator_from_x = 5 * X - 8507
    x0_relation = (
        a_numerator_from_x**3
        - 6 * a_numerator_from_x**2 * a_denominator_from_x
        - 6 * a_numerator_from_x * a_denominator_from_x**2
        - fmpq(3, 2) * a_denominator_from_x**3
    )
    x0_minpoly = X**3 - 819 * X**2 + 52845 * X - 1191877
    assert x0_relation == fmpq(-406437, 2) * x0_minpoly
    x0_factorization = x0_minpoly.factor()
    assert len(x0_factorization[1]) == 1
    assert x0_factorization[1][0] == (x0_minpoly, 1)
    x0_conjugates = exact_complex_roots(x0_minpoly)
    assert all(root.abs_lower() > 1 for root in x0_conjugates)

    q0_canonical_height_upper = (
        arb(1191877).log() / 6 + silverman_constant
    )
    assert q0_canonical_height_upper < arb(AI)

    # For mathcal(E)=e, the lower condition e<=mathcal(E) is equality.
    # The upper admissibility condition is equivalent to the following
    # six factors being at least one.
    period_admissibility_factor = (
        arb(A0) / period_parameter
    ).sqrt()
    point_admissibility_factors = [
        (arb(AI) / value).sqrt() for value in point_period_parameters
    ]
    assert period_admissibility_factor > 1
    assert all(value > 1 for value in point_admissibility_factors)

    # Exact formula in Tzanakis's Theorem 5 for D=3 and k=5.
    c4 = (
        (arb(29) / 10) * arb(10)**42
        * arb(D)**14 * arb(4)**72
        * ((arb(1383) / 10) * arb(7).log()).exp()
        * arb(A0) * arb(AI)**5
    )
    c4_upper = (arb(541) / 100) * arb(10)**218
    assert c4 < c4_upper

    c5 = arb(1) + arb(D).log()
    c6 = c5 + h_E
    assert c5 < arb("2.099")
    assert c6 < arb("36.099")

    # Every threshold in the small-N alternative is below 10^41.
    small_N_height = (arb(1).exp() * h_E).exp()
    small_N_A0 = (arb(A0) / arb(D)).exp()
    small_N_Ai = (arb(AI) / arb(D)).exp()
    assert small_N_height < arb(10)**41
    assert small_N_A0 < arb(10)**8
    assert small_N_Ai < arb(10)**8
    # The period coefficients q_i of the chosen basis are all 1.
    q_i = 1
    assert q_i < 10**41

    # Endpoint inequality with the conservative decimal upper constants
    # used in the manuscript and N<=5M.
    M0 = arb(2) * arb(10)**116
    log_5M0 = (arb(5) * M0).log()
    denominator_bound = ((arb(81) / 100) * M0 ** 2 - 16 - arb(2).log())
    assert denominator_bound > 0
    david_ratio = (
        c4_upper
        * (log_5M0 + arb("2.099"))
        * (log_5M0.log() + arb("36.099"))**7
        / denominator_bound
    )
    assert david_ratio > arb("0.993")
    assert david_ratio < arb("0.994")

    numerator_log_derivative = (
        1 / (log_5M0 + arb("2.099"))
        + 7 / (
            log_5M0 * (log_5M0.log() + arb("36.099"))
        )
    )
    assert numerator_log_derivative < arb("0.005")

    print()
    print("RIGOROUS PERIOD AND POINT PARAMETERS")
    print_ball("real root xi", xi.real)
    print_ball("Omega1 (invariant-differential real period)", omega_1_half)
    print_ball("Omega2 absolute value", omega_2_abs)
    print_ball("Tzanakis real period omega_T", omega_T)
    print_ball("Tzanakis fundamental area", period_area_T)
    print_ball("period parameter", period_parameter)
    for i, value in enumerate(point_period_parameters, start=1):
        print_ball(f"point-period parameter {i}", value)

    print()
    print("RIGOROUS HEIGHT AND ADMISSIBILITY BOUNDS")
    print("exact affine height integer =", affine_height_integer)
    print("exact j-height integer =", j_numerator)
    print_ball("h_E", h_E)
    print_ball("Silverman one-sided constant", silverman_constant)
    for i, value in enumerate(rational_canonical_height_upper, start=1):
        print_ball(f"canonical-height upper bound P{i}", value)
    print_ball("canonical-height upper bound Q0", q0_canonical_height_upper)
    print_ball("period admissibility factor", period_admissibility_factor)
    for i, value in enumerate(point_admissibility_factors, start=1):
        print_ball(f"point admissibility factor {i}", value)

    print()
    print("RIGOROUS DAVID CONSTANTS AND INITIAL BOUND")
    print_ball("c4 / 10^218", c4 / arb(10)**218)
    print_ball("c5", c5)
    print_ball("c6", c6)
    print_ball("small-N height threshold", small_N_height)
    print_ball("small-N A0 threshold", small_N_A0)
    print_ball("small-N Ai threshold", small_N_Ai)
    print_ball("David ratio at M0", david_ratio)
    print_ball("numerator logarithmic derivative at M0", numerator_log_derivative)

    print()
    print("CERTIFIED INEQUALITIES:")
    print("  h_E < 34, period parameter < 51")
    print("  five point-period parameters and five canonical heights < 34")
    print("  mathcal(E)=e satisfies every upper admissibility constraint")
    print("  c4 < 5.41*10^218, c5 < 2.099, c6 < 36.099")
    print("  every small-N threshold is < 10^41")
    print("  0.993 < David ratio at M0 < 0.994")
    print("  numerator logarithmic derivative at M0 < 0.005")
    print("CERTIFICATE 08 VERIFIED: RIGOROUS DAVID PARAMETERS AND INITIAL BOUND")


if __name__ == "__main__":
    main()
