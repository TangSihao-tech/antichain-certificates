#!/usr/bin/env python3
"""Rigorous Arb certificate for one real period and five elliptic logs.

The curve is

    E : y^2 + y = x^3 - 10713*x + 520204.

Writing Y = y + 1/2 gives Y^2 = f(x), where

    f(x) = x^3 - 10713*x + 2080817/4.

All polynomial coefficients and rational points are exact.  Polynomial roots,
Carlson symmetric elliptic integrals, and all subsequent operations are
evaluated with Arb balls through python-flint.  The final assertions prove the
nearest-integer roundings used in Certificates 03 and 04.
"""

import platform

import flint
from flint import acb, arb, ctx, fmpq, fmpq_poly


WORKING_DPS = 750
ctx.dps = WORKING_DPS
ctx.threads = 1

HALF = arb(1) / 2
IMAGINARY_GUARD = arb("1e-700")
ROUNDING_GUARD = arb("0.01")

NAMES = ("u1", "u2", "u3", "u4", "omega", "u0")

EXPECTED_14 = [
    21280243348613,
    19317404932168,
    51724675948407,
    39552131548802,
    61513468559117,
    57857075785177,
]

# These are the six integers used to construct the first lattice in
# Certificate 03.  Keeping them here makes the cross-check explicit.
EXPECTED_590 = [
    int("21280243348613294002285816104886200372635670706422349488652152924135527401792550473930430137849519000231859333108273286547719413089863591188248592212402878173424188019570406934915014372891163227500856431105178477231605942325132200622066884320703260676096259733621453828468001694342033022788946784109727352571078703851591401684103842021099939176061948907023969192704014212485961903722035938014303766171156604177954353997000489337679461607120521041343663006727957680978488915828642133515586823935232134669831408877305073313341151444986559610671871589942464073295439156998286317695495251342361"),
    int("19317404932167862200519821039057697873414226108834434368883413872364798906526766545101350646445544108463054767686230443118214347370192552316643232365494481390355774439715577359735997552698549555946276614776949538217079354696373466715313222368178584465458508760885085785298237915905096910711966839597776905685736026965608346003138989784853100011230277536007251091375877484309245246466623118820727603426002609720201468126736119245801615715406142580844579322179207508169627674123650776655381576431625100845116224464342884642010093536736629868396145212074565162196573839400536023829937147771655"),
    int("51724675948407308283972862477492399861701354093728303737469556803582948205970719172462847451600588870908780195469670607017401476105349668810684377180433667314859652127948228834482712614394573755123735248024666848610093812501171234265360009810238624251810518748590001709589073466764486566010047563121210784333442013583725366341524828530663808430433295269922999470703012479779724025128430895051753285746853524173517416086160465708044513657532855157655300271978313012676650086877437492177820722646119865573974032367523688616688412659717287920406206618550416062642085329512196111280311193842289"),
    int("39552131548801700532797129320206707118371161572101374067499014795504788418691913001916930530181220069445562746713218499598579046411601794888271637068651564838234175599344618051920713557862695124655803988896287836001802405672372969900568267961808605486568781872570337777632766222925965289843596718972724496299184069983617675060740915733746814348490818354732644034935866245898457260719406433038634410557698073589088328810336524476495960748813242596776810920929030651456761623083016371867149580415994146037324048410826282746707964879278061208730630503515894254232063929940611316401763109449143"),
    int("61513468559116760409951851435024179046445079514144176562560628649595911061004275702313206065726700498200729052923196511879065742776332770039000063682836778203479418363077579214919446494697072502518903286795587147334746861255067227247340166184250120605686324441322113317095723613213423417659672126756258060052580712898882794346087245617039125633937899098025170063354062304116530968841095263870690366016506811721463658466134384485475823016605953923652827945859532891649178786389215212568178644826464896441315342810432263666057718647523973707966945726260106007504738192797316444994337737835674"),
    int("57857075785176988919296451566844333148039312982021688681798397713213280394127061887716100626968414503124056452018267427851971221005916638208611635782896438811959421694374130819391547098109518805809294194985410406769045287548700781394093478943067339040750905828521696519546326363361440012789063658281752621240930280228721127744114724900841691106585550383996688363810746088628182485100984856974630755055582194678974942445567674619619383326014034758889196487328161844302912635586277430229150892234909689103313147676781869151537551420522020546255264766919373906711866567083285519530387460574644"),
]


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
    """Extract a real ball after certifying that the imaginary error is tiny."""
    assert z.imag.contains(0)
    assert z.imag.abs_upper() < IMAGINARY_GUARD
    return z.real


def exact_point_check(x, y):
    return y * y + y == x**3 - 10713 * x + 520204


def elliptic_integral_from_x(x, xi, zeta, zeta_bar):
    """Return I(x)=integral_x^infinity dt/(2*sqrt(f(t)))."""
    value = acb.elliptic_rf(x - xi, x - zeta, x - zeta_bar)
    return real_part_of_certified_real_value(value)


def certified_nearest_integer(x):
    """Prove x lies strictly inside one nearest-integer rounding cell."""
    midpoint_candidate = (x.mid() + HALF).floor().unique_fmpz()
    assert midpoint_candidate is not None
    r = midpoint_candidate

    left_gap = x.lower() - (arb(r) - HALF)
    right_gap = (arb(r) + HALF) - x.upper()
    assert left_gap > 0
    assert right_gap > 0
    margin = left_gap if left_gap < right_gap else right_gap
    return int(r), margin


def certify_scale(values, exponent, expected):
    scale = arb(10) ** exponent
    rounded = []

    print()
    print(f"CERTIFIED ROUNDINGS FOR C = 10^{exponent}")
    for name, value in zip(NAMES, values):
        scaled = scale * value
        integer, margin = certified_nearest_integer(scaled)
        assert margin > ROUNDING_GUARD
        rounded.append(integer)

        print(f"{name}:")
        print(f"  rounded integer = {integer}")
        print(f"  distance from either half-integer boundary > {margin.lower().str(25, radius=False)}")
        print(f"  scaled-ball radius < {scaled.rad().upper().str(12, radius=False)}")

    assert rounded == expected
    print(f"ALL SIX C=10^{exponent} ROUNDINGS MATCH THE MAGMA LATTICE DATA")
    return rounded


def main():
    print("============================================================")
    print("CERTIFICATE 07: REAL PERIOD AND FIVE REAL ELLIPTIC LOGARITHMS")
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
    zeta = [z for z in nonreal if z.imag > 0]
    zeta_bar = [z for z in nonreal if z.imag < 0]
    assert len(zeta) == len(zeta_bar) == 1
    zeta = zeta[0]
    zeta_bar = zeta_bar[0]

    print("certified real root xi =", xi.real.str(50))

    # Carlson's identity gives
    # omega = integral_xi^infinity dt/sqrt(f(t))
    #       = 2*R_F(0,xi-zeta,xi-zeta_bar).
    omega = real_part_of_certified_real_value(
        2 * acb.elliptic_rf(acb(0), xi - zeta, xi - zeta_bar)
    )
    assert omega > arb("0.61")
    assert omega < arb("0.62")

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
        # Starting from O along the lower branch (Y<0) gives u=I(x).
        # Continuing through the real branch point to Y>0 gives omega-I(x).
        u = integral if capital_y < 0 else omega - integral
        assert u > 0
        assert omega - u > 0
        logs.append(u)

    # Define a by a^3-6a^2-6a-3/2=0, 6<a<7, and verify Q0 exactly
    # after clearing denominators and reducing modulo the minimal polynomial.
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
    u0 = omega - integral0
    assert u0 > 0
    assert omega - u0 > 0

    values = logs + [omega, u0]

    print("certified number-field root a =", a.real.str(50))
    print("certified unscaled balls:")
    for name, value in zip(NAMES, values):
        print(f"  {name} = {value.str(80)}")

    certify_scale(values, 14, EXPECTED_14)
    certify_scale(values, 590, EXPECTED_590)

    print()
    print("CERTIFIED INTERVAL CONTAINMENTS:")
    print("  10^14 I_z is contained in (r_z-1/2,r_z+1/2) for all six z")
    print("  10^590 I_z is contained in (r_z-1/2,r_z+1/2) for all six z")
    print("CERTIFICATE 07 VERIFIED: REAL PERIOD AND FIVE REAL ELLIPTIC LOGARITHMS")


if __name__ == "__main__":
    main()
