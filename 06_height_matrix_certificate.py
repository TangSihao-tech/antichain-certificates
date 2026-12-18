#!/usr/bin/env python3
"""Rigorous height-pairing certificate for

    E : y^2 + y = x^3 - 10713*x + 520204.

The certificate uses only Python integer and Fraction arithmetic.  Natural
logarithms of positive integers are enclosed by rational intervals obtained
from the atanh series with an explicit geometric tail bound.  Canonical
heights are enclosed by applying Silverman's two-sided height-difference
estimate to 2^DOUBLINGS * Q and dividing by 4^DOUBLINGS.

Analytic input (Silverman, Math. Comp. 55 (1990), Theorem 1.1, in the
normalization used in the paper):

  -(h(j)/8 + log|Delta|/12 + 0.973)
      < hhat(R) - h(x(R))/2
      < (log|Delta| + h(j))/12 + 1.07.

The script verifies, by rational interval arithmetic, that both magnitudes are
< 8 for the present curve.  On the upper side it deliberately uses the larger
projective height h(j), making the certificate independent of whether the
sharper log^+|j| normalization is invoked.
"""

from fractions import Fraction as F
from decimal import Decimal, localcontext
from math import gcd
import platform


# Curve data and certificate parameters.
A4 = F(-10713)
A6 = F(520204)
DELTA_ABS = 38215717087995
J_NUM = 559565271994368
J_DEN = 157266325465
DOUBLINGS = 4
SCALE = 4 ** DOUBLINGS
LOG_TERMS = 30
B_MINUS = F(8)
B_PLUS = F(8)
TARGET = F(405, 1000)

# Standard b-invariants needed for the x-only duplication polynomial.
B2 = F(0)
B4 = 2 * A4
B6 = 1 + 4 * A6
B8 = -(A4 * A4)


# A point is None (the point at infinity) or a pair (x,y) of Fractions.
P1 = (F(1561, 100), F(-597809, 1000))
P2 = (F(889, 25), F(-53713, 125))
P3 = (F(1072, 9), F(26081, 27))
P4 = (F(7), F(667))
POINTS = [P1, P2, P3, P4]


def on_curve(P):
    if P is None:
        return True
    x, y = P
    return y * y + y == x * x * x + A4 * x + A6


def neg(P):
    if P is None:
        return None
    x, y = P
    return (x, -y - 1)


def add(P, Q):
    """Exact group law on y^2+y=x^3+A4*x+A6."""
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and y1 + y2 + 1 == 0:
        return None
    if P == Q:
        den = 2 * y1 + 1
        assert den != 0
        lam = (3 * x1 * x1 + A4) / den
    else:
        assert x1 != x2
        lam = (y2 - y1) / (x2 - x1)
    nu = y1 - lam * x1
    x3 = lam * lam - x1 - x2
    y3 = -lam * x3 - nu - 1
    R = (x3, y3)
    assert on_curve(R)
    return R


def double_n(P, n):
    Q = P
    for _ in range(n):
        Q = add(Q, Q)
    return Q


def double_x(x):
    """Exact x-coordinate duplication using division polynomials.

    If x=N/D is reduced, then

      x(2P) = (x^4-b4*x^2-2*b6*x-b8)
              /(4*x^3+b2*x^2+2*b4*x+b6).

    The integer formula below performs only one gcd per doubling and avoids
    the much larger y-coordinate arithmetic.
    """
    N = x.numerator
    D = x.denominator
    assert D > 0
    T = (N**4 - int(B4) * N**2 * D**2
         - 2 * int(B6) * N * D**3 - int(B8) * D**4)
    S = (4 * N**3 + int(B2) * N**2 * D
         + 2 * int(B4) * N * D**2 + int(B6) * D**3)
    num = T
    den = D * S
    assert den != 0
    if den < 0:
        num = -num
        den = -den
    g = gcd(abs(num), den)
    return F(num // g, den // g)


def double_x_n(x, n):
    for _ in range(n):
        x = double_x(x)
    return x


# Intervals are pairs (lower, upper) of exact Fractions.
def iadd(X, Y):
    return (X[0] + Y[0], X[1] + Y[1])


def isub(X, Y):
    return (X[0] - Y[1], X[1] - Y[0])


def imul_nonnegative(q, X):
    assert q >= 0
    return (q * X[0], q * X[1])


def idiv_positive(X, q):
    assert q > 0
    return (X[0] / q, X[1] / q)


def log_interval_reduced(x, terms=LOG_TERMS):
    """Enclose log(x) for an exact rational 1 <= x <= 2."""
    assert F(1) <= x <= F(2)
    if x == 1:
        return (F(0), F(0))
    z = (x - 1) / (x + 1)
    z2 = z * z
    power = z
    partial = F(0)
    for n in range(terms):
        partial += power / (2 * n + 1)
        power *= z2
    lower = 2 * partial
    # The omitted positive tail is at most
    # 2*z^(2N+1) / ((2N+1)*(1-z^2)).
    tail = 2 * power / ((2 * terms + 1) * (1 - z2))
    upper = lower + tail
    return (lower, upper)


LOG2 = log_interval_reduced(F(2))


def log_integer_interval(n):
    """Rigorous rational enclosure of log(n), n a positive integer."""
    assert isinstance(n, int) and n > 0
    if n == 1:
        return (F(0), F(0))
    k = n.bit_length() - 1
    m = F(n, 1 << k)
    assert F(1) <= m < F(2)
    return iadd(imul_nonnegative(F(k), LOG2), log_interval_reduced(m))


def log_positive_rational_interval(q):
    assert q > 0
    return isub(log_integer_interval(q.numerator),
                log_integer_interval(q.denominator))


def canonical_height_interval(Q):
    """Enclose hhat(Q) using the exact x-coordinate of 2^r Q."""
    assert Q is not None
    x = double_x_n(Q[0], DOUBLINGS)
    naive_height_integer = max(abs(x.numerator), x.denominator)
    hx = log_integer_interval(naive_height_integer)
    return ((hx[0] / 2 - B_MINUS) / SCALE,
            (hx[1] / 2 + B_PLUS) / SCALE)


def determinant(M):
    """Exact determinant over Q by fraction-free-sized Gaussian steps."""
    n = len(M)
    A = [row[:] for row in M]
    det = F(1)
    for col in range(n):
        pivot = next((r for r in range(col, n) if A[r][col] != 0), None)
        if pivot is None:
            return F(0)
        if pivot != col:
            A[col], A[pivot] = A[pivot], A[col]
            det = -det
        p = A[col][col]
        det *= p
        for j in range(col, n):
            A[col][j] /= p
        for i in range(col + 1, n):
            q = A[i][col]
            if q:
                for j in range(col, n):
                    A[i][j] -= q * A[col][j]
    return det


def dec(q, digits=18):
    with localcontext() as ctx:
        ctx.prec = digits + 8
        return Decimal(q.numerator) / Decimal(q.denominator)


def print_interval(label, X):
    print(f"{label} = [{dec(X[0])}, {dec(X[1])}]")


def floor_fraction(q):
    return q.numerator // q.denominator


def ceil_fraction(q):
    return -((-q.numerator) // q.denominator)


def outward_decimal_interval(X, digits=12):
    """Enlarge X to an exact rational interval on a decimal grid."""
    D = 10 ** digits
    return (F(floor_fraction(X[0] * D), D),
            F(ceil_fraction(X[1] * D), D))


def main():
    print("============================================================")
    print("CERTIFICATE 06H: RIGOROUS HEIGHT-PAIRING LOWER BOUND")
    print("============================================================")
    print("Python version =", platform.python_version())
    print("arithmetic = exact integers/Fractions plus rational log bounds")
    print("doublings =", DOUBLINGS)
    print("Silverman lower-side safety bound =", B_MINUS)
    print("Silverman upper-side safety bound =", B_PLUS)

    assert all(on_curve(P) for P in POINTS)
    for P in POINTS:
        assert add(P, neg(P)) is None
        assert double_x(P[0]) == add(P, P)[0]
    print("exact curve membership and group-law sanity checks passed")

    # Verify the two explicit Silverman constants used in the error intervals.
    log_delta = log_integer_interval(DELTA_ABS)
    h_j = log_integer_interval(max(J_NUM, J_DEN))
    lower_magnitude = iadd(
        iadd(idiv_positive(h_j, 8), idiv_positive(log_delta, 12)),
        (F(973, 1000), F(973, 1000)),
    )
    upper_magnitude = iadd(
        idiv_positive(iadd(log_delta, h_j), 12),
        (F(107, 100), F(107, 100)),
    )
    assert lower_magnitude[1] < B_MINUS
    assert upper_magnitude[1] < B_PLUS
    print_interval("Silverman lower-side magnitude", lower_magnitude)
    print_interval("Silverman upper-side magnitude", upper_magnitude)
    print("two-sided canonical-height error constants rigorously verified")

    # Height intervals for P_i and P_i+P_j.
    hP = [canonical_height_interval(P) for P in POINTS]
    hsum = {}
    for i in range(4):
        for j in range(i + 1, 4):
            hsum[i, j] = canonical_height_interval(add(POINTS[i], POINTS[j]))

    print(f"canonical-height intervals after exact {DOUBLINGS}-fold doubling:")
    for i, X in enumerate(hP, start=1):
        print_interval(f"  hhat(P{i})", X)

    # Construct the interval height-pairing matrix.
    H = [[None for _ in range(4)] for _ in range(4)]
    for i in range(4):
        H[i][i] = hP[i]
        for j in range(i + 1, 4):
            X = idiv_positive(isub(isub(hsum[i, j], hP[i]), hP[j]), 2)
            H[i][j] = X
            H[j][i] = X

    # Replace the large exact series fractions by coarser *outward* rational
    # endpoints.  This preserves containment and makes the final static
    # Sylvester certificate small and independently checkable.
    H = [[outward_decimal_interval(H[i][j]) for j in range(4)]
         for i in range(4)]

    C = [[(H[i][j][0] + H[i][j][1]) / 2 for j in range(4)]
         for i in range(4)]
    R = [[(H[i][j][1] - H[i][j][0]) / 2 for j in range(4)]
         for i in range(4)]
    rho = max(sum(R[i][j] for j in range(4)) for i in range(4))

    print("height-pairing interval matrix (decimal display only):")
    for i in range(4):
        print("  " + "  ".join(
            f"[{dec(H[i][j][0], 12)}, {dec(H[i][j][1], 12)}]"
            for j in range(4)
        ))
    print("rigorous row-sum error rho =", dec(rho, 18))
    print("rigorous row-sum error rho (exact) =", rho)

    # Every admissible true height matrix is C+E with ||E||_2 <= rho,
    # hence it dominates A_lower = C-rho*I.  We do not need the stronger
    # Euclidean estimate A_lower >= 0.405*I.  For any positive definite A,
    #
    #   v^T A v >= v_i^2 / (A^{-1})_ii.
    #
    # Choosing i with |v_i|=max_j |v_j| gives the desired M-bound with
    # constant min_i 1/(A^{-1})_ii.  This has a much larger safety margin.
    A_lower = [[C[i][j] - (rho if i == j else 0)
                for j in range(4)] for i in range(4)]
    minors = [determinant([row[:k] for row in A_lower[:k]])
              for k in range(1, 5)]
    assert all(d > 0 for d in minors)
    print("leading principal minors of A_lower=C-rho*I:")
    for k, d in enumerate(minors, start=1):
        print(f"  D{k} = {dec(d, 18)}  (exact rational value is positive)")

    detA = minors[-1]
    inverse_diagonal = []
    reciprocal_bounds = []
    for i in range(4):
        principal_cofactor = determinant([
            [A_lower[r][c] for c in range(4) if c != i]
            for r in range(4) if r != i
        ])
        assert principal_cofactor > 0
        inv_ii = principal_cofactor / detA
        inverse_diagonal.append(inv_ii)
        reciprocal_bounds.append(detA / principal_cofactor)
    infinity_norm_constant = min(reciprocal_bounds)
    assert infinity_norm_constant > TARGET

    print("diagonal entries of A_lower^{-1}:")
    for i, q in enumerate(inverse_diagonal, start=1):
        print(f"  (A_lower^-1)_{i}{i} = {dec(q, 18)}")
    print("rigorous infinity-norm quadratic constant =",
          dec(infinity_norm_constant, 18))
    print("rigorous infinity-norm quadratic constant (exact) =",
          infinity_norm_constant)

    print("RIGOROUS CONCLUSION: hhat(sum n_i P_i) >= "
          "c*max_i|n_i|^2 with c > 0.405")
    print("RIGOROUS CONCLUSION: hhat(sum n_i P_i) >= 0.405*M^2")
    print("CERTIFICATE 06H VERIFIED: RIGOROUS HEIGHT LOWER BOUND")


if __name__ == "__main__":
    main()
