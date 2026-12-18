RIGOROUS REAL-PERIOD AND ELLIPTIC-LOGARITHM CERTIFICATE
=======================================================

Files
-----

  07_real_period_elliptic_logs_certificate.py
  07_real_period_elliptic_logs_certificate.log

Dependency and run command
--------------------------

The recorded run used Python 3.12.14, python-flint 0.9.0, and FLINT 3.6.0.
Install the Python binding and run the certificate with

  python3 -m pip install python-flint==0.9.0
  python3 07_real_period_elliptic_logs_certificate.py \
      > 07_real_period_elliptic_logs_certificate.log

The script sets the Arb working precision to 750 decimal digits and uses a
single thread.

Objects certified
-----------------

The curve is

  E : y^2 + y = x^3 - 10713*x + 520204.

Writing Y=y+1/2 gives

  Y^2 = f(x) = x^3 - 10713*x + 2080817/4.

Let xi be the unique real root of f and let zeta,zeta_bar be its two nonreal
roots.  Carlson's symmetric elliptic integral gives

  I(x) = R_F(x-xi,x-zeta,x-zeta_bar)
       = integral_x^infinity dt/(2*sqrt(f(t))),

and hence the least positive real period is

  omega = 2*R_F(0,xi-zeta,xi-zeta_bar).

For a real point P=(x,y), put Y=y+1/2.  With the elliptic logarithm normalized
to [0,omega), the chosen real branch is

  u(P) = I(x)          if Y<0,
  u(P) = omega-I(x)    if Y>0.

This gives u1,...,u4 for the four rational Mordell--Weil basis points.  For u0,
the script isolates the unique root a in (6,7) of

  a^3-6*a^2-6*a-3/2=0

and evaluates the same formula at

  Q0 = ((5484+8507*a)/(51+5*a),
        (-2361-34477*a+41646*a^2)/(51+5*a)).

Before numerical evaluation, the curve equation for Q0 is verified exactly by
clearing denominators and reducing the resulting polynomial modulo the minimal
polynomial of a.

Why the calculation is rigorous
--------------------------------

1. The two cubic polynomials and the four rational points are represented
   exactly over QQ.
2. FLINT isolates all polynomial roots in certified Arb complex balls.
3. Arb evaluates Carlson R_F and every subsequent arithmetic operation with
   directed midpoint-radius ball arithmetic.
4. The signs selecting the real branches, the inequalities 0<u_i<omega, and
   0.61<omega<0.62 are checked by interval comparisons.
5. For every z in {u1,u2,u3,u4,omega,u0}, and for both C=10^14 and C=10^590,
   the script constructs an Arb ball X_z containing C*z.  If r_z is the
   integer printed by the script, it verifies

       X_z is contained in (r_z-1/2,r_z+1/2).

   Thus every nearest-integer rounding used in the two elliptic-logarithm
   lattices is uniquely determined.
6. The resulting six integers are compared exactly with the integers used in
   Magma Certificates 03 and 04.

Numerical separation from the rounding boundaries
--------------------------------------------------

For C=10^14, every certified scaled ball is more than 0.19 from either
half-integer boundary.

For C=10^590, the smallest certified distance from a half-integer boundary is
more than

  0.01703516239312192970,

while the largest scaled-ball radius is less than

  2.7 * 10^(-160).

These are rigorous interval inequalities, not a comparison of two floating-
point computations.  Once the six rounded integers have been fixed, the
lattice bases, target vectors, closest-vector calculations, and squared
distances in Certificates 03 and 04 are exact integer computations.

The successful run ends with

  CERTIFICATE 07 VERIFIED: REAL PERIOD AND FIVE REAL ELLIPTIC LOGARITHMS
