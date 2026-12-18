CERTIFICATE 08: RIGOROUS DAVID--TZANAKIS PARAMETERS
==================================================

Purpose
-------
This certificate replaces the non-rigorous Magma RealField checks of the
David--Tzanakis parameters in Certificate 02 by Arb interval proofs.
Certificate 02 remains the exact Magma certificate for the birational maps
and differential identity and supplies only independent numerical
cross-checks for the transcendental quantities.

The Python script uses exact rational/algebraic input and python-flint's Arb
midpoint-radius ball arithmetic with directed rounding. A comparison is
accepted only when the entire computed ball lies on the asserted side of the
boundary.

Files
-----

    08_david_parameters_certificate.py    self-contained source
    08_david_parameters_certificate.log   complete successful output
    08_david_parameters_README.txt         this file

There is no separate 08_david_parameters.tex file. The corresponding
mathematical text is incorporated directly into the manuscript.

Software used for the recorded run
----------------------------------

    Python       3.12.14
    python-flint 0.9.0
    FLINT        3.6.0

Reproduction
------------

On a system with Python 3, create an isolated environment and install the
recorded python-flint release:

    python3 -m venv cert08-venv
    cert08-venv/bin/python -m pip install python-flint==0.9.0
    cert08-venv/bin/python 08_david_parameters_certificate.py

The final line must be

    CERTIFICATE 08 VERIFIED: RIGOROUS DAVID PARAMETERS AND INITIAL BOUND

Mathematical input
------------------

The curve is

    E: y^2+y=x^3-10713*x+520204.

After Y=y+1/2 it has short form

    Y^2=x^3-10713*x+2080817/4.

The certificate implements the choices in Theorem 5 of Tzanakis:

    D=3, k=5, mathcal(E)=e, A0=51, A1=...=A5=34.

The formulae for the periods, admissibility conditions, small-N alternative,
and constants c4,c5,c6 are those on pp. 188--189 of:

    N. Tzanakis, Solving elliptic Diophantine equations by estimating linear
    forms in elliptic logarithms: the case of quartic equations,
    Acta Arith. 75 (1996), 165--190.
    https://matwbn.icm.edu.pl/ksiazki/aa/aa75/aa7525.pdf

Normalization
-------------

The manuscript and Certificates 03 and 07 use the invariant differential

    dx/(2Y)

and write the corresponding period and elliptic logarithms as omega and ui.
Tzanakis uses dx/Y. Hence his period and logarithms are

    omega_T = 2*omega,
    ui_T    = 2*ui,

and Theorem 5 is applied to

    Lambda(P) = 2*L(P).

The normalized quantities phi(Q)=u(Q)/omega are unchanged, so the period and
point admissibility parameters are unaffected. The factor 2 contributes
log(2) when the David lower bound is compared with the upper bound for L(P).
The endpoint denominator certified by the final source must therefore be

    0.81*M0^2 - 16 - log(2).

Do not distribute this README with an older Certificate 08 source or log using
the denominator 0.81*M0^2-16.

What is certified
-----------------

1. The cubic has one certified real root and one conjugate pair. AGM formulas
   and Carlson R_F integrals give rigorous balls for the periods and the five
   normalized elliptic logarithms.

2. The period parameter is in (16.712,16.713), hence is below A0=51. The five
   point-period parameters are all below 34.

3. The exact projective-height integers give

       h_E=log(559565271994368) in (33.958,33.959).

   Exact algebraic checks and a rigorous one-sided Silverman estimate give
   canonical-height upper bounds below 34 for P1,...,P4,Q0.

4. Every factor in the upper admissibility condition for mathcal(E)=e is
   proved greater than 1. Thus both the lower and upper conditions on
   mathcal(E) hold.

5. Direct Arb evaluation of Tzanakis's exact formula proves

       c4 < 5.41*10^218,
       c5 < 2.099,
       c6 < 36.099.

6. All thresholds in the small-N alternative are below 10^41. In particular,
   exp(e*h_E)<10^41, exp(A0/D)<10^8, exp(Ai/D)<10^8, and the coefficient
   denominators are 1.

7. At M0=2*10^116, using the conservative decimal upper constants appearing
   in the manuscript and N<=5M, the corrected certificate proves

       0.993 <
         5.41*10^218 (log(5*M0)+2.099)
         (log(log(5*M0))+36.099)^7
         /(0.81*M0^2-16-log(2))
       < 0.994.

   It also proves that the logarithmic derivative of the numerator at M0 is
   below 0.005. Both positive summands in that derivative decrease for
   M>=M0, whereas the logarithmic derivative of

       0.81*M^2-16-log(2)

   is greater than 2. This supplies the monotonicity step used to deduce
   M<M0.

Division of responsibilities
----------------------------

    Certificate 02: exact birational maps and differential identity; its
                    RealField output is only a numerical cross-check.
    Certificate 06H: rigorous lower bound for the Neron--Tate height form.
    Certificate 07: rigorous real period, elliptic logarithms, and both sets
                    of nearest-integer rounding containments.
    Certificate 08: rigorous David--Tzanakis parameters and initial bound.

The successful run terminates with

    CERTIFICATE 08 VERIFIED: RIGOROUS DAVID PARAMETERS AND INITIAL BOUND




