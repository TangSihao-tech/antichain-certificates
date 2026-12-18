COMPUTATIONAL CERTIFICATE FOR THE ELLIPTIC OBSTRUCTION
=====================================================

Archive version: complete current suite through Certificate 08
README revision: synchronized current 02/03 Magma reruns, normalization,
                 log provenance, and SHA-256 manifest
Revised: 2026-09-16


1. PURPOSE AND SCOPE
--------------------

This archive supplies the computational certificates used in the proof of
the elliptic obstruction lemma for

    E: y^2 + y = x^3 - 10713*x + 520204.

The package contains six Magma scripts with their corresponding current logs
(Certificates 01A, 01B, 02, 03, 04, and 05), three Python certificates with
current logs (Certificates 06H, 07, and 08), an independent Python revision
verifier, three certificate-specific README files, revision notes, and a
SHA-256 manifest. Certificate 06H is implemented by
06_height_matrix_certificate.py; the suffix H is a certificate label and is
not part of the filename.

RUN STATUS (2026-09-16)
  01A, 01B, 04, 05: accompanying Magma sources/logs retained and complete.
  02, 03: corrected Magma sources rerun successfully; the root .log files are
          the fresh complete outputs of those revised sources.
  06H, 07, 08: Python sources rerun successfully; the root logs are current.
  verify_revision.py: independent Python/Arb check of the additional exact
          inequalities and corrected David endpoint. It is supplementary and
          is not a substitute for the full Magma runs of 02 or 03.

In particular, the current 02 log explicitly records

    David endpoint denominator convention = 0.81*M0^2 - 16 - log(2)

and the current 03 log explicitly records

    exact lower bound delta_first > 7*10^117 verified = true
    exact final comparison for M < 37 verified = true.

The certificates verify, in logical order:

  * the full Mordell--Weil group and the stated Mordell--Weil basis;
  * the birational maps and differential identity;
  * the rigorous lower bound for the Neron--Tate height pairing;
  * the rigorous David--Tzanakis parameters and initial bound;
  * the real period, five real elliptic logarithms, and both sets of rigorous
    nearest-integer rounding containments;
  * the two exact integral-lattice closest-vector reductions;
  * the final exhaustive exact enumeration of all vectors in [-7,7]^4.

The nine numbered certificate scripts are self-contained. The additional
verify_revision.py gives an independent check of the revised 02/03 constants
and exact inequalities. It does not replace the full Mordell--Weil,
transcendental, or closest-vector computations.


2. NORMALIZATION USED IN THE DAVID--TZANAKIS STEP
-------------------------------------------------

The manuscript and Certificates 03 and 07 use the invariant differential

    dx/(2Y)

on the short model

    Y^2 = x^3 - 10713*x + 2080817/4.

Their real period and elliptic logarithms are denoted by

    omega, u1, u2, u3, u4, u0.

Tzanakis uses the doubled differential dx/Y. Accordingly, the period and
elliptic logarithms in Tzanakis's convention are

    omega_T = 2*omega,
    ui_T    = 2*ui,

and the linear form to which Tzanakis's Theorem 5 is applied is

    Lambda(P) = 2*L(P).

The normalized values phi(Q)=u(Q)/omega are unchanged by this simultaneous
rescaling. Thus the admissibility parameters A0=51 and A1=...=A5=34 are
unchanged. The factor 2 affects only the comparison of the David lower bound
with the upper bound for L(P). The corrected endpoint denominator is

    0.81*M0^2 - 16 - log(2).

The current Certificate 02 source and log, Certificate 08 source and log, and
verify_revision.py all use and verify this corrected normalization.


3. SOFTWARE AND REPRODUCIBILITY
-------------------------------

Magma calculations
~~~~~~~~~~~~~~~~~~

The Magma scripts may be run with the official online calculator:

    https://magma.maths.usyd.edu.au/calc/

The accompanying logs record the Magma versions used for the recorded runs:

    Certificates 01A, 01B, 04, 05: Magma 2.29-9
    Certificates 02, 03:           Magma 2.29-10

The warning printed during Certificate 01A mentions that a GRH-dependent
class-group option is available. The scripts never call

    SetClassGroupBounds("GRH");

and no GRH-dependent class-group bound is used or claimed.

Python calculations
~~~~~~~~~~~~~~~~~~~

The Python certificate logs record

    Python       3.12.14
    python-flint 0.9.0       (Certificates 07 and 08)
    FLINT        3.6.0       (Certificates 07 and 08)

Certificate 06H uses only the Python standard library, exact integers,
fractions.Fraction, and rigorously proved rational logarithm bounds.
Certificates 07 and 08 use python-flint's Arb midpoint-radius ball arithmetic
with directed rounding. The independent revision verifier also uses
python-flint/Arb.

One possible reproduction setup is

    python3 -m venv certificate-venv
    certificate-venv/bin/python -m pip install python-flint==0.9.0
    certificate-venv/bin/python 06_height_matrix_certificate.py
    certificate-venv/bin/python 07_real_period_elliptic_logs_certificate.py
    certificate-venv/bin/python 08_david_parameters_certificate.py
    certificate-venv/bin/python verify_revision.py

On Windows, replace the executable path above by the corresponding path in
certificate-venv/Scripts.


4. FILE INVENTORY
-----------------

Magma sources and logs
~~~~~~~~~~~~~~~~~~~~~~

    01A_mordell_weil_group_only.m
    01A_mordell_weil_group_only.log

    01B_ultra_short_exact_check.m
    01B_ultra_short_exact_check.log

    02_maps_height_david.m
    02_maps_height_david.log

    03_first_lll.m
    03_first_lll.log

    04_second_lll.m
    04_second_lll.log

    05_exact_enumeration.m
    05_exact_enumeration.log

Python sources, logs, and certificate-specific documentation
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

    06_height_matrix_certificate.py
    06_height_matrix_certificate.log
    06_height_matrix_certificate_README.txt

    07_real_period_elliptic_logs_certificate.py
    07_real_period_elliptic_logs_certificate.log
    07_real_period_elliptic_logs_README.txt

    08_david_parameters_certificate.py
    08_david_parameters_certificate.log
    08_david_parameters_README.txt

Independent revision verification
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

    verify_revision.py
    verify_revision.log

Archive-wide documentation
~~~~~~~~~~~~~~~~~~~~~~~~~~

    README.txt
    REVISION_NOTES.txt
    SHA256SUMS.txt

There is no separate 08_david_parameters.tex file in this inventory. The
corresponding mathematical explanation is incorporated directly into the
manuscript and this README.


5. CERTIFICATE RESPONSIBILITIES
-------------------------------

Certificate 01A: full Mordell--Weil group
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Source:

    01A_mordell_weil_group_only.m

This Magma script verifies that E(Q) has trivial torsion and that its free
part has rank 4. The returned rank and saturation proof flags are asserted to
be true. It prints the four Magma-selected generators used by Certificate
01B.

Required final line:

    CERTIFICATE 01A VERIFIED: FULL MORDELL-WEIL GROUP


Certificate 01B: identification of the stated basis
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Source:

    01B_ultra_short_exact_check.m

Using exact rational elliptic-curve arithmetic, this script verifies the
relations between the four generators in the accompanying Certificate 01A run
and the paper's points

    P1 = (1561/100, -597809/1000),
    P2 = (889/25,   -53713/125),
    P3 = (1072/9,    26081/27),
    P4 = (7,          667).

The asserted change-of-basis matrix is

    [ 0 -1  1  1]
    [ 0  0  0 -1]
    [ 1  0 -1  0]
    [ 0  1  0  0]

and its determinant is -1. Thus P1,...,P4 form the same Z-basis.

Magma's selected generators may depend on the random seed. Certificate 01B is
deliberately tied to the generators printed in the accompanying 01A log.

Required final line:

    CERTIFICATE 01B VERIFIED: STATED POINTS FORM THE SAME BASIS


Certificate 02: exact maps and numerical cross-checks
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Source:

    02_maps_height_david.m

This Magma script verifies exactly, in rational-function fields, the forward
birational map, inverse birational map, and differential identity. It also
checks the defining equation of Q0 exactly over its cubic number field.

The script additionally prints finite-precision RealField cross-checks for
h_E, the periods, the five point-period parameters, and the David constants.
It deliberately does not use Magma's HeightPairingMatrix output to certify the
height lower bound. Ordinary RealField calculations are not interval
arithmetic and are not used as rigorous proofs of the transcendental
inequalities. The rigorous results are supplied by Certificate 06H (height
lower bound), Certificate 07 (periods, elliptic logarithms, and roundings),
and Certificate 08 (David--Tzanakis parameters and initial bound).

The current log is the fresh output of the revised source and explicitly
records the corrected denominator convention with -log(2).

Required final line:

    CERTIFICATE 02 VERIFIED: MAPS AND DAVID PARAMETERS


Certificate 06H: rigorous Neron--Tate height lower bound
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Source:

    06_height_matrix_certificate.py

This certificate uses exact elliptic-curve group arithmetic, exact rational
intervals, and rigorously proved rational logarithm bounds. It proves

    hhat(n1*P1 + ... + n4*P4) >= 0.405*max_i(|ni|)^2.

It does not infer this inequality from a finite-precision
HeightPairingMatrix output.

Required final line:

    CERTIFICATE 06H VERIFIED: RIGOROUS HEIGHT LOWER BOUND


Certificate 08: rigorous David--Tzanakis initial bound
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Source:

    08_david_parameters_certificate.py

Starting from exact rational and algebraic data, this Arb certificate verifies
all numerical and admissibility inequalities used with

    D=3, k=5, mathcal(E)=e, A0=51, A1=...=A5=34.

In particular, it rigorously proves

    h_E < 34,
    period parameter < 51,
    all five point-period parameters < 34,
    all five required canonical heights < 34,
    c4 < 5.41*10^218,
    c5 < 2.099,
    c6 < 36.099,
    every small-N threshold < 10^41,

and, for M0=2*10^116, it evaluates the corrected ratio

       5.41*10^218 (log(5*M0)+2.099)
       (log(log(5*M0))+36.099)^7
    -------------------------------------------------
            0.81*M0^2 - 16 - log(2)

and proves that it lies strictly between 0.993 and 0.994. It also proves that
the logarithmic derivative of the numerator is below 0.005 at M0. Together
with the analytic monotonicity argument in the manuscript, this gives

    M < 2*10^116.

Required final line:

    CERTIFICATE 08 VERIFIED: RIGOROUS DAVID PARAMETERS AND INITIAL BOUND


Certificate 07: rigorous periods, elliptic logarithms, and roundings
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Source:

    07_real_period_elliptic_logs_certificate.py

This certificate isolates the roots of the exact curve polynomial and the
minimal polynomial defining Q0. It evaluates Carlson symmetric elliptic
integrals with Arb directed rounding and constructs certified balls for

    u1, u2, u3, u4, omega, u0.

For each of the two lattice scales C=10^14 and C=10^590, it proves

    C*I_z is contained in (r_z-1/2, r_z+1/2)

for every z in {u1,u2,u3,u4,omega,u0}, and it checks that the resulting
integers agree entry by entry with the lattice data in Certificates 04 and 03,
respectively. Thus every nearest-integer rounding used in the two lattices is
uniquely determined.

Required final line:

    CERTIFICATE 07 VERIFIED: REAL PERIOD AND FIVE REAL ELLIPTIC LOGARITHMS


Certificate 03: first exact lattice/CVP reduction
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Source:

    03_first_lll.m

This script recomputes the rounded elliptic-logarithm data at 700 and 750
decimal digits as an independent finite-precision cross-check. It then uses
the rigorously fixed integers from Certificate 07 to construct the exact
integer lattice.

After the integers are fixed, the lattice basis, target, closest-vector
calculation, squared distance, and threshold comparison are exact. The script
uses

    d1^2 > 20*M0^2 + 8*M0 + 1,
    delta1 = sqrt(d1^2 - 4*M0^2) - (4*M0 + 1),

and additionally asserts, using integer arithmetic,

    d1^2 - 4*M0^2 > (7*10^117 + 4*M0 + 1)^2.

Thus delta1 > 7*10^117. Using log(10)<2.303 and log(7)>1.94, the remaining
comparison is checked in Q:

    473*(2303/1000) + 16 - 194/100 = 1103.379 < (81/100)*37^2.

This gives M<37, hence M<=36. The current 03 log is the fresh complete output
of this revised script and contains both new exact-verification messages.
verify_revision.py independently checks the same integer/rational comparisons
and the two logarithm inequalities.

Required final lines:

    FIRST REDUCTION VERIFIED: M <= 36
    CERTIFICATE 03 VERIFIED: FIRST LLL/CVP REDUCTION


Certificate 04: second exact lattice/CVP reduction
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Source:

    04_second_lll.m

This script recomputes the rounded data at 100 and 150 decimal digits as an
independent finite-precision cross-check. It then uses the rigorously fixed
integers from Certificate 07. The exact closest vector has squared distance

    d2^2 = 116890.

The script verifies

    d2^2 > 20*36^2 + 8*36 + 1,
    delta2 = sqrt(116890 - 4*36^2) - (4*36 + 1),

and proves M<=7.

Required final lines:

    SECOND REDUCTION VERIFIED: M <= 7
    CERTIFICATE 04 VERIFIED: SECOND LLL/CVP REDUCTION


Certificate 05: final exact enumeration
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Source:

    05_exact_enumeration.m

This script enumerates all 15^4=50625 vectors in [-7,7]^4 using exact
rational elliptic-curve arithmetic. It handles the zero vector separately,
finds the two ordinary integral inverse images

    (m,s) = (1,-2), (0,-4),

records two points at which the inverse-map denominator vanishes, and proves
that no point satisfies

    m>=7 and 6*m<s<7*m.

Required output includes:

    number checked = 50625
    number of target points = 0
    CERTIFICATE 05 VERIFIED: NO TARGET INTEGER SOLUTIONS


6. RECOMMENDED VERIFICATION ORDER
---------------------------------

For the mathematical dependency chain, use the following order:

    01A -> 01B -> 02 -> 06H -> 08 -> 07 -> 03 -> 04 -> 05.

The order of 07 and 08 may be interchanged computationally, since each is
self-contained. The order above places the initial David bound before the two
lattice reductions and the rigorous rounding certificate immediately before
the reductions that use its integers.

For each Magma source:

  1. Run the complete source without changing the constants.
  2. Confirm that no assertion fails and no runtime error occurs.
  3. Compare the main printed values and final verification line with the
     corresponding root .log file.

For each Python source:

  1. Run it with the dependencies listed in Section 3.
  2. Confirm that no Python assertion fails.
  3. Compare the final verification line with the corresponding root log.

Line wrapping, whitespace, warning placement, and the particular generators
selected by Magma in a fresh 01A run may differ. The asserted mathematical
conditions and required final lines are the relevant checks.


7. EXACT, INTERVAL, AND FINITE-PRECISION ROLES
---------------------------------------------

Exact arithmetic:

    01A                    Mordell--Weil structure and saturation proof
    01B                    rational elliptic-curve identities
    02                     rational-function maps and differential identity
    03, 04                 integer lattices and closest-vector distances after
                           the rounded integers have been fixed
    05                     exhaustive rational enumeration
    06H                    integers, Fractions, and rational log bounds

Rigorous interval/ball arithmetic:

    07                     periods, elliptic logarithms, rounding containments
    08                     David--Tzanakis parameters and initial bound

Finite-precision cross-checks only:

    02                     Magma period/point-parameter/David output
    03, 04                 two-working-precision stability and displayed
                           half-integer margins; strict rounding proof is 07

No statement in the manuscript or supplementary documentation should describe
an ordinary Magma RealField calculation as outward-rounded or as certified
interval arithmetic.


8. REQUIRED FINAL MESSAGES
--------------------------

The certificate scripts use the following successful final messages:

    CERTIFICATE 01A VERIFIED: FULL MORDELL-WEIL GROUP
    CERTIFICATE 01B VERIFIED: STATED POINTS FORM THE SAME BASIS
    CERTIFICATE 02 VERIFIED: MAPS AND DAVID PARAMETERS
    CERTIFICATE 03 VERIFIED: FIRST LLL/CVP REDUCTION
    CERTIFICATE 04 VERIFIED: SECOND LLL/CVP REDUCTION
    CERTIFICATE 05 VERIFIED: NO TARGET INTEGER SOLUTIONS
    CERTIFICATE 06H VERIFIED: RIGOROUS HEIGHT LOWER BOUND
    CERTIFICATE 07 VERIFIED: REAL PERIOD AND FIVE REAL ELLIPTIC LOGARITHMS
    CERTIFICATE 08 VERIFIED: RIGOROUS DAVID PARAMETERS AND INITIAL BOUND


9. INTEGRITY
------------

SHA-256 hashes of all distributed files, including the current 02/03 sources
and logs, the revision verifier and notes, and this master README, are stored
in

    SHA256SUMS.txt

The manifest intentionally does not hash itself. On a system providing
sha256sum, verify the archive contents with

    sha256sum -c SHA256SUMS.txt

The hashes must be regenerated after every change to a source, log, or README.
A valid checksum proves file integrity, not that a calculation has been
executed.
