CERTIFICATE 06H: RIGOROUS HEIGHT-PAIRING LOWER BOUND
===================================================

Purpose
-------
This certificate gives a rigorous lower bound for the Neron--Tate quadratic
form attached to

    P1 = (1561/100, -597809/1000),
    P2 = (889/25,   -53713/125),
    P3 = (1072/9,    26081/27),
    P4 = (7,          667)

on

    E: y^2+y=x^3-10713*x+520204.

It uses exact rational elliptic-curve arithmetic and rigorous rational bounds
for every logarithm. It does not rely on a floating-point eigenvalue or on a
finite-precision HeightPairingMatrix computation.

Files
-----

    06_height_matrix_certificate.py       self-contained source
    06_height_matrix_certificate.log      complete successful output
    06_height_matrix_certificate_README.txt

Software used for the recorded run
----------------------------------

    Python 3.12.14

No third-party Python package is required.

Reproduction
------------

Run

    python3 06_height_matrix_certificate.py

The final line must be

    CERTIFICATE 06H VERIFIED: RIGOROUS HEIGHT LOWER BOUND

What is certified
-----------------

For each point

    R in {P1,P2,P3,P4} union {Pi+Pj: 1<=i<j<=4},

the script computes x(16R) exactly. The two-sided Silverman estimate gives a
rational interval for hhat(R). These ten intervals give a rational interval
matrix for the canonical-height quadratic form

    hhat(n1*P1+...+n4*P4) = n^T H n.

Let C be its midpoint matrix and let R=(R_ij) be its radius matrix. The script
computes the exact row-sum error

    rho = max_i sum_j R_ij
        = 85937500001/500000000000.

It then puts A=C-rho*I and verifies by exact rational arithmetic that all
leading principal minors of A are positive. Thus A is positive definite and
H>=A as quadratic forms.

The exact infinity-norm quadratic constant is

    min_i 1/(A^(-1))_ii
      = 14651501224055023859638974109804626579833246124527
        /35049496995026167487783130968596493901000000000000
      = 0.4180231524045609272...
      > 0.405.

Therefore

    hhat(n1*P1+n2*P2+n3*P3+n4*P4) >= 0.405*M^2,
    M=max_i |n_i|.

HeightPairingMatrix convention
------------------------------

Earlier drafts attempted to read the desired inequality directly from
Magma's HeightPairingMatrix output. In Magma's convention the diagonal
entries are 2*hhat(P_i), so that argument did not by itself prove the required
bound. The current Certificate 02 intentionally omits the height-pairing
matrix. Certificate 06H works directly with the canonical-height quadratic
form and supplies the rigorous bound independently.

The successful run terminates with

    CERTIFICATE 06H VERIFIED: RIGOROUS HEIGHT LOWER BOUND




