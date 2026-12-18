# Computational certificates for the elliptic obstruction

Companion to [*Antichain polynomials of products of chains and minuscule posets*](https://arxiv.org/abs/2609.28983) by Xi Chen, Yuxian Dong and Sihao Tang.

These files support the Diophantine step in the classification for the folded family. The curve is

$$y^2+y=x^3-10713x+520204.$$

The proof and definitions appear in [Appendix B of the preprint](https://arxiv.org/pdf/2609.28983v1#page=60). The [technical guide](README.txt) documents the normalization of elliptic logarithms, dependencies, bounds and expected terminal messages. See also the [revision notes](REVISION_NOTES.txt).

## What to verify

The rows follow the mathematical dependencies. Each numbered source has a matching log in this directory.

| Certificate | Check |
| --- | --- |
| [01A](01A_mordell_weil_group_only.m), [01B](01B_ultra_short_exact_check.m) | Full Mordell–Weil group and the change of basis with determinant −1 |
| [02](02_maps_height_david.m) | Birational maps, differential and numerical checks |
| [06H](06_height_matrix_certificate.py) | Exact lower bound for the height pairing |
| [08](08_david_parameters_certificate.py) | Interval bounds on David’s parameters and the initial bound |
| [07](07_real_period_elliptic_logs_certificate.py) | Period, elliptic logarithms and certified rounding at both lattice scales |
| [03](03_first_lll.m), [04](04_second_lll.m) | Exact closest-vector calculations reducing the coefficient bound to 36 and then 7 |
| [05](05_exact_enumeration.m) | All 50,625 vectors in the final box, including separate handling of zero. The [log](05_exact_enumeration.log) reports no target solutions. |

## Reproduce the calculations

Check file integrity before running anything. From the repository root on a system with GNU coreutils, run `sha256sum -c SHA256SUMS.txt`. Keep the supplied logs and write any fresh results elsewhere. The revision verifier reads the supplied 03 log.

**Magma.** Run each complete `.m` file in a fresh Magma session, for example `magma 01A_mordell_weil_group_only.m`. The recorded versions are 2.29-9 for 01A, 01B, 04 and 05, and 2.29-10 for 02 and 03. Leave the unconditional settings in 01A unchanged. The GRH suggestion printed by Magma is a warning. Check both proof flags. Certificate 01B uses the generators in the supplied 01A log. If a fresh run chooses other generators, verify the basis change for those generators separately.

**Python.** The numbered Python logs record Python 3.12.14. Certificate 06H uses the standard library. Certificates 07 and 08 and the revision verifier use python-flint 0.9.0 with FLINT 3.6.0. The separate revision log records Python 3.14.6. Run with assertions enabled.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install python-flint==0.9.0
.venv/bin/python 06_height_matrix_certificate.py
.venv/bin/python 08_david_parameters_certificate.py
.venv/bin/python 07_real_period_elliptic_logs_certificate.py
.venv/bin/python verify_revision.py
```

On Windows use `.venv\Scripts\python.exe` in place of `.venv/bin/python`. Compare assertions, bounds and final messages with Sections 6–8 of the [technical guide](README.txt). The [revision verifier](verify_revision.py) checks selected quantities from 02 and 03. A full verification also requires the Magma runs and the rigorous arithmetic in 06H, 07 and 08.

## Provenance and citation

The original suite contains 26 files. Its 25 manifest entries matched before packaging. For public distribution, the first line of `verify_revision.log` was removed because the IDE launch command exposed local account and directory names. The calculation output is unchanged. The public manifest covers the distributed files apart from itself, including this guide, citation metadata and the Git line-ending rule. All scripts and numbered logs retain their original bytes.

| Original artifact | SHA-256 |
| --- | --- |
| Source ZIP | `af6cc9a300f3d3dc33654558baa268638f3539887df30a2d53ab1c3df97f25cd` |
| Original manifest | `e5f747a4a4f7cae1137dcb7d9b0e5181e659e42daf0ac054319a013649c35795` |
| Original revision log | `3999dd1d83855a1127a8c7530308bf2ba95b5ee88a1a5ea139fbf7c407e31909` |

Please cite the paper and identify the exact release or commit used for the computations. See [CITATION.cff](CITATION.cff).
