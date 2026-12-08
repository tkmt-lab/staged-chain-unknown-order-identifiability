# Reproducing the sharp order for one and five infection states

For every common known population $N>0$, order 18 is the least highest derivative order that determines the analytic output germ for a one-state model paired with a five-state model. Derivatives include order zero and use the same physical time on both sides. Version 1.1.0 established the interval from 18 to 42. Its nine extension jobs included the lower witness and the order-42 algebra and projection checks. This check reuses the lower witness, compares two cyclic-realization calculations, and checks the finite algebra behind the two branches of the sharp upper bound.

## Run the bounded checks

Start in `extensions/sharp15/` with these three files beside this guide. The SHA256 values identify the exact distribution bytes. The launcher checks the source revision recorded in `input_revision` before extracting the archive.

| File | Bytes | SHA256 |
|---|---:|---|
| [replay.py](replay.py) | 8,334 | `24790d0b859037c4262ca79d0fe376793aa1aa0f09c871032ae41ca99582c2d0` |
| [INVENTORY.json](INVENTORY.json) | 21,353 | `e68487d99e7a9d2bcc5656fe05995ea0165883e66c25434a3dc53c47adb1efe7` |
| [evidence.tar.gz](evidence.tar.gz) | 934,837 | `bc9a396eb2f9b39489cdf970b9e14c8f67b9c1eb2f88b97ae781caccbcfbe7bf` |

Use Linux with Python 3.12.14, mpmath 1.3.0 and SymPy 1.14.0. The computation runs offline. With assertions enabled, run in Bash.

```bash
sha256sum -c <<'SUMS'
24790d0b859037c4262ca79d0fe376793aa1aa0f09c871032ae41ca99582c2d0  replay.py
e68487d99e7a9d2bcc5656fe05995ea0165883e66c25434a3dc53c47adb1efe7  INVENTORY.json
bc9a396eb2f9b39489cdf970b9e14c8f67b9c1eb2f88b97ae781caccbcfbe7bf  evidence.tar.gz
SUMS
```

After all three files report `OK`, run the launcher in the same directory.

```bash
work=$(mktemp -d)
python3 -B replay.py "$work/evidence"
```

Supply a new output path on every attempt. The runner creates it, verifies the archive and all 37 member sizes and hashes, then runs one checker at a time with one numerical thread. Two historical checkers set hard virtual address-space limits of 8 and 7 GiB. They require an inherited hard address-space limit of at least 8 GiB, and the first sets its CPU limit to 7,200 s. A job-level memory limit can be applied independently. Keep the output through the last four lines reporting the decimal-center residuals. Success is exit code 0. With the listed versions, stdout consists of 16 LF-terminated lines (1,051 bytes), SHA256 `e854662a943c2edeac0d9d01d1d3406c136532e9a9f71f90cebda79cbdcfcfbc`.

Paths below start at `$work/evidence/`. They refer to extracted files. The inventory identifies each source by a descriptive label and digest. The launcher keeps the extracted evidence intact. Under `programs/` it creates working copies with the witness and polynomial input directories set to the names below. The optional projection driver uses the same polynomial directory and its four original checksums.

## Witness

At population 100, `witness-certificate/independent.py` starts from the model sheet and the candidate. It encloses a contraction on the box of radius 10⁻¹¹⁰ and uses the same isolated root for the polynomial, poles and positive realization. Three real poles and a conjugate pair give a five-state realization containing a three-state cycle. The 75 records, including binary interval endpoints for the rank and positivity checks, must match `stage1-results.json` under the key `checks`. The order-18 difference is in (−1.743, −1.742) × 10³². The fixed-grid checker in `cyclic-witness/check_cycle.py` also reproduces its frozen `evidence/replay/CHECK.json` in the generated `$work/evidence/cycle.json`. Ignore only the top-level fields `start`, `end`, `seconds` and `rss_KiB` in that comparison.

The exact equalities through order 17 follow from thirteen residual equations and the monic recurrence at the root. Low-order intervals containing zero are a consistency check. Scaling all states and outputs by $N/100$ and dividing both infection rates by that factor multiplies each derivative difference by $N/100$. This preserves the first unequal order and its sign. The archive includes the proof in `witness-certificate/ARGUMENT.md`.

## Equal initial susceptibility

At order 18, `equal-susceptibility-matrix/check.py` regenerates the 14 × 6 entries and their sign certificate. Its stdout must equal the adjacent `CHECK.json` byte for byte (SHA256 `ec37d82ce22c106cfd57d2d135be61d10b6250ddfc8746c172d5213f3618fce4`). The identity $2L(1)-3L(2)+L(4)=0$ gives the obstruction $p_5(13824u^4+12960u^3+3732480u)=0$, where $u=-k>0$.

At order 17, `equal-susceptibility-order17/check.py` annihilates the lower columns and checks the top polynomial against its derivative. The five rows print operator orders 1, 2, 4, 7 and 11, each with monic gcd 1. Squaring each polynomial gives a repeated-root control. The branch proof in the adjacent `ARGUMENT.md` uses the 13 vanishing rows to force a repeated root if the residual polynomial is nonzero. Once it vanishes, matching initial values and uniqueness of the feedback equations give identical germs. This establishes sufficiency at order 17 on this branch. Its minimum remains open.

## Unequal initial susceptibility

The files for this branch are under `unequal-susceptibility-hne0/`. The argument in `REDUCTION.md` takes agreement through order 18 to fourteen derivative rows with a common kernel. At order 17 there are thirteen rows. The extra row supplies the fourth necessary equation.

| Step | Input and expected result |
|---|---|
| Determinant and three derivatives | From the four coefficient files in `contact-polynomials/`, `check_reduction.py` compares the ordinary-time determinant on 30,186 unisolvent nodes and checks all coefficients of the three successive derivatives under $W$. |
| Projection record | From the two saved Newton polygons and local contributions in `RESULT.json`, recover outer degree 1,374,408 and orders 62,354 at 0 and 384,854 at −1. The replay compares all three with the saved modular record and checks the CRT bit margin. |
| Lifts of the stored fibers | `match_lifts.py` verifies exact rational divisions and matches the saved triangular lifts in the residue fields. At each point the Jacobian in $(h,k)$ and $Wt$ are units. The first nonzero $W$ derivative occurs at orders 4 through 9 at 36, 25, 16, 9, 4 and 1 geometric points respectively (91 in total). |

The global exclusion uses the degree and boundary-unit arguments in `ELIMINATION.md` to exhaust the classes to which a characteristic-zero solution can reduce. Every listed class has residue $t=0$. Along its unique local curve $F_3$ is a positive power of $t$ times a unit, excluding a nonzero lift. Together with the transfer from analytic contact to four equations, this excludes order-18 agreement on the admissible interior $h>-1$, $h\ne0$, $k<0$, $t>0$. The upper bound includes nonminimal realizations.

The last four lines evaluate the rational decimal center of the witness. The diagnostic is the absolute polynomial value divided by the sum of absolute monomial values.

| Polynomial | $t=r/(1+h)$ | Control $t=r$ |
|---|---:|---:|
| F0 | 9.243256e-186 | 4.022415e-11 |
| F1 | 9.312487e-186 | 3.489960e-09 |
| F2 | 9.536596e-186 | 7.042926e-09 |
| F3 | 7.456015e-09 | 1.802569e-08 |

This calculation checks the coordinate joining the witness to the four equations at one specified point.

## Full regeneration of the projections

The bounded command reads the saved projection certificate, SHA256 `07a381961c2e0f090ffcd16209500d9b6322f093378ded4577d317ccf323e4bf`. Generation of the modular grids, 221-prime integer reconstruction, outer gcd and fiber enumeration, boundary jets and polygons belong to the earlier full calculation. To repeat it separately, keep the extracted tree, allow several GiB of scratch space and use Linux x86-64 (little-endian 32-bit unsigned table entries), Bash, GNU sha256sum and cmp, a C++17 compiler and GMP development headers/libraries. Recorded versions were Python 3.12.14, NumPy 2.3.5, SymPy 1.13.3 and GCC 14.2. Run these commands in the same shell.

```bash
proof="$work/evidence/programs/unequal-susceptibility-hne0"
mkdir "$work/full"
(ulimit -v 3145728 && bash "$proof/reproduce-packet.sh" "$work/full")
```

The driver checks the four polynomial inputs, reconstructs the certificate and compares it byte for byte. The 11 intermediate SHA256 values are listed by filename under `regenerated_only`. The bounded run checks the saved data used by the local tests. [Intermediate and input hashes](INVENTORY.json)
