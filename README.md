# APN classification for `x^(2^t - 1)` over binary fields

[中文复现与上传说明](README_CN.md) · [Revision record](REVISION_NOTES.md)

This repository contains the manuscript and the complete exact finite
verification supplement for:

**Kaimin Cheng and Jie Hu, _On the APN property of `x^(2^t - 1)` over `F_(2^n)`_.**

The manuscript classifies the APN members of this family in every odd
extension degree. The infinite parameter ranges are handled by the theorems
in the paper. The remaining finite cases are discharged by explicit,
independently checkable witnesses over binary finite fields.

## Verify the complete supplement

From the repository root, run:

```bash
python3 verify.py
```

Python 3.10 or later is sufficient. **No third-party Python package is
required.** The verifier uses exact integers and polynomial arithmetic over
`F_2`; it does not use floating-point comparisons or randomized tests.

A successful run ends with a JSON report containing:

```json
{
  "status": "all_checks_passed",
  "distinct_field_moduli_checked": 259,
  "distinct_target_pairs": 3075,
  "total_category_records": 3086,
  "total_root_equations": 9280
}
```

The complete report is written to `verification/python_summary.json`. The
file is marked `running` before verification starts and is marked `failed`
if a check fails, so an unsuccessful run does not leave an earlier success
report at that location. Failed checks return a nonzero process exit code.
All checks remain active under Python's `-O` option.

For a second implementation of all field and derivative checks, using a
C++17 compiler, run:

```bash
python3 verify_cpp.py
```

The independent Python verifier performs the full finite-parameter
reconstruction. The C++ checker provides an additional implementation of
the finite-field mathematics, including six actual derivative solutions
for every certificate record. Its report states its verification scope.

The recorded logs describe runs actually performed on the distributed
inputs. Execution time depends on the computer and software version.

## What the Python verifier proves

The default command carries out all of the following.

1. **Input integrity.** It checks the SHA-256 digest, byte count and record
   count of each of the five original JSONL data files. These fingerprints
   identify the data; the subsequent mathematical checks establish the
   certificate claims.
2. **Prime-degree coverage.** It reconstructs all 31,467 normalized
   candidates in the 154 odd prime degrees below 911, applies the four
   criteria specified in the paper, and obtains exactly the 2,864 keys in
   the prime certificate file.
3. **Composite-degree coverage.** It reconstructs the bounded candidate
   set in two different ways. The first uses the proved prime-power,
   semiprime and `9q` ranges and CRT. The second starts with every odd
   composite degree from 9 through 24,243, applies the numerical lifting
   and vector inequalities, and checks the allowed residues on every
   maximal proper subfield. The two sets must agree.
4. **Analytic exclusions.** It validates every recorded exclusion, including
   the sign, reflected index, normalized relation triple, gcd conditions,
   cover rank, trace threshold and strict integer inequality
   `2^n > (B - 1)^(2d)`. It also reconstructs and checks a separate set of
   analytic exclusion witnesses from the manuscript's formulas.
5. **Exact target coverage.** The certificate files must have precisely
   the required keys, with no missing, unexpected or duplicate records
   within a category. The additional example keys are checked separately.
6. **Irreducibility.** Every distinct field modulus passes the full Rabin
   criterion. This includes the Frobenius identity and all prime-divisor
   gcd checks; no probable-prime or probable-irreducibility test is used.
7. **Original root equations.** Every supplied root satisfies the original
   equation `z^2 + z = c*z^(2^root_t)` in the verified quotient field, with
   nonzero `c` and with `root_t` equal to the target index or its permitted
   reflection.
8. **Binary independence.** Binary Gaussian elimination checks that every
   supplied list of roots is linearly independent over `F_2`.

The small rejection test can also be run by itself:

```bash
python3 verify.py --self-test
```

It checks a valid small certificate and confirms rejection of a corrupted
root, dependent roots, zero coefficient, reducible modulus, duplicate key
and missing key. It does not replace the complete verification command.

## Verified scope

| Certificate category | Records | Root equations | Degrees represented | Maximum degree |
| --- | ---: | ---: | ---: | ---: |
| Prime degrees | 2,864 | 8,613 | 122 | 769 |
| Composite degrees | 203 | 610 | 129 | 1,799 |
| Main classification | 3,067 | 9,223 | 251 | 1,799 |
| Additional noncoprime example | 19 | 57 | 19 | 351 |

There are 259 distinct field moduli across all categories. Eleven target
pairs occur both in the main classification and in the additional example
category. Thus the files contain 3,086 category records covering 3,075
distinct target pairs. Every category record is checked, including those
whose target also occurs in another category.

The prime file contains 2,843 lists of three roots and 21 lists of four
roots. The composite file contains 202 lists of three roots and one list
of four roots. The additional example file contains 19 lists of three
roots. All supplied roots are checked; the verifier does not truncate a
four-root certificate to a triple.

The composite reduction contains 3,390 candidate pairs in 958 nonempty
degrees, with largest degree 23,921. The cubic and compact bounds leave
298 pairs; including the quadratic bound leaves the 203 certified pairs.

## Certificate format

Certificates are JSON objects, one per line. The mathematical inputs are:

| Field | Meaning |
| --- | --- |
| `n` | Extension degree |
| `t` | Target exponent parameter |
| `modulus` | Monic irreducible binary polynomial of degree `n`, encoded in hexadecimal |
| `coefficient_c` | Nonzero coefficient `c` in the polynomial-basis representation |
| `kernel_basis` | At least three independent roots, each encoded in hexadecimal |
| `root_t` | Optional certificate index; defaults to `t` and must be `t` or `n-t+1` |

The integer with binary expansion `sum_i b_i*2^i` represents the polynomial
`sum_i b_i*X^i`. Thus `0x83` represents `X^7 + X + 1`. All field elements
are represented by their unique residue polynomial of degree less than
`n`.

For example, the complete small certificate

```json
{
  "n": 7,
  "t": 3,
  "modulus": "0x83",
  "coefficient_c": "0x1",
  "kernel_basis": ["0x14", "0x16", "0x12"]
}
```

uses the three roots `X^4 + X^2`, `X^4 + X^2 + X`, and `X^4 + X`.
The verifier checks this example in its self-test.

The recovered data also retain search-history fields such as trial counts,
seeds, timing, provenance and `kernel_dimension`. These fields are not
used as proof premises. In particular, the verification establishes that
the kernel has dimension **at least** the length of the supplied
independent list; it does not claim to verify the exact kernel dimension.
The search process need not be repeated to verify any certificate.

## Mathematical basis of a certificate

For a monic polynomial `p` of degree `n`, the verifier checks

```text
X^(2^n) = X modulo p,
gcd(p, X^(2^(n/lambda)) - X) = 1 for every prime lambda dividing n.
```

These conditions imply that `p` is irreducible. The quotient is therefore
`F_(2^n)`. Three independent solutions of

```text
z^2 + z = c*z^(2^root_t),  c != 0,
```

give an eight-element subspace of roots. The scaling argument in Lemma 2.1
of the manuscript converts this subspace into at least six distinct
solutions of a single derivative equation. Hence the power function at
`root_t` is not APN. The same lemma transfers the conclusion to `t` when
the certificate uses `root_t = n-t+1`.

## Files

```text
verify.py                         Complete independent Python verifier
verify_cpp.py                     Wrapper for the second field checker
scripts/finite_reduction.py       Exact, independently reconstructed reductions
scripts/check_certificates.cpp    Second field and derivative implementation
data_manifest.json               Fingerprints of the five original datasets
data/prime/certificates.jsonl
data/composite/certificates.jsonl
data/noncoprime/noncoprime_family.jsonl
data/arithmetic/original_candidates.jsonl
data/arithmetic/removal_decisions.jsonl
data/reduction_manifest.json      Independently reconstructed exclusions and targets
data/targets.json                 The three terminal target lists
paper/manuscript.tex              Revised manuscript source
paper/manuscript.pdf              Compiled revised manuscript
paper/verification_stats.tex      Counts emitted after successful verification
verification/                    Actual verification reports and logs
SHA256SUMS                       Fingerprints of all distributed files
```

The five original JSONL datasets are preserved byte-for-byte. The
independent reconstructed manifest does not depend on their arithmetic
records and is compared with them by the verifier.

To reconstruct the reduction data without checking the field witnesses:

```bash
python3 scripts/finite_reduction.py
```

To reproduce the stored reduction manifests:

```bash
python3 scripts/finite_reduction.py --write
```

The latter command rewrites only `data/reduction_manifest.json` and
`data/targets.json`. The full verification must still be run afterwards.

To regenerate the manuscript's count macros after a complete successful
run:

```bash
python3 verify.py --write-tex-stats
```

## Build the manuscript

With a TeX installation containing the standard packages used by the
source, run from the `paper` directory:

```bash
pdflatex -halt-on-error manuscript.tex
pdflatex -halt-on-error manuscript.tex
```

`verification_stats.tex` is included in the release. It is generated from
an actual successful complete verification, not from a hand-entered list
of desired totals.

## Public release

The repository is self-contained. Upload its contents together, preserving
the relative directory structure. No private directory or external data
service is needed for verification. The manuscript identifies this
computational supplement without inventing a public repository URL; a
public URL or versioned archive identifier can be added after publication.

The proof depends on the mathematical data and the stated verification
conditions. The included source and data fingerprints make a particular
verification run reproducible and auditable.
