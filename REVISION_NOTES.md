# Revision record — 24 November 2026

This release revises the supplied manuscript and supplies the complete
computational supplement needed to inspect and reproduce its finite steps.
The main classification theorem and its stated parameter range are retained.

## Manuscript

1. Reorganized the abstract, introduction and account of the proof so that
   the kernel count, short congruences, roots of Frobenius, alternating
   trace cancellation, subfield restrictions and finite completion have
   explicit roles.
2. Defined the kernel spaces and the count `M(n,t)` formally before their
   systematic use. Retained the scaling and reflection arguments that
   connect the count to APN failure.
3. Clarified that weight cancellation occurs in the alternating trace,
   rather than asserting it separately in each cohomological degree.
   Made the fixed-point trace threshold and the use of the second
   projection explicit.
4. Consolidated the monodromy discussion by referring to the detailed
   argument in Appendix A, avoiding a duplicated compressed proof.
5. Recast the earlier subspace-sum discussion as motivation, without
   relying on an unstated general equivalence.
6. Rewrote the finite-verification section to match the actual files,
   schema and exact verification algorithms. Added the complete
   `(n,t)=(7,3)` certificate and a direct six-solution derivative check.
7. Distinguished main-classification certificates, supplementary examples,
   target indices and reflected certificate indices. Distinguished an
   independent list of roots from an unverified claim about the exact
   kernel dimension.
8. Replaced the unavailable repository reference by the supplied archive
   name. Added actual supplement paths and statistics generated only
   after complete successful verification.
9. Updated the AI Declaration to describe assistance with this revision,
   development of independent verification programs, and checking of
   existing certificates.

## Data and verification

The five original JSONL datasets were recovered from the existing
verification archive and preserved byte-for-byte. This release does not
claim that their historical searches were rerun.

The new standard-library Python verifier reconstructs the finite parameter
sets and checks every archived analytic exclusion and every original
finite-field witness. For composite degrees, it cross-checks the
shape/CRT reconstruction against a reconstruction starting from every
odd composite degree in the bounded range.

The new C++17 checker implements the finite-field arithmetic separately.
It repeats full Rabin irreducibility tests, every original root equation
and binary independence, and directly checks six distinct derivative
solutions per certificate. Its Python wrapper uses the same finite
reduction module for target coverage; the field arithmetic implementations
are independent.

Actual successful runs establish:

| Item | Count |
| --- | ---: |
| Irreducible field moduli | 259 |
| Main-classification certificates | 3,067 |
| Supplementary-example records | 19 |
| All category records | 3,086 |
| Distinct target pairs | 3,075 |
| All supplied root equations | 9,280 |
| Direct derivative equations, main classification | 18,402 |
| Direct derivative equations, all records | 18,516 |

The Python rejection checks cover a corrupted root, dependent roots, a
zero coefficient, a reducible modulus, a duplicate key and a missing key.
The checks remain active under Python's optimization option. Both entry
points invalidate an earlier success report before starting a new run.

The mathematical certificates prove lower bounds on kernel dimensions.
Search metadata such as timings, trial counts and exact `kernel_dimension`
values are retained for provenance but are not used as proof premises.

## Reproducibility and publication

- `README.md` and `README_CN.md` give the verification commands and data
  interpretation.
- `verification/` contains actual machine-readable results and logs,
  including source and data fingerprints.
- `paper/verification_stats.tex` ties the typeset counts to a successful
  complete verification.
- `SHA256SUMS` identifies the distributed files.
- The supplement is self-contained and contains no invented repository
  URL or compiled verification executable.

The published record can be identified by the actual repository address
or a fixed-version archive identifier once the author publishes it.
The general mathematical arguments are presented in the manuscript;
the exact checks supplied here verify its finite computational component.
