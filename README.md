# Sharp color-index ceilings for SU(n) grand unification

For a four-dimensional SU(n) theory, n ≥ 5, let K be the color index of
the defining representation, normalized to one for a color triplet.
Require cubic anomaly cancellation and exactly three Standard Model
families in the restricted character minus its dual. With I = 2T, let F
sum Weyl indices and H sum real scalar indices divided by four and
complex scalar indices divided by two. The one-loop gauge test is strict.

- **F < 11n implies K ≤ 11.** At K ≥ 5, only the defining representation
  and its alternating and symmetric squares can carry net UV chirality,
  up to duality. There is no initial tensor-size restriction.
- **F + H < 11n implies K ≤ 9** if elementary scalar expectation values
  have common stabilizer Lie algebra exactly the embedded Standard Model.

|Role|Group|K|F|H used|Budget test|
|---|---|---:|---:|---:|---:|
|Fermion maximum|SU(44)|11|482|—|482 < 484|
|Elementary breaking maximum|SU(36)|9|322|35|357 < 396|
|Higher-tensor counterexample at small K|SU(7)|1|36|—|36 < 77|

Agrawal–Nee–Reig, *A New GUT* (arXiv:2611.24671v1, November 2026),
provide the S3 fifth-trace filter (S13–S24), the two-index reduction
and order-three identity (S25–S41, S4), both maximal spectra and defining
modules (Table S3, Family IV, m = 4, 5), and the SU(12) breaking mechanism
(Eq. 10). The [proof](PROOF.md) closes the higher-tensor case at every n,
applies the exact two-index cost, and proves the scalar obstruction and
SU(36) attainment including the charged singlet phases. These statements
concern chirality and stabilizers, not coupling fits or vacuum dynamics.

## Reproduction

From the repository root, set up Python 3 with SymPy once. The environment
is outside the distribution. Installation can use a local package cache.

```sh
python3 -m venv ../venv
. ../venv/bin/activate
python3 -m pip install sympy==1.14.0
```

With SymPy installed, verification is offline:

```sh
python3 certify_gut.py
shasum -a 256 -c SHA256SUMS
```

Expect `ALL CHECKS PASSED`. The verifier regenerates
`results/certificate.json` with sorted keys. Two enumerations agree on
28 positive-C cores (none below dimension 13). No higher signed spectrum
passes for 13 ≤ n ≤ 26. The program checks the polynomial bounds, all
three torus characters and a 12-dimensional stabilizer (4 + 8). Each
core block records two color Dynkin labels and the weak dimension.
The infinite-range argument is in §2B; the program checks its algebraic
identities, not a formalization of the entire proof.
