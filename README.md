# Finite-cutoff eigenvalue counts: calculation confirmation

[![verify](https://github.com/kootru-repo/finite-cutoff-eigenvalue-counts-notebook/actions/workflows/verify.yml/badge.svg)](https://github.com/kootru-repo/finite-cutoff-eigenvalue-counts-notebook/actions/workflows/verify.yml)
[![notebook](https://github.com/kootru-repo/finite-cutoff-eigenvalue-counts-notebook/actions/workflows/notebook.yml/badge.svg)](https://github.com/kootru-repo/finite-cutoff-eigenvalue-counts-notebook/actions/workflows/notebook.yml)
[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/kootru-repo/finite-cutoff-eigenvalue-counts-notebook/blob/main/reproduce.ipynb)

Calculation confirmation for the paper *Finite-cutoff eigenvalue counts on
T^d/Z_2: dimensional rigidity and spectral determination at d = 4*.

Every computational step of the paper is recomputed here from the lattice
Z^d: exact enumeration, closed forms, 30-digit `mpmath`, cyclotomic
arithmetic, and an exhaustive sweep over the four-dimensional crystal
classes. No script takes the value 137 as an input to a computed
quantity.

## Three ways to check

1. **Read the executed notebook.** `reproduce.ipynb` is committed with its
   output. It sets each headline number beside the value printed in the
   paper, lists the claims ledger with a status for every entry, and ends
   with the full suite run. The notebook workflow re-executes it on every
   push to `main`.
2. **Re-run it in the browser.** The Colab badge opens the notebook on
   Google's servers; *Runtime -> Run all* clones this repository, installs
   the dependencies and runs everything, including the crystallographic
   sweep and the adversarial battery.
3. **Run it locally.**

   ```
   pip install -r requirements.txt
   python run_all.py
   ```

   `run_all.py` runs every script in parallel and exits nonzero if any
   check fails. Each script also runs on its own.

## Claims ledger

The paper states some computations briefly and cites the check here by
ID. [`CLAIMS.md`](CLAIMS.md) lists each ID with the result it supports and
the script that checks it. The table is generated from `claims.py`, and
`check_claims.py` fails the build if an ID does not pass, if an owner
script is not run by `run_all.py`, or if `CLAIMS.md` is stale.

To defer a further computation from the paper: add a check to
`verify_deferred.py` that prints `[PASS] <ID>`, add the ledger entry to
`claims.py`, and run `python check_claims.py --write`.

Longer arguments that the paper condenses are written out in `notes/`:

- [`notes/d5-exclusion.md`](notes/d5-exclusion.md): the step-by-step proof that
  no cubic point group gives chi_orb = 2d in dimension five and above,
  with each step tied to its check.

## What is checked

| Script | Checks |
|---|---|
| `verify.py` | Shell counts `r_4(k)`, `N_4(5) = 137 = 1 + 8 + 128`, the Gram cascade, `K* = 5`, the window identity, the kissing eigenspace |
| `verify_spectral_bounds.py` | Green's-function values at the half-periods and their Krawtchouk eigenvalues |
| `verify_krein.py` | The theta-coefficient certificate (exact integers to n = 3000, past the Sturm bound 512) and the cone-tip self-adjointness checks |
| `classify_crystallographic.py` | Kissing numbers, the integrality boundary, the W(B_4) certificate multisets |
| `verify_computational.py` | Gram ranks, shell counts, higher-shell eigenvalues |
| `verify_prime_family.py` | Alignment `d = p^(d-2)` only at `(2,4)` and `(3,3)` |
| `verify_theta_determination.py` | The determinant-16 enumeration behind the spectral-determination theorem |
| `substrate-sweep/substrate_sweep.py` | Uniqueness of `T^4/Z_2` over the signed-permutation group `W(B_4)` |
| `substrate-sweep/carat_sweep.py` | chi_orb certificate over the isolated-fixed-point groups among the 227 four-dimensional crystal classes; only {+-I} reaches 8 |
| `adversarial/run_all.py` | Falsification battery, including the residual `d >= 5` exhaustions |
| `verify_all_values.py` | Independent recomputation of every printed value |
| `verify_deferred.py` | The claims the paper defers to this repository |
| `check_claims.py` | Consistency of the claims ledger |

## Layout

```
.
|- verify*.py, classify_crystallographic.py   checks
|- claims.py, check_claims.py, CLAIMS.md      claims ledger
|- run_all.py                                 top-level runner (CI entry point)
|- reproduce.ipynb                            executed notebook
|- notes/                                     full arguments the paper condenses
|- adversarial/                               falsification battery
|- substrate-sweep/                           227-class and W(B_4) sweeps
|  |- carat/                                  bundled dim-4 CARAT subset (GPL-2)
|- tools/                                     notebook maintenance
|- .github/workflows/                         CI (Linux + Windows) and notebook run
```

The crystallographic catalog the sweep reads is bundled, so no check needs
network access.

## Dependencies

`numpy`, `sympy`, `mpmath` (floors in `requirements.txt`; the exact set used
for the committed results is in `requirements-lock.txt`). Python 3.11 or
newer.

## License

The code is released under the MIT License (see `LICENSE`). The
`substrate-sweep/carat/` subtree is a subset of the CARAT catalog
(github.com/lbfm-rwth/carat, commit 65619d6), redistributed under the GNU
GPL v2; see `substrate-sweep/carat/LICENSE` and
`substrate-sweep/carat/NOTICE.txt`.
