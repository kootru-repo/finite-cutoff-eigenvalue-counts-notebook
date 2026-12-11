# Claims ledger

Generated from `claims.py` by `python check_claims.py --write`; CI fails
if this file is stale. The paper may cite a check by its ID.

| ID | Result in the paper | What is checked | Script |
|---|---|---|---|
| `MODE-COUNT` | Lemma (Mode count); Lemma (Orbifold decomposition) | r_4(k) for k <= 5, N_4(5) = 137 = 1 + 8 + 128, the window identity | `verify.py` |
| `RANK-CASCADE` | Proposition (Spectral completeness); Lemma (Concordance of the rank and arithmetic thresholds) | rank G_dyn(K) = 6, 10, 12, 16 at K = 2, 3, 4, 5 | `verify_deferred.py` |
| `THRESH-TABLE` | Proposition (Saturation threshold in every dimension) | K* = 5 and N_d(K*) = 21, 57, 137, 333 for d = 2..5; decomposition and first-shell alignment only at d = 4 | `verify_deferred.py` |
| `SHELL-NECESSITY` | Appendix (Computational verification) | removing any one shell k in {2,3,4,5} drops the d = 4 rank below 16 | `verify_deferred.py` |
| `NOISE-STABILITY` | Supporting check; not a statement of the current paper | full numerical rank under Hermitian noise of relative size 0.1, 0.2, 0.5 (stability of the computation only) | `verify_deferred.py` |
| `KRAWTCHOUK-DYN` | Appendix (Computational verification) | higher-shell Krawtchouk eigenvalues (128, 192, 64, 128, 256) at K = 5 | `verify_deferred.py` |
| `PARITY-MULT` | Lemma (Orbifold decomposition) | the 128 window modes meet the 16 parity classes with multiplicities 4, 8, 12, 16 | `verify_deferred.py` |
| `WINDOW-START` | Lemma (Sensitivity to the window start) | thresholds 4, 5, 6, 7 and sums 88, 128, 200, 232 for k0 = 1..4; sum >= 144 for k0 = 5..24 | `verify_deferred.py` |
| `CROSS-DIM` | Theorem (Three-sector decomposition holds iff d = 4) | (r_d(1), chi_orb) = (2d, 2^(d-1)) for d = 1..8, equal only at d = 4 | `verify_deferred.py` |
| `SWEEP-227` | Lemma (Crystallographic chi_orb certificate); Theorem (Dimensional rigidity) (ii) | chi_orb certificate over the isolated-fixed-point groups among the 227 classes; only {+-I} reaches 8 | `substrate-sweep/carat_sweep.py` |
| `SWEEP-WB4` | Table (W(B_4) certificate) | the 21 isolated-fixed-point subgroups of W(B_4) in four classes | `substrate-sweep/substrate_sweep.py` |
| `D5-PRIME` | Lemma (No chi_orb = 2d in dimension five and above) | p^(t-1) = 2t has the single prime solution (p, t) = (2, 4) | `verify_deferred.py` |
| `D5-THRESHOLDS` | Lemma (No chi_orb = 2d in dimension five and above) | the analytic thresholds 12, 216 and 10 of the cyclic and quaternion bounds | `verify_deferred.py` |
| `D5-CYCLIC-FORMULA` | Lemma (No chi_orb = 2d in dimension five and above) | the cyclotomic Kawasaki formula against a direct element sum, d <= 12 and n <= 42 | `verify_deferred.py` |
| `D5-EXHAUST-CYCLIC` | Lemma (No chi_orb = 2d in dimension five and above) | no cyclic G with chi_orb = 2d for even 6 <= d <= 320 | `adversarial/verify_substrate_d5plus.py` |
| `D5-EXHAUST-D8` | Lemma (No chi_orb = 2d in dimension five and above) | the residual d = 8: Q_8, Q_16, Q_32 give chi_orb = 44, 27, 18, none 16 | `verify_deferred.py` |
| `D5-EXHAUST-NONCYCLIC` | Lemma (No chi_orb = 2d in dimension five and above) | cross-check: the dicyclic, binary polyhedral and SL(2,p) free-action families at d = 8, 12, 16, 20, 24 | `adversarial/verify_substrate_noncyclic.py` |
| `INTEGRALITY-BOUNDARY` | Remark (The integrality boundary) | the tuned non-integral impostors: 61 = 1 + 6 + 9*6 exactly for m in {2,3,4,5}, and 137 on A_2 + Z + Z(5) | `adversarial/verify_integrality_boundary.py` |
| `PRIME-FAMILY` | Theorem (Classification over primes) | alignment d = p^(d-2) only at (2,4) and (3,3), decomposition only at (2,4) | `verify_prime_family.py` |
| `THETA-CERT` | Proposition (Green's function at the half-periods) | theta-coefficient identity in exact integers to n = 3000, past the Sturm bound 512 | `verify_krein.py` |
| `GREEN-HALF` | Proposition (Green's function at the half-periods); Lemma (Spectrum of the fixed-point Green matrix) | closed-form values and the Krawtchouk eigenvalues mu_w (spectral radius also in verify_spectral_bounds.py) | `verify_krein.py` |
| `HEAT-AMPLIFICATION` | Supporting check; not a statement of the current paper | K^X(x_a, x_b, t) = 2 K^T4(x_a, x_b, t) at fixed points, from an orthonormal basis of L^2(X) | `verify_deferred.py` |
| `DET16` | Theorem (Spectral determination of T^4/Z_2 among inversion quotients) | 113 forms inside the Mahler bound, 161 in the swept box, kissing 8 vs 12 | `verify_theta_determination.py` |
