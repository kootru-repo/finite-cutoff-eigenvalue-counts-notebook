"""
Claims ledger. One entry per statement of the paper that is checked here,
keyed by a stable ID that the paper may cite ("verified in the repository,
check D5-PRIME").

owner: the script that performs the check. Claims owned by
verify_deferred.py print "[PASS] <ID>" there; the other owners are full
scripts run by run_all.py and pass when they exit 0.

where: the result in the paper, by name (numbers shift between versions).
"""

CLAIMS = [
    # --- headline counts and the cutoff
    ("MODE-COUNT", "verify.py",
     "Lemma (Mode count); Lemma (Orbifold decomposition)",
     "r_4(k) for k <= 5, N_4(5) = 137 = 1 + 8 + 128, the window identity"),
    ("RANK-CASCADE", "verify_deferred.py",
     "Proposition (Spectral completeness); Lemma (Concordance of the rank "
     "and arithmetic thresholds)",
     "rank G_dyn(K) = 6, 10, 12, 16 at K = 2, 3, 4, 5"),
    ("THRESH-TABLE", "verify_deferred.py",
     "Proposition (Saturation threshold in every dimension)",
     "K* = 5 and N_d(K*) = 21, 57, 137, 333 for d = 2..5; decomposition "
     "and first-shell alignment only at d = 4"),
    ("SHELL-NECESSITY", "verify_deferred.py",
     "Appendix (Computational verification)",
     "removing any one shell k in {2,3,4,5} drops the d = 4 rank below 16"),
    ("NOISE-STABILITY", "verify_deferred.py",
     "Supporting check; not a statement of the current paper",
     "full numerical rank under Hermitian noise of relative size 0.1, 0.2, 0.5 "
     "(stability of the computation only)"),
    ("KRAWTCHOUK-DYN", "verify_deferred.py",
     "Appendix (Computational verification)",
     "higher-shell Krawtchouk eigenvalues (128, 192, 64, 128, 256) at K = 5"),
    ("PARITY-MULT", "verify_deferred.py",
     "Lemma (Orbifold decomposition)",
     "the 128 window modes meet the 16 parity classes with multiplicities "
     "4, 8, 12, 16"),
    ("WINDOW-START", "verify_deferred.py",
     "Lemma (Sensitivity to the window start)",
     "thresholds 4, 5, 6, 7 and sums 88, 128, 200, 232 for k0 = 1..4; "
     "sum >= 144 for k0 = 5..24"),
    ("CROSS-DIM", "verify_deferred.py",
     "Theorem (Three-sector decomposition holds iff d = 4)",
     "(r_d(1), chi_orb) = (2d, 2^(d-1)) for d = 1..8, equal only at d = 4"),
    # --- uniqueness of the orbifold
    ("SWEEP-227", "substrate-sweep/carat_sweep.py",
     "Lemma (Crystallographic chi_orb certificate); Theorem (Dimensional "
     "rigidity) (ii)",
     "chi_orb certificate over the isolated-fixed-point groups among the "
     "227 classes; only {+-I} reaches 8"),
    ("SWEEP-WB4", "substrate-sweep/substrate_sweep.py",
     "Table (W(B_4) certificate)",
     "the 21 isolated-fixed-point subgroups of W(B_4) in four classes"),
    ("D5-PRIME", "verify_deferred.py",
     "Lemma (No chi_orb = 2d in dimension five and above)",
     "p^(t-1) = 2t has the single prime solution (p, t) = (2, 4)"),
    ("D5-THRESHOLDS", "verify_deferred.py",
     "Lemma (No chi_orb = 2d in dimension five and above)",
     "the analytic thresholds 12, 216 and 10 of the cyclic and quaternion "
     "bounds"),
    ("D5-CYCLIC-FORMULA", "verify_deferred.py",
     "Lemma (No chi_orb = 2d in dimension five and above)",
     "the cyclotomic Kawasaki formula against a direct element sum, "
     "d <= 12 and n <= 42"),
    ("D5-EXHAUST-CYCLIC", "adversarial/verify_substrate_d5plus.py",
     "Lemma (No chi_orb = 2d in dimension five and above)",
     "no cyclic G with chi_orb = 2d for even 6 <= d <= 320"),
    ("D5-EXHAUST-D8", "verify_deferred.py",
     "Lemma (No chi_orb = 2d in dimension five and above)",
     "the residual d = 8: Q_8, Q_16, Q_32 give chi_orb = 44, 27, 18, none 16"),
    ("D5-EXHAUST-NONCYCLIC", "adversarial/verify_substrate_noncyclic.py",
     "Lemma (No chi_orb = 2d in dimension five and above)",
     "cross-check: the dicyclic, binary polyhedral and SL(2,p) free-action "
     "families at d = 8, 12, 16, 20, 24"),
    ("INTEGRALITY-BOUNDARY", "adversarial/verify_integrality_boundary.py",
     "Remark (The integrality boundary)",
     "the tuned non-integral impostors: 61 = 1 + 6 + 9*6 exactly for m in {2,3,4,5}, and 137 on A_2 + Z + Z(5)"),
    ("PRIME-FAMILY", "verify_prime_family.py",
     "Theorem (Classification over primes)",
     "alignment d = p^(d-2) only at (2,4) and (3,3), decomposition only at (2,4)"),
    # --- analysis
    ("THETA-CERT", "verify_krein.py",
     "Proposition (Green's function at the half-periods)",
     "theta-coefficient identity in exact integers to n = 3000, past the "
     "Sturm bound 512"),
    ("GREEN-HALF", "verify_krein.py",
     "Proposition (Green's function at the half-periods); Lemma (Spectrum "
     "of the fixed-point Green matrix)",
     "closed-form values and the Krawtchouk eigenvalues mu_w (spectral "
     "radius also in verify_spectral_bounds.py)"),
    ("HEAT-AMPLIFICATION", "verify_deferred.py",
     "Supporting check; not a statement of the current paper",
     "K^X(x_a, x_b, t) = 2 K^T4(x_a, x_b, t) at fixed points, from an "
     "orthonormal basis of L^2(X)"),
    ("DET16", "verify_theta_determination.py",
     "Theorem (Spectral determination of T^4/Z_2 among inversion quotients)",
     "113 forms inside the Mahler bound, 161 in the swept box, kissing 8 vs 12"),
]


def owners():
    return sorted({o for _, o, _, _ in CLAIMS})
