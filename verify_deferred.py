"""
Deferred claims: computations the paper states briefly and delegates to
this repository. Each check prints one line "[PASS] <ID> ..." or
"[FAIL] <ID> ..."; the IDs are the ones listed in claims.py and CLAIMS.md.

Everything is recomputed from the lattice Z^d. No value printed in the
paper is used as an input; the expected values appear only on the
comparison side.

Run: python verify_deferred.py
"""
import itertools
import math
import sys
from collections import Counter

import numpy as np

RESULTS = []


def record(cid, ok, detail):
    RESULTS.append((cid, bool(ok)))
    print("[%s] %-18s %s" % ("PASS" if ok else "FAIL", cid, detail), flush=True)


# ---------------------------------------------------------------- lattice

def vectors(d, kmax):
    """All n in Z^d with |n|^2 <= kmax, with their norms."""
    r = int(math.isqrt(kmax))
    out = []
    for n in itertools.product(range(-r, r + 1), repeat=d):
        s = sum(x * x for x in n)
        if s <= kmax:
            out.append((s, n))
    return out


def fixed_points(d):
    return np.array(list(itertools.product((0.0, 0.5), repeat=d)))


def gram(d, vecs, shells):
    """Gram matrix sum_n e^{2 pi i n.(x_i - x_j)} over n with |n|^2 in shells,
    at the 2^d half-period points. Real because the window is symmetric."""
    P = fixed_points(d)
    N = np.array([n for s, n in vecs if s in shells], dtype=float)
    if len(N) == 0:
        return np.zeros((len(P), len(P)))
    E = np.cos(2 * np.pi * P @ N.T) + 1j * np.sin(2 * np.pi * P @ N.T)
    return (E @ E.conj().T).real


def rank(M, rel=1e-9):
    s = np.linalg.svd(M, compute_uv=False)
    return int((s > rel * max(s[0], 1.0)).sum())


def r_of(vecs, k):
    return sum(1 for s, _ in vecs if s == k)


# ---------------------------------------------------------------- checks

def check_threshold_table():
    """Threshold table (prop:kstar-general): K*, N_d(K*), decomposition and alignment, d = 2..5."""
    want = {2: 21, 3: 57, 4: 137, 5: 333}
    ok_all, rows = True, []
    for d in (2, 3, 4, 5):
        vecs = vectors(d, 25)
        fix, chi = 2 ** d, 2 ** (d - 1)
        kstar = None
        for K in range(2, 26):
            if rank(gram(d, vecs, set(range(2, K + 1)))) == fix:
                kstar = K
                break
        N = sum(1 for s, _ in vecs if s <= kstar)
        three = (N == 1 + chi + fix * chi)
        align = (r_of(vecs, 1) == chi)
        ok = (kstar == 5 and N == want[d] and three == (d == 4)
              and align == (d == 4))
        ok_all &= ok
        rows.append("d=%d K*=%s N=%d 3sec=%s align=%s" % (d, kstar, N, three, align))
    record("THRESH-TABLE", ok_all, "; ".join(rows))


def check_rank_cascade():
    vecs = vectors(4, 5)
    ranks = [rank(gram(4, vecs, set(range(2, K + 1)))) for K in (2, 3, 4, 5)]
    record("RANK-CASCADE", ranks == [6, 10, 12, 16],
           "rank G_dyn(K), K=2..5: %s (expect [6, 10, 12, 16])" % ranks)


def check_shell_necessity():
    vecs = vectors(4, 5)
    out = {}
    for k in (2, 3, 4, 5):
        out[k] = rank(gram(4, vecs, {2, 3, 4, 5} - {k}))
    record("SHELL-NECESSITY", all(v < 16 for v in out.values()),
           "rank with shell k removed: %s (all < 16)" % out)


def check_noise_stability():
    rng = np.random.default_rng(20260926)
    worst = {}
    ok = True
    for d in (2, 3, 4, 5):
        vecs = vectors(d, 5)
        G = gram(d, vecs, {2, 3, 4, 5})
        n = len(G)
        low = n
        for sigma in (0.1, 0.2, 0.5):
            for _ in range(10):
                H = rng.standard_normal((n, n))
                H = (H + H.T) / 2
                Gp = G + sigma * np.linalg.norm(G) * H / np.linalg.norm(H)
                s = np.linalg.svd(Gp, compute_uv=False)
                low = min(low, int((s > 1e-8).sum()))
        worst[d] = low
        ok &= (low == n)
    record("NOISE-STABILITY", ok,
           "min numerical rank over 30 trials per d: %s (full = 2^d); "
           "a check on the computation, not a proof" % worst)


def check_krawtchouk_dyn():
    vecs = vectors(4, 5)
    m = Counter(tuple(x % 2 for x in n) for s, n in vecs if 2 <= s <= 5)
    lam = {}
    for p, c in m.items():
        lam.setdefault(sum(p), set()).add(16 * c)
    by_w = tuple(sorted(lam[w])[0] if len(lam[w]) == 1 else None for w in range(5))
    ev = np.sort(np.linalg.eigvalsh(gram(4, vecs, {2, 3, 4, 5})))
    want = sorted([128] * 1 + [192] * 4 + [64] * 6 + [128] * 4 + [256] * 1)
    ok = by_w == (128, 192, 64, 128, 256) and np.allclose(ev, want)
    record("KRAWTCHOUK-DYN", ok,
           "lambda_w (w=0..4) = %s; spectrum matches with multiplicities C(4,w)" % (by_w,))


def check_parity_multiplicities():
    vecs = vectors(4, 5)
    m = Counter(tuple(x % 2 for x in n) for s, n in vecs if 2 <= s <= 5)
    dist = dict(sorted(Counter(m.values()).items()))
    ok = len(m) == 16 and dist == {4: 6, 8: 5, 12: 4, 16: 1}
    record("PARITY-MULT", ok,
           "window modes per parity class: values %s (16 classes, sum %d)"
           % (dist, sum(m.values())))


def check_cross_dimension():
    rows = [(d, 2 * d, 2 ** (d - 1)) for d in range(1, 9)]
    eq = [d for d, r, c in rows if r == c]
    # independent count of the first shell, not the formula 2d
    counted = [r_of(vectors(d, 1), 1) for d in range(1, 9)]
    ok = eq == [4] and counted == [2 * d for d in range(1, 9)]
    record("CROSS-DIM", ok,
           "(r_d(1), chi_orb) for d=1..8: %s; equal only at d=%s" % ([(r, c) for _, r, c in rows], eq))


def check_window_start():
    vecs = vectors(4, 60)
    res = {}
    ok = True
    for k0 in range(1, 25):
        th = None
        for K in range(k0, 61):
            if rank(gram(4, vecs, set(range(k0, K + 1)))) == 16:
                th = K
                break
        tot = sum(r_of(vecs, k) for k in range(k0, th + 1))
        res[k0] = (th, tot)
    first = {k: res[k] for k in (1, 2, 3, 4)}
    ok &= first == {1: (4, 88), 2: (5, 128), 3: (6, 200), 4: (7, 232)}
    ok &= all(res[k][0] >= 12 and res[k][1] >= 144 for k in range(5, 25))
    ok &= [k for k in res if res[k][1] == 128] == [2]
    record("WINDOW-START", ok,
           "(threshold, window sum) for k0=1..4: %s; k0=5..24 all >= 144; "
           "sum 128 only at k0=2" % first)


def check_d5_prime():
    sols = []
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
        for t in range(1, 80):
            if p ** (t - 1) == 2 * t:
                sols.append((p, t))
    record("D5-PRIME", sols == [(2, 4)],
           "p^(t-1) = 2t over primes p <= 31, t < 80: solutions %s" % sols)


def check_d5_thresholds():
    L2, L3 = math.log(2), math.log(3)
    even_n = all(d * L2 - 2 * math.log(d) > math.log(2 * d) for d in range(12, 2001))
    odd_n = all(L2 + math.sqrt(d) * L3 - 2 * math.log(d) > math.log(2 * d)
                for d in range(216, 2001))
    quat = all(d * L2 - math.log(4 * d) > math.log(2 * d) for d in range(10, 2001))
    # the thresholds are sharp: each bound fails just below its threshold
    sharp = (not 10 * L2 - 2 * math.log(10) > math.log(20)
             and not L2 + math.sqrt(215) * L3 - 2 * math.log(215) > math.log(430)
             and not 8 * L2 - math.log(32) > math.log(16))
    # margin of the odd-composite bound at the end of the exhaustion, d = 320
    margin = math.exp(L2 + math.sqrt(320) * L3 - 2 * math.log(320)) / 640
    quat = quat and sharp and 9 < margin < 12
    ok = even_n and odd_n and quat
    record("D5-THRESHOLDS", ok,
           "2^d/d^2 > 2d (d>=12), 2*3^sqrt(d)/d^2 > 2d (d>=216), "
           "2^d/(4d) > 2d (d>=10), to d=2000; each fails just below its threshold; "
           "odd-composite margin at d=320 is %.1f" % margin)


def check_d5_cyclic_formula():
    """chi_orb for Z_n acting by primitive roots, from Kawasaki, against a
    direct sum over group elements with explicit companion blocks (d <= 12)."""
    from sympy import totient, cyclotomic_poly, Symbol, Poly, Matrix
    x = Symbol("x")

    def phi1(m):
        return int(cyclotomic_poly(m, 1))

    def chi_formula(n, d):
        tot = 0
        for m in range(2, n + 1):
            if n % m == 0:
                tot += int(totient(m)) * phi1(m) ** (d // int(totient(m)))
        return tot // n if tot % n == 0 else tot / n

    def chi_direct(n, d):
        c = Poly(cyclotomic_poly(n, x), x).all_coeffs()[::-1]
        k = len(c) - 1
        C = Matrix.zeros(k, k)
        for i in range(1, k):
            C[i, i - 1] = 1
        for i in range(k):
            C[i, k - 1] = -c[i]
        blocks = d // k
        g = Matrix.diag(*([C] * blocks))
        gn = np.array(g.tolist(), dtype=np.int64)
        tot, h = 0, np.eye(d, dtype=np.int64)
        for _ in range(n):
            tot += int(round(np.linalg.det(np.eye(d) - h)))
            h = h @ gn
        return tot / n

    bad = []
    for d in (4, 6, 8, 10, 12):
        for n in range(2, 43):
            if d % int(totient(n)) == 0:
                if chi_formula(n, d) != chi_direct(n, d):
                    bad.append((n, d))
    record("D5-CYCLIC-FORMULA", not bad,
           "Kawasaki cyclotomic formula = direct element sum for d<=12, n<=42 (mismatches %s)" % bad)


def check_d5_exhaust_d8():
    """The residual d = 8 of the non-cyclic case: inside W(B_8) the candidates
    are the generalized quaternion groups with |G| <= 4d = 32, and the
    cyclotomic identity det(I - g) = Phi_m(1)^(d/phi(m)) gives their chi_orb
    exactly."""
    from fractions import Fraction
    d = 8
    groups = [("Q_8", 8, {2: 1, 4: 6}),
              ("Q_16", 16, {2: 1, 4: 10, 8: 4}),
              ("Q_32", 32, {2: 1, 4: 18, 8: 4, 16: 8})]
    phi = {2: 1, 4: 2, 8: 4, 16: 8}
    vals = []
    for name, order, counts in groups:
        assert sum(counts.values()) == order - 1
        s = sum(c * Fraction(2) ** (d // phi[m]) for m, c in counts.items())
        vals.append(s / order)
    ok = vals == [44, 27, 18] and all(v != 2 * d for v in vals)
    record("D5-EXHAUST-D8", ok,
           "chi_orb at d = 8: Q_8 = %s, Q_16 = %s, Q_32 = %s; none equals 2d = 16"
           % tuple(vals))


def check_heat_amplification():
    """Heat-kernel doubling: on X = T^4/Z_2, K^X(x_a, x_b, t) = 2 K^{T^4}(x_a, x_b, t)
    at fixed points, the orbifold kernel built from an orthonormal basis of
    L^2(X) (vol X = 1/2), not from the image sum."""
    t = 0.05
    R = 6
    ns = np.array(list(itertools.product(range(-R, R + 1), repeat=4)), dtype=float)
    w = np.exp(-4 * np.pi ** 2 * t * (ns ** 2).sum(1))
    P = fixed_points(4)
    rng = np.random.default_rng(7)
    worst = 0.0
    for a, b in [(0, 0), (0, 5), (3, 12), (7, 15), (9, 9)]:
        xa, xb = P[a], P[b]
        KM = (w * np.cos(2 * np.pi * ns @ (xa - xb))).sum()
        KX = (2 * w * np.cos(2 * np.pi * ns @ xa) * np.cos(2 * np.pi * ns @ xb)).sum()
        worst = max(worst, abs(KX - 2 * KM) / abs(KM))
    # control: at two generic points the factor is not 2
    x, y = rng.random(4), rng.random(4)
    KM = (w * np.cos(2 * np.pi * ns @ (x - y))).sum()
    KX = (2 * w * np.cos(2 * np.pi * ns @ x) * np.cos(2 * np.pi * ns @ y)).sum()
    control = abs(KX - 2 * KM) / abs(KM)
    ok = worst < 1e-12 and control > 1e-6
    record("HEAT-AMPLIFICATION", ok,
           "K^X = 2 K^T4 at fixed-point pairs (max rel. dev %.1e); "
           "generic point control dev %.2f" % (worst, control))


def main():
    for f in (check_threshold_table, check_rank_cascade, check_shell_necessity,
              check_noise_stability, check_krawtchouk_dyn,
              check_parity_multiplicities, check_cross_dimension,
              check_window_start, check_d5_prime, check_d5_thresholds,
              check_d5_cyclic_formula, check_d5_exhaust_d8,
              check_heat_amplification):
        try:
            f()
        except Exception as e:  # a crash is a failure, never a skip
            record(f.__name__, False, "raised %r" % e)
    passed = sum(ok for _, ok in RESULTS)
    print("%d / %d checks passed" % (passed, len(RESULTS)))
    return 0 if passed == len(RESULTS) else 1


if __name__ == "__main__":
    sys.exit(main())
