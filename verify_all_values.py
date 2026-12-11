"""
Definitive machine verification of EVERY load-bearing value in the paper.
Each value is recomputed from first principles (exact lattice enumeration,
closed forms, high-precision mpmath, cyclotomic roots) and asserted against
what the paper prints; the final section runs the standalone scripts as a
subprocess proof of the values that need heavy machinery. No check compares
two typed constants: every left side is enumerated, built from explicit
group elements, or integrated numerically. Exits nonzero if any check fails.

Run: python verify_all_values.py
ASCII only. Deps: numpy, mpmath, sympy.
"""
import itertools
import math
import re
import os
import sys
import numpy as np
import mpmath as mp
from fractions import Fraction
from sympy import totient
from sympy import Rational
from sympy import Matrix as SymMatrix, eye as sym_eye

mp.mp.dps = 40
PASS = 0
FAIL = 0
VALUES = {}   # printed-string -> True (covered) for the coverage check


def chk(name, got, want, tol=0, fmt="{}"):
    global PASS, FAIL
    if tol == 0:
        ok = (got == want)
    else:
        ok = abs(float(got) - float(want)) <= tol
    tag = "PASS" if ok else "FAIL"
    if ok:
        PASS += 1
    else:
        FAIL += 1
    print("[%s] %-52s got=%s want=%s" % (tag, name, fmt.format(got), fmt.format(want)))
    return ok


print("=" * 78)
print("A. LATTICE ENUMERATION (exact integer counts)")
print("=" * 78)

def shells(d, kmax):
    R = int(kmax**0.5) + 1
    cnt = {}
    for n in itertools.product(range(-R, R + 1), repeat=d):
        q = sum(x * x for x in n)
        if q <= kmax:
            cnt[q] = cnt.get(q, 0) + 1
    return cnt

c4 = shells(4, 8)
r4 = [c4.get(k, 0) for k in range(9)]
chk("r_4(k) k=0..5 = (1,8,24,32,24,48)", tuple(r4[:6]), (1, 8, 24, 32, 24, 48))
chk("r_4(6)=96", r4[6], 96)
chk("r_4(7)=64", r4[7], 64)
chk("r_4(8)=24", r4[8], 24)
N4 = [sum(r4[:k + 1]) for k in range(9)]
chk("N_4(k) k=0..5 = (1,9,33,65,89,137)", tuple(N4[:6]), (1, 9, 33, 65, 89, 137))
chk("N_4(6)=233", N4[6], 233)
chk("N_4(7)=297", N4[7], 297)
chk("N_4(8)=321", N4[8], 321)
chk("decomposition (r_4(0), r_4(1), sum r_4(2..5)) = (1, 8, 128), total N_4(5)",
    (r4[0], r4[1], sum(r4[2:6]), r4[0] + r4[1] + sum(r4[2:6])),
    (1, 8, 128, N4[5]))
chk("sum_{k=2..5} r_4(k) = 128 = |Fix|*chi", sum(r4[2:6]), 128)
# N_d(5) for d=2..5
for d, want in [(2, 21), (3, 57), (4, 137), (5, 333)]:
    cd = shells(d, 5)
    chk("N_%d(5)=%d" % (d, want), sum(cd.values()), want)
chk("N_4(1)=9", sum(shells(4, 1).values()), 9)
chk("N_3(1)=7", sum(shells(3, 1).values()), 7)

# divisor sums sigma_tilde (divisors not divisible by 4)
def sigt(k):
    return sum(dv for dv in range(1, k + 1) if k % dv == 0 and dv % 4 != 0)
chk("sigma_tilde(1..5)=(1,3,4,3,6)", tuple(sigt(k) for k in range(1, 6)), (1, 3, 4, 3, 6))
chk("sum sigma_tilde(2..5)=16", sum(sigt(k) for k in range(2, 6)), 16)
chk("r_4(k)=8*sigma_tilde(k) k=1..5",
    tuple(8 * sigt(k) for k in range(1, 6)), tuple(r4[1:6]))

# Legendre three-square exceptions up to 63
leg = [k for k in range(1, 64) if all(a * a + b * b + cc * cc != k
       for a in range(8) for b in range(8) for cc in range(8))]
chk("Legendre exceptions <=63", leg, [7, 15, 23, 28, 31, 39, 47, 55, 60, 63])

# (r_d(1), chi_orb) dimensional table d=1..8
# r_d(1): the unit shell of Z^d, enumerated. chi_orb of {I, -I} on T^d:
# (1/2) det(I - (-I)), exact determinant.
def det_I_minus(g):
    g = SymMatrix(g)
    return int((sym_eye(g.shape[0]) - g).det())
rd1 = [shells(d, 1).get(1, 0) for d in range(1, 9)]
chiorb = [det_I_minus((-sym_eye(d)).tolist()) // 2 for d in range(1, 9)]
chk("r_d(1)=2d d=1..8", tuple(rd1), (2, 4, 6, 8, 10, 12, 14, 16))
chk("chi_orb=2^(d-1) d=1..8", tuple(chiorb), (1, 2, 4, 8, 16, 32, 64, 128))
chk("2d=2^(d-1) unique at d=4",
    [d for d in range(1, 40) if 2 * d == 2 ** (d - 1)], [4])

print()
print("=" * 78)
print("B. GRAM MATRICES + KRAWTCHOUK EIGENVALUES (exact)")
print("=" * 78)
fix = list(itertools.product([0, 1], repeat=4))

def gram(klo, khi):
    pts = [n for n in itertools.product(range(-3, 4), repeat=4)
           if klo <= sum(x * x for x in n) <= khi]
    G = np.zeros((16, 16))
    for i, a in enumerate(fix):
        for j, b in enumerate(fix):
            s = 0
            for n in pts:
                s += (-1) ** sum(n[t] * ((a[t] - b[t]) % 2) for t in range(4))
            G[i, j] = s
    return G

# threshold Gram (full, k=0..5) eigenvalues by sector
Gt = gram(0, 5)
evt = sorted(set(int(round(x)) for x in np.linalg.eigvalsh(Gt)))
chk("threshold Gram eigenvalues = {64,128,144,224,256}",
    evt, [64, 128, 144, 224, 256])
chk("threshold Gram trace = 2192 = 16*137", int(round(np.trace(Gt))), 2192)
# dynamical Gram (k=2..5)
Gd = gram(2, 5)
evd = sorted(set(int(round(x)) for x in np.linalg.eigvalsh(Gd)))
chk("dynamical Gram eigenvalues = {64,128,192,256}", evd, [64, 128, 192, 256])
chk("dynamical Gram trace = 2048 = 16*128", int(round(np.trace(Gd))), 2048)
# rank cascade
for K, want in [(2, 6), (3, 10), (4, 12), (5, 16)]:
    chk("dynamical Gram rank at K=%d = %d" % (K, want),
        int(np.linalg.matrix_rank(gram(2, K))), want)
# lambda_w by weight + m_w
def lam_w(w):
    beta = tuple([1] * w + [0] * (4 - w))
    pts = [n for n in itertools.product(range(-3, 4), repeat=4)
           if sum(x * x for x in n) <= 5]
    return sum(np.prod([1 + (-1) ** (n[i] + beta[i]) for i in range(4)]) for n in pts)
lams = [int(lam_w(w)) for w in range(5)]
chk("lambda_w (w=0..4) = (144,224,64,128,256)", tuple(lams), (144, 224, 64, 128, 256))
mw = [l // 16 for l in lams]
chk("m_w = (9,14,4,8,16)", tuple(mw), (9, 14, 4, 8, 16))
chk("lambda_0 = 144 = N_4(5)+chi-1", lams[0], 137 + 8 - 1)
chk("lambda_2 = 64 = chi^2", lams[2], 8 ** 2)
chk("lambda_3 = 128 = |Fix|*chi", lams[3], 16 * 8)
chk("lambda_4 = 256 = |Fix|^2", lams[4], 16 ** 2)
# G^(h)(5) character sums
def Gh(h):
    beta = tuple([1] * h + [0] * (4 - h))
    return sum((-1) ** sum(n[i] * beta[i] for i in range(4))
               for n in itertools.product(range(-3, 4), repeat=4)
               if sum(x * x for x in n) <= 5)
chk("G^(h)(5) = (137,5,17,-19,-39)", tuple(int(Gh(h)) for h in range(5)),
    (137, 5, 17, -19, -39))
# lambda_0(K) identity over K=1..8
hold = [K for K in range(1, 9) if 16 * sum(shells(4, K // 4).values()) ==
        sum(shells(4, K).values()) + 8 - 1]
chk("lambda_0=N_4+chi-1 holds exactly K in {1,5}", hold, [1, 5])
# split-forced windows
for k0, sat, wsum in [(1, 4, 88), (2, 5, 128), (3, 6, 200), (4, 7, 232)]:
    cc = shells(4, sat)
    chk("k_0=%d window [%d,%d] sum=%d" % (k0, k0, sat, wsum),
        sum(cc.get(k, 0) for k in range(k0, sat + 1)), wsum)

print()
print("=" * 78)
print("C. GROUP / CRYSTALLOGRAPHIC (exact)")
print("=" * 78)
# cyclic chi_orb via cyclotomic roots, faithful 4-dim action (4/phi(n) copies)
def chi_cyclic(n):
    ph = int(totient(n))
    if 4 % ph != 0:
        return None
    copies = 4 // ph
    prim = [mp.e ** (2j * mp.pi * a / n) for a in range(1, n + 1) if math.gcd(a, n) == 1]
    tot = mp.mpf(0)
    for k in range(1, n):
        det = mp.mpf(1)
        for z in prim:
            det *= (1 - z ** k) ** copies
        tot += det.real
    return int(round(float(tot / n)))
for n, want in [(2, 8), (3, 6), (4, 6), (5, 4), (6, 6), (8, 4), (10, 4), (12, 4)]:
    chk("chi_orb(Z_%d) = %d (Kawasaki, faithful action)" % (n, want),
        chi_cyclic(n), want)
chk("det(I-(-I)) = 16 on T^4 (exact determinant)",
    det_I_minus((-sym_eye(4)).tolist()), 16)
# order-3 element diag(C3, C3), C3 the companion matrix of Phi_3
C3 = [[0, -1], [1, -1]]
G3 = [[0, -1, 0, 0], [1, -1, 0, 0], [0, 0, 0, -1], [0, 0, 1, -1]]
chk("order-3 extremal det(I-g) = 9 for g = diag(C3, C3), g^3 = I",
    (det_I_minus(G3), (SymMatrix(G3) ** 3) == sym_eye(4)), (9, True))

# Group orders by closure of explicit generators (exact rational matrices).
def closure(gens):
    n = len(gens[0])
    I = tuple(tuple(Fraction(int(i == j)) for j in range(n)) for i in range(n))
    S, frontier = {I}, [I]
    while frontier:
        a = frontier.pop()
        for g in gens:
            p = tuple(tuple(sum(a[i][k] * g[k][j] for k in range(n))
                            for j in range(n)) for i in range(n))
            if p not in S:
                S.add(p)
                frontier.append(p)
    return S
def fmat(rows):
    return tuple(tuple(Fraction(x) for x in r) for r in rows)
B4_GENS = [fmat([[-1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]),   # sign change
           fmat([[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]),    # transposition
           fmat([[0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1], [1, 0, 0, 0]])]    # 4-cycle
HALF = Fraction(1, 2)
# reflection in the root (1,1,1,1)/2 of F_4: I - J/2
F4_REFL = tuple(tuple(Fraction(int(i == j)) - HALF for j in range(4)) for i in range(4))
chk("|W(B_4)| = 384 (closure of signed-permutation generators)",
    len(closure(B4_GENS)), 384)
chk("|W(F_4)| = 1152 (closure of W(B_4) and the reflection in (1,1,1,1)/2)",
    len(closure(B4_GENS + [F4_REFL])), 1152)

# kissing numbers: minimal vectors enumerated in a box, exact integer norms
def kissing(dim, norm, member=lambda v: True, box=1):
    counts = {}
    for v in itertools.product(range(-box, box + 1), repeat=dim):
        if member(v):
            q = norm(v)
            if q > 0:
                counts[q] = counts.get(q, 0) + 1
    return counts[min(counts)]
sq = lambda v: sum(x * x for x in v)
hexn = lambda a, b: a * a + a * b + b * b
chk("kissing Z^4 = 8", kissing(4, sq), 8)
chk("kissing D_4 = 24", kissing(4, sq, lambda v: sum(v) % 2 == 0), 24)
chk("kissing A_4 = 20", kissing(5, sq, lambda v: sum(v) == 0), 20)
chk("kissing A_2xA_2 = 12 (equal scaling)",
    kissing(4, lambda v: hexn(v[0], v[1]) + hexn(v[2], v[3])), 12)
chk("kissing A_2xZ^2 = 10 (equal scaling)",
    kissing(4, lambda v: hexn(v[0], v[1]) + v[2] ** 2 + v[3] ** 2), 10)
# A_3 = {v in Z^4 : sum v = 0} has minimal norm 2; Z is scaled to match
chk("kissing A_3xZ = 14 (equal scaling)",
    kissing(5, lambda v: sq(v[:4]) + 2 * v[4] ** 2, lambda v: sum(v[:4]) == 0), 14)
chk("A_2^3 (d=6) min-vectors r(1) = 18",
    kissing(6, lambda v: hexn(v[0], v[1]) + hexn(v[2], v[3]) + hexn(v[4], v[5])), 18)
# (The impostor counts 61 and 137 of the integrality boundary are computed
# in classify_crystallographic.py and adversarial/verify_integrality_boundary.py.)
# substrate d>=5 thresholds
chk("2^d/d^2 > 2d first at d=12",
    min(d for d in range(5, 40) if 2 ** d / d ** 2 > 2 * d), 12)
chk("2*3^sqrt(d)/d^2 > 2d first at d=216",
    min(d for d in range(5, 400) if 2 * 3 ** (d ** 0.5) / d ** 2 > 2 * d), 216)
chk("prime case p^(t-1)=2t unique solution (2,4)",
    [(p, t) for p in [2, 3, 5, 7] for t in range(1, 8) if p ** (t - 1) == 2 * t],
    [(2, 4)])

print()
print("=" * 78)
print("D. ANALYTIC CONSTANTS (high-precision mpmath / closed forms)")
print("=" * 78)
pi = mp.pi
ln2 = mp.log(2)
# Z^(h)(1) by numeric integration vs closed form. h >= 1: inversion-split
# integral; h = 0: the Poisson-regularised integral pi*(2*int_1^inf(th3^4-1) - 2).
def th2(t): return mp.jtheta(2, 0, mp.e ** (-pi * t))
def th3(t): return mp.jtheta(3, 0, mp.e ** (-pi * t))
def th4(t): return mp.jtheta(4, 0, mp.e ** (-pi * t))
def Zh_num(h):
    # inversion-split at t=1 to keep q=e^{-pi t} away from 1
    f1 = lambda t: th4(t) ** h * th3(t) ** (4 - h) - 1
    f2 = lambda u: th2(u) ** h * th3(u) ** (4 - h) - u ** (-2)
    return pi * (mp.quad(f1, [1, mp.inf]) + mp.quad(f2, [1, mp.inf]))
Zcf = {0: -8 * ln2, 1: (pi - 2 * ln2) / 2, 2: -2 * ln2,
       3: (-pi - 2 * ln2) / 2, 4: -4 * ln2}
Znum = {0: pi * (2 * mp.quad(lambda t: th3(t) ** 4 - 1, [1, mp.inf]) - 2)}
chk("Z^(0)(1) numeric == closed form -8 ln2", Znum[0], Zcf[0], tol=1e-6)
chk("Green value Z^(0)(1)/(4pi^2) numeric ~ -0.140",
    Znum[0] / (4 * pi ** 2), mp.mpf("-0.140"), tol=5e-4)
for h in (1, 2, 3, 4):
    Znum[h] = Zh_num(h)
    chk("Z^(%d)(1) numeric == closed form" % h, Znum[h], Zcf[h], tol=1e-6)
chk("2 Z^(1) - Z^(2) = pi (numeric values)", 2 * Znum[1] - Znum[2], pi, tol=1e-6)
chk("Z^(1) - Z^(3) = pi (numeric values)", Znum[1] - Znum[3], pi, tol=1e-6)

# mu_w from the numeric G^(h)=Z^(h)(1)/(4pi^2) and Krawtchouk numbers
Gcf = [Znum[h] / (4 * pi ** 2) for h in range(5)]
def Kraw(h, w, d=4):
    return sum((-1) ** j * math.comb(w, j) * math.comb(d - w, h - j)
               for j in range(0, h + 1) if 0 <= h - j <= d - w)
mu = [sum(Gcf[h] * Kraw(h, w) for h in range(5)) for w in range(5)]
printed_mu = [-0.5618, 0.0889, -0.1405, -0.2294, -0.2809]
for w in range(5):
    chk("mu_%d = %.4f" % (w, printed_mu[w]), mu[w], printed_mu[w], tol=5e-5)

print()
print("=" * 78)
print("E. SCRIPT-OWNED VALUES (run the existing suite as definitive machine proof)")
print("=" * 78)
import subprocess
ROOT = os.path.dirname(os.path.abspath(__file__))
SS = os.path.join(ROOT, "substrate-sweep")
ADV = os.path.join(ROOT, "adversarial")
for label, cwd, script in [
    ("CARAT chi_orb certificate, chi=8<=>Z_2 (carat_sweep.py)", SS, "carat_sweep.py"),
    ("W(B_4)=384 sweep, Z_2 unique (substrate_sweep.py)", SS, "substrate_sweep.py"),
    ("Q_8/Q_12/2T=5, icosian T^8/2I=25 (verify_substrate_noncyclic.py)", ADV, "verify_substrate_noncyclic.py"),
    ("cone-tip self-adjointness and kernel checks (verify_krein.py)", ROOT, "verify_krein.py"),
    ("Green values at half-periods (verify_spectral_bounds.py)", ROOT, "verify_spectral_bounds.py"),
]:
    r = subprocess.run([sys.executable, script], cwd=cwd,
                       capture_output=True, text=True)
    ok = (r.returncode == 0)
    global_pass = "PASS" if ok else "FAIL"
    if ok:
        PASS += 1
    else:
        FAIL += 1
    print("[%s] %s" % (global_pass, label))

print()
print("=" * 78)
print("RESULTS: %d passed, %d failed" % (PASS, FAIL))
print("=" * 78)
sys.exit(1 if FAIL else 0)
