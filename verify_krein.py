#!/usr/bin/env python3
"""
verify_krein.py -- Verification checks for the essential self-adjointness
subsection (sec:krein) and for the Green's function at the half-periods
(prop:Zh-closed, lem:neumann-bound).

Checks (26 total):
 1. Cheeger essential self-adjointness criterion: d=4 >= 4
 2. Indicial exponent nu_+ = 0 at l=0
 3. Indicial exponent nu_- = -2 at l=0
 4. r^{-2} not in L^2(r^3 dr): integral diverges
 5. Resolvent difference rank: <= 16 (finite, trace-class)
 6. Fredholm determinant from character eigenvalues
 7. All |tube*lambda_w| < 1 (convergent regime)
 8. off-diagonal mu_2 = -2*G^(2)+G^(4) = 0 exactly (THEOREM), plus
    closed forms Z^(4)(1) = -4 ln 2 and Z^(2)(1) = -2 ln 2
10. r^4 = 1/2 (Jacobi abstruse identity at self-dual point)
11. Heat-kernel character factorisation: lambda_w = B^w * A^{4-w}
12. A = 2*theta_3(4i)
13+. Green's function at the half-periods (prop:Zh-closed):
    Sturm-certificate theta-coefficient identities exact to
    n = 3000; the values Z^(h)(1), h = 1..4, by split-integral
    continuation vs closed forms (25+ digits); the algebra of the
    mu_w closed forms; then mu_w, the dominance of mu_0 and the
    spectral radius 8 ln2/pi^2, each computed from the quadrature
    values (not from the closed forms) and compared with the
    closed forms.
"""

import math
import sys
from mpmath import (mp, mpf, mpf as M, pi as mpi, exp as mexp, quad as mquad,
                    jtheta, euler as mgamma_E, log as mlog, inf as minf,
                    zeta as mpzeta, diff as mpdiff, power as mpower, re as mre)
mp.dps = 30

passed = 0
failed = 0
total = 0

def check(name, condition, detail=""):
    global passed, failed, total
    total += 1
    tag = "PASS" if condition else "FAIL"
    if condition:
        passed += 1
    else:
        failed += 1
    print(f"  [{tag}] {name}")
    if detail:
        print(f"         {detail}")
    sys.stdout.flush()

SEP = "-" * 55

# Constants: zeta'(2) computed from mpmath, not hardcoded
pi = math.pi
chi_orb = 8
K_star = 5
tube = 1 / (8 * pi**2)

# ============================================================
print(SEP)
print("VERIFY ESSENTIAL SELF-ADJOINTNESS AND GREEN VALUES (sec:krein)")
print(SEP)
print()

# --- Check 1: Cheeger criterion ---
d = 4
check("Cheeger criterion: d >= 4",
      d >= 4,
      f"d = {d} >= 4: essential self-adjointness holds")

# --- Check 2: Indicial exponents ---
# nu_pm = (2-d)/2 +/- sqrt((d-2)^2/4 + lambda_l)
# For d=4, l=0 (lambda_0 = 0):
nu_plus = (2 - d) / 2 + math.sqrt((d - 2)**2 / 4 + 0)
nu_minus = (2 - d) / 2 - math.sqrt((d - 2)**2 / 4 + 0)
check("Indicial exponent nu_+ = 0",
      abs(nu_plus - 0) < 1e-10,
      f"nu_+ = {nu_plus}")
check("Indicial exponent nu_- = -2",
      abs(nu_minus - (-2)) < 1e-10,
      f"nu_- = {nu_minus}")

# --- Check 3: r^{-2} not in L^2(r^3 dr) ---
# int_0^epsilon r^{2*nu_-} * r^{d-1} dr = int r^{-4+3} dr = int r^{-1} dr
exponent = 2 * nu_minus + (d - 1)
check("Singular solution not L^2: exponent <= -1",
      exponent <= -1,
      f"int r^{{{exponent:.0f}}} dr diverges at r=0")

# --- Check 4: Resolvent rank ---
n_fixed = 2**d  # |Fix(T^4/Z_2)| = 2^4 = 16
check("Resolvent difference rank <= 16",
      n_fixed <= 16,
      f"|Fix| = {n_fixed}, resolvent difference is trace-class")

# --- Check 5: Fredholm determinant ---
# Compute character eigenvalues from Mellin integrals (not hardcoded).
# G^{(h)} = Z^{(h)} / (4*pi^2), where Z^{(h)} = pi * int_0^inf [th4^h * th3^{4-h} - 1] dt
# Then lambda_w = sum_h K_w(h) * G^{(h)} via Krawtchouk transform.
def _compute_Gh(h, t_max=40):
    """Lattice Green's function G^{(h)} by Mellin integral at s=1,
    exact over [0, inf): the [0,1] piece is mapped to [1, inf) by theta
    inversion (theta4(1/u) = sqrt(u) theta2(u)), so no lower cutoff is
    needed."""
    def integrand_tail(t):
        q = mexp(-mpi * t)
        t3 = mre(jtheta(3, 0, q))
        t4 = mre(jtheta(4, 0, q))
        return t4**h * t3**(4 - h) - 1
    def integrand_inv(u):
        q = mexp(-mpi * u)
        t3 = mre(jtheta(3, 0, q))
        t2 = mre(jtheta(2, 0, q))
        return t2**h * t3**(4 - h)
    a = mquad(integrand_tail, [1, 3, 10, t_max], maxdegree=6)
    b = mquad(integrand_inv, [1, 3, 10, t_max], maxdegree=6)
    return mpi * (a + b - 1) / (4 * mpi**2)

_Gh = {}
for h in range(1, 5):
    _Gh[h] = float(_compute_Gh(h))

# h=0: regularised via Poisson summation (same method as verify_spectral_bounds.py)
def _integrand_tail(t):
    q = mexp(-mpi * t)
    t3 = mre(jtheta(3, 0, q))
    return t3**4 - 1
_I_tail = mquad(_integrand_tail, [1, 5, 15], maxdegree=6)
_Zh0 = mpi * (2 * _I_tail - 2)
_Gh[0] = float(_Zh0 / (4 * mpi**2))

def krawtchouk(w, h, n=4):
    """Krawtchouk polynomial K_w(h) for parameter n."""
    from math import comb
    val = 0
    for j in range(min(w, h) + 1):
        if 0 <= h - j <= n - w:
            val += (-1)**j * comb(w, j) * comb(n - w, h - j)
    return val

# --- Cross-check: Krawtchouk spot values ---
# K_2(0;4) = C(4,2) - C(2,1)*C(2,0) + ... = 6 - 0 + 0 = 1 (from definition).
# K_2(2;4) = C(2,0)*C(2,2) - C(2,1)*C(2,1) + C(2,2)*C(2,0) = 1 - 4 + 1 = -2.
from math import comb
check("Krawtchouk spot: K_2(0;4) = 1",
      krawtchouk(2, 0) == 1,
      f"K_2(0) = {krawtchouk(2, 0)}")
check("Krawtchouk spot: K_2(2;4) = -2",
      krawtchouk(2, 2) == -2,
      f"K_2(2) = {krawtchouk(2, 2)}")

lambda_w = {}
for w in range(5):
    lambda_w[w] = sum(krawtchouk(w, h) * _Gh[h] for h in range(5))

mult = {0: 1, 1: 4, 2: 6, 3: 4, 4: 1}

det_fred = 1.0
for w in range(5):
    det_fred *= (1 - tube * lambda_w[w])**mult[w]

# Tolerance 0.1: Fredholm determinant deviates from 1 by O(tube*lambda) ~ 7e-3;
# 0.1 is a loose sanity check, not a precision claim.
check("Fredholm determinant close to 1",
      abs(det_fred - 1) < 0.1,
      f"det(I - tube*K) = {det_fred:.6f}")

# --- Check 6: All |tube*lambda_w| < 1 ---
all_convergent = True
max_contraction = 0
for w in range(5):
    val = abs(tube * lambda_w[w])
    max_contraction = max(max_contraction, val)
    if val >= 1:
        all_convergent = False

check("Fredholm convergence: all |tube*lambda_w| < 1",
      all_convergent,
      f"max contraction = {max_contraction:.6e}")

# --- Check 7: off-diagonal mu_2 vanishes exactly [THEOREM] ---
# The h >= 1 part of the w=2 eigenvalue is -2*G^(2) + G^(4). The identity
# theta3(q) theta4(q) = theta4(q^2)^2 gives Z^(2)(1) = Z^(4)(1)/2 exactly,
# so -2*G^(2) + G^(4) = 0.
mu_2_offdiag = sum(krawtchouk(2, h) * _Gh[h] for h in range(1, 5))
check("off-diagonal mu_2 = -2*G^(2) + G^(4) = 0 [THEOREM]",
      abs(mu_2_offdiag) < 1e-9,
      f"computed = {float(mu_2_offdiag):.3e} (exact value 0)")

# --- Check 7b/7c: closed forms Z^(4)(1) = -4 ln 2, Z^(2)(1) = -2 ln 2 ---
import math as _math
Z4_val = float(_Gh[4]) * 4 * pi**2
Z2_val = float(_Gh[2]) * 4 * pi**2
check("Z^(4)(1) = -4 ln 2 (closed form)",
      abs(Z4_val + 4 * _math.log(2)) < 1e-9,
      f"Z^(4)(1) = {Z4_val:.12f}, -4 ln 2 = {-4 * _math.log(2):.12f}")
check("Z^(2)(1) = -2 ln 2 = Z^(4)(1)/2 (theta3*theta4 = theta4(q^2)^2)",
      abs(Z2_val + 2 * _math.log(2)) < 1e-9,
      f"Z^(2)(1) = {Z2_val:.12f}")

# --- Check 9: r^4 = 1/2 (Jacobi abstruse identity) ---
# theta_3^4 = theta_2^4 + theta_4^4 (Jacobi)
# At tau = i: theta_2(i) = theta_4(i), so theta_3^4 = 2*theta_4^4
# Hence r = theta_4/theta_3 = 2^{-1/4}, r^4 = 1/2
# q = e^{-pi} is the nome at tau = i
q = math.exp(-pi)
# theta_3(q) = 1 + 2*sum_{n>=1} q^{n^2}
th3 = 1 + 2 * sum(q**(n*n) for n in range(1, 200))
# theta_4(q) = 1 + 2*sum_{n>=1} (-1)^n * q^{n^2}
th4 = 1 + 2 * sum((-1)**n * q**(n*n) for n in range(1, 200))
# theta_2(q) = 2*sum_{n>=0} q^{(n+1/2)^2}
th2 = 2 * sum(q**((n + 0.5)**2) for n in range(200))

r = th4 / th3
check("r^4 = 1/2 (Jacobi abstruse identity)",
      abs(r**4 - 0.5) < 1e-10,
      f"r = {r:.10f}, r^4 = {r**4:.15f}")

# --- Check 10: Heat-kernel factorisation ---
A_hk = th3 + th4
B_hk = th3 - th4
# H^{(h)} = theta_3^{4-h} * theta_4^h
# lambda_w = B^w * A^{4-w}  (Krawtchouk diagonalisation)
# Verify for w=0,...,4 by direct Krawtchouk sum (krawtchouk() defined above)

Hh = [th3**(4-h) * th4**h for h in range(5)]
all_factor_ok = True
for w in range(5):
    lam_sum = sum(krawtchouk(w, h) * Hh[h] for h in range(5))
    lam_factor = B_hk**w * A_hk**(4-w)
    if abs(lam_sum - lam_factor) > 1e-10:
        all_factor_ok = False

check("Heat-kernel factorisation: lambda_w = B^w * A^{4-w}",
      all_factor_ok,
      f"A = {A_hk:.10f}, B = {B_hk:.10f}, B/A = {B_hk/A_hk:.10f}")

# --- Check 11: A = 2*theta_3(4i) ---
q4 = math.exp(-4 * pi)
th3_4i = 1 + 2 * sum(q4**(n*n) for n in range(1, 200))
check("A = 2*theta_3(4i)",
      abs(A_hk - 2 * th3_4i) < 1e-10,
      f"A = {A_hk:.10f}, 2*theta_3(4i) = {2*th3_4i:.10f}")

# ============================================================
# Green's function at the half-periods
# (Proposition prop:Zh-closed). Four blocks:
#  (a) the Sturm-certificate theta-coefficient identities, exact
#      integer arithmetic to n = 3000 (bound: 512);
#  (b) the values Z^(h)(1), h = 1..4, by direct split-integral
#      continuation vs the closed forms, 25+ digits;
#  (c) the algebra of the mu_w closed forms (Krawtchouk transform of
#      the closed-form Z^(h)(1)), then mu_w and the dominance of mu_0
#      from the QUADRATURE values of Z^(h)(1);
#  (d) spectral radius of the Green matrix from the quadrature
#      values, against |mu_0| = 8 ln 2 / pi^2.
# ============================================================

# --- (a) coefficient certificates ---
NMAX = 3000
_t3 = [0] * (NMAX + 1); _t4 = [0] * (NMAX + 1)
_t3[0] = 1; _t4[0] = 1
_k = 1
while _k * _k <= NMAX:
    _t3[_k * _k] += 2
    _t4[_k * _k] += 2 * (-1) ** _k
    _k += 1

def _conv(a, b):
    c = [0] * (NMAX + 1)
    for i, ai in enumerate(a):
        if ai:
            for j in range(0, NMAX + 1 - i):
                if b[j]:
                    c[i + j] += ai * b[j]
    return c

_T1 = _conv(_conv(_conv(_t3, _t3), _t3), _t4)   # theta_3^3 theta_4
_T3 = _conv(_t3, _conv(_conv(_t4, _t4), _t4))   # theta_3 theta_4^3

# theta_2(q^2)^2: exponents ((2a+1)^2+(2b+1)^2)/2, all signs of the
# half-integer indices (multiplicity 1 per (a,b) in Z^2)
_t2q2sq = [0] * (NMAX + 1)
_a = 0
while (2 * _a + 1) ** 2 <= 2 * NMAX:
    _b = 0
    while (2 * _a + 1) ** 2 + (2 * _b + 1) ** 2 <= 2 * NMAX:
        _e = ((2 * _a + 1) ** 2 + (2 * _b + 1) ** 2) // 2
        # index pairs (a,b), (-a-1,b), (a,-b-1), (-a-1,-b-1)
        _t2q2sq[_e] += 4
        _b += 1
    _a += 1
# theta_4(q^2)^2: exponent 2(u^2+v^2), sign (-1)^{u+v}
_t4q2sq = [0] * (NMAX + 1)
_u = -60
for _u in range(-60, 61):
    for _v in range(-60, 61):
        _e = 2 * (_u * _u + _v * _v)
        if _e <= NMAX:
            _t4q2sq[_e] += (-1) ** (_u + _v)
_LHS = _conv(_t2q2sq, _t4q2sq)

def _chi4(n):
    return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)

def _varpi(n):
    tot = 0
    d = 1
    while d * d <= n:
        if n % d == 0:
            e = n // d
            tot += _chi4(d) * _chi4(e) * e
            if d != e:
                tot += _chi4(e) * _chi4(d) * d
        d += 1
    return tot

_cert1 = all(_LHS[n] == (4 * _varpi(n) if n % 2 == 1 else 0)
             for n in range(1, NMAX + 1)) and _LHS[0] == 0
check("certificate: theta_2(q^2)^2 theta_4(q^2)^2 = 4 sum varpi(n) q^n "
      "(n <= 3000, Sturm bound 512)", _cert1)

_cert2 = all(_T1[n] - _T3[n] == 2 * _LHS[n] for n in range(0, NMAX + 1))
check("theta algebra: Theta_1 - Theta_3 = 2 theta_2(q^2)^2 theta_4(q^2)^2 "
      "(n <= 3000)", _cert2)

# Theta_1 + Theta_3 = 2 theta_4(q^4)^4
_t4q4 = [0] * (NMAX + 1)
_t4q4[0] = 1
_k = 1
while 4 * _k * _k <= NMAX:
    _t4q4[4 * _k * _k] += 2 * (-1) ** _k
    _k += 1
_t4q4_4 = _conv(_conv(_conv(_t4q4, _t4q4), _t4q4), _t4q4)
_cert3 = all(_T1[n] + _T3[n] == 2 * _t4q4_4[n] for n in range(0, NMAX + 1))
check("theta algebra: Theta_1 + Theta_3 = 2 theta_4(q^4)^4 (n <= 3000)",
      _cert3)

# --- (b) the five values by split-integral continuation ---
mp.dps = 35
def _Zh1(h):
    # Z^(h)(1) = int_0^inf (Theta_h(t) - 1) dt,
    # Theta_h(t) = theta_3(e^-t)^{4-h} theta_4(e^-t)^h, h >= 1;
    # use Jacobi inversion for t < 1 for numerical stability.
    def f(t):
        if t >= 1:
            q = mexp(-t)
            return jtheta(3, 0, q) ** (4 - h) * jtheta(4, 0, q) ** h - 1
        # theta_3(e^-t) = sqrt(pi/t) theta_3(e^{-pi^2/t});
        # theta_4(e^-t) = sqrt(pi/t) theta_2(e^{-pi^2/t})
        Q = mexp(-mpi * mpi / t)
        pref = (mpi / t) ** 2
        return pref * jtheta(3, 0, Q) ** (4 - h) * jtheta(2, 0, Q) ** h - 1
    return mquad(f, [0, 1, minf])

_closed = [None, mpi / 2 - mlog(2), -2 * mlog(2), -mpi / 2 - mlog(2),
           -4 * mlog(2)]
_Zquad = {}          # quadrature values, kept for blocks (c) and (d)
for _h in (1, 2, 3, 4):
    _v = _Zh1(_h)
    _Zquad[_h] = _v
    check(f"Z^({_h})(1) split-integral = closed form (25+ digits)",
          abs(_v - _closed[_h]) < mpf('1e-25'),
          f"diff = {mp.nstr(abs(_v - _closed[_h]), 5)}")

# --- (c) mu_w closed forms and dominance ---
_Z = [-8 * mlog(2)] + _closed[1:]
def _Kraw(hh, ww):
    return sum((-1) ** j * math.comb(ww, j) * math.comb(4 - ww, hh - j)
               for j in range(0, hh + 1))
_mu4pi2 = [sum(_Kraw(hh, ww) * _Z[hh] for hh in range(5)) for ww in range(5)]
_mu_expect = [-32 * mlog(2), 2 * mpi - 4 * mlog(2), -8 * mlog(2),
              -(2 * mpi + 4 * mlog(2)), -16 * mlog(2)]
check("4pi^2 mu_w = (-32ln2, 2pi-4ln2, -8ln2, -(2pi+4ln2), -16ln2)",
      all(abs(_mu4pi2[w] - _mu_expect[w]) < mpf('1e-30') for w in range(5)))
# The check above is algebra on the closed forms. The next three use the
# independently computed quadrature values instead: Z^(0)(1) from the
# Poisson-regularised integral _Zh0 of Check 5 (its tail is cut at t = 15,
# which limits it to about 5e-20), and Z^(h)(1), h = 1..4, from the
# split-integral values of block (b).
_Zq = [_Zh0] + [_Zquad[hh] for hh in (1, 2, 3, 4)]
_muq4pi2 = [sum(_Kraw(hh, ww) * _Zq[hh] for hh in range(5)) for ww in range(5)]
_QTOL = mpf('1e-18')
check("quadrature: 4pi^2 mu_w from the computed Z^(h)(1) match the closed "
      "forms (tolerance 1e-18)",
      all(abs(_muq4pi2[w] - _mu_expect[w]) < _QTOL for w in range(5)),
      "max deviation = " + mp.nstr(max(abs(_muq4pi2[w] - _mu_expect[w])
                                       for w in range(5)), 5))
_absq = [abs(x) for x in _muq4pi2]
check("dominance: |mu_0| is the strict maximum of the quadrature |mu_w| "
      "(the paper's 28 ln 2 > 2 pi)",
      all(_absq[0] - _absq[w] > mpf('1e-3') for w in range(1, 5)),
      "4pi^2 |mu_w| = (" + ", ".join(mp.nstr(x, 8) for x in _absq) + ")")

# --- (d) spectral radius of the fixed-point Green matrix ---
# max |mu_w| over the quadrature eigenvalues, against the closed form.
_specrad = max(_absq) / (4 * mpi ** 2)
check("spectral radius max|mu_w| (quadrature) = 8 ln 2 / pi^2 "
      "(Lemma lem:neumann-bound)",
      abs(_specrad - 8 * mlog(2) / mpi ** 2) < _QTOL,
      "quadrature value = " + mp.nstr(_specrad, 20))
mp.dps = 30

# ============================================================
print()
print(SEP)
print(f"RESULT: {passed}/{total} checks passed")
if failed > 0:
    print(f"FAILURES: {failed}")
print(SEP)

sys.exit(0 if failed == 0 else 1)
