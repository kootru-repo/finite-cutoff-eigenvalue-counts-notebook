"""
verify_substrate_noncyclic.py  --  cross-check for Lemma "No chi_orb = 2d in
dimension five and above" (lem:d5-exclusion).

The lemma is about G inside W(B_d) acting on T^d = R^d/Z^d with isolated
fixed points. Its proof reduces the non-cyclic case to the generalized
quaternion 2-groups and closes it analytically, apart from Q_8, Q_16, Q_32 at
d = 8. This script does not prove the lemma and is not needed for it. It is a
cross-check on a wider set of groups: it computes

        chi_orb(G) = (1/|G|) sum_{g != I} det_R(I - g)

exactly for three families of groups with fixed-point-free representations,
in the dimensions d = 8, 12, 16, 20, 24, and confirms that the value 2d does
not occur:

 (B) Binary polyhedral 2T = SL(2,3), 2O, 2I = SL(2,5), acting by d/4 copies of
     the quaternionic 4-dimensional representation: for a unit quaternion
     with scalar part cos(theta), det_R(I - g) = (2 - 2 cos(theta))^2 per
     copy. Exact arithmetic in Q(sqrt2, sqrt5). Part (B') repeats this for
     every mixture of the two Galois-conjugate embeddings of 2O and 2I (the
     icosian action of 2I on E_8 is one of them).
 (C) SL(2,p), p = 7, 11, 13, 17: the group is built over F_p and its element
     orders counted; chi_orb is evaluated by the cyclotomic formula
     det(I - g) = Phi_m(1)^(d/phi(m)). A dimension d is evaluated when it
     passes two filters in the code: d is a sum of copies of n0 and n0 + 2,
     with n0 = p - 1 (p = 1 mod 4) or p + 1 (p = 3 mod 4), and phi(m) | d for
     every element order m. That leaves (p, d) = (7, 24), (13, 12), (13, 24),
     and no dimension for p = 11, 17.
 (D) Dicyclic groups Q_{4k}, 2 <= k < 60: built explicitly, element orders
     counted, same cyclotomic formula. At d = 8 the three groups of the
     lemma's residual case are asserted: Q_8, Q_16, Q_32 give 44, 27, 18.

Part (A) is a preliminary: chi_orb = 5 for Q_{4k}, k = 2..12, in its
four-dimensional quaternionic representation (so never 8).

Not checked here, and not claimed: any statement about all non-cyclic groups
that act freely, about dimensions other than the five listed, or about
groups outside the three families.

Exit code 0 iff every check passes. VERDICT printed at the end.
"""

import sys
import math
from fractions import Fraction as Fr
from collections import Counter, defaultdict

checks = []
def check(name, cond, detail=""):
    checks.append((name, bool(cond), detail))

def say(s=""):
    print(s)
    sys.stdout.flush()

# ============================================================================
# Elementary number theory.
# ============================================================================
def euler_phi(n):
    r, m, p = n, n, 2
    while p * p <= m:
        if m % p == 0:
            while m % p == 0:
                m //= p
            r -= r // p
        p += 1
    if m > 1:
        r -= r // m
    return r

def primes_of(x):
    ps, d, t = [], 2, x
    while d * d <= t:
        if t % d == 0:
            ps.append(d)
            while t % d == 0:
                t //= d
        d += 1
    if t > 1:
        ps.append(t)
    return ps

def is_prime(n):
    return n > 1 and all(n % k for k in range(2, int(n ** 0.5) + 1))

def mult_order(k, m):
    if math.gcd(k, m) != 1:
        return None
    x, o = k % m, 1
    while x != 1:
        x = (x * k) % m
        o += 1
    return o

def prime_factors_set(x):
    f, d = set(), 2
    while d * d <= x:
        while x % d == 0:
            f.add(d)
            x //= d
        d += 1
    if x > 1:
        f.add(x)
    return f


RES = [8, 12, 16, 20, 24]  # the dimensions in which the families are evaluated

def run_structure():
    say("=" * 76)
    say("(A) Preliminary: dicyclic Q_{4k} in its 4-dimensional quaternionic")
    say("    representation, k = 2..12.")
    say("-" * 76)

    # Q_{4k} acts on H = R^4 by unit quaternions.  a^i has eigenangle pi*i/k
    # (det_R = (2-2cos)^2); the 2k elements a^i b have order 4 (det_R = 4).
    # chi_orb = (1/4k)[ sum_i (2-2cos(pi i/k))^2 + 2k*4 ] = (12k+8k)/4k = 5.
    dvals = set()
    for k in range(2, 13):
        s = sum((2.0 - 2.0 * math.cos(math.pi * i / k)) ** 2 for i in range(1, 2 * k))
        s += 2 * k * 4.0
        val = s / (4 * k)
        assert abs(val - round(val)) < 1e-9, (k, val)
        dvals.add(round(val))
    check("(A) dicyclic Q_{4k}, 4-dimensional quaternionic representation: "
          "chi_orb = 5 for all k=2..12, != 8 = 2d", dvals == {5},
          "values=%s" % sorted(dvals))
    say("    Q_8,Q_12,...,Q_48 all give chi_orb(T^4) = 5.")
    return dvals == {5}

# ============================================================================
# (B) Binary polyhedral 2T, 2O, 2I  --  EXACT surds in Q(sqrt2, sqrt5).
# ============================================================================
class Surd:
    __slots__ = ('c',)
    def __init__(self, a=0, b=0, c=0, d=0):
        self.c = [Fr(a), Fr(b), Fr(c), Fr(d)]   # a + b sqrt2 + c sqrt5 + d sqrt10
    def __add__(s, o): return Surd(*[s.c[i] + o.c[i] for i in range(4)])
    def __sub__(s, o): return Surd(*[s.c[i] - o.c[i] for i in range(4)])
    def __mul__(s, o):
        a, b = s.c, o.c
        return Surd(
            a[0]*b[0] + 2*a[1]*b[1] + 5*a[2]*b[2] + 10*a[3]*b[3],
            a[0]*b[1] + a[1]*b[0] + 5*a[2]*b[3] + 5*a[3]*b[2],
            a[0]*b[2] + a[2]*b[0] + 2*a[1]*b[3] + 2*a[3]*b[1],
            a[0]*b[3] + a[3]*b[0] + a[1]*b[2] + a[2]*b[1])
    def pow(s, n):
        r, b = Surd(1), s
        while n:
            if n & 1:
                r = r * b
            b = b * b
            n >>= 1
        return r

HALF = Surd(Fr(1, 2)); NHALF = Surd(Fr(-1, 2)); ZERO = Surd(0); NEG1 = Surd(-1)
INV_SQRT2 = Surd(0, Fr(1, 2), 0, 0)
NEG_INV_SQRT2 = Surd(0, Fr(-1, 2), 0, 0)
PHI_HALF = Surd(Fr(1, 4), 0, Fr(1, 4), 0)         # phi/2     = (1+sqrt5)/4
NEG_PHI_HALF = Surd(Fr(-1, 4), 0, Fr(-1, 4), 0)
PHIM1_HALF = Surd(Fr(-1, 4), 0, Fr(1, 4), 0)      # (phi-1)/2 = (sqrt5-1)/4
NEG_PHIM1_HALF = Surd(Fr(1, 4), 0, Fr(-1, 4), 0)

# (scalar part cos theta as Surd, multiplicity) for each binary polyhedral group.
# run_binpoly() rebuilds each group from unit-quaternion generators and checks
# this table against the scalar parts of the group elements.
BINPOLY = {
    "2T": (24, [(NEG1, 1), (NHALF, 8), (ZERO, 6), (HALF, 8)]),
    "2O": (48, [(NEG1, 1), (NHALF, 8), (ZERO, 18), (HALF, 8),
                (INV_SQRT2, 6), (NEG_INV_SQRT2, 6)]),
    "2I": (120, [(NEG1, 1), (NHALF, 20), (ZERO, 30), (HALF, 20),
                 (PHIM1_HALF, 12), (NEG_PHI_HALF, 12),
                 (PHI_HALF, 12), (NEG_PHIM1_HALF, 12)]),
}

# Unit-quaternion generators (components in Q(sqrt2, sqrt5)), basis 1, i, j, k.
_QI = (ZERO, Surd(1), ZERO, ZERO)
_QJ = (ZERO, ZERO, Surd(1), ZERO)
_QW = (HALF, HALF, HALF, HALF)                       # (1+i+j+k)/2
_QR = (INV_SQRT2, INV_SQRT2, ZERO, ZERO)             # (1+i)/sqrt2
_QT = (PHI_HALF, PHIM1_HALF, HALF, ZERO)             # (phi + i/phi + j)/2
BINPOLY_GENS = {"2T": [_QI, _QJ, _QW], "2O": [_QR, _QW], "2I": [_QI, _QW, _QT]}

def _qmul(p, q):
    a1, b1, c1, d1 = p
    a2, b2, c2, d2 = q
    return (a1*a2 - b1*b2 - c1*c2 - d1*d2,
            a1*b2 + b1*a2 + c1*d2 - d1*c2,
            a1*c2 - b1*d2 + c1*a2 + d1*b2,
            a1*d2 + b1*c2 - c1*b2 + d1*a2)

def _qkey(q):
    return tuple(tuple(x.c) for x in q)

def build_binpoly(name):
    """Closure of the generators under quaternion multiplication, exact.
    Returns {key: quaternion}."""
    one = (Surd(1), ZERO, ZERO, ZERO)
    G = {_qkey(one): one}
    frontier = [one]
    gens = BINPOLY_GENS[name]
    while frontier:
        x = frontier.pop()
        for g in gens:
            y = _qmul(x, g)
            k = _qkey(y)
            if k not in G:
                if len(G) > 240:
                    raise RuntimeError("closure of %s did not terminate" % name)
                G[k] = y
                frontier.append(y)
    return G

def scalar_part_multiset(G):
    """Scalar parts of the non-identity elements, as {coefficients: count}."""
    one = _qkey((Surd(1), ZERO, ZERO, ZERO))
    out = Counter()
    for k, q in G.items():
        if k != one:
            out[tuple(q[0].c)] += 1
    return dict(out)

def chi_orb_binpoly(name, d):
    """EXACT chi_orb in dim d = 4t (t copies of the free quaternionic 4-rep):
    det_R(I - g) = (2 - 2 cos theta_g)^{2t}.  Result is a rational integer."""
    order, avals = BINPOLY[name]
    t = d // 4
    acc = Surd(0)
    two = Surd(2)
    for a, cnt in avals:
        acc = acc + Surd(cnt) * (two - two * a).pow(2 * t)
    val = Surd(acc.c[0] / order, acc.c[1] / order, acc.c[2] / order, acc.c[3] / order)
    assert val.c[1] == 0 and val.c[2] == 0 and val.c[3] == 0, (name, d, val.c)
    assert val.c[0].denominator == 1, (name, d, val.c[0])
    return int(val.c[0])

def run_binpoly():
    say("=" * 76)
    say("(B) Binary polyhedral 2T=SL(2,3), 2O, 2I=SL(2,5)")
    say("    EXACT chi_orb via Q(sqrt2, sqrt5); class table checked against")
    say("    the groups built from unit-quaternion generators.")
    say("-" * 76)
    for name in ("2T", "2O", "2I"):
        order, avals = BINPOLY[name]
        G = build_binpoly(name)
        table = {}
        for a, cnt in avals:
            table[tuple(a.c)] = table.get(tuple(a.c), 0) + cnt
        check("%s: built from quaternion generators, |G| = %d, and the scalar "
              "parts of its elements match the class table" % (name, order),
              len(G) == order and scalar_part_multiset(G) == table,
              "built order %d" % len(G))
    for name in ("2T", "2O", "2I"):
        c4 = chi_orb_binpoly(name, 4)
        check("ANCHOR chi_orb(T^4/%s) = 5 (integer, != 8)" % name, c4 == 5,
              "got %s" % c4)
    hits = []
    for name in ("2T", "2O", "2I"):
        row = []
        for d in RES:
            if d % 4 != 0:
                continue
            c = chi_orb_binpoly(name, d)
            row.append((d, c))
            if c == 2 * d:
                hits.append((name, d, c))
        say("    %s exact chi_orb by d (d=4t): %s" % (name, row))
    check("(B) no binary polyhedral group has chi_orb = 2d (d=4t, residual)",
          not hits, "hits=%s" % hits)
    ok_mixed = run_binpoly_mixed()
    return (not hits) and ok_mixed

# ----------------------------------------------------------------------------
# (B') Mixed Galois embeddings.  The homogeneous t-copy representation of
# 2O / 2I has irrational character for t copies of ONE embedding choice, and
# the GL(d,Z)-realizable actions are the Galois-balanced mixtures: e.g. the
# icosian action of 2I on the E_8 lattice is rho + rho^sigma (sigma: sqrt5 ->
# -sqrt5), cf. Conway-Sloane Ch. 8.  We sweep ALL mixtures (a superset of the
# realizable ones): k conjugated copies + (t-k) plain copies, k = 0..t.
# Each per-element det is (2-2a)^{2(t-k)} (2-2a^sigma)^{2k}; the class
# multiset is sigma-stable, so the group average is rational (asserted).
# ----------------------------------------------------------------------------
def surd_conj(a, which):
    """Galois conjugate on a + b sqrt2 + c sqrt5 + d sqrt10."""
    b = Surd(0)
    if which == 5:       # sqrt5 -> -sqrt5
        b.c = [a.c[0], a.c[1], -a.c[2], -a.c[3]]
    else:                # sqrt2 -> -sqrt2
        b.c = [a.c[0], -a.c[1], a.c[2], -a.c[3]]
    return b

def chi_orb_binpoly_mixed(name, d, k):
    """EXACT chi_orb for (t-k) plain + k Galois-conjugated 4-dim blocks."""
    order, avals = BINPOLY[name]
    which = 5 if name == "2I" else 2
    t = d // 4
    acc = Surd(0)
    two = Surd(2)
    for a, cnt in avals:
        asig = surd_conj(a, which)
        term = (two - two * a).pow(2 * (t - k)) * \
               (two - two * asig).pow(2 * k)
        acc = acc + Surd(cnt) * term
    val = Surd(acc.c[0] / order, acc.c[1] / order,
               acc.c[2] / order, acc.c[3] / order)
    assert val.c[1] == 0 and val.c[2] == 0 and val.c[3] == 0, (name, d, k)
    assert val.c[0].denominator == 1, (name, d, k, val.c[0])
    return int(val.c[0])

def run_binpoly_mixed():
    say("-" * 76)
    say("(B') Mixed Galois embeddings of 2O, 2I (covers the realizable")
    say("     lattice actions, e.g. icosian 2I on E_8 = rho + rho^sigma).")
    c25 = chi_orb_binpoly_mixed("2I", 8, 1)
    check("ANCHOR chi_orb(T^8/2I, icosian rho+rho^sigma on E_8) = 25",
          c25 == 25, "got %s" % c25)
    check("ANCHOR icosian 25 != 16 = 2d at d = 8", c25 != 16)
    c2o = chi_orb_binpoly_mixed("2O", 8, 1)
    check("ANCHOR chi_orb(T^8/2O, mixed rho+rho^sigma) = 26 != 16",
          c2o == 26 and c2o != 16, "got %s" % c2o)
    hits = []
    for name in ("2O", "2I"):
        for d in RES:
            if d % 4 != 0:
                continue
            t = d // 4
            vals = []
            for k in range(t + 1):
                c = chi_orb_binpoly_mixed(name, d, k)
                vals.append(c)
                if c == 2 * d:
                    hits.append((name, d, k, c))
            say("    %s d=%d chi_orb over mixtures k=0..%d: %s"
                % (name, d, t, vals))
    check("(B') no mixed-Galois embedding has chi_orb = 2d (all k, d=4t)",
          not hits, "hits=%s" % hits)
    return not hits

# ============================================================================
# (C) SL(2,p): genuine element-order multiset; exact min free real dim;
#     exact chi_orb for integral (crystallographic) actions.
# ============================================================================
def free_in_dim(order_counts, d):
    return all(d % euler_phi(m) == 0 for m in order_counts if m > 1)

def _prime_base(m):
    """p if m is a power of the prime p, else None."""
    if m < 2:
        return None
    p = 2
    while p * p <= m:
        if m % p == 0:
            q = m
            while q % p == 0:
                q //= p
            return p if q == 1 else None
        p += 1
    return m

def chi_exact(order, order_counts, d):
    """chi_orb of a free integral action in dimension d, from the element-order
    multiset.  Freeness forces every eigenvalue of an element of order m to be
    a primitive m-th root of unity, and integrality makes its characteristic
    polynomial Phi_m^{d/phi(m)}, so det(I - g) = Phi_m(1)^{d/phi(m)}: p^{d/phi(m)}
    when m is a power of the prime p, and 1 otherwise.  Exact (Fraction)."""
    s = Fr(0)
    for m, c in order_counts.items():
        if m <= 1:
            continue
        p = _prime_base(m)
        s += c * (Fr(p) ** (d // euler_phi(m)) if p else Fr(1))
    return s / order

def build_SL2(p):
    G = []
    for a in range(p):
        for b in range(p):
            for c in range(p):
                rhs = (1 + b * c) % p
                if a % p:
                    G.append((a, b, c, (rhs * pow(a, p - 2, p)) % p))
                elif (b * c) % p == (p - 1) % p:
                    for dd in range(p):
                        G.append((0, b, c, dd))
    return G

def _mul2(A, B, p):
    a, b, c, d = A; e, f, g, h = B
    return ((a*e + b*g) % p, (a*f + b*h) % p, (c*e + d*g) % p, (c*f + d*h) % p)

def order_SL2(M, p):
    I = (1, 0, 0, 1); X = M; k = 1
    while X != I:
        X = _mul2(X, M, p); k += 1
    return k

def sl2_min_free_real_dim(p):
    """Dimension used below as the smallest free real representation of
    SL(2,p): p - 1 for p = 1 mod 4, p + 1 for p = 3 mod 4. It only restricts
    which of the five dimensions are evaluated; it is not itself checked."""
    return (p - 1) if p % 4 == 1 else (p + 1)

def run_sl2():
    say("=" * 76)
    say("(C) SL(2,p), p = 7,11,13,17  (SL(2,3)=2T, SL(2,5)=2I done in (B))")
    say("    element orders over F_p; chi_orb where every phi(m) divides d.")
    say("-" * 76)
    hits = []
    evaluated = []
    for p in (7, 11, 13, 17):
        G = build_SL2(p)
        order = p * (p * p - 1)
        check("SL(2,%d): group order %d" % (p, order), len(G) == order, "got %d" % len(G))
        cnt = Counter(order_SL2(M, p) for M in G)
        del cnt[1]
        check("SL(2,%d): unique involution" % p, cnt.get(2, 0) == 1,
              "got %d" % cnt.get(2, 0))
        mfd = sl2_min_free_real_dim(p)
        freedims = sorted({mfd, mfd + 2})
        def reach(t):
            dp = [False] * (t + 1); dp[0] = True
            for i in range(1, t + 1):
                for s in freedims:
                    if i >= s and dp[i - s]:
                        dp[i] = True; break
            return dp[t]
        row = []
        for d in RES:
            if d < mfd or not reach(d) or not free_in_dim(cnt, d):
                continue
            cm = chi_exact(order, cnt, d)
            evaluated.append((p, d))
            row.append((d, str(cm), 2 * d))
            if cm == 2 * d:
                hits.append((p, d, str(cm)))
        say("    SL(2,%d) |G|=%d min-free-dim=%d  chi_orb vs 2d: %s"
            % (p, order, mfd, row))
    check("(C) no SL(2,p), p = 7,11,13,17, has chi_orb = 2d in the dimensions "
          "evaluated: (p, d) = (7, 24), (13, 12), (13, 24)",
          not hits and evaluated == [(7, 24), (13, 12), (13, 24)],
          "hits=%s evaluated=%s" % (hits, evaluated))
    return not hits

# ============================================================================
# (D) Dicyclic / generalized quaternion Q_{4k}.  Free real dims in 4Z.
# ============================================================================
def build_dicyclic(k):
    K = 2 * k
    def mul(x, y):
        i, e = x; i2, e2 = y
        if e == 0:
            return ((i + i2) % K, e2)
        if e2 == 0:
            return ((i - i2) % K, 1)
        return ((i - i2 + k) % K, 0)
    els = [(i, e) for i in range(K) for e in range(2)]
    return els, mul

def order_in(el, mul):
    e = (0, 0); x = el; c = 1
    while x != e:
        x = mul(x, el); c += 1
    return c

def run_dicyclic():
    say("=" * 76)
    say("(D) Dicyclic / generalized quaternion Q_{4k}  (free real dims in 4Z)")
    say("    explicit construction; exact chi_orb on d in {8,12,16,20,24}.")
    say("-" * 76)
    hits = []
    tested = 0
    d8 = {}
    for k in range(2, 60):
        order = 4 * k
        els, mul = build_dicyclic(k)
        cnt = Counter(order_in(el, mul) for el in els if el != (0, 0))
        if cnt.get(2, 0) != 1:
            continue
        for d in RES:
            if d % 4 != 0 or not free_in_dim(cnt, d):
                continue
            tested += 1
            cm = chi_exact(order, cnt, d)
            if d == 8 and order in (8, 16, 32):
                d8[order] = cm
                say("    Q_%d at d=8: chi_orb = %s" % (order, cm))
            if cm == 2 * d:
                hits.append((order, d, str(cm)))
    say("    Q_{4k} (group,d) pairs tested (d in 4Z): %d" % tested)
    d8_ok = (d8 == {8: 44, 16: 27, 32: 18})
    check("(D) d = 8: chi_orb(Q_8), chi_orb(Q_16), chi_orb(Q_32) = 44, 27, 18 "
          "(groups built explicitly; the residual case of lem:d5-exclusion)",
          d8_ok, "got %s" % {k: str(v) for k, v in d8.items()})
    check("(D) no dicyclic / generalized quaternion Q_{4k}, 2 <= k < 60, "
          "reaches chi_orb = 2d (d in {8,12,16,20,24})",
          not hits, "hits=%s" % hits)
    return (not hits) and d8_ok

# ============================================================================
def main():
    say("#" * 76)
    say("# Cross-check for lem:d5-exclusion: chi_orb != 2d on three group families")
    say("#" * 76)
    a = run_structure()
    b = run_binpoly()
    c = run_sl2()
    d = run_dicyclic()

    say("=" * 76)
    passed = sum(1 for _, ok, _ in checks if ok)
    for name, ok, detail in checks:
        line = "[%s] %s" % ("PASS" if ok else "FAIL", name)
        if detail and not ok:
            line += "   (%s)" % detail
        say(line)
    say("-" * 76)
    say("%d/%d checks passed" % (passed, len(checks)))
    all_ok = a and b and c and d and (passed == len(checks))
    say("=" * 76)
    if all_ok:
        say("VERDICT: CROSS-CHECK PASSED.")
        say("  (A) Q_{4k}, k=2..12, 4-dimensional representation: chi_orb = 5.")
        say("  (B) 2T/2O/2I and the Galois mixtures of 2O, 2I, d in {8,12,16,20,24}:")
        say("      exact chi_orb, never 2d; chi_orb(T^4) = 5; icosian 2I on E_8 gives 25.")
        say("  (C) SL(2,p), p=7,11,13,17: chi_orb != 2d in the dimensions evaluated.")
        say("  (D) Q_{4k}, 2 <= k < 60, d in {8,12,16,20,24}: chi_orb != 2d;")
        say("      at d = 8, Q_8, Q_16, Q_32 give 44, 27, 18.")
        say("  Scope: these three families in these five dimensions only. The lemma")
        say("  itself (G inside W(B_d)) is proved in the paper; this run is a cross-check.")
    else:
        say("VERDICT: REMAINING -- see FAIL lines above.")
    say("#" * 76)
    return 0 if all_ok else 1

if __name__ == "__main__":
    sys.exit(main())
