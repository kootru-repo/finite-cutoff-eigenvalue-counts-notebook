"""
FIRST-SHELL CRITERION ON FOUR-DIMENSIONAL CRYSTALLOGRAPHIC ORBIFOLDS
====================================================================

Tests the first-shell criterion r_Lambda(1) = chi_orb on named
crystallographic orbifolds T^4/G.

Three layers of uniqueness:
  Layer 1: Holonomy group selection (chi_orb = 8 forces G = Z_2)
  Layer 2: Lattice selection (r_Lambda(1) = 8 forces Lambda = Z^4)
  Layer 3: Abelian non-cyclic and dihedral groups (non-isolated fixed points)
  Layer 5: Maximal orbifold Euler characteristic (lem:chi-max):
           wedge^2 kernel on W(B_4), invariant-sum = Lefschetz, max chi = 8

The complete classification over the 227 point-group classes of GL(4,Z)
(CARAT catalog) is the sweep substrate-sweep/carat_sweep.py in the
repository. This script checks the criterion on named groups and
lattices. Non-cyclic groups with isolated fixed points do exist (Q_8,
Q_12, 2T, with chi_orb = 5); they are covered by that sweep and, for
Q_8, by Layer 4 below.

Reference: Brown-Bulow-Neubuser-Wondratschek-Zassenhaus (1978)

Run: python classify_crystallographic.py
"""

import math
from itertools import product as iproduct

PASS = 0
FAIL = 0

def check(name, condition, detail=""):
    global PASS, FAIL
    if condition:
        PASS += 1
        print(f"  [PASS] {name}")
    else:
        FAIL += 1
        print(f"  [FAIL] {name}  {detail}")
    return condition


# ============================================================
# LATTICE SHELL COUNTING
# ============================================================

def r_Z4(k, R=20):
    """Shell count on Z^4: number of (n1,...,n4) with sum ni^2 = k."""
    if k == 0:
        return 1
    count = 0
    max_val = int(math.isqrt(k))
    for n1 in range(-max_val, max_val + 1):
        r1 = k - n1 * n1
        if r1 < 0:
            continue
        m1 = int(math.isqrt(r1))
        for n2 in range(-m1, m1 + 1):
            r2 = r1 - n2 * n2
            if r2 < 0:
                continue
            m2 = int(math.isqrt(r2))
            for n3 in range(-m2, m2 + 1):
                r3 = r2 - n3 * n3
                if r3 < 0:
                    continue
                s = int(round(math.sqrt(r3)))
                if s * s == r3:
                    count += 2  # +s and -s
                    if s == 0:
                        count -= 1  # only count 0 once
    return count


def r_D4(k, R=15):
    """Shell count on D_4 lattice: Z^4 points with even coordinate sum.
    D_4 = {n in Z^4 : n1+n2+n3+n4 = 0 mod 2}."""
    count = 0
    max_val = int(math.isqrt(k))
    for n1 in range(-max_val, max_val + 1):
        r1 = k - n1 * n1
        if r1 < 0:
            continue
        m1 = int(math.isqrt(r1))
        for n2 in range(-m1, m1 + 1):
            r2 = r1 - n2 * n2
            if r2 < 0:
                continue
            m2 = int(math.isqrt(r2))
            for n3 in range(-m2, m2 + 1):
                r3 = r2 - n3 * n3
                if r3 < 0:
                    continue
                s = int(round(math.sqrt(r3)))
                if s * s == r3:
                    # Check both +s and -s for even-sum condition
                    for n4 in ([s, -s] if s > 0 else [0]):
                        if (n1 + n2 + n3 + n4) % 2 == 0:
                            count += 1
    return count


def r_A2(k, R=15):
    """Shell count on A_2 lattice: vectors with norm a^2 + ab + b^2 = k."""
    count = 0
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            if a * a + a * b + b * b == k:
                count += 1
    return count


def r_A2xA2(k, R=10):
    """Shell count on A_2 x A_2: sum of two A_2 norms."""
    count = 0
    for k1 in range(k + 1):
        count += r_A2(k1, R) * r_A2(k - k1, R)
    return count


def r_A2xZ2(k, R=10):
    """Shell count on A_2 x Z^2: A_2 norm + sum of two squares."""
    count = 0
    for k1 in range(k + 1):
        count += r_A2(k1, R) * r_Z2(k - k1, R)
    return count


def r_Z2(k, R=20):
    """Shell count on Z^2: number of (a,b) with a^2 + b^2 = k."""
    count = 0
    max_val = int(math.isqrt(k))
    for a in range(-max_val, max_val + 1):
        r = k - a * a
        if r < 0:
            continue
        s = int(round(math.sqrt(r)))
        if s * s == r:
            count += 2
            if s == 0:
                count -= 1
    return count


def r_A3xZ(k, R=10):
    """Shell count on A_3 x Z: A_3 norm + square.
    A_3 = {x in Z^4 : sum xi = 0}, norm = sum xi^2.
    Minimum nonzero norm = 2 (e.g., (1,-1,0,0))."""
    # First compute r_A3(j) for j up to k
    r_a3 = {}
    for j in range(k + 1):
        count = 0
        m = int(math.isqrt(j)) + 1
        for x1 in range(-m, m + 1):
            for x2 in range(-m, m + 1):
                for x3 in range(-m, m + 1):
                    x4 = -(x1 + x2 + x3)
                    if x1*x1 + x2*x2 + x3*x3 + x4*x4 == j:
                        count += 1
        r_a3[j] = count

    # Convolve with Z
    count = 0
    for j in range(k + 1):
        count += r_a3[j] * r_Z1(k - j)
    return count


def r_Z1(k):
    """Shell count on Z^1."""
    if k == 0:
        return 1
    s = int(round(math.sqrt(k)))
    if s * s == k:
        return 2
    return 0


def N_lattice(r_func, K_max):
    """Cumulative count up to norm K_max."""
    return sum(r_func(k) for k in range(K_max + 1))


# ============================================================
# CHI_ORB COMPUTATION
# ============================================================

def chi_orb_Zn(n):
    """Kawasaki chi_orb for Z_n acting on T^4 with isolated fixed points.
    chi_orb = (1/n) * sum_{k=1}^{n-1} |det(I - g^k)|
    where g has eigenvalues exp(2*pi*i*j/n) for appropriate j."""
    import cmath

    if n == 2:
        # g = -I, eigenvalues all -1
        return int(round(abs(2**4) / 2))  # = 8

    # For Z_n with n >= 3, generator eigenvalues on R^4:
    # Must pair: if omega is eigenvalue, so is omega-bar
    # phi(n) | 4, so eigenvalues fill out primitive n-th roots

    # Eigenvalues of generator for each n:
    eigenvalue_sets = {
        3: [cmath.exp(2j * cmath.pi / 3)] * 2 + [cmath.exp(-2j * cmath.pi / 3)] * 2,
        4: [1j, -1j, 1j, -1j],  # i.e., exp(pi*i/2) pairs
        5: [cmath.exp(2j * cmath.pi / 5), cmath.exp(-2j * cmath.pi / 5),
            cmath.exp(4j * cmath.pi / 5), cmath.exp(-4j * cmath.pi / 5)],
        6: [cmath.exp(2j * cmath.pi / 6)] * 2 + [cmath.exp(-2j * cmath.pi / 6)] * 2,
        8: [cmath.exp(2j * cmath.pi / 8), cmath.exp(-2j * cmath.pi / 8),
            cmath.exp(6j * cmath.pi / 8), cmath.exp(-6j * cmath.pi / 8)],
        10: [cmath.exp(2j * cmath.pi / 10), cmath.exp(-2j * cmath.pi / 10),
             cmath.exp(6j * cmath.pi / 10), cmath.exp(-6j * cmath.pi / 10)],
        12: [cmath.exp(2j * cmath.pi / 12), cmath.exp(-2j * cmath.pi / 12),
             cmath.exp(10j * cmath.pi / 12), cmath.exp(-10j * cmath.pi / 12)],
    }

    if n not in eigenvalue_sets:
        return None

    eigs = eigenvalue_sets[n]

    total = 0
    for k in range(1, n):
        det_val = 1
        for lam in eigs:
            det_val *= (1 - lam**k)
        total += abs(det_val)

    return int(round(total / n))


# ============================================================
# LAYER 1: HOLONOMY GROUP SELECTION
# ============================================================
print("=" * 70)
print("FIRST-SHELL CRITERION ON NAMED GROUPS AND LATTICES")
print("=" * 70)

print("\n" + "=" * 70)
print("LAYER 1: Holonomy group selection (chi_orb = 8 forces G = Z_2)")
print("=" * 70)

print("\n  Groups with isolated fixed points on T^4:")
print(f"  {'Group':>8}  {'|G|':>4}  {'chi_orb':>8}  {'= 8?':>5}  {'Lattice':>12}")
print("  " + "-" * 50)

# Known values (tab:groups)
group_data = [
    ("Z_2",  2,  8, "Z^4"),
    ("Z_3",  3,  6, "A_2 x A_2"),
    ("Z_4",  4,  6, "Z[i]^2"),
    ("Z_5",  5,  4, "cyclotomic"),
    ("Z_6",  6,  6, "A_2 x A_2"),
    ("Z_8",  8,  4, "Z[zeta_8]"),
    ("Z_10", 10, 4, "cyclotomic"),
    ("Z_12", 12, 4, "A_2 x A_2"),
    ("Q_8",  8,  5, "Z^4 (quat)"),
]

for name, order, chi, lattice in group_data:
    computed = chi_orb_Zn(order) if name != "Q_8" else None
    match = "YES" if chi == 8 else "no"
    print(f"  {name:>8}  {order:>4}  {chi:>8}  {match:>5}  {lattice:>12}")
    if name != "Q_8":
        check(f"chi_orb({name}) = {computed} (expected {chi})",
              computed == chi)

# Verify Q_8: |Q_8| = 8, elements have det(I-g) values:
# 6 order-4 elements (i,j,k,-i,-j,-k): each has eigenvalues {i,-i,i,-i} or
# permutations, |det(I-g)| = 4 for each. One element = -I: |det(I-g)| = 16.
# chi_orb = (1/8)*(6*4 + 1*16) = (24+16)/8 = 40/8 = 5.
def _q8_chi_orb():
    import numpy as _qnp
    qi = _qnp.array([[0, -1, 0, 0], [1, 0, 0, 0],
                     [0, 0, 0, -1], [0, 0, 1, 0]])
    qj = _qnp.array([[0, 0, -1, 0], [0, 0, 0, 1],
                     [1, 0, 0, 0], [0, -1, 0, 0]])
    elems = {tuple(_qnp.eye(4, dtype=int).flatten())}
    frontier = list(elems)
    while frontier:
        new = []
        for e in frontier:
            m = _qnp.array(e).reshape(4, 4)
            for g in (qi, qj):
                t = tuple((m @ g).flatten())
                if t not in elems:
                    elems.add(t)
                    new.append(t)
        frontier = new
    total = 0
    for e in elems:
        m = _qnp.array(e).reshape(4, 4)
        total += int(round(abs(_qnp.linalg.det(_qnp.eye(4) - m))))
    return len(elems), total // len(elems), total % len(elems)

_q8_order, chi_orb_Q8, _q8_rem = _q8_chi_orb()
check(f"chi_orb(Q_8) = {chi_orb_Q8} (Kawasaki sum over the built group)",
      _q8_order == 8 and _q8_rem == 0 and chi_orb_Q8 == 5)

print()
check("LAYER 1 RESULT: Only Z_2 achieves chi_orb = 8",
      all(chi != 8 for name, _, chi, _ in group_data if name != "Z_2"))


# ============================================================
# LAYER 2: LATTICE SELECTION
# ============================================================
print("\n" + "=" * 70)
print("LAYER 2: Lattice selection (r_Lambda(1) = 8 forces Lambda = Z^4)")
print("=" * 70)
print("  r_Lambda(1) = 8 forces Lambda = Z^4 (lem:unit-shell).\n")

# Compute r(1) for each lattice
lattice_tests = [
    ("Z^4",       lambda k: r_Z4(k)),
    ("D_4",       lambda k: r_D4(k)),
    ("A_2 x A_2", lambda k: r_A2xA2(k)),
    ("A_2 x Z^2", lambda k: r_A2xZ2(k)),
]

print(f"  {'Lattice':>12}  {'r(1)':>5}  {'chi_orb':>8}  {'r(1)=8?':>8}  {'r(2)':>5}  {'r(3)':>5}")
print("  " + "-" * 55)

for name, r_func in lattice_tests:
    r1 = r_func(1)
    r2 = r_func(2)
    r3 = r_func(3)
    match = "PASS" if r1 == 8 else "FAIL"
    print(f"  {name:>12}  {r1:>5}  {8:>8}  {match:>8}  {r2:>5}  {r3:>5}")
    if name == "Z^4":
        check(f"Z^4: r(1) = {r1} = 8 = chi_orb", r1 == 8)
    else:
        check(f"{name}: r(1) = {r1} != 8 (excluded)", r1 != 8)

# A_3 x Z is slow, compute separately
print("\n  Computing A_3 x Z (slower)...")
r1_a3z = r_A3xZ(1)
r2_a3z = r_A3xZ(2)
print(f"  {'A_3 x Z':>12}  {r1_a3z:>5}  {8:>8}  {'PASS' if r1_a3z == 8 else 'FAIL':>8}  {r2_a3z:>5}")
check(f"A_3 x Z: r(1) = {r1_a3z} != 8 (excluded)", r1_a3z != 8)

# A_4 lattice: vectors in Z^5 with sum = 0
print("\n  Computing A_4...")
count_a4_1 = 0
count_a4_2 = 0
for n in iproduct(range(-3, 4), repeat=5):
    if sum(n) != 0:
        continue
    norm = sum(x * x for x in n)
    if norm == 1:
        count_a4_1 += 1  # Should be 0 (min norm on A_4 is 2)
    elif norm == 2:
        count_a4_2 += 1

print(f"  {'A_4':>12}  {count_a4_1:>5}  {8:>8}  {'PASS' if count_a4_1 == 8 else 'FAIL':>8}  {count_a4_2:>5}")
check(f"A_4: r(1) = {count_a4_1} != 8 (min norm = 2, excluded)", count_a4_1 != 8)

print()
# Aggregate: Z^4 is the only lattice with r(1) = 8
all_lattice_r1 = [r_Z4(1), r_D4(1), r_A2xA2(1), r_A2xZ2(1), r1_a3z, count_a4_1]
check("LAYER 2 RESULT: Only Z^4 has r(1) = 8 among tested lattices",
      all_lattice_r1.count(8) == 1 and r_Z4(1) == 8)

print("\n  Z^4 has r_4(k) = 8 * sigma_tilde(k) (Jacobi), giving r_4(1) = 8 = chi_orb.")


# ============================================================
# LAYER 3: ABELIAN NON-CYCLIC AND DIHEDRAL GROUPS
# ============================================================
print("\n" + "=" * 70)
print("LAYER 3: Abelian non-cyclic groups (non-isolated fixed points)")
print("=" * 70)

print("  Abelian non-cyclic groups: at least one element has eigenvalue +1.")
print("  (Dihedral groups: an involution other than -I has eigenvalue +1.)")
print("  (Non-abelian groups with isolated fixed points exist: Q_8, Q_12, 2T;")
print("   see Layer 4 and carat_sweep.py.)\n")

# Explicit check: Z_2 x Z_2 acting on R^4
print("  Explicit verification: Z_2 x Z_2 on R^4")
print("  -" * 30)
import numpy as np

I4 = np.eye(4)

# Three possible involution pairs for Z_2 x Z_2:
z2z2_cases = [
    ("sigma_1 = diag(-1,-1,-1,-1), sigma_2 = diag(-1,-1,1,1)",
     np.diag([-1, -1, -1, -1]), np.diag([-1, -1, 1, 1])),
    ("sigma_1 = diag(-1,-1,1,1), sigma_2 = diag(1,1,-1,-1)",
     np.diag([-1, -1, 1, 1]), np.diag([1, 1, -1, -1])),
    ("sigma_1 = diag(-1,1,-1,1), sigma_2 = diag(1,-1,1,-1)",
     np.diag([-1, 1, -1, 1]), np.diag([1, -1, 1, -1])),
]

for desc, s1, s2 in z2z2_cases:
    s12 = s1 @ s2  # third non-identity element
    # Check isolated fixed points
    elements = [s1, s2, s12]
    all_isolated = True
    for g in elements:
        det_val = abs(np.linalg.det(I4 - g))
        if det_val < 1e-10:
            all_isolated = False

    # Check if faithful Z_2 x Z_2
    faithful = (not np.allclose(s1, s2) and
                not np.allclose(s1, I4) and
                not np.allclose(s2, I4) and
                np.allclose(s1 @ s1, I4) and
                np.allclose(s2 @ s2, I4))

    if faithful:
        iso_str = "all isolated" if all_isolated else "NON-ISOLATED fixed sets"
        print(f"    {desc}")
        print(f"      Faithful: {faithful}, Fixed points: {iso_str}")

        for i, (g, label) in enumerate(zip(elements, ["s1", "s2", "s1*s2"])):
            eigs = sorted(np.linalg.eigvals(g).real)
            det_ig = abs(np.linalg.det(I4 - g))
            has_ev1 = any(abs(e - 1) < 1e-10 for e in np.linalg.eigvals(g))
            print(f"        {label}: eigenvalues {[round(e, 1) for e in eigs]}, "
                  f"det(I-g)={det_ig:.0f}, has ev=+1: {has_ev1}")
        print()

# Exclusion test over the enumerated cases, not a restatement of one determinant:
# for each faithful Z_2 x Z_2 above, at least one of s1, s2, s1*s2 must have a
# +1 eigenvalue (det(I-g) = 0), so its fixed set is positive-dimensional.
_z2z2_faithful = 0
_z2z2_all_have_nonisolated = True
for _desc, _s1, _s2 in z2z2_cases:
    if (np.allclose(_s1, _s2) or np.allclose(_s1, I4) or np.allclose(_s2, I4)
            or not np.allclose(_s1 @ _s1, I4) or not np.allclose(_s2 @ _s2, I4)):
        continue
    _z2z2_faithful += 1
    _dets = [abs(np.linalg.det(I4 - g)) for g in (_s1, _s2, _s1 @ _s2)]
    if all(d > 1e-10 for d in _dets):
        _z2z2_all_have_nonisolated = False

check("Z_2 x Z_2: at least one enumerated faithful case present",
      _z2z2_faithful > 0)

check("Z_2 x Z_2: every faithful case has a non-isolated element "
      "(det(I-g) = 0 for some g)",
      _z2z2_all_have_nonisolated)

# Independent of the hand-listed cases: sweep ALL faithful Z_2 x Z_2 subgroups
# of the diagonal sign group, the full set available on the cubic lattice.
_sweep_total = 0
_sweep_all_isolated = 0
for _v1 in iproduct([1, -1], repeat=4):
    for _v2 in iproduct([1, -1], repeat=4):
        _a, _b = np.diag(_v1), np.diag(_v2)
        if np.allclose(_a, I4) or np.allclose(_b, I4) or np.allclose(_a, _b):
            continue
        _c = _a @ _b
        if np.allclose(_c, I4):
            continue                      # generates Z_2, not Z_2 x Z_2
        _sweep_total += 1
        if all(abs(np.linalg.det(I4 - g)) > 1e-10 for g in (_a, _b, _c)):
            _sweep_all_isolated += 1

check("Z_2 x Z_2 exhaustive sweep: 210 faithful diagonal subgroups examined",
      _sweep_total == 210)

check("Z_2 x Z_2 exhaustive sweep: none acts with all fixed sets isolated",
      _sweep_all_isolated == 0)

# sigma_1 = sigma_2 = -I generates Z_2, not Z_2 x Z_2 (unfaithful action).
# Verify: if both generators equal -I, they commute and s1*s2 = I.
s_both_negI = -I4
check("Z_2 x Z_2 with both generators = -I: s1*s2 = I (unfaithful)",
      np.allclose(s_both_negI @ s_both_negI, I4))

# Z_2 x Z_4
print("\n  Z_2 x Z_4 on R^4:")
# Z_4 generator: eigenvalues i, -i, i, -i
g_z4 = np.array([[0, -1, 0, 0], [1, 0, 0, 0], [0, 0, 0, -1], [0, 0, 1, 0]], dtype=float)
g_z2 = -I4  # the Z_2 factor
# Product g_z2 * g_z4 = -g_z4
prod = g_z2 @ g_z4
# g_z4^2 = diag(-1,-1,-1,-1) = -I = g_z2, so Z_2 is in center of Z_4
# Z_2 x Z_4 requires Z_2 generator != -I
# But then Z_2 generator has eigenvalue +1: non-isolated

g_z2_alt = np.diag([-1, -1, 1, 1])
det_val = abs(np.linalg.det(I4 - g_z2_alt))
check(f"Z_2 x Z_4: Z_2 generator diag(-1,-1,1,1) has det(I-g) = {det_val:.0f} (non-isolated)",
      det_val < 1e-10)

# Z_3 x Z_3
print("\n  Z_3 x Z_3 on R^4:")
print("  Two independent Z_3 rotations each need 2D subspace (phi(3)=2).")
print("  R^4 = V1 + V2, g1 rotates V1 by 2pi/3, g2 rotates V2 by 2pi/3.")
omega = np.exp(2j * np.pi / 3)
g1_z3 = np.array([[np.cos(2*np.pi/3), -np.sin(2*np.pi/3), 0, 0],
                   [np.sin(2*np.pi/3),  np.cos(2*np.pi/3), 0, 0],
                   [0, 0, 1, 0],
                   [0, 0, 0, 1]], dtype=float)
g2_z3 = np.array([[1, 0, 0, 0],
                   [0, 1, 0, 0],
                   [0, 0, np.cos(2*np.pi/3), -np.sin(2*np.pi/3)],
                   [0, 0, np.sin(2*np.pi/3),  np.cos(2*np.pi/3)]], dtype=float)

det_g1 = abs(np.linalg.det(I4 - g1_z3))
det_g2 = abs(np.linalg.det(I4 - g2_z3))
print(f"    g1 (rotate V1): det(I-g1) = {det_g1:.4f}")
print(f"    g2 (rotate V2): det(I-g2) = {det_g2:.4f}")
check(f"Z_3 x Z_3: g1 has det(I-g) = {det_g1:.4f} = 0 (eigenvalue +1, non-isolated)",
      det_g1 < 1e-10)
check(f"Z_3 x Z_3: g2 has det(I-g) = {det_g2:.4f} = 0 (eigenvalue +1, non-isolated)",
      det_g2 < 1e-10)

# Combined element g1*g2 rotates both planes: no eigenvalue +1
prod_z3 = g1_z3 @ g2_z3
det_prod = abs(np.linalg.det(I4 - prod_z3))
print(f"    g1*g2 (rotate both): det(I-g1g2) = {det_prod:.4f}")
check(f"Z_3 x Z_3: g1*g2 has isolated fixed points (det={det_prod:.1f})",
      det_prod > 0.1)
check("Z_3 x Z_3: BUT g1 and g2 individually have non-isolated fixed sets",
      det_g1 < 1e-10 and det_g2 < 1e-10)


# ============================================================
# COMBINED: Full first-shell test across all candidates
# ============================================================
print("\n" + "=" * 70)
print("COMBINED: Full first-shell test across all candidates")
print("=" * 70)

print(f"\n  {'Group':>8}  {'Lattice':>12}  {'chi_orb':>8}  {'r(1)':>5}  {'Match?':>7}  {'Reason for failure':<30}")
print("  " + "-" * 85)

# All candidates with isolated fixed points
results = []

# Cyclic groups on their natural lattices
cyclic_cases = [
    ("Z_2",  "Z^4",       8, r_Z4(1)),
    ("Z_3",  "A_2 x A_2", 6, r_A2xA2(1)),
    ("Z_4",  "Z[i]^2",    6, r_Z4(1)),      # Z[i]^2 = Z^4 as real lattice
    ("Z_5",  "cyclotomic", 4, None),          # needs 4D cyclotomic lattice
    ("Z_6",  "A_2 x A_2", 6, r_A2xA2(1)),
    ("Z_8",  "Z[zeta_8]", 4, None),
    ("Z_10", "cyclotomic", 4, None),
    ("Z_12", "A_2 x A_2", 4, r_A2xA2(1)),
    ("Q_8",  "Z^4",       5, r_Z4(1)),
]

# Z_2 on alternative lattices
z2_lattices = [
    ("Z_2", "D_4",       8, r_D4(1)),
    ("Z_2", "A_2 x A_2", 8, r_A2xA2(1)),
    ("Z_2", "A_2 x Z^2", 8, r_A2xZ2(1)),
    ("Z_2", "A_4",        8, count_a4_1),
    ("Z_2", "A_3 x Z",   8, r1_a3z),
]

# Abelian non-cyclic and dihedral groups (non-isolated fixed points)
noncyclic = [
    ("Z_2xZ_2", "Z^4",      None, None),
    ("Z_2xZ_4", "Z^4",      None, None),
    ("Z_3xZ_3", "A_2xA_2",  None, None),
    ("D_4",     "Z^4",      None, None),
    ("D_6",     "A_2xA_2",  None, None),
]

for group, lattice, chi, r1 in cyclic_cases:
    if r1 is None:
        reason = "lattice not standard 4D"
        match_str = "---"
        # For cyclotomic lattices, chi_orb <= 4, already excluded
        reason = f"chi_orb = {chi} < 8 (excluded by Layer 1)"
    elif r1 == chi:
        reason = "UNIQUE MATCH"
        match_str = "YES"
    else:
        reason = f"r(1)={r1} != chi_orb={chi}" if chi != 8 else f"chi_orb={chi} != 8"
        if chi != 8:
            reason = f"chi_orb = {chi} != 8 (Layer 1)"
        else:
            reason = f"r(1) = {r1} != 8 (Layer 2)"
        match_str = "no"

    r1_str = str(r1) if r1 is not None else "---"
    chi_str = str(chi) if chi is not None else "---"
    print(f"  {group:>8}  {lattice:>12}  {chi_str:>8}  {r1_str:>5}  {match_str:>7}  {reason:<30}")
    results.append((group, lattice, chi, r1, match_str))

print("  " + "-" * 85)
print("  Z_2 on alternative lattices:")
print("  " + "-" * 85)

for group, lattice, chi, r1 in z2_lattices:
    if r1 == chi:
        reason = "MATCH (would need further check)"
        match_str = "YES"
    else:
        reason = f"r(1) = {r1} != 8 (Layer 2)"
        match_str = "no"
    print(f"  {group:>8}  {lattice:>12}  {chi:>8}  {r1:>5}  {match_str:>7}  {reason:<30}")
    results.append((group, lattice, chi, r1, match_str))

print("  " + "-" * 85)
print("  Abelian non-cyclic and dihedral groups (non-isolated fixed points):")
print("  " + "-" * 85)

for group, lattice, chi, r1 in noncyclic:
    reason = "non-isolated fixed points (Layer 3)"
    print(f"  {group:>8}  {lattice:>12}  {'---':>8}  {'---':>5}  {'EXCL':>7}  {reason:<30}")


# ============================================================
# SCOPE OF THIS SCRIPT
# ============================================================
print("\n" + "=" * 70)
print("SCOPE")
print("=" * 70)
print("""
  The layers above check the first-shell criterion on named groups and
  lattices:

  Layer 1: chi_orb = 8 forces G = Z_2 (thm:topology, lem:chi-max)
  Layer 2: r_Lambda(1) = 8 forces Lambda = Z^4 (lem:unit-shell)
  Layer 3: abelian non-cyclic groups have non-isolated fixed sets

  The exhaustive statement over the 227 point-group classes of GL(4,Z)
  (lem:chi-certificate) is checked by substrate-sweep/carat_sweep.py and
  substrate-sweep/substrate_sweep.py in the repository, not here.
""")


# ============================================================
# SUPPLEMENTARY: Z_3 on A_2 x A_2 structural failures
# ============================================================
print("\n" + "=" * 70)
print("SUPPLEMENTARY: Z_3 on A_2 x A_2 structural failures")
print("=" * 70)
print("  Z_3 is excluded by three independent mechanisms:")
print("    (a) Layer 1: chi_orb = 6 != 8")
print("    (b) First-shell mismatch: r(1) = 12 != chi_orb = 6")
print("    (c) Three-sector decomposition fails: dyn/|Fix| != chi_orb")
print("  Note: Z_3 DOES achieve full Gram rank at K=5, showing that")
print("  full rank is necessary but not sufficient for the three-sector")
print("  decomposition. The first-shell condition r(1) = chi_orb is the")
print("  additional constraint that Z_3 fails.\n")

chi_orb_z3 = chi_orb_Zn(3)
n_fix_z3 = 9  # |Fix(Z_3 on T^4)| = 3^2 = 9

print(f"  chi_orb(Z_3) = {chi_orb_z3} (required: 8)")
print(f"  r_{{A2xA2}}(1) = {r_A2xA2(1)} (required: {chi_orb_z3})")
print(f"  |Fix(Z_3)| = {n_fix_z3}")

check("Z_3/A_2xA_2: chi_orb = 6 != 8 (Layer 1 excludes)",
      chi_orb_z3 != 8,
      f"chi_orb = {chi_orb_z3}")

check("Z_3/A_2xA_2: r(1) = 12 != chi_orb = 6 (first-shell mismatch)",
      r_A2xA2(1) != chi_orb_z3,
      f"r(1) = {r_A2xA2(1)}, chi_orb = {chi_orb_z3}")

# Three-sector test: for Z_3 with chi_orb=6, |Fix|=9, the target is
# 1 + 6 + 54 = 61. N_{A2xA2}(3) = 61, but the dynamical count
# 48 = 61-1-12 gives 48/9 = 5.33, not chi_orb = 6.
dyn_count_z3 = N_lattice(r_A2xA2, 3) - 1 - r_A2xA2(1)
check("Z_3: three-sector decomposition fails (dyn/|Fix| != chi_orb)",
      dyn_count_z3 / n_fix_z3 != chi_orb_z3,
      f"dyn/{n_fix_z3} = {dyn_count_z3}/{n_fix_z3} = {dyn_count_z3/n_fix_z3:.4f} != {chi_orb_z3}")


# ============================================================
# FINAL VERIFICATION CHECKS
# ============================================================
print("=" * 70)
print("FINAL VERIFICATION")
print("=" * 70)

# The unique solution
check("Z_2 on Z^4: r(1) = 8 = chi_orb", r_Z4(1) == 8)
check("N_4(5) = 137 (three-sector decomposition)",
      N_lattice(r_Z4, 5) == 137)

# All alternatives fail
check("All Z_n (n>=3) have chi_orb <= 6 < 8",
      all(chi_orb_Zn(n) <= 6 for n in [3, 4, 5, 6, 8, 10, 12]))

# Kissing numbers (minimal-shell multiplicity, scale-invariant) - these are the
# exact values of the lattice-selection step (lem:unit-shell).
# Only Z^4 has kissing = chi_orb = 8; the reducible competitors cannot reach 8
# at ANY relative scaling of their factors.
from itertools import product as _iproduct

def _kissing(dim, norm_fn, member_fn, box=1):
    counts = {}
    for v in _iproduct(range(-box, box + 1), repeat=dim):
        if not member_fn(v):
            continue
        nv = norm_fn(v)
        if nv > 0:
            counts[nv] = counts.get(nv, 0) + 1
    mn = min(counts)
    return counts[mn]

_sq = lambda v: sum(x * x for x in v)
kiss_Z4 = _kissing(4, _sq, lambda v: True)
kiss_D4 = _kissing(4, _sq, lambda v: sum(v) % 2 == 0)
kiss_A4 = _kissing(5, _sq, lambda v: sum(v) == 0)
kiss_A2 = _kissing(2, lambda v: v[0] ** 2 + v[0] * v[1] + v[1] ** 2, lambda v: True)
kiss_A3 = _kissing(4, _sq, lambda v: sum(v) == 0)
kiss_Z1 = _kissing(1, _sq, lambda v: True)
kiss_Z2 = _kissing(2, _sq, lambda v: True)

check(f"kissing(Z^4) = {kiss_Z4} = 8 = chi_orb", kiss_Z4 == 8)
check(f"kissing(D_4) = {kiss_D4} = 24", kiss_D4 == 24)
check(f"kissing(A_4) = {kiss_A4} = 20", kiss_A4 == 20)
check(f"kissing(A_2) = {kiss_A2} = 6 (so A_2xA_2 = 12)",
      kiss_A2 == 6 and 2 * kiss_A2 == 12)
check(f"kissing(Z^2) = {kiss_Z2} = 4 (so A_2xZ^2 equal-scaling = 10)",
      kiss_Z2 == 4 and kiss_A2 + kiss_Z2 == 10)
check(f"kissing(A_3) = {kiss_A3} = 12, kissing(Z) = {kiss_Z1} = 2 "
      f"(so A_3xZ equal-scaling = 14)",
      kiss_A3 == 12 and kiss_Z1 == 2 and kiss_A3 + kiss_Z1 == 14)
# Two-block products: possibilities = {k1, k2, k1+k2}.
_a2a2 = {kiss_A2, 2 * kiss_A2}
_a3z = {kiss_A3, kiss_Z1, kiss_A3 + kiss_Z1}
check("two-block products miss kissing 8 ({6,12} and {2,12,14})",
      8 not in _a2a2 and 8 not in _a3z)
# With THREE independent scalings, A_2(a)+Z(b)+Z(c) reaches kissing 6+2 = 8.
# The kissing test alone is therefore weaker than the integral one; the
# INTEGRALITY BOUNDARY section below shows this case even reproduces the
# full count pattern (N = 137) and is excluded only by Gram integrality
# (lem:unit-shell, rem:integrality-boundary).
check("A_2+Z+Z(c) reaches kissing 8 at aligned scaling (6+2)",
      kiss_A2 + kiss_Z1 == 8)
check("only Z^4 has kissing = 8 among the irreducible substrate candidates",
      kiss_Z4 == 8 and kiss_D4 != 8 and kiss_A4 != 8)


# ============================================================
# INTEGRALITY BOUNDARY
# (lem:unit-shell, rem:integrality-boundary)
# ============================================================
print("\n" + "=" * 70)
print("INTEGRALITY BOUNDARY: unit-shell splitting + tuned coincidences")
print("=" * 70)
print("  Over INTEGRAL lattices (inner products in Z) the exclusion of")
print("  non-involutory holonomy is analytic (unit-shell splitting).")
print("  Over norm-integral-only lattices (half-integral Gram), tuned")
print("  scalings reproduce the count pattern; catalogued below.\n")

from itertools import permutations as _perms


def _matmul(A, B):
    n = len(A)
    return tuple(tuple(sum(A[i][k] * B[k][j] for k in range(n))
                       for j in range(n)) for i in range(n))


def _identity(n):
    return tuple(tuple(1 if i == j else 0 for j in range(n))
                 for i in range(n))


def _order(M, cap=30):
    n = len(M)
    P = _identity(n)
    for t in range(1, cap + 1):
        P = _matmul(P, M)
        if P == _identity(n):
            return t
    return None


def _det(M):
    n = len(M)
    if n == 1:
        return M[0][0]
    return sum(((-1) ** j) * M[0][j] *
               _det(tuple(tuple(row[k] for k in range(n) if k != j)
                          for row in M[1:]))
               for j in range(n))


def _has_plus1(M):
    n = len(M)
    return _det(tuple(tuple(M[i][j] - (1 if i == j else 0)
                            for j in range(n)) for i in range(n))) == 0


def _neg(M):
    return tuple(tuple(-x for x in row) for row in M)


def _unit_orbit_sizes(M):
    """Sizes of the <M>-orbits on the 2k unit vectors +-e_i."""
    k = len(M)
    units = [tuple(s if i == j else 0 for j in range(k))
             for i in range(k) for s in (1, -1)]
    seen, sizes = set(), []
    for u in units:
        if u in seen:
            continue
        orb, v = set(), u
        while v not in orb:
            orb.add(v)
            v = tuple(sum(M[i][j] * v[j] for j in range(k)) for i in range(k))
        seen |= orb
        sizes.append(len(orb))
    return sizes


_odd_ok, _ord4_ok, _ord8_ok = True, True, True
_ord4_tested = 0
for _k in range(1, 6):
    for _p in _perms(range(_k)):
        for _signs in iproduct((1, -1), repeat=_k):
            M = tuple(tuple(_signs[i] if _p[i] == j else 0
                            for j in range(_k)) for i in range(_k))
            o = _order(M)
            if o >= 3 and o % 2 == 1 and not _has_plus1(M):
                _odd_ok = False
            if o == 4 and not _has_plus1(M):
                M2 = _matmul(M, M)
                if not _has_plus1(M2):
                    # isolated element of order 4 (M^3 = M^-1 shares the
                    # eigenvalue test with M): lem:unit-shell (b) says the
                    # <M>-orbits on the 2k unit vectors all have size 4,
                    # so that 4 divides r(1) = 2k.
                    _ord4_tested += 1
                    if (any(s != 4 for s in _unit_orbit_sizes(M))
                            or (2 * _k) % 4 != 0):
                        _ord4_ok = False
            if o == 8 and not _has_plus1(M):
                M2 = _matmul(M, M)
                M4 = _matmul(M2, M2)
                if not _has_plus1(M2) and not _has_plus1(M4):
                    if M4 != _neg(_identity(_k)) or _k % 4 != 0:
                        _ord8_ok = False
check("every odd-order (>=3) signed permutation (k<=5) has a +1 eigenvalue",
      _odd_ok)
check(f"isolated order-4 signed permutations (k<=5, {_ord4_tested} elements): "
      "every orbit on the unit vectors has size 4, so 4 | r(1)",
      _ord4_ok and _ord4_tested > 0)
check("isolated order-8 signed permutations have M^4 = -I, 4 | k (so 8 | r(1))",
      _ord8_ok)
check("unit-shell parity: r(1) even excludes Q_8 (chi_orb odd)",
      chi_orb_Q8 % 2 == 1)
check("unit shells of integral lattices: Z^4 -> 8, D_4 -> 0 (even lattice)",
      r_Z4(1) == 8 and r_D4(1) == 0)


def _loeschian_classes(qmax):
    out = {}
    B = int(math.isqrt(qmax)) + 2
    for a in range(-B, B + 1):
        for b in range(-B, B + 1):
            q = a * a + a * b + b * b
            if 0 < q <= qmax:
                out.setdefault(q, []).append((2 * a + b) % 3)
    return out


def z3_hex_family(m, qmax=90):
    """Z_3 on A_2(1)+A_2(m), unit-normalised. Returns (r1, K*, window).
    Character classes of the 9 fixed points: (t1, t2) in Z_3^2 with
    t = (2a+b) mod 3 per factor; Gram rank = number of classes covered."""
    lv = _loeschian_classes(qmax)
    shells = {}
    for q, cls in lv.items():
        shells.setdefault(q, []).extend((t, 0) for t in cls)
        if m * q <= qmax:
            shells.setdefault(m * q, []).extend((0, t) for t in cls)
    for q1, c1 in lv.items():
        for q2, c2 in lv.items():
            q = q1 + m * q2
            if q <= qmax:
                shells.setdefault(q, []).extend(
                    (t1, t2) for t1 in c1 for t2 in c2)
    r1 = len(shells.get(1, []))
    covered, window = set(), 0
    for K in sorted(shells):
        if K < 2:
            continue
        window += len(shells[K])
        covered.update(shells[K])
        if len(covered) == 9:
            return r1, K, window
    return r1, None, None


_z3_pass = []
for _m in range(1, 21):
    _r1, _K, _w = z3_hex_family(_m)
    if _r1 == 6 and _w == 54:
        _z3_pass.append(_m)
check("Z_3 on A_2+A_2(m): full pattern N=61 exactly at m in {2,3,4,5} "
      "(sweep m<=20)", _z3_pass == [2, 3, 4, 5], f"got {_z3_pass}")
_r1, _K, _w = z3_hex_family(1)
check("Z_3 symmetric metric (m=1) fails the static test: r(1) = 12 != 6",
      _r1 == 12)

# Tail m in [21, 200]: the actual saturation cutoff and window, from the
# same family function with a cap that reaches saturation (K* = m + 1
# throughout this range, so m + 12 is ample; a cap that fell short would
# return K* = None and fail the check).
_tail_ok, _tail_min, _tail_gap = True, None, set()
for _m in range(21, 201):
    _r1, _K, _w = z3_hex_family(_m, qmax=_m + 12)
    if _K is None or _r1 != 6 or _K < _m or _w <= 54:
        _tail_ok = False
        continue
    _tail_min = _w if _tail_min is None else min(_tail_min, _w)
    _tail_gap.add(_K - _m)
check(f"Z_3 tail m in [21,200]: computed K* >= m and window > 54 at every m "
      f"(smallest window {_tail_min}; K* - m in {sorted(_tail_gap)})",
      _tail_ok and _tail_min is not None)


def z2_impostor(m, qmax=None):
    """Z_2 on A_2(1)+Z(1)+Z(m), unit-normalised hexagonal block.
    Parity classes (a,b,z1,z2) mod 2; rank 16 = all classes covered."""
    if qmax is None:
        qmax = max(60, m + 15)
    B = int(math.isqrt(qmax)) + 2
    hex_modes = []
    for a in range(-B, B + 1):
        for b in range(-B, B + 1):
            q = a * a + a * b + b * b
            if q <= qmax:
                hex_modes.append((q, a % 2, b % 2))
    shells = {}
    Z1 = int(math.isqrt(qmax)) + 1
    for qh, pa, pb in hex_modes:
        for z1 in range(-Z1, Z1 + 1):
            q1 = qh + z1 * z1
            if q1 > qmax:
                continue
            for z2 in range(-Z1, Z1 + 1):
                q = q1 + m * z2 * z2
                if 0 < q <= qmax:
                    shells.setdefault(q, []).append(
                        (pa, pb, z1 % 2, z2 % 2))
    r1 = len(shells.get(1, []))
    covered, window = set(), 0
    for K in sorted(shells):
        if K < 2:
            continue
        window += len(shells[K])
        covered.update(shells[K])
        if len(covered) == 16:
            return r1, K, window
    return r1, None, None


_z2_pass = []
for _m in range(1, 31):
    _r1, _K, _w = z2_impostor(_m)
    if _r1 == 8 and _w == 128:
        _z2_pass.append(_m)
check("Z_2 impostor on A_2+Z+Z(m): full pattern N=137 exactly at m=5 "
      "(sweep m<=30)", _z2_pass == [5], f"got {_z2_pass}")
_r1, _K, _w = z2_impostor(5)
check("Z_2 impostor detail: r(1)=8, K*=7, window=128, N=137",
      (_r1, _K, _w) == (8, 7, 128) and 1 + _r1 + _w == 137)

# First-shell determination (cor:first-shell-determination): the impostor matches the pair
# (lambda_1, m_1) = (1, 4) of T^4/Z_2 but the two orbifolds separate at the
# second eigenvalue, r_M(2) = 12 against r_{Z^4}(2) = 24 (m_2 = 6 vs 12).
def _r_M(m, k):
    B = int(math.isqrt(k)) + 2
    n = 0
    for a in range(-B, B + 1):
        for b in range(-B, B + 1):
            qh = a * a + a * b + b * b
            if qh > k:
                continue
            for z1 in range(-B, B + 1):
                q1 = qh + z1 * z1
                if q1 > k:
                    continue
                for z2 in range(-B, B + 1):
                    if q1 + m * z2 * z2 == k:
                        n += 1
    return n
_rZ4_2 = sum(1 for v in iproduct(range(-2, 3), repeat=4)
             if sum(x * x for x in v) == 2)
check("first-shell determination: impostor matches (1,4) via r_M(1)=8, "
      "separates at level 2: r_M(2)=12 vs r_Z4(2)=24",
      _r_M(5, 1) == 8 and _r_M(5, 2) == 12 and _rZ4_2 == 24)
# Polarisation of the unit Loeschian form: 2<u,v> = L(u+v)-L(u)-L(v).
# For the unit vectors (1,0),(0,1): L(1,1)-1-1 = 1, an ODD integer, so
# <u,v> = 1/2: the unit-normalised hexagonal block is not integral, and
# lem:unit-shell excludes both families over integral lattices.
_L = lambda a, b: a * a + a * b + b * b
check("unit hexagonal block is non-integral: 2<u,v> = L(1,1)-2 = 1 (odd)",
      _L(1, 1) - _L(1, 0) - _L(0, 1) == 1)

# ============================================================
# LAYER 4: W(B_4) certificate -- the {det(I-g)} multisets of tab:wb4-certificate
# ============================================================
# chi_orb and the isolated-fixed-point condition depend only on the multiset
# {det(I-g)}_{g in G}, so that multiset IS the certificate. The four
# conjugacy classes of isolated-fixed-point subgroups of W(B_4) are built
# here from explicit generators and their multisets recomputed, in exact
# integer arithmetic. (The enumeration establishing that these four are the
# only classes is substrate_sweep.py in the repository.)
print(chr(10) + "=" * 70)
print("LAYER 4: W(B_4) isolated-fixed-point certificate (tab:wb4-certificate)")
print("=" * 70)

def _det4(m):
    from itertools import permutations
    tot = 0
    for perm in permutations(range(4)):
        s, pl = 1, list(perm)
        for i in range(4):
            for j in range(i + 1, 4):
                if pl[i] > pl[j]:
                    s = -s
        pr = 1
        for i in range(4):
            pr *= m[i][perm[i]]
        tot += s * pr
    return tot

def _mul(a, b):
    return tuple(tuple(sum(a[i][k] * b[k][j] for k in range(4))
                       for j in range(4)) for i in range(4))

_I4 = tuple(tuple(1 if i == j else 0 for j in range(4)) for i in range(4))

def _closure(gens):
    G, frontier = {_I4}, [_I4]
    while frontier:
        x = frontier.pop()
        for g in gens:
            y = _mul(x, g)
            if y not in G:
                G.add(y)
                frontier.append(y)
    return G

# generators inside W(B_4) (signed permutations)
_negI = tuple(tuple(-1 if i == j else 0 for j in range(4)) for i in range(4))
_rot4 = ((0, 0, 1, 0), (0, 0, 0, -1), (-1, 0, 0, 0), (0, 1, 0, 0))   # Z_4
_ord8 = ((0, 1, 0, 0), (0, 0, 0, 1), (-1, 0, 0, 0), (0, 0, 1, 0))    # Z_8
_quatI = ((0, 1, 0, 0), (-1, 0, 0, 0), (0, 0, 0, -1), (0, 0, 1, 0))  # Q_8
_quatJ = ((0, 0, 1, 0), (0, 0, 0, 1), (-1, 0, 0, 0), (0, -1, 0, 0))  # Q_8

_EXPECTED = [
    ("Z_2",  [_negI],           {0: 1, 16: 1},                 8),
    ("Z_4",  [_rot4],           {0: 1, 4: 2, 16: 1},           6),
    ("Q_8",  [_quatI, _quatJ],  {0: 1, 4: 6, 16: 1},           5),
    ("Z_8",  [_ord8],           {0: 1, 2: 4, 4: 2, 16: 1},     4),
]

print(f"  {'G':>5}  {'|G|':>4}  {'chi_orb':>8}   multiset {{det(I-g)}}")
for name, gens, mult, chi in _EXPECTED:
    G = _closure(gens)
    dets = [_det4(tuple(tuple(_I4[i][j] - g[i][j] for j in range(4))
                        for i in range(4))) for g in G]
    from collections import Counter as _C
    got = dict(_C(dets))
    isolated = all(d != 0 for g, d in zip(G, dets) if g != _I4)
    total = sum(dets)
    print(f"  {name:>5}  {len(G):>4}  {total // len(G):>8}   {sorted(got.items())}")
    check(f"W(B_4) certificate {name}: |G| = {sum(mult.values())}, "
          f"multiset {sorted(mult.items())}, chi_orb = {chi}",
          len(G) == sum(mult.values()) and got == mult
          and total % len(G) == 0 and total // len(G) == chi and isolated)

check("W(B_4) certificate: only Z_2 reaches chi_orb = 8",
      [n for n, _, _, c in _EXPECTED if c == 8] == ["Z_2"])
check("W(B_4) certificate: every isolated-fixed-point class is a 2-group",
      all(sum(m.values()) & (sum(m.values()) - 1) == 0
          for _, _, m, _ in _EXPECTED))


# ============================================================
# LAYER 5: Maximal orbifold Euler characteristic (lem:chi-max).
# chi_orb = sum_k (-1)^k dim(wedge^k Q^4)^G <= 8, equality iff G = {+-I}.
# Checks (exact integers): kernel of wedge^2 on W(B_4) is {+-I}; the
# invariant-sum formula equals the Lefschetz sum on every cyclic subgroup of
# W(B_4) and on the four certificate groups; max chi_orb = 8 only for Z_2;
# every isolated-fixed-point subgroup of order >= 3 has chi_orb <= 6.
# ============================================================
print()
print("=" * 70)
print("LAYER 5: Maximal orbifold Euler characteristic (lem:chi-max)")
print("=" * 70)

from itertools import permutations as _perm5, product as _prod5, combinations as _comb5

def _minor(m, rows, cols):
    sub = [[m[r][c] for c in cols] for r in rows]
    k = len(rows)
    if k == 0:
        return 1
    if k == 1:
        return sub[0][0]
    if k == 2:
        return sub[0][0] * sub[1][1] - sub[0][1] * sub[1][0]
    return _det4(sub) if k == 4 else sum(((-1) ** j) * sub[0][j] * _minor(sub, list(range(1, k)), [c for c in range(k) if c != j]) for j in range(k))

def _wedge_trace(m, k):
    return sum(_minor(m, list(I), list(I)) for I in _comb5(range(4), k))

def _chi_lefschetz(G):
    return sum(_det4(tuple(tuple(_I4[i][j] - g[i][j] for j in range(4)) for i in range(4))) for g in G)

def _chi_invariants(G):
    return sum(((-1) ** k) * sum(_wedge_trace(g, k) for g in G) for k in range(5))

_WB4 = []
for _p in _perm5(range(4)):
    for _s in _prod5((1, -1), repeat=4):
        _WB4.append(tuple(tuple(_s[i] if _p[i] == j else 0 for j in range(4)) for i in range(4)))
check("W(B_4) has 384 elements", len(_WB4) == 384)

_ker = [g for g in _WB4 if all(_minor(g, list(I), list(J)) == (1 if I == J else 0)
                              for I in _comb5(range(4), 2) for J in _comb5(range(4), 2))]
check("kernel of wedge^2 on W(B_4) is exactly {+I, -I}",
      sorted(_ker) == sorted([_I4, _negI]))

_maxchi = 0; _attain = []; _mismatch = 0; _iso_bad = []
_seen = set()
for _g in _WB4:
    _G = _closure([_g])
    _key = frozenset(_G)
    if _key in _seen:
        continue
    _seen.add(_key)
    _L = _chi_lefschetz(_G); _V = _chi_invariants(_G)
    if _L != _V:
        _mismatch += 1
    if _L % len(_G) == 0:
        _c = _L // len(_G)
        if _c > _maxchi:
            _maxchi = _c
        if _c == 8:
            _attain.append(sorted(_G))
        _iso = all(_det4(tuple(tuple(_I4[i][j] - h[i][j] for j in range(4)) for i in range(4))) != 0 for h in _G if h != _I4)
        if _iso and len(_G) >= 3 and _c > 6:
            _iso_bad.append(_c)
for _name, _gens, _, _ in _EXPECTED:
    _G = _closure(_gens)
    if _chi_lefschetz(_G) != _chi_invariants(_G):
        _mismatch += 1
check(f"invariant-sum formula = Lefschetz sum on all {len(_seen)} cyclic subgroups of W(B_4) + 4 certificate groups",
      _mismatch == 0)
check("max chi_orb over cyclic subgroups of W(B_4) is 8, attained only by {+-I}",
      _maxchi == 8 and len(_attain) == 1 and sorted(_attain[0]) == sorted([_I4, _negI]))
check("isolated-fixed-point cyclic subgroups with |G| >= 3 have chi_orb <= 6", _iso_bad == [])
_iso_dets = {}
for _g in _WB4:
    _G = _closure([_g])
    if len(_G) >= 2 and all(_det4(tuple(tuple(_I4[i][j] - h[i][j] for j in range(4)) for i in range(4))) != 0 for h in _G if h != _I4):
        _iso_dets[len(_G)] = _det4(tuple(tuple(_I4[i][j] - _g[i][j] for j in range(4)) for i in range(4)))
check("isolated elements of W(B_4): det(I-g) by order = {2:16, 4:4, 8:2}",
      _iso_dets == {2: 16, 4: 4, 8: 2})

# ============================================================
# SUMMARY
# ============================================================
print("\n" + "=" * 70)
print(f"RESULTS: {PASS} passed, {FAIL} failed out of {PASS + FAIL} checks")
print("=" * 70)

if FAIL > 0:
    raise SystemExit(1)
