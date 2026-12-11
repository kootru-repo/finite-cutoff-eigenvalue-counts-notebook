"""
Tier C - pedantic decisions (one-line checks, no battery).

These are standard computed invariants or theorems, not selections. There is no
competitor a skeptic can name that survives one line of standard computation.
Listed and checked here so nothing looks silently skipped.

ASCII only. Run: python verify_adversarial_pedantic.py
"""
import itertools

checks = []
def check(name, cond, detail=""):
    checks.append((name, bool(cond), detail))

# ---------------------------------------------------------------------------
# Exact helpers: the invariants of T^d/Z_2 are computed from the group
# {I, -I} and from the lattice, never typed in.
# ---------------------------------------------------------------------------
def det_int(M):
    """Exact integer determinant by Laplace expansion along the first row."""
    n = len(M)
    if n == 1:
        return M[0][0]
    return sum(((-1) ** j) * M[0][j]
               * det_int([[r[t] for t in range(n) if t != j] for r in M[1:]])
               for j in range(n) if M[0][j] != 0)

def chi_orb_inversion(d):
    """chi_orb of {I, -I} on T^d: (1/|G|) sum_{g != I} det(I - g)."""
    neg = [[-1 if i == j else 0 for j in range(d)] for i in range(d)]
    group = [[[1 if i == j else 0 for j in range(d)] for i in range(d)], neg]
    I = group[0]
    total = sum(det_int([[I[i][j] - g[i][j] for j in range(d)] for i in range(d)])
                for g in group if g != I)
    assert total % len(group) == 0
    return total // len(group)

def fixed_points_inversion(d):
    """Number of fixed points of -I on R^d/Z^d, counted on the grid (Z/4)^d:
    x = c/4 is fixed iff -c = c mod 4."""
    import itertools as _it
    return sum(1 for c in _it.product(range(4), repeat=d)
               if all((-x - x) % 4 == 0 for x in c))

def unit_shell(d):
    """r_d(1): integer vectors of norm 1 in Z^d, by enumeration."""
    import itertools as _it
    return sum(1 for v in _it.product((-1, 0, 1), repeat=d)
               if sum(x * x for x in v) == 1)

R = 6
PTS = [n for n in itertools.product(range(-R, R + 1), repeat=4)]
def r4(k):
    return sum(1 for n in PTS if sum(x * x for x in n) == k)
def N4(K):
    return sum(1 for n in PTS if sum(x * x for x in n) <= K)
def jacobi_r4(k):
    if k == 0:
        return 1
    return 8 * sum(d for d in range(1, k + 1) if k % d == 0 and d % 4 != 0)

check("chi_orb = 8 (from the group {I, -I}, exact determinant)",
      chi_orb_inversion(4) == 8)
check("|Fix| = 16 (fixed points of -I counted on the grid (Z/4)^4)",
      fixed_points_inversion(4) == 16)
check("r_4(1) = 8 (Jacobi; 8 axis neighbours of origin)",
      r4(1) == 8 and jacobi_r4(1) == 8)
check("N_4(5) = 137 given K*=5 (Jacobi shell sum, a theorem not a choice)",
      N4(5) == 137 and sum(jacobi_r4(k) for k in range(0, 6)) == 137)

passed = sum(1 for _, ok, _ in checks if ok)
print("Tier C - pedantic decisions")
print("-" * 64)
for name, ok, detail in checks:
    line = "[%s] %s" % ("PASS" if ok else "FAIL", name)
    if detail and not ok:
        line += "   (%s)" % detail
    print(line)
print("-" * 64)
print("%d/%d checks passed" % (passed, len(checks)))
import sys
sys.exit(0 if passed == len(checks) else 1)
