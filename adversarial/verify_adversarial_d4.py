"""
Test 08 - dimensional rigidity d = 4.

The alignment r_d(1) = chi_orb on Z^d with the inversion reads 2d = 2^{d-1},
which has the single positive-integer solution d = 4. Checked two ways: the
equation itself over 1 <= d < 20, and, for d = 1..6, the unit shell r_d(1)
counted by enumeration against chi_orb(T^d/Z_2) computed from the group
{I, -I} by an exact determinant.

ASCII only. Run: python verify_adversarial_d4.py
"""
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

# ---------------------------------------------------------------------------
# Solve 2d = 2^{d-1} over positive integers.
# ---------------------------------------------------------------------------
sols = [d for d in range(1, 20) if 2 * d == 2 ** (d - 1)]
check("2d = 2^{d-1} has unique solution d=4", sols == [4], "solutions=%s" % sols)

# ---------------------------------------------------------------------------
# The two sides from first principles: lattice count against group invariant.
# ---------------------------------------------------------------------------
for d in range(1, 7):
    lhs, rhs = unit_shell(d), chi_orb_inversion(d)
    tag = "==" if lhs == rhs else "!="
    check("d=%d: r_d(1)=%d %s chi_orb=%d (enumerated shell vs group determinant)"
          % (d, lhs, tag, rhs),
          (lhs == rhs) == (d == 4) and lhs == 2 * d and rhs == 2 ** (d - 1))

# ---------------------------------------------------------------------------
# cross-check: chi_orb(T^4/Z_2) = 8, the topology summand of 137
# ---------------------------------------------------------------------------
check("chi_orb(T^4/Z_2) = 8 (from the group elements)", chi_orb_inversion(4) == 8)

passed = sum(1 for _, ok, _ in checks if ok)
print("Test 08 - dimensional rigidity d = 4")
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
