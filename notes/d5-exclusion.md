# No $\chi_{\mathrm{orb}} = 2d$ in dimension five and above

This note repeats, step by step, the proof of the paper's lemma
(Lemma "No $\chi_{\mathrm{orb}} = 2d$ in dimension five and above"). Steps 3
and 4 name the checks in [`CLAIMS.md`](../CLAIMS.md) that verify them.

**Lemma.** For $d \geq 5$ and $G \subset W(B_d)$ acting on
$T^d = \mathbb{R}^d/\mathbb{Z}^d$ with isolated fixed points,
$\chi_{\mathrm{orb}}(T^d/G) \neq 2d$.

Throughout, isolated fixed points means that no $g \neq I$ has eigenvalue
$1$. Then $\det(I - g)$ is a positive integer for every $g \neq I$, and by
Kawasaki's formula
$$\chi_{\mathrm{orb}} = |G|^{-1} \sum_{g \in G} \det(I - g).$$

The exclusion is a finite reduction. On a cyclic part $\varphi(n) \mid d$,
and on the non-cyclic part the cubic $2$-group reduction applies; together
they leave finitely many groups in each dimension. The prime-order case is
closed analytically for all $d$, and the remaining finite list by
exhaustion.

## 1. $G = \mathbb{Z}_2$

$\chi_{\mathrm{orb}} = 2^{d-1} \neq 2d$ for $d \neq 4$.

## 2. $d$ odd

Every $g \in \mathrm{GL}(d, \mathbb{Z})$ of odd size has a real eigenvalue,
a root of unity, hence $\pm 1$. A $+1$ violates isolation. A $-1$ with
$\mathrm{ord}(g) > 2$ gives $g^2 \neq I$ the eigenvalue $+1$, also barred.
So every non-identity element is $-I$, which forces $G = \mathbb{Z}_2$,
already excluded. From here on $d$ is even and $d \geq 6$.

## 3. $G$ cyclic

Isolation at every power forces the eigenvalues of an element of order $m$
to be **all** primitive $m$-th roots of unity: a block of order
$d_i \mid m$ with $d_i < m$ would give $g^{d_i}$ the eigenvalue $+1$. So
$$\det(I - g) = \Phi_m(1)^{d/\varphi(m)}, \qquad
\Phi_m(1) = \begin{cases} p & m = p^k, \\ 1 & \text{otherwise,} \end{cases}$$
and for $G = \mathbb{Z}_n$
$$\chi_{\mathrm{orb}} = \frac{1}{n} \sum_{m \mid n,\ m > 1}
\varphi(m)\, \Phi_m(1)^{d/\varphi(m)}.$$
(Check `D5-CYCLIC-FORMULA`: this formula against a direct sum over the
group elements, with explicit companion-matrix generators, for
$d \leq 12$ and every admissible $n \leq 42$.)

Since $\varphi(n) \mid d$ and $\varphi(n) \geq \sqrt{n}$ for
$n \notin \{2, 6\}$, we have $n \leq d^2$.

**Prime $n = p$.** $\chi_{\mathrm{orb}} = (p-1)\,p^{t-1}$ with
$t = d/(p-1)$, and $\chi_{\mathrm{orb}} = 2d$ reduces to $p^{t-1} = 2t$.
Its only solution with $p$ prime is $(p, t) = (2, 4)$, that is $d = 4$:
$t = 1$ gives $\chi_{\mathrm{orb}} = d$; $t = 2$ gives
$\chi_{\mathrm{orb}} = \tfrac{d}{2}(\tfrac{d}{2} + 1) > 2d$ for $d \geq 8$
(at $d = 6$ it equals $2d$, but $p = 4$ is not prime); $t = 3$ needs
$p^2 = 6$; and for $t \geq 5$, $p^{t-1} \geq 2^{t-1} > 2t$. (Check
`D5-PRIME`.)

**Composite $n$.** The smallest prime divisor forces an exponentially
large term.

- An even $n$ carries the $m = 2$ term $2^d$, so
  $\chi_{\mathrm{orb}} \geq 2^d/n \geq 2^d/d^2 > 2d$ for $d \geq 12$.
- An odd composite $n$ has smallest prime $p$ with
  $(p-1)p \leq \varphi(n) \leq d$ (its other prime-power factor exceeds
  $p - 1$), so $p - 1 < \sqrt{d}$, the exponent $d/(p-1)$ exceeds
  $\sqrt{d}$, and the $m = p$ term is at least $2 \cdot 3^{\sqrt{d}}$. So
  $\chi_{\mathrm{orb}} \geq 2 \cdot 3^{\sqrt{d}}/d^2 > 2d$ for
  $d \geq 216$.

(Check `D5-THRESHOLDS`: both inequalities from their thresholds to
$d = 2000$, and they fail just below, so the thresholds are the true ones.)
Past $d = 2000$ both hold by monotonicity: $2^d/d^3$ increases for
$d \geq 5$ and $3^{\sqrt{d}}/d^3$ increases for $d \geq 30$.

Below these thresholds every admissible $n \leq d^2$ is checked by
exhaustion: no $\chi_{\mathrm{orb}} = 2d$ for any even $6 \leq d \leq 320$
(check `D5-EXHAUST-CYCLIC`). The range covers both thresholds, and at
$d = 320$ the odd-composite bound holds by a factor of about ten.

## 4. $G$ non-cyclic

Here the cubic hypothesis does the work. An element of odd order
$\geq 3$ in $W(B_d)$ is a signed permutation each of whose cycles has sign
product $+1$ (a cycle of length $\ell$ with sign product $-1$ has order
$2\ell$, which is even), and a positive cycle block has eigenvalue $+1$. So
isolation bars odd order, and with it any $g$ whose order has an odd part
$> 1$, since some power of $g$ has that odd order. Hence $G$ is a
$2$-group. Its involutions have eigenvalues $\pm 1$ only and no $+1$, so
they equal $-I$ and the involution is unique. A $2$-group with a unique
involution is cyclic or generalized quaternion (Gorenstein, *Finite
Groups*, Thm. 5.4.10(ii)). The cyclic case is closed above, which leaves
$Q_{2^k}$.

The fixed-point-free real representations of $Q_{2^k}$ are sums of its
four-dimensional symplectic irreducibles (Wolf, *Spaces of Constant
Curvature*), so the free real dimension is divisible by $4$. No non-cyclic
free action exists when $d \equiv 2 \pmod 4$.

For $d \equiv 0 \pmod 4$ the closure is analytic. Write
$\chi_{\mathrm{orb}} = |G|^{-1} \sum_g |\det_{\mathbb{C}}(I - \rho(g))|^2$
for the complex form $\rho$. The unique involution acts as $-I$ and
contributes $2^d$; every other term is non-negative. Isolation forces the
index-$2$ cyclic subgroup $\mathbb{Z}_{2^{k-1}}$ to act by primitive roots,
as in the cyclic case, so $\varphi(2^{k-1}) = 2^{k-2} \mid d$ and
$|Q_{2^k}| \leq 4d$. Hence
$\chi_{\mathrm{orb}} \geq 2^d/(4d) > 2d$ for $d \geq 10$, which closes
every $d \equiv 0 \pmod 4$ with $d \geq 12$. The residual $d = 8$ is checked
exactly: the candidates with $|G| \leq 4d = 32$ are $Q_8$, $Q_{16}$,
$Q_{32}$, with $\chi_{\mathrm{orb}} = 44, 27, 18$ (check `D5-EXHAUST-D8`;
also part (C) of `adversarial/verify_substrate_d5plus.py`).

**Cross-check.** `adversarial/verify_substrate_noncyclic.py` sweeps the
free-action families of Wolf's classification at
$d = 8, 12, 16, 20, 24$ (check `D5-EXHAUST-NONCYCLIC`): dicyclic,
binary polyhedral $2T$, $2O$, $2I$, and $\mathrm{SL}(2, p)$. This is a
superset of the cubic case. At $d = 4$, for example,
$\chi_{\mathrm{orb}} = 5$ for every dicyclic $Q_{4k}$ in its free
four-dimensional representation, whatever its order. The groups $2O$ and $2I$ first act
crystallographically at $d = 8$, where the icosian action of $2I$ on the
$E_8$ lattice gives $\chi_{\mathrm{orb}} = 25 \neq 16$.

## Scope

The dimensional rigidity $2d = 2^{d-1} \Rightarrow d = 4$ does not use this
lemma: on $\mathbb{Z}^d$ the alignment already fails for every $d \geq 5$.
The lemma only extends the uniqueness of the orbifold, over the cubic
isometry groups, to all dimensions.
