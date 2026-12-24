---
title: "Vrana Rényi-α quantum functionals and exact finite-n Schur–Weyl convergence"
tags:
  - topic/atg
  - concept/schur-weyl
  - concept/renyi-entropy
  - concept/asymptotic-spectrum
  - concept/tensor-networks
status: draft
series: "ATG reading notes (informal)"
source: "Dual-agent adversarial research extending Note 05 §4; Vrana 2023 (arXiv:2008.11108); Christandl–Vrana–Zuiddam (arXiv:1709.07851); verified by scripts/schur_weyl_convergence.jl and scripts/cluster_price_and_bounds.py"
---

*Informal formal-theory & numerical research note (outside the CI-tracked `docs/` curriculum). Direct sequel to [05-order3-bounds-and-hyperdeterminant.md](05-order3-bounds-and-hyperdeterminant.md), §4: proves two unconditional analytical results on Vrana's Schur–Weyl Rényi-$\alpha$ functional—exact evaluation $P_{\infty,\lambda}^{\mathrm{Vrana}}(W) = \Psi(\theta,\lambda; W)$ on all Euclidean triangles (Proposition 6.1) and a strict single-copy lower-vs-upper gap already on two qubits (Proposition 6.2)—and computes exact finite-copy $T^{\otimes n}$ Schur–Weyl isotypic decompositions measuring convergence toward Vrana's limits for $W$, the 3-site periodic AKLT ring $\varepsilon_3$, and the $p$-adic degeneration family $(T_{p,m}, S_{2,1}, \psi_{0.1})$. All numerical tables and cross-checks are reproduced by [scripts/schur_weyl_convergence.jl](scripts/schur_weyl_convergence.jl) (and Proposition 6.2 by [scripts/cluster_price_and_bounds.py](scripts/cluster_price_and_bounds.py)).*

> [!warning] Epistemic & logarithm convention
> - All logarithms throughout this note are **natural logarithms ($\log = \ln$, nats)**, matching ATG Paper 03 ([03-adelic-comparison-and-filtrations.md](03-adelic-comparison-and-filtrations.md)) and [05-order3-bounds-and-hyperdeterminant.md](05-order3-bounds-and-hyperdeterminant.md).
> - Every proof, single-copy gap, exact finite-$n$ Schur–Weyl decomposition, and $(\log n)/n$ asymptotic law below is **unconditional**. (Multi-start Eq. (33) limits in Table 3 and the Richardson expansion of $r(n)$ in Remark 6.2 are explicitly tagged as numerical.)

# Vrana Rényi-$\alpha$ Functionals and Finite-$n$ Schur–Weyl Convergence

In [05-order3-bounds-and-hyperdeterminant.md](05-order3-bounds-and-hyperdeterminant.md), §4, Vrana's Schur–Weyl Rényi-$\alpha$ functional ([arXiv:2008.11108](https://arxiv.org/abs/2008.11108), CMP 2023) on a Euclidean triangle $Q$ with star-tree weights $\theta_s = W(Q)\hat\theta_s$, scale $\lambda > 0$, and $\alpha := \frac{\lambda}{2W(Q)+\lambda} \in (0, 1)$ is approximated at finite copy number $n$ by the **sum** and **max** estimators

$$
\begin{aligned}
P_{\infty,\lambda}^{(n,\mathrm{sum})}(T) &:= \lambda\log F_\infty(T) + \frac{W(Q) + \lambda/2}{n}\log \sum_{\boldsymbol\mu \vdash n} \|P_{\boldsymbol\mu}\hat T^{\otimes n}\|_F^{2\alpha}\prod_{s=1}^3\bigl(\dim[\mu^{(s)}]\bigr)^{\hat\theta_s(1-\alpha)}, \\
P_{\infty,\lambda}^{(n,\mathrm{max})}(T) &:= \lambda\log F_\infty(T) + \frac{W(Q) + \lambda/2}{n}\max_{\boldsymbol\mu \vdash n}\left[\alpha\log\|P_{\boldsymbol\mu}\hat T^{\otimes n}\|_F^2 + (1-\alpha)\sum_{s=1}^3\hat\theta_s\log\dim[\mu^{(s)}]\right],
\end{aligned}
\tag{1}
$$

where $\hat T := T / \|T\|_F$ and $P_{\boldsymbol\mu} = P_{\mu^{(1)}}\otimes P_{\mu^{(2)}}\otimes P_{\mu^{(3)}}$ are the local Schur–Weyl isotypic projectors.

> [!note] Remark 6.1 — Schur–Weyl duality, Young diagrams, Keyl–Werner spectrum estimation, and Johnson-scheme projectors
> Four representation-theory and algebraic-combinatorics primitives underlie all analytical and numerical results below:
> - **Schur–Weyl duality & hook-length dimension $\dim[\mu]$:** On $n$ copies of a $d$-dimensional site, the actions of $U \mapsto U^{\otimes n}$ ($\mathrm{GL}_d(\mathbb C)$) and copy permutations ($S_n$) commute and decompose $(\mathbb C^d)^{\otimes n} \cong \bigoplus_{\mu \vdash_d n} \mathbb S_\mu(\mathbb C^d) \otimes [\mu]$, indexed by **Young diagrams** $\mu = (\mu_1 \ge \dots \ge \mu_d \ge 0)$ with $\sum_i \mu_i = n$. The orthogonal projector onto the $\mu$-isotypic component is $P_\mu = \frac{\dim[\mu]}{n!}\sum_{\pi\in S_n}\chi_\mu(\pi)\pi$, where the $S_n$-irrep dimension $\dim[\mu] = n! / \prod_{\square\in\mu} h_\square$ (hook-length formula; for $d = 2$ and $\mu = (n-k, k)$, $\dim[(n-k,k)] = \binom{n}{k} - \binom{n}{k-1}$) scales asymptotically as $\frac{1}{n}\log\dim[\mu] \to H(\mu/n)$.
> - **Keyl–Werner spectrum estimation & Weyl-chamber Vandermonde repulsion:** Applying the projective measurement $\{P_\mu\}_{\mu \vdash_d n}$ to $\rho^{\otimes n}$ produces a random Young diagram whose normalized row lengths $\mu/n$ concentrate exponentially around the sorted spectrum $\operatorname{spec}(\rho)$ (Keyl–Werner 2001): $\operatorname{Tr}(P_\mu \rho^{\otimes n}) = \exp(-n\,D(\mu/n \,\|\, \operatorname{spec}(\rho)) + o(n))$. At finite $n$, however, the Weyl dimension $\dim \mathbb S_\mu(\mathbb C^d) \propto \prod_{i < j}(\mu_i - \mu_j + j - i)$ contains a **Vandermonde determinant** that suppresses degenerate walls $\mu_i = \mu_j$, pushing finite-$n$ dominant diagrams on maximally mixed states ($\rho = I_3/3$, as in $\varepsilon_3$) away from flat corners like $(2,2,2)$ onto strictly decreasing staircase diagrams like $(3,2,1)$ and $(4,2,1)$.
> - **Kronecker selection rules:** Because $T^{\otimes n}$ is invariant under the *diagonal* $S_n$ action $(\pi\otimes\pi\otimes\pi)$, the triple projection $P_{\mu^{(1)}}\otimes P_{\mu^{(2)}}\otimes P_{\mu^{(3)}} T^{\otimes n}$ vanishes identically unless the $S_n$ Kronecker coefficient $g(\mu^{(1)},\mu^{(2)},\mu^{(3)}) = \dim([\mu^{(1)}]\otimes[\mu^{(2)}]\otimes[\mu^{(3)}])^{S_n} > 0$. For three $2$-row partitions $(n-k_s, k_s)$, this imposes the triangle inequalities $k_1 \le k_2 + k_3$ (and permutations)—matching the Higuchi–Sudbery–Szulc polytope facets ([05-order3-bounds-and-hyperdeterminant.md](05-order3-bounds-and-hyperdeterminant.md), Remark 5.3).
> - **Johnson association scheme $J(n, w)$:** On $(\mathbb C^2)^{\otimes n}$, the Hamming-weight-$w$ subspace has dimension $\binom{n}{w}$ and carries the multiplicity-free $S_n$-module spanned by $w$-element subsets of $\{1,\dots,n\}$. Two subsets $A, B$ at intersection size $w - d$ ($d \in \{0,\dots,\min(w, n-w)\}$) sit at distance $d$ in the **Johnson graph** $J(n, w)$. Because its adjacency operator $A_J$ is $S_n$-equivariant with distinct eigenvalues $(w-k)(n-w-k) - k$ on each irrep $[(n-k, k)]$, the $\binom{n}{w}\times\binom{n}{w}$ projector $P_{(n-k,k)}$ collapses identically to a tiny $(m+1)\times(m+1)$ spectral idempotent of $A_J$ ($m = \min(w, n-w)$), turning exponential $2^n$ projections into millisecond tridiagonal linear algebra.

---

## 1. Exact non-equilateral $W$ evaluation and Vrana's single-copy lower-functional gap

**Proposition 6.1 (Exact Vrana Functional on $W$ for All Triangles).** *For every Euclidean triangle $Q$ ($\theta_s \ge 0$, $\sum_{s=1}^3\theta_s = W(Q) > 0$) and every scale $\lambda > 0$, Vrana's asymptotic functional on $W = e_{100}+e_{010}+e_{001}$ equals the facet variational formula $\Psi(\theta,\lambda; W)$ of [05-order3-bounds-and-hyperdeterminant.md](05-order3-bounds-and-hyperdeterminant.md), §4 identically:*

$$
P_{\infty,\lambda}^{\mathrm{Vrana}}(W) = \Psi(\theta, \lambda; W) := \max_{\substack{p_1+p_2+p_3=1 \\ 0 \le p_s \le 1/2}}\left[\sum_{s=1}^3 \theta_s h_2(p_s) + \frac{\lambda}{2}H(p_1, p_2, p_3)\right],
\tag{2}
$$

*and the unique maximizer lies strictly inside $0 < p_s^* < 1/2$ for all $\theta$ and all $\lambda > 0$.*

*Proof.*
1. **Upper bound on $I_W$ along the active facet $p_1+p_2+p_3 = 1$ ($0 < p_s < 1/2$):** Define the diagonally tilted unit-norm state
   $$
   \psi_p := (A_1 \otimes A_2 \otimes A_3)\hat W = \sqrt{p_1}|100\rangle + \sqrt{p_2}|010\rangle + \sqrt{p_3}|001\rangle, \qquad A_s := \operatorname{diag}\bigl(1,\; \sqrt{3 p_s}\bigr),
   \tag{3}
   $$
   whose single-site reduced density matrices have exact spectra $(1 - p_s, p_s)$. Because each Schur–Weyl projector $P_{(n-k_s, k_s)}$ commutes with the single-site Hamming-weight projectors and annihilates every weight $w_s < k_s$, decomposing $\psi_p^{\otimes n}$ into orthogonal total-weight slices $w = (w_1, w_2, w_3)$ ($w_1+w_2+w_3 = n$) gives the exact identity
   $$
   \|P_k \psi_p^{\otimes n}\|_F^2 = \sum_{\substack{w \ge k \\ w_1+w_2+w_3 = n}} 3^n \left(\prod_{s=1}^3 p_s^{w_s}\right) \|P_k \hat W_w\|_F^2.
   $$
   Fix $\delta > 0$. For every $k$ in the $\delta$-ball $\|k/n - p\|_1 \le \delta$, every contributing slice $w \ge k$ with $\sum w_s = n$ satisfies $\|w/n - p\|_1 \le 2\delta$, so $3^n \prod_s p_s^{w_s} \le \exp\bigl(n[\log 3 - H(p) + O(\delta)]\bigr)$, yielding $\|P_k \psi_p^{\otimes n}\|_F^2 \le \exp\bigl(n[\log 3 - H(p) + O(\delta)]\bigr)\|P_k \hat W^{\otimes n}\|_F^2$. By Keyl–Werner marginal spectrum concentration and a union bound over the three sites, $\sum_{\|k/n - p\|_1 \le \delta}\|P_k \psi_p^{\otimes n}\|_F^2 \to 1$; since at most $(n+1)^3$ triples lie in the ball, choosing $k^{(n)}$ maximizing $\|P_k \psi_p^{\otimes n}\|_F^2$ gives $\|P_{k^{(n)}} \psi_p^{\otimes n}\|_F^2 \ge (n+1)^{-3}(1 - o(1))$. Taking $-\frac{1}{n}\log$ and letting $n \to \infty$ followed by $\delta \to 0^+$ establishes $I_W(p) \le \log 3 - H(p) = D(p\,\|\,u_3)$. *(Equivalently, in Vrana's Eq. (33) $I_W = \inf_U \sup_{A, N}$, fixing $U = I_2^{\otimes 3}$ upper-bounds $I_W$, and the off-diagonal unitriangular shift $N$ adds only components of different total Hamming weight orthogonal to weight-$1$ $W$, so $N = I_2^{\otimes 3}$ attains the inner supremum and yields the same Legendre transform $D(p\,\|\,u_3)$.)*
2. **Global lower bound on $I_W(x)$ across all of $\Delta(W)$:** Because $P_{(n-k_s, k_s)}$ commutes with the single-site Hamming-weight projectors and annihilates every weight $w_s < k_s$, for any sequence $k^{(n)}/n \to x \in \Delta(W)$ we have $\|P_{k^{(n)}}\hat W^{\otimes n}\|_F^2 \le \sum_{w \ge k^{(n)},\,\sum w = n} \binom{n}{w_1,w_2,w_3}3^{-n}$. By continuity of $D(\cdot\,\|\,u_3)$, $I_W(x) \ge \min\{D(w\,\|\,u_3) : w_s \ge x_s,\, \sum w_s = 1\} =: D(w^*(x)\,\|\,u_3)$.
3. **Reduction to the facet and strict interiority:** On the facet $x_1+x_2+x_3 = 1$, steps 1–2 give $I_W(p) = D(p\,\|\,u_3)$ identically. For any interior point $x \in \Delta(W)$ ($x_s \le 1/2$, $\sum x_s < 1$), the minimizer $w^*(x) = \max(x, c)$ (with water-filling level $c \le 1/3$) satisfies $x_s \le w^*_s(x) \le 1/2$—decreasing any $w_i > 1/2$ toward some $w_j < 1/3$ strictly lowers $D(w\,\|\,u_3)$ while preserving $w \ge x$—and therefore attains **both** higher entropy $\sum_s \theta_s h_2(w^*_s) \ge \sum_s \theta_s h_2(x_s)$ and lower rate $I_W(w^*) = D(w^*\,\|\,u_3) \le I_W(x)$. Finally, at any boundary point with $p_1 = 1/2$, choosing an index $j \in \{2, 3\}$ with $p_j \le 1/4$ (which must exist since $p_2 + p_3 = 1/2$) gives $\partial_{p_1}\bigl(\sum \theta_s h_2(p_s) + \frac{\lambda}{2}H(p)\bigr) = \frac{\lambda}{2}(\log 2 - 1) < \theta_j\log 3 + \frac{\lambda}{2}(\log 4 - 1) \le \partial_{p_j}$, forcing $p_s^* < 1/2$ strictly for every $\theta$ and $\lambda > 0$. Substituting $\frac{\lambda}{2}\log 3 - \frac{\lambda}{2}D(p\,\|\,u_3) = \frac{\lambda}{2}H(p)$ yields (2). $\square$

**Proposition 6.2 (Strict Gap Between Vrana's Unregularized Lower Functional and Upper Functional).** *In Vrana (arXiv:2008.11108v1, §4.2, Def. 4.4), the unregularized single-copy lower functional is defined by $E_{\alpha,\theta}(|\psi\rangle) := \sup_{\phi = (A_1\otimes\dots\otimes A_k)\psi,\; A_j^* A_j \le I} [(1-\alpha)H_\theta(\phi) + \alpha\log\|\phi\|^2]$, and p. 14 notes that for $\alpha > 0$ it was left open whether $E_{\alpha,\theta}$ coincides with $E^{\alpha,\theta}$ prior to regularization. Already for every bipartite 2-qubit state $|\psi\rangle = |00\rangle + \varepsilon|11\rangle$ with $\varepsilon \in (0, 1)$, every $\alpha \in (0, 1)$, and any $\theta_1 + \theta_2 = 1$ (so $H_\theta = H$),*

$$
E_{\alpha,\theta}(|\psi\rangle) \;<\; E^{\alpha,\theta}(|\psi\rangle) = \log(1 + \varepsilon^{2\alpha}) \qquad (\text{strictly}).
\tag{4}
$$

*Proof.* Set $v := \varepsilon^2 \in (0, 1)$. For any single-copy contractions $\|A_1\|_\infty, \|A_2\|_\infty \le 1$, Weyl's singular-value inequality forces the squared singular values $(u, v')$ of $\phi = (A_1\otimes A_2)\psi$ to lie in the compact rectangle $0 \le u \le 1,\; 0 \le v' \le v$ (assuming without loss of generality $u \ge v'$ or keeping the symmetric formula). Writing $q := u / (u + v')$, the identity $\alpha\log(u + v') = \alpha\bigl[h_2(q) + q\log u + (1-q)\log v'\bigr]$ rewrites the continuous objective on this compact domain as
$$
(1-\alpha)h_2(q) + \alpha\log(u + v')
= h_2(q) + \alpha\bigl(q\log u + (1-q)\log v'\bigr)
\;\le\; h_2(q) + (1-q)\log(v^\alpha)
\;\le\; \log(1 + v^\alpha) = E^{\alpha,\theta}(|\psi\rangle),
\tag{5}
$$
using $u \le 1$, $v' \le v$, and Gibbs' variational inequality. Equality across (5) requires **simultaneously** $u = 1$, $v' = v$, and $q = \frac{1}{1 + v^\alpha}$—which demands $\frac{1}{1+v} = \frac{1}{1+v^\alpha} \iff v = v^\alpha$, impossible for $v \in (0, 1)$ and $\alpha \in (0, 1)$. By compactness, the supremum is attained and stays strictly below $\log(1 + v^\alpha)$. $\square$

*(Remark: Proposition 6.2 resolves Vrana's p. 14 remark as literally stated for the unregularized single-copy functional $E_{\alpha,\theta}$ of Def. 4.4, while leaving the regularized Def. 4.6 untouched. On $\varepsilon = 0.1, \alpha = 1/3$, $E_{1/3} = 0.040347 < 0.195109 = E^{1/3}$; on $T_{2,1}$ at $L = \lambda = 1$, multi-start numerical complex contraction optimization yields $(W+\lambda/2)E_{1/4,\hat\theta}(T_{2,1}) \approx 1.77417 < 2.18398 = P_{\infty,1}^{\mathrm{Vrana}}(T_{2,1})$, demonstrating why multi-copy Schur–Weyl regularization is strictly necessary even at finite $\alpha > 0$.)*

---

## 2. Exact numerical algorithms and finite-$n$ convergence experiments

Direct construction of $S_n$ projectors on $(d^3)^n$ scales exponentially ($27^6 \approx 3.87\times 10^8$ for $\varepsilon_3$ at $n = 6$). Three symmetry reductions—each cross-checked against brute-force dense $S_n$ character projectors to $< 10^{-12}$ for $n = 1 \dots 4$ in [scripts/schur_weyl_convergence.jl](scripts/schur_weyl_convergence.jl)—make exact computations up to $n = 42$ ($W$), $n = 16$ ($T_{p,m}, S_{2,1}, \psi_{0.1}$), and $n = 7$ ($\varepsilon_3$) run cleanly:

1. **$W$-state (up to $n = 42$, facet ratio up to $n = 180$):** On $(\mathbb C^2)^{\otimes n}$, the $\mathrm{SU}(2)$ projector $P_{(n-k, k)}$ on Hamming weight $w$ is the $k$-th spectral idempotent of the Johnson graph $J(n, w)$ (Remark 6.1). Grouping $W^{\otimes n}$ by $3\times 3$ contingency tables with $S_3$ permutation symmetry ($w_1 \le w_2 \le w_3$) evaluates exact $\|P_{\mathbf k}\hat W^{\otimes n}\|_F^2$ up to $n = 42$ in $512$-bit `BigFloat` arithmetic with **explicit Kronecker triangle-inequality zeroing** ($k_s \le k_{s'}+k_{s''}$, which eliminates $100\%$ of identically vanishing irreps on $W$—explicit selection-rule pruning is essential under small fractional exponents $\alpha = 1/13$ on the $3$-$4$-$5$ triangle, where even an unpruned $256$-bit roundoff floor $(2^{-256})^{1/13} \approx 10^{-6}$ would contaminate the sum), while `SymTridiagonal` eigendecomposition computes the facet ratio $r(n)$ to machine precision up to $n = 180$.
2. **Rank-$2$ degeneration family $(T_{p,m}, S_{p,m}, \psi_\epsilon)$ (up to $n = 16$):** Writing $T = c_0|000\rangle + c_1(p|0\rangle + q|1\rangle)^{\otimes 3}$ collapses $\|P_{\mathbf k}\hat T^{\otimes n}\|_F^2$ to an exact $O(n^3)$ sum over subset overlaps $(r_1, r_2, \mathrm{ov})$, evaluated in $512$-bit `BigFloat` arithmetic with exact rational inputs, Kronecker triangle-inequality pruning, and a $10^{-100}$ positivity floor (preserving genuine tiny tail probabilities down to $\sim 10^{-30}$ on $T_{2,2}$ at $n = 16$).
3. **3-site periodic AKLT ring $\varepsilon_3$ (up to $n = 7$):** Using diagonal $S_n$ invariance and $\sum_k \varepsilon_{ijk}\varepsilon_{i'j'k} = \delta_{ii'}\delta_{jj'} - \delta_{ij'}\delta_{ji'}$ collapses $\langle \varepsilon_3^{\otimes n}, (\tau_1\otimes\tau_2\otimes \mathrm{id})\varepsilon_3^{\otimes n}\rangle$ to $\sum_{S\subseteq [n]}(-1)^{|S|} 3^{\#\mathrm{cycles}(\tau_1, \tau_2, S)}$, summed over one representative $\tau_1$ per $S_n$ conjugacy class ($15$ classes at $n = 7$).

> [!note] Remark 6.2 — Exact saddle-point $\frac{\log n}{n}$ convergence laws and pre-asymptotic $1/n$ curvature on $W$
> On the equilateral triangle ($W(Q) = 3/2$), the facet projection ratio $r(n) := \|P_{k,k,k}\hat W_{k,k,k}\|_F^2 / \|\hat W_{k,k,k}\|_F^2$ at $n = 3k$ converges to $1/4$ (more generally $r_\infty(p) = \bigl(1 + \sum_s \frac{p_s}{1-2p_s}\bigr)^{-1}$ on the facet interior and $2/(n+2)$ on the wall), with Richardson extrapolation on exact values up to $n = 180$ (and independent exact rationals up to $n = 390$) identifying the expansion
> $$
> r(n) = \frac{1}{4} + \frac{27}{32n} - \frac{189}{256n^2} + O(n^{-3}) \qquad \bigl(\text{at } n = 180:\; r(180) = 0.254664642\text{ vs. } 0.254664714,\; \text{residual } -7.2\times 10^{-8}\bigr).
> \tag{6}
> $$
> *(Note: the $1/n$ and $1/n^2$ coefficients $27/32$ and $-189/256$ are numerically identified via Richardson extrapolation, not yet derived analytically; at $n = 72$ an accidental crossing with $1/4 + 5/(6n)$ sits within $1.2\times 10^{-6}$ before diverging at $n \ge 108$.)*
> Because the trinomial weight satisfies $\|\hat W_{k,k,k}\|_F^2 = \binom{n}{n/3,n/3,n/3}3^{-n} \sim \frac{3\sqrt 3}{2\pi n} = \Theta(n^{-1})$ and $\dim[(2n/3, n/3)] \sim \Theta(n^{-1/2}) e^{n h_2(1/3)}$, combining $\alpha\log\|P_{k,k,k}\|^2 = -\alpha\log n + O(1)$ with $(1-\alpha)\log\dim[(2n/3,n/3)] = -\frac{1-\alpha}{2}\log n + O(1)$ and multiplying by $W(Q) + \frac{\lambda}{2} = \frac{W(Q)}{1-\alpha}$ gives the exact **`max`** convergence law:
> $$
> P_{\infty,\lambda}^{(n,\mathrm{max})}(W) - P_{\infty,\lambda}^{\mathrm{Vrana}}(W) = -\left(\frac{W(Q)}{2} + \frac{\lambda}{2}\right)\frac{\log n}{n} + O\!\left(\frac{1}{n}\right).
> \tag{7}
> $$
> For **`sum`**, moving strictly inward from the active facet $\sum k_s = n$ incurs a *linear* entropy penalty ($h_2'(1/3) > 0$), so the transverse sum is geometric $O(1)$ (the facet share drops monotonically from $0.273$ at $n = 12$ to $0.221$ at $n = 42$, approaching $\approx 0.219$), while the two tangent directions along the facet contribute a 2D Gaussian factor $\Theta(n)$ ($+1\cdot\log n$). Adding $+\bigl(W(Q)+\frac{\lambda}{2}\bigr)\frac{\log n}{n}$ to (7) cancels $\lambda$ completely, yielding the exact **`sum`** overshoot law:
> $$
> P_{\infty,\lambda}^{(n,\mathrm{sum})}(W) - P_{\infty,\lambda}^{\mathrm{Vrana}}(W) = +\frac{W(Q)}{2}\,\frac{\log n}{n} + O\!\left(\frac{1}{n}\right).
> \tag{8}
> $$
> At moderate $n \le 42$, the `max` law (7) already matches exact fits across $\lambda \in \{0.5, 1, 2, 6\}$ to within $1.8\%$ (`-1.015, -1.270, -1.779, -3.816` vs. `-1.00, -1.25, -1.75, -3.75`; deviations $1.5\%, 1.6\%, 1.7\%, 1.8\%$). Meanwhile, `sum` exhibits an apparent local slope of $\sim 1.0$–$1.25$ instead of $0.75$: although the facet coordinate variance $\operatorname{Var}(k_s) = \frac{16n}{45}$ at $\lambda = 1$ puts the hard wall $k_s \le n/2$ at $1.68\sigma$ for $n = 36$ (clipping $\approx 14\%$ of the 2D Gaussian tail), the inflated pre-asymptotic slope is driven primarily by a persistent $1 - c/n$ multiplicative correction to the facet sum ($c \approx 6.4$), which remains noticeable even at $n = 120$ where wall clipping has fallen to $0.3\%$.

### Table 1: $W$-state exact Schur–Weyl convergence ($L = 1$ equilateral, $W = 1.5, \lambda = 1$, exact limit $2\ln 3 - \ln 2 = 1.504077$; and $3$-$4$-$5$ right triangle, $W = 6, \lambda = 1$, exact limit $\Psi = 4.416858$)

| $n$ | Equilat. `sum` | Equilat. `sum` err | Equilat. `max` | Equilat. `max` err | Facet weight | $3$-$4$-$5$ `sum` | $3$-$4$-$5$ `max` |
| :-: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $3$ | $1.546806$ | $+0.04273$ | $0.510045$ | $-0.99403$ | $0.2112$ | $4.62024$ | $1.54977$ |
| $6$ | $1.736014$ | $+0.23194$ | $0.841436$ | $-0.66264$ | $0.3735$ | $5.34817$ | $2.48935$ |
| $12$ | $1.724267$ | $+0.22019$ | $1.089514$ | $-0.41456$ | $0.2730$ | $5.27699$ | $3.19580$ |
| $18$ | $1.690539$ | $+0.18646$ | $1.196255$ | $-0.30782$ | $0.2436$ | $5.14350$ | $3.50676$ |
| $24$ | $1.663452$ | $+0.15938$ | $1.256843$ | $-0.24723$ | $0.2315$ | $5.03867$ | $3.68984$ |
| $30$ | $1.642798$ | $+0.13872$ | $1.296284$ | $-0.20779$ | $0.2256$ | $4.95911$ | $3.80391$ |
| $36$ | $1.626805$ | $+0.12273$ | $1.324177$ | $-0.17990$ | $0.2225$ | $4.89756$ | $3.88550$ |
| $42$ | $1.614128$ | $+0.11005$ | $1.345032$ | $-0.15905$ | $0.2208$ | $4.84874$ | $3.94825$ |

### Table 2: 3-site periodic AKLT ring $\varepsilon_3$ exact Schur–Weyl convergence ($n = 1 \dots 7$; equilateral limit $\frac{3}{2}\ln 3 + \frac{1}{2}\ln 6 = 2.543798$; $3$-$4$-$5$ limit $6\ln 3 + \frac{1}{2}\ln 6 = 7.48755$)

| $n$ | Active irreps | Equilat. `sum` | Equilat. `sum` err | Equilat. `max` | Dominant triple $\boldsymbol\mu^*$ | $3$-$4$-$5$ `sum` | $3$-$4$-$5$ `max` |
| :-: | :-: | :---: | :---: | :---: | :---: | :---: | :---: |
| $1$ | $1$ | $0.895880$ | $-1.64792$ | $0.895880$ | $([1],[1],[1])$ | $0.89588$ | $0.89588$ |
| $2$ | $4$ | $1.910286$ | $-0.63351$ | $0.722593$ | $([2],[2],[2])$ | $5.02427$ | $0.72259$ |
| $3$ | $8$ | $2.127527$ | $-0.41627$ | $0.924196$ | $([2,1],[2,1],[2,1])$ | $5.91659$ | $1.96392$ |
| $4$ | $25$ | $2.395329$ | $-0.14847$ | $1.025139$ | $([3,1],[3,1],[3,1])$ | $7.00315$ | $2.26108$ |
| $5$ | $50$ | $2.501164$ | $-0.04263$ | $1.022731$ | $([4,1],[4,1],[3,1,1])$ | $7.39509$ | $2.59728$ |
| $6$ | $105$ | $2.561404$ | $+0.01761$ | $1.257227$ | $([3,2,1],[3,2,1],[3,2,1])$ | $7.62328$ | $3.33667$ |
| $7$ | $185$ | $2.601336$ | $+0.05754$ | $1.391843$ | $([4,2,1],[4,2,1],[4,2,1])$ | $7.76913$ | $3.67742$ |

On both equilateral and $3$-$4$-$5$ triangles, $P^{(n,\mathrm{sum})}(\varepsilon_3)$ crosses smoothly up through the exact zero-gap ceiling between $n = 5$ and $n = 6$ before entering its positive $(\log n)/n$ overshoot regime. Notably, the dominant Young diagram at $n = 6$ is the staircase $([3,2,1])^3$ ($\dim[3,2,1] = 16$) rather than the flat corner $([2,2,2])^3$ ($\dim[2,2,2] = 5$), illustrating **Vandermonde repulsion** away from the $\mu_1 = \mu_2 = \mu_3$ Weyl-chamber wall (Remark 6.1).

### Table 3: $p$-adic degeneration family $(T_{p,m}, S_{2,1})$ finite-$n$ convergence vs. Vrana Eq. (33) multi-start limits (equilateral $L = 1, W = 1.5, \lambda = 1$)

| Tensor | Eq. (33) $P^{\mathrm{Vrana}}$ | Optimal $x^*$ | $\mathrm{UB}_{\mathrm{CVZ}}$ | $\operatorname{gap}_\infty^{\mathrm{Vrana}}$ | $n = 4$ (`sum` / `max` / peak) | $n = 8$ (`sum` / `max` / peak) | $n = 12$ (`sum` / `max` / peak) | $n = 16$ (`sum` / `max` / peak) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $T_{2,1}$ ($\epsilon=2$) | **$2.18398$** | $0.205$ | $2.75671$ | $0.57273$ | $2.4014$ / $1.7139$ / $(0,0,0)$ | $2.4335$ / $1.8421$ / $(1,1,1)$ | $2.4112$ / $1.9073$ / $(2,2,2)$ | $2.3857$ / $1.9485$ / $(3,3,3)$ |
| $T_{3,1}$ ($\epsilon=3$) | **$2.66230$** | $0.142$ | $3.39449$ | $0.73219$ | $2.8333$ / $2.3543$ / $(0,0,0)$ | $2.8495$ / $2.3718$ / $(1,1,1)$ | $2.8289$ / $2.4457$ / $(1,1,1)$ | $2.8087$ / $2.4745$ / $(2,2,2)$ |
| $T_{2,2}$ ($\epsilon=4$) | **$3.08053$** | $0.103$ | $3.90314$ | $0.82261$ | $3.2147$ / $2.8633$ / $(0,0,0)$ | $3.2219$ / $2.8633$ / $(0,0,0)$ | $3.2047$ / $2.8937$ / $(1,1,1)$ | $3.1894$ / $2.9264$ / $(1,1,1)$ |
| $S_{2,1}$ (mirror) | **$2.94174$** | $0.317$ | $3.09516$ | $0.15342$ | $3.1623$ / $2.1516$ / $(1,1,1)$ | $3.2174$ / $2.3959$ / $(2,2,2)$ | $3.2019$ / $2.5094$ / $(3,3,3)$ | $3.1781$ / $2.5957$ / $(5,5,5)$ |
| $\psi_{0.1}$ (near $W$) | **$1.50608$** | $0.332$ | $1.59402$ | $0.08794$ | $1.6979$ / $0.6898$ / $(1,1,1)$ | $1.7485$ / $0.9304$ / $(2,3,3)$ | $1.7317$ / $1.0908$ / $(4,4,4)$ | $1.7087$ / $1.1629$ / $(5,5,6)$ |

*(Eq. (33) limits in Table 3 are obtained via multi-start optimization rather than certified global optimality proofs; all finite-$n$ Schur–Weyl columns are exact.)*

> [!note] Remark 6.3 — Finite-$n$ vacuum trapping on $T_{p,m}$ and mirror validation of Proposition 5.2
> Table 3 exposes a sharp finite-$n$ threshold on $T_{p,m}$: although the single-copy marginal eigenvalue of $T_{2,1}$ is tiny ($\lambda_{\min}(\rho_1) = 0.00628$), the Vrana entropy gain pulls the true asymptotic saddle point all the way up to $x^* = 0.205$ ($P^{\mathrm{Vrana}} = 2.18398$, strictly sandwiched inside Proposition 5.2's axiomatic window $[1.3863, 2.7567]$ in [05-order3-bounds-and-hyperdeterminant.md](05-order3-bounds-and-hyperdeterminant.md)!). At small copy counts $n$, however, the `max` estimator stays **trapped at the symmetric vacuum $(0,0,0)$** until $n$ exceeds roughly $1/x^*$ ($n = 6$ for $T_{2,1}$, $n = 8$ for $T_{3,1}$, and $n = 11$ for $T_{2,2}$)—so pre-breakout copy counts ($n \le 5$ for $T_{2,1}$, $n \le 10$ for $T_{2,2}$) must be excluded from asymptotic fits. Meanwhile, on the mirror family $S(\epsilon) = \epsilon^2 T(1/\epsilon)$ (with $S_{2,1} = 4\,T(1/2)$), subtracting $2\lambda\log\epsilon$ gives $P^{\mathrm{Vrana}}(S(\epsilon)) - 2\log\epsilon = P^{\mathrm{Vrana}}(T(1/\epsilon)) \to P^{\mathrm{Vrana}}(W) = 1.50408$ (`1.55545` at $\epsilon = 2$ and `1.50608` at $\epsilon = 10$), validating Proposition 5.2(3), while $\operatorname{gap}_\infty^{\mathrm{Vrana}}(T(\epsilon))$ climbs monotonically along the single family $\epsilon \in \{0.1, 0.5, 2, 3, 4\}$ ($0.088 \to 0.153 \to 0.573 \to 0.732 \to 0.823 \to W(Q)\log 2 = 1.03972$).
