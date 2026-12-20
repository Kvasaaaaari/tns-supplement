---
title: "Non-Abelian symmetry: lifting the sweep stack"
tags:
  - numerical-linear-algebra
  - concept/symmetry
  - concept/wigner-eckart
  - method/dmrg
  - track/sym
source: "Wigner–Eckart theorem; Weichselbaum (2012, 2020); Schmoll, Singh, Orús & McCulloch (2020); McCulloch & Gulácsi (2002)"
status: draft
sr: pending
sr_basis: "6735e42@docs/12-nonabelian-symmetry.md"
series: "TNs supplement"
track: "sym"
id: "sym-04"
aliases: ["sym-04"]
requires: ["nla-02", "nla-04", "sym-03", "tn-01", "tn-02", "alg-01", "alg-02", "alg-03"]
---

*Track Sym, sym-04 — What changes when the Abelian quantum-number blocks of sym-03 are replaced by non-Abelian ($SU(2)$-type) multiplets. alg-01–alg-03 built the sweep solvers on block-sparse tensors whose blocks are ordinary dense matrices. Non-Abelian symmetry keeps the sweep skeleton but changes the coordinate system underneath it: reduced tensors carry multiplet weights, so inner products, truncation weights, MPO channels, environments, and the Hermiticity of the local problem must all be read in the right metric. The chapter lifts the stack layer by layer and says, for each layer, which earlier result survives and which must be restated.*

> [!note] Where this chapter sits
> sym-03 treated Abelian charges, where every irreducible representation is one-dimensional. This chapter needs nla-04 (§3, isometric versus non-isometric bases), nla-02 (§5.1, multiplet slicing; §7, truncation weights), tn-01 (§2–§3, geometry and the projected local problem), and the three sweep solvers of alg-01–alg-03. It is written against no particular library: §8 lists the conventions to check before trusting one.

# Non-Abelian symmetry: lifting the sweep stack

## 1. What does Wigner–Eckart buy, and what does it cost?

An operator that commutes with a group action cannot mix inequivalent irreducible representations, and inside one irrep it can act only on the multiplicity space (Schur's lemma). Decomposing a representation space as $X=\bigoplus_q M_q\otimes\mathbb C^{d_q}$, with irrep $q$ of dimension $d_q$ and multiplicity space $M_q$ of dimension $m_q$, every invariant linear map $T:X\to Y$ takes the form

$$
T=\bigoplus_q T_q\otimes I_{d_q},
\qquad
T_q\in\mathbb C^{m_q^{Y}\times m_q^{X}} .
\tag{1}
$$

The reduced blocks $T_q$ are all that need to be stored and multiplied. Abelian symmetry (sym-03) is the special case $d_q=1$: the blocks are the charge sectors and (1) is the flux-conservation rule. For $SU(2)$, $d_q=2j+1$, and a bond that an Abelian code stores with dimension

$$
\chi_{U(1)}=\sum_q d_q\,m_q
\qquad\text{is stored with}\qquad
\chi_{SU(2)}=\sum_q m_q
\tag{2}
$$

reduced states (multiplets). Dense work on a block scales with $m_q^3$ instead of $(d_qm_q)^3$, so the potential saving grows with the typical multiplet size on the bond. How large that saving is for a given model and bond dimension is an empirical question: it depends on the multiplet distribution and on the bookkeeping overhead discussed in §5, and should be measured rather than quoted.

For tensors with more than two legs, (1) is applied after choosing a fusion tree: an order in which the legs' irreps are coupled pairwise to a total irrep. Different trees are related by recoupling coefficients ($6j$ symbols for three couplings, $9j$ for four), and every reduced block is indexed by the intermediate irreps of its tree. This bookkeeping is the price of (2), and it is where the non-Abelian stack departs from sym-03.

## 2. Which inner product do reduced blocks carry?

For invariant maps written as (1), the Frobenius inner product of the full tensors is

$$
\langle S,T\rangle=\operatorname{tr}(S^*T)=\sum_q d_q\,\operatorname{tr}\!\bigl(S_q^*T_q\bigr).
\tag{3}
$$

The reduced coordinates therefore live in a weighted space: the plain Euclidean product $\sum_q\operatorname{tr}(S_q^*T_q)$ of the stored blocks is not the physical one unless every $d_q=1$. Libraries resolve this in one of two ways. Either they keep the reduced blocks as in (1) and put $d_q$ explicitly into every inner product and norm, or they absorb $\sqrt{d_q}$ into the stored data (equivalently, normalise the Clebsch–Gordan tensors to unit Frobenius norm), so that the plain Euclidean product of the stored numbers is the physical one. Both are correct; mixing them is not.

In the language of nla-04, §3, using the plain Euclidean product on blocks stored as in (1) is working in a non-isometric basis $W=VD^{-1/2}$ with Gram matrix

$$
G=\bigoplus_q d_q\,I_{m_q},
\qquad
\kappa_2(G)=\frac{\max_q d_q}{\min_q d_q}.
\tag{4}
$$

nla-04, Eq. (8) showed what follows: the pencil eigenvalues stay correct, but the raw matrix written in that basis is distorted. The next section shows that for the local problem of a sweep the distortion goes further than conditioning: it destroys Hermiticity.

## 3. Is the local operator still Hermitian?

The two-site tensor $\theta$ of a sweep (tn-01, §3) is an invariant map from (left bond $\otimes$ site $i$) to (site $i+1$ $\otimes$ right bond), stored by (1) with one block per intermediate irrep $j$ on the cut between the two sites. The bond term of the Hamiltonian acts across that cut and recouples the legs, so the effective operator $H_{\mathrm{eff}}$ mixes blocks with different $j$, and therefore with different weights $d_j$. Because $H_{\mathrm{eff}}$ is Hermitian in the physical product (3), its matrix $H_\theta$ in the reduced coordinates satisfies $GH_\theta=H_\theta^*G$, i.e.

$$
H_\theta=G^{-1/2}\,H_a\,G^{1/2},
\qquad
H_a=H_a^*,
\tag{5}
$$

where $H_a$ is the matrix in coordinates normalised by (3). $H_\theta$ has the same real spectrum as $H_a$ but is not Hermitian whenever it couples blocks of different dimension.

**Smallest example.** Take four spins-$\tfrac12$, (left bond, site $i$, site $i+1$, right bond), in the total-singlet sector, with blocks labelled by the spin $j\in\{0,1\}$ of the left pair (equal to that of the right pair). The bond operator $\mathbf S_i\cdot\mathbf S_{i+1}$ has, in orthonormal coupled states and in the reduced block coordinates with $G=\operatorname{diag}(1,3)$,

$$
H_a=\begin{pmatrix}0&\tfrac{\sqrt3}{4}\\[2pt]\tfrac{\sqrt3}{4}&-\tfrac12\end{pmatrix},
\qquad
H_\theta=\begin{pmatrix}0&\tfrac34\\[2pt]\tfrac14&-\tfrac12\end{pmatrix}.
\tag{6}
$$

> [!question] Predict before reading on
> $H_\theta$ in (6) has eigenvalues $\tfrac14$ and $-\tfrac34$. If a solver treats it as Hermitian in the plain Frobenius product $\theta^*\theta$, how low can its Rayleigh quotient go?
>
> > [!success]- Answer
> > To $(-1-\sqrt5)/4\approx-0.809$, the lowest eigenvalue of the symmetric part of $H_\theta$. That is below the true ground energy $-\tfrac34$, so a variational bound fails. With the weighted product (3) the quotient stays in $[-\tfrac34,\tfrac14]$. Figure 1 shows both ranges.

Both have eigenvalues $\tfrac14$ (triplet) and $-\tfrac34$ (singlet). But the symmetric part of $H_\theta$ has eigenvalues $(-1\pm\sqrt5)/4$, so the Rayleigh quotient $\theta^*H_\theta\theta/\theta^*\theta$ computed with the unweighted product ranges over $[-0.809,\,0.309]$: it can report an "energy" below the true ground energy $-0.75$. The variational principle of nla-04, §2 holds in the metric (3) and fails in the stored coordinates.

![Figure 1](../figures/nonabelian-rayleigh-range.png)

*Figure 1. The four-spin example of Eq. (6). In the weighted product (3) the Rayleigh quotient stays on the segment between the two eigenvalues (blue). In the unweighted product it fills the numerical range of $H_\theta$, an ellipse with foci at the eigenvalues, whose real extent (red) reaches $(-1-\sqrt5)/4\approx-0.809$, below the true ground energy $-\tfrac34$.*

This is the same phenomenon as a non-normal operator that is coercive only in a weighted metric (nla-01, §5, class L~): the defect belongs to the coordinates, not to the operator, and disappears after the similarity $G^{1/2}(\cdot)G^{-1/2}$.

## 4. How do factorisations, truncation, and MPOs change?

**Factorisations.** QR and SVD act block by block on the reduced matrices $T_q$; the result is again of the form (1), so canonical form (tn-01, §2) is maintained blockwise. Each reduced singular value $\sigma$ of block $q$ stands for $d_q$ exactly degenerate singular values of the full tensor.

**Truncation.** Because degenerate partners are stored once, a truncation can never cut inside a multiplet: the roundoff-driven multiplet slicing of nla-02, §5.1 is excluded by construction. The discarded weight of nla-02, §7 must count multiplicities,

$$
\epsilon_{\mathrm{disc}}=\frac{\sum_{\text{dropped}}d_q\,\sigma^2}{\sum_{\text{all}}d_q\,\sigma^2},
\tag{7}
$$

and a state budget must decide whether `maxdim` counts multiplets ($\chi_{SU(2)}$) or states ($\chi_{U(1)}$). With a budget in states, choosing which multiplets to keep is a small knapsack problem rather than a sort: a multiplet costs $d_q$ states and contributes $d_q\sigma^2$ weight. Keeping multiplets in decreasing $\sigma$ and skipping those that no longer fit is optimal only when the cut falls between multiplets. With a budget of 3 states and multiplets $(\sigma,d)=(1.0,1)$, $(0.95,3)$, $(0.5,1)$, $(0.5,1)$, the $\sigma$-ordered choice keeps the three singlets with weight $1.5$, while keeping the triplet alone retains $2.7075$.

**MPOs.** Operators become irreducible tensor operators carrying an irrep on an extra leg, and MPO bond channels carry irreps too. The bipartite-cut compression of tn-02 then counts channels as multiplets: for the spin-$\tfrac12$ Heisenberg chain the channels are identity ($j=0$), the spin vector $\mathbf S$ ($j=1$), and the closing identity ($j=0$), so $D_{SU(2)}=3$ multiplets against $D_{U(1)}=1+3+1=5$ states, exactly (2) applied to the MPO bond (tn-02, §5). Two-body couplings $\sum_{i<j}C_{ij}\,\mathbf A_i\cdot\mathbf B_j$ compress without any recoupling, because every crossing term carries a single irrep across the cut and the bipartite SVD acts on the scalar matrix $C$. Terms with three or more non-trivial operators are not determined until a coupling tree is chosen, and reordering their sites requires $6j$/$9j$ recoupling; a general symbolic compiler for them is a substantial project of its own. An auxiliary leg of a Kronecker-sum operator (tn-01, §5.1) carries the trivial irrep, as in the Abelian case (sym-03, §5.1).

## 5. What happens to environments and cost?

Environment tensors (tn-01, §3) are invariant tensors whose middle leg is an MPO bond carrying non-trivial irreps. Contracting them with a site tensor changes the fusion tree, so each contraction step applies recoupling coefficients to pairs of reduced blocks before the dense matrix products. The dense part of a two-site matvec keeps the structure of tn-01, with every bond dimension replaced by its reduced block dimensions; the recoupling part adds work that grows with the number of block pairs and of irreps per leg, not with $\chi^3$. At small bond dimension the bookkeeping can dominate; at large bond dimension the reduced dense products dominate and (2) pays off. Where the crossover lies is library- and model-specific and must be measured at a fixed inner Krylov budget, as for every cost claim in this review.

## 6. What changes in the three sweep solvers?

**Eigensolver (class E, alg-01).** Lanczos needs a Hermitian operator in the inner product it uses. With blocks stored as in (1), the three-term recurrence, the interlacing bounds (nla-04, §3), and the variational upper bound on the energy hold only if the Krylov code uses (3). Run in the plain Euclidean product, Lanczos is being applied to the non-Hermitian $H_\theta$ of (5), and Ritz values can fall below the ground energy as in (6). The target sector is fixed by the irreps on the boundary bonds (total spin $S$, not $S^z$), so the lowest state of a given $S$ is targeted directly.

**Linear solver (classes L+, L±, L~, alg-02).** CG on class L+ is valid only in the metric (3): the energy functional of alg-02, §3 is a functional of the physical norm. GMRES remains applicable in any inner product, but it minimises the residual in the norm it is given, so an absolute `tol` (nla-03, §4.1) and the reported residual change meaning by up to $\sqrt{\kappa_2(G)}$ of (4). The right-hand side must lie in the same total-spin sector as the solution, and the overlap environment of the projected right-hand side (tn-01, §3) is a contraction between two invariant MPS with their own bond spaces; sums of MPS merge equal irreps instead of concatenating them.

**Exponential and TDVP (class X, alg-03).** The Lanczos exponential inherits the same requirement. More visible is the bond-space restriction: one-site updates stay in the tangent space of the fixed-rank manifold (tn-01, §2), and with non-Abelian symmetry the fixed rank includes the set of irreps on each bond. A one-site method started from a singlet-dimer product state, whose bonds carry only $j=0$ (between dimers, one multiplet) or $j=\tfrac12$ (inside dimers), can never leave that product structure. Two-site sweeps or an explicit subspace expansion must populate the bond irreps first; the hybrid schedule of alg-02, §8 is the generic form of this rule.

## 7. How is a non-Abelian run verified?

Three checks carry over from the Abelian case, each in a sharpened form.

1. **Admissible initial states.** A non-Abelian code represents states of definite total spin. An Abelian product state such as the Néel state is not one (it has components in many total-spin sectors, up to $S=N/2$), so an Abelian and a non-Abelian run can be compared only from a common state of definite spin, such as a singlet-dimer product.
2. **Gauge-invariant comparison.** Compare energies, local observables, and Schmidt spectra, never raw tensors. The Abelian Schmidt spectrum across a cut must equal the non-Abelian one with each reduced value repeated $d_q$ times.
3. **Direct residuals in the physical metric.** The direct residual $\|\hat H\psi-E\psi\|_2$ (nla-03, §5; alg-01, §4) is computed with (3). A residual or variance evaluated with the stored-coordinate product can be wrong by the factors of §2–§3.

## 8. What must be checked in a library before trusting it?

| convention | question to answer | consequence if mismatched |
|---|---|---|
| block normalisation | Are reduced blocks stored as in (1), or with $\sqrt{d_q}$ absorbed? | wrong norms and Rayleigh quotients (§2–§3) |
| inner product seen by the Krylov code | Does the Krylov package call the library's own inner product, or a generic array dot product? | non-Hermitian local operator; invalid Lanczos and CG (§6) |
| `cutoff` semantics | Discarded weight (7) or singular-value ratio? | factor-of-$\sqrt{\cdot}$ misreadings (nla-02, §7) |
| `maxdim` unit | Multiplets or states? | budgets off by the mean multiplet size (2) |
| arrows and duals | How is a single leg reversed (dual irrep, phase conventions)? | silent sign or contraction errors |
| fermion parity | Is the parity grading automatic or inserted by hand? | wrong signs in fermionic MPOs |

A library that subclasses a generic array type is the most common source of the second failure: a generic Krylov package then falls back to element-wise operations that do not know about (3).

## 9. Checks

`checks/sym/04-nonabelian-sweep-stack.jl` uses only `LinearAlgebra`; its transcript is `checks/output/sym/04-nonabelian-sweep-stack.txt`.

- §1 builds the four-spin singlet sector of §3: the basis is orthonormal and closed under the bond operator to $4.6\times10^{-16}$, reproduces $H_\theta$ of (6) with eigenvalues $-0.75$ and $0.25$, and finds the unweighted Rayleigh range $[-0.809017, 0.309017]$ against the weighted range $[-0.75, 0.25]$.
- §2 solves the knapsack example of §4 by exhaustive search: weight $1.5000$ when multiplets are taken in $\sigma$ order, $2.7075$ at the optimum.
- §3 takes the $N=6$ Heisenberg ground state ($E_0=-2.4935771339$, $\langle S^2\rangle=-2.1\times10^{-17}$). Its Abelian half-chain Schmidt values $0.706251$, $0.032151$ (each twice) and $0.00936$ (four times) group into multiplets of dimension 2, 2 and 4, as the gauge-invariant comparison of §7 requires.

## 10. Summary

- Schur's lemma stores invariant tensors as reduced blocks (1); Abelian symmetry is the case $d_q=1$. Bond dimensions shrink from $\sum_q d_qm_q$ to $\sum_q m_q$ (2), at the price of fusion-tree bookkeeping.
- Reduced blocks carry the weighted inner product (3). Using the plain Euclidean product is working in a non-isometric basis with $G=\bigoplus_q d_qI$ (4).
- In those coordinates the two-site $H_{\mathrm{eff}}$ is non-Hermitian but similar to a Hermitian matrix (5); in the four-spin example (6) the unweighted Rayleigh quotient falls below the ground energy.
- Truncation keeps whole multiplets, counts weight with multiplicity (7), and becomes a knapsack choice under a state budget; MPO channels count multiplets (Heisenberg $D=3$ against $5$), two-body terms compress without recoupling, and $k\ge3$-body terms need coupling trees.
- Eigen, linear, and exponential sweeps need the physical metric; one-site methods cannot add bond irreps, so two-site sweeps or subspace expansion come first.
- Verify from a common state of definite spin, compare gauge-invariant quantities with multiplicities expanded, and compute residuals in the physical metric.

---

**Links:** [[docs/sym/03-abelian-block-sparse.md]] · [[docs/nla/04-hermitian.md]] · [[docs/nla/02-svd.md]] · [[docs/tn/01-mps-geometry.md]] · [[docs/tn/02-mpo-compression.md]] · [[docs/alg/01-dmrg-eigensolvers.md]] · [[docs/alg/02-dmrg-linsolve.md]] · [[docs/alg/03-krylov-tdvp.md]] · [[docs/synthesis/01-error-budgets-and-failures.md]]
