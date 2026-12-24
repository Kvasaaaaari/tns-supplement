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
sr: passed
sr_basis: "6735e42@docs/12-nonabelian-symmetry.md"
series: "TNs supplement"
track: "sym"
id: "sym-04"
aliases: ["sym-04"]
requires: ["nla-02", "nla-04", "sym-02", "sym-03", "tn-01", "tn-02", "alg-01", "alg-02", "alg-03"]
---

*Track Sym, sym-04 — What changes when the Abelian quantum-number blocks of sym-03 are replaced by non-Abelian ($SU(2)$-type) multiplets. alg-01–alg-03 built the sweep solvers on block-sparse tensors whose blocks are ordinary dense matrices. Non-Abelian symmetry keeps the sweep skeleton but changes the coordinate system underneath it: reduced tensors carry multiplet weights, so inner products, truncation weights, MPO channels, environments, and the Hermiticity of the local problem must all be read in the right metric. The chapter lifts the stack layer by layer against a single closed-form $L=4$ spin-$\tfrac{1}{2}$ Heisenberg benchmark and says, for each layer, which earlier result survives and which must be restated.*

> [!note] Where this chapter sits
> sym-01 and sym-02 built the representation theory of $U(1)$ and $SU(2)$, Clebsch–Gordan isometries, $6j$ recoupling, and the $d_q$-weighted trace identity; sym-03 audited the $d_q = 1$ Abelian library stack. This chapter needs nla-04 (§3, isometric versus non-isometric bases), nla-02 (§5.1, multiplet slicing; §7, truncation weights), tn-01 (§2–§3, geometry and the projected local problem), tn-02 (bipartite MPO compression), and the three sweep solvers of alg-01–alg-03. It is written against no particular library: §8 lists the conventions to check before trusting one.

# Non-Abelian symmetry: lifting the sweep stack

## 1. What does Wigner–Eckart buy, and what does it cost?

By Schur's lemma (sym-02, §5), an operator that commutes with a group action cannot mix inequivalent irreducible representations, and inside one irrep it acts only on the multiplicity space. Decomposing a representation space into isotypic components $X = \bigoplus_q M_q \otimes V_q$ (sym-02, Eq. (11)), with irrep $q$ of dimension $d_q = \dim V_q$ and multiplicity space $M_q$ of dimension $m_q$, every invariant linear map $T : X \to Y$ takes the reduced-block form

$$
T = \bigoplus_q T_q \otimes I_{d_q},
\qquad
T_q \in \mathbb C^{m_q^{Y} \times m_q^{X}}.
\tag{1}
$$

The reduced blocks $T_q$ are all that need to be stored and multiplied. Abelian symmetry (sym-03) is the maximal-torus specialisation $d_q = 1$: the blocks are the charge sectors and (1) is the flux-conservation rule. For $SU(2)$, $d_q = 2j + 1$, and a bond that an Abelian code stores with dimension

$$
\chi_{U(1)} = \sum_q d_q\,m_q
\qquad\text{is stored with}\qquad
\chi_{SU(2)} = \sum_q m_q
\tag{2}
$$

reduced states (multiplets). On four spins-$\tfrac{1}{2}$, $V_{1/2}^{\otimes 4} \cong 2 V_0 \oplus 3 V_1 \oplus V_2$ (sym-02, §4–§5), giving $\dim\operatorname{End}_G(H) = 2^2 + 3^2 + 1^2 = 14$ against $\dim\operatorname{End}_T(H) = 1^2 + 4^2 + 6^2 + 4^2 + 1^2 = 70$ (a factor of $5$; §5 explains how this coincides with the $L=8$ global ED Catalan ratio). How much of that algebraic compression survives as wall-clock speedup on a given model and bond dimension is an empirical question governed by the multiplet spectrum and the three brakes of §5, and should be measured rather than extrapolated.

For tensors with more than two legs, (1) is applied after choosing a fusion tree: a planar order in which leg irreps are coupled pairwise via Clebsch–Gordan isometries (sym-02, §2 and §5). Different trees are linked by unitary recoupling coefficients ($6j$ symbols for three couplings, $9j$ for four), and every reduced block is indexed by the intermediate irreps of its tree. The table below contrasts every layer of the sweep stack between Abelian $U(1)$ and non-Abelian $SU(2)$:

| layer | Abelian $U(1)$ (sym-03) | non-Abelian $SU(2)$ (this chapter) |
|---|---|---|
| irrep dimension $d_q$ | $d_m = 1$ for every $m \in \tfrac12\mathbb Z$ | $d_j = 2j + 1$ ($j \in \tfrac12\mathbb Z_{\ge 0}$) |
| fusion rule | additive $m_1 + m_2 = M$ (unique) | triangle rule $\lvert j_1 - j_2\rvert \le J \le j_1 + j_2$ (branching) |
| multi-leg basis | independent of leg grouping ($F = 1$ for bosons) | fusion tree required; basis changes via $6j$/$9j$ symbols |
| Wigner–Eckart block | scalar charge-conserving dense block | reduced tensor $T_q$ tensored with CG structural tree |
| reduced inner product | plain Euclidean ($G = I$) | $d_q$-weighted trace (3); $G = \bigoplus_q d_q I_{m_q^2}$ (4) |
| irreducible tensor operator | scalar charge shift $\Delta m$ | spin-$k$ tensor carrying extra irrep leg ($k=1$ for $\mathbf S$) |
| SVD truncation | cuts per $S^z$ sector; partners of one multiplet lie in different $S^z$ sectors, so a multiplet can still be cut | preserves whole multiplets; weight $d_q \sigma^2$ (9); state-budget knapsack |
| admissible initial state | product state of fixed $S^z$ (e.g. Néel) | state of definite total spin $S$ (e.g. singlet-dimer product) |

### 1.1 The $L = 4$ benchmark card

To keep §§1–7 anchored to exact numbers rather than qualitative slogans, every layer below is checked on one closed-form model: the $L = 4$ open spin-$\tfrac{1}{2}$ Heisenberg chain $H = \sum_{i=1}^3 \mathbf S_i \cdot \mathbf S_{i+1}$ in its two-dimensional total-singlet sector $M_0 = \operatorname{Hom}_{SU(2)}(V_0, V_{1/2}^{\otimes 4})$. All conventions are fixed once here and verified in `checks/output/sym/04-nonabelian-sweep-stack.txt` (keyed by the bracketed tags below):

- **Conventions:** $\mathbf S = \boldsymbol\sigma/2$; Condon–Shortley phases (sym-02, Eq. (6)); pair coupling order $(12)(34)$ giving orthonormal basis $B = [|ss\rangle,\, |tt; 0\rangle]$ with $|ss\rangle = |0,0\rangle_{12}|0,0\rangle_{34}$ and $|tt;0\rangle = \frac{1}{\sqrt{3}}\sum_{m=-1}^{1}(-1)^{1-m}|1,m\rangle_{12}|1,-m\rangle_{34}$ (sym-02, Eq. (10)), coinciding with the planar tree $(((12)3)4)$.
- **Metric & coordinate similarity:** bond-2 multiplicity dimensions $m_0 = 1, m_1 = 1$, irrep dimensions $d_0 = 1, d_1 = 3$, Gram matrix $G = \operatorname{diag}(1, 3)$, stored-coordinate operator $H_\theta = G^{-1/2} H_a G^{1/2}$ (and $H_{\theta,\mathrm{chain}} = G^{-1/2} H_{\mathrm{full}} G^{1/2}$).

| tag | quantity | closed form | value |
|---|---|---|---|
| `[L4-pair-terms]` | $B^*(\mathbf S_1\cdot\mathbf S_2 + \mathbf S_3\cdot\mathbf S_4)B$ | $\operatorname{diag}(-\tfrac32,\, \tfrac12)$ | $\operatorname{diag}(-1.5,\, 0.5)$ |
| `[L4-Ha]` | $H_a = B^*(\mathbf S_2\cdot\mathbf S_3)B$ | $U\operatorname{diag}(-\tfrac34, \tfrac14)U^{\mathsf T}$, $U = \tfrac12\begin{pmatrix}-1&\sqrt3\\\sqrt3&1\end{pmatrix}$ | $\begin{pmatrix}0&0.4330127\\0.4330127&-0.5\end{pmatrix}$ |
| `[L4-Htheta-spectrum-bond]` | spectrum of $H_\theta = G^{-1/2}H_a G^{1/2}$ | $\{-\tfrac34,\, \tfrac14\}$ | $[-0.75,\, 0.25]$ |
| `[L4-unweighted-floor-bond]` | $\lambda_{\min}\!\bigl(\tfrac12(H_\theta + H_\theta^{\mathsf T})\bigr)$ (bond) | $-\frac{1+\sqrt{5}}{4}$ | $-0.8090170$ |
| `[L4-E0]` | exact ground energy $E_0$ (full chain) | $-\tfrac34 - \tfrac{\sqrt{3}}{2}$ | $-1.6160254$ |
| `[L4-Htheta-spectrum-chain]` | spectrum of $H_{\theta,\mathrm{chain}} = G^{-1/2}H_{\mathrm{full}}G^{1/2}$ | $\{-\tfrac34 - \tfrac{\sqrt3}{2},\; -\tfrac34 + \tfrac{\sqrt3}{2}\}$ | $[-1.6160254,\, 0.1160254]$ |
| `[L4-unweighted-floor-chain]` | $\lambda_{\min}\!\bigl(\tfrac12(H_{\theta,\mathrm{chain}} + H_{\theta,\mathrm{chain}}^{\mathsf T})\bigr)$ | $-\frac{3+\sqrt{13}}{4}$ | $-1.6513878$ |
| `[L4-\|<psi0\|GS>\|]` | exact ground state $\lvert\psi_0\rangle$ | $\cos(\tfrac{\pi}{12})\lvert ss\rangle - \sin(\tfrac{\pi}{12})\lvert tt;0\rangle$ | overlap $1.0000000$ |
| `[L4-bond2-schmidt]` | bond-2 $U(1)$ Schmidt spectrum (per-state $\sigma$) | $\bigl\{\cos(\tfrac{\pi}{12}),\; \tfrac{1}{\sqrt3}\sin(\tfrac{\pi}{12})\;(\times 3)\bigr\}$ | $[0.9659258,\, 0.1494292\;(\times 3)]$ |
| `[L4-sqrt(d)-absorbed-triplet]` | $\sqrt{d_1}$-absorbed triplet singular value | $\sin(\tfrac{\pi}{12})$ | $0.2588190$ |
| `[L4-discarded-maxdim1]` | discarded weight keeping $j=0$ only (`maxdim=1`) | $\sin^2(\tfrac{\pi}{12}) = 3\sigma_1^2$ | $0.0669873$ (unweighted wrong: $0.0223291$) |
| `[L4-<ss\|H\|ss>]` | singlet-dimer product energy $\langle ss\vert H\vert ss\rangle$ | $-\tfrac32$ | $-1.5000000$ |
| `[L4-U1-1site-locked-min]` | minimum $\langle H\rangle$ on $U(1)$ bond-2 $\chi=1$ manifold | $-\tfrac32$ (attained at $\lvert ss\rangle$) | $-1.5000000$ |
| `[L4-neel-weights]` | total-spin weights of Néel state $\lvert\uparrow\downarrow\uparrow\downarrow\rangle$ | $(S=0:\tfrac13,\; S=1:\tfrac12,\; S=2:\tfrac16)$ | $(0.3333333,\, 0.5000000,\, 0.1666667)$ |

For scaling checks beyond $L=4$ (§5), the transcript also records exact dense ED of the $L=8$ OBC Heisenberg ground state (`[L8-E0]` $= -3.3749326$, centre-bond Schmidt rank `[L8-centre-schmidt-rank]` $= 16$, per-$j$ multiplet weights `[L8-centre-j=*-weights]`, and ranking comparison `[L8-ranking]`).

## 2. Which inner product do reduced blocks carry?

From the trace identity proved in sym-02, Eq. (13), the Frobenius inner product of two invariant maps written as (1) is

$$
\langle S, T\rangle = \operatorname{tr}(S^* T) = \sum_q d_q\,\operatorname{tr}\!\bigl(S_q^* T_q\bigr).
\tag{3}
$$

The reduced coordinates therefore live in a weighted Hilbert space: the plain Euclidean product $\sum_q \operatorname{tr}(S_q^* T_q)$ of the stored arrays is not the physical inner product whenever any $d_q > 1$. Libraries resolve this in one of two conventions:

1. **Unweighted reduced convention.** Store $T_q$ directly as in (1) (keeping CG tensors isometric, sym-02, Eq. (3)) and insert $d_q$ explicitly into every inner product, norm, and truncation weight.
2. **$\sqrt{d_q}$-absorbed convention.** Store $\tilde T_q := \sqrt{d_q}\,T_q$ (equivalently, normalise CG tensors to unit Frobenius norm rather than isometric columns), so that the plain Euclidean product of stored entries equals (3), while compensating factors of $d_q^{\pm 1/2}$ move into contraction and SVD split routines.

Both conventions are mathematically valid; mixing them is fatal. In the language of nla-04, §3, taking the plain Euclidean product on blocks stored in the unweighted convention (1) is working in a non-isometric basis $W = V G^{1/2}$ (since a unit reduced entry maps to $T_q \otimes I_{V_q}$ of Frobenius norm $\sqrt{d_q}$, giving $W^* W = G$, consistent with $W = VT$, $G = T^*T$ in nla-04, §3) with Gram matrix

$$
G = \bigoplus_q d_q\,I_{m_q^2} \quad\bigl(\text{or }\bigoplus_q d_q\,I_{m_q n_q}\text{ for }m_q\times n_q\text{ blocks}\bigr),
\qquad
\kappa_2(G) = \frac{\max_q d_q}{\min_q d_q}.
\tag{4}
$$
(On the $L = 4$ benchmark card, $m_0 = m_1 = 1$, so $m_q^2 = m_q = 1$ and $G = \operatorname{diag}(1, 3)$.)

nla-04, Eq. (8) showed that a non-isometric basis leaves the generalised pencil eigenvalues intact while distorting raw matrix entries. The next section shows that for the local problem of a sweep, the distortion goes further than conditioning: it destroys Hermiticity.

## 3. Is the local operator still Hermitian?

The two-site tensor $\theta$ of a sweep (tn-01, §3) is an invariant map from $(\text{left bond} \otimes \text{site } i)$ to $(\text{site } i+1 \otimes \text{right bond})$, stored by (1) with one block per intermediate irrep $j$ on the cut between the two sites. The bond term of the Hamiltonian acts across that cut and recouples the legs via a $6j$ unitary, so the effective operator $H_{\mathrm{eff}}$ mixes blocks with different $j$, and therefore different weights $d_j$. Because $H_{\mathrm{eff}}$ is Hermitian in the physical product (3), its matrix $H_\theta$ in unweighted reduced coordinates satisfies $G H_\theta = H_\theta^* G$, i.e.

$$
H_\theta = G^{-1/2}\,H_a\,G^{1/2},
\qquad
H_a = H_a^*,
\tag{5}
$$

where $H_a$ is the Hermitian matrix in orthonormal coordinates normalised by (3). Because $H_\theta$ and $H_a$ are similar, they have the exact same real spectrum; yet $H_\theta$ is **not Hermitian** whenever $H_a$ couples blocks of unequal dimension $d_j \ne d_{j'}$.

**Bond operator and full $L=4$ chain.** In the $L=4$ benchmark card (§1.1), the planar coupling change $(12)(34) \leftrightarrow ((1(23))4)$ fixes the exact sign of the symmetric $6j$ unitary $U = F^{1/2,1/2,1/2}_{1/2} = \frac{1}{2}\begin{pmatrix}-1&\sqrt3\\\sqrt3&1\end{pmatrix}$ (sym-02, Eq. (15)–(16)), giving $H_a = U\operatorname{diag}(-\tfrac34,\tfrac14)U^{\mathsf T}$ (`[L4-Ha]`, `[L4-Ha=U.diag.UT]`). With $G = \operatorname{diag}(1, 3)$ on $(j=0, j=1)$, the single-bond matrices are

$$
H_a = \begin{pmatrix} 0 & \tfrac{\sqrt3}{4} \\[2pt] \tfrac{\sqrt3}{4} & -\tfrac12 \end{pmatrix},
\qquad
H_\theta = G^{-1/2} H_a G^{1/2} = \begin{pmatrix} 0 & \tfrac34 \\[2pt] \tfrac14 & -\tfrac12 \end{pmatrix}.
\tag{6}
$$

> [!question] Predict before reading on
> $H_\theta$ in (6) has eigenvalues $-\tfrac34$ and $\tfrac14$. If a solver treats $H_\theta$ as Hermitian in the plain Frobenius product $\theta^*\theta$, how low can its Rayleigh quotient go—both for the single bond (6) and for the full $L=4$ chain?
>
> > [!success]- Answer
> > For the single bond (6), the symmetric part $\tfrac12(H_\theta + H_\theta^{\mathsf T}) = \begin{pmatrix}0&\tfrac12\\\tfrac12&-\tfrac12\end{pmatrix}$ has lowest eigenvalue $-\frac{1+\sqrt5}{4} \approx -0.809017$, below the true bond ground energy $-\tfrac34$ (`[L4-unweighted-floor-bond]`). Adding the intra-pair bonds $\operatorname{diag}(-\tfrac32, \tfrac12)$ gives $H_{\theta,\mathrm{chain}} = \begin{pmatrix}-\tfrac32&\tfrac34\\\tfrac14&0\end{pmatrix}$, whose symmetric part reaches $-\frac{3+\sqrt{13}}{4} \approx -1.651388$, below the true chain ground energy $E_0 = -\tfrac34 - \tfrac{\sqrt3}{2} \approx -1.616025$ (`[L4-unweighted-floor-chain]`). In both cases the variational bound fails in unweighted coordinates and holds strictly in the weighted metric (3).

For the full $L = 4$ chain, adding the diagonal intra-pair terms $H_{\mathrm{pairs}} = B^*(\mathbf S_1\cdot\mathbf S_2 + \mathbf S_3\cdot\mathbf S_4)B = \operatorname{diag}(-\tfrac32, \tfrac12)$ (`[L4-pair-terms]`) yields

$$
H_{\mathrm{full}} = \begin{pmatrix} -\tfrac32 & \tfrac{\sqrt3}{4} \\[2pt] \tfrac{\sqrt3}{4} & 0 \end{pmatrix},
\qquad
H_{\theta,\mathrm{chain}} = G^{-1/2} H_{\mathrm{full}} G^{1/2} = \begin{pmatrix} -\tfrac32 & \tfrac34 \\[2pt] \tfrac14 & 0 \end{pmatrix}.
\tag{7}
$$

The physical ground energy is $E_0 = -\tfrac34 - \tfrac{\sqrt3}{2} \approx -1.6160254$ with eigenvector $|\psi_0\rangle = \cos(\tfrac{\pi}{12})|ss\rangle - \sin(\tfrac{\pi}{12})|tt;0\rangle$ (`[L4-E0]`, `[L4-|<psi0|GS>|]`), while the unweighted symmetric part $\tfrac12(H_{\theta,\mathrm{chain}} + H_{\theta,\mathrm{chain}}^{\mathsf T}) = \begin{pmatrix}-\tfrac32&\tfrac12\\\tfrac12&0\end{pmatrix}$ drops to the closed-form floor

$$
\lambda_{\min}\!\left(\frac{H_{\theta,\mathrm{chain}} + H_{\theta,\mathrm{chain}}^{\mathsf T}}{2}\right)
= -\frac{3 + \sqrt{13}}{4} \approx -1.6513878 < E_0
\tag{8}
$$

(`[L4-unweighted-floor-chain]`; single-bond floor $-\frac{1+\sqrt5}{4} \approx -0.8090170 < -\tfrac34$, `[L4-unweighted-floor-bond]`). Figure 1 illustrates the single-bond numerical range.

![Figure 1](../figures/nonabelian-rayleigh-range.png)

*Figure 1. The four-spin bond operator of Eq. (6). In the weighted product (3) the Rayleigh quotient stays on the segment $[-\tfrac34, \tfrac14]$ between the eigenvalues (blue). In the unweighted product it fills the numerical range of $H_\theta$, an ellipse whose real extent (red) reaches $-\frac{1+\sqrt5}{4} \approx -0.809017$, below the true ground energy $-\tfrac34$.*

This is the exact non-Abelian counterpart of a non-normal operator coercive only in a weighted metric (nla-01, §5, class L~): the defect lives in the stored coordinates, not in the operator, and vanishes under the similarity $G^{1/2}(\cdot)G^{-1/2}$.

## 4. How do factorisations, truncation, and MPOs change?

**Factorisations and bond-2 MPS cut.** QR and SVD operate block by block on the reduced matrices $T_q$; the factors remain in the form (1), so canonical form (tn-01, §2) is preserved blockwise. Each reduced singular value $\sigma$ of block $q$ represents $d_q$ exactly degenerate singular values of the full tensor (sym-02, §5). On the $L = 4$ ground state $|\psi_0\rangle$ (§1.1), the exact MPS bond profile shrinks from $\chi_{U(1)} = (2, 4, 2)$ to $\chi_{SU(2)} = (1, 2, 1)$: on site 2, the $6$ non-zero Clebsch–Gordan entries of the $U(1)$ site tensor $A^{[2]}$ collapse to $2$ reduced scalars ($j = 0$ and $j = 1$). Across bond 2, the full $U(1)$ Schmidt spectrum is $\bigl\{\cos(\tfrac{\pi}{12}),\; \tfrac{1}{\sqrt3}\sin(\tfrac{\pi}{12})\;(\times 3)\bigr\} = [0.9659258,\; 0.1494292\;(\times 3)]$ (`[L4-bond2-schmidt]`): in the unweighted convention the $j = 1$ reduced singular value is $\sigma_1 = 0.1494292$, whereas in the $\sqrt{d_q}$-absorbed convention it is stored as $\sqrt{3}\,\sigma_1 = \sin(\tfrac{\pi}{12}) = 0.2588190$ (`[L4-sqrt(d)-absorbed-triplet]`).

**Truncation, `maxdim` units, and the knapsack rule.** Because degenerate partners are stored once, SVD truncation can never cut inside a multiplet: the roundoff-driven multiplet slicing of nla-02, §5.1 is excluded by construction. The discarded weight of nla-02, §7 must weight squared singular values by multiplet dimension:

$$
\epsilon_{\mathrm{disc}} = \frac{\sum_{\text{dropped}} d_q\,\sigma^2}{\sum_{\text{all}} d_q\,\sigma^2}.
\tag{9}
$$

On the $L = 4$ centre cut, truncating to `maxdim = 1` (keeping only $j = 0$) drops the entire $j = 1$ triplet and discards weight $3\sigma_1^2 = \sin^2(\tfrac{\pi}{12}) \approx 0.0669873$ (`[L4-discarded-maxdim1]`), *not* the unweighted square $\sigma_1^2 \approx 0.0223291$ (a factor-of-3 underestimate).

Before comparing truncation budgets across libraries, one must specify the **unit of `maxdim`**:

- **Multiplet budget ($\chi_{SU(2)} = \sum_q m_q \le \texttt{maxdim}$):** every multiplet costs $1$ slot regardless of $d_q$, so sorting multiplets by descending multiplet weight $d_q \sigma^2$ is exact.
- **State budget ($\chi_{U(1)} = \sum_q d_q m_q \le \texttt{maxdim}$):** a multiplet costs $d_q$ states and retains weight $d_q \sigma^2$, turning truncation into a small 0–1 knapsack problem rather than a plain sort.

Note carefully what each test actually discriminates: the $L = 4$ cut validates the weighted formula $d_q \sigma^2$ in (9), and on both $L = 4$ and $L = 8$ (`[L8-ranking]`: ordering `[0, 1, 1, 0, 1, 2]`) ranking multiplets by per-state $\sigma$ and by $\sqrt{d_q}\sigma$ yield the *same* order. The necessity of a 0–1 knapsack under a state budget—defeating *both* greedy $\sigma$-order and greedy $d_q\sigma^2$-order—rests on the counterexample with a budget of $6$ states and multiplets $(\sigma, d) = (0.6, 3),\; (0.6, 1),\; (0.5, 5),\; (0.5, 3)$: greedy $\sigma$-order takes $(0.6,3)$ and $(0.6,1)$ for retained weight $1.4400$, greedy $d_q\sigma^2$-order takes $(0.5,5)$ and $(0.6,1)$ for $1.6100$, whereas the optimal knapsack selection $(0.6,3)$ and $(0.5,3)$ retains $1.8300$.

**MPOs.** Operators become irreducible tensor operators carrying an irrep on an extra leg, and MPO bond channels carry irreps too. The bipartite-cut compression of tn-02 then counts channels as multiplets: for the spin-$\tfrac12$ Heisenberg chain the channels are identity ($j = 0$), the spin vector $\mathbf S$ ($j = 1$), and the closing identity ($j = 0$), so $D_{SU(2)} = 3$ multiplets against $D_{U(1)} = 1 + 3 + 1 = 5$ states—exactly (2) applied to the MPO bond (tn-02, §5). Two-body couplings $\sum_{i<j} C_{ij}\,\mathbf A_i \cdot \mathbf B_j$ compress without recoupling, because every crossing term carries a single irrep across the cut and the bipartite SVD acts on the scalar matrix $C$. Terms with three or more non-trivial operators are not determined until a coupling tree is chosen, and reordering their sites requires $6j$/$9j$ recoupling; a general symbolic compiler for them is a substantial project of its own. An auxiliary leg of a Kronecker-sum operator (tn-01, §5.1) carries the trivial irrep $j = 0$, as in the Abelian case (sym-03, §5.1).

## 5. What happens to environments and cost?

Environment tensors (tn-01, §3) are invariant tensors whose middle leg is an MPO bond carrying non-trivial irreps. Contracting them with a site tensor changes the fusion tree, so each contraction step applies $6j$ recoupling coefficients to pairs of reduced blocks before the dense matrix products.

**Bond-matrix factorisation inequality (per-spectrum bound).** Consider the dense cubic factorisation cost of a single bond matrix across a cut with $n$ spin-$\tfrac12$ sites on the smaller side. Letting $m_j$ be the multiplicity of spin-$j$ multiplets and $\chi^{U(1)}_m$ the dimension of the $S^z = m$ sector, the minimal-magnitude sector $m_{\min} \in \{0, \tfrac12\}$ ($0$ for even $n$, $\tfrac12$ for odd $n$) satisfies $\chi^{U(1)}_{m_{\min}} = \sum_j m_j = \chi_{SU(2)}$. Because all $m_j \ge 0$, at any fixed multiplet spectrum $\{m_j\}$ the **bond-matrix factorisation cost** obeys

$$
\sum_j m_j^3 \;\le\; \Bigl(\sum_j m_j\Bigr)^3 = \bigl(\chi^{U(1)}_{m_{\min}}\bigr)^3 \;\le\; \sum_m \bigl(\chi^{U(1)}_m\bigr)^3.
\tag{10}
$$

Both inequalities are non-strict: the first is an equality if and only if at most one irrep sector $j$ is populated; the second is an equality if and only if every multiplet has $j = 0$ (so $m_{\min} = 0$ is the sole $S^z$ sector). Note that (10) guarantees $\mathrm{cost}_{SU(2)} \le \mathrm{cost}_{U(1)}$ for any given $\{m_j\}$, *not* that the full-rank ratio caps truncated spectra (for example, keeping $\{0:1,\; 1:1,\; 2:1\}$ gives $\sum (\chi^{U(1)}_m)^3 / \sum m_j^3 = 45/3 = 15 > 346/36 = 9.61$). For a full-rank cut of $n = 1, \dots, 4$ spins-$\tfrac12$ (matching the centre bond of $L = 2n$), (10) evaluates to:

| $n$ ($L = 2n$ centre cut) | multiplicities $\{j : m_j\}$ | $\sum_j m_j^3$ | $\bigl(\sum_j m_j\bigr)^3 = (\chi^{U(1)}_{m_{\min}})^3$ | $\chi^{U(1)}_{m_{\min}}$ | $\sum_m (\chi^{U(1)}_m)^3$ |
|---:|---|---:|---:|---:|---:|
| $1$ | $\{ \tfrac12 : 1 \}$ | $1$ | $1$ | $\chi_{1/2} = 1$ | $2$ |
| $2$ | $\{ 0 : 1,\; 1 : 1 \}$ | $2$ | $8$ | $\chi_0 = 2$ | $10$ |
| $3$ | $\{ \tfrac12 : 2,\; \tfrac32 : 1 \}$ | $9$ | $27$ | $\chi_{1/2} = 3$ | $56$ |
| $4$ | $\{ 0 : 2,\; 1 : 3,\; 2 : 1 \}$ | $36$ | $216$ | $\chi_0 = 6$ | $346$ |

At the $L = 8$ centre bond ($n = 4$), the full-rank bond dimension compresses from $\chi_{U(1)} = 16$ to $\chi_{SU(2)} = 6$ (and the isolated dense bond-matrix cubic cost drops from $346$ to $36$). Separately, for the **global exact-diagonalisation (ED) state vector** on $L = 2n$ spins-$\tfrac12$, the ratio of the $S^z = 0$ sector to the $S = 0$ singlet sector is the Catalan ratio

$$
\frac{\dim(S^z = 0)}{\dim(S = 0)} = \frac{\binom{2n}{n}}{C_n} = n + 1
\qquad\text{(global ED vector; not MPS bond memory).}
\tag{11}
$$

At $L = 8$ ($n = 4$), (11) gives $70/14 = 5$—identically the operator-space count $\dim\operatorname{End}_T(V_{1/2}^{\otimes 4}) / \dim\operatorname{End}_G(V_{1/2}^{\otimes 4}) = 70/14 = 5$ derived in sym-02, §5 and §1 above. Equation (11) measures global ED storage only and must *never* be quoted as an MPS memory or runtime compression factor.

**Three empirical brakes fencing algebraic compression.** Neither (10) nor the full-rank table above is a measured sweep speedup. Three mechanisms cut into algebraic compression on real chains:

1. **Rapid decay of high-$j$ Schmidt weights (and $U(1)$ vs. $SU(2)$ cutoff semantics).** On the exact $L = 8$ OBC Heisenberg ground state (`[L8-E0]` $= -3.3749326$, full Schmidt rank $16$), the centre-bond multiplet weights $d_j \sigma^2$ (`[L8-centre-j=*-weights]`) are:
   - $j = 0$: $0.8934$, $4.14 \times 10^{-6}$;
   - $j = 1$: $0.1066$, $4.94 \times 10^{-5}$, $5.71 \times 10^{-7}$;
   - $j = 2$: $1.51 \times 10^{-7}$ (per-state $\sigma^2 = 3.02 \times 10^{-8}$).
   Almost all physical weight sits in $j \in \{0, 1\}$ ($d_j \in \{1, 3\}$). At full rank or at `cutoff = 2e-8` (`[L8-chi-ratio-full]`, `[L8-chi-ratio-disc<=2e-8]`), both conventions keep all states and $\chi_{U(1)} / \chi_{SU(2)} = 16/6 = 2.67$. At `cutoff = 1e-7` (`[L8-chi-ratio-disc<=1e-7]`), whole-multiplet $SU(2)$ must keep the $j = 2$ multiplet ($1.51\times 10^{-7} > 10^{-7}$, $\chi_{SU(2)} = 6$), whereas under per-state $U(1)$ `docut` truncation (matching `ITensors` $U(1)$ SVD, sym-03 Eq. (2)) the cumulative cut lands inside the tied quintuplet ($3 \times 3.02\times 10^{-8} = 9.06\times 10^{-8} \le 10^{-7}$), setting `docut` $= 3.02\times 10^{-8}$ and dropping all five states for an actual discarded weight of $1.51\times 10^{-7} > 10^{-7}$, lowering the actual ratio to $\chi_{U(1)}/\chi_{SU(2)} = 11/6 = 1.83$ (against $16/6 = 2.67$ if counted by whole multiplets). At `cutoff = 1e-6` (`[L8-chi-ratio-disc<=1e-6]`), both drop $j = 2$ and the smallest $j = 1$ multiplet, giving $8/4 = 2.00$.
2. **Small-block BLAS degradation.** Splitting a bond of moderate dimension into tiny reduced blocks $m_q \times m_q$ pushes dense linear algebra below BLAS cache-blocking and threading efficiency thresholds—the same sector-fragmentation mechanism whose block sizes are recorded for $U(1)$ in sym-03, §5.3 (core transcripts record sector sizes only, with no wall-clock timings).
3. **$6j$ recoupling and block-pair scheduling overhead.** Contracting an environment with a site tensor adds recoupling work scaling with the number of fusion-tree block pairs and irreps per leg rather than $\chi^3$. At small bond dimension this bookkeeping dominates; at large bond dimension reduced dense products dominate. Where the wall-clock crossover lies is library- and model-specific and must be measured at a fixed inner Krylov budget, never extrapolated from (10) or (11).

## 6. What changes in the three sweep solvers?

**Eigensolver (class E, alg-01).** Lanczos requires a Hermitian operator in the inner product it actually calls. In the unweighted reduced convention (1), the three-term recurrence, the interlacing bounds (nla-04, §3), and the variational upper bound hold only if the Krylov driver uses (3). Run in the plain Euclidean product with `ishermitian = true`, Lanczos sees the non-Hermitian $H_\theta$ of (5) and assembles a *symmetric* tridiagonal matrix from $\alpha_k = q_k^* H_\theta q_k$ and $\beta_k = \|r_k\|_2$ that does **not** equal $Q^* H_\theta Q$. Consequently, the symmetric-part Rayleigh floors ($-0.809017$ on the bond, $-1.651388$ on the chain) do *not* bound the Lanczos Ritz values, nor does the error have a fixed sign: two steps of Euclidean Lanczos give (`[L4-lanczos-2step-bond]`, `[L4-lanczos-2step-chain]`):

| operator | start $\lvert ss\rangle$ | start $\lvert tt;0\rangle$ | min over starts | Rayleigh floor | exact $E_0$ |
|---|---:|---:|---:|---:|---:|
| single bond $H_\theta$ (6) | $-0.603553$ | $-1.040569$ | $-1.059017$ | $-0.809017$ | $-0.750000$ |
| full chain $H_{\theta,\mathrm{chain}}$ (7) | $-1.540569$ | $-1.810660$ | $-1.901388$ | $-1.651388$ | $-1.616025$ |

Starting from $|ss\rangle$ lands *above* $E_0$, while starting from $|tt;0\rangle$ plunges well below even the Rayleigh floor; in the weighted metric (3), every generic start returns the exact eigenvalue (max error $\le 1.55 \times 10^{-15}$). The target total spin $S$ (not $S^z$) is fixed by the boundary bond irreps, so excited sectors of distinct $S$ are targeted directly without orthogonalising against lower-$S$ states.

**Linear solver (classes L+, L±, L~, alg-02).** CG on class L+ is valid only in the physical metric (3): the energy functional of alg-02, §3 is quadratic in the physical norm. GMRES remains algebraically applicable in any inner product, but it minimises the residual in the norm it is handed. A **relative** residual shifts between the physical and Euclidean norms by up to $\sqrt{\kappa_2(G)}$ of (4), whereas an **absolute** residual—and therefore an absolute Krylov `tol` (nla-03, §4.1)—shifts by up to $\sqrt{\max_q d_q}$ (for example, on a half-integer bond carrying $d = (2, 4)$, $\sqrt{\kappa_2(G)} = \sqrt{2}$ while the absolute residual can shift by up to $2$). The right-hand side must lie in the same total-spin sector as the solution, and sums of invariant MPS merge matching irreps rather than concatenating raw blocks.

**Exponential, TDVP, and 1-site sector locking (class X, alg-03).** The Lanczos exponential inherits the metric requirement. A sharper structural pitfall affects **one-site** sweeps (1-site DMRG and 1-site TDVP): because a one-site update stays strictly inside the fixed-rank tangent space $T_{|\psi\rangle}\mathcal M_{\boldsymbol\chi}$ (tn-01, §2), it cannot create a bond irrep whose current multiplicity is zero. On the $L = 4$ chain started from the singlet-dimer product $|ss\rangle$, bond 2 carries only $j = 0$ ($m_0 = 1, m_1 = 0$), so a one-site sweep freezes at $\langle ss|H|ss\rangle = -1.5$ (`[L4-<ss|H|ss>]`) instead of $E_0 = -1.6160254$.

Crucially, **1-site locking from $|ss\rangle$ is not $SU(2)$-specific**: even in an Abelian $U(1)$ run started from $|ss\rangle$, bond 2 has $\chi = 1$ (in $m = 0$), the 1-site tangent gradient vanishes identically ($4.22 \times 10^{-16}$), and the global minimum of $\langle H\rangle$ over the entire $U(1)$ bond-2 $\chi = 1$ manifold $|\psi\rangle = |l\rangle_{12} \otimes |r\rangle_{34}$ is still $-1.5$ (`[L4-U1-1site-locked-min]`). What *is* $SU(2)$-specific is **expansion granularity**: unlocking bond 2 requires injecting a complete $j = 1$ multiplet at once (minimum step $d_1 = 3$ states rather than $1$ state). Two-site sweeps or explicit subspace expansion must populate missing bond irreps before switching to one-site updates (the hybrid schedule of alg-02, §8).

## 7. How is a non-Abelian run verified?

Three checks carry over from the Abelian case, each in a sharpened form:

1. **Admissible initial states.** A non-Abelian code represents states of definite total spin $S$. An Abelian product state such as the Néel state $|\uparrow\downarrow\uparrow\downarrow\rangle$ is *not* one: on $L = 4$ it splits across three total-spin sectors with exact weights $\tfrac13$ ($S=0$), $\tfrac12$ ($S=1$), and $\tfrac16$ ($S=2$) (`[L4-neel-weights]`). An Abelian run and a non-Abelian run can therefore be compared step-for-step only from a common definite-spin state such as a singlet-dimer product $|ss\cdots\rangle$.
2. **Gauge-invariant comparison.** Compare energies, local observables, and Schmidt spectra—never raw tensor entries. Across any bond, the Abelian $U(1)$ Schmidt spectrum must equal the non-Abelian spectrum with each reduced singular value repeated $d_q$ times: on $L = 4$ bond 2, `[0.9659258, 0.1494292 (x3)]` (`[L4-bond2-schmidt]`); on $L = 6$ half-chain, `[0.706251 (x2), 0.032151 (x2), 0.009360 (x4)]`; on $L = 8$ centre bond, rank $16$ grouping into $(2, 3, 1)$ multiplets of dimensions $(1, 3, 5)$ with degeneracy spread $< 3.5 \times 10^{-14}$.
3. **Direct residuals in the physical metric.** Compute the direct residual $\|\hat H\psi - E\psi\|_2$ (nla-03, §5; alg-01, §4) using the weighted product (3). A residual or variance evaluated in stored coordinates without $G$ can be off by the factors of §2–§3.

## 8. What must be checked in a library before trusting it?

| convention | question to answer | consequence if mismatched |
|---|---|---|
| block normalisation | Are reduced blocks stored unweighted as in (1), or with $\sqrt{d_q}$ absorbed? | wrong norms, truncated weights, and Rayleigh quotients (§2–§4) |
| inner product seen by the Krylov code | Does the Krylov package call the library's own inner product (3), or a generic array dot product? | non-Hermitian local operator (5)–(8); invalid Lanczos and CG (§6) |
| `cutoff` semantics | Discarded weight (9) or singular-value ratio? | factor-of-$\sqrt{\cdot}$ misreadings (nla-02, §7) |
| `maxdim` unit | Multiplets ($\chi_{SU(2)}$) or states ($\chi_{U(1)}$)? | budgets off by the mean multiplet size (2); knapsack vs. sort (§4) |
| arrows and duals | How is a single leg reversed (dual irrep $V_j^* \cong V_j$ via $\varepsilon^{(j)}_{m,m'} = (-1)^{j-m}\delta_{m,-m'}$, Frobenius–Schur indicator $(-1)^{2j}$; sym-01, §3)? | silent sign errors on half-integer bonds or contraction mismatches |
| fermion parity | Is parity grading automatic or inserted by hand? | wrong signs in fermionic MPOs (cf. sym-02 scope note) |

A library that subclasses a generic array type is the most common source of the second failure: a generic Krylov package then falls back to element-wise dot products that ignore (3).

## 9. Checks

`checks/sym/04-nonabelian-sweep-stack.jl` uses only `LinearAlgebra`, `Printf`, and `Random` (no tensor-network or symmetry library); its transcript is `checks/output/sym/04-nonabelian-sweep-stack.txt`.

```bash
julia --project=checks checks/sym/04-nonabelian-sweep-stack.jl > checks/output/sym/04-nonabelian-sweep-stack.txt 2>&1
```

- §1 verifies the entire $L = 4$ benchmark card (§1.1) against $16 \times 16$ dense ED: orthonormality $4.58\times 10^{-16}$, bond/chain closure $\le 7.11\times 10^{-16}$, `[L4-E0]` $= -1.6160254037844377$ ($8.88\times 10^{-16}$ vs. $-\tfrac34 - \tfrac{\sqrt3}{2}$), `[L4-Ha=U.diag.UT]` error $1.27\times 10^{-16}$, `[L4-unweighted-floor-bond]` $= -0.8090169943749472$ (upper $0.309017$), `[L4-unweighted-floor-chain]` $= -1.6513878188659965$ ($8.88\times 10^{-16}$ vs. $-\frac{3+\sqrt{13}}{4}$), and `[L4-|<psi0|GS>|]` $= 0.9999999999999998$. It also executes 2-step Hermitian Lanczos (`[L4-lanczos-2step-bond]` and `[L4-lanczos-2step-chain]`): Euclidean Lanczos gives $-0.603553$ / $-1.540569$ from $|ss\rangle$, $-1.040569$ / $-1.810660$ from $|tt;0\rangle$, and minima $-1.059017$ / $-1.901388$ over starts (dropping below the Rayleigh floors), whereas weighted Lanczos recovers exact eigenvalues to $4.44\times 10^{-16}$ / $1.55\times 10^{-15}$.
- §2 verifies the bond-2 cut (`[L4-bond2-schmidt]` $= [0.9659258, 0.1494292\;(\times 3)]$, triplet spread $5.55\times 10^{-16}$; `[L4-sqrt(d)-absorbed-triplet]` $= 0.2588190451025214$; `[L4-discarded-maxdim1]` $= 0.0669872981077810$ vs. wrong unweighted $0.0223291$; $6$ non-zero $U(1)$ CG entries on $A^{[2]}$ collapsing to $2$ reduced scalars) and solves the 6-state-budget knapsack counterexample by exhaustive search ($1.4400$ in $\sigma$-order, $1.6100$ in $d\sigma^2$-order, $1.8300$ optimal).
- §3 verifies 1-site locking (`[L4-<ss|H|ss>]` $= -1.4999999999999991$, `[L4-U1-1site-locked-min]` $= -1.5000000000000000$ over $200$ seeded starts, 1-site tangent gradient $4.22\times 10^{-16}$) and the $L = 4$ Néel weights (`0.3333333`, `0.5000000`, `0.1666667`).
- §4 diagonalises the $256 \times 256$ $L = 8$ OBC Heisenberg Hamiltonian (`[L8-E0]` $= -3.3749325986878951$, Schmidt rank $16$, degeneracy spread $3.46\times 10^{-14}$), prints exact per-$j$ multiplet weights ($j=0$: $0.8933887$, $4.14\times 10^{-6}$; $j=1$: $0.106557$, $4.94\times 10^{-5}$, $5.71\times 10^{-7}$; $j=2$: $1.51\times 10^{-7}$), confirms `[L8-ranking]` identical (`[0, 1, 1, 0, 1, 2]`) under both $\sigma$ and $\sqrt{d_j}\sigma$, and measures $\chi_{U(1)} / \chi_{SU(2)}$ comparing $U(1)$ `docut` vs. whole-multiplet $SU(2)$ cutoffs (`16/6 = 2.67` at full rank and `2e-8`, `11/6 = 1.83` vs. `16/6 = 2.67` at `1e-7`, `8/4 = 2.00` at `1e-6`).
- §5 verifies the full-rank bond cost table for $n = 1 \dots 4$ (`1|1|2`, `2|8|10`, `9|27|56`, `36|216|346`), the global ED Catalan ratio $n + 1$ for $L = 2 \dots 8$ ($70/14 = 5$ at $L = 8$), and $\dim\operatorname{End}_T / \dim\operatorname{End}_G = 70 / 14 = 5$ at $L = 4$.
- §6 retains the $N = 6$ Heisenberg ground-state check ($E_0 = -2.4935771339$, $\langle S^2\rangle = -2.08\times 10^{-17}$): half-chain Schmidt values $0.706251$, $0.032151$ ($\times 2$ each) and $0.00936$ ($\times 4$) group into multiplets of dimensions $2, 2, 4$.

## 10. Summary

- Schur's lemma stores invariant tensors as reduced blocks (1); Abelian symmetry (sym-03) is $d_q = 1$. Bond dimensions shrink from $\sum_q d_q m_q$ to $\sum_q m_q$ (2), at the price of fusion-tree and $6j$ bookkeeping (sym-02).
- Reduced blocks carry the $d_q$-weighted inner product (3). Using the plain Euclidean product introduces the non-isometric basis $W = V G^{1/2}$ with Gram matrix $G = \bigoplus_q d_q I_{m_q^2}$ (4) (for square blocks; $d_q I_{m_q n_q}$ rectangular) and makes the local operator $H_\theta = G^{-1/2} H_a G^{1/2}$ non-Hermitian (5)–(7); on the $L=4$ benchmark card, unweighted Rayleigh quotients drop to $-0.809017 < -0.75$ (bond) and $-1.651388 < -1.616025$ (chain), and 2-step Euclidean Hermitian Lanczos drops even lower (down to $-1.059017$ / $-1.901388$) or lands above $E_0$ ($-1.540569$ from $|ss\rangle$).
- Truncation preserves whole multiplets, weights discarded weight by $d_q \sigma^2$ (9), requires defining `maxdim` in states vs. multiplets, and becomes a 0–1 knapsack problem under a state budget (budget of $6$ states: $\sigma$-order $1.4400$, $d\sigma^2$-order $1.6100$, optimal $1.8300$). MPO channels count multiplets ($D_{SU(2)} = 3$ vs. $D_{U(1)} = 5$ for Heisenberg).
- The bond-matrix factorisation inequality (10) holds at any given multiplet spectrum (not as a ratio cap across truncated spectra), and the global ED Catalan ratio (11) measures global vectors only; both are fenced in practice by three empirical brakes (rapid high-$j$ Schmidt decay and $U(1)$ vs. $SU(2)$ cutoff semantics measured at $L=8$, small-block BLAS degradation, and $6j$ scheduling overhead).
- Eigen, linear, and exponential sweeps require the physical metric; 1-site locking from $|ss\rangle$ freezes at $-1.5$ in *both* $U(1)$ and $SU(2)$, with $SU(2)$ differing in expansion granularity (adding a whole $d_j = 3$ multiplet at once).
- Verify from a common definite-spin state (not Néel), compare gauge-invariant Schmidt spectra with multiplicities expanded, and measure direct residuals in the physical metric.

---

**Links:** [[docs/sym/01-lie-algebras-and-irreps.md]] · [[docs/sym/02-cg-and-recoupling.md]] · [[docs/sym/03-abelian-block-sparse.md]] · [[docs/nla/04-hermitian.md]] · [[docs/nla/02-svd.md]] · [[docs/tn/01-mps-geometry.md]] · [[docs/tn/02-mpo-compression.md]] · [[docs/alg/01-dmrg-eigensolvers.md]] · [[docs/alg/02-dmrg-linsolve.md]] · [[docs/alg/03-krylov-tdvp.md]] · [[docs/synthesis/01-error-budgets-and-failures.md]]
