---
title: "Physics and tensor-network worked examples for ATG (Papers 01–03 & 14)"
tags:
  - concept/tensor-networks
  - concept/aklt
  - concept/cluster-states
  - concept/asymptotic-spectrum
  - concept/renyi-entropy
  - concept/filtrations
  - topic/atg
status: draft
series: "ATG reading notes (informal)"
source: "Worked physics and TN companion modeled on ATG-guide-v50.pdf, verified by scripts/physics_tn_examples.py"
---

*Informal formal-theory companion (outside the CI-tracked `docs/` curriculum). Modeled on the step-by-step worked-example pedagogy of the ATG reading guide (`ATG-guide-v50.pdf`), this note translates the abstract machinery of Notes [01](01-strassen-to-euclidean-spectrum.md)–[07](07-cluster-price-and-planar-bounds.md) into six explicit, hand-checkable quantum many-body and tensor-network examples: (1) 1D open and 3-site periodic AKLT valence-bond solids, (2) 2D square cluster and toric-code star PEPS on the $3\times 4$ rectangle, (3) 1D rainbow-cut SVD truncation versus Paper 02 dual-error quantization, (4) a four-quadrant Proposition 3.1 audit across flat, Clifford, sheared, and gapped-MPS Schmidt spectra, (5) ferromagnetic Ising cat versus single-magnon $W$ states along the transverse-tilt border-rank curve, and (6) non-commuting Pauli $Z/X/Y$ measurement flags versus Bruhat adaptation. Every numerical value and algebraic identity is reproduced by [scripts/physics_tn_examples.py](scripts/physics_tn_examples.py).*

> [!warning] Epistemic & logarithm convention
> - **Examples 1–3** use **$\log_2$ (bits)**, matching ATG Papers 01–02 ([01-strassen-to-euclidean-spectrum.md](01-strassen-to-euclidean-spectrum.md), [02-dual-error-and-cross-place-transfer.md](02-dual-error-and-cross-place-transfer.md)).
> - **Examples 4–6** use **natural logarithms ($\log = \ln$, nats)**, matching ATG Paper 03 ([03-adelic-comparison-and-filtrations.md](03-adelic-comparison-and-filtrations.md)) and Notes [04](04-order3-counterexamples.md)–[06](06-vrana-renyi-and-schur-weyl-convergence.md).
> - All contractions, ranks, singular values, Smith normal forms, two-site Proposition 3.1 bounds, and CVZ triangle computations are **unconditional**; consequences invoking ATG Paper 01 general planar pricing existence, Paper 02 Claimed Theorem 1.1, Paper 03 Theorem A.1 (with continuity of $\exp P_v$), or Vrana's variational representation ([05-order3-bounds-and-hyperdeterminant.md](05-order3-bounds-and-hyperdeterminant.md), Eq. (27)) are **conditional** and labeled explicitly.

# Physics and Tensor-Network Worked Examples for ATG

| Example | Physics / TN model | ATG layer | Main lesson |
| :---: | :--- | :--- | :--- |
| **Ex. 1** | 1D open AKLT chain ($N$ spins) & 3-site periodic AKLT ring ($\varepsilon_3$) | Paper 01 | SPT wire preserves exact Euclidean price ($N-1$ bits); periodic loop projection compresses $\langle 2,2,2\rangle$ ($3 \to 2.3774$ bits) |
| **Ex. 2** | 2D square cluster $\lvert C_\square\rangle$, toric-code star $\lvert +\rangle_{\text{star}}$ & diagonal pairing ($3\times 4$ rect.) | Paper 01 | Algebraic shared-label factorization ($11$ bits) strictly beats naive $\chi=2$ PEPS perimeter counting ($14$ bits) |
| **Ex. 3** | 1D rainbow cut $Y = I_{64}$: Eckart–Young SVD vs. fixed-point quantization + $2^q$ corruption | Paper 02 | Finite-$\chi$ SVD breaks $\alpha < \eta_{\mathrm{crit}}$ even at $\chi=63$, while dual-error $2^q$ noise cannot discount asymptotic rate |
| **Ex. 4** | Four-quadrant bipartition cuts ($I_4$, $H_4$, shear $\bigl(\begin{smallmatrix}1&p^m\\0&1\end{smallmatrix}\bigr)$, gapped MPS $\operatorname{diag}(p^3,p^2,p,1)$) | Paper 03 (Prop. 3.1) | Separates Archimedean Schmidt decay ($\operatorname{gap}_\infty$) from $p$-adic SNF decay ($\operatorname{gap}_p$) inside one height budget |
| **Ex. 5** | Ising cat $\lvert\mathrm{GHZ}\rangle$ vs. single-magnon $\lvert W\rangle$ & transverse tilt $\lvert\psi_\epsilon\rangle \leftrightarrow T_{p,m}$ | Paper 03 & Notes 04–06 | One curve unifies weak-field border-rank magnon physics ($\epsilon\to 0$, peak $\tau = \varphi^{-5}$) with $p$-adic degeneration ($\epsilon=p^m$) |
| **Ex. 6** | Non-commuting Pauli flags ($Z, X$ vs. $Z, X, Y$) | Papers 03 §5 & 14 | Two flags Bruhat-diagonalize $T_{ZX} \to \mathrm{GHZ}_2$; three flags force a rank-$3$ $\mathfrak{sl}_2$ tensor with no shared adapted frame |

---

## Example 1 (Paper 01): 1D Open AKLT Chain vs. 3-Site Periodic AKLT Ring

### Physical setup: valence-bond solids as local restrictions of Bell wires

In condensed-matter physics, the spin-$1$ **Affleck–Kennedy–Lieb–Tasaki (AKLT)** ground state is constructed from spin-$1/2$ valence-bond singlets $|\Psi^-\rangle = |01\rangle - |10\rangle$ placed on every lattice edge, followed by projecting the two virtual spin-$1/2$'s at each bulk vertex onto the symmetric spin-$1$ triplet subspace $P_{S=1} : \mathbb C^2 \otimes \mathbb C^2 \to \mathbb C^3$:

$$
P_{S=1} = |+\rangle\langle 00| + |0\rangle\frac{\langle 01| + \langle 10|}{\sqrt 2} + |-\rangle\langle 11|.
\tag{1}
$$

Because $|\Psi^-\rangle = (i\sigma_y \otimes I_2) E_{uv}(2)$ is locally unitary to a single Bell wire $E_{uv}(2)$, **every AKLT state is literally a single-site linear restriction of a shared-label Bell-wire tensor**—putting it straight into ATG Paper 01's monotonicity rule!

```mermaid
flowchart LR
    subgraph Open["1D Open AKLT Chain (x_k = k-1, L = N-1)"]
        A1["Site 1 (spin-1/2)\nx=0"] ---|"singlet"| A2["Site 2 (P_S=1)\nx=1"] ---|"singlet"| A3["Site 3 (P_S=1)\nx=2"] ---|"singlet"| A4["Site 4 (spin-1/2)\nx=3"]
    end
    subgraph Ring["3-Site Periodic AKLT Ring (equilateral L=1)"]
        R1["A (P_S=1)"] ---|"singlet"| R2["B (P_S=1)"]
        R2 ---|"singlet"| R3["C (P_S=1)"]
        R3 ---|"singlet"| R1
    end
```

### Part A — Straight 1D open AKLT chain: exact Euclidean price $H = N - 1$ bits

Place $N \ge 2$ sites at integer coordinates $x_k = k - 1 \in \mathbb R^2$ ($k = 1, \dots, N$), with spin-$1/2$ edge modes at $x_1 = 0$ and $x_N = N - 1$ and spin-$1$ projected sites in the bulk ($k = 2, \dots, N - 1$).

- **Step 1 (VBS parent upper bound).** Before applying $P_{S=1}$, the unprojected parent tensor $\mathrm{VBS}_N = \bigotimes_{k=1}^{N-1} |\Psi^-\rangle_{k, k+1}$ consists of $N - 1$ unit-length Bell wires, so every compatible planar Euclidean pricing system $H$ assigns it
  $$
  H(\mathrm{VBS}_N) = \sum_{k=1}^{N-1} d(x_k, x_{k+1})\log_2 2 = N - 1\text{ bits}.
  \tag{2}
  $$
  Because $P_{S=1}$ acts strictly inside each bulk site $k \in \{2, \dots, N-1\}$, local restriction monotonicity immediately gives $H(\mathrm{AKLT}_N^{\text{open}}) \le N - 1$.
- **Step 2 (Bulk $|0\rangle$-measurement lower bound via MPS matrices).** In right-canonical MPS form ([tn-01](../../docs/tn/01-mps-geometry.md)), the bulk AKLT tensor has the three $2\times 2$ matrices
  $$
  A^{[+]} = \sqrt{\frac{2}{3}}\begin{pmatrix}0 & 1\\ 0 & 0\end{pmatrix}, \qquad
  A^{[0]} = \frac{1}{\sqrt{3}}\begin{pmatrix}-1 & 0\\ 0 & 1\end{pmatrix}, \qquad
  A^{[-]} = \sqrt{\frac{2}{3}}\begin{pmatrix}0 & 0\\ -1 & 0\end{pmatrix}.
  \tag{3}
  $$
  Now apply the rank-$1$ single-site linear functional $\langle 0|_k$ (measuring $S_z = 0$) on every bulk spin $k = 2, \dots, N-1$. The contracted matrix between the two distant edge spins $x_1 = 0$ and $x_N = N-1$ is
  $$
  (A^{[0]})^{N-2} = \left(-\frac{1}{\sqrt{3}}\right)^{N-2} (\sigma^z)^{N-2},
  \tag{4}
  $$
  whose two singular values are identical and strictly positive, $\sigma_1 = \sigma_2 = 3^{-(N-2)/2}$ (verified in [scripts/physics_tn_examples.py](scripts/physics_tn_examples.py) for $N = 3, 4, 5, 6$). Up to a nonzero scalar and a local $\sigma^z$, this post-measurement boundary state is **exact $E_{1, N}(2)$ across distance $L = N - 1$**! Local monotonicity therefore forces
  $$
  H(\mathrm{AKLT}_N^{\text{open}}) \ge H\bigl(E_{1, N}(2)\bigr) = d(x_1, x_N)\log_2 2 = N - 1\text{ bits}.
  \tag{5}
  $$
- **Step 3 (Exact pinch).** Combining (2) and (5) pins down the Euclidean price uniquely for *every* admissible planar pricing system $H$ (without invoking CVZ or non-constructive existence):
  $$
  H(\mathrm{AKLT}_N^{\text{open}}) = N - 1\text{ bits} \qquad (\forall\, N \ge 2).
  \tag{6}
  $$

### Part B — Periodic 3-site AKLT ring: Strassen's $\langle 2,2,2\rangle$ compressed to Levi-Civita $\varepsilon_3$

Now wrap three spin-$1$ AKLT sites into a periodic ring on the equilateral triangle $Q$ of side $L = 1$ ($W(Q) = 3/2$).

- **Step 1 (Unprojected parent = $\langle 2,2,2\rangle$).** Three singlets on edges $AB, BC, CA$ are locally unitary to the $2\times 2$ matrix-multiplication tensor $\langle 2,2,2\rangle = E_{AB}(2)\otimes E_{BC}(2)\otimes E_{CA}(2)$, whose exact Euclidean price is $H(\langle 2,2,2\rangle) = (1 + 1 + 1)\log_2 2 = 3.000$ bits.
- **Step 2 (Exact contraction yields the Levi-Civita singlet $\varepsilon_3$).** Contracting $P_{S=1}^{\otimes 3}$ on the three singlets—or equivalently computing $\operatorname{Tr}(A^{[m_A]} A^{[m_B]} A^{[m_C]})$ from (3)—eliminates all terms except the six permutations of $(+, 0, -)$ (verified identically by both routes in `physics_tn_examples.py`):
  $$
  |\mathrm{AKLT}_3^{\text{ring}}\rangle \;\propto\; \varepsilon_3 := |+0-\rangle + |0-+\rangle + |-+0\rangle - |+-0\rangle - |0+-\rangle - |-0+\rangle = \sum_{\pi \in S_3}\operatorname{sgn}(\pi)\,|m_{\pi(1)} m_{\pi(2)} m_{\pi(3)}\rangle.
  \tag{7}
  $$
- **Step 3 (Comparing four bounds on the equilateral triangle $L = 1$).** Every single-site reduced density matrix of $\varepsilon_3$ is maximally mixed on $\mathbb C^3$: $\rho_A = \rho_B = \rho_C = \frac{1}{3} I_3$. Because $\dim V_s = 3$ caps every marginal entropy at $\log_2 3$ and $\rho_s = \frac{1}{3} I_3$ attains that ceiling simultaneously on all three legs, the CVZ quantum functional ([05-order3-bounds-and-hyperdeterminant.md](05-order3-bounds-and-hyperdeterminant.md), §3) evaluates **exactly** to $F^{\hat\theta}(\varepsilon_3) = 3$ on *every* triangle $Q$!

| Estimate on $\lvert\mathrm{AKLT}_3^{\text{ring}}\rangle = \varepsilon_3$ ($L = 1, W(Q) = 3/2$) | Formula | Value (bits) | Status |
| :--- | :--- | :---: | :--- |
| Naive CP tensor-rank upper bound ($R(\varepsilon_3) \le 5$; in fact $=5$, Atkinson–Lloyd 1980, explicit $5$-term sum in script) | $\frac{3}{2}\log_2 5$ | $3.48289$ | Valid upper bound (worse than VBS!) |
| VBS / MPS parent loop upper bound ($\langle 2,2,2\rangle$) | $2W(Q)\log_2 2$ | $3.00000$ | Valid upper bound (unprojected virtual loop) |
| **Exact CVZ spectral price $H_{\mathrm{CVZ}}(\varepsilon_3)$** | $W(Q)\log_2 3$ | **$2.37744$** | Exact for $H = H_{\mathrm{CVZ}}$ (drops by $\frac{3}{2}\log_2\frac{4}{3} = 0.62256$ bits) |
| Single-site measurement lower bound ($\langle 0\rvert_C \varepsilon_3 = \lvert -+\rangle - \lvert +-\rangle$) | $d_{\max}\log_2 2$ | $1.00000$ | Universal lower bound for *all* $H$ |

Moreover, given Vrana's variational representation for $P^{\mathrm{Vrana}}_{\infty,\lambda}$ ([05-order3-bounds-and-hyperdeterminant.md](05-order3-bounds-and-hyperdeterminant.md), Eq. (27)), $\rho_s = I_3/3$ has Keyl–Werner rate $I_{\varepsilon_3}(1/3,1/3,1/3) = 0$ at the exact global entropy ceiling $\log 3$, forcing $\operatorname{gap}_\infty^{\mathrm{Vrana}}(\varepsilon_3) = 0$ on **every triangle shape** (unlike the $W$-state, whose Archimedean gap vanishes only on equilateral triangles).

> [!note] Remark 8.1 — AKLT valence-bond solids, SPT hidden string order, and measurement teleportation
> The 1D spin-$1$ AKLT chain is the prototype of a **symmetry-protected topological (SPT)** phase protected by $\mathrm{SO}(3)$ (or $\mathbb Z_2 \times \mathbb Z_2$) symmetry. Although two-point spin correlations $\langle S_i^z S_j^z\rangle$ decay exponentially with correlation length $\xi = 1/\ln 3$, the **nonlocal string order parameter** $\langle S_i^z \exp(i\pi\sum_{k=i+1}^{j-1} S_k^z) S_j^z\rangle = -4/9$ remains constant to arbitrary distance, and measuring every bulk spin in the $\{|0\rangle, |x\rangle, |y\rangle\}$ basis teleports a maximally entangled Bell pair cleanly from one end to the other. Equation (6) is the exact Paper 01 manifestation of this SPT wire capacity: projecting $\mathbb C^2\otimes\mathbb C^2 \to \mathbb C^3$ loses **zero** Euclidean price along a straight open chain for every admissible $H$, whereas for $H = H_{\mathrm{CVZ}}$, closing the loop into a $3$-site ring strictly compresses the price from $2W(Q)\log_2 2$ to $W(Q)\log_2 3$ (a total drop of $W(Q)\log_2(4/3)$ bits; for general admissible $H$ the unconditional bounds above establish only $1 \le H(\varepsilon_3) \le 3$ bits).

---

## Example 2 (Paper 01): 2D Square Cluster State $|C_\square\rangle$ & Toric-Code Star on the $3\times 4$ Rectangle

### Physical setup: why naive $\chi = 2$ PEPS edge-counting overpays on 2D loops

Place four qubits at the vertices of the $3\times 4$ rectangle of [05-order3-bounds-and-hyperdeterminant.md](05-order3-bounds-and-hyperdeterminant.md), §5: $A=(0,0)$, $B=(4,0)$, $C=(4,3)$, $D=(0,3)$, so $d_{AB} = d_{CD} = 4$, $d_{BC} = d_{AD} = 3$, diagonals $d_{AC} = d_{BD} = 5$, and half-perimeter $W(S) = 7$.

In 2D tensor-network theory, any bond-dimension $\chi = 2$ PEPS on this plaquette can be prepared by placing one Bell wire $E_{uv}(2)$ along each of the four boundary edges and applying local PEPS vertex tensors $T_A, T_B, T_C, T_D$. That naive PEPS bond count yields an immediate upper bound equal to the **full perimeter**:

$$
H_{\text{PEPS-loop}} = (d_{AB} + d_{BC} + d_{CD} + d_{DA})\log_2 2 = 4 + 3 + 4 + 3 = 14\text{ bits}.
\tag{8}
$$

Can Paper 01's shared-label geometry beat this 14-bit PEPS bound? We test four canonical 4-qubit states on the exact same rectangle.

### Step-by-step walkthrough on the 2D square cluster state $|C_\square\rangle$

Define the 4-qubit ring/square cluster state (minimal 2D MBQC plaquette):

$$
|C_\square\rangle := \mathrm{CZ}_{AB}\mathrm{CZ}_{BC}\mathrm{CZ}_{CD}\mathrm{CZ}_{DA}|+\rangle^{\otimes 4}
= \frac{1}{4}\sum_{x_A, x_B, x_C, x_D \in \{0,1\}} (-1)^{x_A x_B + x_B x_C + x_C x_D + x_D x_A}\,|x_A x_B x_C x_D\rangle.
\tag{9}
$$

- **Step 1 (Factor the quadratic phase and apply local Hadamards).** Observe the modular identity $x_A x_B + x_B x_C + x_C x_D + x_D x_A \equiv (x_A + x_C)(x_B + x_D) \pmod 2$. Applying the local unitary $H^{\otimes 4}$ (verified entry-by-entry in `physics_tn_examples.py`) collapses all $16$ terms down to just **four** computational basis strings (bit order $A, B, C, D$):
  $$
  (H^{\otimes 4})\bigl(4|C_\square\rangle\bigr)
  = 2\bigl(|0000\rangle + |0101\rangle + |1010\rangle - |1111\rangle\bigr)
  = 2\sum_{u, v \in \{0,1\}} (-1)^{uv}\,|u\rangle_A |v\rangle_B |u\rangle_C |v\rangle_D.
  \tag{10}
  $$
- **Step 2 (A one-line contraction beating the 14-bit PEPS bound by 3 bits).** Take the tensor product of **one 3-site shared-label tensor** $D_{\{A,C,D\}}(2)$ (cost $W(\{A,C,D\}) = \frac{3+4+5}{2} = 6$ bits) and **one diagonal Bell wire** $E_{BD}(2)$ (cost $d_{BD} = 5$ bits):
  $$
  U := D_{\{A,C,D\}}(2) \otimes E_{BD}(2) = \sum_{u, v \in \{0,1\}} |u\rangle_A \otimes |v\rangle_B \otimes |u\rangle_C \otimes |u, v\rangle_D.
  \tag{11}
  $$
  Site $D$ sees *both* labels $(u, v) \in \mathbb C^2 \otimes \mathbb C^2$. Apply the single-site $2\times 4$ linear contraction $L_D(|u, v\rangle) := (-1)^{uv}|v\rangle$ at site $D$ (and identities at $A, B, C$):
  $$
  (I_A \otimes I_B \otimes I_C \otimes L_D)\,U = \sum_{u,v \in \{0,1\}} (-1)^{uv}\,|u\rangle_A |v\rangle_B |u\rangle_C |v\rangle_D = 2(H^{\otimes 4})|C_\square\rangle.
  \tag{12}
  $$
  By local restriction monotonicity and $\otimes$-additivity,
  $$
  H(|C_\square\rangle) \le H\bigl(D_{\{A,C,D\}}(2)\bigr) + H\bigl(E_{BD}(2)\bigr) = 6 + 5 = 11\text{ bits} \;<\; 14\text{ bits}.
  \tag{13}
  $$
- **Step 3 (Single-site measurement lower bound).** Applying normalized $\langle +|_A = \frac{1}{\sqrt 2}(\langle 0| + \langle 1|)$ to (10) (equivalently a $Z$-basis measurement on $A$ in $|C_\square\rangle$) followed by $H_C$ leaves $2(|000\rangle + |111\rangle)_{BCD} = 2\,\mathrm{GHZ}_{\{B,C,D\}}$, whose exact Euclidean price is $W(\{B,C,D\}) = 6$ bits! Hence $6 \le H(|C_\square\rangle) \le 11$ bits for *every* compatible planar pricing system $H$. *(Sharpened in [07-cluster-price-and-planar-bounds.md](07-cluster-price-and-planar-bounds.md): placing an auxiliary point at $O = [A,C]\cap[B,D]$ pins $\widetilde R_{\mathrm{geom}}(|C_\square\rangle) = 10$ bits unconditionally and lowers $H(|C_\square\rangle) \le 10$ bits via Paper 01 Thm. 5.3, while simultaneous-geodesic convexity raises the lower bound to $8$ bits—narrowing the window to $H(|C_\square\rangle) \in [8, 10]$ bits conditionally, and $[20/3, 12]$ bits unconditionally via an exact rational $n = 3$ restriction and $T_\square \preceq T_0 \oplus T_1$.)*

### Side-by-side comparison of four 4-qubit TN states on the $3\times 4$ rectangle

| State on $3\times 4$ rectangle ($W(S)=7$, PEPS loop $= 14$) | Cut ranks $(AB\vert CD,\; AD\vert BC,\; AC\vert BD)$ | Exact / sandwiched Euclidean price $H$ | Key structural feature |
| :--- | :---: | :---: | :--- |
| **Toric-code star** $\lvert +\rangle_{\text{star}} = \sum_{\oplus x=0}\lvert x_A x_B x_C x_D\rangle$ | $(2, 2, 2)$ | **$7$ bits (exact)** | Locally unitary to $\mathrm{GHZ}_4$ via $H^{\otimes 4}$: cuts PEPS loop cost in half ($14 \to 7$) |
| **1D bent cluster chain** $\lvert C_4^{\text{open}}\rangle$ on $AB$–$BC$–$CD$ | $(2, 4, 4)$ | $[5,\; 11]$ bits | $X_B, Z_D$ measurement teleports $2\,E_{AC}(2)$ across diagonal $d_{AC} = 5$ |
| **2D square cluster** $\lvert C_\square\rangle$ | $(4, 4, 2)$ | $[6,\; 11]$ bits ($\to [8,\; 10]$ in [Note 07](07-cluster-price-and-planar-bounds.md)) | One-line contraction (12) beats $14$-bit PEPS perimeter by $3$ bits; $O=[A,C]\cap[B,D]$ pins $\widetilde R_{\mathrm{geom}} = 10$ |
| **Diagonal Bell pairing** $E_{AC}(2)\otimes E_{BD}(2)$ | $(4, 4, 1)$ | **$10$ bits (exact)** | Differs from $H^{\otimes 4}\lvert C_\square\rangle$ by **one minus sign** ($+1 \to -1$ on $\lvert 1111\rangle$) |

> [!note] Remark 8.2 — Graph/cluster states, PEPS bond counting, and stabilizer parity duality
> A **graph state** $|G\rangle = \prod_{(u,v)\in E}\mathrm{CZ}_{uv}|+\rangle^{\otimes |V|}$ has a canonical PEPS representation with bond dimension $\chi = 2$ on every edge of $G$, giving the standard area-law upper bound $S_0(\partial R) \le |\partial R|\log_2 2$. The table above shows two sharp lessons from Paper 01:
> 1. **Multipoint shared labels beat edge-by-edge PEPS counting:** Both the toric-code star ($14 \to 7$ bits) and $|C_\square\rangle$ ($14 \to 11$ bits) strictly undercut the sum of $\chi = 2$ PEPS edge lengths by routing correlation through planar half-perimeter triangles/polygons instead of independent 2-party wires.
> 2. **A single phase flip separates tensor-product geometry from genuine 4-partite entanglement:** Flipping the sign of $|1111\rangle$ in $E_{AC}(2)\otimes E_{BD}(2)$ turns a factorized diagonal pairing (exact price $10$, rank $1$ across $AC|BD$) into the genuinely 4-partite entangled cluster state $|C_\square\rangle$ (rank $2$ across $AC|BD$).

---

## Example 3 (Paper 02): 1D Rainbow Cut $Y = I_{64}$ — Eckart–Young SVD vs. Dual-Error Quantization

### Physical setup: volume-law bipartition cut under truncation vs. arithmetic noise

Consider a 12-qubit 1D **rainbow** (or thermofield-double) state arranged across a central bipartition cut of distance $d = 1$ with six concentric Bell pairs crossing the cut. Its unnormalized bipartition matrix is $Y = I_{64}$, with $\|Y\|_F = 8$, coordinate count $D_Y = 64^2 = 4096$ ($\log_2 D_Y = 12$), and exact Euclidean price $w(Y) = 6.0$ bits.

Compare three physically and arithmetically distinct approximations $Y = Z + G + L$ against Paper 02's rate lower bound ([02-dual-error-and-cross-place-transfer.md](02-dual-error-and-cross-place-transfer.md), Eqs. (10) and (12), where $\eta_{\mathrm{crit}} = \frac{6}{6+12} = \frac{1}{3}$ and pure-$L$ threshold $\varepsilon_{\mathrm{crit}} = (2^{1/3}-1)/3 \approx 0.08664$):

1. **Case (a) — Standard Eckart–Young SVD truncation to bond dimension $\chi < 64$:** Keep the top $\chi$ singular values ($Z = \operatorname{diag}(I_\chi, 0)$, $G = 0$, $L = \operatorname{diag}(0, I_{64-\chi})$, $b = 0$). Even dropping a **single** Bell-block mode ($\chi = 63$, exact price $5.9773$ bits) incurs relative Frobenius error
   $$
   \frac{\|L\|_F}{\|Y\|_F} = \sqrt{\frac{64 - 63}{64}} = \frac{1}{8} = 0.1250 > \varepsilon_{\mathrm{crit}} = 0.08664 \implies \alpha = \log_2\!\left(1 + \frac{3}{8}\right) = 0.4594 > \frac{1}{3}.
   \tag{14}
   $$
   Paper 02's lower bound turns negative ($-4.1989$ even as $n \to \infty$ if one holds $\varepsilon = 0.125$ fixed!), which is **mathematically mandatory**: rank-$63$ really *does* achieve $\varepsilon = 0.125$ at price $< 6$, so no valid theorem could forbid it at fixed $\varepsilon$. Only on $n$ copies ($I_{64}^{\otimes n} = I_{2^{6n}}$) when the truncated tail fraction shrinks to $0$ ($\varepsilon_n \to 0$) does $\alpha_n \to 0$ force $\frac{1}{n}\log_2 \chi_n \to 6$.
2. **Case (b) — $b$-bit fixed-point quantization plus catastrophic $2^q$ modular corruption:** Take $Z = I_{64} - 2^{76} M_{12} - \frac{1}{16} M_{11}$ ($b = 4, q = 76$, $\|L\|_F / \|Y\|_F = 1/128 \approx 0.00781$, $\|Y - Z\|_F \approx 2^{76}$). Standard Weyl singular-value perturbation theory is totally useless because $\|Y - Z\|_F = 2^{76}$ swamps $\|Y\|_F = 8$ by $22$ orders of magnitude; yet Paper 02's Claimed Theorem 1.1 ([02-dual-error-and-cross-place-transfer.md](02-dual-error-and-cross-place-transfer.md)) gives $\mathcal P_2(Z) > 3.1786$ at $n = 1$, and at $n = 1000$ ($b = 16, q = 4000, \varepsilon = 10^{-4}$) locks the per-copy rate to $\mathcal P_2(Z_n)/n \ge 5.9452$ ($99.09\%$ of $6$ bits).
3. **Case (c) — Pure mod-$8$ scaling ($Z = -7 I_{64}$, $G = 8 I_{64}$, $L = 0$):** Huge Frobenius distance $\|Y - Z\|_F = 64$, zero residual $L$, giving $\mathcal P_2(Z) \ge 6 - \log_2 3 = 4.4150$ at $n = 1$ (and exact price $6.0$).

| Approximant to $Y = I_{64}$ ($w = 6$) | $\lVert Y - Z\rVert_F$ | $\lVert L\rVert_F/\lVert Y\rVert_F$ | $\eta = \alpha + \beta$ | Paper 02 LB ($n=1$) | Paper 02 LB ($n=1000$) | Exact $\mathcal P_2(Z)$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| SVD truncation $\chi = 63$ | $1.0$ | $0.1250$ | $0.4594$ | $-7.1309$ (vacuous) | $-4.2018$ (vacuous) | $5.9773$ |
| SVD truncation $\chi = 32$ | $5.657$ | $0.7071$ | $1.6422 \ge 1$ | $-\infty$ | $-\infty$ | $5.0000$ |
| Quantized + $2^{76}$ noise ($b=4, q=76$) | $\approx 2^{76}$ | $0.0078$ | $0.0834$ | **$3.1786$** | $4.9061$ | $6.0000$ |
| Quantized + $2^{4000}$ noise ($b=16, \varepsilon=10^{-4}$) | $\approx 2^{4000}$ | $0.0001$ | $0.0044$ | $4.3548$ | **$5.9452$ ($99.09\%$)** | $6.0000$ |
| Pure mod-$8$ ($Z = -7I_{64}$, $L = 0$) | $64.0$ | $0.0000$ | $0.0000$ | **$4.4150$** | $5.9984$ | $6.0000$ |

> [!note] Remark 8.3 — Rainbow/thermofield-double states and Eckart–Young vs. asymptotic rate rigidity
> A 1D **rainbow state** (ground state of an inhomogeneously coupled spin chain with couplings decaying exponentially away from the center) concentrates maximal volume-law entanglement $S_0 = S_1 = (N/2)\log_2 2$ across the middle cut, making it the canonical worst-case stress test for MPS compression. Example 3 clarifies why Paper 02 is *complementary* to Eckart–Young ([nla-02](../../docs/nla/02-svd.md)): Eckart–Young gives tight finite-$\chi$ trade-offs for *Archimedean* truncation where $\chi$ drops at finite $\varepsilon > 0$, whereas Paper 02's Claimed Theorem 1.1 posits an *asymptotic converse* immune to arbitrarily large $2^q$-modular perturbations whenever the relative Frobenius residual and denominator ratio $b_n/q_n$ vanish with $n$.

---

## Example 4 (Paper 03, Proposition 3.1): Four-Quadrant Bipartition Cuts — Gapped MPS, Clifford Gates, and Shears

### Physical setup: separating Archimedean Schmidt decay from $p$-adic SNF decay

Fix a bipartite cut at distance $d = 1$ and Paper 03 scale $\lambda = 1$, so Proposition 3.1 ([03-adelic-comparison-and-filtrations.md](03-adelic-comparison-and-filtrations.md), §3) fixes the Rényi index to $\alpha = \frac{1}{3}$ (interpolating smoothly between bond-dimension Hartley entropy $S_0$ and von Neumann entropy $S_1$), with the unconditional exact height budget

$$
0 \;\le\; \underbrace{S_0(\rho) - S_{1/3}(\rho)}_{\operatorname{gap}_\infty(M)} \;+\; \underbrace{\sum_p \log\frac{r}{\sum_{j=1}^r (|a_{p,j}|_p / |a_{p,1}|_p)}}_{\sum_p \operatorname{gap}_p(M)} \;\le\; h_F(M) - \frac{1}{2}\log r.
\tag{15}
$$

Every bipartite integer matrix falls into one of **four quadrants** according to whether $\operatorname{gap}_\infty$ and $\sum_p \operatorname{gap}_p$ vanish or are strictly positive—and every single quadrant corresponds to a distinct physical/TN mechanism!

1. **Quadrant $(0, 0)$ — Flat topological / Bell cut ($M_{\text{top}} = I_4$):** Uniform Schmidt spectrum $\sigma = (1,1,1,1)$ and trivial SNF $[1,1,1,1]$; zero loss at every place, saturating (15) with exact equality $0 = 0$.
2. **Quadrant $(0, >0)$ — Clifford / Walsh–Hadamard cut ($H_4 = H_2 \otimes H_2$):** Physically maximally entangled ($\sigma = (2,2,2,2)$ is completely flat, so $S_0 = S_{1/3} = S_1 = \log 4$ and $\operatorname{gap}_\infty = 0$), yet over $\mathbb Z_2$ its exact Smith normal form is $\operatorname{diag}(1, 2, 2, 4)$, creating a $2$-adic deficit $\operatorname{gap}_2(H_4) = \log\frac{4}{1 + 1/2 + 1/2 + 1/4} = \log(16/9) \approx 0.5754$. Crucially, $\operatorname{gap}_p$ is an invariant of the chosen $\mathbb Z_p$-integral lattice ($\mathrm{GL}_n(\mathbb Z_p)$) rather than of the physical state ray under arbitrary local unitaries: factoring $H_4 = (H_4/2)(2I_4)$ applies the local unitary $H_4/2$ yet changes $\operatorname{gap}_2$ from $\log(16/9)$ to $0$ (SNF $[2,2,2,2]$), so this $2$-adic deficit belongs to the integer basis realization of the gate, not to the entanglement spectrum alone.
3. **Quadrant $(>0, 0)$ — Unimodular integer shear transfer matrix ($S_m = \bigl(\begin{smallmatrix}1 & p^m\\ 0 & 1\end{smallmatrix}\bigr)$):** Because $\det S_m = 1$, $S_m \in \mathrm{GL}_2(\mathbb Z)$ has trivial SNF $[1, 1]$ at *every* prime $p$ ($\sum_p \operatorname{gap}_p = 0$ identically), while in $\mathbb C$ its singular values split exponentially ($\sigma_1 / \sigma_2 \approx p^{2m}$), driving $\operatorname{gap}_\infty \to \log 2$ (pure Archimedean ill-conditioning).
4. **Quadrant $(>0, >0)$ — Geometric Schmidt-decay MPS toy cut ($M_{\text{gap}}(p) = \operatorname{diag}(p^3, p^2, p, 1)$):** Models a gapped 1D MPS cut with geometric Schmidt decay $\sigma_j \propto p^{-j}$ (Schmidt-index decay parameter $1/\log p$, distinct from the spatial correlation length $\xi$ in general gapped chains). Increasing the integer ratio $p$ steepens the Archimedean entanglement decay ($\operatorname{gap}_\infty$ jumps from $0.2940$ at $p=2$ to $0.5444$ at $p=3$) and—specifically because the Schmidt ratios are chosen as integer powers $p^k$—produces a matching $p$-adic SNF decay ($\operatorname{gap}_p$ jumps from $0.7577$ to $0.9933$), funded by the growing projective height $h_F \approx 3\log p$.

Verified exact values from [scripts/physics_tn_examples.py](scripts/physics_tn_examples.py) ($d = \lambda = 1, \alpha = 1/3$, nats):

| Quadrant | Matrix $M$ (physical role) | SNF | $S_0$ | $S_{1/3}$ | $S_1$ | $\operatorname{gap}_\infty$ | $\sum_p \operatorname{gap}_p$ | Total gap | Tight bound $h_F - \frac{1}{2}\log r$ |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $(0, 0)$ | $I_4$ (flat topological cut) | $[1,1,1,1]$ | $1.3863$ | $1.3863$ | $1.3863$ | $0.0000$ | $0.0000$ | $0.0000$ | $0.0000$ |
| $(0, >0)$ | $H_4$ (Clifford / Walsh–Hadamard) | $[1,2,2,4]$ | $1.3863$ | $1.3863$ | $1.3863$ | $0.0000$ | $0.5754$ ($p=2$) | $0.5754$ | $0.6931$ |
| $(>0, 0)$ | $\bigl(\begin{smallmatrix}1 & 4\\ 0 & 1\end{smallmatrix}\bigr)$ (unimodular shear) | $[1,1]$ | $0.6931$ | $0.2027$ | $0.0210$ | $0.4904$ | $0.0000$ | $0.4904$ | $1.0986$ |
| $(>0, 0)$ | $\bigl(\begin{smallmatrix}1 & 27\\ 0 & 1\end{smallmatrix}\bigr)$ (steep shear) | $[1,1]$ | $0.6931$ | $0.0184$ | $0.0000$ | $0.6748$ | $0.0000$ | $0.6748$ | $2.9506$ |
| $(>0, >0)$ | $\operatorname{diag}(8,4,2,1)$ (geometric-decay MPS, $p=2$) | $[1,2,4,8]$ | $1.3863$ | $1.0923$ | $0.7241$ | $0.2940$ | $0.7577$ ($p=2$) | $1.0517$ | $1.5282$ |
| $(>0, >0)$ | $\operatorname{diag}(27,9,3,1)$ (geometric-decay MPS, $p=3$) | $[1,3,9,27]$ | $1.3863$ | $0.8419$ | $0.3909$ | $0.5444$ | $0.9933$ ($p=3$) | $1.5377$ | $2.6615$ |

Notice also how the Rényi hierarchy shows up quantitatively on the gapped MPS rows: at $p = 3$, von Neumann entropy has already dropped to $S_1 = 0.3909$, whereas Paper 03's $\alpha = 1/3$ entropy still sits at $S_{1/3} = 0.8419$ because $\alpha < 1$ weights exponentially small Schmidt tails much more heavily than $S_1$.

---

## Example 5 (Paper 03 & Notes 04–06): Ising Cat vs. Single-Magnon $W$ State and Transverse-Tilt Border-Rank Degeneration

### Physical setup: one parameter curve linking weak-field magnons to $p$-adic degeneration

On three spin-$1/2$ sites placed on a triangle $Q$, two iconic many-body states represent the two inequivalent genuine tripartite entanglement phases:
- The **ferromagnetic Ising cat state** $|\mathrm{GHZ}\rangle = |000\rangle + |111\rangle$ (ground-state superposition of $H_{\text{Ising}} = -J\sum \sigma_i^z\sigma_j^z$), with tensor rank $2$ and maximal $3$-tangle $\tau = 1$;
- The **$k = 0$ single-magnon spin-wave excitation** $|W\rangle = |100\rangle + |010\rangle + |001\rangle$ (exact $1$-magnon eigenstate of the ferromagnetic XY/Heisenberg ring $H_{\text{XY}} = -J\sum(\sigma_i^+\sigma_j^- + \sigma_i^-\sigma_j^+)$), with tensor rank $3$, border rank $2$, and $3$-tangle $\tau = 0$.

Now apply a uniform transverse tilt $|0\rangle \mapsto |0\rangle + \epsilon|1\rangle$ to the polarized vacuum $|000\rangle$, subtract the unperturbed vacuum, and divide by $\epsilon$:

$$
|\psi_\epsilon\rangle := \frac{1}{\epsilon}\Bigl((|0\rangle + \epsilon|1\rangle)^{\otimes 3} - |000\rangle\Bigr) = |W\rangle + \epsilon|\bar W\rangle + \epsilon^2|111\rangle.
\tag{16}
$$

- **Step 1 (Exact Cayley hyperdeterminant and golden-ratio 3-tangle peak).** Evaluating Cayley's hyperdeterminant ([05-order3-bounds-and-hyperdeterminant.md](05-order3-bounds-and-hyperdeterminant.md), Eq. (1)) on (16) gives $\operatorname{Det}(\psi_\epsilon) = \epsilon^2$ identically, and $\|\psi_\epsilon\|_F^2 = 3 + 3\epsilon^2 + \epsilon^4$. Hence for every $\epsilon \neq 0$, $|\psi_\epsilon\rangle$ is in the rank-$2$ $\mathrm{GHZ}$ orbit with normalized $3$-tangle
  $$
  \tau(\hat\psi_\epsilon) = \frac{4\epsilon^2}{(3 + 3\epsilon^2 + \epsilon^4)^2}.
  \tag{17}
  $$
  Differentiating $u / (3 + 3u + u^2)^2$ ($u := \epsilon^2$) yields $3 - 3u - 3u^2 = 0 \implies u^2 + u - 1 = 0$, so the $3$-tangle along this curve peaks at the **inverse golden ratio** $\epsilon^2 = \varphi^{-1} = \frac{\sqrt{5}-1}{2} \approx 0.61803$, attaining $\tau_{\max} = \varphi^{-5} \approx 0.090170$ before collapsing back to $0$ in *both* limits $\epsilon \to 0$ and $\epsilon \to \infty$!
- **Step 2 (Two opposite limits from the exact same formula).**
  1. *Weak real transverse field ($\epsilon \in \mathbb R, \epsilon \to 0$):* $|\psi_\epsilon\rangle \to |W\rangle$ smoothly in $\mathbb C$, displaying border-rank degeneration ($R = 2 \to 3$) while single-site von Neumann entropy climbs to $h_2(1/3) = 0.636514$ nats and—given Vrana's variational representation ([05-order3-bounds-and-hyperdeterminant.md](05-order3-bounds-and-hyperdeterminant.md), Eq. (27))—Vrana's Archimedean functional on the equilateral triangle hits $P^{\mathrm{Vrana}}_{\infty,1}(W) = 2\log 3 - \log 2 = 1.50408$ ($\operatorname{gap}_\infty = 0$).
  2. *Strong arithmetic tilt ($\epsilon = p^m \in \mathbb Z$):* Equation (16) becomes literally our $p$-adic counterexample $T_{p,m}$ ([04-order3-counterexamples.md](04-order3-counterexamples.md), §3)! As $m \to \infty$, in $\mathbb C$ the normalized state collapses onto the unentangled polarized vacuum $|111\rangle$ ($S_1(\rho_1) \to 0$, and conditionally under Paper 03 Theorem A.1 plus continuity of $\exp P_v$, [05-order3-bounds-and-hyperdeterminant.md](05-order3-bounds-and-hyperdeterminant.md), Prop. 5.2, $\operatorname{gap}_\infty(T_{p,m}) \to W(Q)\log 2$), whereas in $\mathbb Q_p$ ($|\epsilon|_p = p^{-m} \to 0$) the **exact same state** executes the weak-field limit to the single-magnon state $|W\rangle$ (with the conditional Paper 03 unimodular slice lower bound $P_p(T_{p,m}) \ge d_{\max}\log 2$)! Reversing coefficients yields the mirror family $S_{p,m}$ ([05-order3-bounds-and-hyperdeterminant.md](05-order3-bounds-and-hyperdeterminant.md), §2), which puts the magnon limit at $v = \infty$ and the polarized vacuum at $v = p$.

Verified exact table along $|\psi_\epsilon\rangle$ from [scripts/physics_tn_examples.py](scripts/physics_tn_examples.py):

| $\epsilon$ | $\lVert\psi_\epsilon\rVert_F^2$ | $\operatorname{Det}(\psi_\epsilon)$ | $3$-tangle $\tau(\hat\psi_\epsilon)$ | $\lambda_{\min}(\rho_1)$ | $S_1(\rho_1)$ (nats) | Physical / arithmetic regime |
| :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| $0.00$ | $3.0000$ | $0.0000$ | $0.000000$ | $0.333333$ | $0.636514$ | Exact single-magnon $\lvert W\rangle$ ($R = 3$) |
| $0.01$ | $3.0003$ | $0.0001$ | $0.000044$ | $0.333233$ | $0.636445$ | Weak-field rank-$2$ border-rank approximant to $\lvert W\rangle$ |
| $0.10$ | $3.0301$ | $0.0100$ | $0.004357$ | $0.323700$ | $0.629627$ | Perturbed magnon with small $\mathrm{GHZ}$ component |
| $\varphi^{-1/2} \approx 0.786$ | $5.2361$ | $0.6180$ | **$0.090170$** ($\varphi^{-5}$) | $0.106924$ | $0.340036$ | Peak $3$-tangle along the transverse-tilt curve |
| $2.00$ ($T_{2,1}$) | $31.0000$ | $4.0000$ | $0.016649$ | $0.006283$ | $0.038117$ | $2$-adic degeneration $T_{2,1}$ ($\equiv W \pmod 2$) |
| $8.00$ ($T_{2,3}$) | $4291.0000$ | $64.0000$ | $0.000014$ | $0.000004$ | $0.000049$ | Archimedean vacuum $\lvert 111\rangle$, $2$-adic magnon $\lvert W\rangle$ ($\equiv W \pmod 8$) |

---

## Example 6 (Papers 03 §5 & 14): Non-Commuting Pauli Measurement Flags ($Z, X$ vs. $Z, X, Y$)

### Physical setup: quantum tomography as the two-flag vs. three-flag obstruction

In [03-adelic-comparison-and-filtrations.md](03-adelic-comparison-and-filtrations.md), §5 (Remark 3.6), Paper 03 encodes filtrations (complete flags $0 \subset L \subset \mathbb C^2$, i.e. $1$-dimensional lines in $\mathbb C^2$) into positioned tensors. The exact single-qubit analogue is choosing eigenlines of **non-commuting Pauli measurements**:

$$
L_Z = \mathbb C|0\rangle, \qquad L_X = \mathbb C|+\rangle, \qquad L_Y = \mathbb C|+i\rangle,
\tag{18}
$$

with rank-$1$ projectors $P_Z = |0\rangle\langle 0| = \frac{I+Z}{2}$, $P_X = |+\rangle\langle +| = \frac{I+X}{2}$, and $P_Y = |+i\rangle\langle +i| = \frac{I+Y}{2}$.

### Part A — Two non-commuting flags ($Z$ and $X$): Bruhat adaptation always succeeds

Even though $[Z, X] \neq 0$ (no common *orthogonal* eigenbasis), the two distinct lines $L_Z, L_X$ always form a **linear** adapted basis $B = \{|0\rangle, |+\rangle\}$ (Bruhat decomposition). More generally, for two lines at Hilbert-space angle $\phi \in (0, \pi/2]$, the unit-column frame matrix $g_\phi = \bigl(\begin{smallmatrix}1 & \cos\phi\\ 0 & \sin\phi\end{smallmatrix}\bigr)$ has singular values $\sqrt{1 \pm \cos\phi}$ and condition number $\kappa(g_\phi) = \cot(\phi/2)$.

- **Step 1 (Exact Bruhat diagonalization of the 2-flag projector tensor).** Encode the two flags into the $2\times 2\times 2$ operator-slice tensor $T_{ZX} := |0\rangle\otimes P_Z + |1\rangle\otimes P_X$. Using $g_{\pi/4}^{-1} = \bigl(\begin{smallmatrix}1 & -1\\ 0 & \sqrt{2}\end{smallmatrix}\bigr)$ (with $\|g_{\pi/4}^{-1}\|_\infty^2 = 2 + \sqrt{2} \approx 3.414$), verified directly in `physics_tn_examples.py`:
  $$
  \bigl(I_2 \otimes g_{\pi/4}^{-1} \otimes (g_{\pi/4}^{-1})^\dagger\bigr)\,T_{ZX} = |0\rangle\otimes |0\rangle\langle 0| + |1\rangle\otimes |1\rangle\langle 1| = \mathrm{GHZ}_2.
  \tag{19}
  $$
  Thus any two distinct flags collapse cleanly to $\mathrm{GHZ}_2$ at a finite transport cost $\|g_\phi^{-1}\|_\infty^2 = (1 - \cos\phi)^{-1}$ that diverges only when the two axes collide ($\phi \to 0^+$).
- **Step 2 (Archimedean angle collision vs. $p$-adic integer flag collision).** Under Proposition 3.1 ($d = \lambda = 1, \alpha = 1/3$):

| 2-flag comparison matrix | Hilbert overlap $\cos\phi$ | Condition number $\kappa$ | SNF | $\operatorname{gap}_\infty$ (nats) | $\operatorname{gap}_5$ (nats) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| $g_{\pi/2} = I_2$ (orthogonal axes) | $0.00000$ | $1.0000$ | — | $0.00000$ | — |
| $g_{\pi/4}$ ($Z, X$ Pauli axes) | $0.70711$ | $2.4142$ | — | $0.10946$ | — |
| $g_{\pi/8}$ (narrowing axes) | $0.92388$ | $5.0273$ | — | $0.27270$ | — |
| $g_{\pi/32}$ (near-collinear axes) | $0.99518$ | $20.3555$ | — | $0.50555$ | — |
| $G_1 = \bigl(\begin{smallmatrix}1 & 1\\ 0 & 5\end{smallmatrix}\bigr)$ ($5$-adic collision, $m=1$) | $0.19612$ | $5.2080$ | $[1, 5]$ | $0.28030$ | $0.51083$ |
| $G_3 = \bigl(\begin{smallmatrix}1 & 1\\ 0 & 125\end{smallmatrix}\bigr)$ ($5$-adic collision, $m=3$) | $0.00800$ | $125.0080$ | $[1, 125]$ | $0.63435$ | $0.68518$ |

Notice the crisp subtlety in the bottom two rows: the two columns $(1,0)^\top$ and $(1, 5^m)^\top$ of $G_m$ are **nearly orthogonal** in $\mathbb R^2$ ($\cos\phi \approx 5^{-m} \to 0$), yet clearing integer denominators creates a huge column-norm imbalance ($1$ vs. $5^m$), so the *unnormalized* integer matrix $G_m$ suffers *both* $\operatorname{gap}_5 \to \log 2$ (genuine $5$-adic collision $(1, 5^m) \equiv (1, 0) \pmod{5^m}$) and $\operatorname{gap}_\infty \to \log 2$ (from Archimedean norm imbalance), whereas unit-normalizing the two lines leaves $\operatorname{gap}_\infty \to 0$.

### Part B — Three non-commuting flags ($Z, X, Y$): genuine rank-$3$ obstruction

Now add the third Pauli eigenline $L_Y = \mathbb C|+i\rangle$ to form the $3\times 2\times 2$ **Pauli-triad flag tensor**:

$$
T_{ZXY} := |0\rangle\otimes P_Z + |1\rangle\otimes P_X + |2\rangle\otimes P_Y \;\in\; \mathbb C^3 \otimes \mathbb C^2 \otimes \mathbb C^2.
\tag{20}
$$

- **Step 1 (No common adapted basis $\implies$ irreducible rank-$3$ tensor).** Because $P_Z, P_X, P_Y$ are linearly independent inside $\mathbb C^{2\times 2}$, the mode-$1$ flattening $(T_{ZXY})_{(1)} \in \mathbb C^{3\times 4}$ has rank $3$, forcing $R(T_{ZXY}) \ge 3$; conversely, each slice $P_a = v_a v_a^\dagger$ has matrix rank $1$, so (20) itself is a $3$-term rank-$1$ decomposition ($R(T_{ZXY}) \le 3$), fixing exact tensor rank $R(T_{ZXY}) = 3 > 2$. Unlike $T_{ZX}$, no local invertible change of frame can reduce $T_{ZXY}$ to $\mathrm{GHZ}_2$—mirroring directly that three distinct lines on $\mathbb P^1(\mathbb C)$ (such as Betti, de Rham, and Hodge lines in Paper 03) cannot be simultaneously aligned with the two coordinate axes of $\mathbb C^2$.
- **Step 2 (Exact tomography spectra and $\mathfrak{sl}_2$ orbit).** Computing the mode-$1$, mode-$2$, and mode-$3$ Gram matrices (verified in `physics_tn_examples.py`):
  - Mode-$1$ ($3\times 4$): Gram matrix $G_{ab} = \operatorname{Tr}(P_a P_b)$ has diagonal $1$ and off-diagonal $1/2$, with eigenvalues $(2, 1/2, 1/2)$, giving normalized spectrum $\bigl(\frac{2}{3}, \frac{1}{6}, \frac{1}{6}\bigr)$ and $S_1(\rho_1) = 0.86756$ nats.
  - Mode-$2, 3$ ($2\times 6$): $\sum_a P_a = \frac{3I + X + Y + Z}{2}$ has eigenvalues $\frac{3 \pm \sqrt{3}}{2}$, giving spectrum $\bigl(\frac{3+\sqrt{3}}{6}, \frac{3-\sqrt{3}}{6}\bigr) \approx (0.78868, 0.21132)$ and $S_1(\rho_{2,3}) = 0.51571$ nats.
  - Orthogonal complement: inside $\mathbb C^{2\times 2}$, the unique line orthogonal to $\operatorname{span}(P_Z, P_X, P_Y)$ is spanned by $M_\perp = I - X - Y - Z$ ($\det M_\perp = -2 \neq 0$). Left-multiplying by $M_\perp$ itself (a $\mathrm{GL}_2(\mathbb C)$ action on mode $2$ satisfying $\operatorname{Tr}(M_\perp P_a) = 0$ for all $a \in \{Z, X, Y\}$) maps $\operatorname{span}(P_Z, P_X, P_Y)$ onto the $3$-dimensional space of **traceless** $2\times 2$ matrices $\mathfrak{sl}_2(\mathbb C)$—identifying $T_{ZXY}$ up to $\mathrm{GL}_3 \times \mathrm{GL}_2 \times \mathrm{GL}_2$ with the irreducible $\mathfrak{sl}_2$ representation tensor $|0\rangle\otimes E_{01} + |1\rangle\otimes E_{10} + |2\rangle\otimes (E_{00} - E_{11})$.

> [!note] Remark 8.4 — Single-magnon $W$ spin waves, border-rank excitations, and Pauli tomography frames
> Examples 5 and 6 bring two seemingly esoteric algebraic phenomena of ATG directly into laboratory quantum physics:
> - **Border rank as weak-field perturbation theory (Ex. 5):** A $k = 0$ single-magnon spin wave $|W\rangle$ cannot be written as a sum of two product states ($R = 3$), yet is reached arbitrarily closely by subtracting the polarized vacuum from a weak-tilt product state ($|\psi_\epsilon\rangle$, $R = 2$). Setting $\epsilon = p^m$ turns that exact physical perturbation into a $p$-adic degeneration ($T_{p,m}$).
> - **Three-flag non-diagonalizability as 6-state Pauli tomography (Ex. 6):** Any *pair* of non-commuting Pauli axes ($Z, X$) still admits a skewed Bruhat basis reducing $T_{ZX} \to \mathrm{GHZ}_2$; adding the *third* axis ($Y$) completes an informationally complete qubit tomography triad ($P_Z, P_X, P_Y$) and crosses the exact threshold into an irreducible rank-$3$ ($\mathfrak{sl}_2$) tensor—the concrete qubit twin of Paper 03's three-filtration Hodge comparison obstruction.
