# Substantive Readiness & Prose Audit (SR)

**Audit Scope:** Full 11-chapter manuscript (`docs/01-qr-householder.md` through `docs/11-synthesis.md`), evaluated strictly by the words on the page against `README.md`, `PROJECT.md` (§1.1–1.2, §4 Chapter Briefs, §5.1, §5.7), and the graduate monograph benchmark of Trefethen–Bau and Higham. All existing status metadata (`status: final` / `review`) has been ignored.

---

## Part A: Executive Readiness Verdict (全局完成度总评)

### Overall Manuscript Verdict: **NOT READY TO FREEZE / SHIP**

Judged as a standalone graduate-level numerical linear algebra monograph, the 11-chapter manuscript has **not yet achieved uniform substantive or stylistic completeness**. While **Chapter 2 (`docs/02-svd.md`)** and **Chapter 6 (`docs/06-time-step-systems.md`)** reach genuine monograph quality (`READY WITH LIGHT POLISH`), the remaining nine chapters exhibit severe structural imbalance, missing derivations and numerical demonstrations mandated by `PROJECT.md` §4, lingering draft meta-references, and several mathematical or algorithmic errors in core display equations that would confuse or mislead a capable graduate reader.

#### Macro-Level Structural & Pacing Diagnosis (Cross-Chapter Balance)

| Ch | File | Lines | Numbered Eqs | `[!important]` Boxes | `Checks` Section? | Independent Rating |
|---:|---|---:|---:|---:|---|---|
| 01 | `docs/01-qr-householder.md` | 600 | 31 | 0 | No | `PATCHY / NEEDS REWRITE` |
| 02 | `docs/02-svd.md` | 489 | 11 | 3 | Yes | `READY WITH LIGHT POLISH` |
| 03 | `docs/03-hermitian.md` | 434 | 16 | 4 | Yes | `PATCHY / NEEDS REWRITE` |
| 04 | `docs/04-conditioning.md` | 318 | 9 | 0 | Yes | `THIN / NEEDS EXPANSION` |
| 05 | `docs/05-krylov.md` | 462 | 7 | 0 | Yes | `PATCHY / NEEDS REWRITE` |
| 06 | `docs/06-time-step-systems.md` | **872** | **18** | 0 | Yes | `READY WITH LIGHT POLISH` |
| 07 | `docs/07-mps-projected.md` | 319 | 8 | 0 | Yes | `PATCHY / NEEDS REWRITE` |
| 08 | `docs/08-dmrg-linsolve.md` | 267 | 4 | 0 | Yes | `PATCHY / NEEDS REWRITE` |
| 09 | `docs/09-eigensolvers.md` | 259 | 5 | 0 | Yes | `PATCHY / NEEDS REWRITE` |
| 10 | `docs/10-krylov-exponentiation.md` | 291 | 5 | 0 | Yes | `PATCHY / NEEDS REWRITE` |
| 11 | `docs/11-synthesis.md` | **179** | **0** | 0 | No | `THIN / NEEDS EXPANSION` |

Three global imbalances define the manuscript's current state:

1. **Extreme Front-Loading in Part II (Chapter 6 vs. Chapters 7–11):**
   Chapter 6 (`docs/06-time-step-systems.md`) has been expanded into a rich, 872-line treatise with 18 display equations—nearly matching the combined length and exceeding the combined equation count of **Chapters 8, 9, 10, and 11 put together** ($267 + 259 + 291 + 179 = 996$ lines, 14 equations total). Chapter 6's expansion is genuinely authoritative: its Runge–Kutta Butcher dictionary $(A=\frac12 SV^{-1},\,b^{\mathsf T}=e_1^{\mathsf T}V^{-1})$, diagonal Padé stability analysis $R_s(z)=P_s(-z)/P_s(z)$ with stiff-mode law $|R_s(z)|\approx 1-2s(s+1)/z$, dominance-based safe-shift window $E_0\le s < E_0+2/\Delta\tau$, and $B^{1/2}$ quadrature-weight coercivity transformation set a high bar. By contrast, **Chapters 7–11 read like compressed lab reports** (259–319 lines in Chs. 7–10; 179 lines and 0 equations in Ch. 11) that summarise benchmark tables while skipping tensor-network environment equations, omitting contracted experiments (such as CG vs. GMRES in Ch. 8 or the 6-site three-path synthesis benchmark in Ch. 11), and introducing errors in their condensed formulas.
2. **Four Compositional Strata with Visible Patch Seams:**
   - *Stratum 1 (Ch. 1):* Pre-Revision-2 seed note. Double spaces after periods, no `Checks` or `Summary`, frames the review as if only the trapezoid system with fixed $s=E_0$ exists, and claims the shifted system is "never singular however large $\Delta\tau$ is."
   - *Stratum 2 (Chs. 2–3):* Unified Obsidian callout template (`> [!note] Where this chapter sits`, `> [!important]` theorem boxes, unnumbered H1).
   - *Stratum 3 (Ch. 6):* Deeply expanded analytical prose with a numbered `# 6. Title` H1, italicised deck above H1, and explicit revision patch seams in §8 (*"Section 9, added with this revision, checks the four statements that the review of this chapter put in question"*).
   - *Stratum 4 (Chs. 4–5 and 7–11):* Condensed chapters (179–462 lines) with zero `> [!important]` boxes, missing `series:` frontmatter (Chs. 5–11), and recurring fourth-wall references to `PROJECT.md` and planning reviews (*"made in the chapter briefs"* in Ch. 5 line 100; *"the chapter brief treats"* in Ch. 6 line 544; *"the question raised in the review notes"* in Ch. 7 line 194; *"The review plan originally reserved"* in Ch. 9 line 176).
3. **A Systemic Physics Mischaracterisation Across Chapters 4, 8, and 9 ("The Gapped Chain"):**
   The spin-$1/2$ isotropic antiferromagnetic Heisenberg chain tested throughout the review is **gapless** (critical, $c=1$), as Chapter 6 (§2 line 422) and Chapter 9 (§3 line 111) correctly state. Yet Chapter 4 (§1 line 83), Chapter 8 (§5 line 160), and Chapter 9 itself (§6 line 203, 92 lines after saying the chain is gapless!) falsely describe the test system as **"a gapped chain"** to explain why $\Delta E\propto N$ or why bond dimension $\chi$ converges rapidly at $N\le 20$.

---

### Separation of Issues: Substantive Gaps vs. Diminishing-Returns Polish

#### 1. Substantive Gaps & Technical Errors (MUST Fix / Expand Before Freezing)

- **[Ch 1] Missing Orthogonal Projector $P_j = I - Q_{j-1}Q_{j-1}^*$, Arnoldi Bridge, and QR Least Squares (`docs/01-qr-householder.md` §2, §4, §5):**
  1. §2 never defines $P_j = I - Q_{j-1}Q_{j-1}^*$, never contrasts CGS vs. MGS in projector form, and never mentions Arnoldi (failing Exit Criterion 3).
  2. §4 omits linear least squares via reduced QR and the $\kappa_2(A)^2$ normal-equations stability comparison.
  3. Intro and §5 treat the trapezoid system with fixed $s=E_0$ as the sole system in the project, claim it is "never singular however large $\Delta\tau$ is" (contradicting Chapter 6's safe-shift threshold $s < E_0 + 2/\Delta\tau$), and omit file/line citations for `factorize` and `orthogonalize!`.
- **[Ch 3] Missing General Subspace Interlacing, Isometric Conditioning Proof, Power/Inverse Iteration, and 4-Site Heisenberg Demonstration (`docs/03-hermitian.md` §3–§5):**
  1. §3 states only single-row/column Cauchy interlacing ($\mu_1,\dots,\mu_{n-1}$), omitting general $k$-dimensional Rayleigh–Ritz subspace interlacing $\lambda_i \le \theta_i \le \lambda_{i+n-k}$.
  2. Never proves $\kappa_2(V^*AV) \le \kappa_2(A)$ for HPD $A$ and isometric $V^*V=I_k$, nor derives the generalized pencil $(V^*AV, V^*V)$ when canonical form is broken (Exit Criterion 2).
  3. Omits power iteration, inverse iteration, shift-and-invert, symmetry sectors, the shift $s=E_0$, and the required 4-site Heisenberg chain demonstration.
- **[Ch 4] Severely Under-Developed Conditioning Chapter (`docs/04-conditioning.md`, 318 lines, 0 code citations):**
  1. Omits induced matrix norms and unitary invariance of $\|\cdot\|_2$ (§1).
  2. Omits MGS-GMRES backward stability (Paige–Rozložník–Strakoš) and recursive vs. true GMRES residual drift (§4).
  3. Completely omits tolerance semantics (`KrylovKit` absolute `tol` / `gmres_tol=1e-12` vs. `ITensorMPS` relative weight `cutoff=1e-10`).
  4. Completely omits $\varepsilon$-pseudospectra $\Lambda_\varepsilon(A)$ and the non-Hermitian stage system.
  5. Omits the required normal-equations vs. Galerkin GMRES comparison ($A$ vs. $A^*A$) on the stage system and the $2\times 2$ tunable-gap worked example.
  6. Falsely claims on line 83 that $\Delta E\propto N$ is a property of "a gapped chain."
- **[Ch 5] Conceptual Error on Chapter 8 Positivity & Missing Core Krylov Equations (`docs/05-krylov.md` §1–§4, §6, §8):**
  1. §6 (lines 351–359) falsely claims that Chapter 8's two-site local problem is "Hermitian but *not* positive definite in the relevant sense (the effective Hamiltonian has both signs, and the DMRG solve targets the lowest eigenvector, not an inverse)," confusing Chapter 8 (`linsolve` on $a_0\hat I+a_1\hat H$, which *is* HPD for $s<E_0+1/c$ and admits CG) with Chapter 9 (`dmrg`/`eigsolve` on $\hat H$) and contradicting §10 (lines 453–456) and Table 2.4.
  2. Omits the explicit Lanczos three-term recurrence $\beta_j v_{j+1} = Av_j - \alpha_j v_j - \beta_{j-1}v_{j-1}$ and tridiagonal $T_k$, the GMRES residual polynomial $r_k = p_k(A)r_0$ ($p_k(0)=1$), the formal field-of-values and $\varepsilon$-pseudospectral bounds, Gauss–Christoffel quadrature for $f(A)b$, the $[1/1]$ vs. $[p/p]$ Padé rational frame, and the hand-checkable $3\times 3$ worked example.
- **[Ch 6] Missing RHS Formation/Truncation Analysis & Heun Contrast, plus Legendre Polynomial Typo (`docs/06-time-step-systems.md` §1.1, §2, §7):**
  1. §7 never explains how `trapezoid_rhs` (`src/trapezoid.jl:59-120`) forms $|b\rangle = [1-c(\hat H-s)]|\psi\rangle$ via an MPO–MPS product, state sum (doubling/increasing bond dimension before truncation), and pre-solve SVD truncation controlled by `maxdim`/`cutoff`, nor contrasts this with the exact stage RHS $\mathbf 1\otimes|\psi\rangle$ and post-solve endpoint reconstruction $|\psi'\rangle = |\psi\rangle - h(\hat H-s)|c_0\rangle$ (needed for Exit Criterion 4).
  2. Omits the explicit Heun (RK2) contrast showing conditional stability $|R_{\mathrm{Heun}}(z)|\le 1$ vs. unconditional $A$-stability.
  3. Line 168 writes $P_s(2x+1)$ instead of $P_s(x)$ on $x\in[-1,1]$ (or $P_s(2\theta-1)$ on $\theta\in[0,1]$).
- **[Ch 7] Wrong Local Linear System Equation Eq. (6), Missing Environment Contractions & Cost Model, and Missing Stage-Site Star Topology (`docs/07-mps-projected.md` §1–§4):**
  1. **Critical equation error in §3 Eq. (6) and lines 131–133:** Writes the local projected linear problem as $H_{\mathrm{eff}}\,\theta_{\mathrm{new}} = P^{\mathsf T}\hat H|\psi\rangle$ (which, since $|\psi\rangle = P\theta_{\mathrm{old}}$, would trivially solve to $\theta_{\mathrm{new}} = \theta_{\mathrm{old}}$!) and claims computing the RHS requires one MPO–MPS application per sweep position. The actual local problem is $A_{\mathrm{loc}}\,\theta_{\mathrm{new}} = b_{\mathrm{loc}}$ where $A_{\mathrm{loc}} = P^*\hat A P$ (`ProjMPO`) and $b_{\mathrm{loc}} = P^*|b\rangle$ (`ProjMPS`, which contracts $|b\rangle$ with the left/right basis environments of $|x\rangle$ and involves no MPO application!).
  2. Never writes the left/right environment tensors $(L, R)$, the matrix-free local matvec contraction $A_{\mathrm{loc}}\theta$, or the required two-site environment update cost $O(\chi^3 d w + \chi^2 d^2 w^2)$.
  3. Completely omits the stage-site star topology (stage index of dimension $p$ coupled to every physical site, $p$-fold bond-rank growth, and misalignment of uniform relative `cutoff` with the endpoint coefficient $c_0$).
- **[Ch 8] Missing CG vs. GMRES Experiment, Missing Silent Non-Convergence (`krylovdim=2`) Residual Stall, and Missing Direct Residual $\|b-\hat Ax\|_2$ (`docs/08-dmrg-linsolve.md` §4–§6):**
  1. Completely omits the CG (`ishermitian=true, isposdef=true`) vs. GMRES comparison on the HPD trapezoid sweep required by `PROJECT.md` (and relied upon by Chapter 11 §5's recommendation table).
  2. §6 tests only `krylovdim = 5, 10, 30` (where the error is flat at $1.44144\times 10^{-4}$), omitting the `krylovdim = 2` silent non-convergence demonstration and never reporting the global residual $\|b-\hat Ax\|_2$ or `maxtruncerr`.
  3. Falsely attributes exponential $\chi$-convergence on the 12-site Heisenberg chain to "a gapped chain" (line 160).
- **[Ch 9] Equation (1) Missing $-E\psi$, Self-Contradiction on "Gapped" vs. "Gapless" Chain, and Unverified Second-Tier Table (`docs/09-eigensolvers.md` §1, §3, §6):**
  1. §1 Eq. (1) writes the Rayleigh-quotient stationarity condition as $\langle \hat H\psi\,|\,P_i\,\delta\theta\rangle = 0$ instead of $\langle (\hat H - E\hat I)\psi\,|\,P_i\,\delta\theta\rangle = 0$ (since $P_i\theta = \psi$ lies in the tangent space, $\langle\hat H\psi|\psi\rangle = E\|\psi\|^2 \ne 0$).
  2. §6 (line 203) explains the modest bond dimension at $N=20$ by saying *"the ground state of a gapped chain is compressible,"* directly contradicting §3 (line 111: *"Both chains are gapless in the thermodynamic limit"*).
  3. §6's second-tier table ($N=16, 20$) reports only raw DMRG energies without the required matrix-free sparse Lanczos reference in the $S^z=0$ sector, without energy errors, and without gap or $\kappa_2 = 1+c\Delta E$ statistics.
- **[Ch 10] Conflation of 1-Site and 2-Site TDVP in §2/Algorithm 10.1, Missing Reverse-Step Truncation Amplification Analysis, and Missing `normcutoff` Explanation (`docs/10-krylov-exponentiation.md` §2–§3, §5):**
  1. §2 and Algorithm 10.1 conflate 1-site and 2-site TDVP: Algorithm 10.1 describes a two-site forward evolution + truncated SVD + backward bond evolution and claims this is what makes "the one-site scheme" consistent, obscuring the fundamental distinction that 1-site TDVP evolves single sites with QR (no SVD truncation, fixed bond dimension $\chi$) + backward 0-site bond evolution, whereas 2-site TDVP evolves two-site blocks with truncated SVD (adaptive $\chi$) + backward 1-site evolution.
  2. Never explains *why* `one-site, no reverse` diverges as $e^{+(N-1)\Delta\tau|E_0|}$ (double-counting the $N-1$ overlapping bond evolutions so the sweep integrates $N\Delta\tau$ instead of $\Delta\tau$), nor analyses how the backward operator $e^{+\Delta\tau H_{\mathrm{eff}}}$ amplifies high-energy SVD truncation errors committed in the forward step (`PROJECT.md` Exit Criterion 2).
  3. Lists `normcutoff = 1e-7` in §5 without explaining what it discards (early invariant-subspace termination when the new Lanczos vector norm falls below `normcutoff`).
- **[Ch 11] Skeletal Synthesis Chapter Missing Cost Models, Unified 6-Site Three-Path Benchmark, and Decision Table (`docs/11-synthesis.md`, 179 lines, 0 equations):**
  1. Completely omits the worked 6-site Heisenberg benchmark across all three paths (trapezoid, Gauss–Legendre stage, and TDVP/exponentiation) comparing state error, energy error, direct residual, matvecs, and wall time, and has no `## Checks` section.
  2. Contains zero cost models or flop/matvec formulas, making Exit Criterion 2 (*"justify the choice with an error and cost estimate taken from the tables"*) impossible to satisfy from the text.
  3. §4's error-budget table omits pre-solve RHS truncation error and time-discretisation / stiff-mode $R_s(z)$ error, and does not compare $\Delta\tau=0.1$ against $\Delta\tau=1$.

#### 2. Diminishing-Returns Polish (Optional / Non-Blocking Stylistic Tweaks)
- **[Ch 2] Markdown Table Pipe Escaping & Brief Pre-Box Derivations (`docs/02-svd.md` §3, §4, §5):** Escape vertical bars `\lvert\tilde\sigma_i-\sigma_i\rvert` in the broken 5-column table on lines 262–268; replace the 3-line Frobenius Eckart–Young sentence (lines 187–190) with the Weyl singular-value inequality step; add 3-line derivations before the $A^+b$, Weyl, and Wedin callouts.
- **[Global] Callout, Header, and Frontmatter Harmonisation (Chs. 1, 4–11):** Standardise `series: "Numerical linear algebra review"` in YAML frontmatter (missing in Chs. 5–11), unify H1 and `> [!note] Where this chapter sits` opening callouts across all 11 chapters, box key theorems in `> [!important]` callouts in Chs. 1 and 4–11, and remove the four fourth-wall references to "the chapter briefs" / "the review notes" / "added with this revision".

---

## Part B: Chapter-by-Chapter Readiness Scorecard (逐章独立定级表)

| Chapter | Independent Rating | Exit Criteria Check | Core Assessment |
|---|---|---|---|
| **01. QR and Householder** (`docs/01-qr-householder.md`) | `PATCHY / NEEDS REWRITE` | **Partial (2/3 Pass, 1 Fail)** | Textbook-grade Householder derivation and $3\times 3$ example, but fails Exit Criterion 3 ($P_j=I-Q_{j-1}Q_{j-1}^*$ and Arnoldi bridge absent), omits QR least squares and $\kappa^2$ normal equations, retains pre-Revision-2 single-operator framing, and lacks `Checks`, `Summary`, and package line citations. |
| **02. Singular value decomposition** (`docs/02-svd.md`) | `READY WITH LIGHT POLISH` | **Pass (3/3 Pass)** | Complete, authoritative exposition connecting SVD theory, TT-SVD $\sqrt{N-1}$ sequential quasi-optimality, `gesdd` vs. `"recursive"` $\kappa^2$ loss, and `cutoff` weight vs. $\sqrt{\texttt{cutoff}}$ amplitude error. Needs only a table-pipe fix in §5 and short proof polish in §3–§5. |
| **03. Hermitian eigenproblems** (`docs/03-hermitian.md`) | `PATCHY / NEEDS REWRITE` | **Partial (2/3 Pass, 1 Partial)** | Crisp dense theory, but states only co-dimension-1 Cauchy interlacing rather than $k$-dimensional subspace interlacing ($\lambda_i\le\theta_i\le\lambda_{i+n-k}$), never proves why isometric $V^*V=I_k$ keeps $\kappa(A_{\mathrm{loc}})\le\kappa(A)$, and omits power/inverse/shift-and-invert iteration, $s=E_0$, and the 4-site Heisenberg demonstration. |
| **04. Conditioning & accuracy** (`docs/04-conditioning.md`) | `THIN / NEEDS EXPANSION` | **Partial (2/3 Pass, 1 Partial)** | Severely compressed (318 lines, 0 code citations). Omits induced norms, MGS-GMRES backward stability, `tol` vs. `cutoff` semantics, pseudospectra, stage-system GMRES($A$) vs. GMRES($A^*A$), and the $2\times 2$ tunable-gap example, and mislabels the spin-$1/2$ Heisenberg chain as "a gapped chain." |
| **05. Krylov subspaces & $f(A)b$** (`docs/05-krylov.md`) | `PATCHY / NEEDS REWRITE` | **Partial (2.5/4 Pass)** | Good unifying structure and algorithm listings, but §6 falsely claims Chapter 8's local problem targets an eigenvector and is not HPD (contradicting §10 and Table 2.4), §1 leaks *"made in the chapter briefs"*, and the text omits the Lanczos 3-term recurrence, GMRES residual polynomial, pseudospectral bound, Padé frame, and $3\times 3$ hand example. |
| **06. Time-step systems** (`docs/06-time-step-systems.md`) | `READY WITH LIGHT POLISH` | **Partial (3/4 Pass, 1 Partial)** | Deepest and best-reasoned chapter in the book (872 lines). Masterful treatment of the RK Butcher dictionary, diagonal Padé $R_s(z)$, safe-shift dominance window, and $B^{1/2}$ stage coercivity. Needs only a paragraph in §7 on RHS formation/truncation (`trapezoid_rhs` vs. stage RHS/reconstruction) for Exit Criterion 4, a brief Heun contrast, a typo fix on line 168 ($P_s(2x+1)\to P_s(x)$), and removal of two meta-references. |
| **07. MPS/MPO projected problems** (`docs/07-mps-projected.md`) | `PATCHY / NEEDS REWRITE` | **Partial (2/3 Pass, 1 Fail)** | Strong measurement of canonical vs. non-canonical conditioning ($85\times$ inflation), but §3 Eq. (6) writes the wrong local equation ($H_{\mathrm{eff}}\theta_{\mathrm{new}} = P^{\mathsf T}\hat H|\psi\rangle$ instead of $P^*\hat AP\theta_{\mathrm{new}} = P^*|b\rangle$), omits $(L,R)$ environment contractions and the $O(\chi^3dw+\chi^2d^2w^2)$ cost model, and completely omits the stage-site star topology. |
| **08. Two-site DMRG `linsolve`** (`docs/08-dmrg-linsolve.md`) | `PATCHY / NEEDS REWRITE` | **Partial (2/3 Pass, 1 Partial)** | Clear call-chain audit and $(\texttt{tol},\texttt{cutoff},\texttt{maxdim})$ tables, but omits the contracted CG vs. GMRES experiment on the HPD trapezoid system, omits the `krylovdim=2` silent non-convergence residual-stall demonstration, never measures the direct residual $\|b-\hat Ax\|_2$ or `maxtruncerr`, and repeats the "gapped chain" error. |
| **09. Eigensolvers** (`docs/09-eigensolvers.md`) | `PATCHY / NEEDS REWRITE` | **Partial (3/4 Pass, 1 Partial)** | Good demonstration of 3-vector local Lanczos sufficiency, gap-controlled convergence, variance cancellation floor, and Davidson absence, but Eq. (1) omits $-E\psi$, §6 contradicts §3 by calling the Heisenberg chain "a gapped chain," and the $N=16,20$ second-tier table lacks a sparse $S^z=0$ Lanczos reference, energy errors, and $\kappa_2$ values. |
| **10. Krylov exponentiation & TDVP** (`docs/10-krylov-exponentiation.md`) | `PATCHY / NEEDS REWRITE` | **Partial (2/3 Pass, 1 Partial)** | Compelling numerical tables on untruncated exactness, reverse-step divergence, and environment split, but §2/Algorithm 10.1 conflate 1-site TDVP (QR, fixed $\chi$) with 2-site TDVP (truncated SVD, adaptive $\chi$), omit the analysis of how $e^{+\Delta\tau H_{\mathrm{eff}}}$ amplifies forward truncation error, and never explain `normcutoff`. |
| **11. Synthesis** (`docs/11-synthesis.md`) | `THIN / NEEDS EXPANSION` | **Partial (1.5/3 Pass)** | Crisp failure-mode matrix and tolerance/error hierarchy tables, but at 179 lines with 0 equations and no `Checks` section it omits all cost models, omits the unified 6-site Heisenberg benchmark across trapezoid/stage/TDVP paths, and omits RHS truncation and time-discretisation errors from the error budget. |

---

### Detailed Per-Chapter Evaluations (Chapters 01–11)

#### Chapter 01 — `docs/01-qr-householder.md` (600 lines)
- **Rating:** `PATCHY / NEEDS REWRITE`
- **Pacing & Depth:** Sections 1 and 3 (QR definition, Householder reflectors, sign choice to prevent cancellation, implicit application of $Q$ and $Q^*$, $4n^3/3$ flop count, and the rational $3\times 3$ worked example) are written at genuine textbook depth. However, §2 (Gram–Schmidt) is only 50 lines and never writes the orthogonal projector $P_j = I - Q_{j-1}Q_{j-1}^*$ or the MGS rank-one product form, missing the planned conceptual bridge to Arnoldi. Section 4 discusses square linear systems $Ax=b$ and Theorem 16.1–16.2 backward stability, but completely omits overdetermined least squares and why QR avoids the $\kappa_2(A)^2$ conditioning squaring of the normal equations $A^*Ax=A^*b$. Section 5 is an unrevised seed-note bridge that lacks package line citations and ignores the two-operator spine of Table 2.4.
- **Language & Flow:** The English in §1–§4 is idiomatic and clear, modelled closely on Trefethen–Bau. However, visible patch seams set Chapter 1 apart from the rest of the book: double spaces after periods throughout, no `> [!important]` theorem callouts, abrupt citation of "the book's $50\times 50$ experiment" in Eq. (28) without explaining the matrix construction, and a legacy `## References and figure credits` + `Hub: [[000_Index_MOC.md]]` footer in place of `## Checks` and `## Summary`.
- **Exit Criteria Check:** **Partial (2 / 3)**
  1. *Explain why QR is backward stable without pivoting:* **Pass** (§3.3 and §4).
  2. *Explain why Gram–Schmidt is not a substitute in floating point:* **Pass** (§2).
  3. *Explain how the projector $P_j$ reappears in Arnoldi:* **Fail** (Neither $P_j = I - Q_{j-1}Q_{j-1}^*$ nor the word "Arnoldi" appears anywhere in Chapter 1).

#### Chapter 02 — `docs/02-svd.md` (489 lines)
- **Rating:** `READY WITH LIGHT POLISH`
- **Pacing & Depth:** The strongest chapter in Part I. It balances foundational theory (compact vs. full SVD, four fundamental subspaces, rank-deficient $3\times 3$ worked example with exact radical expressions, Eckart–Young with its three MPS scope clauses, Weyl and Wedin perturbation bounds, LAPACK `gesdd`/`gesvd` vs. `"recursive"` $A^*A$ eigendecomposition) with concrete, code-anchored tensor-network analysis (`truncate_spectrum.jl:29-106`, `abstractmps.jl:1697-1723`, `sweep_update.jl:330-390`, and a 60-sample TT-SVD vs. ALS product-state experiment). Only two brief derivations feel slightly compressed: §3 states the minimum-norm least-squares property of $A^+b$ as a bare bullet without the 4-line orthogonal decomposition proof, and §4's 3-line proof of the Frobenius Eckart–Young bound (lines 187–190) waves its hands at $\sum_j \|(A-B)v_j\|^2$ instead of invoking Weyl's singular-value inequality.
- **Language & Flow:** Crisp, authoritative, and idiomatic academic prose. One markdown table in §5 (lines 262–268) is visually broken because unescaped vertical bars in `|\tilde\sigma_i-\sigma_i|` were parsed as column delimiters.
- **Exit Criteria Check:** **Pass (3 / 3)**
  1. *State Eckart–Young with its hypotheses:* **Pass** (§4, Eq. 6 and scope clauses).
  2. *Explain why sequential truncation is not optimal:* **Pass** (§4 Eq. 7 and §7).
  3. *Convert a `cutoff` value into an amplitude error:* **Pass** (§7 Eq. 11 and Figure 2).

#### Chapter 03 — `docs/03-hermitian.md` (434 lines)
- **Rating:** `PATCHY / NEEDS REWRITE`
- **Pacing & Depth:** Sections 1–4 and 6 provide a clean account of the spectral theorem, Courant–Fischer min–max, single-row Cauchy interlacing, Rayleigh–Ritz residual bounds, Céa's lemma, and the non-Hermitian Schur/Jordan/Bauer–Fike contrast. However, the chapter omits four substantive requirements from its brief: (1) general $k$-dimensional Rayleigh–Ritz subspace interlacing $\lambda_i \le \theta_i \le \lambda_{i+n-k}$; (2) the derivation of why $\kappa_2(V^*AV)\le\kappa_2(A)$ holds for HPD $A$ when $V^*V=I_k$ and why breaking canonical form ($V^*V\ne I_k$) inflates $\kappa$ via $(V^*AV, V^*V)$; (3) power iteration, inverse iteration, shift-and-invert, symmetry sectors, and the role of $s=E_0$; and (4) the 4-site Heisenberg chain demonstration (6-dim Krylov Ritz values vs. exact low spectrum and bond measurement of $\kappa(A_{\mathrm{loc}})\le\kappa(A)$).
- **Language & Flow:** Polished and direct, though Céa's lemma (Eq. 12) and the Ritz bounds (Eqs. 9–10) are boxed without the preceding short derivations required by `PROJECT.md` §5.1.
- **Exit Criteria Check:** **Partial (2 / 3 Pass, 1 Partial)**
  1. *State Rayleigh–Ritz and interlacing:* **Partial** (Omits general subspace interlacing $\lambda_i \le \theta_i \le \lambda_{i+n-k}$).
  2. *Explain why an isometric projection cannot increase $\kappa$:* **Partial** (Asserted in one clause in §3 line 164 without writing the HPD ratio $\theta_k/\theta_1 \le \lambda_n/\lambda_1$ or the isometry condition $V^*V=I_k$; Chapters 7 §4 later supplies the measurement, but a student reading only Chapters 1–3 has to reconstruct the proof).
  3. *Say what a degeneracy destroys:* **Pass** (§1 and §3).

#### Chapter 04 — `docs/04-conditioning.md` (318 lines)
- **Rating:** `THIN / NEEDS EXPANSION`
- **Pacing & Depth:** At 318 lines with zero source/package citations, Chapter 4 reads like a condensed general NLA handout rather than a finished chapter of this monograph. While §2–§5 cover the perturbation bound Eq. (3), normwise/componentwise backward error Eqs. (4)–(5), BigFloat iterative refinement, and the $\sqrt{\varepsilon}$ cancellation floor of the energy-form residual Eq. (8), over half of the chapter's contracted scope in `PROJECT.md` §4 is missing: induced norms and unitary invariance; MGS-GMRES backward stability (Paige–Rozložník–Strakoš) and recursive vs. true residual drift; tolerance semantics (`KrylovKit` absolute `tol` / `gmres_tol=1e-12` vs. `ITensorMPS` relative weight `cutoff=1e-10`); pseudospectra $\Lambda_\varepsilon(A)$; the stage-system GMRES($A$) vs. GMRES($A^*A$) normal-equations comparison; and the $2\times 2$ tunable-gap worked example. Line 83 also falsely calls the spin-$1/2$ Heisenberg chain "a gapped chain."
- **Language & Flow:** Clean sentence-level English (aside from informal *"$\sqrt{\varepsilon}$-ish"* on line 169), but disconnected from the source project's code and non-normal operator class.
- **Exit Criteria Check:** **Partial (2 / 3 Pass, 1 Partial)**
  1. *Separate "the solver lost digits" from "the problem amplifies input error":* **Pass** (§3–§4).
  2. *Predict how $\kappa$ changes with $\Delta\tau$ and $N$:* **Partial** (States $\kappa_2(A)=1+\frac{\Delta\tau}{2}\Delta E\approx 1+0.347N\Delta\tau$, but stops the table at $N=8$, omits $\lambda_{\max}=(N-1)/4$, and misattributes $\Delta E\propto N$ to a "gapped chain").
  3. *Know why an energy-form residual is not a measurement:* **Pass** (§5).

#### Chapter 05 — `docs/05-krylov.md` (462 lines)
- **Rating:** `PATCHY / NEEDS REWRITE`
- **Pacing & Depth:** Good unifying projection viewpoint and clean pseudocode boxes for MGS-Arnoldi (Algorithm 5.1), restarted GMRES (Algorithm 5.2), and CG (Algorithm 5.3), plus the call chain in §7. However: (1) §6 (lines 351–359) commits a major conceptual error by claiming Chapter 8's two-site local problem is not positive definite because "the effective Hamiltonian has both signs, and the DMRG solve targets the lowest eigenvector, not an inverse" (conflating `linsolve` on $a_0\hat I+a_1\hat H$ with `dmrg`/`eigsolve` on $\hat H$ and contradicting §10 lines 453–456 and Table 2.4); (2) omits the explicit Lanczos three-term recurrence and tridiagonal $T_k$, the GMRES residual polynomial $r_k=p_k(A)r_0$ ($p_k(0)=1$), and the formal field-of-values and $\varepsilon$-pseudospectral bounds; (3) omits Gauss–Christoffel quadrature and the $[1/1]$ vs. $[p/p]$ Padé rational-vs.-polynomial frame; and (4) replaces the hand-checkable $3\times 3$ worked example with unprinted random matrices.
- **Language & Flow:** Brisk prose, but leaks a direct fourth-wall reference to `PROJECT.md` on line 100 (*"the observation, made in the chapter briefs, that $\kappa(A_{\text{loc}})$ can be much smaller than $\kappa(A)$"*) while conflating $H_k$ with $A_{\mathrm{loc}}$.
- **Exit Criteria Check:** **Partial (2.5 / 4)**
  1. *Derive the Arnoldi relation:* **Pass** (§1).
  2. *Explain why GMRES minimises the residual over a Krylov space and CG minimises the $A$-norm error:* **Pass** (§2, §4).
  3. *State which method applies to which row of Table 2.4:* **Fail / Contradictory** (§6 lines 351–359 contradicts §10 and Table 2.4 on whether CG/HPD applies to the trapezoid local problem).
  4. *Diagnose a stalled local solve from `krylovdim`, `maxiter`, and the residual:* **Pass** (§2, §5, §7).

#### Chapter 06 — `docs/06-time-step-systems.md` (872 lines)
- **Rating:** `READY WITH LIGHT POLISH`
- **Pacing & Depth:** The centrepiece of the manuscript. It integrates classical numerical ODE theory (Butcher $2s$ order barrier, Dahlquist multistep stability barrier, exact dictionary $A=\frac12 SV^{-1}$ and $b^{\mathsf T}=e_1^{\mathsf T}V^{-1}$ between the source's Legendre collocation basis and the Gauss–Legendre RK tableau, diagonal Padé stability function $R_s(z)=P_s(-z)/P_s(z)$ and stiff deficiency law $|R_s(z)|=1-2s(s+1)/z+O(z^{-2})$) with rigorous linear-algebra analysis of the two operator classes (dominance criterion $|g(z_{E_0})|\ge|g(z_\lambda)|$ yielding the safe shift window $E_0\le s < E_0+2/\Delta\tau$, METTS shift failure early in a run, non-normality and complex spectrum of the stage blocks $M(\lambda)$, the $B^{1/2}$ quadrature-weight similarity transform proving that indefiniteness of $\operatorname{Sym}K$ is a Legendre-basis artifact, and the $\kappa(U)\approx e^{1.3p}$ + $c_0$ cancellation analysis explaining why the decoupled variant $\tilde Q=V^{-1}S$ is rejected). Only two items from the brief are under-developed: (1) §7 does not explain the right-hand-side formation and pre-solve truncation in `trapezoid_rhs` (`src/trapezoid.jl:59-120`: MPO apply + state sum + SVD truncation at `maxdim`/`cutoff`, doubling bond dimension before truncation) versus the exact stage RHS $\mathbf 1\otimes|\psi\rangle$ and post-solve endpoint truncation; and (2) the brief contrast with explicit Heun (RK2) is omitted.
- **Language & Flow:** Authoritative, mature, and deeply explanatory prose. Three localized slips should be cleaned up: (1) a mathematical typo on line 168 (`P_s(2x+1)` instead of `P_s(x)` on $x\in[-1,1]$); (2) a fourth-wall reference to *"the chapter brief"* on line 544; and (3) a visible patch seam in §8 (lines 821–822: *"Section 9, added with this revision, checks the four statements that the review of this chapter put in question"*).
- **Exit Criteria Check:** **Partial (3 / 4 Pass, 1 Partial)**
  1. *Derive (2) [trapezoid] and (10) [stage system]:* **Pass** (§1 Eqs. 1–2 and §1.1 Eq. 4).
  2. *Distinguish the two thresholds in (8) [HPD vs. non-amplifying/dominance]:* **Pass** (§2 Eq. 10 and §3 Eq. 13).
  3. *Explain why the stage operator admits only GMRES:* **Pass** (§4 and §6).
  4. *Say which parameters control the right-hand-side error versus the solve error:* **Partial** (§7 discusses the post-solve truncation `cutoff=1e-10` vs. `gmres_tol=1e-12`, but never describes how the trapezoid RHS $|b\rangle = [1-c(\hat H-s)]|\psi\rangle$ is formed and truncated in `src/trapezoid.jl:59-120` before the solve or which parameters govern the RHS error vs. solve error).

#### Chapter 07 — `docs/07-mps-projected.md` (319 lines)
- **Rating:** `PATCHY / NEEDS REWRITE`
- **Pacing & Depth:** Sharp and well-measured on its central conditioning point (§4 Table: orthonormalised projection $\kappa(Q^{\mathsf T}\hat AQ)/\kappa(\hat A)\in[0.44, 0.78]$ vs. non-canonical gauge inflation up to $85\times$, $\kappa_{\mathrm{raw}}=522$ vs. $6.125$). However, at 319 lines it feels skeletal compared to Chapter 6 and contains three major substantive defects:
  1. **Erroneous Local Linear System Equation in §3 Eq. (6) and lines 131–133:** Writes $H_{\mathrm{eff}}\,\theta_{\mathrm{new}} = P^{\mathsf T}\hat H|\psi\rangle$ and claims *"The right-hand side is $P^{\mathsf T}\hat H|\psi\rangle$, not $\hat H|\psi\rangle$. Computing it requires one MPO–MPS application per sweep position, which is where most of the cost sits."* For the linear system $\hat A|x\rangle = |b\rangle$, the local Galerkin equation is $(P^*\hat A P)\theta_{\mathrm{new}} = P^*|b\rangle$ (`ReducedLinearProblem` in `reducedlinearproblem.jl`), where the local RHS $P^*|b\rangle$ contracts $|b\rangle$ with the left/right MPS environments (`ProjMPS`) and involves no MPO $\hat H$ at all!
  2. **Missing Environment Tensor Contractions and Cost Model:** Never defines the left and right environment tensors $L$ and $R$ of `ProjMPO`, never shows how $A_{\mathrm{loc}}\theta$ is applied matrix-free without forming the $d^2\chi^2\times d^2\chi^2$ matrix $P^*\hat AP$, and omits the two-site environment update cost $O(\chi^3 d w + \chi^2 d^2 w^2)$.
  3. **Missing Stage-Site Star Topology:** Completely omits the brief's required analysis of the stage index (dimension $p$ at the chain end coupled to every physical site, $p$-fold bond-rank growth, and why a uniform relative `cutoff` across stage and physical bonds is misaligned with $c_0$).
- **Language & Flow:** Clear sentence-level prose, but leaks a fourth-wall reference on line 193–194 (*"This is the theoretical answer to the question raised in the review notes"*).
- **Exit Criteria Check:** **Partial (2 / 3 Pass, 1 Fail)**
  1. *Write the local problem for a given bond:* **Fail** (A student copying §3 Eq. 6 would write $(P^{\mathsf T}\hat HP)\theta_{\mathrm{new}} = P^{\mathsf T}\hat H|\psi\rangle$ instead of $(P^*\hat AP)\theta_{\mathrm{new}} = P^*|b\rangle$, and Chapter 7 never writes the environment contraction $(L, W_i, W_{i+1}, R)$ for a bond).
  2. *State the hypothesis under which it inherits the global spectrum's bounds:* **Pass** (§2 and §4: Hermitian $\hat A$ and orthonormal/isometric tangent basis $Q^*Q=I$, i.e. canonical form).
  3. *Recognise a gauge or cache defect from the numbers:* **Pass** (§4 table shows $\kappa_{\mathrm{raw}}\gg\kappa(\hat A)$ as the signature of a broken gauge, and §6 explains an energy plateau with a converged local residual as the signature of a stale `ProjMPO`/`ProjMPS` cache, though adding the explicit diagnostic $\|L_{\mathrm{iso}}^*L_{\mathrm{iso}}-I\|$ would strengthen §2).

#### Chapter 08 — `docs/08-dmrg-linsolve.md` (267 lines)
- **Rating:** `PATCHY / NEEDS REWRITE`
- **Pacing & Depth:** Clean call-chain breakdown (§2), accurate block Gauss–Seidel variational formulation (§3 Eq. 3), and convincing 12-site measurements of sweep count (§4), $(\texttt{tol},\texttt{cutoff},\texttt{maxdim})$ error dominance (§5), and a priori vs. realized bond dimension (§7). However, at 267 lines with only 4 equations, the chapter omits three required demonstrations from its brief:
  1. **No CG vs. GMRES Comparison:** Fails to run or report KrylovKit's CG (`ishermitian=true, isposdef=true`) against GMRES on the HPD trapezoid system (`PROJECT.md` lines 866–871), leaving Chapter 11's #1 recommendation without its empirical table.
  2. **No Silent Non-Convergence (`krylovdim=2`) Residual-Stall Experiment:** §6 tests only `krylovdim = 5, 10, 30` where the error is already saturated at $1.44144\times 10^{-4}$; it never forces `krylovdim=2` (or tests the non-normal stage system) to show the global residual stalling silently while `info.converged == 0` goes unchecked.
  3. **No Direct Residual $\|b-\hat Ax\|_2$ or `maxtruncerr` Reporting:** All tables in §4–§6 report only state distance to a reference MPS, never the direct MPO residual $\|b-\hat Ax\|_2$ or the reported per-bond `maxtruncerr`. Line 160 also repeats the false "gapped chain" claim.
- **Language & Flow:** Direct, idiomatic, and concise, though transitions between the short sections feel telegraphic due to the compressed length.
- **Exit Criteria Check:** **Partial (2 / 3 Pass, 1 Partial)**
  1. *Trace one sweep bond by bond:* **Pass** (§1–§2 together with Chapter 7 Algorithm 7.1).
  2. *Name the three error sources (local solve, truncation, sweep termination) with their parameters:* **Pass** (§4–§6: `tol`/`krylovdim`/`maxiter` for local solve, `cutoff`/`maxdim` for truncation, `nsweeps` for sweep termination).
  3. *State precisely which of them the code reports:* **Partial** (§2 item 4 correctly notes that public `linsolve` returns only the final MPS while `info.converged` is discarded in `linsolve.jl:3-13`, and Ch. 7 §5 notes `maxtruncerr` in `sweep_update.jl:330-390`, but Chapter 8 never contrasts reported `maxtruncerr` or recursive GMRES residual against the recomputed direct residual $\|b-\hat Ax\|_2$).

#### Chapter 09 — `docs/09-eigensolvers.md` (259 lines)
- **Rating:** `PATCHY / NEEDS REWRITE`
- **Pacing & Depth:** Covers the `ITensorMPS.dmrg` -> `KrylovKit.eigsolve` call path (§1), the sufficiency of `eigsolve_krylovdim = 3, eigsolve_maxiter = 1` (§2), Kaniel–Paige gap-governed Lanczos convergence (§3 Eq. 2), the $\sqrt{\varepsilon}\|\hat H\|$ variance cancellation floor vs. direct residual $\|\hat H\psi-E\psi\|_2$ (§4 Eqs. 3–5), and the absence of Davidson (§5). However, three substantive issues require revision:
  1. **Typo in Eq. (1) (line 51):** Writes the manifold stationarity condition as $\langle\hat H\psi\,|\,P_i\,\delta\theta\rangle = 0$ instead of $\langle(\hat H - E\hat I)\psi\,|\,P_i\,\delta\theta\rangle = 0$, and misidentifies it as Chapter 7 Eq. (6) "with $A=\hat H$ and $b$ absent."
  2. **Self-Contradiction on "Gapless" (§3 line 111) vs. "Gapped" (§6 line 203):** §3 correctly notes that the open Heisenberg chains are gapless in the thermodynamic limit, with finite-size gap $\lambda_2-\lambda_1$ shrinking as $N$ grows ($0.393$ at $N=8$, $0.327$ at $N=10$); §6 then claims that $\chi=43, 52$ suffices at $N=16, 20$ because *"the ground state of a gapped chain is compressible."*
  3. **Incomplete Second-Tier Benchmark (§6 lines 189–210):** Reports only DMRG energies at $N=16, 20$ ($\chi=64$) without the contracted matrix-free sparse Lanczos reference in the $S^z=0$ sector, without energy errors, and without the large-$N$ gap or $\kappa_2 = 1+c\Delta E$ numbers promised by `PROJECT.md` (§2.2 and §4). Power/inverse iteration, quantum-number symmetry sectors, and the ferromagnetic bound $\lambda_{\max}=(N-1)/4$ are also omitted.
- **Language & Flow:** Clean and readable, aside from a fourth-wall planning reference on line 176 (*"The review plan originally reserved a section for Davidson-type methods..."*).
- **Exit Criteria Check:** **Partial (3 / 4 Pass, 1 Partial)**
  1. *Explain why Lanczos converges to extreme eigenvalues:* **Pass** (§3 Eq. 2, Kaniel–Paige gap-ratio bound).
  2. *Explain what the local `eigsolve` parameters do inside a sweep:* **Pass** (§1, §2, §7).
  3. *Explain why Davidson is absent:* **Pass** (§5).
  4. *Explain how the extensive gap [bandwidth $\Delta E$ and shrinking finite-size excitation gap $\lambda_2-\lambda_1$] changes the cost at large $N$:* **Partial** (§3 explains how shrinking $\lambda_2-\lambda_1$ increases Lanczos iterations from $N=8$ to $N=10$, but §6 muddles the large-$N$ bond-dimension scaling by calling the chain "gapped" and omits the extensive bandwidth $\lambda_{\max}=(N-1)/4$ and second-tier $\kappa_2$ measurements).

#### Chapter 10 — `docs/10-krylov-exponentiation.md` (291 lines)
- **Rating:** `PATCHY / NEEDS REWRITE`
- **Pacing & Depth:** The numerical experiments in §1 and §3–§7 are well-chosen and revealing: dense Krylov exponentiation saturation at `krylovdim=10`, machine-precision exactness of untruncated ($\chi=8$) 1-site and 2-site TDVP across $\Delta\tau\in[0.05, 2.0]$, exponential divergence ($1.2\times 10^{10}$) of 1-site TDVP when `reverse_step=false`, truncation dominance ($E_{\mathrm{trunc}}\gg E_{\mathrm{krylov}}\gg E_{\mathrm{time}}$) when $\chi$ is capped, `exponentiate` vs. `applyexp`, and the `ITensorTDVP 0.4.10` / `ITensors 0.6.23` environment split. However, the theoretical exposition in §2–§3 has three major gaps:
  1. **Conflation of 1-Site and 2-Site TDVP in §2 and Algorithm 10.1 (lines 94–131):** §2 implies that only the one-site scheme (`nsite=1`) has a backward step, and Algorithm 10.1 writes a *two-site* forward step $\theta' = e^{-\Delta\tau H_{\mathrm{eff}}}\theta$ followed by SVD truncation and a backward bond step, calling it "the one-site scheme." In fact (`sweep_update.jl:263-330`), *both* schemes use a backward step when `reverse_step=true`: 1-site TDVP evolves a 1-site tensor forward, QR-factorizes it (with **no SVD truncation and no bond-dimension growth**), and evolves the 0-site bond matrix backwards; 2-site TDVP evolves a 2-site tensor forward, splits it by **truncated SVD** (allowing $\chi$ to grow), and evolves the 1-site tensor backwards.
  2. **Missing Explanation of Reverse-Step Amplification of Forward Truncation Error (`PROJECT.md` lines 957–964):** While §3 shows that omitting `reverse_step` in 1-site TDVP fails to cancel the overlapping bond projections (integrating $N\Delta\tau$ instead of $\Delta\tau$), the chapter never explains the accuracy consequence when `reverse_step=true` and truncation *is* active: because $e^{+\Delta\tau H_{\mathrm{eff}}}$ is an exponentially growing map with norm up to $e^{+\Delta\tau\lambda_{\max}}$, it only undoes the forward step exactly when no truncation occurred between them; any high-energy truncation error introduced in step 3 is amplified by $e^{+\Delta\tau H_{\mathrm{eff}}}$.
  3. **Missing `normcutoff` Explanation and Two-Level Worked Example:** §5 lists `normcutoff = 1e-7` without explaining what it discards in `applyexp.jl`, and §1 omits the Lanczos/Gauss-quadrature error bound and the two-level Hamiltonian worked example.
- **Language & Flow:** Brisk and clear in §§1, 4–7, but §2–§2.1 is confusingly structured because "Two-site", "One-site", and Algorithm 10.1 contradict each other on which tensors are evolved and truncated.
- **Exit Criteria Check:** **Partial (2 / 3 Pass, 1 Partial)**
  1. *Explain why Lanczos exponentiation is accurate for Hermitian $\hat H$:* **Partial** (§1 states that accuracy depends on polynomial approximation of $e^{\Delta\tau z}$ on the spectrum, referencing Chapter 5 §3, but neither Chapter 5 nor Chapter 10 states the Hermitian Gauss-quadrature / superlinear Stieltjes-Chebyshev bound).
  2. *Explain why the reverse step grows the norm in imaginary time [and its accuracy consequence under truncation]:* **Partial** (§2 notes that $e^{+\Delta\tau H_{\mathrm{eff}}}$ is an amplification rather than a decay, and §3 measures what happens when `reverse_step=false`, but the text never states how $e^{+\Delta\tau H_{\mathrm{eff}}}$ amplifies the forward step's SVD truncation residual when $\chi$ is capped).
  3. *Say which parameters control the error of each scheme:* **Pass** (§2.1, §4, §5, §6).

#### Chapter 11 — `docs/11-synthesis.md` (179 lines)
- **Rating:** `THIN / NEEDS EXPANSION`
- **Pacing & Depth:** As the capstone chapter of an 11-chapter monograph, 179 lines with zero equations and no `Checks` section is too thin. Its three tables—the 10-row Failure-Mode Matrix (§2), the Tolerance Hierarchy (§3), and the Stage-by-Stage Error Budget (§4)—are well-conceived and genuinely useful, and the one-sentence conclusion in §8 is memorable. However, three pillars of the Chapter 11 brief (`PROJECT.md` lines 988–1026) are missing:
  1. **No Unified Cross-Solver Benchmark:** The brief requires running a 6-site Heisenberg benchmark through all three paths (trapezoid, Gauss–Legendre stage, and Krylov exponentiation / TDVP) and tabulating state error, energy error, direct residual, matvec counts, and wall time. No benchmark or `## Checks` section exists in Chapter 11.
  2. **No Cost Models:** The brief requires explicit cost models (dense flops; $\text{sweeps}\times\text{bonds}\times(\text{GMRES}+\text{SVD})$ for MPS; $\text{Krylov dimension}\times\text{iterations}$ for exponentiation), and Exit Criterion 2 requires the reader to justify a solver choice with *"an error and cost estimate taken from the tables."* Chapter 11 contains no cost formulas or cost table.
  3. **Incomplete Error Budget & Decision Table:** §1 summarises the two operator classes in two short prose paragraphs instead of a complete solver-selection decision table keyed to Table 2.4 (and contrasting rational Padé `[1/1]`/`[p/p]` vs. polynomial Krylov). §4's error budget omits pre-solve right-hand-side truncation error (`trapezoid_rhs`), sweep termination error, and time-discretisation / stiff-mode $R_s(z)$ error, and does not compare dominant error terms at $\Delta\tau=0.1$ versus $\Delta\tau=1$.
- **Language & Flow:** Punchy, authoritative, and aphoristic prose—excellent as an executive summary, but needs the missing cost model and cross-solver benchmark sections to stand as a complete monograph synthesis.
- **Exit Criteria Check:** **Partial (1.5 / 3)**
  1. *Choose a solver for a new problem:* **Pass** (§1 and §5 clearly distinguish HPD trapezoid vs. non-normal stage vs. TDVP).
  2. *Justify the choice with an error and cost estimate taken from the tables:* **Fail** (§3–§4 provide error scales, but there are **no cost models, flop formulas, matvec counts, or wall-time tables** anywhere in Chapter 11).
  3. *Diagnose a failure from its symptom:* **Pass** (§2 Failure-Mode Matrix covers all 10 major failure symptoms clearly).

---

## Part C: Actionable Content & Prose Recommendations (具体修改建议)

### Chapter 01 (`docs/01-qr-householder.md`) — **[RESOLVED 2026-11-21]**

#### 1.1 Add Projector Form $P_j = I - Q_{j-1}Q_{j-1}^*$ and Bridge to Arnoldi — `[done 2026-11-21]`
- **Location:** `docs/01-qr-householder.md`, §2 (`## 2. Gram–Schmidt in matrix form`, lines 110–160).
- **Diagnosis:** Despite the section heading "Gram–Schmidt in matrix form", the orthogonal projector $P_j = I - Q_{j-1}Q_{j-1}^*$ is never written, CGS and MGS are not contrasted as projector maps, and Arnoldi is never mentioned. As a result, Exit Criterion 3 (*"explain how the projector $P_j$ reappears in Arnoldi"*) fails.
- **Concrete Fix:** After Eq. (7) (line 160), insert:
  > **Projector form and the bridge to Arnoldi.** Let $Q_{j-1}=[q_1,\dots,q_{j-1}]\in\mathbb C^{m\times(j-1)}$ collect the orthonormal columns computed so far. The orthogonal projector onto $\operatorname{span}\{q_1,\dots,q_{j-1}\}^\perp$ is
  > $$
  > P_j = I_m - Q_{j-1}Q_{j-1}^* = (I_m - q_{j-1}q_{j-1}^*)\cdots(I_m - q_1q_1^*).
  > $$
  > In exact arithmetic the two expressions are identical because $q_i^*q_k = \delta_{ik}$. In floating point they are different algorithms: classical Gram–Schmidt (5) applies the single rank-$(j-1)$ subtraction $v_j = (I_m - Q_{j-1}Q_{j-1}^*)a_j$ in one shot, whereas modified Gram–Schmidt (7) applies the sequence of elementary rank-one projections $v_j = (I_m - q_{j-1}q_{j-1}^*)\cdots(I_m - q_1q_1^*)a_j$ successively. When $a_j$ is replaced by the Krylov vector $Aq_{j-1}$, this exact projector step $w_j = P_{j+1}(Aq_j)$ becomes the **Arnoldi iteration** of Chapter 5 (`docs/05-krylov.md`, §1): MGS (with an optional second pass for reorthogonalisation) is how `KrylovKit` builds the orthonormal Krylov basis when $A$ is only available as a matrix–vector product and Householder reflectors cannot be applied to columns of $A$.

#### 1.2 Add QR Least Squares and the $\kappa_2(A)^2$ Normal-Equations Contrast — `[done 2026-11-21]`
- **Location:** `docs/01-qr-householder.md`, §4 (after line 518, before `### 4.1 The price of QR`).
- **Diagnosis:** The Chapter 1 brief requires *"Least squares as the geometric content of QR; normal equations as the unstable alternative, with the $\kappa(A)^2$ statement"*, which is completely absent from Chapter 1.
- **Concrete Fix:** Add subsection `### 4.1 Least squares versus the normal equations` (renumbering `The price of QR` to `4.2`):
  > ### 4.1 Least squares versus the normal equations
  >
  > For an overdetermined system $Ax\approx b$ with $A\in\mathbb C^{m\times n}$ ($m\ge n$, full column rank), the reduced QR factorization $A=\hat Q\hat R$ turns the Euclidean norm into an orthogonal sum. Since $\hat Q\hat Q^*$ projects onto $\operatorname{col}(A)$ and $I_m-\hat Q\hat Q^*$ onto $\operatorname{col}(A)^\perp$,
  > $$
  > \|Ax-b\|_2^2 = \|\hat Q(\hat Rx - \hat Q^*b) - (I_m-\hat Q\hat Q^*)b\|_2^2 = \|\hat Rx - \hat Q^*b\|_2^2 + \|(I_m-\hat Q\hat Q^*)b\|_2^2.
  > $$
  > The second term is independent of $x$, so the unique minimiser solves the triangular system $\hat Rx = \hat Q^*b$. Geometrically, $\hat Q\hat Rx = \hat Q\hat Q^*b$ is the orthogonal projection of $b$ onto $\operatorname{col}(A)$.
  >
  > Algebraically, multiplying $\hat Rx = \hat Q^*b$ by $\hat R^* = A^*\hat Q$ yields the **normal equations** $A^*Ax = A^*b$. Computationally, forming $A^*A$ squares the spectral condition number, $\kappa_2(A^*A) = \kappa_2(A)^2$, so a solve via Cholesky on $A^*A$ has forward error governed by $\kappa_2(A)^2\varepsilon_{\mathrm{mach}}$ and loses twice as many digits as Householder QR. Chapters 2 (§6) and 4 (§1, §3) measure this $\kappa^2$ loss directly.

#### 1.3 Update Intro and §5 Bridge to Revision-2 Two-Operator Spine and Cite Package Anchors — `[done 2026-11-21]`
- **Location:** `docs/01-qr-householder.md`, lines 25–43 and §5 (lines 536–600).
- **Diagnosis:** Intro and §5 frame the review around the trapezoid system with fixed $s=E_0$ alone, assert unconditionally that $\lambda_{\min}(A)\ge 1$ *"so the system is never singular however large $\Delta\tau$ is"*, omit the non-normal Gauss–Legendre stage system, lack package file/line citations for `factorize` and `orthogonalize!`, and lack `[!important]` callouts, `## Checks`, and `## Summary`.
- **Concrete Fix:** Qualify Eq. (31) by the safe-shift condition $s\le E_0$ (cross-referencing Chapter 6 §3 for dynamic METTS shifts where $s\ge E_0+2/\Delta\tau$ makes $A$ singular or indefinite); introduce both operator classes of Table 2.4 in §5; cite `ITensors.factorize` (`~/.julia/packages/ITensors/rRwEF/src/tensor_operations/matrix_decomposition.jl`) and `ITensorMPS.orthogonalize!` (`~/.julia/packages/ITensorMPS/Ebt09/src/abstractmps.jl:1602-1645`); box Eqs. (27) and (29) in `> [!important]` callouts; and add `## Checks` and `## Summary`.

---

### Chapter 02 (`docs/02-svd.md`) — **[RESOLVED 2026-11-21]**

#### 2.1 Fix Broken Markdown Table in §5 — `[done 2026-11-21]`
- **Location:** `docs/02-svd.md`, §5 (`## 5. Perturbation theory`, lines 262–268).
- **Diagnosis:** Unescaped pipe characters `|` inside `$\max_i |\tilde\sigma_i-\sigma_i|$` caused the Markdown parser to split rows 1 and 3 into five columns, breaking the LaTeX math rendering.
- **Concrete Fix:** Replace `|\tilde\sigma_i-\sigma_i|` with `\lvert\tilde\sigma_i-\sigma_i\rvert` in a clean 3-column table (`| experiment | quantity | value |`).

#### 2.2 Replace Hand-Waved Frobenius Eckart–Young Step and Add Short Pre-Box Derivations in §3 & §5 — `[done 2026-11-21]`
- **Location:** `docs/02-svd.md`, §3 (lines 150–158), §4 (lines 187–190), and §5 (lines 226–251).
- **Diagnosis:** (a) In §4 lines 187–190, summing $\|(A-B)v_j\|^2$ does not directly prove $\|A-B\|_F^2 \ge \sum_{i>k}\sigma_i^2$ for general rank-$k$ $B$. (b) §3 asserts the minimum-norm least-squares property of $A^+b$ without the 3-line unitary decomposition proof. (c) §5 boxes Weyl and Wedin without preceding derivations (`PROJECT.md` §5.1).
- **Concrete Fix:**
  - In §3 (before line 152), insert the unitary decomposition $\|Ax-b\|_2^2 = \|\Sigma_r(V_r^*x) - U_r^*b\|_2^2 + \|U_\perp^*b\|_2^2$ and $\|x\|_2^2 = \|V_r^*x\|_2^2 + \|V_\perp^*x\|_2^2$.
  - In §4 (lines 187–190), replace the Frobenius sentence with:
    > For the Frobenius norm, applying the 2-norm bound to the rank-$(k+i-1)$ approximation $B + \sum_{j=1}^{i-1}\sigma_j(A-B)\hat u_j\hat v_j^*$ of $A$ yields $\sigma_i(A-B) \ge \sigma_{k+i}(A)$ for every $i\ge 1$; summing squares gives $\|A-B\|_F^2 = \sum_{i\ge 1}\sigma_i(A-B)^2 \ge \sum_{i>k}\sigma_i(A)^2$, with equality at $B=A_k$. $\square$

---

### Chapter 03 (`docs/03-hermitian.md`, Option A $\to$ Ch. 4 `docs/04-hermitian.md`) — **[RESOLVED 2026-11-21]**

#### 3.1 State General $k$-Dimensional Subspace Interlacing and Prove $\kappa_2(V^*AV) \le \kappa_2(A)$ for Isometric Embeddings — `[done 2026-11-21]`
- **Location:** `docs/03-hermitian.md`, §3 (`## 3. Interlacing`, lines 136–166) and §4.1–§5 (lines 255–315).
- **Diagnosis:** §3 only states Cauchy interlacing for deleting one row and column ($n-1$ dimension). It omits general $k$-dimensional Rayleigh–Ritz subspace interlacing $\lambda_j \le \theta_j \le \lambda_{j+n-k}$ for $V\in\mathbb C^{n\times k}$ ($V^*V=I_k$), and never writes the proof that $\kappa_2(V^*AV)\le\kappa_2(A)$ for HPD $A$ when $V^*V=I_k$ or why non-canonical gauge ($V^*V=G\ne I_k$) inflates $\kappa$ up to $\kappa_2(G)\kappa_2(A)$.
- **Concrete Fix:**
  1. In §3 after Eq. (6) (line 151), state the general $k$-dimensional corollary $\lambda_j \le \theta_j \le \lambda_{j+n-k}$ ($j=1,\dots,k$) obtained by iterating (6) $n-k$ times.
  2. In §5 (after line 300), add the explicit bound $\kappa_2(A_{\mathrm{loc}}) = \theta_k/\theta_1 \le \lambda_n/\lambda_1 = \kappa_2(A)$ for HPD $A$ and isometric $V^*V=I_k$, and contrast it with the generalized pencil $(V^*AV, G)$ when $G = V^*V \ne I_k$.
  3. Insert the 3-line $A$-inner-product Pythagorean proof immediately before the Céa's lemma callout in §4.1 (line 259).

#### 3.2 Add Power/Inverse Iteration, Shift-and-Invert, the Shift $s=E_0$, and the 4-Site Heisenberg Demonstration — `[done 2026-11-21]`
- **Location:** `docs/03-hermitian.md`, new §5.1 (between §5 and §6, around line 315).
- **Diagnosis:** Power iteration, inverse iteration, shift-and-invert, symmetry sectors, the role of $s=E_0$, and the 4-site Heisenberg chain demonstration (6-dim Krylov Ritz values vs. exact low spectrum and $\kappa(A_{\mathrm{loc}})\le\kappa(A)$ on one bond) required by `PROJECT.md` §4 are all missing.
- **Concrete Fix:** Add §5.1 deriving power iteration, shift-and-invert $(A-\sigma I)^{-1}$, and the rational filter view of the trapezoid propagator $g(\hat H) = (\hat I + c(\hat H - s\hat I))^{-1}(\hat I - c(\hat H - s\hat I))$ at $s=E_0$, accompanied by the 4-site open Heisenberg chain table comparing 6-dimensional Krylov Ritz values against exact eigenvalues and reporting $\kappa_2(A_{\mathrm{loc}})/\kappa_2(A)\le 1$ on the centre bond.

---

### Chapter 04 (`docs/04-conditioning.md`, Option A $\to$ Ch. 3 `docs/03-conditioning.md`) — **[RESOLVED 2026-11-21; stage normal eqs resolved in Ch. 7]**

#### 4.1 Expand §1 with Induced Norms, Unitary Invariance, Full $N=4\dots 12$ Table, and Fix the "Gapped Chain" Error — `[done 2026-11-21: induced norms, unitary invariance, tunable 2x2 & gapless scaling in Ch. 3; N=4..12 table in Ch. 6]`
- **Location:** `docs/04-conditioning.md`, §1 (lines 31–89).
- **Diagnosis:** §1 omits induced matrix norms and unitary invariance of $\|\cdot\|_2$, stops the Heisenberg table at $N=8$ instead of $N=12$, omits the $2\times 2$ tunable-gap worked example, and falsely states on line 83: *"Since $\Delta E\propto N$ for a gapped chain ($\Delta E/N\to\ln2\approx0.693$ in this normalisation)..."*
- **Concrete Fix:** Define $\|A\|_p = \max_{\|x\|_p=1}\|Ax\|_p$ and unitary invariance $\|UAV\|_2 = \|A\|_2 = \sigma_1(A)$; replace lines 83–88 with the exact bond-saturation derivation ($\lambda_{\max}=(N-1)/4$ from the ferromagnetic state, $E_0/N\to 1/4-\ln 2\approx -0.443$, so $\Delta E\approx (\ln 2)N\approx 0.693N$ for this **gapless** chain because total spectral bandwidth is extensive for any local Hamiltonian); extend the table to $N=10, 12$; and add the $2\times 2$ tunable-gap example.

#### 4.2 Add MGS-GMRES Backward Stability (Paige–Rozložník–Strakoš) and Tolerance Semantics (`tol` vs. `cutoff`) in §4 — `[done 2026-11-21: tolerance semantics in Ch. 3 §4.1; PRS MGS-GMRES stability in Ch. 5 §5.1]`
- **Location:** `docs/04-conditioning.md`, §4 (`## 4. Attainable accuracy`, after line 213).
- **Diagnosis:** §4 only discusses dense LU iterative refinement, omitting MGS-GMRES backward stability (Paige–Rozložník–Strakoš 2006), recursive vs. true GMRES residual drift, and the project's tolerance semantics (`KrylovKit` absolute `tol` / `gmres_tol=1e-12` vs. `ITensorMPS` relative weight `cutoff=1e-10`).
- **Concrete Fix:** Add subsections `### 4.1 Attainable accuracy in GMRES` (stating the Paige–Rozložník–Strakoš normwise backward-stability theorem for MGS-GMRES and recursive vs. true residual divergence near $\varepsilon_{\mathrm{mach}}\|A\|\|x\|$) and `### 4.2 Tolerance semantics in the source stack: tol versus cutoff` (citing `~/.julia/packages/KrylovKit/bEE7W/src/linsolve/linsolve.jl:50-66`, `src/trapezoid.jl:195-199`, `src/spectral.jl:340`, and `truncate_spectrum.jl:29-106`).

#### 4.3 Add §6.1 on Pseudospectra and Normal Equations vs. Galerkin GMRES on the Stage System — `[done 2026-11-21: Λ_ε(A) resolved in Ch. 3 §6.1; stage GMRES(K_leg) vs. GMRES(KᵀK) resolved in Ch. 7 §3.1]`
- **Location:** `docs/04-conditioning.md`, §6 (`## 6. What $\kappa$ does not say`, after line 282).
- **Diagnosis:** Both $\varepsilon$-pseudospectra $\Lambda_\varepsilon(A)$ and the normal-equations vs. Galerkin GMRES comparison ($A$ vs. $A^*A$) on the non-Hermitian stage system required by `PROJECT.md` §4 are missing.
- **Concrete Fix:** Add `### 6.1 Pseudospectra and why the stage system avoids the normal equations`, defining $\Lambda_\varepsilon(A) = \{z\in\mathbb C : \|(zI-A)^{-1}\|_2 \ge \varepsilon^{-1}\}$ and comparing GMRES on $A_{\mathrm{stage}}$ against GMRES on $A_{\mathrm{stage}}^*A_{\mathrm{stage}}x = A_{\mathrm{stage}}^*b$.

---

### Chapter 05 (`docs/05-krylov.md`) — **[RESOLVED 2026-11-21]**

#### 5.1 Correct the Conceptual Error in §6 on Chapter 8's Local Problem and Table 2.4 Mapping — `[done 2026-11-21]`
- **Location:** `docs/05-krylov.md`, §6 (`## 6. Symmetric indefinite: MINRES is absent`, lines 351–359).
- **Diagnosis:** Lines 351–359 state: *"The two-site local problem of Chapter 8 is Hermitian but not positive definite in the relevant sense (the effective Hamiltonian has both signs, and the DMRG solve targets the lowest eigenvector, not an inverse)..."* This confuses Chapter 8 (`linsolve` on $A = a_0\hat I + a_1\hat H$, which **is** HPD for $s < E_0 + 2/\Delta\tau$ and admits CG when `ishermitian=true, isposdef=true` is passed) with Chapter 9 (`dmrg`/`eigsolve` on $\hat H$) and contradicts §10 (lines 453–456) and Table 2.4.
- **Concrete Fix:** Replace lines 351–359 with:
  > The consequence for the two operator classes of Table 2.4 is precise:
  > 1. **Trapezoid system ($A = a_0\hat I + a_1\hat H$, Chapters 6 & 8):** When the shift satisfies $s < E_0 + 2/\Delta\tau$, $A$ and its isometric two-site projection $A_{\mathrm{loc}} = P^*AP$ are **Hermitian positive definite**. KrylovKit's CG path (`ishermitian = true, isposdef = true`) applies directly, but `ITensorMPS.linsolve` leaves both flags `false` by default, so the production code (`src/trapezoid.jl:195-199`) runs GMRES even on an HPD problem unless `updater_kwargs` overrides them. If a dynamic Rayleigh-quotient shift $s = E[\psi]$ crosses $E_0 + 2/\Delta\tau$, $A_{\mathrm{loc}}$ becomes **Hermitian indefinite**: CG can divide by zero or return `NaN`, MINRES is absent from `KrylovKit 0.10.4`, and GMRES is the only viable solver.
  > 2. **Gauss–Legendre stage system (Chapter 6):** The stage operator is **non-Hermitian and non-normal** with complex eigenvalues, so neither CG nor MINRES applies in any regime; GMRES is mandatory.

#### 5.2 Remove Fourth-Wall Reference to "the chapter briefs" and Separate $H_k$ from $A_{\mathrm{loc}}$ — `[done 2026-11-21]`
- **Location:** `docs/05-krylov.md`, §1 (lines 54–56 and 97–101).
- **Diagnosis:** Line 100 refers directly to *"the observation, made in the chapter briefs, that $\kappa(A_{\text{loc}})$ can be much smaller than $\kappa(A)$"*, leaking internal planning jargon and conflating the Krylov projection $H_k = V_k^*AV_k$ with the MPS block projection $A_{\mathrm{loc}}$ of Chapter 7. Lines 54–56 also quote "$5.5\times 10^{-16}$" and "$9.2\times 10^{-16}$" without naming the matrix.
- **Concrete Fix:** Name the $20\times 20$ non-normal test matrix of `checks/05-krylov.jl` on line 55, and rewrite lines 97–101 to explain that $H_k = V_k^*AV_k$ restricts $A$ to the spectral support excited by $b$ (without citing "the chapter briefs" or calling $H_k$ "$A_{\mathrm{loc}}$").

#### 5.3 Add Explicit Lanczos Three-Term Recurrence, GMRES Residual Polynomial, Pseudospectral Bound, Padé Frame, and $3\times 3$ Worked Example — `[done 2026-11-21]`
- **Location:** `docs/05-krylov.md`, §1 (lines 87–91), §2 (lines 118–145), §3 (lines 186–235), and §8 (lines 397–422).
- **Diagnosis:** The chapter omits the explicit three-term Lanczos recurrence $\beta_j v_{j+1} = Av_j - \alpha_j v_j - \beta_{j-1}v_{j-1}$ and tridiagonal $T_k$, the GMRES residual polynomial $r_k = p_k(A)r_0$ ($\deg p_k\le k,\,p_k(0)=1$), the Gauss–Christoffel quadrature interpretation of $f(A)b$, the $[1/1]$ vs. $[p/p]$ Padé rational-vs.-polynomial frame (writing $f(z)=(1+\tau z)^{-1}$ on line 197 for a trapezoid step instead of $g(z)=(1-cz)/(1+cz)$), the formal $\varepsilon$-pseudospectrum bound in §8, and the hand-checkable $3\times 3$ worked example.
- **Concrete Fix:** Add the display equations for the Lanczos 3-term recurrence (§1), the GMRES residual polynomial min–max identity (§2), the $[1/1]$ and $[p/p]$ Padé rational vs. degree-$(k-1)$ polynomial contrast (§3), and the $\varepsilon$-pseudospectral Cauchy-integral bound (§8), and include the explicit $3\times 3$ non-normal/symmetrised matrix example.

---

### Chapter 06 (`docs/06-time-step-systems.md`) — **[RESOLVED 2026-11-21]**

#### 6.1 Add Right-Hand-Side Formation & Pre-Solve/Post-Solve Truncation Analysis in §7 and Heun Contrast in §2 — `[done 2026-11-21]`
- **Location:** `docs/06-time-step-systems.md`, §2 (after line 404) and §7 (lines 763–805).
- **Diagnosis:** (a) Exit Criterion 4 requires the reader to *"say which parameters control the right-hand-side error versus the solve error"*, and the brief requires explaining *"Cost of forming the right-hand side: MPO–MPS apply, sum, truncation; where `maxdim`/`cutoff` enter; why the right-hand side's bond dimension is at most twice the state's before truncation."* §7 mentions `B_s|\psi\rangle` in one sentence (lines 801–804) without explaining how `trapezoid_rhs` (`src/trapezoid.jl:59-120`) forms and truncates $|b\rangle$ before `linsolve` is called, or how the stage system differs (`src/spectral.jl:273-360`). (b) The brief's explicit contrast with Heun (explicit RK2, $R_{\mathrm{Heun}}(z) = 1 - z + z^2/2$, conditionally stable only for $z\le 2$, no linear solve) is omitted.
- **Concrete Fix:**
  1. In §2 (after line 404), add a short paragraph contrasting $g(z)=(1-z/2)/(1+z/2)$ with the explicit second-order **Heun method** ($R_{\mathrm{Heun}}(z)=1-z+z^2/2$), noting that Heun needs no linear solve but diverges for $z>2$ ($|R_{\mathrm{Heun}}(50)|=1201$), forcing $\Delta\tau \le 2/\Delta E = O(1/N)$ and motivating implicit stepping.
  2. In §7 (after line 796), replace lines 797–804 with a complete paragraph on RHS formation and truncation:
     > **Where the right-hand-side and reconstruction errors enter.** The two paths incur truncation outside the linear solver at different points:
     > - **Trapezoid RHS (`trapezoid_rhs`, `src/trapezoid.jl:59-120`):** Forming $|b\rangle = (1+cs)|\psi\rangle - c\hat H|\psi\rangle$ applies the MPO $\hat H$ (bond dimension $w$) to $|\psi\rangle$ (bond dimension $\chi$), adds the scaled state $(1+cs)|\psi\rangle$ (which in direct-sum MPS form has bond dimension $(w+1)\chi$, or at most $2\chi$ after compressing $\hat H|\psi\rangle$ back to $\chi$), and immediately **truncates $|b\rangle$ with `maxdim` and `cutoff`** before `linsolve` is called. Thus `maxdim` and `cutoff` introduce an amplitude error of scale $\sqrt{\texttt{cutoff}} = 10^{-5}$ into the *input* $|b\rangle$ of the trapezoid solve even if the linear solver itself were exact. (Algebraically, since $A_s$ and $B_s$ commute, $A_s|\psi'\rangle = B_s|\psi\rangle$ can be rewritten as $|\psi'\rangle = 2|\chi\rangle - |\psi\rangle$ with $A_s|\chi\rangle = |\psi\rangle$, avoiding the pre-solve MPO product at the cost of a post-solve MPS subtraction and truncation; the source code instead forms $B_s|\psi\rangle$ upfront.)
     > - **Stage RHS and endpoint reconstruction (`src/spectral.jl:273-360`):** The stage right-hand side $\mathbf r = \mathbf 1\otimes|\psi\rangle$ is formed by tensoring $|\psi\rangle$ with the constant stage vector $\mathbf 1\in\mathbb R^p$ (bond dimension unchanged, **zero pre-solve RHS error**). Instead, the extra MPO application and `maxdim`/`cutoff` truncation happen *after* the stage solve, when reconstructing the endpoint $|\psi'\rangle = |\psi\rangle + hs|c_0\rangle - h\hat H|c_0\rangle$ (`src/spectral.jl:347-360`), where errors in $|c_0\rangle$ are amplified by up to $h\Delta E$.

#### 6.2 Fix the Shifted Legendre Polynomial Typo on Line 168 and Remove Draft Meta-References — `[done 2026-11-21]`
- **Location:** `docs/06-time-step-systems.md`, line 168, line 544, and lines 821–822.
- **Diagnosis:** (a) Line 168 says *"when the nodes are the zeros of $P_s(2x+1)$ — the Gauss–Legendre choice."* On the panel $x\in[-1,1]$ defined in line 150, the Gauss–Legendre nodes are the zeros of $P_s(x)$ (and in the normalized step coordinate $\theta=(x+1)/2\in[0,1]$ they are the zeros of $P_s(2\theta-1)$, never $P_s(2x+1)$). (b) Line 544 says *"That is why the chapter brief treats 'safe shift'..."* (fourth-wall reference to `PROJECT.md`). (c) Lines 821–822 say *"Section 9, added with this revision, checks the four statements that the review of this chapter put in question..."* (revision patch seam).
- **Concrete Fix:**
  - On line 168, change `the zeros of $P_s(2x+1)$` to `the zeros of $P_s(x)$ on $[-1,1]$ (equivalently $P_s(2\theta-1)$ in the step coordinate $\theta\in[0,1]$)`.
  - On line 544, change `That is why the chapter brief treats "safe shift" as a correctness condition` to `That is why this review treats the safe-shift condition as a correctness requirement`.
  - On lines 821–822, change `Section 9, added with this revision, checks the four statements that the review of this chapter put in question:` to `Section 9 of the script verifies four additional properties:`.

---

### Chapter 07 (`docs/07-mps-projected.md`, Option A $\to$ Ch. 8 `docs/08-mps-geometry.md`) — **[RESOLVED 2026-11-26]**

#### 7.1 Fix the Erroneous Local Linear System Equation (6) and Add Environment Tensor Contractions & Cost Model — `[done 2026-11-26]`
- **Location:** `docs/07-mps-projected.md`, §1 (lines 58–62) and §3 (`## 3. The projected problem`, lines 94–137).
- **Diagnosis:** §3 Eq. (6) writes the local projected problem as $H_{\mathrm{eff}}\,\theta_{\mathrm{new}} = P^{\mathsf T}\hat H|\psi\rangle$ and lines 131–133 claim: *"The right-hand side is $P^{\mathsf T}\hat H|\psi\rangle$, not $\hat H|\psi\rangle$. Computing it requires one MPO–MPS application per sweep position, which is where most of the cost sits."* This is mathematically and algorithmically wrong:
  - For a global linear system $\hat A|x\rangle = |b\rangle$, substituting $|x(\theta)\rangle = P\theta$ into the Galerkin condition $P^*(\hat A|x(\theta)\rangle - |b\rangle) = 0$ yields
    $$
    A_{\mathrm{loc}}\,\theta_{\mathrm{new}} = b_{\mathrm{loc}}, \qquad A_{\mathrm{loc}} = P^*\hat A P, \quad b_{\mathrm{loc}} = P^*|b\rangle.
    $$
    Writing $P^{\mathsf T}\hat H|\psi\rangle$ on the right-hand side equates $A_{\mathrm{loc}}\theta_{\mathrm{new}}$ to $A_{\mathrm{loc}}\theta_{\mathrm{old}}$, which has the trivial solution $\theta_{\mathrm{new}} = \theta_{\mathrm{old}}$!
  - Moreover, `ITensorMPS` (`~/.julia/packages/ITensorMPS/Ebt09/src/solvers/reducedlinearproblem.jl:1-90` and `~/.julia/packages/ITensors/rRwEF/src/mps/projmpo.jl`) never forms the dense $d^2\chi^2\times d^2\chi^2$ matrix $A_{\mathrm{loc}} = P^*\hat A P$, and forming $b_{\mathrm{loc}} = P^*|b\rangle$ (`ProjMPS`) does **not** apply the MPO $\hat H$ — it contracts the site tensors of $|b\rangle$ at $(i,i+1)$ with the cached left and right MPS overlap environments!
- **Concrete Fix:** Rewrite §3 (lines 107–137) to display the exact local linear problem and environment contraction cost:
  > For the global linear system $\hat A|x\rangle = |b\rangle$ of Chapter 6 (with $\hat A = a_0\hat I + a_1\hat H$ in `ReducedLinearProblem`, `~/.julia/packages/ITensorMPS/Ebt09/src/solvers/reducedlinearproblem.jl:1-90`), Galerkin projection onto the two-site tangent basis $P = [\,|\Phi^{ab}_{s_i s_{i+1}}\rangle\,]\in\mathbb C^{d^N\times(d^2\chi_{i-1}\chi_{i+1})}$ requires the residual $\hat A P\theta_{\mathrm{new}} - |b\rangle$ to be orthogonal to $\operatorname{range}P$:
  > $$
  > A_{\mathrm{loc}}\,\theta_{\mathrm{new}} = b_{\mathrm{loc}}, \qquad A_{\mathrm{loc}} = P^*\hat A P = a_0 I + a_1 P^*\hat H P, \qquad b_{\mathrm{loc}} = P^*|b\rangle. \tag{5}
  > $$
  > Neither $P$ nor the dense $d^2\chi_{i-1}\chi_{i+1}\times d^2\chi_{i-1}\chi_{i+1}$ matrix $A_{\mathrm{loc}}$ is ever assembled. Instead, `ProjMPO` (`~/.julia/packages/ITensors/rRwEF/src/mps/projmpo.jl`) caches the left environment $L_i$ (contracting sites $1,\dots,i-1$ of $\langle x|\hat H|x\rangle$) and right environment $R_{i+1}$ (sites $i+2,\dots,N$), and applies $H_{\mathrm{eff}}\theta = (P^*\hat H P)\theta$ matrix-free on each Krylov matvec by contracting $L_i$, $W_i$, $W_{i+1}$, and $R_{i+1}$ with $\theta$:
  > $$
  > (H_{\mathrm{eff}}\theta)^{a_{i-1}a_{i+1}}_{s_i s_{i+1}} = \sum_{a'_{i-1}a'_{i+1}}\sum_{s'_i s'_{i+1}}\sum_{\alpha_{i-1}\alpha_i\alpha_{i+1}} L^{a_{i-1}\alpha_{i-1}a'_{i-1}}_i\, W^{\alpha_{i-1}\alpha_i}_{s_i s'_i}\, W^{\alpha_i\alpha_{i+1}}_{s_{i+1}s'_{i+1}}\, R^{a_{i+1}\alpha_{i+1}a'_{i+1}}_{i+1}\, \theta^{a'_{i-1}a'_{i+1}}_{s'_i s'_{i+1}}. \tag{6}
  > $$
  > Done sequentially, each local Krylov matvec and each two-site environment update costs
  > $$
  > O(\chi^3 d^2 w + \chi^2 d^3 w^2)\ \text{per matvec}, \qquad O(\chi^3 d w + \chi^2 d^2 w^2)\ \text{per environment shift},
  > $$
  > while the projected right-hand side $b_{\mathrm{loc}} = P^*|b\rangle$ is assembled once per bond by `ProjMPS` (contracting $b_i, b_{i+1}$ with the left and right overlap environments of $\langle x|b\rangle$ in $O(\chi^3 d)$ flops, with no MPO involved).

#### 7.2 Add Stage-Site Star Topology and $c_0$ Cutoff Misalignment Section — `[done 2026-11-26]`
- **Location:** `docs/07-mps-projected.md`, new §5.1 (after line 255).
- **Diagnosis:** The Chapter 7 brief explicitly requires covering *"The stage-site topology (stage system only): the stage index is a site of dimension $p$ coupled to every physical site; bonds adjacent to it carry up to $p$ times the rank, elsewhere the rank is bounded by $p$; the sweep reaches the stage site only at the chain ends, so a single relative `cutoff` is applied to tensors of very different scale, and it is not aligned with the reconstruction coefficient $c_0$."* This entire topic is missing from Chapter 7.
- **Concrete Fix:** Add `### 5.1 The stage-site star topology and cutoff misalignment` explaining how `src/spectral.jl:160-298` prepends/appends the $p$-dimensional stage site to the physical MPS chain, why long-range coupling between the stage site and every physical site via $\frac{h}{2}S\otimes(\hat H-s)$ inflates bond ranks across the chain by up to a factor of $p$, and why applying a single relative `cutoff` across both the stage bond and physical bonds is not weighted toward the first Legendre mode $|c_0\rangle$ used in the endpoint reconstruction $|\psi'\rangle = |\psi\rangle - h(\hat H-s)|c_0\rangle$. Also add a brief paragraph in §7 naming 3S/subspace expansion and global MPS preconditioning as out-of-scope (`PROJECT.md` line 797), and remove *"raised in the review notes"* on line 194.

---

### Chapter 08 (`docs/08-dmrg-linsolve.md`, Option A $\to$ Ch. 9 `docs/09-dmrg-linsolve.md`) — **[RESOLVED 2026-11-26]**

#### 8.1 Add the CG vs. GMRES Benchmark on the HPD Trapezoid System and the `krylovdim=2` Silent Non-Convergence Experiment — `[done 2026-11-26]`
- **Location:** `docs/08-dmrg-linsolve.md`, §6 (`## 6. The local Krylov budget`, lines 169–190).
- **Diagnosis:** Two flagship experiments required by the Chapter 8 brief (`PROJECT.md` lines 830–834, 866–877) are missing:
  1. Running KrylovKit's CG (`updater_kwargs = (; ishermitian = true, isposdef = true, krylovdim, maxiter, tol)`) against GMRES on the HPD trapezoid problem (`PROJECT.md`: *"This is the review's most concrete recommendation candidate; it is only a recommendation if the experiment supports it"*);
  2. Forcing a tiny Krylov dimension (`krylovdim = 2, maxiter = 1`) and tracking the **direct global residual** $\|b - \hat A x\|_2$ alongside the state error to show a local solve silently exhausting its budget while `info.converged == 0` goes unreported.
- **Concrete Fix:** Expand §6 into two subsections:
  - `### 6.1 The local Krylov budget and silent non-convergence`: extend the `krylovdim` table down to `krylovdim = 1, 2` (and include a column for the direct global residual $\|b-\hat Ax\|_2 / \|b\|_2$ and total local unconverged bonds `count(info.converged == 0)` captured via an observer) so the reader sees `info.converged == 0` occur silently with zero warnings printed.
  - `### 6.2 CG versus GMRES on the HPD trapezoid path`: add the comparison table for `ishermitian=true, isposdef=true` (CG) versus default GMRES on the trapezoid solve, reporting matvec counts, orthogonalisation memory ($4$ vectors vs. `krylovdim` vectors), direct residual $\|b-\hat Ax\|_2$, and state error against the reference, thereby empirically grounding Chapter 11 §5's first recommendation.

#### 8.2 Fix the "Gapped Chain" Claim in §5 and Cite `reducedlinearproblem.jl` and `custom_linsolver.md` — `[done 2026-11-26]`
- **Location:** `docs/08-dmrg-linsolve.md`, §2 (lines 54–85) and §5 (lines 159–161).
- **Diagnosis:** Line 160 attributes the rapid decay of truncation error with $\chi$ on the 12-site spin-$1/2$ Heisenberg chain to *"the exponential convergence expected for a gapped chain (Chapter 2, §7)"*, whereas the chain is gapless/critical (at finite $N=12$, the Hilbert space dimension across the middle cut is only $2^6 = 64$, so $\chi=32$ already captures half the full exact Schmidt rank!). Also, §2 omits the exact file/line citations for `reducedlinearproblem.jl`, `alternating_update.jl:23-44`, and the handwritten reference solver `ref/docs/custom_linsolver.md`.
- **Concrete Fix:** On line 160, replace *"the exponential convergence expected for a gapped chain"* with *"rapid Schmidt decay on a finite $N=12$ chain (where the exact maximal rank across the centre cut is $2^{N/2}=64$, so $\chi=32$ retains half of the full Hilbert-space basis)"*, and add the exact citations to `ITensorMPS 0.4.2, src/solvers/reducedlinearproblem.jl:1-90`, `alternating_update.jl:23-44`, and `[ref/docs/custom_linsolver.md](../../imaginary_time_evo/ref/docs/custom_linsolver.md)`.

---

### Chapter 09 (`docs/09-eigensolvers.md`, Option A $\to$ Ch. 10 `docs/10-eigensolvers.md`) — **[RESOLVED 2026-11-26]**

#### 9.1 Fix Equation (1) Stationarity Condition — `[done 2026-11-26]`
- **Location:** `docs/09-eigensolvers.md`, §1 (lines 48–58).
- **Diagnosis:** Equation (1) writes the Rayleigh-quotient stationarity condition on the MPS manifold as $\langle\hat H\psi\,|\,P_i\,\delta\theta\rangle = 0$ for every tangent direction $\delta\theta$, and line 56 calls this *"the Galerkin condition of Chapter 7, Eq. (6) with $A=\hat H$ and $b$ absent."* Because $|\psi\rangle = P_i\theta$ itself lies in the local tangent space ($\delta\theta = \theta$), $\langle\hat H\psi\,|\,P_i\theta\rangle = \langle\psi|\hat H|\psi\rangle = E\|\psi\|^2 \ne 0$.
- **Concrete Fix:** Replace lines 48–58 with:
  > Sweeping over bonds composes these steps; a fixed point is a stationary point of the Rayleigh quotient $R(\psi) = \langle\psi|\hat H|\psi\rangle / \langle\psi|\psi\rangle$ on the MPS manifold, where the projected residual vanishes on every local block:
  > $$
  > \bigl\langle (\hat H - E\hat I)\psi\,\big|\,P_i\,\delta\theta\bigr\rangle = 0 \quad\Longleftrightarrow\quad (P_i^*\hat H P_i)\,\theta_i = E\,\theta_i \qquad (i=1,\dots,N-1). \tag{1}
  > $$
  > Equation (1) is the eigenvalue analogue of the projected linear system in Chapter 7, §3, with the source term $P_i^*|b\rangle$ replaced by $E\,\theta_i$.

#### 9.2 Resolve the §3 vs. §6 "Gapless / Gapped" Self-Contradiction and Complete the Second-Tier Table — `[done 2026-11-26]`
- **Location:** `docs/09-eigensolvers.md`, §6 (`## 6. The second tier: does the method scale?`, lines 189–210).
- **Diagnosis:** (a) Line 202–203 states *"which is the area law at work: the ground state of a gapped chain is compressible"*, directly contradicting §3 line 111 (*"Both chains are gapless in the thermodynamic limit"*). (b) The second-tier table at $N=16, 20$ gives only DMRG energies without the matrix-free sparse Lanczos reference in the $S^z=0$ sector ($\dim = \binom{N}{N/2} = 12\,870$ at $N=16$, $184\,756$ at $N=20$), without energy errors, and without the gap $\lambda_2-\lambda_1$ or trapezoid condition number $\kappa_2 = 1 + c\Delta E$ required by `PROJECT.md` §4 (lines 919–929).
- **Concrete Fix:**
  1. Correct lines 201–204 to state that although the 1D spin-$1/2$ Heisenberg chain is *gapless* (with logarithmic entanglement growth $S\sim \frac16\ln N$ for open boundaries rather than strict area-law saturation), at $N=16$–$20$ that logarithmic growth remains modest enough that $\chi\approx 43$–$52$ captures the state to `cutoff = 1e-12`.
  2. Add the exact $S^z=0$ sparse-Lanczos reference energy column, the energy difference $|E_{\mathrm{DMRG}}-E_{\mathrm{ref}}|$, and the resulting $\Delta E = (N-1)/4 - E_0$ and $\kappa_2(\Delta\tau=1, 10)$ columns to the §6 table.
  3. Remove the fourth-wall phrase *"The review plan originally reserved a section..."* at the start of §5 (line 176), starting directly with *"DMRG is sometimes described in the literature as 'Davidson on the MPS manifold'..."*.

---

### Chapter 10 (`docs/10-krylov-exponentiation.md`, Option A $\to$ Ch. 11 `docs/11-krylov-exponentiation.md`) — **[RESOLVED 2026-11-26]**

#### 10.1 Separate 1-Site and 2-Site TDVP Cleanly in §2 / Algorithm 10.1 and Explain Reverse-Step Error Amplification — `[done 2026-11-26]`
- **Location:** `docs/10-krylov-exponentiation.md`, §2 and §2.1 (lines 92–144) and §3 (lines 164–173).
- **Diagnosis:** (a) §2 and Algorithm 10.1 conflate 1-site TDVP (`nsite=1`) and 2-site TDVP (`nsite=2`): Algorithm 10.1 evolves a *two-site* block forward, splits by truncated SVD, and evolves a bond tensor backwards, claiming this makes "the one-site scheme" consistent. In reality (`sweep_update.jl:263-330`), **both** schemes run a backward step when `reverse_step=true`:
  - **One-site TDVP (`nsite = 1`)** evolves the 1-site tensor $A_i$ forward by $e^{-\Delta\tau H_{\mathrm{eff}}^{(1)}(i)}$, shifts the gauge by QR ($A_i = Q_i C_i$, **no SVD truncation, bond dimension $\chi$ fixed**), and evolves the 0-site bond matrix $C_i$ backwards by $e^{+\Delta\tau H_{\mathrm{eff}}^{(0)}(i)}$.
  - **Two-site TDVP (`nsite = 2`)** evolves the 2-site tensor $\theta_{i,i+1}$ forward by $e^{-\Delta\tau H_{\mathrm{eff}}^{(2)}(i,i+1)}$, splits $\theta_{i,i+1} \approx U_i (S V_{i+1}^*)$ by **truncated SVD** (adapting $\chi$ up to `maxdim` at `cutoff`), and at interior bonds evolves the 1-site tensor $A_{i+1}$ backwards by $e^{+\Delta\tau H_{\mathrm{eff}}^{(1)}(i+1)}$.
  (b) Neither §2 nor §3 explains the two distinct consequences of the backward operator $e^{+\Delta\tau H_{\mathrm{eff}}}$ in imaginary time:
  1. When `reverse_step = false`, the $N-1$ overlapping bond evolutions are never subtracted from the $N$ site evolutions, so a single sweep integrates $\sim N\Delta\tau$ instead of $\Delta\tau$ and grows the state norm by $e^{+(N-1)\Delta\tau|E_0|}$ (explaining the $1.2\times 10^{10}$ explosion in §3 Table 1).
  2. When `reverse_step = true` in **2-site TDVP with active truncation**, the forward step is followed by SVD truncation before the backward step $e^{+\Delta\tau H_{\mathrm{eff}}^{(1)}}$ runs. Because $e^{+\Delta\tau H_{\mathrm{eff}}^{(1)}}$ is an exponentially *amplifying* map on high-energy modes (scaling up to $e^{+\Delta\tau\lambda_{\max}}$), it only cancels the forward step cleanly if the intermediate truncation committed negligible error; any high-energy truncation residual is amplified rather than damped (`PROJECT.md` lines 957–964).
- **Concrete Fix:** Rewrite §2 and Algorithm 10.1 to state the 1-site (`QR`, fixed $\chi$, 1-site forward / 0-site backward) and 2-site (`SVD`, adaptive $\chi$, 2-site forward / 1-site backward) loops accurately side by side, and add both the `reverse_step=false` over-integration explanation and the `reverse_step=true` truncation-amplification bound $\|e^{+\Delta\tau H_{\mathrm{eff}}}\delta\psi_{\mathrm{trunc}}\| \le e^{+\Delta\tau\lambda_{\max}}\|\delta\psi_{\mathrm{trunc}}\|$.

#### 10.2 Explain `normcutoff` in §5 and Add the Hermitian Quadrature Bound & Two-Level Example in §1 — `[done 2026-11-26]`
- **Location:** `docs/10-krylov-exponentiation.md`, §1 (lines 38–52) and §5 (lines 190–205).
- **Diagnosis:** §5 mentions `normcutoff = 1e-7` without explaining what it discards (`PROJECT.md` line 953), and §1 omits the Hermitian Lanczos/Gauss-quadrature superlinear error bound and the two-level Hamiltonian demonstration (`PROJECT.md` lines 948–949, 972–973).
- **Concrete Fix:**
  - In §5 (line 201), add: *"`normcutoff = 1e-7` (`applyexp.jl:33-43, 84-90`) is the happy-breakdown threshold on the Lanczos residual vector: when the norm $\beta_j = \|w_j\|_2$ of the newly orthogonalised Krylov direction falls below `normcutoff`, `applyexp` discards that direction and terminates the Krylov expansion early on the invariant subspace."*
  - In §1 (after Eq. 2), state the Hermitian Lanczos exponential bound $\|e^{-\Delta\tau\hat H}b - V_k e^{-\Delta\tau T_k}V_k^*b\|_2 / \|b\|_2 \le 2\,e^{-(\Delta\tau\Delta E)/4}\bigl(e\,\Delta\tau\Delta E/(4k)\bigr)^k$ for $k\ge \tfrac12\Delta\tau\Delta E$ (Hochbruck–Lubich 1997) and add the 2-level Hamiltonian table ($k=2,3$).

---

### Chapter 11 (`docs/11-synthesis.md`, Option A $\to$ Ch. 12 `docs/12-synthesis.md`) — **[RESOLVED 2026-11-26]**

#### 11.1 Add Explicit Cost Models and Solver-Selection Decision Table Keyed to Table 2.4 — `[done 2026-11-26]`
- **Location:** `docs/11-synthesis.md`, §1 (lines 24–40) and new §4.1 (after line 114).
- **Diagnosis:** Chapter 11 contains zero cost models (`PROJECT.md` lines 1000–1001 & Exit Criterion 2 line 1024) and replaces the required Table 2.4 decision table with two short paragraphs.
- **Concrete Fix:**
  1. Expand §1 to include the complete **Solver-Selection Decision Table** keyed to Table 2.4 across the three propagation paths (**Trapezoid `[1/1]` Padé + HPD sweep**, **Gauss–Legendre `[p/p]` Padé + Non-normal stage sweep**, and **TDVP local polynomial Krylov exponentiation**), listing operator class, spectrum, definiteness/normality, admissible Krylov method (CG vs. GMRES vs. Lanczos `exponentiate`), time-discretisation order ($O(\Delta\tau^2)$ vs. $O(h^{2p})$ vs. splitting order), stiff-mode limit ($R_1(\infty)=-1$, $R_p(\infty)=(-1)^p$, $e^{-\infty}=0$), and binding error knob.
  2. Add a dedicated section `## 5. Cost models` (renumbering §§5–8 to §§6–9) stating and comparing the per-step computational cost of each path:
     - **Dense reference ($N\le 12$, $M=d^N$):** Householder QR $4M^3/3$ flops; Cholesky $M^3/3$ flops (HPD trapezoid); dense matrix exponential / diagonalisation $O(M^3)$ flops.
     - **Two-site DMRG `linsolve` (Trapezoid, $N$ sites, bond dim $\chi$, MPO dim $w$):**
       $$
       \text{Cost}_{\mathrm{trap}} = N_{\mathrm{sweeps}}(N-1)\Bigl[k_{\mathrm{GMRES}}\,O(\chi^3 d^2 w + \chi^2 d^3 w^2) + O(k_{\mathrm{GMRES}}^2 \chi^2 d^2) + O(\chi^3 d^3)_{\mathrm{SVD}}\Bigr],
       $$
       plus one pre-solve MPO apply and truncation for `trapezoid_rhs`. With `nsweeps = 1, krylovdim = 10`, the SVD ($O(\chi^3 d^3)$) and the 10 local matvecs share the cost at large `maxdim`. Switching from GMRES to CG removes the $O(k^2\chi^2 d^2)$ full-basis orthogonalisation and cuts local vector storage from $k$ tensors to $4$.
     - **Two-site DMRG `linsolve` (Gauss–Legendre stage system, $p$ stages):** Same sweep structure over $N$ bonds, but with the $p$-dimensional stage site increasing effective bond dimensions by up to $p$, `nsweeps = 10`, and `krylovdim = 30` ($\sim 30\times$ more local Krylov matvecs per physical step than trapezoid, offset by taking larger steps $h$ at order $2p=8$).
     - **Two-site TDVP (`nsite = 2, reverse_step = true`):** One sweep per step $\Delta\tau$, with each bond running one forward 2-site Lanczos `exponentiate` ($k_{\mathrm{exp}}$ matvecs, short 3-term recurrence), one truncated SVD, and one backward 1-site Lanczos `exponentiate`.

#### 11.2 Add the Unified 6-Site Heisenberg Three-Path Benchmark, Complete the Error Budget ($\Delta\tau=0.1$ vs. $1.0$), and Add `## Checks` — `[done 2026-11-26]`
- **Location:** `docs/11-synthesis.md`, §4 (lines 84–114) and new `## Checks` section before `## Conclusion`.
- **Diagnosis:** (a) §4's error budget omits pre-solve right-hand-side truncation (`trapezoid_rhs`) and time-discretisation / stiff-mode $R_s(z)$ error, and does not compare where the dominant error sits at $\Delta\tau=0.1$ versus $\Delta\tau=1.0$ (`PROJECT.md` lines 996–999). (b) The chapter lacks the required 6-site Heisenberg benchmark table comparing trapezoid, Gauss–Legendre stage ($p=4$), and TDVP/exponentiation across state error, energy error, direct residual, matvec count, and wall time (`PROJECT.md` lines 1016–1019).
- **Concrete Fix:**
  1. Add two rows to the §4 Error Budget table: **RHS formation truncation** (`trapezoid_rhs`, amplitude scale $\sqrt{\texttt{cutoff}}=10^{-5}$ before the solve) and **Time-step discretisation / stiff-mode tail** ($O(\Delta\tau^2)$ for trapezoid with $g(\infty)=-1$; $O(h^{2p})$ for $p$-stage Gauss–Legendre with $R_p(\infty)=(-1)^p$), and add a paragraph comparing the dominant term at $\Delta\tau=0.1$ (where bond truncation $\chi$ / $\sqrt{\texttt{cutoff}}$ dominates) versus $\Delta\tau=1.0$ (where trapezoid time-discretisation error and undamped stiff modes $z>2$ overtake the truncation floor unless the $p=4$ stage solver or substepped TDVP is used).
  2. Add `## 6. Worked benchmark: one system through all three paths` presenting the 6-site Heisenberg comparison table (Trapezoid vs. $p=4$ Gauss–Legendre Stage vs. 2-site TDVP vs. dense exact $e^{-\Delta\tau\hat H}$ at $\Delta\tau=0.1$ and $\Delta\tau=1.0$: state error, energy error, direct residual $\|b-\hat Ax\|_2$, total local matvecs, and dominant error source), backed by a `## Checks` block referencing the synthesis verification output.
