---
title: "Cold-read backlog — actionable items from Cold_Read_Audit.md"
type: review-backlog
status: closed
date: 2026-11-02
source: "[[reviews/archive/Cold_Read_Audit.md]]"
scope: "chapters 1–11; recorded only, no text changed yet"
---

# Cold-read backlog

Actionable items extracted from [[reviews/archive/Cold_Read_Audit.md]], one per line, with a
stable id. **Nothing in this file is a finding of its own**: each row points at
an audit item, and the `V` column records whether this session re-checked the
claim in the text (`✓` verified here, `○` as reported by the audit, `~` partly
verified — the audit's wording was imprecise).

**Rules for the writing pass.**

1. Work one chapter at a time; tick `status` as items land.
2. Keep the id when editing, so the audit and the backlog stay traceable.
3. Do not touch a chapter for an item whose `V` is `○` without looking at the
   line yourself first — at least one audit item (`CR-10.2`) describes the
   defect imprecisely.
4. The "do not rewrite" list in §4 is binding: those passages already carry the
   chapter's argument.
5. **SR precedence for Part I:** for chapters with open substantive rewrites or
   expansions in [[reviews/readiness-audit-SR.md]] (`docs/01`, `docs/03`,
   `docs/04`, `docs/05`), execute the SR content revision **first** and treat
   overlapping cold-read items here as superseded until the rewrite lands.

Severity follows the audit: **A** = factual/referential defect or
reimplementation blocker; **B** = ambiguity that forces a guess; **C** =
consistency/polish.

---

## 1. Cross-cutting items

| id | sev | item | where | fix principle | V | status |
|---|---|---|---|---|---|---|
| X-1 | B | Symbols inherited without a pointer: $c,s,d,\chi,P_i,H_{\rm eff},P_x$ | 06:35, 07:58, 08:30/43, 09:180/33, 10:73/86, 11:23 | one inheritance clause at first use: "with $c=\Delta\tau/2$, shift $s$, physical dimension $d$, bond dimension $\chi$ (Ch. 6 Eq. 1; Ch. 7 Eq. 5)" | ✓ | done 2026-11-26 |
| X-2 | A | Letter collisions: Ch. 3 $R,V,\Theta,\Lambda$; Ch. 9 $\kappa$ (gap ratio); Ch. 2 $\varepsilon$ (unit roundoff vs coefficient); Ch. 6 $c$ ($\Delta\tau/2$) vs $c_i$ (stage values) vs $c_0$ | 03:78/196, 03:117/186/288, 03:190/245, 03:35/51, 09:95, 02:123/353, 06:35/49/289 | rename one side: $R_{\rm res}$, $V_{\rm sub}$, $\gamma$ for the gap ratio, $\epsilon$ for the coefficient, $u_0$ or $\sigma_0$ for the endpoint weight | ✓ | done 2026-11-26 (Ch. 10 $\gamma$ completed) |
| X-3 | B | Checks sections of Ch. 7–10 give a command and transcript but no seed or package versions | 07:287, 08:233, 09:228, 10:251 | one line each: "Julia 1.13.2, ITensors 0.9.32, ITensorMPS 0.4.2, KrylovKit 0.10.4, seed 20261029" | ✓ | done 2026-11-26 |
| X-4 | B | Ch. 1 has no Checks section; its 50×50 values are Trefethen–Bau's, not this review's | 01:485–493 | add a provenance sentence, not a script | ✓ | done 2026-11-21 |
| X-5 | C | Claims whose confidence exceeds the measurement | see §3 per chapter | weaken the verb, not the mathematics | ✓ | done 2026-11-26 |
| X-6 | A | Literal TAB inside LaTeX: `$2.8<TAB>imes10^{-6}$` | 09:150 | replace with `\times`; move the two energy errors into the table | ✓ | done 2026-11-02 |
| X-7 | A | Pointer sweep: five wrong section/equation references | 06:119, 09:43–45, 10:46, 11:51, 11:52 | see the per-chapter rows | ✓ | done 2026-11-02 |

---

## 2. Per-chapter items

### Chapter 1 — `docs/01-qr-householder.md`

| id | sev | line | item | fix principle | V | status |
|---|---|---|---|---|---|---|
| CR-1.1 | A | 32 | Bridge clause introduces $a_0,a_1,c,s,\Delta\tau,E_0$ in one sentence; $c,\Delta\tau,E_0$ never defined | define $c=\Delta\tau/2$, $s$ = shift, $E_0$ = ground energy; point to Ch. 6 Eq. (1) | ✓ | done 2026-11-21 |
| CR-1.2 | B | 34–36 | "the textbook algorithm is QR, and Cholesky is cheaper when HPD" — why QR is *the* algorithm for an HPD matrix is left implicit | "for a general dense $A$; when $A$ is HPD, Cholesky is cheaper" | ✓ | done 2026-11-21 |
| CR-1.3 | C | 138–139 | "the coefficients come from the original $a_j$" — input column or running residual? | name CGS vs MGS explicitly | ✓ | done 2026-11-21 |
| CR-1.4 | C | 496 | "their product is exact" when the error is $1.4\times10^{-15}$ | "exact to working precision" | ✓ | done 2026-11-21 |
| CR-1.5 | C | 574 | "the Householder lesson survives structurally" — the lesson is never named | name it: implicit $Q$, orthonormal local updates | ✓ | done 2026-11-21 |
| CR-1.6 | B | — | No Checks section; no command or transcript | provenance note (X-4) | ✓ | done 2026-11-21 |

### Chapter 2 — `docs/02-svd.md`

| id | sev | line | item | fix principle | V | status |
|---|---|---|---|---|---|---|
| CR-2.1 | C | 102–103 | "the determinant of the surviving block is 15" — "surviving block" undefined, 15 asserted | show the $2\times2$ nonzero block of $A^*A$, or name it | ✓ | done 2026-11-21 |
| CR-2.2 | C | 121–122 | "the relative errors are $2.0\times10^{-16}$ and $1.1\times10^{-15}$" — relative to what norm | state $\|\Delta\sigma\|/\sigma$ | ✓ | done 2026-11-21 |
| CR-2.3 | B | 134–135 | Mixes $y$ (left null vector) with $u_3$ | use one symbol | ✓ | done 2026-11-21 |
| CR-2.4 | B | 212–217 | $N$ never defined; "the constant is the number of cuts minus one" does not match the $\sqrt{N-1}$ bound | define $N$ (number of sites/cuts) and reconcile the two statements | ✓ | done 2026-11-21 |
| CR-2.5 | C | 343 | "the weights `P` are squared singular values" — ambiguous between $\sigma$ and discarded weight | say "the entries of `P` are $\sigma_i^2$, so a weight cutoff is an amplitude cutoff of $\sqrt{\text{cutoff}}$" | ✓ | done 2026-11-21 |
| CR-2.6 | C | 366–367 | "exactly $\sqrt{\texttt{cutoff}}$" ignores the $\le$ comparison in the code | "at most $\sqrt{\text{cutoff}}$" | ✓ | done 2026-11-21 |
| CR-2.7 | B | 414–420 | The 60-tensor sweep names alternating least squares but not its settings (12 starts, 60 sweeps, random init) | one sentence with the settings | ✓ | done 2026-11-21 |
| CR-2.8 | C | 123 vs 353 | $\varepsilon$ used for unit roundoff and for a state coefficient | rename (X-2) | ✓ | done 2026-11-21 |

### Chapter 3 (Option A $\to$ Ch. 4) — `docs/04-hermitian.md` *(formerly `03-hermitian.md`)*

| id | sev | line | item | fix principle | V | status |
|---|---|---|---|---|---|---|
| CR-3.1 | A | 78/196, 117/186/288, 190/245, 35/51 | Four collisions: $R$ (Rayleigh quotient / residual matrix), $V$ (subspace / matrix / product basis), $\Theta$ (compression / principal angles), $\Lambda$ (diagonal matrix / spectrum) | rename one side of each (X-2) | ✓ | done 2026-11-21 |
| CR-3.2 | B | 160 | Interlacing is proved for deleting a row/column, then used for an arbitrary subspace | "the same argument for arbitrary orthonormal $V$" + one-line dimension count | ✓ | done 2026-11-21 |
| CR-3.3 | B | 117–119 | "this is (5) with $S\subset V$" is shorthand, not an application | apply max–min inside $V$ explicitly | ✓ | done 2026-11-21 |
| CR-3.4 | C | 154–155 | "the printed middle value is 1.0000000000000004" — which chain? | name the chain | ✓ | done 2026-11-21 |
| CR-3.5 | C | 372–373 | "the bound is $1.6\times10^{-6}$ for $\varepsilon=10^{-4}$ ($\kappa=100$)" — $\kappa\|E\|=10^{-6}$; the factor 1.6 is unexplained | print & state measured $\|E\|_2=1.64\times 10^{-8}$ | ✓ | done 2026-11-21 |
| CR-3.6 | C | 281–282 | "the field of values' eigenvalue hull" — not a standard object | say "the convex hull of the spectrum" | ✓ | done 2026-11-21 |
| CR-3.7 | C | 338 | $\kappa(x)$ described as "how far $\lambda$ is from a multiple eigenvalue" | it measures eigenvector conditioning, not distance | ✓ | done 2026-11-21 |
| CR-3.8 | C | 388 | $V,S,h,s$ of the stage block appear with no forward pointer | name the stage block as a Ch. 7 reference | ✓ | done 2026-11-21 |

### Chapter 4 (Option A $\to$ Ch. 3) — `docs/03-conditioning.md` *(formerly `04-conditioning.md`)*

| id | sev | line | item | fix principle | V | status |
|---|---|---|---|---|---|---|
| CR-4.1 | C | 40–41 | "the norm of $b\mapsto x=A^{-1}b$ relative to the norm of $b\mapsto Ax$" — the maps are inverses; the ratio is hard to parse | "the largest ratio of relative output error to relative input error for the solve" | ✓ | done 2026-11-21 |
| CR-4.2 | C | 65–66 | The eigenvalue interval assumes $\lambda\ge E_0$ without saying so | state it | ✓ | done 2026-11-21 |
| CR-4.3 | C | 83–84 | "in this normalisation" — never named | name it ($\Delta E/N\to\ln2$) and fix gapless vs. gapped error | ✓ | done 2026-11-21 |
| CR-4.4 | B | 192–193 | "the correction is computed from a residual at the noise level" contradicts the 256-bit-residual experiment just below | "in working precision the residual is at the noise level; even with an exact residual the error stops at $\kappa\varepsilon$" | ✓ | done 2026-11-02 |
| CR-4.5 | C | 269 | "$\kappa$ is a worst case over $b$" — $\kappa$ is a matrix property | "the bound is worst case over $b$" | ✓ | done 2026-11-21 |
| CR-4.6 | C | 168–170 | "$\sqrt\varepsilon$-ish" | quote the measured ratio ($0.14\sqrt{\varepsilon_{\mathrm{mach}}}$) | ✓ | done 2026-11-21 |
| CR-4.7 | C | 201, 236, 237 | `SPD` expanded only at 236; $\xi$ undefined | expand at first use; define $\xi$ | ✓ | done 2026-11-21 |

### Chapter 5 — `docs/05-krylov.md`

| id | sev | line | item | fix principle | V | status |
|---|---|---|---|---|---|---|
| CR-5.1 | C | 97–101 | "much smaller than $\kappa(A)$" is stronger than Ch. 7's $\kappa_{\rm loc}\le\kappa$ | "$\kappa(H_k)\le\kappa(A)$ (Ch. 4 Eq. 8), often strictly smaller; distinct from $A_{\mathrm{loc}}$ (Ch. 8)" | ✓ | done 2026-11-21 |
| CR-5.2 | C | 143–145 | "monotone only in exact arithmetic" — also needs no restart | clarify restarted exact-arithmetic GMRES is monotone non-increasing (plateau stagnation, not growth) | ✓ | done 2026-11-21 |
| CR-5.3 | B | 268–270 | "doubling $\kappa$ by a factor of $10^2$" is self-contradictory | "increasing $\kappa$ from $10^2$ to $10^4$" | ✓ | done 2026-11-02 |
| CR-5.4 | C | 419–421 | "(5) with the field of values in place of the spectrum" — not literally the same bound | formal Eisenstat–Elman–Schultz & $\Lambda_\varepsilon(A)$ contour bounds | ✓ | done 2026-11-21 |
| CR-5.5 | C | 321–325 | "the same mechanism produces genuine stagnation" — asserted | tabulate measured $\kappa=10^{10}$ values and clarify $A$-norm vs. Euclidean residual | ✓ | done 2026-11-21 |
| CR-5.6 | C | 160, 209, 405 | $\mathcal P_{k-1}$, $\Lambda(A)$, $\gamma_{j+1}$, $J_8(1)$, `krylovdim`/`maxiter`/`info.numiter` undefined or only named | define at first use; use $\sigma(A)$ consistently | ✓ | done 2026-11-21 |

### Chapter 6 — `docs/06-time-step-systems.md`

| id | sev | line | item | fix principle | V | status |
|---|---|---|---|---|---|---|
| CR-6.1 | A | 46–49 | The stage system (2) is stated without $P_{m-1}$ (Legendre polynomial) or the collocation condition; a cold reader cannot rebuild $V$ and $S$ | one sentence: $P_{m-1}$ is the Legendre polynomial, $V_{i,m}=P_{m-1}(x_i)$, and the collocation condition that produces (2) | ✓ | done 2026-11-05 |
| CR-6.2 | A | 119 | "Chapter 4, §3" — the $\kappa$ table is Ch. 4 §1 | → §1 | ✓ | done 2026-11-02 |
| CR-6.3 | B | 170 | Caption says 4-site chain, $E[\psi]=0.04$; the table has $N=6$ rows and $E[\psi]=0.041$ | fix the caption or split the table | ✓ | done 2026-11-05 |
| CR-6.4 | B | 309 | "$O(\sqrt\kappa\log)$ iterations like CG" — missing $1/\varepsilon$; not a general HPD statement | add $1/\varepsilon$ and the SPD caveat | ✓ | done 2026-11-05 |
| CR-6.5 | C | 89–91 | "decay only as $1-4/z$ per step" — $1-4/z$ is an asymptotic for $\|g\|$ | "$\|g(z)\|\approx1-4/z$" | ✓ | done 2026-11-05 |
| CR-6.6 | C | 47, 289, 149 | Relation of $h$ to $\Delta\tau$ unstated; $c_0$ undefined; `METTS` unexplained | one clause each | ✓ | done 2026-11-05 |
| CR-6.7 | A | 6 | The Padé ratio in (6) was inverted: $R_s=P_s(z)/P_s(-z)$ gave $1/g$ at $s=1$ | $P_s$ has positive coefficients, so $R_s(z)=P_s(-z)/P_s(z)$; §9 of `checks/06-time-step.jl` compares both against the determinant form | ✓ | done 2026-11-06 |
| CR-6.8 | A | 3 | The shift diagnosis was backwards: "s > E₀ amplifies hard modes", "s ≤ E₀ is safe" | rewrite around dominance: the ground mode must decay least; the guaranteed window is $E_0\le s<E_0+2/\Delta\tau$; $s<E_0$ fails once $h\Delta E\gtrsim2$; the Rayleigh quotient leaves the window only at the top | ✓ | done 2026-11-06 |
| CR-6.9 | A | 4 | "indefinite for every mode once $h$ is large enough" fails at $\lambda=s$, where the block is $V$; the comparison column was the unscaled $\hat H-E_0$ ($\kappa=3.37$) | tie the $h$-dependence to $\lambda-s$; compare with the trapezoid operator at the same $h$, $\kappa=1+\frac h2\Delta E=6.915$ | ✓ | done 2026-11-06 |
| CR-6.10 | B | 4 | The indefinite symmetric part was presented as a property of the method | show it is a coordinate statement: algebraic stability $BA+A^{\mathsf T}B=bb^{\mathsf T}$ gives $\operatorname{Sym}\hat K=1+\frac h2\hat c\hat c^{\mathsf T}\otimes(\hat H-s)$ after a diagonal stage-leg scaling, range $[1,6.915]$, $\kappa$ 8.2 vs 23.2; note the truncation metric is what makes it non-free | ✓ | done 2026-11-06 |
| CR-6.11 | B | 5 | "each doubling of $p$ costs ×13" — the factor is per *two* added stages; $\kappa(U)\approx e^{1.3p}$, so $p=4\to8$ is ×178 | restate; keep the table | ✓ | done 2026-11-06 |
| CR-6.12 | B | 4, 15 | $Q$ defined twice as $SV^{-1}$ and $V^{-1}S$, which differ by a similarity with condition up to $\kappa(V)^2$ | $Q=SV^{-1}=2A$ once; the factorised form uses $\tilde Q=V^{-1}S$ and the table is labelled for $\tilde Q$ | ✓ | done 2026-11-06 |
| CR-6.13 | C | 57–68 | The collocation paragraph called the degree-$(p-1)$ derivative polynomial the state, overloaded $\psi'$, and mixed $x$ with $\theta$ in the tableau derivation | state is $u$ of degree $p$, derivative is $q=\sum c_mP_{m-1}$; panel coordinates $x$ in §1.1, $\theta=(x+1)/2$ only in the dictionary and node table | ✓ | done 2026-11-06 |
| CR-6.14 | C | 161–180, 386 | The Dahlquist stability barrier was called "the structural reason" for a one-step method, which is weak for a real spectrum; "gapped chain" misdescribes the Heisenberg chain | keep the barrier as what forbids order $>2$ from multistep; give the practical reasons (self-starting, no MPS history); $\Delta E\propto N$ does not need a gap | ✓ | done 2026-11-06 |
| CR-6.15 | C | §1.2, §7, §6 | Missing: requested-versus-achieved tolerance under `maxiter=1`; the $h\Delta E$ reconstruction amplification; BiCGStab's existence; the $\psi'=2\chi-\psi$ shortcut; the Néel-state caveat on the shift table | one paragraph each; remove the Chapter 10 TDVP comparison, which does not bear on $R_s$ | ✓ | done 2026-11-06 |

### Chapter 7 (Option A $\to$ Ch. 8) — `docs/08-mps-geometry.md`

| id | sev | line | item | fix principle | V | status |
|---|---|---|---|---|---|---|
| CR-7.1 | B | 95–96 | "solves a linear system in the tangent space" — the free object is the two-site tensor; tangent space and two-site block are not distinguished | distinguish once, then keep the terms | ✓ | done 2026-11-26 |
| CR-7.2 | B | 82–84 | Heading "Well-posedness" but the pencil *is* well-posed; the claim is about interpretation | rename to "What the matrix means" | ✓ | done 2026-11-26 |
| CR-7.3 | B | 58, 148, 251, 152–154 | $d$, `ProjMPO`/`ProjMPS`, `maxtruncerr`, `maxdim`/`cutoff`/`nsweeps` used before definition | define at first use | ✓ | done 2026-11-26 |
| CR-7.4 | B | 192–194 | "cannot be harder than the global problem" — "harder" silently means $\kappa$ | say "cannot have a larger condition number" | ✓ | done 2026-11-26 |
| CR-7.5 | C | 243–245 | "under-solving is harmless until …" — "harmless" is not measured | "changes the result by less than the truncation error, measured in Ch. 9 §5" | ✓ | done 2026-11-26 |
| CR-7.6 | B | 287 | Checks section: command but no seed/version | X-3 | ✓ | done 2026-11-26 |

### Chapter 8 (Option A $\to$ Ch. 9) — `docs/09-dmrg-linsolve.md`

| id | sev | line | item | fix principle | V | status |
|---|---|---|---|---|---|---|
| CR-8.1 | B | 119–121 | "additional sweeps change nothing at the $10^{-7}$ level" — the table shows $1.44\times10^{-4}$ to all digits | "to all digits shown ($1.44\times10^{-4}$)" | ✓ | done 2026-11-26 |
| CR-8.2 | C | 121–124 | "the diagonal part of $\hat A$ dominates" — undefined for an MPO | drop undefined diagonal mechanism | ✓ | done 2026-11-26 |
| CR-8.3 | B | 34–35 | "MPS of bond dimension $\chi$" gives $x$ and $b$ the same $\chi$, but §7 measures $\chi_x=40$ vs $\chi_b=32$ | "$\chi_b$ for $b$; the solution's $\chi_x$ is measured in §7" | ✓ | done 2026-11-26 |
| CR-8.4 | C | 73–75 | "driven to machine precision" assumes an $O(1)$ right-hand side | state $O(1)$ RHS assumption | ✓ | done 2026-11-26 |
| CR-8.5 | C | 195–198 | "each application of $\hat A^{-1}$ costs a factor $w$" — asserted | mark as heuristic estimate | ✓ | done 2026-11-26 |
| CR-8.6 | B | 233 | Checks: no seed/version; $P_i$, $A$-norm, $x_*$, $d$ undefined | X-1, X-3 | ✓ | done 2026-11-26 |

### Chapter 9 (Option A $\to$ Ch. 10) — `docs/10-eigensolvers.md`

| id | sev | line | item | fix principle | V | status |
|---|---|---|---|---|---|---|
| CR-9.1 | A | 43–45 | "interlace … (Chapter 3, Eq. 7)" — Eq. (7) is the compression; interlacing is Eq. (6) | → Eq. (6) | ✓ | done 2026-11-02 |
| CR-9.2 | A | 150 | Literal TAB inside the LaTeX; the two energy errors also sit in a parenthetical | `\times`; move into the table | ✓ | done 2026-11-02 |
| CR-9.3 | A | 166–168 | "three to four orders of magnitude below the variance floor" — $\varepsilon$ vs $\sqrt\varepsilon$ is about eight | "about eight orders" | ✓ | done 2026-11-02 |
| CR-9.4 | B | 95 | $\kappa$ used for a gap ratio | $\gamma$ (X-2) | ✓ | done 2026-11-26 |
| CR-9.5 | B | 152–155 | "a state whose energy error is $4\times10^{-15}$" is not in the table | measured in §4 table (`4.44e-15`) | ✓ | done 2026-11-26 |
| CR-9.6 | C | 45–48 | "best approximations available" — in which norm? Stationarity asserted then used as definition | name $R$-norm; flag stationarity assumption | ✓ | done 2026-11-26 |
| CR-9.7 | C | 27/50, 33, 90, 122, 192, 201 | $H$ vs $\hat H$; $P$; $\lambda_1^{(k)}$; $E[\psi]$; $\chi$, $d$; "area law" | define at first use; fix area law | ✓ | done 2026-11-26 |

### Chapter 10 (Option A $\to$ Ch. 11) — `docs/11-krylov-exponentiation.md`

| id | sev | line | item | fix principle | V | status |
|---|---|---|---|---|---|---|
| CR-10.1 | A | 100–102 vs 113 | Sign convention conflict: 100–102 says the reverse step is $e^{+\Delta\tau H_{\rm eff}}$, Algorithm 10.1 writes the forward step as $e^{\Delta\tau H_{\rm eff}}$, and (1) has $A=-(\hat H-s)$ | define $A_{\rm eff}=P^*\hat A P$ once and use $e^{\pm\Delta\tau H_{\rm eff}}$ consistently | ✓ | done 2026-11-02 |
| CR-10.2 | B | 46 | "the '$\exp$' row of the $f(A)b$ table of Chapter 5, §3" — Ch. 5 §3 has a table of exponential errors by $k$ (rows are $k$), not an $f(A)b$ row | "the exponential error table in Chapter 5, §3" | ✓ | done 2026-11-02 |
| CR-10.3 | C | 47 | "a polynomial approximation of degree $k$" | degree $k-1$ | ✓ | done 2026-11-02 |
| CR-10.4 | B | 153–154 | "no visible time-discretisation error in this setting" — the setting is $\chi=8$, a full Hilbert space | say what the setting proves and what it does not | ✓ | done 2026-11-26 |
| CR-10.5 | B | 210–215 | "for the settings of the source project" — the measurements are not at `maxdim = 200` | say "at the tested $\chi$" | ✓ | done 2026-11-26 |
| CR-10.6 | C | 33, 40, 73, 86, 129, 167 | $s$, $V_k$, $P_x$, $H_{\rm eff}$, $\chi$, $\tau$ undefined or inherited without a pointer | X-1 | ✓ | done 2026-11-26 |

### Chapter 11 (Option A $\to$ Ch. 12) — `docs/12-synthesis.md`

| id | sev | line | item | fix principle | V | status |
|---|---|---|---|---|---|---|
| CR-11.1 | A | 15–17 vs 35–36 | Internal contradiction: "never by the tolerance of the inner solver" vs "the solver now has a real chance of being the bottleneck" | split by branch: trapezoid — truncation/operator; stage — solver can matter | ✓ | done 2026-11-02 |
| CR-11.2 | A | 51 | Row 8 cites "Ch. 7 §5" for stale caches; caches are §6 | → Ch. 8 §7 | ✓ | done 2026-11-02 |
| CR-11.3 | A | 52 | Row 9 cites "Ch. 7 §3" for the raw-basis measurement; it is §4 | → Ch. 8 §4 | ✓ | done 2026-11-02 |
| CR-11.4 | B | 116 | "$\kappa=2$–$40$ over the tested range" — the tables show 2.18–26.6; 40 is $c\Delta E$ | cite measured safe-shift range | ✓ | done 2026-11-26 |
| CR-11.5 | B | 131–133 | "the truncation error is monotone in $\chi$" — Ch. 8 measures total error vs `maxdim` | "the total error falls monotonically with `maxdim`" | ✓ | done 2026-11-26 |
| CR-11.6 | B | 40 | "Each row is a way the stack can return a wrong answer that looks right" — rows 2 and 10 are not wrong answers | "each row is a way the stack can mislead the user" | ✓ | done 2026-11-26 |
| CR-11.7 | C | 92 | "below 1% of the total" — Ch. 8 states no such figure | qualified to converged `krylovdim` | ✓ | done 2026-11-26 |
| CR-11.8 | C | 104 | "The terms do not add — they compete" vs Ch. 10 Eq. (4), which is a sum | "they do not simply add: the largest hides the others" | ✓ | done 2026-11-26 |
| CR-11.9 | B | 167–168 | "every quantitative claim … reproducible" — Ch. 7–10 lack seeds/versions | X-3 + `checks/12-synthesis.jl` | ✓ | done 2026-11-26 |

---

## 3. Order of work

**Progress.** 2026-11-02 — the eight global items are done in the text
(`X-6`, `X-7`, `CR-4.4`, `CR-5.3`, `CR-6.2`, `CR-9.1`–`CR-9.3`,
`CR-10.1`–`CR-10.3`, `CR-11.1`–`CR-11.3`); the table rows above carry
`done 2026-11-02`. No chapter was re-run — none of these edits touches a
number, only a pointer, a symbol or a sentence.

1. **Global sweep first** (one short pass, no chapter rewriting): X-6 (TAB),
   X-7 (five pointers), CR-11.1 (contradiction), CR-9.3, CR-10.1 (sign
   convention), CR-5.3, CR-4.4. These are single-sentence edits that any later
   pass would otherwise have to re-check.
2. **Then by chapter, worst first**: 9 → 11 → 10 → 6 → 7 → 8 → 3 → 1 → 2 → 4 → 5.
   Chapters 4 and 5 are already "yes" verdicts; they get only CR-4.x and CR-5.x.
3. **Collision renames (X-2) last within a chapter**, because they touch every
   equation and must be done in one pass.

## 4. Do not rewrite

- Ch. 2 §7: the weight-to-amplitude conversion and the $10^{-5}$ example.
- Ch. 4 §4: refinement stalling at $\kappa\varepsilon$, the 256-bit residual.
- Ch. 5 Algorithms 5.1–5.3: complete, with storage and cost.
- Ch. 8 §5: the $(\text{tol},\text{cutoff})$ map.
- Ch. 10 §3: the reverse-step table ($0.15\to1.2\times10^{10}$).

## 5. Writer's checklist (gate for each chapter)

- [ ] Every symbol in a displayed equation is defined in the chapter or
      explicitly inherited ("as in Ch. N").
- [ ] No letter carries two meanings in one chapter.
- [ ] Every "measured" number has a command and a seed/version within two
      screens of it.
- [ ] Every "Chapter N, §M / Eq. K" pointer resolves to the thing named.
- [ ] Every quantitative claim is weaker than or equal to its measurement.
- [ ] Every table caption agrees with every row.
- [ ] No LaTeX control sequence is separated from its backslash.
- [ ] Part II chapters name the operator class before making a solver claim.
- [ ] A cold reader can state, after one reading, which knob sets the error.
