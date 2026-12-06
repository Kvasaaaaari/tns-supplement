---
title: "Cold-read audit — chapters 1–11"
type: review-input
status: partially addressed
date: 2026-11-02
revised: 2026-11-06
reader: "numerical analyst, no prior exposure to this vault or the source project"
sources: "README.md; PROJECT.md §1, §3; docs/01–11"
excluded: "checks/, docs/figures/, source project, Eva1/Eva2"
---

# Cold-read audit — chapters 1–11

**Purpose.** Record where a competent cold reader has to guess, where a stated
measurement cannot be reproduced from the text, and where a symbol or
cross-reference fails. This is input to the writing pass, not a mathematics
review: every item is phrased as a prose or navigation defect.

**Severity.** **A** = factual/referential defect or reimplementation blocker.
**B** = ambiguity that forces a guess. **C** = consistency/polish.

**Line numbers** are chapter-relative and refer to the revision read on
2026-11-02.

> **Revision note (2026-11-06).** The chapter files were revised after this
> audit. P0 items 1–5 and the Ch. 9–11 defects in the verdict table are fixed
> in the current files; the list is retained as the audit trail. One finding
> was a **false positive** and is retracted: `10:46` (see §2.4). The re-audit
> log at the end records the verification.

---

## 1. Verdict at a glance

| Ch | Reimplement from the chapter alone? | Dominant problem | Priority |
|---|---|---|---|
| 1 | yes (QR); partly (bridge) | four bridge symbols ($c,s,\Delta\tau,E_0$) introduced in one clause | C |
| 2 | yes | 60-tensor ALS procedure under-specified | C |
| 3 | partly | $R,V,\Theta,\Lambda$ collisions; interlacing generalisation unproved | B |
| 4 | yes | notation gaps are inferable | C |
| 5 | yes | convergence discussion is qualitative | C |
| 6 | partly | stage system delegated to `src/spectral.jl` | A/B |
| 7 | partly | tangent basis, cost model, cache rules asserted | B |
| 8 | partly | $P_i,d,A$-norm, local call interfaces | B |
| 9 | partly | notation collisions; one wrong order-of-magnitude; broken LaTeX | A |
| 10 | partly | sign convention conflict; $P_x,H_{\rm eff}$ undefined | A |
| 11 | no | synthesis only; two wrong section pointers; internal contradiction | A |

The pattern: **Part I is largely self-contained; Part II states the method but
delegates the operational detail to `src/`, `ITensorMPS`, or another chapter.**

---

## 2. Cross-cutting findings

### 2.1 Symbols inherited without a pointer

Part II repeatedly uses a symbol defined in an earlier chapter with no
one-line inheritance note. The reader either backtracks or guesses.

| symbol | first use | defined | fix |
|---|---|---|---|
| $c,s$ | `06:35`, `08:30`, `11:23` | Ch. 6 Eq. (1) | "with $c=\Delta\tau/2$ and shift $s$ as in Ch. 6" |
| $d$ | `07:58`, `08:180`, `09:180` | never in those chapters | "physical dimension $d$" |
| $\chi$ | `08:34`, `09:192`, `11:71` | Ch. 2 §7 / Ch. 7 | "bond dimension $\chi$" |
| $P_i$ / $P$ | `08:43`, `09:33` | Ch. 7 Eq. (5) | "the projection $P_i$ of Ch. 7" |
| $H_{\rm eff}$, $P_x$ | `10:86`, `10:73` | never | define at first use |
| $\Delta E$ | `01:550`, `11:25` | Ch. 4/6 | "$E_{\max}-E_0$" |
| $g$, A-stability | `01:563` | Ch. 6 Eq. (3) | forward-pointer or drop |
| $V,S,h,s$ (stage) | `03:388` | Ch. 6 | name the stage block as forward reference |

### 2.2 Symbol collisions

These cause silent misreading, not just slowdown. They are the highest-value
writing edits in the document.

| symbol | sense 1 | sense 2 | chapter |
|---|---|---|---|
| $R$ | Rayleigh quotient `03:78` | residual matrix `03:196` | 3 |
| $V$ | subspace `03:117` | matrix `03:186`; product basis `03:288` | 3 |
| $\Theta$ | compression matrix `03:190` | principal angles `03:245` | 3 |
| $\Lambda$ | diagonal matrix `03:35` | spectrum set `03:51` | 3 |
| $\kappa$ | condition number (everywhere) | Lanczos gap ratio `09:95` | 9 |
| $\varepsilon$ | unit roundoff `02:123` | state coefficient `02:353` | 2 |
| $c$ | $\Delta\tau/2$ `06:35` | stage values $c_i$ `06:49`; endpoint $c_0$ `06:289` | 6 |
| $H$ / $\hat H$ | same operator, hat dropped `09:27` vs `09:50` | — | 9 |

### 2.3 Measurement provenance

README:81–83 promises that "every numerical result states its tolerance and
environment". The chapters meet that promise unevenly.

| Ch | command | transcript | seed + version | verdict |
|---|---|---|---|---|
| 1 | no | no | no | 50×50 values are Trefethen–Bau's; not reproducible in-vault |
| 2 | yes (`02:456`) | yes | yes (`02:459–460`) | yes (60-tensor ALS: partly) |
| 3 | yes (`03:399`) | yes | yes (`03:402`) | yes |
| 4 | yes (`04:285`) | yes | yes (`04:288`) | yes |
| 5 | yes (`05:426`) | yes | yes (`05:432–433`) | yes |
| 6 | yes (`06:338`) | yes | yes (`06:346`) | yes, but see shift-table mismatch |
| 7 | yes (`07:287`) | yes | **no** | partly |
| 8 | yes (`08:233`) | yes | **no** | partly |
| 9 | yes (`09:228`) | yes | **no** | partly |
| 10 | yes (`10:251`) | yes | **no** | partly |
| 11 | **no** | **no** | **no** | no; cites other chapters |

Fix for 7–10: one line each — "Julia 1.13.2, ITensors 0.9.32, ITensorMPS
0.4.2, seed 20261029" (or whatever the script uses). Fix for 11: either add a
"all commands in Ch. 2–10 §Checks" sentence or stop claiming reproducibility
in this chapter.

### 2.4 Wrong or loose cross-references (A)

| location | quote | correction |
|---|---|---|
| `06:119` | "the number already tabulated in Chapter 4, §3" | the table is Ch. 4 **§1** (75–81); §3 is backward error |
| `09:43–45` | "interlace the exact spectrum (Chapter 3, Eq. 7)" | Eq. 7 is the compression definition (Ch. 3:190); interlacing is **Eq. 6** (Ch. 3:143) |
| `11:51` | row 8: "Ch. 7 §5" for stale caches | caches are Ch. 7 **§6** (255–268); §5 is truncation |
| `11:52` | row 9: "Ch. 7 §3" for the raw-basis measurement | measurement is Ch. 7 **§4** (196–220) |

**Retracted 2026-11-06.** `10:46` was listed here in error. The sentence is
"which is the exponential case of the $f(A)b$ principle of Chapter 5, §3,
whose measured error table is indexed by the Krylov dimension", and Ch. 5 §3
does contain that table (`05:221–229`). No edit is needed.

### 2.5 Claims that outrun the evidence (B)

Each is a sentence whose confidence is higher than the measurement behind it.
The suggested fix is to weaken the verb, not the mathematics.

- `01:496` "The factors are off by $10^{-3}$ while their product is exact" —
  "exact" means $1.4\times10^{-15}$. Use "exact to working precision".
- `06:89–91` "the stiffest modes are *not damped* — they alternate sign and
  decay only as $1-4/z$ per step" — $1-4/z$ is an asymptotic for $|g|$, not a
  decay factor. Say "$|g(z)|\approx1-4/z$".
- `07:243–245` "under-solving is harmless until it reaches the same
  $10^{-5}$ scale" — "harmless" is not measured.
- `08:73–75` "With `tol = 1e-12` and a local right-hand side of norm $O(1)$,
  the local solve is driven to machine precision." — the $O(1)$ normalisation
  is assumed, not measured.
- `09:166–168` "Its floor is $\varepsilon\|\hat H\|$, three to four orders of
  magnitude below the variance floor" — $\varepsilon$ vs $\sqrt\varepsilon$ is
  about **eight** orders ($1/\sqrt\varepsilon$).
- `10:153–154` "There is no visible time-discretisation error in this
  setting" — the setting is $\chi=8$ (full Hilbert space for six sites), so it
  says nothing about TDVP truncation.
- `10:210–215` "for the settings of the source project" — the measurements
  use $\chi=8$/free bond dimension, not `maxdim = 200`.
- `11:15–17` "never by the tolerance of the inner solver" — contradicted by
  `11:35–36` ("the solver now has a real chance of being the bottleneck").
- `11:116` "$\kappa=2$–$40$ over the tested range" — tested tables show
  2.18–26.6; 40 is the value of $c\Delta E$ elsewhere, not $\kappa$.
- `11:131–133` "the truncation error is monotone in $\chi$" — Ch. 8 measures
  total error versus `maxdim`, not truncation error.

### 2.6 Format defect

`09:150` contains a literal TAB inside the LaTeX: the raw bytes are
`$2.8<TAB>imes10^{-6}$`, so the two energy errors render as "2.8 imes 10^-6".
Replace the tab with `\times`. The same line also writes the errors in a
parenthetical after the table, which is easy to miss; move them into the table.

### 2.7 Do not rewrite these

The writing pass should preserve the passages that already do the most work:

- Ch. 2 §7: the weight-to-amplitude conversion, with the $10^{-5}$ example.
- Ch. 4 §4: refinement stalls at $\kappa\varepsilon$, with the 256-bit residual.
- Ch. 5 Algorithms 5.1–5.3: complete, with storage and cost.
- Ch. 8 §5: the $(\text{tol},\text{cutoff})$ map; the cleanest empirical
  argument in the vault.
- Ch. 10 §3: the reverse-step table ($0.15\to1.2\times10^{10}$).

---

## 3. Per-chapter findings

### Chapter 1 — `docs/01-qr-householder.md`

**Verdict: yes** for QR/Householder; **partly** for the bridge.
**Purpose:** dense QR as the stable direct-solve vocabulary for the trapezoid
system; the production path never forms the matrix.

**Undefined at first use.** $\hat H$ (`29`; never defined); $a_0,a_1,c,s,
\Delta\tau,E_0$ in one clause (`32`; $c,\Delta\tau,E_0$ never defined);
$H$ as hyperplane (`168`; collides with $\hat H$); $e_1$ (`202`; standard but
unstated); $A_{11},A_{12},A_{21},A_{22}$ (`306`; block partition);
$C$ (`511`; unspecified constant); $\Delta E$ (`550`); $g$ and A-stability
(`563`; defined only in Ch. 6).

**Guesses.**
- `34–36` "the general-purpose textbook algorithm is a **QR
  factorization**, and Cholesky is cheaper when the shifted matrix is positive
  definite." — why QR is "the" algorithm when the matrix is HPD is left
  implicit. Fix: "for a general dense $A$; when $A$ is HPD, Cholesky is cheaper."
- `138–139` "The coefficients $r_{ij}=q_i^*a_j$ come from the original $a_j$"
  — "original" could mean the input column or the current residual. Fix:
  "from the unmodified input column (CGS), unlike MGS, which uses the running
  residual."
- `496` "while their product is exact" — see §2.5.
- `574` "The Householder lesson survives structurally" — the lesson has to be
  inferred. Fix: name it ("implicit $Q$, orthonormal local updates").

**Measurements.** Only the 50×50 experiment (`485–493`), attributed to
Trefethen–Bau. No Checks section, no command, no transcript. **Not
reproducible from this chapter.**

**Why the verdict.** Algorithm 1.1 is complete (sign rule, $v$, update,
storage, cost), so QR can be reimplemented; the bridge cannot.

---

### Chapter 2 — `docs/02-svd.md`

**Verdict: yes.**
**Purpose:** SVD as gains/directions, Eckart–Young and its scope,
Weyl/Wedin, and the `cutoff`-as-weight conversion used by MPS truncation.

**Undefined at first use.** $\kappa_2$ (`71`; never defined here);
$\|A\|_F$ (`102`); $\varepsilon$ (`123`; unit roundoff, later reused as a
state coefficient at `353`); $\Theta$ (`245`; **defined later at 250**);
`cutoff` (`332`; **defined later at 339**); `maxdim` (`377`; never defined);
$N$ (`212`; never defined, and `216` says "cuts minus one" while the bound is
$\sqrt{N-1}$); $d$ (`411`); `spec`,`ltags`,`kwargs` (`397`).

**Guesses.**
- `102–103` "the determinant of the surviving block is
  $\sigma_1^2\sigma_2^2=15$" — "surviving block" is undefined and 15 is
  asserted. Fix: show the $2\times2$ block, or say "from the nonzero block of
  $A^*A$".
- `121–122` "The relative errors ... are $2.0\times10^{-16}$ and
  $1.1\times10^{-15}$" — relative to what norm is unstated.
- `134–135` "a least-squares residual has no component in the range, so it is
  a multiple of $u_3$" — mixes $y$ (left null vector) with $u_3$.
- `215–217` "the constant is the number of cuts minus one" — does not match
  $\sqrt{N-1}$; define $N$ and reconcile.
- `343` "the weights `P` are squared singular values" — "weights" is ambiguous
  between singular values and discarded weights.
- `366–367` "exactly $\sqrt{\texttt{cutoff}}$" — ignores the $\le$ comparison.

**Measurements.** All under command `456` and environment `459–460`: the
$\sigma$/$\kappa$ table (`113–123`), subspace residuals (`127–128`),
least squares (`130–135`), Weyl/Wedin (`260–267`), `gesdd` vs
$\sqrt{\rm eig}$ (`301–305`), MPS truncation (`358–362`), Figure 1 (`79`,
via `02-figures.py`). The 60-tensor sweep (`414–420`) is **partly**:
alternating least squares is named but not specified.

**Why the verdict.** The SVD/truncation method is complete; only one
experiment's optimiser is under-specified.

---

### Chapter 3 — `docs/03-hermitian.md`

**Verdict: partly.**
**Purpose:** variational theory for Hermitian operators, Rayleigh–Ritz and
Galerkin/Céa, then the non-Hermitian contrast that the stage system needs.

**Undefined at first use.** $n$ (`35`; dimension never stated); $\kappa_2$
(`48`); $\Lambda$ (`51`; spectrum set, while `35` uses it as a matrix);
$V$ (`117`; subspace); $\delta$ (`209`; "gap between the Ritz values and the
rest of the spectrum" is not one number, yet `231` uses $\delta=2$);
$V,S,h,s$ (`388`; the stage block, defined only in Ch. 6).

**Guesses.**
- `117–119` "this is (5) with $S\subset V$" — shorthand; the max–min argument
  is not applied. Fix: "by (5) applied inside $V$".
- `160` "Interlacing is the reason a *projected* problem cannot invent
  eigenvalues" — §3 proves interlacing for deleting a row/column; §4 uses an
  arbitrary subspace. The generalisation is true but unproved here. Fix:
  "the same argument, for an arbitrary orthonormal $V$, gives ..." and add the
  one-line dimension count.
- `154–155` "the printed middle value is $1.0000000000000004$" — which of the
  two chains is unclear.
- `372–373` "the bound is $1.6\times10^{-6}$ for $\varepsilon=10^{-4}$
  ($\kappa=100$)" — $\kappa\|E\|=10^{-6}$; the extra 1.6 is unexplained.
- `281–282` "the field of values' eigenvalue hull" — not a standard object.
- `338` "measures how far $\lambda$ is from a multiple eigenvalue" —
  $\kappa(x)$ measures eigenvector conditioning, not distance.

**Measurements.** All under command `399`, seed/BLAS `402`: residuals
(`63–66`), 5000-vector range (`128–133`), interlacing (`152–158`),
perturbation (`171–174`), Ritz (`225–231`), Céa (`265–268`),
Bauer–Fike (`372–375`), Ritz-outside (`377–381`). **Yes.**

**Why the verdict.** §4 is implementable, but the collisions and the
interlacing step force guesses.

---

### Chapter 4 — `docs/04-conditioning.md`

**Verdict: yes.**
**Purpose:** separate $\kappa$, backward error, and attainable accuracy; show
the $\sqrt\varepsilon$ floor of energy-form residuals.

**Undefined at first use.** $H_n$ (`52`; identified only by prose at `49`);
$\varepsilon$ (`61`); $E_0,\Delta E,\Delta\tau,N,H$ (`64–66`, `75`);
`SPD` (`201`; expanded only at `236`); $\xi$ (`237`; undefined vector);
$|A|$ (`139`); $\lesssim$ (`143`).

**Guesses.**
- `40–41` "the norm of the linear map $b\mapsto x=A^{-1}b$ relative to the
  norm of $b\mapsto Ax$" — the maps are inverses; the ratio is hard to parse.
  Fix: "$\kappa$ is the largest ratio of relative output error to relative
  input error for the solve".
- `65–66` the eigenvalue interval assumes $\lambda\ge E_0$; state it.
- `83–84` "in this normalisation" — never specified. Name the normalisation
  ($\Delta E/N\to\ln2$).
- `192–193` "the correction is computed from a residual that is itself at the
  noise level" — contradicts the experiment at `195–197`, which uses a 256-bit
  residual. Fix: "in working precision the residual is at the noise level;
  even with an exact residual (below), the error stops at $\kappa\varepsilon$."
- `269` "**$\kappa$ is a worst case over $b$.**" — $\kappa$ is a matrix
  property; the *error* is worst case over $b$.
- `168–170` "$\sqrt\varepsilon$-ish" — replace with the measured exponent.

**Measurements.** All under command `285`, environment `288`: Hilbert
(`52–57`), trapezoid (`75–81`), $\delta b$ (`109–113`), three methods
(`157–161`), refinement (`199–202`), energy form (`239–244`), scaling
(`263–265`). **Yes.**

**Why the verdict.** Every experiment and definition is complete; the missing
symbols are standard or inferable.

---

### Chapter 5 — `docs/05-krylov.md`

**Verdict: yes.**
**Purpose:** one Krylov/$f(A)b$ principle behind GMRES, CG, Lanczos, and the
exponential; finite-precision residual loss.

**Undefined at first use.** $\mathcal P_{k-1}$ (`209`); $\Lambda(A)$ (`209`);
`SPD` (`261`); $\gamma_{j+1}$ (`160`; "residual estimate" never defined);
$J_8(1)$ (`405`; Jordan block only named in the table); `krylovdim`,
`maxiter`, `info.numiter` (`176–178`).

**Guesses.**
- `97–101` "That is the quantitative content of the observation ... that
  $\kappa(A_{\rm loc})$ can be much smaller than $\kappa(A)$." —
  "quantitative" with no quantity, and "much smaller" is stronger than Ch. 7's
  $\kappa_{\rm loc}\le\kappa$. Fix: "$\kappa(A_{\rm loc})\le\kappa(A)$
  (Ch. 7, Eq. 7), and often strictly smaller."
- `143–145` "monotone *only* in exact arithmetic" — monotonicity also needs no
  restart.
- `268–270` "doubling $\kappa$ by a factor of $10^2$" — self-contradictory.
  Fix: "increasing $\kappa$ from $10^2$ to $10^4$".
- `419–421` "(5) with the field of values in place of the spectrum" — not
  literally the same bound; say "the same polynomial-approximation idea, with
  the field of values replacing the spectrum, but no rate".
- `321–325` "the same mechanism produces genuine stagnation" — asserted.

**Measurements.** All under command `426`, seed/versions `432–433`: Arnoldi
(`54–56`), FOM/GMRES (`134–139`), $f(A)b$ (`224–229`), CG (`263–266`),
finite precision (`312–316`, `321–326`), indefinite CG (`345–350`),
$\kappa(X)$ (`403–407`). **Yes.**

**Why the verdict.** Algorithms 5.1–5.3 are complete; only the rate discussion
is qualitative.

---

### Chapter 6 — `docs/06-time-step-systems.md`

**Verdict: partly** (trapezoid yes, stage no).
**Purpose:** derive the two per-step systems and their operator classes.

**Undefined at first use.** $p,x_i$ (`46`; defined); $P_{m-1}$ (`48`; never
defined); $V,S$ (`51`; **defined later at 56**); $h$ (`47`; relation to
$\Delta\tau$ never stated); $E_0$ (`78`); $L$-stable (`87`); $c_0$ (`289`;
never defined, collides with $c=\Delta\tau/2$); `METTS` (`149`);
$O(\sqrt\kappa\log)$ (`309`; missing argument).

**Guesses.**
- `46–49` "With $p$ collocation nodes ..., step $h$, and the polynomial basis
  $P_{m-1}(x_i)$, the stage values $c_i$ at the nodes satisfy ..." — neither
  $P_{m-1}$ nor the derivation of (2) is given; a cold reader cannot rebuild
  the collocation matrix. Fix: one sentence defining $P_{m-1}$ as the Legendre
  polynomial and citing the collocation condition that produces (2).
- `89–91` "decay only as $1-4/z$ per step" — see §2.5.
- `119` "Chapter 4, §3" — wrong section (see §2.4).
- `170` "Measured on a 4-site chain ($E_0=-1.616$) with a random state
  ($E[\psi]=0.04$)" — the table includes $N=6$ rows and $E[\psi]=0.041$.
  Fix the caption or split the table.
- `309` "GMRES needs $O(\sqrt\kappa\log)$ iterations like CG" — missing
  $1/\varepsilon$; also not a general HPD statement.

**Measurements.** Command `338`, seed `346`: $g(z)$ (`93–98`), trapezoid
$\kappa$ (`122–128`), shift (`172–177`, inconsistent caption), non-normality
(`214–217`), $M(\lambda)$ (`221–225`), $K$ (`235–238`), $\kappa(V),\kappa(Q),
\kappa(U)$ (`261–267`). **Yes**, modulo the caption.

**Why the verdict.** The trapezoid half is reimplementable; the stage half
defers $P_{m-1}$, the construction of $S$, and $c_0$ to `src/spectral.jl`.

---

### Chapter 7 — `docs/07-mps-projected.md`

**Verdict: partly.**
**Purpose:** why there is no global matrix; the MPS/MPO representation and the
projected local problem; conditioning of the projection.

**Undefined at first use.** $N$ (`46`); $d$ (`58`; appears inside
$O(w\chi^2d^2)$); $\kappa_{\rm orth},\kappa_{\rm raw}$ (`203`; table headers
only); `ProjMPO`,`ProjMPS` (`148`, `257`); `maxtruncerr` (`251`);
`maxdim`,`cutoff`,`nsweeps` (`152–154`).

**Guesses.**
- `82–84` "**Well-posedness.** Without orthonormal left and right bases the
  local problem ... is not a Galerkin projection but a generalized (pencil)
  problem" — the pencil is still well-posed; the claim is about interpretation.
  Fix the heading to "Interpretation" or "What the matrix means".
- `95–96` "solves ... a linear system in the *tangent space*" — the free
  object is the two-site tensor; tangent space and two-site block are not
  distinguished.
- `192–194` "the DMRG local solve cannot be harder than the global problem it
  approximates" — "harder" is silently equated with $\kappa$.
- `243–245` "under-solving is harmless" — see §2.5.
- `222–224` "The same caveat applies with more force to the non-Hermitian
  stage operator" — "more force" is unquantified and unmeasured.

**Measurements.** Command `287`, transcript only; **no seed or version**.
$\kappa$ table (`203–211`) and the $85\times$ claim (`216–217`) are
reproducible from this script. The $1.4\times10^{-4}$ / cutoff claim
(`166–169`) is explicitly "the 12-site test of Chapter 8" — reproducible only
via Ch. 8.

**Why the verdict.** The projection can be stated from (1)–(8), but the
tangent-basis construction, the cost model, and the cache rule are asserted.

---

### Chapter 8 — `docs/08-dmrg-linsolve.md`

**Verdict: partly.**
**Purpose:** the global MPS solve as alternating block updates, local GMRES,
and SVD truncation; measure which ingredient controls the error.

**Undefined at first use.** $c,s$ (`30`); $w,\chi$ (`34`); $P_i$ (`43`);
$x_*$ (`93`); $\|x\|_A$ (`93`); $d$ (`180`); `HPD` (`87`);
`ReducedLinearProblem` (`56`), `observer` (`83`).

**Guesses.**
- `34–35` "MPS of bond dimension $\chi$" gives $x$ and $b$ the same $\chi$,
  but §7 measures $\chi_x=40$ versus $\chi_b=32$. Fix: "$\chi_b$ for $b$; the
  solution's $\chi_x$ is measured in §7".
- `73–75` "the local solve is driven to machine precision" — the $O(1)$
  right-hand side is assumed.
- `119–121` "additional sweeps change nothing at the $10^{-7}$ level" — the
  table shows $1.44\times10^{-4}$ to three digits; $10^{-7}$ is not in it.
- `121–124` "the diagonal part of $\hat A$ dominates the bond coupling" —
  "diagonal part" of an MPO is undefined.
- `195–198` the CG bound $k\approx\frac12\sqrt\kappa\log(1/\varepsilon)$ is
  applied to a generic MPO; "each application of $\hat A^{-1}$ costs a factor
  $w$" is asserted.

**Measurements.** Command `233`; **no seed or version**. Sweeps (`115–117`),
$(\text{tol},\text{cutoff})$ (`135–140`), `maxdim` (`154–156`), `krylovdim`
(`172–177`), $\chi$ growth (`207–208`). **Yes** for command/transcript.

**Why the verdict.** The sweep skeleton is clear, but the interfaces
($P_i$, $d$, $A$-norm, local update) come from Ch. 7 or the library.

---

### Chapter 9 — `docs/09-eigensolvers.md`

**Verdict: partly.**
**Purpose:** DMRG as alternating Rayleigh–Ritz with a three-vector Lanczos;
the gap decides convergence, the variance diagnostic saturates.

**Undefined at first use.** $H$ (`27`; hat dropped, $\hat H$ at `50`); $P$
(`33`; in `eigsolve(P H P, φ)`); $\lambda_1^{(k)}$ (`90`); $\kappa$ (`95`;
gap ratio, colliding with the condition number); $E[\psi]$ (`122`);
$\chi$ (`192`); $d$ (`180`); "area law" (`201`).

**Guesses.**
- `43–45` "(Chapter 3, Eq. 7)" — wrong equation (see §2.4).
- `45–46` "the Ritz vectors are the best approximations available in the
  current tangent space" — "best" in which norm?
- `46–48` "the fixed point is a stationary point ... on the MPS manifold" —
  asserted, then used as the definition (1).
- `166–168` "three to four orders of magnitude below the variance floor" —
  wrong by about four orders (see §2.5).
- `152–155` "a state whose energy error is $4\times10^{-15}$" — not in the
  table.
- `197–198` "for this normalisation" — undefined.

**Measurements.** Command `228`; **no seed or version**. Local budget
(`63–68`), Lanczos/gap (`103–106`), variance (`139–146`), second tier
(`192–195`). **Yes** for command/transcript.

**Format.** `09:150` literal TAB in the LaTeX (see §2.6).

**Why the verdict.** The idea is clear, but the notation and the stationarity
step would force guesses.

---

### Chapter 10 — `docs/10-krylov-exponentiation.md`

**Verdict: partly.**
**Purpose:** the exponential as primitive; Krylov projection and TDVP as a
sweep of local exponentials with a reverse step.

**Undefined at first use.** $s$ (`33`); $V_k$ (`40`); $P_x$ (`73`);
$H_{\rm eff}$ (`86`); $\chi$ (`129`); $\tau$ (`167`); $\Delta\tau$ (`30`).

**Guesses.**
- `46` — **retracted 2026-11-06**: the pointer is correct. Ch. 5 §3 has the
  measured exponential table at `05:221–229`.
- `47` "a polynomial approximation of degree $k$" — degree $k-1$.
- `100–102` "In imaginary time ($t=-\Delta\tau$) the reverse step is
  $e^{+\Delta\tau H_{\rm eff}}$" — conflicts with Algorithm 10.1 (`113`),
  which writes the forward step as $e^{\Delta\tau H_{\rm eff}}$, and with (1),
  where $A=-(\hat H-s)$. Fix: define $A_{\rm eff}=P^{\rm T}\hat A P$ once and
  use $e^{\pm\Delta\tau A_{\rm eff}}$ throughout.
- `153–154` "no visible time-discretisation error" — the setting is
  $\chi=8$, not a truncated manifold.
- `210–215` "for the settings of the source project" — the measurements are
  not at `maxdim = 200`.

**Measurements.** Command `251`; **no seed or version**. Dense $64\times64$
(`54–57`), one-step (`142–146`), truncation (`170–172`), backends
(`187–190`). **Yes** for command/transcript.

**Why the verdict.** Algorithm 10.1 gives the order, but the sign convention
and the undefined $P_x,H_{\rm eff}$ make reimplementation guesswork.

---

### Chapter 11 — `docs/11-synthesis.md`

**Verdict: no.**
**Purpose:** synthesise the stack: failure modes, tolerance/error budgets,
recommended settings.

**Undefined at first use.** $c,s,\hat H,\psi$ (`23`); $\Delta E,N$ (`25`);
$h$ (`31`); $P,Q$ (`52`); $\chi$ (`71`); $\kappa$ (`116`); $E[\psi]` (`117`);
`maxdim`,`cutoff` (`119`); `gmres_tol` (`72`).

**Guesses.**
- `15–17` "never by the tolerance of the inner solver" — contradicted by
  `35–36`. Fix: "in the trapezoid branch ...; in the stage branch the solver
  can become the bottleneck."
- `40` "Each row is a way the stack can return a wrong answer that looks
  right." — rows 2 and 10 are not wrong answers.
- `51–52` rows 8 and 9 cite the wrong Ch. 7 sections (see §2.4).
- `92` "below $1\%$ of the total" — Ch. 8 states no such figure.
- `104` "The terms do not add — they compete" — Ch. 10 Eq. (4) is a sum.
- `116` "$\kappa=2$–$40$" — see §2.5.
- `167–168` "every quantitative claim ... reproducible" — Ch. 7–10 lack
  seeds/versions.

**Measurements.** None of its own; no command, script, or transcript. Every
number is second-hand. **Not reproducible from this chapter.**

**Why the verdict.** Synthesis only, and two wrong pointers plus an internal
contradiction undermine it as a guide.

---

## 4. Prioritized edit list

### P0 — before any new writing

*Status 2026-11-06: items 1–5 are fixed in the current chapter revision; the
list is kept as the audit trail. `10:46`, originally counted in item 1, was a
false positive and is retracted.*

1. Fix the four cross-references in §2.4 (`06:119`, `09:43–45`, `11:51`,
   `11:52`).
2. Fix `09:150`: replace the TAB with `\times`, and move the two energy errors
   into the table.
3. Reconcile `09:166–168` ("three to four orders" → about eight).
4. Make the Ch. 10 sign convention consistent (`A` vs $\hat H$, forward vs
   reverse step) at `10:100–102`, `10:113`, `10:115–116`.
5. Resolve the Ch. 11 contradiction: `11:15–17` vs `11:35–36`.

### P1 — notation and provenance

6. Add one inheritance line to Ch. 6, 7, 8, 9, 10, 11 for the symbols in
   §2.1 ($c,s,d,\chi,P_i,H_{\rm eff},P_x$).
7. Rename one side of each collision in §2.2. The cheapest: Ch. 3
   $R\to R_{\rm res}$, $V\to V_{\rm sub}$; Ch. 9 $\kappa\to\gamma$ (gap
   ratio); Ch. 2 $\varepsilon\to\epsilon$ for the state coefficient.
8. Add seed + Julia + package versions to the Checks sections of Ch. 7–10.
9. Add a Checks note to Ch. 1, or mark the 50×50 values explicitly as
   Trefethen–Bau's (not this review's).
10. Fix the Ch. 6 shift-table caption (`06:170`) to match the $N=6$ rows.

### P2 — sentence-level confidence

11. Replace "exactly" (`01:496`, `02:366`), "harmless" (`07:243`), "never"
    (`11:15`), "much smaller" (`05:100`), "ish" (`04:170`) with measured
    statements.
12. Add the missing argument to every $O(\cdot)$ that has one
    (`06:309`, `08:195–198`).
13. Fix "doubling by a factor of $10^2$" (`05:270`) and "the diagonal part of
    an MPO" (`08:121`).

---

## 5. Writer's checklist

- [ ] Every symbol in a displayed equation is defined within the chapter, or
      explicitly inherited ("as in Ch. N").
- [ ] No letter carries two meanings in one chapter.
- [ ] Every "measured" number has a command and a seed/version within two
      screens of it.
- [ ] Every "Chapter N, §M / Eq. K" pointer resolves to the thing named.
- [ ] Every quantitative claim is weaker than or equal to its measurement.
- [ ] Every table caption agrees with every row of the table.
- [ ] No LaTeX control sequence is separated from its backslash.
- [ ] Part II chapters name the operator class (Table 2.4 row) before making a
      solver claim.
- [ ] A cold reader can state, after one reading, which knob sets the error in
      that chapter.

---

## 6. Re-audit log (2026-11-06)

The chapter files changed after 2026-11-02 (Ch. 6 is now 871 lines; Ch. 9 and
Ch. 11 were revised). Spot-check of the P0 items:

| item (2026-11-02) | current state | evidence |
|---|---|---|
| `06:119` → Ch. 4 §3 | fixed | `06:422` now says "Chapter 4, §1" |
| `09:43–45` Eq. 7 | fixed | `09:43–44` now says "Chapter 3, Eq. 6" |
| `10:46` Ch. 5 §3 table | **not a defect** | table at `05:221–229` |
| `11:51` row 8 §5 | fixed | `11:53` now cites "Ch. 7 §6" |
| `11:52` row 9 §3 | fixed | `11:54` now cites "Ch. 7 §4" |
| `09:150` TAB | fixed | `09:141` prints `2.8\times10^{-6}` |
| `09:166–168` "three to four" | fixed | now "about eight orders" |
| Ch. 10 sign convention | fixed | `10:100–103` defines $H_{\rm eff}=P^{\mathsf T}\hat H P$ and distinguishes it from $\hat A$; Alg. 10.1 and the reverse step agree |
| `11:15–17` contradiction | fixed | `11:17–19` scopes the claim to the stage system |
| `05:268–270` doubling | fixed | now "raising $\kappa$ from $10^2$ to $10^4$" |

Still open (spot-checked):

- `08:34–35` still gives $x$ and $b$ the same $\chi$, while `08:207–208`
  measures $\chi_b=32$, $\chi_x=40$.
- `02:216` "the constant is the number of cuts minus one" is still there.
- Ch. 7–10 still give no seed or Julia/package version in their Checks
  sections.
- Ch. 9 still uses $\kappa$ for the gap ratio (`09:95`), colliding with the
  condition number used in Ch. 5.
