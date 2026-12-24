---
title: "Dual-error tensor approximation and cross-place transfer (ATG Paper 02)"
tags:
  - concept/asymptotic-spectrum
  - concept/adeles
  - concept/tensor-approximation
  - concept/tensor-networks
  - topic/atg
status: draft
series: "ATG reading notes (informal)"
source: "OpenAI Math ATG Paper 02 (Arithmetic tensor geometry, Dec 2026, unverified AI preprint); Sutherland MIT 18.785 Lecture 25"
---

*Informal formal-theory note (outside the CI-tracked `docs/` curriculum). Sequel to [01-strassen-to-euclidean-spectrum.md](01-strassen-to-euclidean-spectrum.md). This note dissects Paper 02 of the Arithmetic Tensor Geometry (ATG) series: how exact algebraic restriction $Y \preceq Z$ is relaxed to a simultaneous Archimedean and $2$-adic decomposition $Y = Z + G + L$, how tensor powers amplify price lower bounds, how field traces and Vandermonde interpolation transfer the dyadic engine to arbitrary places and primes $p$, and what this says formally about quantized/approximate tensor-network lower bounds.*

> [!warning] Epistemic status
> As noted in [01-strassen-to-euclidean-spectrum.md](01-strassen-to-euclidean-spectrum.md), ATG Paper 02 (*Arithmetic tensor geometry*, 104 pp., Dec 2026) is an AI-generated preprint in `openai/math` without completed human peer review. The definitions, theorems (notably Claimed Theorem 1.1 and Section 16 transfer theorems), and proof outlines below are recorded faithfully from the manuscript/guide; all arithmetic calculations in the worked examples have been verified independently, while the underlying general proofs are treated as claimed results.

# Dual-error tensor approximation and cross-place transfer (ATG Paper 02)

## 1. Why exact restriction breaks, and the dual-error decomposition $Y = Z + G + L$

In [01-strassen-to-euclidean-spectrum.md](01-strassen-to-euclidean-spectrum.md), §3, Euclidean pricing $H_S(T) = \Delta(S)\log_2 \varphi_S(T)$ (with $\Delta(S) = W(\operatorname{conv} S)$, the planar half-perimeter) controls exact local linear transformations $Y \preceq Z \implies H_S(Y) \le H_S(Z)$.

Consider a target tensor built from $m$ independent shared labels placed on a finite planar set $S \subset \mathbb R^2$, where the $j$-th label takes $r_j$ values and is shared by the subset $I_j \subseteq S$:

$$
Y = \bigotimes_{j=1}^m D_{I_j}(r_j), \qquad w(Y) := \sum_{j=1}^m \Delta(I_j)\log_2 r_j.
\tag{1}
$$

Because every compatible planar Euclidean price $H$ is additive under $\otimes$ and satisfies $H(D_I(r)) = \Delta(I)\log_2 r$, every admissible system assigns the exact same total cost $H(Y) = w(Y)$ to $Y$.

Now relax exact conversion $Y \preceq Z$ to *entrywise approximation* by a tensor $Z$ of the same shape in a fixed local product basis (over $\mathbb C$). Three distinct perturbation regimes arise:

1. **Pure Archimedean (Frobenius) error:** $\|Y - Z\|_F \le \varepsilon$, as in standard SVD truncation ([nla-02](../../docs/nla/02-svd.md), §4).
2. **Pure $2$-adic congruence:** $Y, Z \in \mathbb Z^{\text{entries}}$ with $2^q \mid (Y_\nu - Z_\nu)$ for every coordinate $\nu$, equivalently $|Y_\nu - Z_\nu|_2 \le 2^{-q}$. The Archimedean norm $\|Y - Z\|_F$ may be arbitrarily large (for example $Z = \operatorname{diag}(257, 1)$ approximates $I_2$ modulo $2^8$ with Frobenius error $256$).
3. **Simultaneous dual-error decomposition (Paper 02):** Fix integers $b \ge 0$ and $q \ge 1$, and require a coordinate-wise decomposition
   $$
   Y = Z + G + L, \qquad Z_\nu = \frac{m_\nu}{2^b} \in 2^{-b}\mathbb Z, \qquad G_\nu = 2^q n_\nu \in 2^q\mathbb Z \quad (m_\nu, n_\nu \in \mathbb Z),
   \tag{2}
   $$
   with the residual $L = Y - Z - G$ controlled in Frobenius norm $\|L\|_F = (\sum_\nu |L_\nu|^2)^{1/2}$.

In $2$-adic valuation language ($|2^k u/v|_2 = 2^{-k}$ for odd $u, v$), the two arithmetic constraints in (2) translate directly to

$$
Z_\nu \in 2^{-b}\mathbb Z \implies |Z_\nu|_2 \le 2^b \text{ (and } |Z_\nu|_p \le 1 \text{ for all odd } p\text{)}, \qquad G_\nu \in 2^q\mathbb Z \implies |G_\nu|_2 \le 2^{-q}.
\tag{3}
$$

> [!note] Remark 2.1 — $p$-adic valuations, ultrametric geometry, and the completion $\mathbb Q_p$
> Fix a prime $p$. Every nonzero rational number factors uniquely as $x = p^k (u/v)$ with $p \nmid uv$; its **$p$-adic valuation** is $v_p(x) := k$ and its **$p$-adic absolute value** is $|x|_p := p^{-k}$ (with $|0|_p := 0$). Thus higher divisibility by $p$ means *smaller* $p$-adic size (e.g. $|8|_2 = 1/8$, $|3/4|_2 = 4$).
> - **Ultrametric (strong triangle) inequality:** $|x + y|_p \le \max(|x|_p, |y|_p)$, with equality whenever $|x|_p \neq |y|_p$. Geometrically, every triangle is isosceles, two disks are either disjoint or nested, and a series $\sum a_n$ converges in $\mathbb Q_p$ iff $a_n \to 0$.
> - **Completion $\mathbb Q_p$ and $p$-adic integers $\mathbb Z_p$:** Completing $\mathbb Q$ under the Euclidean distance $|x - y|_\infty$ gives $\mathbb R$; completing $\mathbb Q$ under $|x - y|_p$ gives the **$p$-adic field** $\mathbb Q_p$. Its closed unit ball $\mathbb Z_p = \{x \in \mathbb Q_p : |x|_p \le 1\}$ is a compact ring whose elements look like base-$p$ expansions extending infinitely to the *left* (e.g. $-1 = 1 + 2 + 4 + 8 + \dots$ in $\mathbb Z_2$).
> - **Ostrowski's theorem:** Up to equivalence, $|\cdot|_\infty$ and $|\cdot|_p$ ($p$ prime) are the *only* nontrivial absolute values on $\mathbb Q$. Hence comparing $\mathbb R$ and all $\mathbb Q_p$ exhausts every metric view of rational numbers.

> [!important] Decomposition $\neq$ simultaneous smallness
> Equation (2) does **not** assert that $Y - Z$ is simultaneously small in $\mathbb R$ and in $\mathbb Q_2$: $G$ can have enormous Frobenius norm, while $L$ is only constrained to be **Archimedean-small** ($\|L\|_F$ small), not $2$-adically small. Notice, however, that because $Y_\nu \in \{0, 1\} \subset \mathbb Z$, $Z_\nu \in 2^{-b}\mathbb Z$, and $G_\nu \in 2^q\mathbb Z$ ($b \ge 0, q \ge 1$), the residual $L = Y - Z - G$ is **automatically forced into $2^{-b}\mathbb Z$** (so $|L_\nu|_2 \le 2^b$ and $2^b L$ is integral). Clearing the denominator $2^b$ therefore yields both the exact integer identity and the legitimate integer congruence
> $$
> 2^b(Y - Z - L) = 2^b G \in (2^{b+q}\mathbb Z)^{\text{entries}} \iff 2^b(Y - Z) \equiv 2^b L \pmod{2^{b+q}}.
> \tag{4}
> $$
> This separation is why $\|G\|_F$ drops out entirely from the main lower bound below, while the denominator bit-budget $b$ enters only through $\beta = b/(b + q)$: whenever $G \neq 0$ **and $b \ge 1$**, the maximal valid $q$ is capped by the finite $2$-adic valuation $v_2(G) := \min_\nu v_2(G_\nu) < \infty$ so $\beta \ge b/(b + v_2(G)) > 0$ genuinely bites (when $b = 0$, $\beta = 0$ identically even if $G \neq 0$, as in Case 2 below), whereas in the pure-Archimedean case $G = 0$ letting $q \to \infty$ sends $\beta \to 0$ and recovers the pure-Frobenius lower bound.

---

## 2. The planar price supremum $\mathcal P_2(Z)$ and Claimed Theorem 1.1

Because Paper 01's existence theorem ([01-strassen-to-euclidean-spectrum.md](01-strassen-to-euclidean-spectrum.md), §3.3) does not prove uniqueness of $H$ on general non-diagonal tensors $Z$, Paper 02 defines the **planar price supremum**

$$
\mathcal P_2(T) := \sup_{H} H(T),
\tag{5}
$$

taken over all compatible planar Euclidean pricing systems $H$ (subscript $2$ denotes $\mathbb R^2$; Paper 02 §1.2 does not require imposing 1-homogeneity separately in the supremum). For any shared-label target (1), all systems agree, so $\mathcal P_2(Y) = w(Y)$. For a general approximant $Z$, however, Theorem 1.1 bounds $\mathcal P_2(Z)$ from below and cannot automatically be replaced by an individual $H(Z)$.

**Claimed Theorem 2.1 (Paper 02, Theorem 1.1 — Dual-Error Lower Bound).** Let $Y$ be a shared-label tensor (1) on $S \subset \mathbb R^2$ with total coordinate count $D_Y$ (including zero entries), diameter $\operatorname{diam}(S) = \max_{x,y\in S}\|x-y\|_2$, and half-perimeter $\Delta(S) = W(\operatorname{conv} S)$. Suppose $Y = Z + G + L$ satisfies (2) with $b \ge 0$, $q \ge 1$. Define the relative Frobenius error parameter $\alpha$ and denominator-precision ratio $\beta$:

$$
\alpha := \log_2\!\left(1 + 3\,\frac{\|L\|_F}{\|Y\|_F}\right), \qquad \beta := \frac{b}{b + q}.
\tag{6}
$$

Whenever $\alpha + \beta < 1$,

$$
\mathcal P_2(Z) \ge w(Y) - \frac{(\alpha + \beta)\,\operatorname{diam}(S)\log_2 D_Y + \Delta(S)\log_2 3}{1 - \alpha - \beta}.
\tag{7}
$$

### 2.1 Worked verifications across three regimes

The three test cases in the guide (pp. 16–19, verified independently to $10^{-6}$) clarify what Theorem 2.1 controls and how loose single-copy bounds can be:

| Case | Target $Y$ and geometry | $w(Y)$ | Decomposition $(Z, G, L)$ | $\alpha, \beta$ | Theorem 2.1 bound on $\mathcal P_2(Z)$ | Exact $\mathcal P_2(Z)$ |
| :--- | :--- | :---: | :--- | :---: | :---: | :---: |
| Exact | $D_{\{A,C\}}(4)$ on $3\times 4$ rect. ($d_{AC}=3$) | $6$ | $Z=Y,\; G=0,\; L=0$ | $0,\; 0$ | $6 - 7\log_2 3$ (loose at $n=1$) | $6$ |
| Pure mod-$8$ scaling | $E_{AB}(2)\otimes E_{BC}(2)$ on $3$-$4$-$5$ tri. | $9$ | $Z=-7Y,\; G=8Y,\; L=0$ ($b=0, q=3$) | $0,\; 0$ | $9 - 6\log_2 3$ | $9$ (invertible local scale $-7$) |
| Hybrid $G + L$ | $Y = I_{64}$ at $d=1$ ($D_Y = 4096$) | $6$ | $G = 2^{76} E_{12},\; L = \frac{1}{16}E_{11}$ ($b=4, q=76$) | $0.033423,\; 0.05$ | $\mathcal P_2(Z) > 3.17859$ | $6$ (upper-triangular, rank $64$) |

Here $E_{ij}$ denotes the standard $(i,j)$ matrix unit (entry $1$ at $(i,j)$ and $0$ elsewhere). Because $Y \in \{0,1\}$, $Z \in 2^{-b}\mathbb Z$, and $G \in 2^q\mathbb Z$ automatically force $L \in 2^{-b}\mathbb Z$, any valid residual in Eq. (2) is dyadic (a non-dyadic $L$ such as $\frac{1}{17}E_{11}$ is impossible, since it would force $Z_{11} = 16/17 \notin 2^{-b}\mathbb Z$). Why then not absorb $L$ into $Z$? Absorbing $L$ changes the approximant being bounded from $Z$ to a *different* tensor $\widetilde Z = Z + L$ (in Case 3, replacing $Z$ by $Z + L = I_{64} - 2^{76}E_{12}$ sets $\alpha = 0$ and raises Eq. (7) to $3.70004$; in general, absorbing $L$ into a low-price approximant $Z$ destroys its low price $\mathcal P_2(Z)$). Note also that this table follows Note 01's rectangle vertex labeling ($d_{AC}=3$), whereas Notes 05, 07–08 label the $3\times 4$ rectangle cyclically with $d_{AD}=3, d_{AC}=5$. In the third case ($\|Y\|_F = 8$, $\|L\|_F = 1/16$, $\operatorname{diam}(S) = \Delta(S) = 1$, $\log_2 D_Y = 12$):
$$
\alpha = \log_2\!\left(1 + \frac{3}{128}\right) \approx 0.033423, \qquad \beta = \frac{4}{4 + 76} = 0.05,
\tag{8}
$$
and Eq. (7) yields
$$
\mathcal P_2(Z) \ge 6 - \frac{12(0.083423) + \log_2 3}{1 - 0.083423} \approx 3.17859.
\tag{9}
$$
Even though $\|Y - Z\|_F \approx 2^{76}$ completely swamps $\|L\|_F = 1/16$, Theorem 2.1 alone rules out any approximant with $\mathcal P_2(Z) \le 3$ purely from the decomposition parameters $(b, q, \|L\|_F)$—whereas for this specific toy matrix $Z$ happens to be upper-triangular with nonzero diagonal, so exact restriction monotonicity $(Z^{-1}\otimes I)Z = Y$ independently gives $\mathcal P_2(Z) = 6$ (the exact column above).

### 2.2 Asymptotic tensor-power amplification

The $\Delta(S)\log_2 3$ penalty in Eq. (7) is a **constant** independent of the number of copies, whereas $w(Y^{\otimes n}) = n\,w(Y)$ and $\log_2 D_{Y^{\otimes n}} = n\log_2 D_Y$ scale linearly with $n$. Applying Theorem 2.1 to $Y_n = Y^{\otimes n}$ and an approximant sequence $Z_n$ with combined error $\eta_n := \alpha_n + \beta_n < 1$ and dividing by $n$ gives the **per-copy asymptotic rate bound**:

$$
\frac{\mathcal P_2(Z_n)}{n} \ge w(Y) - \frac{\eta_n\,\operatorname{diam}(S)\log_2 D_Y + \Delta(S)(\log_2 3)/n}{1 - \eta_n}.
\tag{10}
$$

Whenever $\|L_n\|_F / \|Y_n\|_F \to 0$ (vanishing relative Frobenius error) and $b_n / q_n \to 0$ (denominator bits vanish relative to $2$-adic divisibility precision), $\eta_n \to 0$ and the $\Delta(S)(\log_2 3)/n$ overhead disappears:

$$
\liminf_{n \to \infty} \frac{\mathcal P_2(Z_n)}{n} \ge w(Y).
\tag{11}
$$

Thus, asymptotically, dual-error approximations satisfying $\eta_n \to 0$ cannot extract any strict per-copy price savings below $w(Y)$.

### 2.3 Quantitative finite-$n$ parameter sweep

To quantify the finite-$n$ looseness and asymptotic tightness of Eqs. (7) and (10), set the $n \to \infty$ right-hand side of Eq. (10) to $0$. This yields the **critical combined-error threshold** below which asymptotic tensor-power amplification produces a strictly positive price lower bound, together with the zero-error ($\eta = 0$) **crossover copy count** $n_{\mathrm{pos}}$:

$$
\eta_{\mathrm{crit}} = \frac{w(Y)}{w(Y) + \operatorname{diam}(S)\log_2 D_Y}, \qquad
n_{\mathrm{pos}}(\eta = 0) = \left\lfloor \frac{\Delta(S)\log_2 3}{w(Y)} \right\rfloor + 1.
\tag{12}
$$

For three reference benchmarks:
- $I_{64}$ at $d = 1$ ($w = 6, \operatorname{diam} = \Delta = 1, \log_2 D_Y = 12$): $\eta_{\mathrm{crit}} = 1/3 \approx 0.3333$, $n_{\mathrm{pos}}(0) = 1$;
- $D_{\{A,D\}}(4)$ along the length-$3$ side of the $3\times 4$ rectangle ($w = 6, \operatorname{diam} = 5, \Delta = 7, \log_2 D_Y = 4$, matching Case 1 of §2.1): $\eta_{\mathrm{crit}} = 3/13 \approx 0.2308$, $n_{\mathrm{pos}}(0) = 2$;
- $\mathrm{GHZ}_2$ on the equilateral triangle $L = 1$ ($w = 1.5, \operatorname{diam} = 1, \Delta = 1.5, \log_2 D_Y = 3$): $\eta_{\mathrm{crit}} = 1/3 \approx 0.3333$, $n_{\mathrm{pos}}(0) = 2$.

Verified sweep from [scripts/cvz_polytope_and_p02_sweep.py](scripts/cvz_polytope_and_p02_sweep.py) (both benchmarks have exact price $w(Y) = 6.0$):

| Benchmark | Copies $n$ | $\lVert L_n\rVert_F / \lVert Y_n\rVert_F$ | $b_n$ | $q_n$ | $\eta_n$ | Eq. (10) lower bound on $\mathcal P_2(Z_n)/n$ | Fraction of $w(Y)$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $I_{64}$ ($d=1$) | $1$ | $0$ | $0$ | $1$ | $0.00000$ | $4.4150$ | $73.58\%$ |
| $I_{64}$ ($d=1$) | $1$ | $1/128$ | $4$ | $76$ | $0.08342$ | $3.1786$ | $52.98\%$ |
| $I_{64}$ ($d=1$) | $10$ | $1/128$ | $4$ | $76$ | $0.08342$ | $4.7349$ | $78.91\%$ |
| $I_{64}$ ($d=1$) | $100$ | $10^{-2}$ | $8$ | $400$ | $0.06225$ | $5.1865$ | $86.44\%$ |
| $I_{64}$ ($d=1$) | $100$ | $10^{-3}$ | $8$ | $1000$ | $0.01226$ | $5.8350$ | $97.25\%$ |
| $I_{64}$ ($d=1$) | $1000$ | $10^{-3}$ | $8$ | $1000$ | $0.01226$ | $5.8495$ | $97.49\%$ |
| $I_{64}$ ($d=1$) | $1000$ | $10^{-4}$ | $16$ | $4000$ | $0.00442$ | $5.9452$ | $99.09\%$ |
| $D_{\{A,D\}}(4)$ ($3\times 4$) | $1$ | $0$ | $0$ | $1$ | $0.00000$ | $-5.0947$ | vacuous |
| $D_{\{A,D\}}(4)$ ($3\times 4$) | $1$ | $1/128$ | $4$ | $76$ | $0.08342$ | $-7.9249$ | vacuous |
| $D_{\{A,D\}}(4)$ ($3\times 4$) | $10$ | $1/128$ | $4$ | $76$ | $0.08342$ | $2.9692$ | $49.49\%$ |
| $D_{\{A,D\}}(4)$ ($3\times 4$) | $100$ | $10^{-2}$ | $8$ | $400$ | $0.06225$ | $4.5540$ | $75.90\%$ |
| $D_{\{A,D\}}(4)$ ($3\times 4$) | $100$ | $10^{-3}$ | $8$ | $1000$ | $0.01226$ | $5.6395$ | $93.99\%$ |
| $D_{\{A,D\}}(4)$ ($3\times 4$) | $1000$ | $10^{-3}$ | $8$ | $1000$ | $0.01226$ | $5.7406$ | $95.68\%$ |
| $D_{\{A,D\}}(4)$ ($3\times 4$) | $1000$ | $10^{-4}$ | $16$ | $4000$ | $0.00442$ | $5.9001$ | $98.34\%$ |

Notice the sharp practical contrast between single-copy and regularized regimes: on the $3\times 4$ rectangle, the constant $\Delta(S)\log_2 3 \approx 11.095$ completely overwhelms $w(Y) = 6$ at $n = 1$ (even at zero error!), yet drops below $1\%$ of $w(Y)$ by $n = 1000$, where $16$-bit dyadic grids with $q = 4000$ and $\|L\|_F/\|Y\|_F = 10^{-4}$ recover $98.34\%$ of the exact Euclidean price.

---

## 3. Adèles and cross-place transfer to arbitrary primes $p$ (Section 16)

### 3.1 The adèle ring and separating the two notions of "place"

For a number field $K / \mathbb Q$ with set of places $M_K$ (Archimedean embeddings $v \mid \infty$ and non-Archimedean prime ideals $v \nmid \infty$), let $K_v$ be the completion of $K$ at $v$ and $\mathcal O_v = \{x \in K_v : |x|_v \le 1\}$ the local ring of integers at finite places. The **adèle ring** is the restricted direct product

$$
\mathbb A_K := \prod_{v \in M_K}\!{}' K_v = \left\{(a_v)_{v \in M_K} \in \prod_{v \in M_K} K_v : a_v \in \mathcal O_v \text{ for all but finitely many finite } v\right\}.
\tag{13}
$$

Every nonzero global scalar $x \in K^\times$ embeds diagonally into $\mathbb A_K$ and obeys the **product formula** (over $\mathbb Q$, $|x|_\infty \prod_p |x|_p = 1$, i.e., $\log|x|_\infty + \sum_p \log|x|_p = 0$; over general $K$, weighted by local degrees $n_v = [K_v : \mathbb Q_{v_0}]/[K : \mathbb Q]$). Arbitrary adèles such as $(0; 1/2, 0, \dots) \in \mathbb A_{\mathbb Q}$ need not come from a single global number and do not satisfy the product formula.

> [!note] Remark 2.2 — Number fields, places, and why the adèle product must be *restricted*
> A **number field** $K/\mathbb Q$ is a finite field extension of degree $d = [K:\mathbb Q]$ (for instance $\mathbb Q(\sqrt 2)$ or $\mathbb Q(i)$ with $d=2$). Its **places** $M_K$ generalize Ostrowski's classification:
> - **Infinite (Archimedean) places ($v \mid \infty$):** Real embeddings $K \hookrightarrow \mathbb R$ and conjugate pairs of complex embeddings $K \hookrightarrow \mathbb C$, completing to $K_v = \mathbb R$ or $\mathbb C$.
> - **Finite (non-Archimedean) places ($v \nmid \infty$):** Nonzero prime ideals $\mathfrak p$ of the ring of integers $\mathcal O_K$, completing to finite extensions $K_v / \mathbb Q_p$ with valuation ring $\mathcal O_v = \{x \in K_v : |x|_v \le 1\}$.
> - **Why the restricted product $\prod'_v$?** Any actual rational $x = a/b \in \mathbb Q$ has only finitely many primes dividing its denominator $b$, so $x \in \mathbb Z_p$ for all but finitely many $p$ (e.g. $12/5 = 2^2 \cdot 3 \cdot 5^{-1}$ has $|12/5|_\infty = 12/5$, $|12/5|_2 = 1/4$, $|12/5|_3 = 1/3$, $|12/5|_5 = 5$, and $|12/5|_p = 1$ for all $p \ge 7$, multiplying to $1$). Enforcing $a_v \in \mathcal O_v$ almost everywhere excludes pathological tuples like $(0; 1/2, 1/3, 1/5, \dots)$ and makes $\mathbb A_K$ **locally compact**, allowing $K$ to sit diagonally inside $\mathbb A_K$ as a discrete cocompact lattice (the arithmetic analogue of $\mathbb Z \subset \mathbb R$).

> [!note] Two distinct "points/places" must never be conflated
> 1. **Geometric leg positions** $x_1, \dots, x_m \in \mathbb R^2$ specify *which tensor indices can be operated on jointly* and fix the Euclidean scales $\Delta(I)$.
> 2. **Number-field places** $v \in M_K$ specify *which absolute value $|\cdot|_v$ measures the tensor's scalar entries*.
>
> Changing $v$ does not move any tensor leg in $\mathbb R^2$. For instance, on $K = \mathbb Q(\sqrt 2)$ with real embeddings $\sigma_\pm(\sqrt 2) = \pm\sqrt 2$ and unit $u = \sqrt 2 - 1$, the algebraic tensor $T_n = (1 + u^n)I_2$ converges rapidly to $I_2$ under $\sigma_+$ ($|\sigma_+(u)| \approx 0.414$) while diverging exponentially under $\sigma_-$ ($|\sigma_-(u)| \approx 2.414$), at the exact same leg positions.

### 3.2 Three cross-place transfer theorems and the field-trace / interpolation engine

Paper 02 §16 (pp. 75–85; guide pp. 20–21) bridges the dyadic $(2, \infty)$ inequality of Theorem 2.1 to arbitrary places via three transfer results:

- **Theorem 16.4 (Archimedean-to-Archimedean transfer):** If an algebraic tensor $T$ over $K$ is very close to a shared-label product $X$ at one complex embedding, rules out simultaneously overly accurate, strictly lower-price approximations across another designated batch of infinite places (under controlled size, weight, and precision growth).
- **Theorem 16.5 (Single-flattening transfer):** Specializes infinite-place transfer to a fixed bipartition flattening into a matrix.
- **Theorem 16.7 (Arbitrary prime $p$ transfer):** Fixes an arbitrary prime $p \in \{2, 3, 5, 7, \dots\}$ and a set $\Sigma$ of finite places above $p$, studying local approximations supplied by polynomial families $F_v$ whose complex specializations obey spectral price bounds.

How does a $2^q$-divisibility tool (Theorem 2.1) control an arbitrary odd prime $p$? Theorem 16.7 does **not** naively swap $p^q$ for $2^q$—and taking a field trace $\operatorname{Tr}_{K/\mathbb Q}(x) = \sum_{\sigma} \sigma(x)$ does not automatically convert $p$-adic precision into $2$-adic precision. Instead, Paper 02 executes a three-step reduction:

1. **Amplify and isolate via tensor power + field trace.** Set $U = T^{\otimes t}$ to magnify price gaps by $t$, and choose a scalar multiplier $\xi \in K$ so that taking the coordinate-wise field trace preserves the distinguished complex embedding up to a small Frobenius error $L$:
   $$
   X^{\otimes t} = \operatorname{Tr}_{K/\mathbb Q}(\xi U) + L, \qquad \|L\|_F \text{ small}.
   \tag{14}
   $$
2. **Local correction at $\Sigma$ and forcing $2^q$-integrality.** Using the local polynomial approximations at each $v \in \Sigma$ above $p$, construct **global** $K$-tensor corrections $M_v$ approximating those local polynomials and coordinate $\xi$ across both $\Sigma$ and the places above $2$ (via strong approximation) so that $Z := \sum_{v \in \Sigma}\operatorname{Tr}_{K/\mathbb Q}(M_v) \in (2^{-b}\mathbb Z)^{\text{entries}}$ while the residual trace satisfies the dyadic divisibility condition:
   $$
   G := \operatorname{Tr}_{K/\mathbb Q}\!\left(\xi U - \sum_{v \in \Sigma} M_v\right) \in (2^q \mathbb Z)^{\text{entries}}.
   \tag{15}
   $$
   Substituting (15) into (14) puts the problem directly into the $Y = Z + G + L$ template of Theorem 2.1:
   $$
   X^{\otimes t} = \underbrace{\sum_{v \in \Sigma} \operatorname{Tr}_{K/\mathbb Q}(M_v)}_{Z} + G + L.
   \tag{16}
   $$
3. **Price control via two-round Vandermonde interpolation.** To bound $\mathcal P_2(Z)$, each cleared polynomial tensor $\sigma(F_v)^{\otimes t}$ is expanded back into a linear combination of bounded-price specializations by two rounds of interpolation (solving Vandermonde systems over uniformly separated roots in the first variable, then invoking Lemma 16.6 over a parameter subset of relative measure $\ge 1/2$ in the remaining variables). Each coefficient requires $(Pt)^{O(1)}$ specializations with multipliers whose **logarithms** grow at most as $O(Pt\log(Pt))$, keeping both the spectral cost and the cleared denominator bit-width $b$ small enough relative to $q$ for Theorem 2.1 to produce a contradiction.

> [!note] Remark 2.3 — Field trace $\operatorname{Tr}_{K/\mathbb Q}$ as a matrix trace across embeddings
> Viewing $K$ as a $d$-dimensional $\mathbb Q$-vector space ($d = [K:\mathbb Q]$), multiplication by $x \in K$ is a $\mathbb Q$-linear map $m_x : y \mapsto xy$. The **field trace** $\operatorname{Tr}_{K/\mathbb Q}(x)$ is literally the ordinary matrix trace of $m_x$, which equals the sum over all $d$ complex embeddings $\sum_{\sigma : K \hookrightarrow \mathbb C} \sigma(x)$ (for $K = \mathbb Q(\sqrt 2)$, $\operatorname{Tr}(\sqrt 2 - 1) = (\sqrt 2 - 1) + (-\sqrt 2 - 1) = -2$). It is $\mathbb Q$-linear, always lands in $\mathbb Q$, and sends algebraic integers $\mathcal O_K$ into $\mathbb Z$. Choosing a multiplier $\xi \in K$ that is large at one designated embedding $\sigma_0$ and suppressed at all others turns an algebraic tensor $U$ over $K$ into a *rational* tensor $\operatorname{Tr}_{K/\mathbb Q}(\xi U)$ dominated by $\sigma_0(U)$, bridging number-field approximations back to the rational dyadic bound of Theorem 2.1.

> [!note] Remark 2.4 — Vandermonde interpolation, conditioning, and denominator bit-budgets
> Suppose a tensor-valued polynomial $F(b) = \sum_{j=0}^d C_j b^j$ has spectral-price bounds at $d+1$ scalar nodes $b_0, \dots, b_d$. Stacking the evaluations gives the Vandermonde linear system $F(b_i) = \sum_{j=0}^d V_{ij} C_j$ with $V_{ij} = b_i^j$, so $C_j = \sum_i (V^{-1})_{ji} F(b_i)$. Because adding $m$ tensors is a local restriction of their direct sum ($\sum_{i=1}^m T_i \preceq \bigoplus_{i=1}^m T_i$), controlling the node count $d+1$ bounds the **algebraic** spectral price $H(C_j)$ (which is invariant under nonzero scalar rescalings, picking up only $\Delta(S)\log_2(d+1)$). However, the size and denominators of $(V^{-1})_{ji}$ still enter Paper 02 critically through the **arithmetic denominator bit-width $b$** (and $\beta = b/(b+q)$): unlike complex roots of unity (where $V/\sqrt{d+1}$ is unitary and $\kappa_2(V) = 1$), **any** real nodes on a fixed interval suffer exponential Vandermonde conditioning in $d$ (Gautschi 1990; Beckermann 2000 gives $\kappa_2(V) \ge |T_d(i)|/(d+1) \sim (1+\sqrt 2)^d / (2(d+1))$—at $d = 40$, $\kappa_2 \approx 4.0\times 10^{18}$ on equispaced $[-1,1]$, $7.4\times 10^{34}$ on $[0,1]$, and $1.0\times 10^{15}$ even at Chebyshev nodes; see [nla-03](../../docs/nla/03-conditioning.md), §§1–4 for how large $\kappa_2$ amplifies perturbation bounds). Likewise, consecutive integer nodes $\{0,\dots,d\}$ introduce denominators $i!(d-i)!$ whose $2$-adic valuation grows linearly in $d$ for every $i$ ($v_2(i!(d-i)!) \ge d - 2\lceil\log_2(d+1)\rceil$; for general distinct integer nodes this linear $2$-adic growth holds on average over $i$, though a single isolated node such as $0$ in $\{0\}\cup\{1,3,5,\dots\}$ can have $v_2 = 0$). Paper 02 therefore requires $\log\|V^{-1}\|$ and the resulting bit-width $b = O(Pt\log(Pt))$ to remain strictly dominated by the dyadic precision $q$ so that $\beta = b/(b+q)$ stays small.

---

## 4. Formal tensor-network lens: quantization robustness and dual error budgets

Comparing Paper 02 with standard numerical tensor-network error analysis ([nla-02](../../docs/nla/02-svd.md), [tn-01](../../docs/tn/01-mps-geometry.md)) highlights a clean formal duality:

| Aspect | Numerical TN compression (Eckart–Young / TT-rounding) | ATG Paper 02 (Theorem 1.1) |
| :--- | :--- | :--- |
| Direction of bound | **Upper bound** on achievable error for a fixed finite $\chi$ (or $\chi$ needed for error $\varepsilon$) | **Lower bound** on the asymptotic multipartite spectral price $\mathcal P_2(Z_n)/n$ of *any* approximant $Z_n$ |
| Error model | Single-place Archimedean Frobenius error $\lVert Y - Z\rVert_F \le \varepsilon$ over $\mathbb C$ | Hybrid two-place error: Frobenius residual $L$ **plus** arbitrary $2^q$-multiple corruption $G$ under a $b$-bit dyadic grid constraint on $Z$ |
| Role of arithmetic precision | Floating-point roundoff is treated as an uncoupled perturbation bound (machine $\varepsilon_{\text{mach}}$) | Fixed-point bit width $b$ enters structurally via $\beta = b/(b+q)$: bounding denominator precision blocks "cheating" with arbitrarily tiny high-precision cancellations |
| Single-copy vs. asymptotic | Tight at $n = 1$ (singular-value tail $\sum_{k>\chi}\sigma_k^2$) | Loose at $n = 1$ (additive $\Delta(S)\log_2 3$ penalty), tight in the regularized $n \to \infty$ tensor-power limit (11) |

In resource-theoretic terms, Eq. (10)–(11) can be read as an **asymptotic quantization-robustness lower bound** for multipartite graph/shared-label tensors: restricting the approximant $Z_n$ to a $b_n$-bit binary grid while tolerating both vanishing relative Frobenius noise ($\alpha_n \to 0$) and arbitrarily large high-order modular perturbations ($G_n \in 2^{q_n}\mathbb Z$ with $b_n/q_n \to 0$) cannot asymptotically beat the exact Euclidean price $w(Y)$.

---

## 5. Dependency chain and notation boundary into Paper 03

Per the cross-paper dependency table (guide p. 21), Paper 02 cites nine numbered results from Paper 01 (including Prop. 5.2 copying, Thm. 5.3 mean width, Thm. 6.1, Thm. 12.1, and Lemmas 9.5, 15.2, 15.3).

Paper 02 still works **one prime $p$ at a time** (Theorem 16.7 fixes $p$) and states its inequalities in terms of the supremum $\mathcal P_2(Z) = \sup_H H(Z)$. Moving to Paper 03 ([03-adelic-comparison-and-filtrations.md](03-adelic-comparison-and-filtrations.md)) changes two things simultaneously:

1. **Global simultaneous comparison across *all* places $v \in M_K$:** Replaces case-by-case cross-place transfer with a single global height-budget inequality summing local comparison losses over every Archimedean and non-Archimedean place.
2. **Notation boundary ($\mathcal P_2$ vs. $H$):** Paper 03 Theorem A.1 asserts the *existence* of a compatible geometric functional $H$ paired with local probability laws $\{P_{v,\lambda}\}$; one must not silently substitute Paper 02's supremum $\mathcal P_2 = \sup_H H$ for Paper 03's existential $H$ without additional proof.
