## Review of Chapter 6: time-step systems and the Gauss–Legendre stage solve

I recomputed the $R_1$, $R_2$ entries, the $|R|^{10}$ columns, the trapezoid $\kappa$ table and the HPD-window table by hand, and they are consistent. $R_4(10)$ and $R_4(100)$ agree with their 10th powers, but I did not recompute them independently. The chapter has several actual errors and one diagnosis (the stage operator being “indefinite”) that I think is a coordinate artefact. Findings that go beyond the text are marked **[derived]**; please confirm them with `checks/06-time-step.jl`.

### 0. Headline findings

1. **Stage operator.** In node/B-weighted coordinates it is coercive, with $\mathrm{Sym}(\hat K)=1+\tfrac h2\hat c\hat c^{\mathsf T}\otimes(\hat H-s)$. The chapter’s “indefinite, straddles 0” is a property of the Legendre-coefficient representation, not of the method (§4).
2. **Shift.** The chapter’s criterion $|g|\le1$ is the wrong one. The relevant criterion is **relative dominance of the ground state**, and it reverses the chapter’s verdict. $s\in[E_0,E_0+2/\Delta\tau)$ is dominance-safe, while $s<E_0$ is not (§3).
3. **Dahlquist argument.** The justification for one-step methods is invalid for a real positive spectrum (§2).
4. **Decoupling.** The rejection is sound for $p\ge8$ but weak at the default $p=4$, and the comparison metric is flawed (§4).
5. **Accuracy.** The “solver is not limiting” conclusion compares a _requested_ tolerance with achieved truncation errors. It also omits the $h\Delta E$ amplification of truncation error in the endpoint reconstruction (§5).
6. **Text errors.** There are at least eight (§6), including an inverted Padé ratio in Eqs. (6)–(7), “five orders” that should be seven, and a “×13 per doubling of $p$” that is really per two added stages.

---

### 1. Discretization framework and classifications

#### What the text establishes

||Trapezoid, Eq. (1)|Gauss–Legendre stage, Eq. (2)|
|---|---|---|
|Family|Crank–Nicolson = implicit midpoint ($s=1$)|$s$-stage Gauss collocation RK ($s=p$)|
|Order|2|$2p$ (default $p=4$ → 8)|
|Unknown|new state $\psi'$|Legendre coefficients $\mathbf c=(c_1,\dots,c_p)$|
|RHS|$B_s\psi=[1-c(\hat H-s)]\psi$ (MPO–MPS product)|$\mathbf 1\otimes\psi$ (no product)|
|Operator|$A_s=1+c(\hat H-s)$, $c=\Delta\tau/2$: Hermitian|$K=V\otimes1+\tfrac h2S\otimes(\hat H-s)$: non-Hermitian|
|Endpoint|direct|$\psi'=\psi-h(\hat H-s)c_0$|
|Stability function|$g(z)=\frac{1-z/2}{1+z/2}$|$R_p(z)$, diagonal Padé $[p/p]$|

The two meet at $p=1$, where $V=[1]$, $S=[1]$ and $M(\lambda)=1+z/2$.

#### Collocation → tableau mechanism (Eqs. 3–4)

- The Legendre basis stands in for the Lagrange basis: $V_{im}=P_{m-1}(x_i)$ gives node values, and $S_{im}=\int_{-1}^{x_i}P_{m-1}$ integrates to each node.
- $\ell_j=\sum_m (V^{-1})_{mj}P_{m-1}$ gives $a_{ij}=\tfrac12\sum_m S_{im}(V^{-1})_{mj}$, i.e. $A=\tfrac12SV^{-1}$.
- $\int_{-1}^1P_{m-1}=2\delta_{m1}$ gives $b^{\mathsf T}=e_1^{\mathsf T}V^{-1}$.
- $\theta_i=(x_i+1)/2$ and $Q=SV^{-1}=2A$. The factor $\tfrac12$ is the map from the panel $[-1,1]$ to the step.
- **Order mechanism.** The method has order $d$ iff the node quadrature is exact on degree $\le d-1$. Order is capped at $2s$, attained iff the nodes are zeros of $P_s(2\theta-1)$.
- **Verification in the text.** $B(2s),C(s),D(s)$ hold to $2\times10^{-16}$ for $s=1..4$. $\mathrm{eig}(Q)=2\,\mathrm{eig}(A)$ to $2\times10^{-15}$. The $s=2$ tableau matches ($a_{11}=a_{22}=\tfrac14$, $a_{12,21}=\tfrac14\mp\tfrac{\sqrt3}6$).

|$s$|order|$R_s(\infty)$|
|---|---|---|
|1|2|−1|
|2|4|+1|
|3|6|−1|
|4|8|+1|

#### Review notes

- **Collocation polynomial.** §1 describes “$\psi'(x)=\sum_{m=1}^pc_mP_{m-1}$, degree $p-1$, with $\psi'(-1)=|\psi\rangle$”. Eq. (2) does not impose that.
    - At $p=1$ the polynomial is the constant $(1+\tfrac h2\hat H)^{-1}\psi\neq\psi$.
    - $\sum c_mP_{m-1}$ is the degree-$(p-1)$ interpolant of the _stage values_.
    - The classical collocation polynomial is $u(x)=\psi-\tfrac h2(\hat H-s)\int_{-1}^x q$, of degree $p$ with $u(-1)=\psi$, and (2) says $u'(x_i)=-\tfrac h2(\hat H-s)u(x_i)$.
    - Also, $\psi'$ is used both for this polynomial and for the endpoint state.
- **Tableau formulas.** The display $a_{ij}=\int_{-1}^{\theta_i}\ell_j$, $b_j=\int_{-1}^1\ell_j$ mixes $x\in[-1,1]$ with $\theta\in[0,1]$ and omits the $\tfrac12$. As written $\sum b_j=2$, but Eq. (4) gives $\sum b_j=e_1^{\mathsf T}V^{-1}\mathbf 1=1$.
- **$Q$ is defined twice.** In (4) $Q=SV^{-1}$, and in (15) $Q=V^{-1}S$.
    - They share a spectrum, but the eigenvector matrices differ by $V$. For $Q'=V^{-1}S=V^{-1}(2A)V$, the eigenvectors are $V^{-1}U_A$, so $\kappa(U_{Q'})$ can differ from $\kappa(U_A)$ by up to $\kappa(V)^{\pm1}$ (up to $\kappa(V)^2$ as an upper bound).
    - The claim “$\kappa(U)$ is a property of the Gauss method, not the Legendre basis” holds only up to that factor ($\kappa(V)=1.7$–$5.3$ in the table).
- **Cheaper trapezoid form [derived].** The $p=1$ case suggests a form with no MPO–MPS RHS product. Solve $A_sx=\psi$ and set $\psi'=2x-\psi$, since $h\hat Hx=2(\psi-x)$. This removes the $B_s\psi$ sum-and-truncate step, where stiff content makes $\|B_s\psi\|$ up to $(1+z/2)\|\psi\|$.

---

### 2. Stability boundaries and damping

#### Barriers (text)

- **Order barrier.** An $s$-stage RK has order $\le2s$ (Butcher 1964). Explicit methods have order $\le s$. Gauss attains $2s$ at every $s$.
- **Stability barrier.** An A-stable linear multistep method has order $\le2$ (Dahlquist 1963). One-step Gauss is A-stable at every order.
- **Rational-approximation facts.** Among A-stable rational approximants with $s$ poles, diagonal Padé is the most accurate. Requiring $R(\infty)=0$ drops the order to $2s-1$ (Radau IIA).

#### Stability function (Eqs. 5–7)

$R_s(z)=1-z\,b^{\mathsf T}(I+zA)^{-1}\mathbf 1=\det(I+zA-z\mathbf 1b^{\mathsf T})/\det(I+zA)$. In the code’s basis, $R_s=1-z\,e_1^{\mathsf T}(V+\tfrac z2S)^{-1}\mathbf 1=\det(V-\tfrac z2S)/\det(V+\tfrac z2S)$.

#### Imaginary axis and $z\to\infty$

- $|R_s(iy)|=1$ exactly for all $s$ and $y$. The method is on the stability boundary and dissipates nothing on oscillatory modes. That is ideal for real time and a defect for imaginary time.
- $R_s(\infty)=(-1)^s$. Odd $s$ also flips the sign of an infinitely stiff mode.

|$z$|$R_1$|$R_2$|$R_4$|$\lvert R_4\rvert^{10}$|$e^{-z}$|
|---|---|---|---|---|---|
|1|0.3333|0.3684|0.3679|4.5e-5|0.37|
|10|−0.6667|0.3023|0.0220|2.7e-17|4.5e-5|
|100|−0.9608|0.8869|0.6704|1.8e-2|3.7e-44|

- **Local errors at $z=1$.** They are $3.5\times10^{-2}$, $5.4\times10^{-4}$ and $1.5\times10^{-8}$ for $s=1,2,4$, scaling as $z^{2s+1}$.
- **Trapezoid.** $|g|^{10}=1.7\mathrm{e}{-5},\ 1.7\mathrm{e}{-2},\ 0.67,\ 0.96$ at $z=1,10,100,1000$, with $|g|\approx1-4/z$.
- **A-stable vs L-stable.** All members satisfy $|R|\le1$ for $\mathrm{Re}\,z\ge0$, so all are A-stable. None has $R(\infty)=0$, so none is L-stable.

#### Review

- **Dahlquist argument [derived].** The chapter says a high-order multistep method “would place a step-size restriction exactly on the stiff, high-energy end”.
    - That is only true if you need A-stability on the whole left half-plane. Here $\hat H$ is Hermitian, so $z\in[0,\infty)$ is real.
    - Real-axis stability suffices, and BDF1–6 are stable there. BDF1–2 are even L-stable.
    - The real reasons for one-step collocation are different. There is no history of MPS to store, each extra history state costs another sum-and-truncate, and the method is self-starting.
    - Reword the barrier paragraph accordingly. The “order $2s$” bound is Butcher’s, not Dahlquist’s.
- **Deficiency scales as $2p(p+1)/z$ [derived].** From (7), $c_{p-1}/c_p=p(p+1)$, so $|R_p(z)|\approx1-2p(p+1)/z$. This recovers $4/z$ at $p=1$, and for $p=2$ it gives $12/z$ against the observed $0.113$ at $z=100$. At $p=4$ the onset is $z\sim40$, so raising $p$ moves the failure out quadratically, not just “to larger $z$”.
- **Remedies not discussed.**
    - Radau IIA is L-stable with the same Kronecker structure and system size, at order $2p-1$.
    - Rannacher start-up (a few L-stable steps first) is the standard fix for Crank–Nicolson with rough initial data.
    - Real-axis optimal rational approximants (Cody–Meinardus–Varga, Carathéodory–Fejér, Talbot) converge geometrically on $[0,\infty)$.
- **Eq. (6)/(7) typo.** (7) has positive coefficients ($P_1=1+z/2$, $P_2=1+z/2+z^2/12$), so $R_s(z)=P_s(-z)/P_s(z)$. The text writes $P_s(z)/P_s(-z)$, which at $s=1$ gives $1/g$.

---

### 3. Shift constraints and operator properties

#### HPD conditions (text)

- $A_s$ has eigenvalues $1+c(\lambda-s)$, $c=\Delta\tau/2$. It is HPD **iff $s<E_0+2/\Delta\tau$** (Eq. 9). It is singular at equality and indefinite above.
- $\kappa_2(A_s)=\frac{1+c(\lambda_{\max}-s)}{1+c(\lambda_{\min}-s)}\to1+\tfrac{\Delta\tau}2\Delta E$ at $s=E_0$. For the Heisenberg chain $\Delta E/N\to\ln2$, so $\kappa\approx1+0.347\,N\Delta\tau$ (N=8: 3.56 at $\Delta\tau=1$, 26.6 at 10; N=100, $\Delta\tau=10$: ≈350).
- The Rayleigh-quotient update (11) satisfies $s\ge E_0$ by the variational principle. HPD requires $0\le s-E_0<2/\Delta\tau$ (Eq. 12). On random states, HPD fails for $N=4,\Delta\tau=10$ and for $N=6$ at both step sizes.
- The benchmark fixes $s=E_0$ (`compare_heisenberg.jl:73,91,116`). The text concludes (11) is “safe only in the late stage”.

#### Static vs adaptive shift

||Safe static $s=E_0$|Adaptive $s=E[\psi]$|
|---|---|---|
|HPD|always|only while $s-E_0<2/\Delta\tau$|
|$\lambda_{\min}(A_s)$|1|$1-c(s-E_0)\to0$ at the window edge, so $\kappa$ blows up|
|Needs $E_0$|yes (not available in production)|no|
|Pole in $g$|none|at $s-\lambda=2/\Delta\tau$|

**Where the chapter’s conclusion needs revising [derived].** The text says $s>E_0$ is a failure because low modes have $|g|>1$ (“grow”). In imaginary time the target is the _direction_, so absolute growth of the ground state is renormalized away. The correct criterion is relative dominance, $|g(z_\lambda)|<|g(z_0)|$ for all $\lambda>E_0$, with $z_\lambda=\Delta\tau(\lambda-s)$.

- **$s\in[E_0,E_0+2/\Delta\tau)$.** Here $|g(z_0)|\ge1>|g(z_\lambda)|$ for stiff modes, and the intermediate modes have $g(z_\lambda)<g(z_0)$. Ground-state dominance holds, so the HPD window (9) is exactly the dominance-safe window.
- **$s<E_0$.** Here $z_0>0$, and $|g|$ is _increasing_ for $z>2$, tending to 1. Stiff modes beat the ground state once $z\ge4/z_0$, i.e. $\Delta\tau^2(\lambda_{\max}-s)(E_0-s)\gtrsim4$.
    - For $N=100$, $\Delta E\approx70$, $\Delta\tau=10$, an underestimate of $E_0$ by only $\sim6\times10^{-4}$ makes the normalized iteration drift toward the top of the spectrum.
    - For $R_p$ the threshold is $h^2(\lambda_{\max}-s)(E_0-s)\gtrsim2p(p+1)$.
- **Beyond the window.** For $s>E_0+2/\Delta\tau$, the mode nearest the pole $z=-2$ dominates, which is a resonance.

So the real hazards of Rayleigh-quotient shifts are the pole, $\kappa$ growth and indefiniteness, not amplification. The “safe static $s\le E_0$” advice should read $s\in[E_0,E_0+2/\Delta\tau)$.

**Other points.**

- The random-state table is unrepresentative. For a Néel product state on an open Heisenberg chain, $E=-(N-1)/4$. At $N=6$ that is $-1.25$ against $E_0=-2.494$, so HPD already fails at the first step for $\Delta\tau>1.6$.
- “Standard METTS choice, also the Anderson shift update” is unsupported. METTS has no stepping shift, and the attribution should be checked against `docs/trapezoid.md:523-540`.
- A cheap run-time guard is monotone energy decrease per step, together with a check of $\|\psi'\|/\|\psi\|$ against $g(z_0)$.

---

### 4. Matrix properties and Krylov solver suitability

#### Diagnostics (text)

- At $p=8$: $\|V-V^{\mathsf T}\|=6.17$, $\|VV^{\mathsf T}-V^{\mathsf T}V\|/\|V\|^2=0.44$; for $S$, $5.06$ and $1.35$. The non-normality is that of the Gauss $A$ matrix.
- $M(\lambda)=V+\tfrac h2(\lambda-s)S$ at $p=4$, $h=5$:

|$\lambda$|$\kappa(M)$|Re range|max $\lvert\mathrm{Im}\rvert$|
|---|---|---|---|
|0|2.94|[−0.67, 0.99]|0.91|
|2|15.2|[−2.42, 1.38]|2.87|
|4|21.1|[−4.02, 1.64]|4.63|

- For the assembled $K$ (4 sites, $h=5$): $\kappa=23.2$ ($p=4$) and $36.0$ ($p=8$), and $\min\mathrm{eig}\,\mathrm{Sym}(K)=-7.56$ and $-10.94$.
- **Solver exclusion.** CG, MINRES and Chebyshev need a Hermitian or real-spectrum operator. KrylovKit 0.10.4 reportedly has no MINRES, and GMRES is “the only method with a convergence guarantee”.
- **Trapezoid.** It is HPD, so CG is natural, but GMRES costs only a constant factor ($O(\sqrt\kappa\log\varepsilon^{-1})$ iterations). The code passes no `isposdef`.

#### Review: “indefinite” is a coordinate artefact [derived]

- The $\lambda=0$ row is $M=V$, independent of $h$. So “indefinite for every mode once $h$ is large enough” is wrong as stated. It is a statement about the Legendre–Vandermonde matrix.
- $K=(1+hA\otimes\hat H)(V\otimes1)$ maps coefficients to node space, and pairing coefficient index $m$ with node index $i$ is arbitrary. A free $p\times p$ left-multiplication on the stage leg changes the Krylov problem.
- **Node/B-weighted form.** Gauss methods are algebraically stable, $BA+A^{\mathsf T}B=bb^{\mathsf T}$. With $\bar A=B^{1/2}AB^{-1/2}$ and $\hat c=B^{1/2}\mathbf1$ (so $\|\hat c\|^2=\sum b_i=1$), the operator $\hat K=1+h\bar A\otimes(\hat H-s)$ has  
    $$\mathrm{Sym}(\hat K)=1+\tfrac h2\,\hat c\hat c^{\mathsf T}\otimes(\hat H-s)\ \in\ \bigl[\,1+\tfrac h2(E_0-s),\ 1+\tfrac h2(\lambda_{\max}-s)\bigr].$$
    - The skew part drops out of $\mathrm{Re}\langle y,\hat Ky\rangle$.
    - The interval is the trapezoid interval at $\Delta\tau=h$. Coercivity holds iff $s<E_0+2/h$, which is the same window (9).
    - In orthonormal-Legendre coefficients this is an orthogonal change of variables. Weighting by $\mathrm{diag}(2/(2m-1))^{1/2}$ is the only distortion in the code’s coordinates.
- **Prediction to test.** In these coordinates, $\mathrm{Sym}\ge1$ and $\le1+2.5\cdot2.366=6.9$ for the 4-site, $h=5$, $s=E_0$ case, against the reported $-7.56$.
- **Consequences.**
    - Restarted GMRES($m$) converges for every $m\ge1$ when $\mathrm{Re}\,W(\hat K)>0$ (Eisenstat–Elman–Schultz). The `krylovdim=30`, `maxiter=1`, `nsweeps=10` settings may be compensating for restart stagnation in the bad coordinates. This is a hypothesis to test.
    - Local Galerkin problems inherit the numerical range ($W(P^*\hat KP)\subset W(\hat K)$), so $\sigma_{\min}\ge1$. For a Euclidean-indefinite $K$, compressions have no such guarantee and can be singular. Interlacing-style inheritance of spectrum or $\kappa$ is not available for non-normal operators, which affects the “inherits conditioning” claim in Chapter 7.
    - The cost is a $p\times p$ matrix on the stage leg of the MPO and a diagonal rescaling of the RHS (entries $\sqrt{b_i}$). The reconstruction becomes $\psi'=\psi-h(\hat H-s)\sum_i\sqrt{b_i}\hat y_i$.
- **Exclusion stands.** $\hat K$ is non-Hermitian, so CG and MINRES remain inapplicable. “GMRES is the only method with a guarantee” is fair for the stack, but BiCGStab (if present in this KrylovKit version; I believe recent versions have it) should be named and rejected for its lack of monotone residual.
- **$\kappa$ column mismatch.** The table column $\kappa(1+(\hat H-E_0))=3.37$ is the unscaled operator. The actual trapezoid operator at $h=5$ has $\kappa=1+2.5\cdot2.366=6.9$.
- **“Gapped chain”.** The Heisenberg chain is gapless. $\Delta E\propto N$ holds for any local $H$.

#### Decoupled variant (text)

- It needs complex arithmetic: $Q$ has conjugate-pair eigenvalues ($0.5\pm0.29i$ at $p=2$; $0.18\pm0.23i$ and $0.32\pm0.09i$ at $p=4$).
- The reconstruction (16) has two amplification channels, $\kappa(U)$ and the scalar factors $(1+\tfrac h2(\lambda-s)\Lambda_j)^{-1}$.

|$p$|2|4|6|8|10|
|---|---|---|---|---|---|
|$\kappa(U)$|3.73|45.6|603|8.14e3|1.11e5|
|$\max\lvert U^{-1}\mathbf 1\rvert$|2.0|21.2|249|3.04e3|3.80e4|

- The joint solve has $\kappa(K)\approx23$–$36$. At $p=10$ an error of $10^{-4}$ in the stage vector can become $O(1)$ in $c_0$.

#### Review of the decoupling case

- **Scaling statement.** “Doubling $p$ costs ×13” is wrong. The ×13 (and ×12 for $\max|U^{-1}\mathbf 1|$) is per **two added stages**, so $\kappa(U)\sim e^{1.3p}$. Doubling $p$ from 4 to 8 costs ×178.
- **Default case is weak.** At $p=4$, $\kappa(U)=45.6$ and $\max|\beta|=21.2$, so about 1.3–1.7 digits are lost. That is benign against a $10^{-5}$ truncation floor. The rejection is persuasive for $p\ge8$ only.
- **Metric flaw.** $\kappa(K)$ and $\kappa(U)$ govern different things, and $\kappa(U)$ and $\max|U^{-1}\mathbf1|$ are not invariant under column scaling of $U$. The decisive metric is the componentwise condition of $\mathbf r\mapsto c_0$ along each route, for example $\sum_t|U_{1t}\beta_t|/|c_0|$.
- **“Reconstruction is the bottleneck” is route-independent.** $\psi'=\psi-h(\hat H-s)c_0$ amplifies $\delta c_0$ by up to $h\|\hat H-s\|$ in either route.
- **Cost ledger is missing.**
    - Dense $S$ makes each joint matvec cost $\sim p^2$ MPO applications against $p$ for the decoupled form.
    - The decoupled form is embarrassingly parallel with RHS $=\psi$ (no product).
    - Against that, complex arithmetic costs 2–4×.
- **Decoupling is not tied to Gauss.** A partial-fraction form of a real-axis-optimal rational approximant has no $U$-conditioning problem, because that comes from diagonalizing the Gauss $A$.

---

### 5. Accuracy bottlenecks and mismatches

#### Parameters (text)

||`trapezoid_step`|`spectral_step`|
|---|---|---|
|maxdim, cutoff|200, 1e-10|200, 1e-10|
|nsweeps|1|10|
|krylovdim, gmres_maxiter|10, 1|30, 1|
|residual tolerance|`gmres_tol=1e-12`|hard-coded 1e-12 (absolute)|

- `cutoff=1e-10` is a discarded **weight**, so the amplitude floor is $\sqrt{10^{-10}}=10^{-5}$.
- The text calls this “five orders” above the $10^{-12}$ residual tolerance. It is **seven**.
- **Chapter conclusion.** The solver tolerance is not limiting. Truncation and discretization are, and $R_s$ “cannot be improved by solving (2) more accurately”.

#### Review

- **Requested vs achieved residual.** With $\kappa\approx350$ ($N=100$, $\Delta\tau=10$), the Chebyshev estimate $\tfrac12\sqrt\kappa\ln(2/\text{tol})\approx265$ iterations. `krylovdim=10`, `maxiter=1`, `nsweeps=1` cannot reach $10^{-12}$ unless the local $\kappa$ is far below the global one. The text calls $\kappa=350$ “still modest”, but that depends on these defaults. The comparison should use the achieved `normres`/convergence flags.
- **Truncation is amplified by reconstruction [derived].** An error $\delta c_0$ reaches $\psi'$ amplified by up to $h\Delta E\sim700$ at $N=100$, $h=10$. The effective threshold on $c$ should be $\sim\text{cutoff}/(h\Delta E)^2$. This applies to either route and does not appear in the chapter.
- **The $O(1)$ stiff-mode floor is regime-dependent.**
    - It binds for uniform large steps from a rough initial state (first panel or benchmark runs).
    - On a geometrically growing panel grid, the stiff weight entering panel $k$ is $\sim e^{-\Delta_k\tau_k}$, so the $O(1)$ factor multiplies a negligible amplitude. State which regime the “dominant error” claim covers.
    - Measure contamination in energy, not amplitude, since stiff components carry large $\lambda$.
- **Chapter 10 comparison is a non sequitur.** TDVP reproducing $e^{-\Delta\tau\hat H}$ at $\chi=8$ tests an exact exponential against truncation. It says nothing about $R_s$, and “the linear solve is the smallest of the three” does not follow. If $\chi=8\ge2^{N/2}$, truncation is trivially zero, so $N$ and the exact-$\chi$ threshold should be stated.
- **Recommended ablation harness.** Compare dense mode-wise $R_s(z)$ (exact Padé) against the solve at tolerances $10^{-4}$–$10^{-12}$ against truncation sweeps. Report $\|\psi'-e^{-h\hat H}\psi\|$ and the energy, split into $\delta_{\rm disc}$, $\delta_{\rm solve}$, $\delta_{\rm trunc}$ and $\delta_{\rm recon}$. Energy error is quadratic in state error, but local observables are linear.

---

### 6. Corrections list

|Location|Issue|Fix|
|---|---|---|
|Eqs. (6)–(7)|Ratio inverted|$R_s=P_s(-z)/P_s(z)$|
|§7|“five orders”|seven ($10^{-5}/10^{-12}$)|
|§5|“doubling $p$ costs ×13”|per two added stages (×13.5, ×12); doubling is ×178|
|§1|Polynomial $\psi'(x)$ with $\psi'(-1)=\psi$|interpolant of stage values; collocation polynomial is $u$, degree $p$|
|§1.1|$a_{ij},b_j$ display|add $\tfrac12$ or use $\theta\in[0,1]$ consistently ($\sum b_j=1$)|
|(4) vs (15)|$Q$ defined twice|rename $Q'=V^{-1}S$; correct “property of Gauss” to within $\kappa(V)$|
|§1.1|“Dahlquist barriers” heading|order $2s$ is Butcher; A-stable multistep bound is Dahlquist (and not decisive here)|
|§4|“once $h$ is large enough”|$\lambda=0$ row is $V$ ($h$-independent)|
|§4 table|$\kappa(1+(\hat H-E_0))=3.37$|actual trapezoid $\kappa$ at $h=5$ is 6.9|
|§2|“gapped chain”|Heisenberg is gapless; $\Delta E\propto N$ holds for any local $H$|
|§3|METTS/Anderson attribution|verify or remove|
|§3|$\|g\|\le1$ as safety criterion|use ground-state dominance|
|front matter|`status: final`|reopen until the above are resolved|