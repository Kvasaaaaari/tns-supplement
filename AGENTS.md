# Project instructions

Standalone numerical-linear-algebra monograph (`docs/01..12-*.md`) reviewing `../imaginary_time_evo/` with executable Julia checks in `checks/`.

## Domain & Exposition Judgment Rules

- **Formula-first & explicit dimensions**: open every derivation with mathematical objects, shapes, and domain; state theorem hypotheses and norms before stability or convergence claims.
- **Two-operator-class spine**: every solver or numerical claim in Parts II–III must identify its operator class — (1) HPD implicit trapezoid $a_0\hat I + a_1\hat H$ (HPD iff $s < E_0 + 2/\Delta\tau$; CG or GMRES; Hermitian indefinite above $E_0 + 2/\Delta\tau$ has no MINRES in KrylovKit 0.10.4, so GMRES is required), vs. (2) non-normal Gauss–Legendre stage operator (complex spectrum, GMRES only, no variational functional, $h\Delta E$ `:quadrature` endpoint amplification vs. $O(1)$ `:modal`).
- **Measurement & tolerance discipline**: use `checks/common.jl` typed helpers (`direct_residual`, `AbsResidualTol`, `RelDiscardedWeightCutoff`, `DualQuantity`, `check_converged!`); never conflate `tol` (local absolute residual), `cutoff` (relative discarded weight, amplitude error $\sim\sqrt{\texttt{cutoff}}$), and `eigsolve_tol`; report solver-reported and directly recomputed quantities separately.
- **Single-owner placement**: Krylov theory lives in Ch. 5, time-stepping/safe shift in Ch. 6, stage non-normality/preconditioning in Ch. 7, and MPS/MPO geometry in Ch. 8 — specialize rather than re-deriving.
- **English prose** in `docs/` and `reviews/`; keep edits minimal and wait for explicit approval before major structural rewrites unless already approved.

## Verification

```bash
bash checks/run_ci.sh
python3 checks/check_links.py --sync --run-julia <NN>
```
