# alg/02-dmrg-linsolve.jl — checks for alg-02 (two-site DMRG linsolve, parameter sizing, CG vs GMRES, stage sweeps).
#
# Run from the vault root:
#
#     julia --project=checks checks/alg/02-dmrg-linsolve.jl > checks/output/alg/02-dmrg-linsolve.txt 2>&1

include(joinpath(dirname(Base.active_project()), "common.jl"))
using ITensors, ITensorMPS, KrylovKit, LinearAlgebra, Random, Printf

banner("alg/02-dmrg-linsolve")

"""A = a0 + a1*(H - s) as an MPO, with H the open Heisenberg chain."""
function step_mpo(sites, N, c, s)
    os = OpSum()
    os += (1.0 - c * s), "Id", 1
    for k in 1:N-1
        os += c * 0.5, "S+", k, "S-", k + 1
        os += c * 0.5, "S-", k, "S+", k + 1
        os += c, "Sz", k, "Sz", k + 1
    end
    MPO(os, sites)
end

function heisenberg_mpo(sites, N)
    os = OpSum()
    for k in 1:N-1
        os += 0.5, "S+", k, "S-", k + 1
        os += 0.5, "S-", k, "S+", k + 1
        os += 1.0, "Sz", k, "Sz", k + 1
    end
    MPO(os, sites)
end

function dense_heisenberg(N)
    dim = 1 << N
    H = zeros(dim, dim)
    for s in 0:dim-1
        spins = [(s >> k) & 1 for k in 0:N-1]
        d = 0.0
        for k in 1:N-1
            d += (spins[k] == 1 ? 0.5 : -0.5) * (spins[k+1] == 1 ? 0.5 : -0.5)
        end
        H[s+1, s+1] = d
        for k in 1:N-1
            spins[k] == spins[k+1] && continue
            t = s ⊻ ((1 << (k-1)) | (1 << k))
            H[s+1, t+1] += 0.5
        end
    end
    H
end

"""Exact vector relative distance ||x - xr||_2 / ||xr||_2 (no quadratic cancellation)."""
function vec_relerr(x::MPS, xr::MPS)
    diff = +(x, (-1.0) * xr; alg = "directsum")
    ITensorMPS.orthogonalize!(diff, 1)
    return norm(diff[1]) / norm(xr)
end

"""Relative angular distance between two MPS rays, up to a global sign."""
function relerr(x, xr)
    nx = norm(x); nr = norm(xr)
    ov = abs(inner(x, xr)) / (nx * nr)
    sqrt(max(0.0, 2 - 2 * ov))
end

"""Direct global relative residual ||b - A x||_2 / ||b||_2 (no quadratic expansion)."""
function direct_relres(A::MPO, x::MPS, b::MPS)
    Ax = apply(A, x; alg = "naive", truncate = false)
    r = +(b, (-1.0) * Ax; alg = "directsum")
    ITensorMPS.orthogonalize!(r, 1)
    return norm(r[1]) / norm(b)
end

"""Observer + updater pair that records maxtruncerr, total matvecs, and unconverged solves."""
mutable struct SweepStats <: ITensorMPS.AbstractObserver
    maxtruncerr::Float64
end
SweepStats() = SweepStats(0.0)
function ITensorMPS.measure!(o::SweepStats; spec = nothing, kwargs...)
    isnothing(spec) || (o.maxtruncerr = max(o.maxtruncerr, spec.truncerr))
    return nothing
end

function run_tracked_linsolve(A::MPO, b::MPS, x0::MPS, a0::Number = 0.0, a1::Number = 1.0;
                              nsweeps::Int, maxdim::Int, cutoff::Real, updater_kwargs)
    stats = SweepStats()
    unconverged = Ref(0)
    total_ops = Ref(0)
    total_solves = Ref(0)
    function tracked_updater(problem, init; internal_kwargs, coefficients, kwargs...)
        x, res = ITensorMPS.linsolve_updater(problem, init; internal_kwargs, coefficients, kwargs...)
        total_solves[] += 1
        total_ops[] += res.info.numops
        res.info.converged == 0 && (unconverged[] += 1)
        return x, res
    end
    x = KrylovKit.linsolve(A, b, x0, a0, a1;
                           nsweeps = nsweeps, maxdim = maxdim, cutoff = cutoff,
                           updater = tracked_updater, updater_kwargs = updater_kwargs,
                           observer! = stats, outputlevel = 0)
    return x, stats.maxtruncerr, total_ops[], unconverged[], total_solves[]
end

# ---------------------------------------------------------------- §1 setup
sec("1. Twelve-site Heisenberg chain: exact spectral width and non-eigenstate RHS")

N = 12
dτ = 10.0
c = dτ / 2
sites = siteinds("S=1/2", N)
H = heisenberg_mpo(sites, N)

ψ0 = random_mps(sites; linkdims = 8)
energy, ψ0 = dmrg(H, ψ0; nsweeps = 8, maxdim = 32, cutoff = 1e-12, noise = 1e-8,
                  outputlevel = 0)
E0 = energy
# Exact upper spectral edge E_max via DMRG on -H (avoids hard-coded ΔE estimate)
neg_Emax, _ = dmrg(-1.0 * H, random_mps(sites; linkdims = 8); nsweeps = 8, maxdim = 32,
                   cutoff = 1e-12, noise = 1e-8, outputlevel = 0)
Emax = -neg_Emax
ΔE_12 = Emax - E0
κ_12 = 1.0 + c * ΔE_12
row("N = $N, Δτ = $dτ", "E₀ = $(round(E0; digits = 6)), E_max = $(round(Emax; digits = 6))",
    "ΔE = $(round(ΔE_12; digits = 4)), κ(A) = 1 + cΔE = $(round(κ_12; digits = 3))")

A = step_mpo(sites, N, c, E0)          # A = 1 + c(H - E₀)
B = step_mpo(sites, N, -c, E0)         # B = 1 - c(H - E₀)

# Non-eigenstate RHS: b = B |Néel>, starting guess x0 = |Néel>
ψ_neel = MPS(sites, [isodd(j) ? "Up" : "Dn" for j in 1:N])
b = apply(B, ψ_neel; alg = "densitymatrix", maxdim = 64, cutoff = 1e-14)
x0_neel = copy(ψ_neel)
row("non-eigenstate RHS b = B|Néel⟩", "χ(b) = $(maxlinkdim(b)), ‖b‖ = $(fmt(norm(b)))",
    "‖b - ψ_neel‖ = $(fmt(norm(+(b, -1.0 * ψ_neel; alg = "directsum"))))")

# Near-eigenstate degenerate limit diagnostic: b_gs = B|ψ₀⟩ ≈ |ψ₀⟩ = A⁻¹ b_gs
b_gs = apply(B, ψ0; maxdim = 32, cutoff = 1e-14)
x_gs_trunc16 = truncate(b_gs; maxdim = 16, cutoff = 1e-10)
row("near-eigenstate limit (b_gs = B|ψ₀⟩)",
    "‖b_gs - ψ₀‖ = $(fmt(norm(+(b_gs, -1.0 * ψ0; alg = "directsum"))))",
    "no-solve truncate(b_gs, χ=16) err = $(fmt(vec_relerr(x_gs_trunc16, ψ0)))")

# ------------------------------------------------- §2 reference solution
sec("2. Reference solution (non-eigenstate b = B|Néel⟩, maxdim = 128, cutoff = 1e-14, tol = 1e-14)")

xref = linsolve(A, b, copy(x0_neel); nsweeps = 12, maxdim = 128, cutoff = 1e-14,
                updater_kwargs = (; krylovdim = 30, maxiter = 1, tol = 1e-14,
                                  verbosity = 0))
row("reference", "χ(x_ref) = $(maxlinkdim(xref)), ‖x_ref‖ = $(fmt(norm(xref)))",
    "direct relres = $(fmt(direct_relres(A, xref, b)))")

# ------------------------------------------------- §3 tolerance and cutoff map
sec("3. The (tol, cutoff) map and tolerance calibration on b = B|Néel⟩ (nsweeps = 10)")

row("maxdim = 16 (saturated)", "cutoff = 1e-6 (√ = 1e-3)", "cutoff = 1e-10 (√ = 1e-5)")
for tol in (1e-2, 1e-3, 1e-4, 1e-6, 1e-8, 1e-12)
    cells = String[]
    for cutoff in (1e-6, 1e-10)
        x = linsolve(A, b, copy(x0_neel); nsweeps = 10, maxdim = 16, cutoff = cutoff,
                     updater_kwargs = (; krylovdim = 30, maxiter = 1, tol = tol,
                                       verbosity = 0))
        push!(cells, fmt(vec_relerr(x, xref)))
    end
    row("χ=16 tol = $(tol)", "err = $(cells[1])", "err = $(cells[2])")
end

# Calibration test at unsaturated maxdim = 64, cutoff = 1e-10:
# compare ||b||κ√cutoff (truncation residual floor), κ√cutoff (unit-norm floor), 1e-2·κ√cutoff, ||b||√cutoff/κ, √cutoff/κ, and 1e-12
c_spec = RelDiscardedWeightCutoff(1e-10)
b_nrm = norm(b)
tol_res_floor = b_nrm * κ_12 * amplitude_error_scale(c_spec)     # ||b||κ√cutoff (truncation residual floor)
tol_floor = κ_12 * amplitude_error_scale(c_spec)                 # κ√cutoff (unit-norm floor, still too loose)
tol_h01   = 1e-2 * tol_floor                                     # 1e-2·κ√cutoff
tol_safe_b = balanced_gmres_tol(c_spec, κ_12; b_norm = b_nrm).value  # ||b||√cutoff / κ
tol_safe_1 = balanced_gmres_tol(c_spec, κ_12; b_norm = 1.0).value    # √cutoff / κ
for (lbl, tval) in (("tol = 1e-2", 1e-2),
                    ("tol = ‖b‖κ√cutoff (res. floor)", tol_res_floor),
                    ("tol = 1e-3", 1e-3),
                    ("tol = κ√cutoff (unit-norm floor)", tol_floor),
                    ("tol = 1e-4", 1e-4),
                    ("tol = 1e-2·κ√cutoff", tol_h01),
                    ("tol = ‖b‖√cutoff/κ", tol_safe_b),
                    ("tol = 1e-6", 1e-6),
                    ("tol = √cutoff/κ", tol_safe_1),
                    ("tol = 1e-12", 1e-12))
    x = linsolve(A, b, copy(x0_neel); nsweeps = 10, maxdim = 64, cutoff = 1e-10,
                 updater_kwargs = (; krylovdim = 30, maxiter = 1, tol = tval, verbosity = 0))
    row("χ=64 $lbl ($(fmt(tval)))", "err = $(fmt(vec_relerr(x, xref)))",
        "relres = $(fmt(direct_relres(A, x, b))), χ(x) = $(maxlinkdim(x))")
end

# ------------------------------------------------- §4 sweeps at fixed maxdim
sec("4. Sweeps on step 1 (from |Néel⟩) vs step 2 (from evolved state) at cutoff = 1e-10, tol = 1e-12")

for ns in (1, 2, 3, 5, 8, 12)
    x16 = linsolve(A, b, copy(x0_neel); nsweeps = ns, maxdim = 16, cutoff = 1e-10,
                   updater_kwargs = (; krylovdim = 30, maxiter = 1, tol = 1e-12, verbosity = 0))
    x64 = linsolve(A, b, copy(x0_neel); nsweeps = ns, maxdim = 64, cutoff = 1e-10,
                   updater_kwargs = (; krylovdim = 30, maxiter = 1, tol = 1e-12, verbosity = 0))
    row("step 1 nsweeps = $ns",
        "χ=16: err = $(fmt(vec_relerr(x16, xref)))",
        "χ=64 (χ=$(maxlinkdim(x64))): err = $(fmt(vec_relerr(x64, xref)))")
end

# Step 2: x0 already carries the evolved bond profile (χ = 46), yet remains far from an eigenstate
ψ_step2 = deepcopy(xref)
normalize!(ψ_step2)
b_step2 = apply(B, ψ_step2; alg = "densitymatrix", maxdim = 128, cutoff = 1e-14)
xref_step2 = linsolve(A, b_step2, deepcopy(ψ_step2); nsweeps = 10, maxdim = 128, cutoff = 1e-14,
                      updater_kwargs = (; krylovdim = 30, maxiter = 3, tol = 1e-14, verbosity = 0))
E_step2 = real(inner(ψ_step2', H, ψ_step2))
gs_ov_step2 = abs(inner(ψ0, ψ_step2))
row("step 2 setup (ψ₂ = x_ref / ‖x_ref‖)",
    "χ(ψ₂) = $(maxlinkdim(ψ_step2)), E - E₀ = $(round(E_step2 - E0; digits = 4)), |⟨ψ₀|ψ₂⟩| = $(round(gs_ov_step2; digits = 4))",
    "‖x_ref2 - ψ₂‖/‖x_ref2‖ = $(round(vec_relerr(ψ_step2, xref_step2); digits = 4)), relres(ref2) = $(fmt(direct_relres(A, xref_step2, b_step2)))")
for ns in (1, 2, 3, 5, 8, 12)
    x64_2 = linsolve(A, b_step2, deepcopy(ψ_step2); nsweeps = ns, maxdim = 64, cutoff = 1e-10,
                     updater_kwargs = (; krylovdim = 30, maxiter = 3, tol = 1e-12, verbosity = 0))
    row("step 2 nsweeps = $ns",
        "χ=64 (χ=$(maxlinkdim(x64_2))): err = $(fmt(vec_relerr(x64_2, xref_step2)))",
        "relres = $(fmt(direct_relres(A, x64_2, b_step2)))")
end

# ------------------------------------------------- §5 bond dimension of the solution
sec("5. Truncating the solution: maxdim sweep at tol = 1e-12, cutoff = 0")

for md in (4, 8, 16, 32, 64)
    x = linsolve(A, b, copy(x0_neel); nsweeps = 10, maxdim = md, cutoff = 0.0,
                 updater_kwargs = (; krylovdim = 30, maxiter = 1, tol = 1e-12,
                                   verbosity = 0))
    row("maxdim = $md", "χ(x) = $(maxlinkdim(x))", "err = $(fmt(vec_relerr(x, xref)))")
end

# ------------------------------------------------- §6 local Krylov budget & silent non-convergence
sec("6. Local Krylov budget and silent non-convergence (N=12 and N=6 Neel)")

for (kry, maxit) in ((1, 1), (2, 1), (5, 1), (10, 1), (30, 1), (30, 3))
    x, mte, ops, unconv, nsol = run_tracked_linsolve(
        A, b, copy(x0_neel); nsweeps = 10, maxdim = 16, cutoff = 1e-10,
        updater_kwargs = (; krylovdim = kry, maxiter = maxit, tol = 1e-12, verbosity = 0))
    res = direct_relres(A, x, b)
    row("N=12 krylovdim=$kry, maxiter=$maxit",
        "err = $(fmt(vec_relerr(x, xref)))",
        "relres = $(fmt(res)), maxtruncerr = $(fmt(mte)), unconv = $unconv/$nsol, ops = $ops")
end

N6 = 6
sites6 = siteinds("S=1/2", N6)
H6_mpo = heisenberg_mpo(sites6, N6)
H6_den = dense_heisenberg(N6)
E0_6 = eigvals(Symmetric(H6_den))[1]
psi6_neel = MPS(sites6, [isodd(j) ? "Up" : "Dn" for j in 1:N6])
v6_neel = vec(Array(contract(psi6_neel), sites6...))
c6 = 0.5   # Δτ = 1.0
A6_mpo = step_mpo(sites6, N6, c6, E0_6)
B6_mpo = step_mpo(sites6, N6, -c6, E0_6)
b6 = apply(B6_mpo, psi6_neel; alg = "densitymatrix", maxdim = 64, cutoff = 1e-14)
A6_den = I + c6 * (H6_den - E0_6 * I)
B6_den = I - c6 * (H6_den - E0_6 * I)
x6_exact = A6_den \ (B6_den * v6_neel)

for (kry, maxit) in ((1, 1), (2, 1), (5, 1), (10, 1))
    x, mte, ops, unconv, nsol = run_tracked_linsolve(
        A6_mpo, b6, copy(psi6_neel); nsweeps = 2, maxdim = 8, cutoff = 1e-12,
        updater_kwargs = (; krylovdim = kry, maxiter = maxit, tol = 1e-12, verbosity = 0))
    vx = vec(Array(contract(x), sites6...))
    s_align = dot(vx, x6_exact) < 0 ? -1.0 : 1.0
    serr = norm(s_align .* vx .- x6_exact) / norm(x6_exact)
    res = direct_relres(A6_mpo, x, b6)
    row("N=6 Neel (Δτ=1) krylovdim=$kry",
        "err = $(fmt(serr))",
        "relres = $(fmt(res)), maxtruncerr = $(fmt(mte)), unconv = $unconv/$nsol, ops = $ops")
end

# ------------------------------------------------- §7 CG vs GMRES on HPD trapezoid
sec("7. CG (ishermitian=true, isposdef=true) vs GMRES on HPD trapezoid")

alg_cg = KrylovKit.linselector(x -> x, b6[1], Float64; ishermitian = true, isposdef = true, krylovdim = 10, maxiter = 1, tol = 1e-12)
alg_gm = KrylovKit.linselector(x -> x, b6[1], Float64; ishermitian = false, isposdef = false, krylovdim = 10, maxiter = 1, tol = 1e-12)
row("KrylovKit linselector dispatch", "CG -> $(typeof(alg_cg))", "GMRES -> $(typeof(alg_gm))")

for dτ6 in (0.1, 1.0, 10.0)
    cc = dτ6 / 2
    A6d = step_mpo(sites6, N6, cc, E0_6)
    B6d = step_mpo(sites6, N6, -cc, E0_6)
    b6d = apply(B6d, psi6_neel; alg = "densitymatrix", maxdim = 64, cutoff = 1e-14)
    x6_ex = (I + cc * (H6_den - E0_6 * I)) \ ((I - cc * (H6_den - E0_6 * I)) * v6_neel)
    for (label, is_cg) in (("GMRES", false), ("CG   ", true)), kry in (5, 10)
        kw = is_cg ? (; ishermitian = true, isposdef = true, krylovdim = kry, maxiter = 1, tol = 1e-12, verbosity = 0) :
                     (; ishermitian = false, isposdef = false, krylovdim = kry, maxiter = 1, tol = 1e-12, verbosity = 0)
        x, mte, ops, unconv, nsol = run_tracked_linsolve(
            A6d, b6d, copy(psi6_neel); nsweeps = 2, maxdim = 8, cutoff = 1e-12, updater_kwargs = kw)
        vx = vec(Array(contract(x), sites6...))
        serr = norm(vx .- x6_ex) / norm(x6_ex)
        res = direct_relres(A6d, x, b6d)
        row("N=6 Δτ=$dτ6 $label (k=$kry)",
            "err = $(fmt(serr)), relres = $(fmt(res))",
            "ops = $ops, unconv = $unconv/$nsol")
    end
end

for (label, is_cg) in (("GMRES", false), ("CG   ", true)), kry in (5, 10, 30)
    kw = is_cg ? (; ishermitian = true, isposdef = true, krylovdim = kry, maxiter = 1, tol = 1e-12, verbosity = 0) :
                 (; ishermitian = false, isposdef = false, krylovdim = kry, maxiter = 1, tol = 1e-12, verbosity = 0)
    x, mte, ops, unconv, nsol = run_tracked_linsolve(
        A, b, copy(x0_neel); nsweeps = 10, maxdim = 16, cutoff = 1e-10, updater_kwargs = kw)
    res = direct_relres(A, x, b)
    row("N=12 Δτ=10 $label (k=$kry)",
        "err = $(fmt(vec_relerr(x, xref))), relres = $(fmt(res))",
        "ops = $ops, unconv = $unconv/$nsol")
end

# ------------------------------------------------- §8 small-N stage MPS sweep (N=4, 6)
sec("8. Small-N stage MPS sweep (p=4): init_guess, endpoint, and solver")

function _legendre_all(x::AbstractVector, pmax::Int)
    P = zeros(length(x), pmax + 1)
    P[:, 1] .= 1.0
    pmax >= 1 && (P[:, 2] .= x)
    for n in 1:(pmax - 1)
        P[:, n + 2] .= ((2n + 1) .* x .* P[:, n + 1] .- n .* P[:, n]) ./ (n + 1)
    end
    return P
end

function spectral_rule(p::Int)
    β = [k / sqrt(4k^2 - 1) for k in 1:(p - 1)]
    F = eigen(SymTridiagonal(zeros(p), β))
    x = collect(F.values)
    w = 2.0 .* (F.vectors[1, :] .^ 2)
    P = _legendre_all(x, p)
    V = P[:, 1:p]
    S = zeros(p, p)
    for i in 1:p
        S[i, 1] = x[i] + 1.0
        for m in 2:p
            n = m - 1
            S[i, m] = (P[i, n + 2] - P[i, n]) / (2n + 1)
        end
    end
    S_leg = V \ S
    return (; x, w, V, S, S_leg)
end

function combined_mpo(H::MPO, t::Index, A_mat::AbstractMatrix, B_mat::AbstractMatrix)
    L = length(H)
    p = size(A_mat, 1)
    t_in = dag(t); tp = prime(t)
    s = [siteind(H, j; plev = 0) for j in 1:L]
    sp = [siteind(H, j; plev = 1) for j in 1:L]
    aH_r = [commonind(H[j], H[j + 1]) for j in 1:(L - 1)]
    aH_l = [commonind(H[j + 1], H[j]) for j in 1:(L - 1)]
    b0 = Index(2, "Link,stage"); b0_in = dag(b0)
    b = [Index(dim(aH_r[j]) + 1, "Link,spec,l=$j") for j in 1:(L - 1)]
    b_in = [dag(b[j]) for j in 1:(L - 1)]

    M0 = ITensor(0.0, tp, t_in, b0)
    for i in 1:p, j in 1:p
        iszero(A_mat[i, j]) || (M0[tp => i, t_in => j, b0 => 1] = A_mat[i, j])
        iszero(B_mat[i, j]) || (M0[tp => i, t_in => j, b0 => 2] = B_mat[i, j])
    end

    d1 = dim(s[1]); D1 = dim(aH_r[1])
    M1 = ITensor(0.0, b0_in, b[1], sp[1], s[1])
    for i in 1:d1; M1[b0_in => 1, b[1] => 1, sp[1] => i, s[1] => i] = 1.0; end
    for a in 1:D1, i in 1:d1, j in 1:d1
        val = H[1][aH_r[1] => a, sp[1] => i, s[1] => j]
        iszero(val) || (M1[b0_in => 2, b[1] => 1 + a, sp[1] => i, s[1] => j] = val)
    end

    Ms = ITensor[]
    for n in 2:(L - 1)
        dn = dim(s[n]); Dl = dim(aH_l[n - 1]); Dr = dim(aH_r[n])
        Mn = ITensor(0.0, b_in[n - 1], b[n], sp[n], s[n])
        for i in 1:dn; Mn[b_in[n - 1] => 1, b[n] => 1, sp[n] => i, s[n] => i] = 1.0; end
        for a in 1:Dl, a2 in 1:Dr, i in 1:dn, j in 1:dn
            val = H[n][aH_l[n - 1] => a, aH_r[n] => a2, sp[n] => i, s[n] => j]
            iszero(val) || (Mn[b_in[n - 1] => 1 + a, b[n] => 1 + a2, sp[n] => i, s[n] => j] = val)
        end
        push!(Ms, Mn)
    end

    dL = dim(s[L]); DL = dim(aH_l[L - 1])
    ML = ITensor(0.0, b_in[L - 1], sp[L], s[L])
    for i in 1:dL; ML[b_in[L - 1] => 1, sp[L] => i, s[L] => i] = 1.0; end
    for a in 1:DL, i in 1:dL, j in 1:dL
        val = H[L][aH_l[L - 1] => a, sp[L] => i, s[L] => j]
        iszero(val) || (ML[b_in[L - 1] => 1 + a, sp[L] => i, s[L] => j] = val)
    end
    return MPO(vcat(ITensor[M0, M1], Ms, ITensor[ML]))
end

function stage_mps(t::Index, ψ::MPS, v::AbstractVector)
    l0 = Index(1, "Link,l=0")
    r1 = ITensor(0.0, t, l0)
    for m in 1:dim(t); iszero(v[m]) || (r1[t => m, l0 => 1] = v[m]); end
    ψ1 = ψ[1] * onehot(dag(l0) => 1)
    return MPS(vcat(ITensor[r1, ψ1], [ψ[j] for j in 2:length(ψ)]))
end

function extract_coeff(Ψ::MPS, t::Index, m::Int)
    ITensorMPS.orthogonalize!(Ψ, 1)
    first = (Ψ[1] * onehot(dag(t) => m)) * Ψ[2]
    return MPS(vcat(ITensor[first], [Ψ[j] for j in 3:length(Ψ)]))
end

function run_stage_step(H::MPO, ψ::MPS, h::Real, shift::Real, stiff_scale::Real;
                        p::Int = 4, maxdim::Int = 8, cutoff::Real = 1e-10,
                        nsweeps::Int = 4, nsweeps_1site::Int = 0, krylovdim::Int = 20, tol::Real = 1e-12,
                        init_guess::Symbol = :auto, endpoint::Symbol = :quadrature,
                        solver::Symbol = :coupled, collocation::Symbol = :gauss_legendre)
    rule = spectral_rule(p)
    S_leg = copy(rule.S_leg)
    if collocation === :radau_iia
        S_leg[p, p] += 1.0 / (2p - 1)
    end
    c = h / 2
    eff_init = if init_guess === :auto
        (c * stiff_scale > 1.0) ? (maxlinkdim(ψ) == 1 ? :damped : :rhs) : :euler
    elseif init_guess === :rhs && maxlinkdim(ψ) == 1
        :damped
    else
        init_guess
    end
    c_eff = eff_init === :damped ? c / (1.0 + c * stiff_scale) : Float64(c)
    Hψ = eff_init === :rhs ? nothing : apply(H, ψ; alg = "densitymatrix", maxdim, cutoff)

    stage_res = 0.0
    chi_stage = 0
    local ψb::MPS

    if solver === :coupled
        A_m = Matrix{Float64}(I, p, p) - c * shift * S_leg
        B_m = c * S_leg
        t = Index(p, "Stage")
        M = combined_mpo(H, t, A_m, B_m)
        e1 = zeros(p); e1[1] = 1.0
        rhs = stage_mps(t, ψ, e1)
        init = if eff_init === :rhs
            copy(rhs)
        else
            tg = S_leg[:, 1]
            +(stage_mps(t, ψ, e1 .+ (c_eff * shift) .* tg),
              stage_mps(t, Hψ, (-c_eff) .* tg); alg = "densitymatrix", maxdim, cutoff)
        end
        Ψ = ITensorMPS.linsolve(M, rhs, init, 0.0, 1.0;
                                nsweeps = nsweeps, maxdim = maxdim, cutoff = cutoff,
                                updater_kwargs = (; krylovdim, maxiter = 1, tol, verbosity = 0),
                                outputlevel = 0)
        if nsweeps_1site > 0
            Ψ = ITensorMPS.linsolve(M, rhs, Ψ, 0.0, 1.0;
                                    nsweeps = nsweeps_1site, nsite = 1, maxdim = maxdim, cutoff = cutoff,
                                    updater_kwargs = (; krylovdim, maxiter = 1, tol, verbosity = 0),
                                    outputlevel = 0)
        end
        chi_stage = maxlinkdim(Ψ)
        stage_res = direct_relres(M, Ψ, rhs)
        if endpoint === :modal
            ITensorMPS.orthogonalize!(Ψ, 1)
            ones_t = ITensor(1.0, dag(t))
            first = (Ψ[1] * ones_t) * Ψ[2]
            ψb = MPS(vcat(ITensor[first], [Ψ[j] for j in 3:length(Ψ)]))
            truncate!(ψb; maxdim, cutoff)
        elseif endpoint === :hw
            ITensorMPS.orthogonalize!(Ψ, 1)
            alpha = ITensor(0.0, dag(t))
            for m in 1:p
                ((m - 1) % 2 == (p - 1) % 2) && (alpha[dag(t) => m] = 2.0)
            end
            first = (Ψ[1] * alpha) * Ψ[2]
            delta_ψ = MPS(vcat(ITensor[first], [Ψ[j] for j in 3:length(Ψ)]))
            sgn = iseven(p) ? 1.0 : -1.0
            ψb = +(sgn * ψ, delta_ψ; alg = "densitymatrix", maxdim, cutoff)
        else
            c0 = extract_coeff(Ψ, t, 1)
            Hc0 = apply(H, c0; alg = "densitymatrix", maxdim, cutoff)
            ψb = +(ψ, (h * shift) * c0, (-h) * Hc0; alg = "densitymatrix", maxdim, cutoff)
        end
    else
        Sch = schur(S_leg)
        Z, T = Sch.Z, Sch.T
        g = Z' * vcat([1.0], zeros(p - 1))
        y_blocks = Vector{MPS}(undef, p)
        Hy_blocks = Vector{Union{Nothing, MPS}}(nothing, p)
        idx = p
        res_list = Float64[]
        while idx >= 1
            bsz = (idx >= 2 && abs(T[idx, idx - 1]) > 1e-14) ? 2 : 1
            rng = (idx - bsz + 1):idx
            T_blk = T[rng, rng]
            tb = Index(bsz, "StageB")
            Mb = combined_mpo(H, tb, Matrix{Float64}(I, bsz, bsz) - c * shift .* T_blk, c .* T_blk)
            rhs_b = stage_mps(tb, ψ, g[rng])
            has_off = false
            for k in (idx + 1):p
                tv = @view T[rng, k]
                if norm(tv) > 1e-15
                    has_off = true
                    Hyk = isnothing(Hy_blocks[k]) ? (Hy_blocks[k] = apply(H, y_blocks[k]; alg = "densitymatrix", maxdim, cutoff)) : Hy_blocks[k]
                    rhs_b = +(rhs_b, stage_mps(tb, y_blocks[k], (c * shift) .* tv),
                              stage_mps(tb, Hyk, (-c) .* tv); alg = "densitymatrix", maxdim, cutoff)
                end
            end
            tg = T_blk * g[rng]
            init_b = if eff_init === :rhs
                copy(rhs_b)
            elseif !has_off
                +(stage_mps(tb, ψ, g[rng] .+ (c_eff * shift) .* tg),
                  stage_mps(tb, Hψ, (-c_eff) .* tg); alg = "densitymatrix", maxdim, cutoff)
            else
                +(rhs_b, stage_mps(tb, ψ, (c_eff * shift) .* tg),
                  stage_mps(tb, Hψ, (-c_eff) .* tg); alg = "densitymatrix", maxdim, cutoff)
            end
            Ψb = ITensorMPS.linsolve(Mb, rhs_b, init_b, 0.0, 1.0;
                                     nsweeps = nsweeps, maxdim = maxdim, cutoff = cutoff,
                                     updater_kwargs = (; krylovdim, maxiter = 1, tol, verbosity = 0),
                                     outputlevel = 0)
            chi_stage = max(chi_stage, maxlinkdim(Ψb))
            push!(res_list, direct_relres(Mb, Ψb, rhs_b))
            for (li, gi) in enumerate(rng)
                y_blocks[gi] = extract_coeff(Ψb, tb, li)
            end
            idx -= bsz
        end
        stage_res = maximum(res_list)
        if endpoint === :modal
            w_out = Z' * ones(p)
            terms = [w_out[i] * y_blocks[i] for i in 1:p if abs(w_out[i]) > 1e-15]
            ψb = +(terms...; alg = "densitymatrix", maxdim, cutoff)
        else
            w_c0 = @view Z[1, :]
            terms = [w_c0[i] * y_blocks[i] for i in 1:p if abs(w_c0[i]) > 1e-15]
            c0 = +(terms...; alg = "densitymatrix", maxdim, cutoff)
            Hc0 = apply(H, c0; alg = "densitymatrix", maxdim, cutoff)
            ψb = +(ψ, (h * shift) * c0, (-h) * Hc0; alg = "densitymatrix", maxdim, cutoff)
        end
    end
    return ψb, chi_stage, maxlinkdim(ψb), stage_res
end

for (Ns, md_cap, h_step) in ((4, 4, 4.0), (6, 6, 4.0), (6, 64, 4.0))
    ss = siteinds("S=1/2", Ns)
    Hm = heisenberg_mpo(ss, Ns)
    Hd = dense_heisenberg(Ns)
    F = eigen(Symmetric(Hd))
    E0s = F.values[1]
    dEs = F.values[end] - E0s
    # Start from slightly evolved state (τ = 0.5) so χ_in > 1 (exercises :rhs in :auto vs :euler)
    neel = MPS(ss, [isodd(j) ? "Up" : "Dn" for j in 1:Ns])
    psi_in = tdvp(Hm, -0.5, neel; time_step = -0.25, nsteps = 2, maxdim = md_cap, cutoff = 1e-12, nsite = 2, normalize = true, outputlevel = 0)
    vin = vec(Array(contract(psi_in), ss...))
    vex = F.vectors * (exp.(-h_step .* (F.values .- E0s)) .* (F.vectors' * vin))
    for (solv, ig, ep, coll, nsw, n1s) in ((:coupled, :euler, :quadrature, :gauss_legendre, 4, 0),
                                           (:coupled, :auto, :quadrature, :gauss_legendre, 4, 0),
                                           (:coupled, :auto, :hw, :gauss_legendre, 4, 0),
                                           (:coupled, :auto, :modal, :gauss_legendre, 4, 0),
                                           (:coupled, :auto, :modal, :radau_iia, 4, 0),
                                           (:coupled, :auto, :hw, :gauss_legendre, 2, 2),
                                           (:schur, :auto, :modal, :gauss_legendre, 4, 0))
        ψb, chi_st, chi_end, sres = run_stage_step(Hm, psi_in, h_step, E0s, dEs;
                                                   p = 4, maxdim = md_cap, cutoff = 1e-10,
                                                   nsweeps = nsw, nsweeps_1site = n1s,
                                                   krylovdim = 20, tol = 1e-12,
                                                   init_guess = ig, endpoint = ep,
                                                   solver = solv, collocation = coll)
        vb = vec(Array(contract(ψb), ss...))
        serr = norm(vb .- vex) / norm(vex)
        tag = coll === :radau_iia ? "radau/$ig/$ep" : (n1s > 0 ? "$solv/$ig/$ep(2+2)" : "$solv/$ig/$ep")
        row("N=$Ns maxdim=$md_cap h=$h_step $tag",
            "err = $(fmt(serr)), stage_res = $(fmt(sres))",
            "χ_stage = $chi_st, χ_state = $chi_end")
    end
end

# ---------------------- §9 Stage sweep propagation & hybrid 1+2 vs 2+1 vs 3+0 threshold
sec("9. Stage sweep-count propagation (N=6, p=6, h=4.0 from Neel) and hybrid 2s/1s threshold")

let Ns = 6, h_step = 4.0, p = 6
    ss = siteinds("S=1/2", Ns)
    Hm = heisenberg_mpo(ss, Ns)
    Hd = dense_heisenberg(Ns)
    F = eigen(Symmetric(Hd))
    E0s = F.values[1]
    dEs = F.values[end] - E0s
    neel = MPS(ss, [isodd(j) ? "Up" : "Dn" for j in 1:Ns])
    vin = vec(Array(contract(neel), ss...))
    vex = F.vectors * (exp.(-h_step .* (F.values .- E0s)) .* (F.vectors' * vin))
    for (nsw, n1s, label) in ((1, 0, "1x2s + 0x1s"),
                              (2, 0, "2x2s + 0x1s"),
                              (3, 0, "3x2s + 0x1s"),
                              (4, 0, "4x2s + 0x1s"),
                              (1, 2, "1x2s + 2x1s (premature lock)"),
                              (2, 1, "2x2s + 1x1s (hybrid polish)"))
        ψb, chi_st, chi_end, sres = run_stage_step(Hm, neel, h_step, E0s, dEs;
                                                   p = p, maxdim = 64, cutoff = 1e-10,
                                                   nsweeps = nsw, nsweeps_1site = n1s,
                                                   krylovdim = 20, tol = 1e-8,
                                                   init_guess = :rhs, endpoint = :hw,
                                                   solver = :coupled, collocation = :gauss_legendre)
        vb = vec(Array(contract(ψb), ss...))
        serr = norm(vb .- vex) / norm(vex)
        row("N=6 p=6 h=4.0 (:rhs/:hw) $label",
            "err = $(fmt(serr)), stage_res = $(fmt(sres))",
            "χ_stage = $chi_st, χ_state = $chi_end")
    end
end

sep()
println("\nend of alg/02-dmrg-linsolve.jl")
