# cases/case-a-implicit-ite/03-synthesis.jl — checks for case-a-03 (unified 6-site three-path benchmark and three-pillar convergence).
#
# Run from the vault root:
#
#     julia --project=checks checks/cases/case-a-implicit-ite/03-synthesis.jl > checks/output/cases/case-a-implicit-ite/03-synthesis.txt 2>&1

include(joinpath(dirname(Base.active_project()), "common.jl"))
using ITensors, ITensorMPS, KrylovKit, LinearAlgebra, Random, Printf

banner("cases/case-a-implicit-ite/03-synthesis")

function heisenberg_mpo(sites, N; shift = 0.0)
    os = OpSum()
    if shift != 0.0
        os += -shift, "Id", 1
    end
    for k in 1:N-1
        os += 0.5, "S+", k, "S-", k + 1
        os += 0.5, "S-", k, "S+", k + 1
        os += 1.0, "Sz", k, "Sz", k + 1
    end
    MPO(os, sites)
end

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

function direct_relres(A::MPO, x::MPS, b::MPS)
    Ax = apply(A, x; alg = "naive", truncate = false)
    r = +(b, (-1.0) * Ax; alg = "directsum")
    ITensorMPS.orthogonalize!(r, 1)
    return norm(r[1]) / norm(b)
end

function tracked_linsolve(A::MPO, b::MPS, x0::MPS, a0::Number = 0.0, a1::Number = 1.0;
                          nsweeps::Int, maxdim::Int, cutoff::Real, updater_kwargs)
    ops = Ref(0)
    function u(problem, init; internal_kwargs, coefficients, kwargs...)
        x, res = ITensorMPS.linsolve_updater(problem, init; internal_kwargs, coefficients, kwargs...)
        ops[] += res.info.numops
        return x, res
    end
    x = KrylovKit.linsolve(A, b, x0, a0, a1;
                           nsweeps = nsweeps, maxdim = maxdim, cutoff = cutoff,
                           updater = u, updater_kwargs = updater_kwargs, outputlevel = 0)
    return x, ops[]
end

function tracked_tdvp(Hs::MPO, dτ::Real, ψ::MPS; maxdim::Int, cutoff::Real)
    ops = Ref(0)
    function u(operator, init; internal_kwargs, kwargs...)
        st, res = ITensorMPS.exponentiate_updater(operator, init; internal_kwargs, kwargs...)
        ops[] += res.info.numops
        return st, res
    end
    ψout = tdvp(Hs, -dτ, ψ; time_step = -dτ, nsteps = 1, maxdim = maxdim, cutoff = cutoff,
                nsite = 2, reverse_step = true, normalize = false, updater = u, outputlevel = 0)
    return ψout, ops[]
end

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

function run_stage(H::MPO, ψ::MPS, h::Real, shift::Real, stiff_scale::Real;
                   p::Int = 4, maxdim::Int = 16, cutoff::Real = 1e-10,
                   nsweeps::Int = 4, krylovdim::Int = 20, tol::Real = 1e-12,
                   endpoint::Symbol = :quadrature, collocation::Symbol = :gauss_legendre)
    rule = spectral_rule(p)
    S_leg = copy(rule.S_leg)
    if collocation === :radau_iia
        S_leg[p, p] += 1.0 / (2p - 1)
    end
    c = h / 2
    eff_init = (c * stiff_scale > 1.0) ? (maxlinkdim(ψ) == 1 ? :damped : :rhs) : :euler
    A_m = Matrix{Float64}(I, p, p) - c * shift * S_leg
    B_m = c * S_leg
    t = Index(p, "Stage")
    M = combined_mpo(H, t, A_m, B_m)
    e1 = zeros(p); e1[1] = 1.0
    rhs = stage_mps(t, ψ, e1)
    init = if eff_init === :rhs
        copy(rhs)
    else
        Hψ = apply(H, ψ; alg = "densitymatrix", maxdim, cutoff)
        c_eff = eff_init === :damped ? c / (1.0 + c * stiff_scale) : Float64(c)
        tg = S_leg[:, 1]
        +(stage_mps(t, ψ, e1 .+ (c_eff * shift) .* tg),
          stage_mps(t, Hψ, (-c_eff) .* tg); alg = "densitymatrix", maxdim, cutoff)
    end
    Ψ, ops = tracked_linsolve(M, rhs, init, 0.0, 1.0;
                              nsweeps = nsweeps, maxdim = maxdim, cutoff = cutoff,
                              updater_kwargs = (; krylovdim, maxiter = 1, tol, verbosity = 0))
    chi_stage = maxlinkdim(Ψ)
    sres = direct_relres(M, Ψ, rhs)
    ITensorMPS.orthogonalize!(Ψ, 1)
    if endpoint === :modal
        ones_t = ITensor(1.0, dag(t))
        first = (Ψ[1] * ones_t) * Ψ[2]
        ψb = MPS(vcat(ITensor[first], [Ψ[j] for j in 3:length(Ψ)]))
        truncate!(ψb; maxdim, cutoff)
    elseif endpoint === :hw
        alpha = ITensor(0.0, dag(t))
        for m in 1:p
            ((m - 1) % 2 == (p - 1) % 2) && (alpha[dag(t) => m] = 2.0)
        end
        first = (Ψ[1] * alpha) * Ψ[2]
        delta_ψ = MPS(vcat(ITensor[first], [Ψ[j] for j in 3:length(Ψ)]))
        sgn = iseven(p) ? 1.0 : -1.0
        ψb = +(sgn * ψ, delta_ψ; alg = "densitymatrix", maxdim, cutoff)
    else
        c0 = MPS(vcat(ITensor[(Ψ[1] * onehot(dag(t) => 1)) * Ψ[2]], [Ψ[j] for j in 3:length(Ψ)]))
        Hc0 = apply(H, c0; alg = "densitymatrix", maxdim, cutoff)
        ψb = +(ψ, (h * shift) * c0, (-h) * Hc0; alg = "densitymatrix", maxdim, cutoff)
    end
    return ψb, chi_stage, maxlinkdim(ψb), sres, ops
end

# ---------------------------------------------------------------- Setup
N = 6
sites = siteinds("S=1/2", N)
Hmpo = heisenberg_mpo(sites, N)
Hd = dense_heisenberg(N)
F = eigen(Symmetric(Hd))
E0 = F.values[1]
dE = F.values[end] - E0
Hs_mpo = heisenberg_mpo(sites, N; shift = E0)

neel = MPS(sites, [isodd(j) ? "Up" : "Dn" for j in 1:N])
v_neel = vec(Array(contract(neel), sites...))
v_in = F.vectors * (exp.(-0.25 .* (F.values .- E0)) .* (F.vectors' * v_neel))
v_in ./= norm(v_in)
psi_in = MPS(v_in, sites; cutoff = 1e-12, maxdim = 16)
normalize!(psi_in)

function eval_metrics(ψ::MPS, v_ex_norm::Vector{Float64}, E_ex::Float64)
    w = vec(Array(contract(ψ), sites...))
    w ./= norm(w)
    s = dot(w, v_ex_norm) < 0 ? -1.0 : 1.0
    st_err = norm(s .* w .- v_ex_norm)
    E_mps = real(dot(w, Hd * w))
    return st_err, abs(E_mps - E_ex)
end

# Warmup all code paths before timing
let
    A_w = step_mpo(sites, N, 0.05, E0)
    B_w = step_mpo(sites, N, -0.05, E0)
    b_w = apply(B_w, psi_in; alg = "densitymatrix", maxdim = 16, cutoff = 1e-10)
    tracked_linsolve(A_w, b_w, copy(b_w); nsweeps = 1, maxdim = 16, cutoff = 1e-10,
                     updater_kwargs = (; krylovdim = 10, maxiter = 1, tol = 1e-12, verbosity = 0))
    tracked_linsolve(A_w, b_w, copy(b_w); nsweeps = 1, maxdim = 16, cutoff = 1e-10,
                     updater_kwargs = (; ishermitian = true, isposdef = true, krylovdim = 10, maxiter = 1, tol = 1e-12, verbosity = 0))
    run_stage(Hmpo, psi_in, 0.1, E0, dE; maxdim = 16, cutoff = 1e-10, endpoint = :quadrature)
    run_stage(Hmpo, psi_in, 0.1, E0, dE; maxdim = 16, cutoff = 1e-10, endpoint = :hw)
    run_stage(Hmpo, psi_in, 0.1, E0, dE; maxdim = 16, cutoff = 1e-10, endpoint = :modal)
    run_stage(Hmpo, psi_in, 0.1, E0, dE; maxdim = 16, cutoff = 1e-10, endpoint = :modal, collocation = :radau_iia)
    tracked_tdvp(Hs_mpo, 0.1, psi_in; maxdim = 16, cutoff = 1e-10)
end

# ---------------------------------------------------------------- §1 Three-path 6-site benchmark
sec("1. Unified 6-site Heisenberg benchmark (Δτ = 0.1 and 1.0, maxdim = 16, cutoff = 1e-10)")

wall_records = String[]
for dτ in (0.1, 1.0)
    v_ex = F.vectors * (exp.(-dτ .* (F.values .- E0)) .* (F.vectors' * v_in))
    v_ex ./= norm(v_ex)
    E_ex = real(dot(v_ex, Hd * v_ex))
    c = dτ / 2
    A = step_mpo(sites, N, c, E0)
    B = step_mpo(sites, N, -c, E0)

    # 1a. Trapezoid GMRES
    t0 = time_ns()
    b = apply(B, psi_in; alg = "densitymatrix", maxdim = 16, cutoff = 1e-10)
    x0 = (c * dE > 1.0) ? copy(psi_in) : copy(b)
    x_gm, ops_gm = tracked_linsolve(A, b, x0; nsweeps = 1, maxdim = 16, cutoff = 1e-10,
                                    updater_kwargs = (; krylovdim = 10, maxiter = 1, tol = 1e-12, verbosity = 0))
    t_gm = (time_ns() - t0) / 1e6
    res_gm = direct_relres(A, x_gm, b)
    se_gm, ee_gm = eval_metrics(x_gm, v_ex, E_ex)
    row("Δτ=$dτ Trapezoid [1/1] GMRES",
        "err=$(fmt(se_gm)), dE=$(fmt(ee_gm))",
        "res=$(fmt(res_gm)), ops=$ops_gm, χ=$(maxlinkdim(x_gm))")
    push!(wall_records, @sprintf("Δτ=%.1f Trapezoid [1/1] GMRES: %.2f ms", dτ, t_gm))

    # 1b. Trapezoid CG
    t0 = time_ns()
    b_c = apply(B, psi_in; alg = "densitymatrix", maxdim = 16, cutoff = 1e-10)
    x0_c = (c * dE > 1.0) ? copy(psi_in) : copy(b_c)
    x_cg, ops_cg = tracked_linsolve(A, b_c, x0_c; nsweeps = 1, maxdim = 16, cutoff = 1e-10,
                                    updater_kwargs = (; ishermitian = true, isposdef = true,
                                                      krylovdim = 10, maxiter = 1, tol = 1e-12, verbosity = 0))
    t_cg = (time_ns() - t0) / 1e6
    res_cg = direct_relres(A, x_cg, b_c)
    se_cg, ee_cg = eval_metrics(x_cg, v_ex, E_ex)
    row("Δτ=$dτ Trapezoid [1/1] CG",
        "err=$(fmt(se_cg)), dE=$(fmt(ee_cg))",
        "res=$(fmt(res_cg)), ops=$ops_cg, χ=$(maxlinkdim(x_cg))")
    push!(wall_records, @sprintf("Δτ=%.1f Trapezoid [1/1] CG:    %.2f ms", dτ, t_cg))

    # 2a. Stage p=4 :quadrature
    t0 = time_ns()
    ψq, χsq, χq, rq, ops_q = run_stage(Hmpo, psi_in, dτ, E0, dE; maxdim = 16, cutoff = 1e-10, endpoint = :quadrature)
    t_q = (time_ns() - t0) / 1e6
    se_q, ee_q = eval_metrics(ψq, v_ex, E_ex)
    row("Δτ=$dτ Stage p=4 :quadrature",
        "err=$(fmt(se_q)), dE=$(fmt(ee_q))",
        "res=$(fmt(rq)), ops=$ops_q, χ_st=$χsq, χ=$χq")
    push!(wall_records, @sprintf("Δτ=%.1f Stage p=4 :quadrature: %.2f ms", dτ, t_q))

    # 2b. Stage p=4 :hw
    t0 = time_ns()
    ψh, χsh, χh, rh, ops_h = run_stage(Hmpo, psi_in, dτ, E0, dE; maxdim = 16, cutoff = 1e-10, endpoint = :hw)
    t_h = (time_ns() - t0) / 1e6
    se_h, ee_h = eval_metrics(ψh, v_ex, E_ex)
    row("Δτ=$dτ Stage p=4 :hw",
        "err=$(fmt(se_h)), dE=$(fmt(ee_h))",
        "res=$(fmt(rh)), ops=$ops_h, χ_st=$χsh, χ=$χh")
    push!(wall_records, @sprintf("Δτ=%.1f Stage p=4 :hw:         %.2f ms", dτ, t_h))

    # 2c. Stage p=4 :modal
    t0 = time_ns()
    ψm, χsm, χm, rm, ops_m = run_stage(Hmpo, psi_in, dτ, E0, dE; maxdim = 16, cutoff = 1e-10, endpoint = :modal)
    t_m = (time_ns() - t0) / 1e6
    se_m, ee_m = eval_metrics(ψm, v_ex, E_ex)
    row("Δτ=$dτ Stage p=4 :modal",
        "err=$(fmt(se_m)), dE=$(fmt(ee_m))",
        "res=$(fmt(rm)), ops=$ops_m, χ_st=$χsm, χ=$χm")
    push!(wall_records, @sprintf("Δτ=%.1f Stage p=4 :modal:      %.2f ms", dτ, t_m))

    # 2d. Stage p=4 Radau IIA (:modal)
    t0 = time_ns()
    ψr, χsr, χr, rr, ops_r = run_stage(Hmpo, psi_in, dτ, E0, dE; maxdim = 16, cutoff = 1e-10, endpoint = :modal, collocation = :radau_iia)
    t_r = (time_ns() - t0) / 1e6
    se_r, ee_r = eval_metrics(ψr, v_ex, E_ex)
    row("Δτ=$dτ Stage p=4 Radau IIA",
        "err=$(fmt(se_r)), dE=$(fmt(ee_r))",
        "res=$(fmt(rr)), ops=$ops_r, χ_st=$χsr, χ=$χr")
    push!(wall_records, @sprintf("Δτ=%.1f Stage p=4 Radau IIA:   %.2f ms", dτ, t_r))

    # 3. 2-site TDVP (reverse_step=true)
    t0 = time_ns()
    ψt, ops_t = tracked_tdvp(Hs_mpo, dτ, psi_in; maxdim = 16, cutoff = 1e-10)
    t_t = (time_ns() - t0) / 1e6
    se_t, ee_t = eval_metrics(ψt, v_ex, E_ex)
    row("Δτ=$dτ 2-site TDVP (rev=true)",
        "err=$(fmt(se_t)), dE=$(fmt(ee_t))",
        "res=n/a, ops=$ops_t, χ=$(maxlinkdim(ψt))")
    push!(wall_records, @sprintf("Δτ=%.1f 2-site TDVP:           %.2f ms", dτ, t_t))
end

# ---------------------------------------------------------------- §2 Three-pillar convergence protocol check
sec("2. Three-pillar convergence check (N=6, Stage p=4 at h=1.0 and DMRG eigenstate)")

let
    v_ex = F.vectors * (exp.(-1.0 .* (F.values .- E0)) .* (F.vectors' * v_in))
    v_ex ./= norm(v_ex)
    E_ex = real(dot(v_ex, Hd * v_ex))
    for (md, cut, ep) in ((6, 1e-10, :quadrature), (6, 1e-10, :modal),
                          (16, 1e-10, :quadrature), (16, 1e-14, :quadrature))
        ψp, χsp, χp, rp, _ = run_stage(Hmpo, psi_in, 1.0, E0, dE; maxdim = md, cutoff = cut, endpoint = ep)
        sep_val, eep_val = eval_metrics(ψp, v_ex, E_ex)
        row("pillar1+2 md=$md cut=$cut $ep",
            "χ_st/md=$χsp/$md, state_err=$(fmt(sep_val))",
            "dE=$(fmt(eep_val)), stage_res=$(fmt(rp)), χ_end=$χp")
    end

    # Pillar 3: energy variance vs direct residual on converged N=6 DMRG ground state
    e6, psi6_gs = dmrg(Hmpo, psi_in; nsweeps = 8, maxdim = 16, cutoff = 1e-14, outputlevel = 0)
    h2_6 = real(inner(psi6_gs, apply(Hmpo, apply(Hmpo, psi6_gs); maxdim = 64, cutoff = 1e-14)))
    var_6 = max(0.0, h2_6 - e6^2)
    Hψ6 = apply(Hmpo, psi6_gs; alg = "naive", truncate = false)
    r6 = +(Hψ6, (-e6) * psi6_gs; alg = "directsum")
    ITensorMPS.orthogonalize!(r6, 1)
    row("pillar3 DMRG N=6 (maxdim=16, cut=1e-14)",
        "|E-E0|=$(fmt(abs(e6 - E0))), var=$(fmt(var_6))",
        "√var=$(fmt(sqrt(var_6))), direct_res=$(fmt(norm(r6[1])))")
end

sec("3. Warmed-up wall times (non-deterministic across runs)")
for wline in wall_records
    println(wline)
end
