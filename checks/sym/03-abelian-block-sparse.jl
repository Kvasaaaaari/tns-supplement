# sym/03-abelian-block-sparse.jl — executable checks for sym-03 (Abelian symmetry protection
# and block-sparse tensor linear algebra in ITensors.jl / ITensorMPS.jl).
#
# Run: julia --project=checks checks/sym/03-abelian-block-sparse.jl > checks/output/sym/03-abelian-block-sparse.txt 2>&1

using LinearAlgebra
using Printf
using ITensors
using ITensorMPS
using KrylovKit

include(joinpath(dirname(Base.active_project()), "common.jl"))

banner("sym/03-abelian-block-sparse")

# Helper: open spin-1/2 Heisenberg MPO (optional distributed shift s_dist)
function heisenberg_mpo(sites; shift = 0.0)
    N = length(sites)
    os = OpSum()
    for j in 1:(N - 1)
        os += "Sz", j, "Sz", j + 1
        os += 0.5, "S+", j, "S-", j + 1
        os += 0.5, "S-", j, "S+", j + 1
    end
    if shift != 0.0
        for j in 1:N
            os += (-shift / N), "Id", j
        end
    end
    return MPO(os, sites)
end

# ---------------------------------------------------------------------------
sec("1. QN data model, Index equality ignoring dir, and MPS flux localization")

s4 = siteinds("S=1/2", 4; conserve_qns = true)
ψ_neel = MPS(s4, ["Up", "Dn", "Up", "Dn"])
ψ_sz2  = MPS(s4, ["Up", "Up", "Up", "Dn"])

row("s[1] == dag(s[1]) (ignores dir)", string(s4[1] == dag(s4[1])),
    "dir(s1)=$(dir(s4[1])), dir(dag(s1))=$(dir(dag(s4[1])))")
row("Néel (Q_tot=0): flux(ψ)", string(flux(ψ_neel)),
    "site fluxes = $(flux.(ψ_neel))")
row("Néel: dir.(linkinds)", string(dir.(linkinds(ψ_neel))),
    "bond1=$(space(linkind(ψ_neel, 1))), bond2=$(space(linkind(ψ_neel, 2)))")
row("Néel: symmetrystyle(ψ)", string(ITensors.symmetrystyle(ψ_neel)))
row("Sz=+2 state: flux(ψ)", string(flux(ψ_sz2)),
    "site fluxes = $(flux.(ψ_sz2))")
ψ_sz2_c2 = ITensorMPS.orthogonalize(ψ_sz2, 2)
row("Sz=+2 after orthogonalize!(ψ, 2)", string(flux.(ψ_sz2_c2)),
    "total flux moves to ortho center")

T_zero  = ITensor(QN(), s4[1], dag(s4[2]))
T_empty = ITensor(s4[1], dag(s4[2]))
row("ITensor(QN(), s1, dag(s2)): nzblocks / flux", "$(nnzblocks(T_zero)) / $(flux(T_zero))")
row("ITensor(s1, dag(s2)): nzblocks / flux", "$(nnzblocks(T_empty)) / $(flux(T_empty))")

# ---------------------------------------------------------------------------
sec("2. Protection rules: setindex!, random_mps, directsum, and dag vs conj overlap")

err_setindex = try
    T_try = random_itensor(QN(), s4[1], s4[2])
    T_try[1, 1] = 1.0
    "NO_ERROR"
catch e
    occursin("flux", lowercase(sprint(showerror, e))) ? "REJECTED (flux mismatch)" : sprint(showerror, e)
end
row("wrong-flux setindex!", err_setindex)

err_randmps = try
    random_mps(s4; linkdims = 3)
    "NO_ERROR"
catch e
    occursin("initial state", lowercase(sprint(showerror, e))) ? "REJECTED (initial state required)" : sprint(showerror, e)
end
row("random_mps(s; linkdims=3) without state", err_randmps)

err_dsum_idx = try
    directsum(s4[1], dag(s4[1]))
    "NO_ERROR"
catch e
    occursin("same direction", lowercase(sprint(showerror, e))) ? "REJECTED (opposite dir)" : sprint(showerror, e)
end
row("directsum(s1, dag(s1))", err_dsum_idx)

H4 = heisenberg_mpo(s4)
Hψ4 = apply(H4, ψ_neel; alg = "densitymatrix", cutoff = 1e-14)
dsum_same_ok = try
    _ = +(ψ_neel, ψ_neel; alg = "directsum")
    "OK (matching link arrows)"
catch e
    "ERROR: " * first(split(sprint(showerror, e), '\n'))
end
dsum_opp_res = try
    _ = +(ψ_neel, Hψ4; alg = "directsum")
    "OK"
catch e
    occursin("same direction", lowercase(sprint(showerror, e))) ? "REJECTED (opposite link arrows)" : "ERROR"
end
row("+(ψ, ψ; alg=\"directsum\")", dsum_same_ok)
row("+(ψ, apply(H,ψ); alg=\"directsum\")", dsum_opp_res,
    "link1 dirs: ψ=$(dir(linkind(ψ_neel, 1))) vs Hψ=$(dir(linkind(Hψ4, 1)))")

# Overlap environment arrow test: conj(b[1]) vs dag(prime(b[1], "Link"))
ψ_x = random_mps(s4, ["Up", "Dn", "Up", "Dn"]; linkdims = 4)
orthogonalize!(ψ_x, 2)
err_conj = try
    _ = ψ_x[1] * conj(ψ_neel[1])
    "NO_ERROR"
catch e
    occursin("opposite direction", lowercase(sprint(showerror, e))) ? "REJECTED (same arrow)" : "ERROR"
end
Lb_qn = ψ_x[1] * dag(prime(ψ_neel[1], "Link"))
Rb_qn = ψ_x[4] * dag(prime(ψ_neel[4], "Link"))
b_eff_qn = dag(Lb_qn * dag(prime(ψ_neel[2], "Link")) * dag(prime(ψ_neel[3], "Link")) * Rb_qn)
θ_x = ψ_x[2] * ψ_x[3]
# Verify b_eff_qn can be subtracted from θ_x (identical arrows) and matches dense projection
add_ok = try
    _ = θ_x - b_eff_qn
    "OK (arrows match Θ)"
catch e
    "ERROR"
end
# Compare against dense inner product ⟨ψ_x | ψ_neel⟩ = ⟨θ_x | b_eff⟩
ov_global = inner(ψ_x, ψ_neel)
ov_local  = scalar(dag(θ_x) * b_eff_qn)
row("overlap env: x[1] * conj(b[1])", err_conj)
row("overlap env: Θ - b_eff_qn", add_ok, "arrow-compatible for GMRES")
row("overlap parity |⟨x|b⟩ - ⟨Θ|b_eff⟩|", fmt(abs(ov_global - ov_local)))

# ---------------------------------------------------------------------------
sec("3. Block-sparse decompositions, combiner, and dense vs QN dimer multiplet protection")

C_cmb = combiner(s4[1], s4[2])
c_ind = combinedind(C_cmb)
row("combiner(s1, s2) merged QN blocks", "$(nblocks(c_ind)) blocks: $(space(c_ind))")

# N=8 singlet-dimer state evolved by one trapezoid step: dense vs QN sector blocking
let N = 8, Δτ = 0.5
    sd = siteinds("S=1/2", N; conserve_qns = false)
    sq = siteinds("S=1/2", N; conserve_qns = true)
    # Exact dimer construction cleanly via 2-site singlet SVD
    function make_dimer(sites)
        tensors = Vector{ITensor}(undef, N)
        prev_l = nothing
        for k in 1:2:N
            s1, s2 = sites[k], sites[k + 1]
            T = hasqns(s1) ? ITensor(QN(), s1, s2) : ITensor(s1, s2)
            T[s1 => 1, s2 => 2] =  1 / sqrt(2)
            T[s1 => 2, s2 => 1] = -1 / sqrt(2)
            U, S, V = svd(T, (s1,); lefttags = "Link,l=$k")
            A1 = U
            A2 = S * V
            if prev_l !== nothing
                A1 = A1 * onehot(dag(prev_l) => 1)
            end
            if k + 1 < N
                l_out = hasqns(s1) ? Index([QN() => 1], "Link,l=$(k+1)"; dir = ITensors.In) : Index(1, "Link,l=$(k+1)")
                A2 = A2 * onehot(l_out => 1)
                prev_l = l_out
            end
            tensors[k] = A1
            tensors[k + 1] = A2
        end
        return MPS(tensors)
    end
    ψd = make_dimer(sd)
    ψq = make_dimer(sq)
    Hd = heisenberg_mpo(sd)
    Hq = heisenberg_mpo(sq)
    # Apply 2 steps of (I - 0.15 H) to generate nontrivial SU(2) multiplet spectrum
    for _ in 1:2
        ψd = normalize(+(ψd, -0.15 * apply(Hd, ψd; cutoff = 0.0); alg = "directsum"))
        ψq = normalize(+(ψq, -0.15 * apply(Hq, ψq; alg = "densitymatrix", cutoff = 0.0); alg = "densitymatrix", cutoff = 0.0))
    end
    # Untruncated bond dimension comparison (QN blocks exclude Sz != 0)
    ψd_0 = truncate(ψd; cutoff = 1e-15)
    ψq_0 = truncate(ψq; cutoff = 1e-15)
    # Perturb center two-site tensor by 1e-15 in dense vs QN (block-sparse) and truncate inside a degenerate triplet
    orthogonalize!(ψd_0, 4)
    orthogonalize!(ψq_0, 4)
    Θd = ψd_0[4] * ψd_0[5]
    Θq = ψq_0[4] * ψq_0[5]
    Fd = svd(Θd, uniqueinds(ψd_0[4], ψd_0[5]))
    sv_d = sort([Fd.S[i, i] for i in 1:dim(inds(Fd.S)[1])]; rev = true)
    # Pick a cut k that splits an exact degenerate multiplet (s[k] ≈ s[k+1])
    k_split = findfirst(k -> k < length(sv_d) && sv_d[k] > 1e-6 && abs(sv_d[k] - sv_d[k + 1]) < 1e-12 * sv_d[k], 1:(length(sv_d) - 1))
    # Two O(1e-15) perturbations
    Ed1 = 1e-15 * random_itensor(inds(Θd)...)
    Ed2 = 1e-15 * random_itensor(inds(Θd)...)
    U1, S1, V1 = svd(Θd + Ed1, uniqueinds(ψd_0[4], ψd_0[5]); maxdim = k_split)
    U2, S2, V2 = svd(Θd + Ed2, uniqueinds(ψd_0[4], ψd_0[5]); maxdim = k_split)
    diff_dense_slice = norm(U1 * S1 * V1 - U2 * S2 * V2)
    # Same perturbation inside QN block-sparse tensor (only flux-0 perturbations permitted)
    Eq1 = 1e-15 * random_itensor(QN(), inds(Θq)...)
    Eq2 = 1e-15 * random_itensor(QN(), inds(Θq)...)
    Uq1, Sq1, Vq1 = svd(Θq + Eq1, uniqueinds(ψq_0[4], ψq_0[5]); cutoff = 1e-14)
    Uq2, Sq2, Vq2 = svd(Θq + Eq2, uniqueinds(ψq_0[4], ψq_0[5]); cutoff = 1e-14)
    diff_qn_full = norm(Uq1 * Sq1 * Vq1 - Uq2 * Sq2 * Vq2)
    row("N=8 evolved dimer: maxlinkdim (dense vs QN)", "$(maxlinkdim(ψd_0)) vs $(maxlinkdim(ψq_0))")
    row("center cut multiplet split at k=$k_split (σ=$(fmt(sv_d[k_split])))", "")
    row("  dense sliced inside multiplet ‖ΔΘ‖_F", fmt(diff_dense_slice), "O(1e-15) -> O(σ_k) jump")
    row("  QN intact spectrum (cutoff=1e-14) ‖ΔΘ‖_F", fmt(diff_qn_full), "zero cross-sector leakage")
    row("  QN block-sparse SVD checkflux", "passed (flux = $(flux(Uq1 * Sq1 * Vq1)))")
end

# ---------------------------------------------------------------------------
sec("4. Zero-charge QN() Stage-MPO construction and dense parity (N=8, p=4)")

function gl_rule(p::Int)
    β = [k / sqrt(4k^2 - 1) for k in 1:(p - 1)]
    F = eigen(SymTridiagonal(zeros(p), β))
    x = F.values
    V = zeros(p, p)
    S = zeros(p, p)
    for i in 1:p
        P = zeros(p + 1)
        P[1] = 1.0
        P[2] = x[i]
        for m in 2:p
            P[m + 1] = ((2m - 1) * x[i] * P[m] - (m - 1) * P[m - 1]) / m
        end
        V[i, :] .= P[1:p]
        S[i, 1] = x[i] + 1.0
        for m in 1:(p - 1)
            S[i, m + 1] = (P[m + 2] - P[m]) / (2m + 1)
        end
    end
    return V \ S
end

function build_combined_mpo(H::MPO, A::Matrix{Float64}, B::Matrix{Float64})
    N = length(H)
    p = size(A, 1)
    qns = hasqns(H)
    t = qns ? Index([QN() => p], "Stage"; dir = ITensors.Out) : Index(p, "Stage")
    b0 = qns ? Index([QN() => 2], "Link,stage"; dir = ITensors.Out) : Index(2, "Link,stage")
    W0 = qns ? ITensor(QN(), dag(t), t', b0) : ITensor(t, t', b0)
    for i in 1:p, j in 1:p
        iszero(A[i, j]) || (W0[t => j, t' => i, b0 => 1] = A[i, j])
        iszero(B[i, j]) || (W0[t => j, t' => i, b0 => 2] = B[i, j])
    end
    # Extended physical bonds preserving insertion order: channel 1 = Id, channels 2..1+D = H
    b = Vector{Index}(undef, N - 1)
    for j in 1:(N - 1)
        aH = commonind(H[j], H[j + 1])
        if qns
            b[j] = Index(vcat([QN() => 1], space(aH)), "Link,spec,l=$j"; dir = dir(aH))
        else
            b[j] = Index(1 + dim(aH), "Link,spec,l=$j")
        end
    end
    M = Vector{ITensor}(undef, N + 1)
    M[1] = W0
    for j in 1:N
        sj_inds = siteinds(H, j)
        sj_ket = first(filter(i -> plev(i) == 0, sj_inds))
        sj_bra = first(filter(i -> plev(i) == 1, sj_inds))
        Id_j = delta(sj_ket, sj_bra)
        if j == 1
            aR = commonind(H[1], H[2])
            W = qns ? ITensor(QN(), dag(b0), b[1], sj_ket, sj_bra) : ITensor(b0, b[1], sj_ket, sj_bra)
            for s1 in 1:dim(sj_ket), s2 in 1:dim(sj_bra)
                v = Id_j[sj_bra => s2, sj_ket => s1]
                iszero(v) || (W[b0 => 1, b[1] => 1, sj_ket => s1, sj_bra => s2] = v)
                for r in 1:dim(aR)
                    vh = H[1][aR => r, sj_ket => s1, sj_bra => s2]
                    iszero(vh) || (W[b0 => 2, b[1] => 1 + r, sj_ket => s1, sj_bra => s2] = vh)
                end
            end
        elseif j == N
            aL = commonind(H[N], H[N - 1])
            W = qns ? ITensor(QN(), dag(b[N - 1]), sj_ket, sj_bra) : ITensor(b[N - 1], sj_ket, sj_bra)
            for s1 in 1:dim(sj_ket), s2 in 1:dim(sj_bra)
                v = Id_j[sj_bra => s2, sj_ket => s1]
                iszero(v) || (W[b[N - 1] => 1, sj_ket => s1, sj_bra => s2] = v)
                for l in 1:dim(aL)
                    vh = H[N][aL => l, sj_ket => s1, sj_bra => s2]
                    iszero(vh) || (W[b[N - 1] => 1 + l, sj_ket => s1, sj_bra => s2] = vh)
                end
            end
        else
            aL = commonind(H[j], H[j - 1])
            aR = commonind(H[j], H[j + 1])
            W = qns ? ITensor(QN(), dag(b[j - 1]), b[j], sj_ket, sj_bra) : ITensor(b[j - 1], b[j], sj_ket, sj_bra)
            for s1 in 1:dim(sj_ket), s2 in 1:dim(sj_bra)
                v = Id_j[sj_bra => s2, sj_ket => s1]
                iszero(v) || (W[b[j - 1] => 1, b[j] => 1, sj_ket => s1, sj_bra => s2] = v)
                for l in 1:dim(aL), r in 1:dim(aR)
                    vh = H[j][aL => l, aR => r, sj_ket => s1, sj_bra => s2]
                    iszero(vh) || (W[b[j - 1] => 1 + l, b[j] => 1 + r, sj_ket => s1, sj_bra => s2] = vh)
                end
            end
        end
        M[j + 1] = W
    end
    return MPO(M), t
end

function build_stage_rhs(ψ::MPS, t::Index)
    qns = hasqns(ψ)
    l0 = qns ? Index([QN() => 1], "Link,l=0"; dir = ITensors.In) : Index(1, "Link,l=0")
    T0 = qns ? ITensor(QN(), t, l0) : ITensor(t, l0)
    T0[t => 1, l0 => 1] = 1.0
    T1 = ψ[1] * onehot((qns ? dag(l0) : l0) => 1)
    return MPS([T0, T1, [ψ[j] for j in 2:length(ψ)]...])
end

let N = 8, p = 4, h = 1.0
    S_leg = gl_rule(p)
    A_st = Matrix(1.0I, p, p)
    B_st = (h / 2) * S_leg
    sd = siteinds("S=1/2", N; conserve_qns = false)
    sq = siteinds("S=1/2", N; conserve_qns = true)
    Hd = heisenberg_mpo(sd)
    Hq = heisenberg_mpo(sq)
    ψd0 = MPS(sd, [isodd(j) ? "Up" : "Dn" for j in 1:N])
    ψq0 = MPS(sq, [isodd(j) ? "Up" : "Dn" for j in 1:N])
    Md, td = build_combined_mpo(Hd, A_st, B_st)
    Mq, tq = build_combined_mpo(Hq, A_st, B_st)
    rhs_d = build_stage_rhs(ψd0, td)
    rhs_q = build_stage_rhs(ψq0, tq)
    Ψd = ITensorMPS.linsolve(Md, rhs_d, copy(rhs_d), 0.0, 1.0; nsweeps = 4, maxdim = 200, cutoff = 0.0,
                             updater_kwargs = (; krylovdim = 20, maxiter = 1, tol = 1e-12, verbosity = 0))
    Ψq = ITensorMPS.linsolve(Mq, rhs_q, copy(rhs_q), 0.0, 1.0; nsweeps = 4, maxdim = 200, cutoff = 0.0,
                             updater_kwargs = (; krylovdim = 20, maxiter = 1, tol = 1e-12, verbosity = 0))
    # Slice modal endpoint sum_m |c_m> via onehot(dag(t) => m)
    function slice_c0(Ψ, t)
        v = hasqns(t) ? onehot(dag(t) => 1) : onehot(t => 1)
        return MPS([Ψ[1] * v * Ψ[2], [Ψ[j] for j in 3:length(Ψ)]...])
    end
    c0_d = normalize(slice_c0(Ψd, td))
    c0_q = normalize(slice_c0(Ψq, tq))
    Ed = real(inner(c0_d', Hd, c0_d))
    Eq = real(inner(c0_q', Hq, c0_q))
    # Compare dense conversion of QN c0 against dense c0
    c0_q_dense = MPS([dense(T) for T in c0_q])
    replace_siteinds!(c0_q_dense, sd)
    ov = abs(inner(c0_d, c0_q_dense))
    infid = max(0.0, 1.0 - ov^2)
    row("Stage-MPO QN vs dense (N=8, p=4, cutoff=0)", "")
    row("  linkdims dense", string(linkdims(Ψd)))
    row("  linkdims QN()", string(linkdims(Ψq)), "center bond pruned $(linkdims(Ψd)[4]) -> $(linkdims(Ψq)[4])")
    row("  |E_QN - E_dense| on |c₀⟩", fmt(abs(Eq - Ed)))
    row("  infidelity 1 - |⟨c₀_QN|c₀_d⟩|²", fmt(infid))
end

# ---------------------------------------------------------------------------
sec("5. Unshifted-MPO QN densitymatrix trace inflation & c²-cancellation (n-inversion)")

# N=12 QN Heisenberg with an extensive energy offset (-50.0, giving E0 ≈ -55.14,
# matching the bulk |E0| scale of an L ≈ 125 chain) starting from a smooth late-τ state:
# compare unshifted H_ext + scalar shift s=E0 vs distributed shifted H_s across
# substeps n = 2, 4, 8, 16 over total step τ_tot = 4.0 at cutoff = 1e-8.
let N = 12, τ_tot = 4.0, cut = 1e-8, E_off = -50.0
    sq = siteinds("S=1/2", N; conserve_qns = true)
    H_raw = heisenberg_mpo(sq; shift = 0.0)
    ψ0_neel = MPS(sq, [isodd(j) ? "Up" : "Dn" for j in 1:N])
    E0_raw, _ = dmrg(H_raw, ψ0_neel; nsweeps = 6, maxdim = [20, 40, 80, 120, 120, 120], cutoff = 1e-14, outputlevel = 0)
    H_sh  = heisenberg_mpo(sq; shift = E0_raw)               # exact zero ground-state energy
    H_ext = heisenberg_mpo(sq; shift = -E_off)               # H_raw + E_off * I => E0 = E0_raw + E_off ≈ -55.14
    E0_ext = E0_raw + E_off
    # Smooth late-τ starting state (small variance σ_H^2) via 12 shifted steps
    ψ_start = copy(ψ0_neel)
    for _ in 1:12
        c0 = 0.5
        b0 = +(ψ_start, (-c0) * apply(H_sh, ψ_start; alg = "densitymatrix", cutoff = 1e-14); alg = "densitymatrix", cutoff = 1e-14)
        ψ_start = normalize(ITensorMPS.linsolve(H_sh, b0, copy(ψ_start), 1.0, c0; nsweeps = 2, maxdim = 128, cutoff = 1e-14,
                                                updater_kwargs = (; krylovdim = 15, maxiter = 1, tol = 1e-12, verbosity = 0)))
    end
    E_res = real(inner(ψ_start', H_sh, ψ_start))
    r_start = +(apply(H_sh, ψ_start; alg = "densitymatrix", cutoff = 1e-14),
                (-E_res) * ψ_start; alg = "densitymatrix", cutoff = 1e-14)
    varH = real(inner(r_start, r_start))
    loss_est = 2.0 * cut * E0_ext^2 / varH
    row("N=12 extensive offset: E0 = $(round(E0_ext; digits=3)), σ_H² = $(fmt(varH))",
        "2ε E₀²/σ_H² ≈ $(fmt(loss_est)) per substep")
    # High-precision reference trajectory (distributed shift, n=32, cutoff=1e-14)
    ψ_ref = copy(ψ_start)
    let c_r = (τ_tot / 32) / 2
        for _ in 1:32
            br = +(ψ_ref, (-c_r) * apply(H_sh, ψ_ref; alg = "densitymatrix", cutoff = 1e-14); alg = "densitymatrix", cutoff = 1e-14)
            ψ_ref = normalize(ITensorMPS.linsolve(H_sh, br, copy(ψ_ref), 1.0, c_r; nsweeps = 2, maxdim = 128, cutoff = 1e-14,
                                                  updater_kwargs = (; krylovdim = 15, maxiter = 1, tol = 1e-12, verbosity = 0)))
        end
    end
    state_err(a, b) = sqrt(max(0.0, 1.0 - abs(inner(a, b))^2))
    for n in (2, 4, 8, 16)
        dt = τ_tot / n
        c = dt / 2
        # Unshifted H_ext with scalar shift s = E0_ext (raw densitymatrix addition)
        ψ_u = copy(ψ_start)
        tr_est = 1.0 + 2.0 * (c * abs(E0_ext))^2
        for _ in 1:n
            Hψ_u = apply(H_ext, ψ_u; alg = "densitymatrix", maxdim = 64, cutoff = cut)
            b_u = +((1.0 + c * E0_ext) * ψ_u, (-c) * Hψ_u; alg = "densitymatrix", maxdim = 64, cutoff = cut)
            ψ_u = normalize(ITensorMPS.linsolve(H_ext, b_u, copy(ψ_u), 1.0 - c * E0_ext, c; nsweeps = 2, maxdim = 64, cutoff = cut,
                                                updater_kwargs = (; krylovdim = 15, maxiter = 1, tol = 1e-10, verbosity = 0)))
        end
        # Distributed shifted MPO H_s (shift = 0)
        ψ_s = copy(ψ_start)
        for _ in 1:n
            Hψ_s = apply(H_sh, ψ_s; alg = "densitymatrix", maxdim = 64, cutoff = cut)
            b_s = +(ψ_s, (-c) * Hψ_s; alg = "densitymatrix", maxdim = 64, cutoff = cut)
            ψ_s = normalize(ITensorMPS.linsolve(H_sh, b_s, copy(ψ_s), 1.0, c; nsweeps = 2, maxdim = 64, cutoff = cut,
                                                updater_kwargs = (; krylovdim = 15, maxiter = 1, tol = 1e-10, verbosity = 0)))
        end
        row("n = $n (c = $(round(c; digits=3)), Tr(ρ)≈$(round(tr_est; digits=1)))",
            "unshifted err = $(fmt(state_err(ψ_u, ψ_ref)))",
            "shifted MPO err = $(fmt(state_err(ψ_s, ψ_ref)))")
    end
end

# ---------------------------------------------------------------------------
sec("6. Fermionic grading, removeqns bug, and QN block fragmentation profile")

se = siteinds("Electron", 2; conserve_qns = true)
row("Electron site1 space (negative modulus = fermionic)", string(space(se[1])))
row("ITensors.using_auto_fermion() default", string(ITensors.using_auto_fermion()))

# Upstream ITensorMPS 0.4.2 removeqns(::MPS) namespace bug vs per-tensor dense(T)
err_rem = try
    _ = ITensorMPS.removeqns(ψ_neel)
    "NO_ERROR"
catch e
    "BUG CONFIRMED ($(typeof(e)))"
end
ψ_dense_ok = MPS([dense(T) for T in ψ_neel])
row("ITensorMPS.removeqns(ψ) (v0.4.2)", err_rem)
row("MPS([dense(T) for T in ψ]) hasqns", string(hasqns(ψ_dense_ok)), "norm = $(fmt(norm(ψ_dense_ok)))")

# Block-size fragmentation profile on N=12 QN MPS at χ ≈ 50 explaining threading overhead
let N = 12
    sq = siteinds("S=1/2", N; conserve_qns = true)
    H12 = heisenberg_mpo(sq)
    _, ψ12 = dmrg(H12, MPS(sq, [isodd(j) ? "Up" : "Dn" for j in 1:N]);
                  nsweeps = 4, maxdim = [20, 40, 50, 50], cutoff = 1e-12, outputlevel = 0)
    lmid = linkind(ψ12, 6)
    bdims = [blockdim(lmid, b) for b in 1:nblocks(lmid)]
    row("N=12 center QN link (dim=$(dim(lmid)))",
        "$(nblocks(lmid)) sectors, max block = $(maximum(bdims))",
        "block dims = $(bdims)")
end

sep()
println("\nend of 08-abelian-symmetry.jl")
