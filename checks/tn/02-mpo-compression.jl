# tn/02-mpo-compression.jl — executable checks for tn-02 (MPO construction as
# low-rank operator compression: svdMPO, qn_svdMPO, bipartite SVD, and scale traps).
#
# Run: julia --project=checks checks/tn/02-mpo-compression.jl > checks/output/tn/02-mpo-compression.txt 2>&1

using LinearAlgebra
using Printf
using ITensors
using ITensorMPS

include(joinpath(dirname(Base.active_project()), "common.jl"))

banner("tn/02-mpo-compression")

# ---------------------------------------------------------------------------
sec("1. Exact minimal MPO bond dimensions across benchmark models (Abelian ITensorMPS)")

# 1a. Spin-1/2 Heisenberg (dense vs QN, unshifted vs distributed shift)
let N = 12
    sd = siteinds("S=1/2", N; conserve_qns = false)
    sq = siteinds("S=1/2", N; conserve_qns = true)
    os = OpSum()
    for j in 1:(N - 1)
        os += "Sz", j, "Sz", j + 1
        os += 0.5, "S+", j, "S-", j + 1
        os += 0.5, "S-", j, "S+", j + 1
    end
    os_sh = copy(os)
    for j in 1:N
        os_sh += (-(-5.142) / N), "Id", j
    end
    Hd = MPO(os, sd)
    Hq = MPO(os, sq)
    Hq_sh = MPO(os_sh, sq)
    row("1D Heisenberg (N=12) dense / QN U(1)", "$(maxlinkdim(Hd)) / $(maxlinkdim(Hq))",
        "exact Abelian D = 5 (Id_done, Id_ready, Sz, S+, S-)")
    row("1D Heisenberg (N=12) distributed shift QN", "$(maxlinkdim(Hq_sh))",
        "rank invariant under -(s/N)*Id")
end

# 1b. 1D TFIM (dense, no U(1))
let N = 12
    s = siteinds("S=1/2", N; conserve_qns = false)
    os = OpSum()
    for j in 1:(N - 1)
        os += -1.0, "Sz", j, "Sz", j + 1
    end
    for j in 1:N
        os += -0.5, "Sx", j
    end
    H = MPO(os, s)
    row("1D TFIM (N=12)", "$(maxlinkdim(H))", "exact D = 3")
end

# 1c. 1D Hubbard (Electron, U(1)_N x U(1)_Sz)
let N = 8
    s = siteinds("Electron", N; conserve_qns = true)
    os = OpSum()
    for j in 1:(N - 1)
        os += -1.0, "Cdagup", j, "Cup", j + 1
        os += -1.0, "Cdagup", j + 1, "Cup", j
        os += -1.0, "Cdagdn", j, "Cdn", j + 1
        os += -1.0, "Cdagdn", j + 1, "Cdn", j
    end
    for j in 1:N
        os += 4.0, "Nupdn", j
    end
    H = MPO(os, s)
    row("1D Hubbard (N=8, U(1)_N x U(1)_Sz)", "$(maxlinkdim(H))",
        "Abelian D = 6 (vs SU(2) D = 4)")
end

# 1d. Single-orbital AIM: Wilson chain vs Star geometry (N=10, Electron QN)
let N = 10
    s = siteinds("Electron", N; conserve_qns = true)
    # Wilson chain (inhomogeneous nearest-neighbor hoppings t_n)
    os_w = OpSum()
    os_w += 2.0, "Nupdn", 1
    for j in 1:(N - 1)
        t_j = 0.5^j
        os_w += -t_j, "Cdagup", j, "Cup", j + 1
        os_w += -t_j, "Cdagup", j + 1, "Cup", j
        os_w += -t_j, "Cdagdn", j, "Cdn", j + 1
        os_w += -t_j, "Cdagdn", j + 1, "Cdn", j
    end
    # Star geometry (impurity at site 1 coupled to all bath sites k = 2..N)
    os_star = OpSum()
    os_star += 2.0, "Nupdn", 1
    for k in 2:N
        ek = -1.0 + 2.0 * (k - 2) / (N - 2)
        Vk = 0.25 / sqrt(k - 1)
        os_star += ek, "Ntot", k
        os_star += Vk, "Cdagup", 1, "Cup", k
        os_star += Vk, "Cdagup", k, "Cup", 1
        os_star += Vk, "Cdagdn", 1, "Cdn", k
        os_star += Vk, "Cdagdn", k, "Cdn", 1
    end
    H_w = MPO(os_w, s)
    H_star = MPO(os_star, s)
    row("Single-orbital AIM Wilson chain (N=10, QN)", "$(maxlinkdim(H_w))",
        "Abelian D = 6 (vs SU(2) D = 4)")
    row("Single-orbital AIM Star geometry (N=10, QN)", "$(maxlinkdim(H_star))",
        "exact D = 6 independent of bath size N")
end

# ---------------------------------------------------------------------------
sec("2. Bipartite-cut SVD compression of long-range two-body couplings (N=20)")

# 2a. Exact 3-exponential sum: C_{ij} = sum_{a=1}^3 w_a * λ_a^(j-i), 190 terms
let N = 20
    s = siteinds("S=1/2", N; conserve_qns = true)
    ws = [1.0, 0.4, 0.15]
    λs = [0.85, 0.55, 0.25]
    C = zeros(N, N)
    os = OpSum()
    nterms = 0
    for i in 1:(N - 1), j in (i + 1):N
        val = sum(ws[a] * λs[a]^(j - i) for a in 1:3)
        C[i, j] = val
        os += val, "Sz", i, "Sz", j
        nterms += 1
    end
    # Midpoint bipartite matrix M^(10) = C[1:10, 11:20]
    sv_exp = svdvals(C[1:10, 11:20])
    r_exp = count(σ -> σ > 1e-12 * sv_exp[1], sv_exp)
    H_exp = MPO(os, s; cutoff = 1e-15)
    row("3-exponential C_ij (N=20, $nterms terms)",
        "mid-cut SVD rank r = $r_exp, MPO D = $(maxlinkdim(H_exp))",
        "exact 2 + r = $(2 + r_exp) (100 crossing terms -> $r_exp)")
end

# 2b. Power-law decay C_{ij} = |i - j|^{-2} (N=20, 190 terms, 100 crossing mid-cut)
let N = 20
    s = siteinds("S=1/2", N; conserve_qns = true)
    C = zeros(N, N)
    os = OpSum()
    for i in 1:(N - 1), j in (i + 1):N
        val = 1.0 / (j - i)^2
        C[i, j] = val
        os += val, "Sz", i, "Sz", j
    end
    sv_pl = svdvals(C[1:10, 11:20])
    tot_w = sum(abs2, sv_pl)
    for cut in (1e-14, 1e-10, 1e-6)
        # Predict bipartite rank by discarded squared weight <= cut
        r_pred = findfirst(r -> sum(abs2, sv_pl[(r + 1):end]) <= cut * tot_w, 1:length(sv_pl))
        H_pl = MPO(os, s; cutoff = cut)
        row("power-law |i-j|⁻² (N=20, cutoff=$cut)",
            "bipartite SVD r = $r_pred, MPO D = $(maxlinkdim(H_pl))",
            "expected 2 + r = $(2 + r_pred)")
    end
end

# ---------------------------------------------------------------------------
sec("3. Scale-hierarchy truncation trap in per-bond svdMPO & extensive Jordan scaling")

# 3a. Scale hierarchy within one symmetry sector: large nearest-neighbor J_nn = 1e4
# plus weak long-range J_lr = 1e-3 * |i-j|^{-2} on the same Sz-Sz channel.
# In svdMPO, both enter the same bond matrix M^(n), so σ_lr^2 / σ_nn^2 ~ 1e-14 < cutoff=1e-12.
let N = 8
    s = siteinds("S=1/2", N; conserve_qns = true)
    os = OpSum()
    for i in 1:(N - 1)
        os += 1e4, "Sz", i, "Sz", i + 1
    end
    for i in 1:(N - 1), j in (i + 2):N
        os += 1e-3 / (j - i)^2, "Sz", i, "Sz", j
    end
    H_exact = MPO(os, s; cutoff = 0.0)
    H_cut12 = MPO(os, s; cutoff = 1e-12)
    # Measure long-range expectation difference on a polarized state |↑↑...↑⟩ minus NN energy
    ψ_up = MPS(s, ["Up" for _ in 1:N])
    E_nn_exact = (N - 1) * 1e4 * 0.25
    E_lr_exact = real(inner(ψ_up', H_exact, ψ_up)) - E_nn_exact
    E_lr_cut12 = real(inner(ψ_up', H_cut12, ψ_up)) - E_nn_exact
    row("scale-hierarchy Sz-Sz (J_nn=1e4, J_lr=1e-3)", "")
    row("  cutoff=0.0  MPO D / long-range ⟨H_lr⟩", "$(maxlinkdim(H_exact)) / $(fmt(E_lr_exact))")
    row("  cutoff=1e-12 MPO D / long-range ⟨H_lr⟩", "$(maxlinkdim(H_cut12)) / $(fmt(E_lr_cut12))",
        "rel. loss = $(fmt(abs(E_lr_cut12 - E_lr_exact) / abs(E_lr_exact))) (tail silently dropped)")
end

# 3b. Extensive-vs-intensive operator Schmidt scaling on open Heisenberg MPO:
# Compare the largest (identity/extensive) vs active (intensive) operator Schmidt values
# across chain lengths N = 8, 16, 32, 64 (normalized by 2^(-N/2) Frobenius norm).
for N in (8, 16, 32, 64)
    s = siteinds("S=1/2", N; conserve_qns = false)
    os = OpSum()
    for j in 1:(N - 1)
        os += "Sz", j, "Sz", j + 1
        os += 0.5, "S+", j, "S-", j + 1
        os += 0.5, "S-", j, "S+", j + 1
    end
    H = MPO(os, s)
    # Scale each site tensor by 1/sqrt(2) so operator norm tracks normalized trace inner product Tr(A†B)/2^N
    Hn = MPO([H[j] / sqrt(2.0) for j in 1:N])
    mid = div(N, 2)
    ITensorMPS.orthogonalize!(Hn, mid)
    l_prev = linkind(Hn, mid - 1)
    s_mid = siteinds(Hn, mid)
    _, S_op, _ = svd(Hn[mid], (l_prev, s_mid...))
    svs = sort([S_op[i, i] for i in 1:dim(inds(S_op)[1])]; rev = true)
    # svs[1], svs[2] are the two extensive/identity-channel singular values (scaling ~ sqrt(N)),
    # while svs[3..5] are the three intensive spin-interaction channels (O(1) independent of N).
    row("Heisenberg operator Schmidt (N = $N)",
        "extensive σ₁,σ₂ = $(round(svs[1]; digits=3)), $(round(svs[2]; digits=3))",
        "intensive σ₃..₅ = $(round(svs[3]; digits=3)) (ratio σ₁/σ₃ = $(round(svs[1]/svs[3]; digits=2)))")
end

sep()
println("\nend of 07-mpo-compression.jl")
