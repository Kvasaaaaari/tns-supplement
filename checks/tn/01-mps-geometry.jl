# tn/01-mps-geometry.jl — checks for tn-01 (MPS/MPO geometry, subspaces, entanglement).
#
# Run from the vault root:
#
#     julia --project=checks checks/tn/01-mps-geometry.jl > checks/output/tn/01-mps-geometry.txt 2>&1

include(joinpath(dirname(Base.active_project()), "common.jl"))
using ITensors, ITensorMPS, KrylovKit, LinearAlgebra, Random, Printf

banner("tn/01-mps-geometry")

"""Open Heisenberg chain, H = sum_j Sz Sz + 1/2 (S+ S- + S- S+), spin 1/2."""
function heisenberg(N)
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
            t = s ⊻ ((1 << (k-1)) | 1 << k)
            H[s+1, t+1] += 0.5
        end
    end
    H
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

"""Site tensors of an MPS approximation of `v` with bond dimension `chi`,
in the (chi_{k-1}, d, chi_k) convention."""
function mps_arrays(v, N, chi)
    sites = siteinds("S=1/2", N)
    psi = MPS(v, sites)
    truncate!(psi; maxdim = chi)
    As = Vector{Array{Float64,3}}()
    for k in 1:N
        if k == 1
            push!(As, reshape(Array(psi[1], sites[1], linkind(psi, 1)), 1, 2, :))
        elseif k == N
            push!(As, reshape(Array(psi[N], linkind(psi, N - 1), sites[N]),
                              :, 2, 1))
        else
            push!(As, Array(psi[k], linkind(psi, k - 1), sites[k],
                            linkind(psi, k)))
        end
    end
    As
end

"""Dense vector of the MPS with site tensors `As` (big-endian site order)."""
function mps_vec(As, N)
    d = size(As[1], 2)
    v = zeros(d^N)
    for cfg in 0:d^N-1
        M = ones(1, 1)
        for k in 1:N
            sk = (cfg ÷ d^(N - k)) % d + 1
            M = M * As[k][:, sk, :]
        end
        v[cfg+1] = M[1, 1]
    end
    v
end

"""Basis of the two-site tangent space at bond (i, i+1): the left and right
environments are held fixed and the two-site tensor runs over a full basis."""
function tangent_basis(As, N, i)
    d = 2
    chil = size(As[i], 1)
    chir = size(As[i+1], 3)
    cols = Vector{Vector{Float64}}()
    meta = Tuple{Int,Int,Int,Int}[]
    for si in 1:d, sj in 1:d, a in 1:chil, b in 1:chir
        v = zeros(d^N)
        for cfg in 0:d^N-1
            s_i = (cfg ÷ d^(N - i)) % d + 1
            s_j = (cfg ÷ d^(N - i - 1)) % d + 1
            (s_i == si && s_j == sj) || continue
            L = ones(1, 1)
            for k in 1:i-1
                sk = (cfg ÷ d^(N - k)) % d + 1
                L = L * As[k][:, sk, :]
            end
            R = ones(1, 1)
            for k in N:-1:i+2
                sk = (cfg ÷ d^(N - k)) % d + 1
                R = As[k][:, sk, :] * R
            end
            v[cfg+1] = L[1, a] * R[b, 1]
        end
        push!(cols, v)
        push!(meta, (si, sj, a, b))
    end
    hcat(cols...), meta
end

"""Check left and right isometry errors ||L*L - I||_F and ||R R* - I||_F around center `c`."""
function gauge_errors(psi::MPS, c::Int)
    orthogonalize!(psi, c)
    N = length(psi)
    s = siteinds(psi)
    maxL = 0.0
    for k in 1:c-1
        linds = k == 1 ? (s[1],) : (linkind(psi, k - 1), s[k])
        M = Array(psi[k], linds..., linkind(psi, k))
        rows = prod(size(M)[1:end-1])
        cols = size(M)[end]
        Q = reshape(M, rows, cols)
        maxL = max(maxL, norm(Q' * Q - I))
    end
    maxR = 0.0
    for k in c+1:N
        rinds = k == N ? (s[N],) : (s[k], linkind(psi, k))
        M = Array(psi[k], linkind(psi, k - 1), rinds...)
        rows = size(M, 1)
        cols = prod(size(M)[2:end])
        Q = reshape(M, rows, cols)
        maxR = max(maxR, norm(Q * Q' - I))
    end
    return maxL, maxR
end

"""Von Neumann S1 and Renyi-1/2 S_{1/2} entropies at bond `b` of MPS `psi`."""
function bond_entropies(psi::MPS, b::Int)
    phi = ITensorMPS.orthogonalize(psi, b)
    linds = b == 1 ? (siteind(phi, 1),) : (linkind(phi, b - 1), siteind(phi, b))
    _, S, _ = svd(phi[b], linds...)
    svals = [S[j, j] for j in 1:dim(S, 1)]
    p = svals .^ 2
    p = p ./ sum(p)
    p = filter(>(1e-30), p)
    S1 = -sum(pk * log(pk) for pk in p)
    S_half = 2.0 * log(sum(sqrt(pk) for pk in p))
    return S1, S_half, svals
end

# ---------------------------------------------------------------- §1 setup
sec("1. The global operator and its spectrum")

N = 8
H = heisenberg(N)
ev = eigvals(Symmetric(H))
E0 = ev[1]
dE = ev[end] - ev[1]
A = Matrix(1.0I, 2^N, 2^N) + (H - E0 * I)
row("N = $N", "E₀ = $(fmt(E0)), Emax = $(fmt(ev[end]))", "ΔE = $(fmt(dE))")
row("A = 1 + (H - E₀)", "κ(A) = $(fmt(cond(A)))", "predicted 1+ΔE = $(fmt(1 + dE))")

ψ0 = eigvecs(Symmetric(H))[:, 1]

# ------------------------------------------- §2 the two-site tangent space
sec("2. Galerkin projection onto the two-site tangent space of an MPS")

sites8 = siteinds("S=1/2", N)
psi8_diag = MPS(ψ0, sites8)
truncate!(psi8_diag; maxdim = 4)
errL, errR = gauge_errors(psi8_diag, 4)
row("gauge isometry (N=8, center=4)", "max‖L*L-I‖ = $(fmt(errL))", "max‖RR*-I‖ = $(fmt(errR))")

for chi in (2, 4)
    As = mps_arrays(ψ0, N, chi)
    v = mps_vec(As, N)
    row("χ = $chi", "‖MPS - ψ₀‖ = $(fmt(norm(v - ψ0)))",
        "max link dim = $(maximum(size(As[k], 1) for k in 2:N))")
    for i in 1:N-1
        P, meta = tangent_basis(As, N, i)
        n = size(P, 2)
        Q = Matrix(qr(P).Q)[:, 1:n]          # orthonormal basis of the same span
        Araw = P' * A * P                    # pencil (P'AP, P'P) kernel
        Aort = Q' * A * Q
        resid = norm(ψ0 - Q * (Q' * ψ0))
        resid_mps = norm(v - Q * (Q' * v))
        row("  bond $i (dim $n)", "κ_orth = $(fmt(cond(Aort))), κ_raw = $(fmt(cond(Araw)))",
            "κ_orth/κ(A) = $(round(cond(Aort)/cond(A); digits = 4));  err(ψ0) = $(fmt(resid));  err(MPS) = $(fmt(resid_mps))")
    end
end

# ------------------------------------ §3 one-site tangent space, for contrast
sec("3. One-site tangent space at the orthogonality centre")

As = mps_arrays(ψ0, N, 4)
for i in (2, 3, 4)
    chil = size(As[i], 1)
    chir = size(As[i], 3)
    cols = Vector{Vector{Float64}}()
    for si in 1:2, a in 1:chil, b in 1:chir
        v = zeros(2^N)
        for cfg in 0:2^N-1
            s_i = (cfg ÷ 2^(N - i)) % 2 + 1
            s_i == si || continue
            L = ones(1, 1)
            for k in 1:i-1
                sk = (cfg ÷ 2^(N - k)) % 2 + 1
                L = L * As[k][:, sk, :]
            end
            R = ones(1, 1)
            for k in N:-1:i+1
                sk = (cfg ÷ 2^(N - k)) % 2 + 1
                R = As[k][:, sk, :] * R
            end
            v[cfg+1] = L[1, a] * R[b, 1]
        end
        push!(cols, v)
    end
    P = hcat(cols...)
    n = size(P, 2)
    Q = Matrix(qr(P).Q)[:, 1:n]
    row("  site $i (dim $n)", "κ_orth = $(fmt(cond(Q' * A * Q))), κ_raw = $(fmt(cond(P' * A * P)))",
        "proj err = $(fmt(norm(ψ0 - Q * (Q' * ψ0))))")
end

# ------------------------------------ §4 physical entanglement scaling & ITE regimes
sec("4. Physical entanglement scaling S_1(N), S_{1/2}(N), and ITE regimes from Neel")

for Nc in (4, 6, 8, 10, 12, 16, 20)
    sites_c = siteinds("S=1/2", Nc; conserve_qns = true)
    Hc = heisenberg_mpo(sites_c, Nc)
    neel = [isodd(j) ? "Up" : "Dn" for j in 1:Nc]
    psi_c = MPS(sites_c, neel)
    e_c, psi_c = dmrg(Hc, psi_c; nsweeps = 12, maxdim = 128, cutoff = 1e-12,
                      noise = 1e-8, outputlevel = 0)
    S1, Sh, _ = bond_entropies(psi_c, Nc ÷ 2)
    chi_mid = dim(linkind(psi_c, Nc ÷ 2))
    row("N = $Nc (gs, cutoff=1e-12)",
        "S1 = $(fmt(S1)), S_{1/2} = $(fmt(Sh))",
        "(1/6)ln(N) = $(fmt(log(Nc)/6)), χ_mid = $chi_mid")
end

# Imaginary-time evolution from Neel (S^z = 0) on N = 12 using exact S^z=0 propagator
function sz0_basis_and_H(N::Int)
    basis = UInt32[]
    idx = zeros(Int32, 1 << N)
    for s in UInt32(0):UInt32((1 << N) - 1)
        if count_ones(s) == N ÷ 2
            push!(basis, s)
            idx[s + 1] = Int32(length(basis))
        end
    end
    m = length(basis)
    H = zeros(m, m)
    for (col, s) in enumerate(basis)
        diag = 0.0
        for k in 0:N-2
            b1 = (s >> k) & UInt32(1)
            b2 = (s >> (k + 1)) & UInt32(1)
            diag += (b1 == 1 ? 0.5 : -0.5) * (b2 == 1 ? 0.5 : -0.5)
            if b1 != b2
                t = s ⊻ ((UInt32(1) << k) | (UInt32(1) << (k + 1)))
                r = idx[t + 1]
                H[r, col] += 0.5
            end
        end
        H[col, col] = diag
    end
    return basis, H
end

let
    N_ite = 12
    basis12, H12_sz0 = sz0_basis_and_H(N_ite)
    F12 = eigen(Symmetric(H12_sz0))
    E0_12 = F12.values[1]
    v_gs12_sz0 = F12.vectors[:, 1]
    # Big-endian Neel state matching MPS site order: site 1 Up (bit N-1 = 1), site 2 Dn (bit N-2 = 0)...
    neel_bits = UInt32(0)
    for j in 1:N_ite
        isodd(j) && (neel_bits |= (UInt32(1) << (N_ite - j)))
    end
    neel_idx = findfirst(==(neel_bits), basis12)
    v_neel_sz0 = zeros(length(basis12))
    v_neel_sz0[neel_idx] = 1.0
    c_neel = F12.vectors' * v_neel_sz0

    sites12_dn = siteinds("S=1/2", N_ite)
    for target_tau in (0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0)
        w_sz0 = F12.vectors * (exp.(-target_tau .* (F12.values .- E0_12)) .* c_neel)
        w_sz0 ./= norm(w_sz0)
        ov = abs(dot(w_sz0, v_gs12_sz0))
        v_full = zeros(1 << N_ite)
        for (k, b) in enumerate(basis12)
            v_full[b + 1] = w_sz0[k]
        end
        psi_tau = MPS(v_full, sites12_dn; cutoff = 1e-12, maxdim = 128)
        S1, Sh, _ = bond_entropies(psi_tau, N_ite ÷ 2)
        row("ITE N=12, τ = $(@sprintf("%.2f", target_tau))",
            "S1 = $(fmt(S1)), S_{1/2} = $(fmt(Sh))",
            "χ_max = $(maxlinkdim(psi_tau)), 1-|⟨ψ|ψ₀⟩| = $(fmt(1.0 - ov))")
    end
end

# ------------------------------------ §5 stage-space topology & QN() pruning
sec("5. Stage-space entanglement, r_mode collapse, and zero-charge QN() pruning (N=8, p=4)")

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

function combined_mpo(H::MPO, t::Index, A::AbstractMatrix, B::AbstractMatrix)
    L = length(H)
    p = size(A, 1)
    use_qns = hasqns(H)
    t_in = dag(t)
    tp = prime(t)
    s = [siteind(H, j; plev = 0) for j in 1:L]
    sp = [siteind(H, j; plev = 1) for j in 1:L]
    aH_r = [commonind(H[j], H[j + 1]) for j in 1:(L - 1)]
    aH_l = [commonind(H[j + 1], H[j]) for j in 1:(L - 1)]

    b0 = use_qns ? Index([QN() => 2], "Link,stage"; dir = ITensors.Out) : Index(2, "Link,stage")
    b0_in = dag(b0)
    b = if use_qns
        [Index(vcat([QN() => 1], space(aH_r[j])), "Link,spec,l=$j"; dir = dir(aH_r[j])) for j in 1:(L - 1)]
    else
        [Index(dim(aH_r[j]) + 1, "Link,spec,l=$j") for j in 1:(L - 1)]
    end
    b_in = [dag(b[j]) for j in 1:(L - 1)]
    make_tensor(inds...) = use_qns ? ITensor(QN(), inds...) : ITensor(0.0, inds...)

    M0 = make_tensor(tp, t_in, b0)
    for i in 1:p, j in 1:p
        iszero(A[i, j]) || (M0[tp => i, t_in => j, b0 => 1] = A[i, j])
        iszero(B[i, j]) || (M0[tp => i, t_in => j, b0 => 2] = B[i, j])
    end

    d1 = dim(s[1]); D1 = dim(aH_r[1])
    M1 = make_tensor(b0_in, b[1], sp[1], s[1])
    for i in 1:d1
        M1[b0_in => 1, b[1] => 1, sp[1] => i, s[1] => i] = 1.0
    end
    for a in 1:D1, i in 1:d1, j in 1:d1
        val = H[1][aH_r[1] => a, sp[1] => i, s[1] => j]
        iszero(val) || (M1[b0_in => 2, b[1] => 1 + a, sp[1] => i, s[1] => j] = val)
    end

    Ms = ITensor[]
    for n in 2:(L - 1)
        dn = dim(s[n]); Dl = dim(aH_l[n - 1]); Dr = dim(aH_r[n])
        Mn = make_tensor(b_in[n - 1], b[n], sp[n], s[n])
        for i in 1:dn
            Mn[b_in[n - 1] => 1, b[n] => 1, sp[n] => i, s[n] => i] = 1.0
        end
        for a in 1:Dl, a2 in 1:Dr, i in 1:dn, j in 1:dn
            val = H[n][aH_l[n - 1] => a, aH_r[n] => a2, sp[n] => i, s[n] => j]
            iszero(val) || (Mn[b_in[n - 1] => 1 + a, b[n] => 1 + a2, sp[n] => i, s[n] => j] = val)
        end
        push!(Ms, Mn)
    end

    dL = dim(s[L]); DL = dim(aH_l[L - 1])
    ML = make_tensor(b_in[L - 1], sp[L], s[L])
    for i in 1:dL
        ML[b_in[L - 1] => 1, sp[L] => i, s[L] => i] = 1.0
    end
    for a in 1:DL, i in 1:dL, j in 1:dL
        val = H[L][aH_l[L - 1] => a, sp[L] => i, s[L] => j]
        iszero(val) || (ML[b_in[L - 1] => 1 + a, sp[L] => i, s[L] => j] = val)
    end
    return MPO(vcat(ITensor[M0, M1], Ms, ITensor[ML]))
end

function stage_mps(t::Index, ψ::MPS, v::AbstractVector)
    use_qns = hasqns(ψ)
    l0 = use_qns ? Index([QN() => 1], "Link,l=0"; dir = ITensors.In) : Index(1, "Link,l=0")
    r1 = use_qns ? ITensor(QN(), t, l0) : ITensor(0.0, t, l0)
    for m in 1:dim(t)
        iszero(v[m]) || (r1[t => m, l0 => 1] = v[m])
    end
    ψ1 = ψ[1] * onehot(dag(l0) => 1)
    return MPS(vcat(ITensor[r1, ψ1], [ψ[j] for j in 2:length(ψ)]))
end

function solve_stage_probe(H_mpo::MPO, psi_in::MPS, h::Real, shift::Real; p::Int = 4, cutoff::Real = 0.0)
    rule = spectral_rule(p)
    c = h / 2
    A_mat = Matrix{Float64}(I, p, p) - c * shift * rule.S_leg
    B_mat = c * rule.S_leg
    use_qns = hasqns(H_mpo)
    t = use_qns ? Index([QN() => p], "Stage"; dir = ITensors.Out) : Index(p, "Stage")
    M = combined_mpo(H_mpo, t, A_mat, B_mat)
    e1 = zeros(p); e1[1] = 1.0
    rhs = stage_mps(t, psi_in, e1)
    Ψ = ITensorMPS.linsolve(M, rhs, copy(rhs), 0.0, 1.0;
                            nsweeps = 4, maxdim = 200, cutoff = cutoff,
                            updater_kwargs = (; krylovdim = 20, maxiter = 1, tol = 1e-12, verbosity = 0),
                            outputlevel = 0)
    return Ψ, t
end

# Prepare dense and QN versions of an evolved N=8 state at τ=0.25 and τ=16.0
p = 4
h = 1.0
sites8_qn = siteinds("S=1/2", N; conserve_qns = true)
H8_qn = heisenberg_mpo(sites8_qn, N)
neel8 = [isodd(j) ? "Up" : "Dn" for j in 1:N]
psi8_neel_qn = MPS(sites8_qn, neel8)
psi8_neel_dn = MPS(sites8, neel8)
H8_dn = heisenberg_mpo(sites8, N)

# Dense vs QN stage bond dims at cutoff = 0.0 from τ=1.0 state
psi_t1_qn = tdvp(H8_qn, -1.0, psi8_neel_qn; time_step = -0.25, nsteps = 4,
                 maxdim = 64, cutoff = 1e-12, nsite = 2, normalize = true, outputlevel = 0)
psi_t1_dn = tdvp(H8_dn, -1.0, psi8_neel_dn; time_step = -0.25, nsteps = 4,
                 maxdim = 64, cutoff = 1e-12, nsite = 2, normalize = true, outputlevel = 0)

Ψ_dn, t_dn = solve_stage_probe(H8_dn, psi_t1_dn, h, E0; p = p, cutoff = 0.0)
Ψ_qn, t_qn = solve_stage_probe(H8_qn, psi_t1_qn, h, E0; p = p, cutoff = 0.0)

dims_dn = [dim(linkind(Ψ_dn, b)) for b in 1:N]
dims_qn = [dim(linkind(Ψ_qn, b)) for b in 1:N]
row("dense stage dims (N=8, cutoff=0)", string(dims_dn), "maxχ = $(maximum(dims_dn))")
row("QN()  stage dims (N=8, cutoff=0)", string(dims_qn), "maxχ = $(maximum(dims_qn))")

# Stage-mode rank r_mode collapse at early (τ=0.0) vs late (τ=16.0) time
psi_t16_qn = tdvp(H8_qn, -16.0, psi8_neel_qn; time_step = -2.0, nsteps = 8,
                  maxdim = 64, cutoff = 1e-12, nsite = 2, normalize = true, outputlevel = 0)
for (label, ps) in (("early (Néel, τ=0)", psi8_neel_qn), ("mid (τ=1.0)", psi_t1_qn), ("late (τ=16.0)", psi_t16_qn))
    Ψs, _ = solve_stage_probe(H8_qn, ps, h, E0; p = p, cutoff = 1e-12)
    S_st, _, svals = bond_entropies(Ψs, 1)
    sv_str = join([@sprintf("%.2e", sv / svals[1]) for sv in svals], ", ")
    r_eff = count(sv -> sv / svals[1] > 1e-3, svals)
    row("stage cut: $label", "S_stage = $(fmt(S_st)), r_mode = $r_eff", "σ/σ₁ = [$sv_str]")
end
