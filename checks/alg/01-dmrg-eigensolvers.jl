# alg/01-dmrg-eigensolvers.jl — checks for alg-01 (DMRG as alternating Rayleigh-Ritz, variance vs residual, N=16/20 S^z=0 Lanczos).
#
# Run from the vault root:
#
#     julia --project=checks checks/alg/01-dmrg-eigensolvers.jl > checks/output/alg/01-dmrg-eigensolvers.txt 2>&1

include(joinpath(dirname(Base.active_project()), "common.jl"))
using ITensors, ITensorMPS, KrylovKit, LinearAlgebra, Random, Printf

banner("alg/01-dmrg-eigensolvers")

# ---------------------------------------------------------------- builders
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

"""Matrix-free S^z = 0 sector Heisenberg operator for even N."""
function sz0_heisenberg_op(N::Int)
    basis = UInt32[]
    idx = zeros(Int32, 1 << N)
    for s in UInt32(0):UInt32((1 << N) - 1)
        if count_ones(s) == N ÷ 2
            push!(basis, s)
            idx[s + 1] = Int32(length(basis))
        end
    end
    m = length(basis)
    diag = Vector{Float64}(undef, m)
    @inbounds for col in 1:m
        s = basis[col]
        d = 0.0
        for k in 0:N-2
            b1 = (s >> k) & UInt32(1)
            b2 = (s >> (k + 1)) & UInt32(1)
            d += (b1 == 1 ? 0.5 : -0.5) * (b2 == 1 ? 0.5 : -0.5)
        end
        diag[col] = d
    end
    function matvec(v::AbstractVector{Float64})
        w = diag .* v
        @inbounds for col in 1:m
            s = basis[col]
            vc = 0.5 * v[col]
            for k in 0:N-2
                b1 = (s >> k) & UInt32(1)
                b2 = (s >> (k + 1)) & UInt32(1)
                if b1 != b2
                    t = s ⊻ ((UInt32(1) << k) | (UInt32(1) << (k + 1)))
                    w[idx[t + 1]] += vc
                end
            end
        end
        return w
    end
    return m, matvec
end

# -------------------------------------------- §1 DMRG against the exact energy
sec("1. DMRG ground-state energy against a dense Krylov reference")

let
    for N in (8, 10, 12)
        sites = siteinds("S=1/2", N)
        Hmpo = heisenberg_mpo(sites, N)
        Hd = dense_heisenberg(N)
        exact, _ = eigsolve(Hd, normalize!(randn(size(Hd, 1))), 1, :SR; ishermitian = true,
                            tol = 1e-13, krylovdim = 60, maxiter = 200)
        ψ = random_mps(sites; linkdims = 8)
        e_dmrg, ψ = dmrg(Hmpo, ψ; nsweeps = 8, maxdim = 64, cutoff = 1e-12, noise = 1e-8,
                         outputlevel = 0, eigsolve_tol = 1e-12, eigsolve_krylovdim = 3)
        row("N = $N", "exact = $(round(exact[1]; digits = 8))",
            "dmrg = $(round(e_dmrg; digits = 8));  error = $(fmt(abs(e_dmrg - exact[1])))")
    end
end

# ------------------------------- §2 the local eigensolver budget in DMRG
sec("2. Local eigensolver budget: krylovdim and maxiter in eigsolve")

function dmrg_energy(N, kd, mi; maxdim = 64, nsweeps = 8)
    sites = siteinds("S=1/2", N)
    Hmpo = heisenberg_mpo(sites, N)
    ψ = random_mps(sites; linkdims = 8)
    e, _ = dmrg(Hmpo, ψ; nsweeps = nsweeps, maxdim = maxdim, cutoff = 1e-12,
                noise = 1e-8, outputlevel = 0, eigsolve_tol = 1e-12,
                eigsolve_krylovdim = kd, eigsolve_maxiter = mi)
    return e
end

let
    N = 10
    Hd = dense_heisenberg(N)
    exact, _ = eigsolve(Hd, normalize!(randn(size(Hd, 1))), 1, :SR; ishermitian = true,
                        tol = 1e-13, krylovdim = 60, maxiter = 200)
    for (kd, mi) in ((3, 1), (3, 2), (6, 1), (10, 2))
        e = dmrg_energy(N, kd, mi)
        row("krylovdim = $kd, maxiter = $mi", "E = $(round(e; digits = 9))",
            "error = $(fmt(abs(e - exact[1])))")
    end
end

# ------------------------------------- §3 the variance diagnostic and its floor
sec("3. The variance diagnostic: <H²> - <H>² vs direct residual ||Hψ - Eψ||")

function variance_and_residual(N; maxdim, cutoff)
    sites = siteinds("S=1/2", N)
    Hmpo = heisenberg_mpo(sites, N)
    ψ = random_mps(sites; linkdims = 8)
    e, ψ = dmrg(Hmpo, ψ; nsweeps = 8, maxdim = maxdim, cutoff = cutoff, noise = 1e-8,
                outputlevel = 0, eigsolve_tol = 1e-12)
    h2 = real(inner(ψ, apply(Hmpo, apply(Hmpo, ψ); maxdim = 4 * maxdim, cutoff = 1e-14)))
    Hψ = apply(Hmpo, ψ; alg = "naive", truncate = false)
    r_mps = +(Hψ, (-e) * ψ; alg = "directsum")
    ITensorMPS.orthogonalize!(r_mps, 1)
    r_direct = norm(r_mps[1])
    return e, h2, r_direct
end

let
    for N in (8, 10)
        Hd = dense_heisenberg(N)
        exact_e0 = eigvals(Symmetric(Hd))[1]
        for (maxdim, cutoff) in ((8, 1e-6), (32, 1e-10), (64, 1e-14))
            e, h2, r_dir = variance_and_residual(N; maxdim = maxdim, cutoff = cutoff)
            var = max(0.0, h2 - e^2)
            row("N = $N, maxdim = $maxdim, cutoff = $cutoff",
                "E = $(round(e; digits = 8)), |ΔE| = $(fmt(abs(e - exact_e0)))",
                "var = $(fmt(var));  √var = $(fmt(sqrt(var)));  ‖Hψ-Eψ‖ = $(fmt(r_dir))")
        end
    end
end

# ------------------------------------- §4 Lanczos convergence and the gap
sec("4. Lanczos convergence against the spectral gap")

function lanczos_gap(N)
    Hd = dense_heisenberg(N)
    vals = eigvals(Symmetric(Hd))
    gap = vals[2] - vals[1]
    dE = vals[end] - vals[1]
    v = normalize!(randn(size(Hd, 1)))
    hist = Float64[]
    for k in (2, 4, 6, 8, 12, 16, 24, 32, 48, 64)
        vals_k, _ = eigsolve(Hd, v, 1, :SR; ishermitian = true, tol = 1e-14,
                             krylovdim = k, maxiter = 1, verbosity = 0)
        push!(hist, vals_k[1])
    end
    row("N = $N", "gap = $(round(gap; digits = 6)), γ = $(round(dE / gap; digits = 3))",
        "errors (k = 2..64) = " * join(string.(round.(abs.(hist .- vals[1]); sigdigits = 2)), ", "))
end

for N in (8, 10)
    lanczos_gap(N)
end

# ------------------------------- §5 the second tier: N = 16 and 20 with S^z=0 Lanczos reference
sec("5. Second tier: N = 16 and 20 (DMRG maxdim = 64 vs S^z = 0 matrix-free Lanczos)")

let
    for N in (16, 20)
        dim_sz0, mv = sz0_heisenberg_op(N)
        v0 = normalize!(randn(dim_sz0))
        vals_ref, _ = eigsolve(mv, v0, 2, :SR; ishermitian = true, tol = 1e-12,
                               krylovdim = 40, maxiter = 200)
        E_ref = vals_ref[1]
        gap = vals_ref[2] - vals_ref[1]
        E_max = (N - 1) / 4.0
        dE = E_max - E_ref
        k1 = 1.0 + 0.5 * dE
        k10 = 1.0 + 5.0 * dE

        sites = siteinds("S=1/2", N)
        Hmpo = heisenberg_mpo(sites, N)
        ψ = random_mps(sites; linkdims = 16)
        e, ψ = dmrg(Hmpo, ψ; nsweeps = 12, maxdim = 64, cutoff = 1e-12, noise = 1e-8,
                    outputlevel = 0, eigsolve_tol = 1e-10, eigsolve_krylovdim = 6)
        row("N = $N (dim_Sz0 = $dim_sz0)",
            "E_ref = $(round(E_ref; digits = 8)), E_dmrg = $(round(e; digits = 8))",
            "|ΔE0| = $(fmt(abs(e - E_ref)));  gap = $(round(gap; digits = 6));  ΔE = $(round(dE; digits = 4));  κ(1,10) = ($(round(k1; digits = 2)), $(round(k10; digits = 2)));  χ = $(maxlinkdim(ψ))")
    end
end
