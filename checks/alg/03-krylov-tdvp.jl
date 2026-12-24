# alg/03-krylov-tdvp.jl — checks for alg-03 (Krylov exponentiation, 1-site/2-site TDVP, reverse-step amplification).
#
# Run from the vault root:
#
#     julia --project=checks checks/alg/03-krylov-tdvp.jl > checks/output/alg/03-krylov-tdvp.txt 2>&1

include(joinpath(dirname(Base.active_project()), "common.jl"))
using ITensors, ITensorMPS, KrylovKit, LinearAlgebra, Random, Printf

banner("alg/03-krylov-tdvp")

function heisenberg_mpo(sites, N)
    os = OpSum()
    for k in 1:N-1
        os += 0.5, "S+", k, "S-", k + 1
        os += 0.5, "S-", k, "S+", k + 1
        os += 1.0, "Sz", k, "Sz", k + 1
    end
    MPO(os, sites)
end

N = 6
sites = siteinds("S=1/2", N)
Hmpo = heisenberg_mpo(sites, N)
Ht = contract(Hmpo)
Hd = reshape(Array(Ht, sites..., prime.(sites)...), 2^N, 2^N)
F = eigen(Symmetric(Hd))
exact_rel(ψ, v) = begin
    w = vec(Array(contract(ψ), sites...))
    s = dot(w, v) < 0 ? -1.0 : 1.0
    norm(s .* w .- v) / norm(v)
end
evolve_vec(v, τ) = F.vectors * (exp.(-τ .* F.values) .* (F.vectors' * v))

ψ0 = random_mps(sites; linkdims = 8)
v0 = vec(Array(contract(ψ0), sites...))

# --------------------------------------------- §1 one step: order of accuracy
sec("1. One imaginary-time step: error against the exact propagator (χ = 8, exact in space)")

for τ in (2.0, 1.0, 0.8, 0.4, 0.2, 0.1, 0.05)
    vx = evolve_vec(v0, τ)
    ψ2 = tdvp(Hmpo, -τ, ψ0; time_step = -τ, nsteps = 1, maxdim = 8, cutoff = 0.0,
              nsite = 2, normalize = false, outputlevel = 0)
    ψ1r = tdvp(Hmpo, -τ, ψ0; time_step = -τ, nsteps = 1, maxdim = 8, cutoff = 0.0,
               nsite = 1, reverse_step = true, normalize = false, outputlevel = 0)
    ψ1n = tdvp(Hmpo, -τ, ψ0; time_step = -τ, nsteps = 1, maxdim = 8, cutoff = 0.0,
               nsite = 1, reverse_step = false, normalize = false, outputlevel = 0)
    row("τ = $τ", "two-site: $(fmt(exact_rel(ψ2, vx)))",
        "one-site rev: $(fmt(exact_rel(ψ1r, vx)));  one-site no-rev: $(fmt(exact_rel(ψ1n, vx)))")
end

# --------------------------------------- §2 many steps: global order in time
sec("2. Many steps to τ = 2: global error vs the step size (two-site TDVP)")

for dτ in (0.5, 0.25, 0.125, 0.0625)
    vx = evolve_vec(v0, 2.0)
    ψt = tdvp(Hmpo, -2.0, ψ0; time_step = -dτ, nsteps = round(Int, 2.0 / dτ),
              maxdim = 8, cutoff = 0.0, nsite = 2, normalize = false, outputlevel = 0)
    row("Δτ = $dτ", "steps = $(round(Int, 2.0 / dτ))", "error = $(fmt(exact_rel(ψt, vx)))")
end

# ------------------------------------- §3 the truncation: χ = 2, 4 at fixed Δτ
sec("3. Truncation at fixed Δτ = 0.125 (N = 6, so χ = 8 is exact)")

vx2 = evolve_vec(v0, 2.0)
for χ in (2, 4, 8)
    ψt = tdvp(Hmpo, -2.0, ψ0; time_step = -0.125, nsteps = 16, maxdim = χ, cutoff = 0.0,
              nsite = 2, normalize = false, outputlevel = 0)
    row("χ = $χ", "maxlinkdim = $(maxlinkdim(ψt))", "error = $(fmt(exact_rel(ψt, vx2)))")
end

# ------------------------------------------------ §4 the two updater backends
sec("4. updater_backend = exponentiate vs applyexp (Δτ = 0.125, χ = 8)")

for backend in ("exponentiate", "applyexp")
    ψt = tdvp(Hmpo, -2.0, ψ0; time_step = -0.125, nsteps = 16, maxdim = 8, cutoff = 0.0,
              nsite = 2, normalize = false, updater_backend = backend, outputlevel = 0)
    row(backend, "", "error = $(fmt(exact_rel(ψt, vx2)))")
end

# -------------------------- §5 the local exponential accuracy (KrylovKit check)
sec("5. A 64×64 dense exponential: Krylov error vs krylovdim (τ = 0.125)")

v = normalize!(randn(2^N))
vx = evolve_vec(v, 0.125)
for k in (5, 10, 20, 30, 40)
    w, info = KrylovKit.exponentiate(Hd, -0.125, v; krylovdim = k, maxiter = 1,
                                     tol = 1e-14, ishermitian = true, verbosity = 0)
    row("krylovdim = $k", "converged = $(info.converged)", "error = $(fmt(norm(w .- vx) / norm(vx)))")
end

# -------------------------- §6 two-level exact vs Lanczos, quadrature bound, and applyexp normcutoff
sec("6. Two-level model, Hochbruck-Lubich quadrature bound, and applyexp normcutoff")

let
    H2 = [0.0 0.5; 0.5 1.0]
    b2 = [1.0, 0.0]
    w2_exact = exp(-1.0 * H2) * b2
    for k in (1, 2, 3)
        w2_k, info2 = KrylovKit.exponentiate(H2, -1.0, b2; krylovdim = k, maxiter = 1,
                                             tol = 1e-15, ishermitian = true, verbosity = 0)
        row("2-level H₂, k = $k (τ=1.0)", "converged = $(info2.converged)",
            "relerr = $(fmt(norm(w2_k - w2_exact) / norm(w2_exact)))")
    end

    # 4-site Heisenberg chain: Hochbruck-Lubich bound vs measured Lanczos error
    N4 = 4
    s4 = siteinds("S=1/2", N4)
    H4_mpo = heisenberg_mpo(s4, N4)
    H4_den = reshape(Array(contract(H4_mpo), s4..., prime.(s4)...), 16, 16)
    ev4 = eigvals(Symmetric(H4_den))
    dE4 = ev4[end] - ev4[1]
    tau4 = 0.5
    b4 = normalize!(randn(16))
    w4_ex = exp(-tau4 * H4_den) * b4
    for k in (2, 3, 5, 8)
        w4_k, _ = KrylovKit.exponentiate(H4_den, -tau4, b4; krylovdim = k, maxiter = 1,
                                         tol = 1e-15, ishermitian = true, verbosity = 0)
        # Shift-covariant Eq. (3) normalises error by ||b4||_2 and carries e^{-tau * lambda_min}
        err_b = norm(w4_k - w4_ex) / norm(b4)
        hl_bound = k >= 0.5 * tau4 * dE4 ?
                   2.0 * exp(-tau4 * ev4[1]) * exp(-tau4 * dE4 / 4.0) * (ℯ * tau4 * dE4 / (4.0 * k))^k : Inf
        row("N=4 Lanczos (τ=0.5, ΔE=$(round(dE4; digits=3)), λmin=$(round(ev4[1]; digits=3)), k=$k)",
            "err/‖b‖ = $(fmt(err_b)) (rel=$(fmt(norm(w4_k - w4_ex) / norm(w4_ex))))",
            "Eq3_bound = $(isfinite(hl_bound) ? fmt(hl_bound) : "k < τΔE/2")")
    end

    # applyexp normcutoff happy breakdown on an invariant subspace (near-eigenstate)
    _, psi4_gs = dmrg(H4_mpo, random_mps(s4; linkdims = 4); nsweeps = 8, maxdim = 16,
                      cutoff = 1e-14, outputlevel = 0)
    T_gs = contract(psi4_gs)
    H_full_it = contract(H4_mpo)
    H_op = v -> noprime(H_full_it * v)
    for nc in (1e-7, 1e-15)
        res_it, ainfo = ITensorMPS.applyexp(H_op, -0.5, T_gs; maxiter = 30, tol = 1e-12, normcutoff = nc)
        row("applyexp invariant state (normcutoff=$nc)",
            "numops = $(ainfo.numops), converged = $(ainfo.converged)",
            "‖T_gs‖ = $(fmt(norm(T_gs))), ‖res‖ = $(fmt(norm(res_it)))")
    end
end

# -------------------------- §7 1-site QR vs 2-site SVD TDVP and reverse-step truncation amplification
sec("7. 1-site (QR) vs 2-site (SVD) TDVP and forward-truncation amplification under cutoff")

let
    for Ns in (4, 6)
        ss = siteinds("S=1/2", Ns)
        Hm = heisenberg_mpo(ss, Ns)
        Hd_s = reshape(Array(contract(Hm), ss..., prime.(ss)...), 2^Ns, 2^Ns)
        Fs = eigen(Symmetric(Hd_s))
        psi_init = MPS(ss, [isodd(j) ? "Up" : "Dn" for j in 1:Ns])
        # Evolve by τ=0.25 to create multi-rank initial state with small singular-value tail
        psi_in = tdvp(Hm, -0.25, psi_init; time_step = -0.25, nsteps = 1, maxdim = 8,
                      cutoff = 0.0, nsite = 2, normalize = true, outputlevel = 0)
        vin = vec(Array(contract(psi_in), ss...))
        for dτ in (0.1, 0.5, 1.0)
            vex_s = Fs.vectors * (exp.(-dτ .* Fs.values) .* (Fs.vectors' * vin))
            rel_s(ψ) = begin
                w = vec(Array(contract(ψ), ss...))
                s = dot(w, vex_s) < 0 ? -1.0 : 1.0
                norm(s .* w .- vex_s) / norm(vex_s)
            end
            ψ1_qr = tdvp(Hm, -dτ, psi_in; time_step = -dτ, nsteps = 1,
                         nsite = 1, reverse_step = true, normalize = false, outputlevel = 0)
            ψ2_ex = tdvp(Hm, -dτ, psi_in; time_step = -dτ, nsteps = 1, maxdim = 16,
                         cutoff = 0.0, nsite = 2, reverse_step = true, normalize = false, outputlevel = 0)
            ψ2_c10 = tdvp(Hm, -dτ, psi_in; time_step = -dτ, nsteps = 1, maxdim = 16,
                          cutoff = 1e-10, nsite = 2, reverse_step = true, normalize = false, outputlevel = 0)
            ψ2_c6 = tdvp(Hm, -dτ, psi_in; time_step = -dτ, nsteps = 1, maxdim = 16,
                         cutoff = 1e-6, nsite = 2, reverse_step = true, normalize = false, outputlevel = 0)
            row("N=$Ns Δτ=$dτ (1s QR vs 2s SVD)",
                "1s(χ=$(maxlinkdim(ψ1_qr))): $(fmt(rel_s(ψ1_qr)))",
                "2s(cut=0): $(fmt(rel_s(ψ2_ex))); 2s(1e-10): $(fmt(rel_s(ψ2_c10))); 2s(1e-6,χ=$(maxlinkdim(ψ2_c6))): $(fmt(rel_s(ψ2_c6)))")
        end
    end
end
