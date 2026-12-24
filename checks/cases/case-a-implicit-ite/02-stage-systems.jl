# cases/case-a-implicit-ite/02-stage-systems.jl — checks for case-a-02 (non-normal stage systems).
#
# Run from the vault root:
#
#     julia --project=checks checks/cases/case-a-implicit-ite/02-stage-systems.jl > checks/output/cases/case-a-implicit-ite/02-stage-systems.txt 2>&1

include(joinpath(dirname(Base.active_project()), "common.jl"))
using LinearAlgebra, Random, Printf
import KrylovKit

banner("cases/case-a-implicit-ite/02-stage-systems")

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
            t = s ⊻ ((1 << (k-1)) | (1 << k))
            H[s+1, t+1] += 0.5
        end
    end
    return H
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

"""Gauss-Legendre rule matching src/spectral.jl:112-164."""
function spectral_rule(p::Int)
    if p == 1
        x, w = [0.0], [2.0]
    else
        β = [k / sqrt(4k^2 - 1) for k in 1:(p - 1)]
        F = eigen(SymTridiagonal(zeros(p), β))
        x = collect(F.values)
        w = 2.0 .* (F.vectors[1, :] .^ 2)
    end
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

# ---------------------- §1 non-normality, S_leg preconditioning & B^{1/2} coercivity
sec("1. Stage matrices, S_leg = V⁻¹S preconditioning, and B^{1/2} coercivity")

for p in (4, 8)
    r = spectral_rule(p)
    for (lbl, M) in (("V", r.V), ("S", r.S), ("S_leg = V⁻¹S", r.S_leg))
        dep = norm(M * M' - M' * M) / norm(M)^2
        row("p = $p, $lbl", "κ₂ = $(round(cond(M); digits = 3))",
            "‖MMᵀ - MᵀM‖/‖M‖² = $(round(dep; digits = 3))")
    end
    # Check algebraic stability B*A + A'*B = b*b'
    A_rk = 0.5 * (r.S / r.V)
    b_rk = r.w ./ 2.0
    B_rk = Diagonal(b_rk)
    row("p = $p algebraic stability ‖BA + AᵀB - bbᵀ‖",
        fmt(norm(B_rk * A_rk + A_rk' * B_rk - b_rk * b_rk')))
    # Check exact rational tridiagonal form of S_leg, W-metric identity, and orthonormal basis
    S_tri = zeros(p, p)
    S_tri[1, 1] = 1.0
    for μ in 1:(p - 1)
        S_tri[μ + 1, μ] = 1.0 / (2μ - 1)
        S_tri[μ, μ + 1] = -1.0 / (2μ + 1)
    end
    W_leg = Diagonal([2.0 / (2μ + 1) for μ in 0:(p - 1)])
    Whalf = Diagonal(sqrt.(diag(W_leg)))
    Winv = Diagonal(1.0 ./ sqrt.(diag(W_leg)))
    S_ortho = Whalf * r.S_leg * Winv
    e1e1 = zeros(p, p); e1e1[1, 1] = 1.0
    row("p = $p tridiag & W-metric",
        "‖S_leg - S_tri‖=$(fmt(norm(r.S_leg - S_tri))), ‖Vᵀ(2B)V - W‖=$(fmt(norm(r.V' * (2.0 * B_rk) * r.V - W_leg)))",
        "‖W S_leg + (W S_leg)ᵀ - 4e1e1ᵀ‖=$(fmt(norm(W_leg * r.S_leg + (W_leg * r.S_leg)' - 4.0 * e1e1))), λ_min(Sym S_leg)=$(round(eigmin(Symmetric((r.S_leg + r.S_leg') / 2)); digits = 4))")
    row("p = $p orthonormal Legendre S_ortho",
        "‖S_ortho + S_orthoᵀ - 2e1e1ᵀ‖=$(fmt(norm(S_ortho + S_ortho' - 2.0 * e1e1)))",
        "κ₂(S_ortho)=$(round(cond(S_ortho); digits = 3))")
end

H4 = heisenberg(4)
ev4, U4 = eigen(Symmetric(H4))
H4s = H4 - ev4[1] * I
Id16 = Matrix(1.0I, 16, 16)

let r4 = spectral_rule(4)
    V4, S4, Sleg4 = r4.V, r4.S, r4.S_leg
    h = 5.0
    for λ in (0.0, 2.0, 4.0)
        Mλ = V4 + (h / 2) * λ * S4
        Mλ_leg = I(4) + (h / 2) * λ * Sleg4
        evM = eigvals(Mλ)
        row("mode λ = $λ (h=5, p=4)",
            "κ₂(M) = $(round(cond(Mλ); digits = 2)), κ₂(M_leg) = $(round(cond(Mλ_leg); digits = 2))",
            "Re ∈ [$(round(minimum(real, evM); digits = 2)), $(round(maximum(real, evM); digits = 2))], max|Im| = $(round(maximum(abs ∘ imag, evM); digits = 2))")
    end
end

for p in (4, 8)
    r = spectral_rule(p)
    for h in (5.0, 50.0)
        K_mix = kron(r.V, Id16) + (h / 2) * kron(r.S, H4s)
        K_leg = kron(Matrix(1.0I, p, p), Id16) + (h / 2) * kron(r.S_leg, H4s)
        A_rk = 0.5 * (r.S / r.V)
        b_rk = r.w ./ 2.0
        Bhalf = Diagonal(sqrt.(b_rk))
        Binv = Diagonal(1.0 ./ sqrt.(b_rk))
        K_hat = kron(Matrix(1.0I, p, p), Id16) + h * kron(Bhalf * A_rk * Binv, H4s)
        W_leg = Diagonal([2.0 / (2μ + 1) for μ in 0:(p - 1)])
        S_ortho = Diagonal(sqrt.(diag(W_leg))) * r.S_leg * Diagonal(1.0 ./ sqrt.(diag(W_leg)))
        K_ortho = kron(Matrix(1.0I, p, p), Id16) + (h / 2) * kron(S_ortho, H4s)
        sym_mix = eigvals(Symmetric((K_mix + K_mix') / 2))
        sym_leg = eigvals(Symmetric((K_leg + K_leg') / 2))
        sym_hat = eigvals(Symmetric((K_hat + K_hat') / 2))
        sym_ortho = eigvals(Symmetric((K_ortho + K_ortho') / 2))
        row("N=4, h=$h, p=$p stage κ₂ comparison",
            "κ(K)=$(round(cond(K_mix); digits=2)), κ(K_leg)=$(round(cond(K_leg); digits=2)), κ(K̂)=$(round(cond(K_hat); digits=2)), κ(K_ortho)=$(round(cond(K_ortho); digits=2))",
            "κ_trap=$(round(cond(Id16 + (h/2)*H4s); digits=3))")
        row("  Sym parts range",
            "Sym(K) ∈ [$(round(sym_mix[1]; digits=2)), $(round(sym_mix[end]; digits=2))]; Sym(K_leg) min=$(round(sym_leg[1]; digits=2))",
            "Sym(K̂) ∈ [$(round(sym_hat[1]; digits=4)), $(round(sym_hat[end]; digits=4))]; Sym(K_ortho) min=$(round(sym_ortho[1]; digits=4))")
    end
end

# ---------------------------------- §2 Option 2 & Real Schur (:schur) vs :coupled
sec("2. Decoupled Option 2 vs. Real Schur (:schur) cancellation")

for p in (2, 4, 6, 8, 10)
    r = spectral_rule(p)
    F_leg = eigen(r.S_leg)
    F_nod = eigen(r.S / r.V)
    Z_sch = schur(r.S_leg).Z
    e1 = [1.0; zeros(p - 1)]
    row("p = $p",
        "κ(V)=$(round(cond(r.V); digits=2)), κ(U_Q)=$(fmt(cond(F_nod.vectors))), κ(U_leg)=$(fmt(cond(F_leg.vectors)))",
        "max|U_Q⁻¹1|=$(fmt(maximum(abs, F_nod.vectors \ ones(p)))), max|U_leg⁻¹e1|=$(fmt(maximum(abs, F_leg.vectors \ e1))), κ(Z)=$(round(cond(Z_sch); digits=3))")
end

# Real Schur back-substitution RHS cancellation test on N=4 Heisenberg (p=4)
let r4 = spectral_rule(4)
    Sch = schur(r4.S_leg)
    Z, T = Sch.Z, Sch.T
    ψa = normalize(randn(16))
    for h in (5.0, 20.0, 50.0)
        c = h / 2
        K_leg = kron(Matrix(1.0I, 4, 4), Id16) + c * kron(r4.S_leg, H4s)
        rhs_leg = kron([1.0, 0.0, 0.0, 0.0], ψa)
        c_ex = K_leg \ rhs_leg
        y_ex = kron(Z', Id16) * c_ex
        @assert abs(T[3, 2]) < 1e-13
        y2_ex = y_ex[33:64]
        T11 = T[1:2, 1:2]; T12 = T[1:2, 3:4]
        K11 = kron(Matrix(1.0I, 2, 2), Id16) + c * kron(T11, H4s)
        g1 = (Z' * [1.0, 0.0, 0.0, 0.0])[1:2]
        δ = 1e-5
        pert_y2 = kron(normalize(randn(2)), U4[:, end])
        pert_y2 .*= δ * norm(y2_ex) / norm(pert_y2)
        rhs1_ex = kron(g1, ψa) - c * kron(T12, H4s) * y2_ex
        rhs1_pert = kron(g1, ψa) - c * kron(T12, H4s) * (y2_ex + pert_y2)
        rhs1_err = norm(rhs1_pert - rhs1_ex) / norm(rhs1_ex)
        y1_from_pert = K11 \ rhs1_pert
        y1_err = norm(y1_from_pert - y_ex[1:32]) / norm(y_ex[1:32])
        row("Real Schur block perturbation (p=4, h=$h)",
            "δ_y2 = $(fmt(δ)) -> RHS rel.err = $(fmt(rhs1_err))",
            "y1 rel.err = $(fmt(y1_err)) (RHS gain $(round(rhs1_err / δ; digits = 2))x; cΔE = $(round(c*(ev4[end]-ev4[1]); digits=2)))")
    end
end

# ------------------------------------ §3 GMRES(A) vs GMRES(AᵀA) on stage system
sec("3. Stage normal equations: GMRES(K_leg) vs. GMRES(K_legᵀ K_leg) (N=4, p=4)")

let r4 = spectral_rule(4)
    ψa = normalize(randn(16))
    rhs = kron([1.0, 0.0, 0.0, 0.0], ψa)
    norm_rhs = norm(rhs)
    for h in (1.0, 5.0, 20.0, 50.0)
        K_leg = kron(Matrix(1.0I, 4, 4), Id16) + (h / 2) * kron(r4.S_leg, H4s)
        x_ex = K_leg \ rhs
        N_mat = K_leg' * K_leg
        rhs_n = K_leg' * rhs
        # Force GMRES on N_mat as well (ishermitian = false) so we compare GMRES(A) vs GMRES(AᵀA)
        x_gm20, _ = KrylovKit.linsolve(K_leg, rhs; ishermitian = false, krylovdim = 20, maxiter = 1, tol = 1e-12, verbosity = 0)
        x_ne20, _ = KrylovKit.linsolve(N_mat, rhs_n; ishermitian = false, krylovdim = 20, maxiter = 1, tol = 1e-12, verbosity = 0)
        x_gm40, _ = KrylovKit.linsolve(K_leg, rhs; ishermitian = false, krylovdim = 40, maxiter = 1, tol = 1e-12, verbosity = 0)
        x_ne40, _ = KrylovKit.linsolve(N_mat, rhs_n; ishermitian = false, krylovdim = 40, maxiter = 1, tol = 1e-12, verbosity = 0)
        row("h = $h: κ(K_leg) = $(round(cond(K_leg); digits = 2)), κ(KᵀK) = $(round(cond(N_mat); digits = 1))",
            "k=20 rel.err: GMRES $(fmt(norm(x_gm20 - x_ex)/norm(x_ex)))",
            "GMRES(KᵀK) $(fmt(norm(x_ne20 - x_ex)/norm(x_ex)))")
        row("  k=40 rel.err & orig residual",
            "GMRES err=$(fmt(norm(x_gm40 - x_ex)/norm(x_ex))) (res=$(fmt(norm(rhs - K_leg*x_gm40)/norm_rhs)))",
            "NE err=$(fmt(norm(x_ne40 - x_ex)/norm(x_ex))) (orig res=$(fmt(norm(rhs - K_leg*x_ne40)/norm_rhs)))")
    end
end

# ------------------------- §4 :quadrature vs :hw vs :modal vs Radau IIA endpoint
sec("4. Endpoint conditioning: :quadrature vs. :hw vs. :modal vs. Radau IIA")

hw_weights(p::Int) = [((m - 1) % 2 == (p - 1) % 2 ? 2.0 : 0.0) for m in 1:p]

function radau_S_leg(S_gl::AbstractMatrix)
    p = size(S_gl, 1)
    S_rad = copy(S_gl)
    S_rad[p, p] += 1.0 / (2p - 1)
    return S_rad
end

for p in (2, 4, 6)
    r = spectral_rule(p)
    S_rad = radau_S_leg(r.S_leg)
    e1 = [1.0; zeros(p - 1)]
    w_hw = hw_weights(p)
    for z in (1.0, 100.0)
        M = I(p) + (z / 2) * r.S_leg
        c_s = M \ e1
        R_quad = 1.0 - z * c_s[1]
        R_hw = (-1)^p + dot(w_hw, c_s)
        R_mod = sum(c_s)
        c_rad = (I(p) + (z / 2) * S_rad) \ e1
        R_rad = sum(c_rad)
        row("scalar p=$p, z=$z (exact e^{-z}=$(fmt(exp(-z))))",
            "R_quad=$(fmt(R_quad)) (|err|=$(fmt(abs(R_quad - exp(-z)))), |hw-quad|=$(fmt(abs(R_hw - R_quad))))",
            "R_modal=$(fmt(R_mod)) (|err|=$(fmt(abs(R_mod - exp(-z))))), R_radau=$(fmt(R_rad)) (|err|=$(fmt(abs(R_rad - exp(-z)))))")
    end
end

ψa_end = normalize(randn(16))
for p in (4, 6)
    r = spectral_rule(p)
    S_rad = radau_S_leg(r.S_leg)
    e1 = [1.0; zeros(p - 1)]
    w_hw = hw_weights(p)
    for h in (1.0, 10.0, 50.0)
        K_leg = kron(Matrix(1.0I, p, p), Id16) + (h / 2) * kron(r.S_leg, H4s)
        K_rad = kron(Matrix(1.0I, p, p), Id16) + (h / 2) * kron(S_rad, H4s)
        rhs = kron(e1, ψa_end)
        c_vec = K_leg \ rhs
        c_rad = K_rad \ rhs
        c0_ex = c_vec[1:16]
        ψ_quad = ψa_end - h * (H4s * c0_ex)
        ψ_hw = (-1)^p .* ψa_end .+ sum(w_hw[m] .* c_vec[(16*(m-1)+1):(16*m)] for m in 1:p)
        ψ_modal = sum(c_vec[(16*(m-1)+1):(16*m)] for m in 1:p)
        ψ_rad = sum(c_rad[(16*(m-1)+1):(16*m)] for m in 1:p)
        ψ_exact = exp(-h * H4s) * ψa_end
        # Inject worst-case high-energy mode perturbation δ in c0 (norm 1e-5 * ‖c_vec‖),
        # plus worst-case odd-mode perturbation δ_odd for :hw bound
        δamp = 1e-5 * norm(c_vec)
        δc = zeros(16 * p)
        δc[1:16] .= δamp .* U4[:, end]
        δc_odd = zeros(16 * p)
        δc_odd[17:32] .= δamp .* U4[:, end]
        ψ_quad_p = ψa_end - h * (H4s * (c0_ex + δc[1:16]))
        ψ_hw_p0 = (-1)^p .* ψa_end .+ sum(w_hw[m] .* (c_vec + δc)[(16*(m-1)+1):(16*m)] for m in 1:p)
        ψ_hw_p1 = (-1)^p .* ψa_end .+ sum(w_hw[m] .* (c_vec + δc_odd)[(16*(m-1)+1):(16*m)] for m in 1:p)
        ψ_modal_p = sum((c_vec + δc)[(16*(m-1)+1):(16*m)] for m in 1:p)
        ψ_rad_p = sum((c_rad + δc)[(16*(m-1)+1):(16*m)] for m in 1:p)
        gain_quad = norm(ψ_quad_p - ψ_quad) / norm(δc)
        gain_hw0 = norm(ψ_hw_p0 - ψ_hw) / norm(δc)
        gain_hw1 = norm(ψ_hw_p1 - ψ_hw) / norm(δc_odd)
        gain_modal = norm(ψ_modal_p - ψ_modal) / norm(δc)
        gain_rad = norm(ψ_rad_p - ψ_rad) / norm(δc)
        row("N=4, p=$p, h=$h (hΔE=$(round(h*(ev4[end]-ev4[1]); digits=2)))",
            "noiseless err: quad=$(fmt(norm(ψ_quad - ψ_exact)/norm(ψ_exact))), hw_diff=$(fmt(norm(ψ_hw - ψ_quad)/norm(ψ_exact))), modal=$(fmt(norm(ψ_modal - ψ_exact)/norm(ψ_exact))), radau=$(fmt(norm(ψ_rad - ψ_exact)/norm(ψ_exact)))",
            "gain ‖δψ_b‖/‖δc‖: quad=$(round(gain_quad; digits=2)) vs hw(c0/c1)=$(round(gain_hw0; digits=2))/$(round(gain_hw1; digits=2)) vs modal=$(round(gain_modal; digits=2)) vs radau=$(round(gain_rad; digits=2))")
    end
end

# ---------------------- §5 Multi-MPS decoupled Block-Jacobi / Block-Gauss-Seidel
sec("5. Multi-MPS decoupled stage sweeps: Block-Jacobi / Block-Gauss-Seidel spectral radii (p=4, N=4)")

let r4 = spectral_rule(4)
    S = r4.S_leg
    # Scalar mode decomposition: for each eigenmode z = h * λ_s, the 4x4 stage block is M(z) = I + (z/2)*S.
    # Because the 2x2-block radii are non-monotone in z, maximise over the full shifted N=4 spectrum ev4 .- ev4[1].
    ev4_s = ev4 .- ev4[1]
    ΔE4 = ev4_s[end]
    function block_radii(z)
        M = Matrix(1.0I, 4, 4) + (z / 2) * S
        D1 = Diagonal(diag(M))
        L1 = tril(M, -1)
        U1 = triu(M, 1)
        ρ_bj1  = maximum(abs, eigvals(-D1 \ (L1 + U1)))
        ρ_bgs1 = maximum(abs, eigvals(-(D1 + L1) \ U1))
        D2 = zeros(4, 4)
        D2[1:2, 1:2] .= M[1:2, 1:2]
        D2[3:4, 3:4] .= M[3:4, 3:4]
        L2 = zeros(4, 4); L2[3:4, 1:2] .= M[3:4, 1:2]
        U2 = zeros(4, 4); U2[1:2, 3:4] .= M[1:2, 3:4]
        ρ_bj2  = maximum(abs, eigvals(-D2 \ (L2 + U2)))
        ρ_bgs2 = maximum(abs, eigvals(-(D2 + L2) \ U2))
        return ρ_bj1, ρ_bgs1, ρ_bj2, ρ_bgs2
    end
    for h in (0.5, 1.0, 2.0, 5.0, 20.0)
        z_max = h * ΔE4
        vals = [block_radii(h * e) for e in ev4_s]
        ρ_bj1  = maximum(v[1] for v in vals)
        ρ_bgs1 = maximum(v[2] for v in vals)
        ρ_bj2  = maximum(v[3] for v in vals)
        ρ_bgs2 = maximum(v[4] for v in vals)
        row("h = $h (z_max = hΔE = $(round(z_max; digits=2)))",
            "1x1 blk: ρ(BJ)=$(fmt(ρ_bj1)), ρ(BGS)=$(fmt(ρ_bgs1))",
            "2x2 blk (max over spec): ρ(BJ)=$(fmt(ρ_bj2)), ρ(BGS)=$(fmt(ρ_bgs2))")
    end
    zs_grid = range(0.0, 100.0; length = 2001)
    sup_bj2 = maximum(block_radii(z)[3] for z in zs_grid)
    sup_bgs2 = maximum(block_radii(z)[4] for z in zs_grid)
    row("sup over z in [0, 100] (2x2 blk)", "sup ρ(BJ)=$(fmt(sup_bj2))", "sup ρ(BGS)=$(fmt(sup_bgs2))")
end

sep()
println("\nend of cases/case-a-implicit-ite/02-stage-systems.jl")