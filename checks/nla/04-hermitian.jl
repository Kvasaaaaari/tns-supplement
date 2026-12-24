include(joinpath(dirname(Base.active_project()), "common.jl"))
using LinearAlgebra, Random, Printf, Statistics

banner("nla/04-hermitian")

# ---------------------------------------------------------------- §1 spectrum
sec("1. Hermitian spectrum: real, orthonormal, and bracketed")

A = [2.0 1.0 0.0; 1.0 2.0 0.0; 0.0 0.0 1.0]
λ, V = eigen(A)
row("eigenvalues", join(string.(round.(λ; digits = 12)), ", "))
row("all real", string(all(isreal, λ)))
row("|V'V - I|", fmt(norm(V'V - I)))
row("max |Av - λv|", fmt(maximum(norm.(eachcol(A * V .- V .* λ')))))
row("lambda_1, lambda_n", string(λ[1], ", ", λ[end]))

# Rayleigh quotient bracketing by sampling
n = size(A, 1)
θs = Float64[]
for _ in 1:5000
    x = randn(n); x ./= norm(x)
    push!(θs, dot(x, A * x))
end
row("min sampled Rayleigh quotient", fmt(minimum(θs)))
row("max sampled Rayleigh quotient", fmt(maximum(θs)))
row("violations of [λ1, λn]", string(count(t -> t < λ[1] - 1e-12 || t > λ[end] + 1e-12, θs)))

# Courant-Fischer at k = 2:  max_dim S=2 min RQ = λ2 ; min_dim S=2 max RQ = λ2
mins, maxs = Float64[], Float64[]
for _ in 1:400
    Q = Matrix(qr(randn(n, 2)).Q)[:, 1:2]
    μ = eigvals(Symmetric(Q' * A * Q))
    push!(mins, μ[1]); push!(maxs, μ[end])
end
row("max over 2-D S of min RQ", fmt(maximum(mins)), "Courant-Fischer λ2 = 1")
row("min over 2-D S of max RQ", fmt(minimum(maxs)), "Courant-Fischer λ2 = 1")
row("fraction with min RQ > 1", fmt(mean(mins .> 1 + 1e-10)))

# ------------------------------------------------------------- §2 interlacing
sec("2. Cauchy interlacing: a principal submatrix")

B = A[1:2, 1:2]   # drop the third row and column
μ = eigvals(Symmetric(B))
row("2x2 block [[2,1],[1,2]] eigenvalues", join(string.(μ), ", "))
row("interlacing chain λ1 ≤ μ1 ≤ λ2 ≤ μ2 ≤ λ3",
    string(λ[1], " ≤ ", μ[1], " ≤ ", λ[2], " ≤ ", μ[2], " ≤ ", λ[end]))
C = A[[1, 3], [1, 3]]
ν = eigvals(Symmetric(C))
row("other 2x2 block eigenvalues", join(string.(ν), ", "))
row("interlacing chain", string(λ[1], " ≤ ", ν[1], " ≤ ", λ[2], " ≤ ", ν[2], " ≤ ", λ[end]))

# degenerate pair splits linearly in the perturbation
for t in (1e-4, 1e-6)
    E = [0.0 0.0 1.0; 0.0 0.0 0.0; 1.0 0.0 0.0]
    λε = eigvals(Symmetric(A + t * E))
    row("eigvals(A + $(t)E)", join(string.(round.(λε; digits = 8)), ", "),
        "pair split = √2 t = $(round(sqrt(2) * t; sigdigits = 3))")
end

# ------------------------------------------------------ §3 Rayleigh-Ritz bound
sec("3. Rayleigh-Ritz: subspace accuracy and its a posteriori bound")

# a Hermitian 4x4 with spectrum 1,2,3,4 and nontrivial eigenvectors
G = Matrix(qr(randn(4, 4)).Q)
H4 = G * Diagonal([1.0, 2.0, 3.0, 4.0]) * G'
λH, UH = eigen(Symmetric(H4))
w = randn(4, 2); w .-= UH[:, 1:2] * (UH[:, 1:2]' * w)
V4 = Matrix(qr(hcat(UH[:, 1] + 1e-2 * w[:, 1], UH[:, 2] + 1e-2 * w[:, 2])).Q)
Θ4 = eigvals(Symmetric(V4' * H4 * V4))
R4 = H4 * V4 - V4 * (V4' * H4 * V4)
row("Ritz values", join(string.(Θ4), ", "), "exact 1, 2")
row("‖R‖_2", fmt(norm(R4)))
row("max_i dist(θ_i, spectrum)", fmt(maximum(minimum(abs.(θ .- λH)) for θ in Θ4)),
    "≤ ‖R‖ = $(fmt(norm(R4)))")
sv = svdvals(V4' * UH[:, 1:2])
row("sin Θ(V, span{u1,u2})", fmt(sqrt(max(0.0, 1 - sv[end]^2))))
δ_dk = λH[3] - Θ4[2]
row("bound ‖R‖/δ, δ = λ₃ − θ₂ = $(round(δ_dk; digits=4))", fmt(norm(R4) / δ_dk),
    "interval gap between {θ₁,θ₂} and {3,4}")

# Cea: the Galerkin error is the A-norm distance to the subspace
P = [4.0 1.0 0.5; 1.0 3.0 0.2; 0.5 0.2 2.0]
b = [1.0, -1.0, 0.5]
x = P \ b
Vg = Matrix(qr(randn(3, 2)).Q)[:, 1:2]
xg = Vg * ((Vg' * P * Vg) \ (Vg' * b))
eA(z) = sqrt(dot(z, P * z))
dist = eA(x - Vg * ((Vg' * P * Vg) \ (Vg' * P * x)))
row("‖x - x_G‖_P", fmt(eA(x - xg)))
row("min over V of ‖x - y‖_P", fmt(dist))
row("relative difference", fmt(reldiff(eA(x - xg), dist)), "Cea: equality")

# -------------------------------------------------- §4 non-Hermitian contrast
sec("4. Non-Hermitian: eigenvectors, Bauer-Fike, Ritz value outside the spectrum")

for ε in (1e-4, 1e-8)
    J = [1.0 1.0; ε 1.0]
    λj, Xj = eigen(J)
    κ = cond(Xj)
    row("J(ε) with ε = $(ε): eigenvalues", join(string.(real.(λj)), ", "))
    row("eigenvector angle (deg)", fmt(rad2deg(acos(clamp(abs(dot(Xj[:,1], Xj[:,2])), 0, 1)))),
        "2 atan(√ε) = $(fmt(rad2deg(2 * atan(sqrt(ε)))))")
    row("cond of eigenvector matrix", fmt(κ), "1/√ε = $(1/sqrt(ε))")
    E = 1e-8 * randn(2, 2)
    row("Bauer-Fike bound κ‖E‖", fmt(κ * norm(E)),
        "‖E‖ = $(fmt(norm(E))); observed max shift $(fmt(maximum(abs.(eigvals(J + E) .- eigvals(J)))))")
end

M = [1.0 100.0; 0.0 2.0]
v = [1.0, 0.1]; v ./= norm(v)
θ = dot(v, M * v)
row("RQ of v=(1,0.1) for [[1,100],[0,2]]", fmt(θ), "outside spectrum [1,2]")
row("relative residual ‖Mv - θv‖/‖M‖", fmt(norm(M * v - θ * v) / norm(M)))
row("distance from θ to spectrum", fmt(minimum(abs.(θ .- eigvals(M)))))

# random Hermitian perturbation: absolute eigenvalue shift
E = randn(n, n); E = (E + E') / 2; E .*= 1e-6 / norm(E)
row("Hermitian E with ‖E‖ = 1e-6: max |Δλ|", fmt(maximum(abs.(eigvals(A + E) .- λ))),
    "≤ ‖E‖ = 1e-6")

# ------------------------- §5 dense N=4 Heisenberg: interlacing, κ, shift-invert
sec("5. Dense N=4 Heisenberg: k-dim interlacing, isometric κ, and shift-and-invert")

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
            spins[k] != spins[k+1] || continue
            t = s ⊻ ((1 << (k-1)) | (1 << k))
            H[s+1, t+1] += 0.5
        end
    end
    return H
end

H4d = dense_heisenberg(4)
λ4, U4 = eigen(Symmetric(H4d))
A4d = Matrix(1.0I, 16, 16) + 5.0 * (H4d - λ4[1] * I)
λA4 = eigvals(Symmetric(A4d))
κA4 = cond(Symmetric(A4d))
row("dense N=4 Heisenberg spectrum", "E0 = $(round(λ4[1]; digits = 6)), E1 = $(round(λ4[2]; digits = 6)), Emax = $(round(λ4[end]; digits = 6))")
row("HPD A4 = I + 5(H4 - E0 I): κ₂(A4)", fmt(κA4), "exact 1 + 5 ΔE")

# k = 6 isometric Rayleigh-Ritz compression
V6 = Matrix(qr(randn(16, 6)).Q)[:, 1:6]
AV6 = Symmetric(V6' * A4d * V6)
θ6 = eigvals(AV6)
viols6 = count(i -> !(λA4[i] - 1e-12 <= θ6[i] <= λA4[i + 10] + 1e-12), 1:6)
κV6 = θ6[end] / θ6[1]
row("k=6 isometric interlacing λ_i ≤ θ_i ≤ λ_{i+10}", "violations = $viols6",
    "θ1 = $(round(θ6[1]; digits = 4)) ∈ [$(round(λA4[1]; digits = 4)), $(round(λA4[11]; digits = 4))]")
row("isometric compressed κ₂(V' A4 V)", fmt(κV6),
    "ratio κ(V'A4V)/κ(A4) = $(round(κV6 / κA4; sigdigits = 4)) ≤ 1")

# non-isometric basis W = V * diag(1, 1e-1, 1e-2, 1e-2, 1e-3, 1e-3)
S_scale = Diagonal([1.0, 1e-1, 1e-2, 1e-2, 1e-3, 1e-3])
W6 = V6 * S_scale
G6 = Symmetric(W6' * W6)
AW6 = Symmetric(W6' * A4d * W6)
λ_AW6 = eigvals(AW6)
θ_pencil = eigvals(AW6, G6)
row("non-isometric W (κ₂(G) = $(fmt(cond(G6))))",
    "naive κ₂(W'A4W) = $(fmt(λ_AW6[end] / λ_AW6[1]))",
    "pencil max |θ_pencil - θ| = $(fmt(maximum(abs.(θ_pencil .- θ6))))")

# Power iteration vs. shift-and-invert on H4d targeting ground state u1
x0_p = normalize(randn(16))
M_pow = (λ4[end] + 1.0) * I - H4d
μ1_pow = (λ4[end] + 1.0) - λ4[1]
μ2_pow = (λ4[end] + 1.0) - λ4[2]
row("power iteration M = (Emax+1)I - H4", "decay ratio μ2/μ1 = $(round(μ2_pow / μ1_pow; sigdigits = 5))")
xp = copy(x0_p)
let xp = xp
    for step in 1:20
        xp = normalize(M_pow * xp)
        if step in (5, 10, 20)
            rq_err = dot(xp, H4d * xp) - λ4[1]
            sin_th = sqrt(max(0.0, 1.0 - dot(xp, U4[:, 1])^2))
            row("  power step $step", "R(x) - E0 = $(fmt(rq_err))", "sin θ = $(fmt(sin_th))")
        end
    end
end

s_inv = λ4[1] - 0.1
F_inv = factorize(H4d - s_inv * I)
row("shift-and-invert (H4 - sI)⁻¹ (s = E0 - 0.1)",
    "decay ratio |(λ1-s)/(λ2-s)| = $(round(abs((λ4[1] - s_inv) / (λ4[2] - s_inv)); sigdigits = 4))")
xi = copy(x0_p)
let xi = xi
    for step in 1:6
        xi = normalize(F_inv \ xi)
        if step in (2, 4, 6)
            rq_err = dot(xi, H4d * xi) - λ4[1]
            sin_th = sqrt(max(0.0, 1.0 - dot(xi, U4[:, 1])^2))
            row("  shift-invert step $step", "R(x) - E0 = $(fmt(rq_err))", "sin θ = $(fmt(sin_th))")
        end
    end
end
