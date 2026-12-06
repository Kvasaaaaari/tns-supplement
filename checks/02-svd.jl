# 02-svd.jl — checks for Chapter 2 (singular value decomposition).
#
# Run from the vault root:
#
#     julia --project=checks checks/02-svd.jl > checks/output/02-svd.txt 2>&1
#
# The transcript is the source of every number quoted in `docs/02-svd.md`.

using ITensors
using ITensorMPS

include(joinpath(@__DIR__, "common.jl"))

banner("02-svd.jl — SVD, Eckart–Young, perturbation, truncation")

# ---------------------------------------------------------------------------
sec("1. Worked example: a rank-2 3x3 matrix")

A = [1.0 2.0 3.0;
     2.0 4.0 6.0;
     1.0 1.0 2.0]

F = svd(A)
σ = F.S
println("A =")
for i in 1:3
    println("   ", join((@sprintf("%6.1f", A[i, j]) for j in 1:3), " "))
end
println()
row("computed σ", join((fmt(x) for x in σ), ", "))

s1sq = 38 + sqrt(1429.0)
s2sq = 38 - sqrt(1429.0)
row("exact σ₁² = 38 + √1429", fmt(s1sq))
row("exact σ₂² = 38 - √1429", fmt(s2sq))
row("rel. error σ₁", fmt(reldiff(σ[1], sqrt(s1sq))))
row("rel. error σ₂", fmt(reldiff(σ[2], sqrt(s2sq))))
row("σ₃ (machine zero)", fmt(σ[3]), "σ₁/σ₃ = " * fmt(σ[1] / σ[3]))
row("κ₂ at rank 2", @sprintf("%.4f", σ[1] / σ[2]))
row("‖A‖_F²", @sprintf("%.1f", sum(abs2, A)), "= trace(AᵀA)")
row("trace of nonzero 2x2 block of AᵀA", @sprintf("%.1f", σ[1]^2 + σ[2]^2))
row("det of nonzero 2x2 block of AᵀA", @sprintf("%.1f", σ[1]^2 * σ[2]^2))

# Eckart–Young at rank 1 and rank 2.
A1 = F.U[:, 1] * σ[1] * F.V[:, 1]'
A2 = F.U[:, 1:2] * Diagonal(σ[1:2]) * F.V[:, 1:2]'
row("‖A - A₁‖₂", fmt(opnorm(A - A1, 2)), "should equal σ₂")
row("‖A - A₁‖_F", fmt(norm(A - A1)), "should equal √(σ₂²+σ₃²)")
row("‖A - A₂‖₂", fmt(opnorm(A - A2, 2)), "should equal σ₃")
row("‖A - A₂‖_F", fmt(norm(A - A2)), "should equal σ₃")

# Discarded weight versus amplitude, at rank 1.
row("discarded weight σ₂²", fmt(σ[2]^2), "the `cutoff` quantity")
row("amplitude error σ₂", fmt(σ[2]), "the state error")
row("ratio amplitude/weight", @sprintf("%.4f", σ[2] / σ[2]^2))

# Four fundamental subspaces.
nx = nullspace(A)
ny = nullspace(A')  # left null space
row("dim null(A)", string(size(nx, 2)), "unit vector " * join((@sprintf("%.4f", x) for x in vec(nx)), ", "))
row("dim null(Aᵀ)", string(size(ny, 2)), "unit vector " * join((@sprintf("%.4f", x) for x in vec(ny)), ", "))
row("‖A x_null‖", fmt(norm(A * nx[:, 1])))
row("‖Aᵀ y_null‖", fmt(norm(A' * ny[:, 1])))

# Minimum-norm least squares.
b = [1.0, 0.0, 0.0]
Ap = pinv(A)
xls = Ap * b
r = b - A * xls
row("least-squares residual ‖b - Ax⁺b‖", fmt(norm(r)), "should equal |yᵀb| = 2/√5")
row("normal equations ‖Aᵀ(b - Ax)‖", fmt(norm(A' * r)))
row("null-space component of b, yᵀb", fmt(dot(ny[:, 1], b)))

# Singular values from AᵀA: the squaring trap, in exact-ish arithmetic here.
λ = eigvals(Symmetric(A' * A))
row("eigvals(AᵀA)", join((fmt(x) for x in λ), ", "))
row("√λ", join((fmt(sqrt(max(x, 0.0))) for x in λ), ", "))
row("rel. error of √λ₁", fmt(reldiff(sqrt(max(λ[3], 0.0)), σ[1])))
row("rel. error of √λ₂", fmt(reldiff(sqrt(max(λ[2], 0.0)), σ[2])))
row("relative error of the zero eigenvalue", "1.0", "absolute error " * fmt(abs(λ[1])))

# ---------------------------------------------------------------------------
sec("2. Geometry of the unit ball (figure data)")

B = [2.0 1.0;
     0.0 1.0]
FB = svd(B)
# fix the sign of each singular pair so that the first nonzero entry of u is positive
for k in 1:2
    if FB.U[1, k] < 0
        FB.U[:, k] .*= -1
        FB.V[:, k] .*= -1
    end
end
row("example matrix B", "[2 1; 0 1]")
row("σ(B)", join((@sprintf("%.4f", x) for x in FB.S), ", "))
row("u₁, u₂", join((@sprintf("%.4f", x) for x in FB.U[:, 1]), ",") * " / " *
                  join((@sprintf("%.4f", x) for x in FB.U[:, 2]), ","))
open(joinpath(@__DIR__, "output", "02-unit-ball.csv"), "w") do io
    println(io, "theta,px,py,ax1x,ax1y,ax2x,ax2y,v1x,v1y,v2x,v2y")
    for t in range(0, 2pi; length = 361)
        v = [cos(t), sin(t)]
        p = B * v
        @printf(io, "%.6f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f\n",
                t, p[1], p[2],
                FB.S[1] * FB.U[1, 1], FB.S[1] * FB.U[2, 1],
                FB.S[2] * FB.U[1, 2], FB.S[2] * FB.U[2, 2],
                FB.V[1, 1], FB.V[2, 1], FB.V[1, 2], FB.V[2, 2])
    end
end
row("wrote", "checks/output/02-unit-ball.csv")

# ---------------------------------------------------------------------------
sec("3. Perturbation bounds")

# Weyl: |σ_i(A+E) - σ_i(A)| <= ‖E‖₂.
m, n = 6, 4
A0 = randn(m, n)
E0 = randn(m, n)
E0 = 1e-3 * E0 / opnorm(E0, 2)
sA = svdvals(A0)
sAE = svdvals(A0 + E0)
row("‖E‖₂", fmt(opnorm(E0, 2)))
row("max_i |σ_i(A+E) - σ_i(A)|", fmt(maximum(abs.(sAE - sA))), "Weyl bound " * fmt(opnorm(E0, 2)))
row("observed ratio max/bound", @sprintf("%.4f", maximum(abs.(sAE - sA)) / opnorm(E0, 2)))

# Wedin: the angle between singular subspaces is O(‖E‖/gap).
σs = [1.0, 0.6, 0.02, 0.01]
U0 = Matrix(qr(randn(m, n)).Q)[:, 1:n]
V0 = Matrix(qr(randn(n, n)).Q)
Aw = U0 * Diagonal(σs) * V0'
Ew = randn(m, n)
Ew = 1e-6 * Ew / opnorm(Ew, 2)
Fw = svd(Aw + Ew)
k = 2
gap = σs[k] - σs[k + 1]
sinθ = opnorm(U0[:, k+1:end]' * Fw.U[:, 1:k], 2)
row("gap σ₂ - σ₃", fmt(gap))
row("sin Θ (top-2 left subspace)", fmt(sinθ))
row("‖E‖/gap", fmt(opnorm(Ew, 2) / gap))
row("ratio sinΘ / (‖E‖/gap)", @sprintf("%.4f", sinθ / (opnorm(Ew, 2) / gap)))

# Degeneracy: near-equal singular values make the basis arbitrary.
σd = [1.0, 1.0, 0.5, 0.2]
Ad = U0 * Diagonal(σd) * V0'
Ed = randn(m, n)
Ed = 1e-8 * Ed / opnorm(Ed, 2)
Fd = svd(Ad + Ed)
angle1 = acos(clamp(abs(dot(U0[:, 1], Fd.U[:, 1])), 0.0, 1.0))
row("degenerate pair σ₁ = σ₂ = 1", "")
row("‖E‖₂", fmt(opnorm(Ed, 2)))
row("max |Δσ|", fmt(maximum(abs.(svdvals(Ad + Ed) - σd))))
row("angle between u₁ and û₁ (rad)", fmt(angle1), "basis is not stable")

# ---------------------------------------------------------------------------
sec("4. Computed SVD: direct versus the AᵀA route")

Uq, _ = qr(randn(6, 6))
Vq, _ = qr(randn(6, 6))
Uq = Matrix(Uq)
Vq = Matrix(Vq)
for κ in (1e4, 1e6, 1e8)
    σκ = exp.(range(0.0, -log(κ); length = 6))
    Aκ = Uq * Diagonal(σκ) * Vq'
    Fκ = svd(Aκ)                       # LAPACK gesdd, as Julia's svd does
    λκ = eigvals(Symmetric(Aκ' * Aκ)) # the "recursive" route
    σrec = sqrt.(max.(λκ, 0.0))
    row("κ = $(κ)", "")
    row("  σ_min, exact", fmt(σκ[6]))
    row("  rel. error, gesdd", fmt(reldiff(Fκ.S[6], σκ[6])))
    row("  rel. error, √eig(AᵀA)", fmt(reldiff(σrec[1], σκ[6])), "smallest eigenvalue = " * fmt(minimum(λκ)))
    row("  κ estimate from AᵀA", fmt(sqrt(maximum(λκ) / max(minimum(λκ), eps()))))
end

# ---------------------------------------------------------------------------
sec("5. Truncation in an MPS: discarded weight versus amplitude")

sites = siteinds("S=1/2", 4)

function norm_error(X, ψt, sites)
    return norm(vec(X) - vec(Array(contract(ψt), sites...)))
end

for ε in (1e-3, 1e-5, 1e-6)
    X = zeros(2, 2, 2, 2)
    X[1, 1, 1, 1] = 1.0
    X[2, 2, 1, 1] = ε
    X ./= norm(X)
    ψ = MPS(X, sites)
    errs = Float64[]
    cb = function (; link, truncation_error)
        push!(errs, truncation_error)
        return nothing
    end
    ψt = truncate(ψ; maxdim = 1, cutoff = 0.0, callback = cb)
    row("ε = $ε", "")
    row("  maxlinkdim before / after", "$(maxlinkdim(ψ)) / $(maxlinkdim(ψt))")
    row("  max reported truncerr", fmt(maximum(errs)), "discarded weight")
    row("  actual ‖X - X_trunc‖₂", fmt(norm_error(X, ψt, sites)))
    row("  amplitude / √weight", @sprintf("%.4f", norm_error(X, ψt, sites) / sqrt(maximum(errs))))
end

# The cutoff rule itself: keep σ while the accumulated weight stays below cutoff.
for (ε, cut) in ((1e-4, 1e-10), (1e-6, 1e-10))
    X = zeros(2, 2, 2, 2)
    X[1, 1, 1, 1] = 1.0
    X[2, 2, 1, 1] = ε
    X ./= norm(X)
    ψ = MPS(X, sites)
    errs = Float64[]
    cb = function (; link, truncation_error)
        push!(errs, truncation_error)
        return nothing
    end
    ψt = truncate(ψ; maxdim = 10, cutoff = cut, callback = cb)
    kept = maxlinkdim(ψt) == 1 ? "discarded" : "kept"
    row("ε = $ε, cutoff = $cut", kept)
    row("  max reported truncerr", fmt(maximum(errs)))
    row("  actual ‖X - X_trunc‖₂", fmt(norm_error(X, ψt, sites)))
end

# ---------------------------------------------------------------------------
sec("6. Sequential truncation versus the best rank-1 approximation")

# Best product state by alternating least squares on a 2x2x2x2 tensor. The
# overlap with a product state a⊗b⊗c⊗d is a multilinear form, so each local
# problem is a 2x2 contraction; the iteration finds a stationary point and the
# best of several starts is used.
function product_overlap(X, v)
    s = 0.0
    for i in 1:2, j in 1:2, k in 1:2, l in 1:2
        s += X[i, j, k, l] * v[1][i] * v[2][j] * v[3][k] * v[4][l]
    end
    return s
end

function local_update(X, v, site)
    out = zeros(2)
    for i in 1:2, j in 1:2, k in 1:2, l in 1:2
        idx = (i, j, k, l)
        w = 1.0
        for m in 1:4
            m == site || (w *= v[m][idx[m]])
        end
        out[idx[site]] += X[i, j, k, l] * w
    end
    n = norm(out)
    return n == 0 ? out : out ./ n
end

function best_product(X; starts = 12, sweeps = 60)
    best = 0.0
    for _ in 1:starts
        v = [normalize(randn(2)) for _ in 1:4]
        for _ in 1:sweeps
            for site in 1:4
                v[site] = local_update(X, v, site)
            end
        end
        best = max(best, abs(product_overlap(X, v)))
    end
    return best
end

seq_errors = Float64[]
best_errors = Float64[]
cut1_errors = Float64[]
ratios = Float64[]
over_cut1 = Float64[]
for _ in 1:60
    X = randn(2, 2, 2, 2)
    X ./= norm(X)
    ψ = MPS(X, sites)
    ψt = truncate(ψ; maxdim = 1, cutoff = 0.0)
    seq = norm_error(X, ψt, sites)
    ov = best_product(X)
    best = sqrt(max(0.0, 1.0 - ov^2))
    # Eckart–Young optimum at the first bond alone
    e1 = sqrt(max(0.0, 1.0 - svdvals(reshape(X, 2, 8))[1]^2))
    push!(seq_errors, seq)
    push!(best_errors, best)
    push!(cut1_errors, e1)
    push!(ratios, seq / best)
    push!(over_cut1, seq / e1)
end
sort!(ratios)
row("ratio ‖x - x_sequential‖ / ‖x - x_best product‖", "")
row("  minimum", @sprintf("%.4f", ratios[1]))
row("  median", @sprintf("%.4f", ratios[div(length(ratios), 2)]))
row("  maximum", @sprintf("%.4f", ratios[end]))
row("  TT-SVD bound √(N-1)", @sprintf("%.4f", sqrt(3.0)))
row("  mean sequential error", fmt(sum(seq_errors) / length(seq_errors)))
row("  mean best product error", fmt(sum(best_errors) / length(best_errors)))
row("  mean single-bond E–Y error (cut 1)", fmt(sum(cut1_errors) / length(cut1_errors)))
row("  mean ratio sequential / single-bond E–Y", @sprintf("%.4f", sum(over_cut1) / length(over_cut1)))
row("  max ratio sequential / single-bond E–Y", @sprintf("%.4f", maximum(over_cut1)))
row("  bound violations", string(count(>(sqrt(3.0)), ratios)))

# ---------------------------------------------------------------------------
sec("7. Schmidt spectrum, Rényi entropy bound, and heavy-tail counterexample")

# Part A: Exponentially decaying weights p_k ∝ exp(-0.4 * (k - 1)), k = 1..1024.
Dexp = 1024
p_exp = exp.(-0.4 .* collect(0:(Dexp - 1)))
p_exp ./= sum(p_exp)
S1_exp = -sum(p -> p > 0 ? p * log(p) : 0.0, p_exp)
α_renyi = 0.5
S_half_exp = (1 / (1 - α_renyi)) * log(sum(p -> p^α_renyi, p_exp))
row("exponential decay (D = $Dexp)", "")
row("  von Neumann S₁", fmt(S1_exp))
row("  Rényi S_{1/2}", fmt(S_half_exp))
tail_cumsum = reverse(cumsum(reverse(p_exp)))
for eps2 in (1e-4, 1e-8)
    χ_exact = findfirst(k -> (k == Dexp ? 0.0 : tail_cumsum[k + 1]) <= eps2, 1:Dexp)
    bound_logχ = S_half_exp + (α_renyi / (1 - α_renyi)) * log(1 / eps2)
    row("  ε² = $(eps2): exact min χ", string(χ_exact),
        "ln χ = $(round(log(χ_exact); sigdigits = 4)) ≤ bound $(round(bound_logχ; sigdigits = 4))")
end

# Part B: Heavy-tail distribution with p₁ = 1 - η and flat tail η / (D - 1), η = 0.5 / ln D.
eps2_ht = 1e-2
row("heavy-tail counterexample (ε² = $(eps2_ht), α = 1/2)", "")
for D in (100, 10_000, 1_000_000)
    η = 0.5 / log(D)
    p_tail = η / (D - 1)
    p1 = 1.0 - η
    S1_ht = -p1 * log(p1) - (D - 1) * p_tail * log(p_tail)
    S_half_ht = 2.0 * log(sqrt(p1) + (D - 1) * sqrt(p_tail))
    χ_ht = clamp(ceil(Int, D - (eps2_ht / η) * (D - 1)), 1, D)
    bound_logχ = S_half_ht + (α_renyi / (1 - α_renyi)) * log(1 / eps2_ht)
    row("  D = $D, η = $(round(η; sigdigits = 4))",
        "S₁ = $(round(S1_ht; sigdigits = 4)), S_{1/2} = $(round(S_half_ht; sigdigits = 4))",
        "χ_exact = $χ_ht, ln χ = $(round(log(χ_ht); sigdigits = 4)) ≤ bound $(round(bound_logχ; sigdigits = 4))")
end

sep()
println("\nend of 02-svd.jl")
