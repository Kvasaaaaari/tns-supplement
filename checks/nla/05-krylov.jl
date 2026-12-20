include(joinpath(dirname(Base.active_project()), "common.jl"))
using LinearAlgebra, Random, Printf, Statistics
import KrylovKit

banner("nla/05-krylov")

"""Arnoldi with modified Gram-Schmidt. Returns V (n x k+1), Hbar (k+1 x k)."""
function arnoldi(A, b, k)
    n = length(b)
    V = zeros(n, k + 1)
    Hb = zeros(k + 1, k)
    V[:, 1] = b / norm(b)
    for j in 1:k
        w = A * V[:, j]
        for i in 1:j
            Hb[i, j] = dot(V[:, i], w)
            w -= Hb[i, j] * V[:, i]
        end
        for i in 1:j                       # reorthogonalisation
            c = dot(V[:, i], w)
            Hb[i, j] += c
            w -= c * V[:, i]
        end
        Hb[j+1, j] = norm(w)
        Hb[j+1, j] < 1e-14 && break
        V[:, j+1] = w / Hb[j+1, j]
    end
    return V, Hb
end

"""GMRES with Givens rotations; returns the residual history."""
function gmres_hist(A, b; tol = 1e-12, maxit = 100)
    n = length(b); β = norm(b)
    V = zeros(n, maxit + 1); Hb = zeros(maxit + 1, maxit)
    V[:, 1] = b / β
    g = zeros(maxit + 1); g[1] = β
    cs = zeros(maxit); sn = zeros(maxit)
    hist = Float64[]
    for j in 1:maxit
        w = A * V[:, j]
        for i in 1:j
            Hb[i, j] = dot(V[:, i], w); w -= Hb[i, j] * V[:, i]
        end
        for i in 1:j
            c = dot(V[:, i], w); Hb[i, j] += c; w -= c * V[:, i]
        end
        Hb[j+1, j] = norm(w)
        hnext = Hb[j+1, j]
        for i in 1:j-1
            t = cs[i] * Hb[i, j] + sn[i] * Hb[i+1, j]
            Hb[i+1, j] = -sn[i] * Hb[i, j] + cs[i] * Hb[i+1, j]
            Hb[i, j] = t
        end
        r = hypot(Hb[j, j], Hb[j+1, j])
        cs[j] = Hb[j, j] / r; sn[j] = Hb[j+1, j] / r
        Hb[j, j] = r; Hb[j+1, j] = 0.0
        g[j+1] = -sn[j] * g[j]; g[j] = cs[j] * g[j]
        push!(hist, abs(g[j+1]))
        abs(g[j+1]) < tol * β && break
        hnext <= 0 && break
        V[:, j+1] = w / hnext
    end
    return hist
end

"""CG with the exact A-norm error (x_exact known)."""
function cg_hist(A, b, xex; tol = 1e-12, maxit = 1000)
    x = zeros(length(b)); r = copy(b); p = copy(r)
    ρ = dot(r, r); hist = Tuple{Float64,Float64,Float64}[]
    for it in 1:maxit
        Ap = A * p; α = ρ / dot(p, Ap)
        x += α * p; r -= α * Ap
        eA = sqrt(dot(x - xex, A * (x - xex)))
        push!(hist, (norm(r), eA, norm(b - A * x)))
        ρnew = dot(r, r)
        β = ρnew / ρ; ρ = ρnew
        p = r + β * p
        sqrt(ρ) < tol * norm(b) && break
    end
    return hist, x
end

# ----------------------------------------------------------------- §1 Arnoldi
sec("1. Arnoldi: AV_k = V_{k+1} H̄_k")

A = randn(8, 8); b = randn(8); b ./= norm(b)
V, Hb = arnoldi(A, b, 6)
row("‖V'V - I‖", fmt(norm(V' * V - I(7))))
row("‖A V_k - V_{k+1} H̄_k‖", fmt(norm(A * V[:, 1:6] - V * Hb)))
row("first row of H̄_k (rounded)", string(round.(Hb[1, 1:6]; digits = 1)))

# --------------------------------------------------------- §2 GMRES and spectra
sec("2. GMRES: the eigenvalues do not determine convergence")

J = Matrix(I, 8, 8) + diagm(1 => ones(7))
hJ = gmres_hist(J, ones(8) ./ sqrt(8); maxit = 8)
row("Jordan block J8(1), b = ones/√8", "residuals after k = 1..8",
    join(string.(round.(hJ; sigdigits = 3)), ", "))
D = Diagonal(1.0:8.0)
hD = gmres_hist(Matrix(D), ones(8); maxit = 8)
row("Hermitian diag(1..8), b = ones", "", join(string.(round.(hD; sigdigits = 3)), ", "))

X = Matrix(I, 8, 8) + 5.0 * tril(ones(8, 8), -1)
Aill = X * Matrix(D) / X
hA = gmres_hist(Aill, ones(8); maxit = 8)
row("X diag(1..8) X⁻¹, κ(X) = $(round(cond(X); sigdigits = 3))", "",
    join(string.(round.(hA; sigdigits = 3)), ", "))
row("same spectrum {1..8}, κ(A) = $(round(cond(Aill); sigdigits = 3))", "",
    "convergence degrades with κ(X)")

# --------------------------------------------------------------------- §3 CG
sec("3. CG: the κ bound and its 1/2 power")

H8 = [1.0 / (i + j - 1) for i in 1:8, j in 1:8]
function spd_with_kappa(n, κ)
    Q = Matrix(qr(randn(n, n)).Q)
    return Q * Diagonal(10 .^ collect(range(0, log10(κ), length = n))) * Q'
end
for κ in (100.0, 1e4)
    Aκ = spd_with_kappa(200, κ)
    xex = ones(200); bκ = Aκ * xex
    h, x̂ = cg_hist(Aκ, bκ, xex; tol = 1e-10, maxit = 600)
    its = length(h)
    ρb = (sqrt(κ) - 1) / (sqrt(κ) + 1)
    row("κ = $κ: iterations to ‖r‖/‖b‖ < 1e-10", string(its),
        "bound 2ρ^k with ρ = $(round(ρb; sigdigits = 3))")
    row("  final ‖x-x̂‖_A/‖x‖_A", fmt(h[end][2] / sqrt(dot(xex, Aκ * xex))),
        "bound at k = $its: $(fmt(2 * ρb^its))")
end

# ------------------------------------------------ §4 CG in floating point
sec("4. CG in floating point: the recursive residual and the true one part ways")

for (name, kap, its) in (("κ = 1e4", 1e4, (10, 100, 400, 800, 1600)),
                         ("κ = 1e10", 1e10, (100, 500, 1000, 2000, 3000)))
    A6 = spd_with_kappa(100, kap)
    xex = ones(100); b6 = A6 * xex
    hist, x̂ = cg_hist(A6, b6, xex; tol = 0.0, maxit = maximum(its))
    for it in its
        rrec, eA, rt = hist[it]
        row("$name, iter $it", "recursive $(fmt(rrec / norm(b6)))",
            "true $(fmt(rt / norm(b6)));  ‖x-x̂‖_A/‖x‖_A = $(fmt(eA / sqrt(dot(xex, A6 * xex))))")
    end
    row("$name: κ ε", fmt(kap * eps()), "attainable-accuracy scale; final true residual $(fmt(hist[end][3] / norm(b6)))")
end

# -------------------------------------------------------------- §5 f(A)b
sec("5. f(A)b: exp and 1/x as one principle")

Qh = Matrix(qr(randn(30, 30)).Q)
Ah = Qh * Diagonal(collect(1.0:30.0)) * Qh'
bh = ones(30)
for k in (5, 10, 20, 25)
    Vk, Hk = arnoldi(Ah, bh, k)
    ek = Vk[:, 1:k] * (exp(Hk[1:k, 1:k]) * (Vk[:, 1:k]' * bh))
    exact = exp(Ah) * bh
    row("exp: k = $k", fmt(norm(ek - exact) / norm(exact)))
end

# FOM (Galerkin) vs GMRES (least squares) on the same system
A5 = randn(20, 20) + 5.0 * I; bs = ones(20)
xs = A5 \ bs
for k in (3, 5, 8, 12)
    Vk, Hk = arnoldi(A5, bs, k)
    Hsq = Hk[1:k, 1:k]
    fom = Vk[:, 1:k] * (Hsq \ (Vk[:, 1:k]' * bs))
    row("k = $k: FOM residual", fmt(norm(A5 * fom - bs) / norm(bs)),
        "error $(fmt(norm(fom - xs) / norm(xs)))")
end

h5 = gmres_hist(A5, bs; maxit = 12)
row("same system: GMRES residual at k = 3,5,8,12",
    string(round.([h5[3], h5[5], h5[8], h5[12]] ./ norm(bs); sigdigits = 3)),
    "GMRES ≤ FOM at every k (least squares beats Galerkin)")

# --------------------------------------------------- §6 KrylovKit selection
sec("6. KrylovKit: CG requires positive definiteness, MINRES is absent")

Sind = [1.0 0.0 0.0; 0.0 -2.0 0.0; 0.0 0.0 3.0]
bind = [1.0, 1.0, 1.0]
sol_g, info_g = KrylovKit.linsolve(Sind, bind; ishermitian = true, krylovdim = 10, maxiter = 10, verbosity = 0)
row("linsolve(ishermitian = true) on indefinite 3x3", fmt(norm(Sind * sol_g - bind)),
    "converged = $(info_g.converged)")
S2 = [1.0 0.0; 0.0 -1.0]; b2 = [1.0, 1.0]
sol_c, info_c = KrylovKit.linsolve(S2, b2; ishermitian = true, isposdef = true,
                                   krylovdim = 4, maxiter = 2, verbosity = 0)
row("linsolve(isposdef = true) → CG on diag(1,-1), b = (1,1)",
    fmt(norm(S2 * sol_c - b2)), "converged = $(info_c.converged); p'Ap = 0 at step 1")
sol_g2, info_g2 = KrylovKit.linsolve(S2, b2; ishermitian = true, krylovdim = 4, maxiter = 2, verbosity = 0)
row("linsolve(ishermitian = true) → GMRES on the same", fmt(norm(S2 * sol_g2 - b2)),
    "converged = $(info_g2.converged)")

# -------------------------------------- §7 worked 3x3 & symmetrisation
sec("7. Worked 3x3 non-normal matrix and its symmetrisation")

A3 = [2.0 1.0 2.0; 0.0 3.0 1.0; 0.0 0.0 4.0]
Asym3 = 0.5 * (A3 + A3')
b3 = [0.0, 0.0, 1.0]
V3_nn, H3_nn = arnoldi(A3, b3, 3)
row("3x3 non-normal Arnoldi H̄₂ col 1",
    join(string.(round.(H3_nn[1:2, 1]; sigdigits = 6)), ", "),
    "exact 4.0, √5 = $(round(sqrt(5.0); sigdigits = 6))")
row("3x3 non-normal Arnoldi H̄₂ col 2",
    join(string.(round.(H3_nn[1:3, 2]; sigdigits = 6)), ", "),
    "exact 0.0, 2.6, 1/5 = 0.2")
h3_gmres_nn = gmres_hist(A3, b3; tol = 0.0, maxit = 3)
row("3x3 non-normal GMRES ‖r_k‖ (k=1..3)",
    join([fmt(x) for x in h3_gmres_nn], ", "))

V3_sym, H3_sym = arnoldi(Asym3, b3, 3)
T3_sym = V3_sym[:, 1:3]' * Asym3 * V3_sym[:, 1:3]
row("symmetrised 3x3 off-tridiagonal max |T₁₃|", fmt(abs(T3_sym[1, 3])),
    "α = $(round.(diag(T3_sym); sigdigits = 5)), β = $(round.(diag(T3_sym, 1); sigdigits = 5))")
h3_cg, _ = cg_hist(Asym3, b3, Asym3 \ b3; tol = 0.0, maxit = 3)
h3_gmres_sym = gmres_hist(Asym3, b3; tol = 0.0, maxit = 3)
row("symmetrised 3x3 CG ‖r_k‖ (k=1..3)",
    join([fmt(t[3]) for t in h3_cg], ", "))
row("symmetrised 3x3 GMRES ‖r_k‖ (k=1..3)",
    join([fmt(x) for x in h3_gmres_sym], ", "))

# ------------------------------------ §8 Gauss-Christoffel quadrature for exp
sec("8. Two-level and four-level Gauss-Christoffel quadrature for exp(-z)")

H2_q = Diagonal([0.0, 4.0])
b2_q = [1.0, 1.0] ./ sqrt(2.0)
exact2_bilin = dot(b2_q, exp(-H2_q) * b2_q)
for k in (1, 2)
    Vq, Hkq = arnoldi(Matrix(H2_q), b2_q, k)
    Tk = Symmetric(Hkq[1:k, 1:k])
    FT = eigen(Tk)
    quad_val = sum((FT.vectors[1, j]^2) * exp(-FT.values[j]) for j in 1:k)
    row("2-level diag(0,4), k = $k",
        "quad = $(fmt(quad_val)), exact = $(fmt(exact2_bilin))",
        "rel.err = $(fmt(reldiff(quad_val, exact2_bilin)))")
end

Qq = Matrix(qr(randn(4, 4)).Q)
Hq4 = Qq * Diagonal([0.0, 1.0, 5.0, 10.0]) * Qq'
bq4 = Qq * fill(0.5, 4)
exact4_vec = exp(-Hq4) * bq4
exact4_bilin = dot(bq4, exact4_vec)
for k in 1:4
    Vq, Hkq = arnoldi(Hq4, bq4, k)
    Tk = Symmetric(Hkq[1:k, 1:k])
    FT = eigen(Tk)
    quad_val = (norm(bq4)^2) * sum((FT.vectors[1, j]^2) * exp(-FT.values[j]) for j in 1:k)
    ek_vec = Vq[:, 1:k] * (exp(-Matrix(Tk)) * (Vq[:, 1:k]' * bq4))
    row("4-level {0,1,5,10}, k = $k",
        "quad rel.err = $(fmt(reldiff(quad_val, exact4_bilin)))",
        "vector rel.err = $(fmt(norm(ek_vec - exact4_vec) / norm(exact4_vec)))")
end

# ---------------------- §9 MGS-GMRES backward stability & residual drift
sec("9. MGS-GMRES backward stability (Paige-Rozloznik-Strakos) without reorth")

function mgs_gmres_no_reorth(A, b; maxit = 45)
    n = length(b)
    β = norm(b)
    normA = opnorm(A, 2)
    V = zeros(n, maxit + 1)
    Hb = zeros(maxit + 1, maxit)
    R = zeros(maxit, maxit)
    V[:, 1] = b / β
    g = zeros(maxit + 1)
    g[1] = β
    cs = zeros(maxit)
    sn = zeros(maxit)
    records = Tuple{Int, Float64, Float64, Float64, Float64}[]
    for j in 1:maxit
        w = A * V[:, j]
        for i in 1:j
            Hb[i, j] = dot(V[:, i], w)
            w -= Hb[i, j] * V[:, i]          # single-pass MGS, no reorthogonalisation
        end
        hnext = norm(w)
        Hb[j + 1, j] = hnext
        col = copy(Hb[1:j+1, j])
        for i in 1:j-1
            t = cs[i] * col[i] + sn[i] * col[i + 1]
            col[i + 1] = -sn[i] * col[i] + cs[i] * col[i + 1]
            col[i] = t
        end
        r = hypot(col[j], col[j + 1])
        cs[j] = col[j] / r
        sn[j] = col[j + 1] / r
        col[j] = r
        col[j + 1] = 0.0
        R[1:j, j] = col[1:j]
        g[j + 1] = -sn[j] * g[j]
        g[j] = cs[j] * g[j]
        y = UpperTriangular(R[1:j, 1:j]) \ g[1:j]
        xj = V[:, 1:j] * y
        r_true = norm(b - A * xj)
        η_j = r_true / (normA * norm(xj) + β)
        orth_loss = opnorm(V[:, 1:j]' * V[:, 1:j] - I(j), 2)
        push!(records, (j, orth_loss, abs(g[j + 1]) / β, r_true / β, η_j))
        hnext <= 0 && break
        V[:, j + 1] = w / hnext
    end
    return records
end

Aprs = spd_with_kappa(50, 1e14)
bprs = normalize(randn(50))
recs_prs = mgs_gmres_no_reorth(Aprs, bprs; maxit = 55)
for rec in recs_prs
    j, oloss, rrec, rtr, ηj = rec
    if j in (10, 20, 30, 40, 50, 55)
        row("MGS-GMRES (κ=1e14, n=50) k = $j",
            "‖V'V-I‖₂ = $(fmt(oloss)), rec = $(fmt(rrec))",
            "true = $(fmt(rtr)), η = $(fmt(ηj))")
    end
end
