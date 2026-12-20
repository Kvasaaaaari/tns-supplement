include(joinpath(dirname(Base.active_project()), "common.jl"))
using LinearAlgebra, Random, Printf

banner("cases/case-a-implicit-ite/01-time-stepping")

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
    H
end

function legendre(x, nmax)
    P = zeros(nmax + 1)
    P[1] = 1.0; P[2] = x
    for n in 1:nmax-1
        P[n+2] = ((2n + 1) * x * P[n+1] - n * P[n]) / (n + 1)
    end
    P
end

"""Gauss-Legendre collocation rule of `src/spectral.jl:104-158`."""
function spectral_rule(p)
    J = SymTridiagonal(zeros(p), [k / sqrt(4k^2 - 1) for k in 1:p-1])
    x = eigvals(J)
    V = zeros(p, p); S = zeros(p, p)
    for i in 1:p
        P = legendre(x[i], p + 1)
        for m in 1:p
            V[i, m] = P[m]
        end
        S[i, 1] = x[i] + 1
        for m in 2:p
            n = m - 1
            S[i, m] = (P[n+2] - P[n]) / (2n + 1)
        end
    end
    x, V, S
end

# ------------------------------------------------- §1 the collocation matrices
sec("1. The collocation matrices V and S, and the diagonalised variant Q = S V⁻¹")

for p in (2, 4, 6, 8, 10)
    x, V, S = spectral_rule(p)
    Q = S / V
    F = eigen(Q)
    row("p = $p", "κ(V) = $(round(cond(V); digits = 2))   κ(Q) = $(round(cond(Q); digits = 2))",
        "κ(U) = $(fmt(cond(F.vectors)));  max|U⁻¹1| = $(fmt(maximum(abs, F.vectors \ ones(p))))")
    row("  eigenvalues of Q", join(string.(round.(complex.(F.values); digits = 2)), ", "))
end

# --------------------------------------------------------- §2 non-normality
sec("2. V and S are neither symmetric nor normal")

for p in (2, 4, 8)
    x, V, S = spectral_rule(p)
    row("p = $p", "‖V-Vᵀ‖ = $(round(norm(V - V'); digits = 2))",
        "‖VVᵀ-VᵀV‖/‖V‖² = $(round(norm(V*V' - V'*V) / norm(V)^2; digits = 2))")
    row("  S", "‖S-Sᵀ‖ = $(round(norm(S - S'); digits = 2))",
        "‖SSᵀ-SᵀS‖/‖S‖² = $(round(norm(S*S' - S'*S) / norm(S)^2; digits = 2))")
end

# --------------------------------------------- §3 a single mode: M(λ)
sec("3. A single mode: eigenvalues of M(λ) = V + (h/2)(λ-s)S at h = 5, p = 4")

_, V, S = spectral_rule(4)
h = 5.0
for λ in (0.0, 2.0, 4.0)
    M = V + (h / 2) * (λ) * S
    F = eigen(M)
    row("λ = $λ", "cond = $(round(cond(M); digits = 2))",
        "Re λ ∈ [$(round(minimum(real, F.values); digits = 2)), $(round(maximum(real, F.values); digits = 2))], max|Im λ| = $(round(maximum(abs ∘ imag, F.values); digits = 2))")
end

# ------------------------------- §4 the assembled stage operator on 4 sites
sec("4. The assembled stage operator: indefinite in the Legendre-coefficient basis")

function assembled(p)
    Hh = heisenberg(4)
    ev = eigvals(Symmetric(Hh))
    H0 = Hh - ev[1] * I
    _, V, S = spectral_rule(p)
    K = kron(V, Matrix(I, size(H0, 1), size(H0, 2))) + (h / 2) * kron(S, H0)
    sym = (K + K') / 2
    row("N = 4, p = $p", "κ(K) = $(fmt(cond(K)))",
        "κ(1 + (h/2)(H-s)) = $(round(cond(I(size(H0, 1)) + (h / 2) * H0); digits = 3));  min eig of sym part = $(round(eigmin(Symmetric(sym)); digits = 2))")
end
for p in (4, 8)
    assembled(p)
end

# ---------------------------------------------------- §5 shift safety
sec("5. Shift safety: H = diag(0, 4), Δτ = 2 (so c = Δτ/2 = 1)")

E = [0.0, 4.0]
for s in (-1.0, 0.0, 1.0, 2.0, 3.0)
    A = [1.0 + (2.0 / 2) * (E[1] - s) 0.0; 0.0 1.0 + (2.0 / 2) * (E[2] - s)]
    g = [(1 - (2.0 / 2) * (E[i] - s)) / (1 + (2.0 / 2) * (E[i] - s)) for i in 1:2]
    row("s = $s", "eig(A) = ($(A[1,1]), $(A[2,2]))",
        "|g| = ($(round(abs(g[1]); digits = 3)), $(round(abs(g[2]); digits = 3)))")
end

# -------------------------------------------------- §6 not L-stable
sec("6. A-stable but not L-stable: g(z) = (1-z/2)/(1+z/2), z = Δτ(λ-s)")

for z in (1.0, 10.0, 100.0, 1000.0)
    g = (1 - z / 2) / (1 + z / 2)
    row("z = $z", "g = $(round(g; digits = 4))", "|g| = $(round(abs(g); digits = 6)); |g|^10 = $(fmt(abs(g)^10)); exact e^{-z} = $(fmt(exp(-z)))")
end

# ---------------------------------------------------- §7 the METTS shift
sec("7. The Rayleigh-quotient shift is an upper bound on E₀ by construction")

function metts_shadow()
    for N in (4, 6)
        Hh = heisenberg(N)
        ev = eigvals(Symmetric(Hh))
        ψ0 = normalize(randn(size(Hh, 1)))
        rq = dot(ψ0, Hh * ψ0)
        for Δτ in (1.0, 10.0)
            row("N = $N, Δτ = $Δτ", "⟨H⟩ = $(round(rq; digits = 3)), E₀ = $(round(ev[1]; digits = 3))",
                "safe needs s < E₀ + 2/Δτ = $(round(ev[1] + 2 / Δτ; digits = 3))")
        end
    end
end
metts_shadow()

# ------------------------------- §8 the Runge–Kutta dictionary and R_s(z)
sec("8. The stage system is the s-stage Gauss–Legendre Runge–Kutta method")

"""Pade[s,s](z): the diagonal Padé approximant of exp(z)."""
function pade_ss(s, z)
    coef(k) = factorial(2s - k) * factorial(s) /
              (factorial(2s) * factorial(s - k) * factorial(k))
    return sum(coef(k) * z^k for k in 0:s) / sum(coef(k) * (-z)^k for k in 0:s)
end

"""Order conditions B(2p), C(p), D(p), the dictionary (4), and R_s(z)."""
function rk_dictionary()
    for p in 1:4
        x, V, S = spectral_rule(p)
        theta = (x .+ 1) ./ 2
        A = 0.5 * (S / V)
        b = (V') \ [1.0; zeros(p - 1)]
        Q = V \ S
        e1 = [1.0; zeros(p - 1)]

        eB = maximum(abs(sum(b .* theta .^ (k - 1)) - 1 / k) for k in 1:2p)
        eC = maximum(abs(sum(A[i, j] * theta[j]^(k - 1) for j in 1:p) - theta[i]^k / k)
                     for i in 1:p, k in 1:p)
        eD = maximum(abs(sum(b[i] * theta[i]^(k - 1) * A[i, j] for i in 1:p) -
                         b[j] * (1 - theta[j]^k) / k) for j in 1:p, k in 1:p)
        eQ = maximum(abs.(eigvals(Q) .- 2 .* eigvals(A)))

        eforms = 0.0
        epade = 0.0
        for z in (0.1, 1.0, 10.0)
            M = V .+ (z / 2) .* S
            R1 = 1 - z * (e1' * (M \ ones(p)))
            R2 = det(V .- (z / 2) .* S) / det(V .+ (z / 2) .* S)
            eforms = max(eforms, abs(R1 - R2))
            epade = max(epade, abs(R1 - pade_ss(p, -z)))
        end

        row("p = $p", "B=$(fmt(eB)) C=$(fmt(eC)) D=$(fmt(eD))",
            "max |eig(Q) - 2 eig(A)| = $(fmt(eQ))")
        row("", "three forms of R: $(fmt(eforms))",
            "against Padé(s,s)(-z): $(fmt(epade))")

        if p == 2
            At = [0.25 0.25-sqrt(3)/6; 0.25+sqrt(3)/6 0.25]
            row("p = 2 vs textbook tableau", "max |A - A_textbook| = $(fmt(maximum(abs.(A - At))))",
                "b = ($(round(b[1]; digits = 6)), $(round(b[2]; digits = 6)))")
        end
    end
end
rk_dictionary()

function stability_infinity()
    for p in 1:4
        _, V, S = spectral_rule(p)
        z = 1e8
        R = det(V .- (z / 2) .* S) / det(V .+ (z / 2) .* S)
        row("p = $p, z = 1e8", "R = $(round(R; digits = 7))",
            "(-1)^p = $((-1)^p)")
    end
end
stability_infinity()

println()
println("   z      R_1(z)     R_2(z)     R_4(z)   |R_4|^10      e^{-z}")
for z in (1.0, 10.0, 100.0)
    @printf("  %5.0f  %10.6f %10.6f %10.6f  %9.3e %10.3e\n",
            z, pade_ss(1, -z), pade_ss(2, -z), pade_ss(4, -z),
            abs(pade_ss(4, -z))^10, exp(-z))
end

for z in (1.0, 10.0)
    @printf("  error at z = %4.0f:  s=1 %.3e   s=2 %.3e   s=4 %.3e\n", z,
            abs(pade_ss(1, -z) - exp(-z)), abs(pade_ss(2, -z) - exp(-z)),
            abs(pade_ss(4, -z) - exp(-z)))
end

# ------------------------ §9 the four statements questioned by the review
sec("9. Sign of R_s, deficiency law, dominance ordering, and coercivity")

"""P_s(z) of (7), the numerator polynomial of the diagonal Padé approximant."""
function pade_poly(s, z)
    sum(factorial(2s - k) * factorial(s) /
        (factorial(2s) * factorial(s - k) * factorial(k)) * z^k for k in 0:s)
end

function sign_check()
    for p in 1:4
        _, V, S = spectral_rule(p)
        b = (V') \ [1.0; zeros(p - 1)]
        e_correct = 0.0
        e_wrong = 0.0
        for z in (0.3, 2.0, -5.0)
            M = V .+ (z / 2) .* S
            r_det = det(V .- (z / 2) .* S) / det(V .+ (z / 2) .* S)
            e_correct = max(e_correct, abs(r_det - pade_poly(p, -z) / pade_poly(p, z)))
            e_wrong = max(e_wrong, abs(r_det - pade_poly(p, z) / pade_poly(p, -z)))
        end
        row("p = $p", "|R - P(-z)/P(z)| = $(fmt(e_correct))",
            "|R - P(z)/P(-z)| = $(fmt(e_wrong))")
    end
    # at p = 1 the correct ratio must be g(z) of (9)
    zz = 3.7
    row("p = 1, z = $zz", "P(-z)/P(z) = $(round(pade_poly(1, -zz) / pade_poly(1, zz); digits = 12))",
        "g(z) = $(round((1 - zz / 2) / (1 + zz / 2); digits = 12))")
end
sign_check()

function deficiency()
    for p in 1:4
        vals = Float64[]
        for z in (1e4, 1e5, 1e6)
            push!(vals, (1 - abs(pade_ss(p, -z))) * z)
        end
        row("p = $p", "z(1-|R|) at z=1e4,1e5,1e6: $(join(round.(vals; digits = 4), ", "))",
            "2p(p+1) = $(2p * (p + 1))")
    end
end
deficiency()

function dominance()
    N = 4
    Hh = heisenberg(N)
    ev = eigvals(Symmetric(Hh))
    E0 = ev[1]
    for Δτ in (10.0, 1.0)
        for s in (E0 - 0.5, E0, E0 + 0.5 * 2 / Δτ, E0 + 1.0, E0 + 2 / Δτ)
            g = abs.((1 .- Δτ .* (ev .- s) ./ 2) ./ (1 .+ Δτ .* (ev .- s) ./ 2))
            others = maximum(g[2:end])
            ratio = g[1] / others
            row("Δτ = $Δτ, s-E₀ = $(round(s - E0; digits = 3))",
                "|g| ground = $(round(g[1]; digits = 4)), max other = $(round(others; digits = 4))",
                "ratio = $(round(ratio; digits = 3));  min eig A_s = $(round(1 + Δτ / 2 * (E0 - s); digits = 4))")
        end
    end
end
dominance()

function coercivity()
    N = 4
    p = 4
    h = 5.0
    Hh = heisenberg(N)
    E0 = eigvals(Symmetric(Hh))[1]
    s = E0
    x, V, S = spectral_rule(p)
    b = (V') \ [1.0; zeros(p - 1)]
    A = 0.5 * (S / V)
    I16 = Matrix(I, 2^N, 2^N)
    I64 = Matrix(I, p * 2^N, p * 2^N)
    Hs = Hh - s * I16
    Kcoef = kron(V, I16) + (h / 2) * kron(S, Hs)
    Knode = I64 + h * kron(A, Hs)
    sym(M) = eigvals(Hermitian((M + M') / 2))
    D = kron(Diagonal(sqrt.(b)), I16)
    Khat = D * Knode * inv(D)
    chat = b ./ sqrt.(b)
    rhs = I64 + (h / 2) * kron(chat * chat', Hs)
    row("identity  K_coef = K_node (V ⊗ 1)", fmt(maximum(abs.(Kcoef - Knode * kron(V, I16)))),
        "Sym(K̂) = 1 + (h/2) ĉĉᵀ ⊗ Ĥ': $(fmt(maximum(abs.((Khat + Khat') / 2 - rhs))))")
    row("Sym(K_coef)", "range [$(round(sym(Kcoef)[1]; digits = 4)), $(round(sym(Kcoef)[end]; digits = 4))]",
        "κ(K_coef) = $(round(cond(Kcoef); digits = 2))")
    row("Sym(K̂)", "range [$(round(sym(Khat)[1]; digits = 4)), $(round(sym(Khat)[end]; digits = 4))]",
        "κ(K̂) = $(round(cond(Khat); digits = 2));  predicted [1, $(round(1 + h / 2 * (eigvals(Symmetric(Hh))[end] - s); digits = 4))]")
    row("algebraic stability", "max |B A + A' B - b b'| = $(fmt(maximum(abs.(Diagonal(b) * A + A' * Diagonal(b) - b * b'))))",
        "‖ĉ‖² = $(round(sum(chat .^ 2); digits = 12)),  Σb = $(round(sum(b); digits = 12))")
end
coercivity()
