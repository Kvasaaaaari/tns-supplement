include(joinpath(dirname(Base.active_project()), "common.jl"))
using LinearAlgebra, Random, Printf, Statistics
using LinearAlgebra: lu, qr

banner("nla/03-conditioning")

hilbert(n) = [1.0 / (i + j - 1) for i in 1:n, j in 1:n]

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
            spins[k] != spins[k+1] || continue
            t = s ⊻ ((1 << (k-1)) | (1 << k))
            H[s+1, t+1] += 0.5
        end
    end
    return H
end

# ------------------------------------------------------------ §1 condition numbers
sec("1. Condition numbers: Hilbert and the trapezoid operator")

for n in (4, 6, 8, 10)
    Hn = hilbert(n)
    row("Hilbert n = $n: κ₂", fmt(cond(Hn)), "cond(AᵀA) = $(fmt(cond(Hn)^2))")
end

row("—", "", "")
row("N", "ΔE", "κ(A) at Δτ = 1 and 10")
for N in (4, 5, 6, 7, 8)
    Hh = heisenberg(N)
    ev = eigvals(Symmetric(Hh))
    ΔE = ev[end] - ev[1]
    for Δτ in (1.0, 10.0)
        A = Matrix(I, size(Hh, 1), size(Hh, 2)) + 0.5 * Δτ * (Hh - ev[1] * I)
        row("  N = $N, Δτ = $Δτ",
            "E0 = $(round(ev[1]; digits = 6)), Emax = $(round(ev[end]; digits = 6))",
            "ΔE = $(round(ΔE; digits = 6)), κ = $(fmt(cond(A)))")
    end
end

# ------------------------------------------------------- §2 forward error bound
sec("2. Perturbing b: forward error against the κ bound")

for n in (4, 6, 8)
    A = hilbert(n); x = ones(n); b = A * x
    δb = randn(n); δb .*= 1e-10 * norm(b) / norm(δb)
    x̂ = A \ (b + δb)
    row("Hilbert n = $n, ‖δb‖/‖b‖ = 1e-10",
        "‖δx‖/‖x‖ = $(fmt(norm(x̂ - x) / norm(x)))",
        "bound κ‖δb‖/‖b‖ = $(fmt(cond(A) * 1e-10))")
end

# --------------------------------------------- §3 backward error and normal eqs
sec("3. Backward error: LU, QR, and the normal equations")

n = 10
A = hilbert(n); x = ones(n); b = A * x
for (name, xs) in (("LU", A \ b),
                   ("QR", qr(A) \ b),
                   ("normal equations", (A' * A) \ (A' * b)))
    r = b - A * xs
    η = maximum(abs.(r) ./ (abs.(A) * abs.(xs) .+ abs.(b)))
    row(name, "‖x - x̂‖/‖x‖ = $(fmt(norm(xs - x) / norm(x)))",
        "‖r‖/‖b‖ = $(fmt(norm(r) / norm(b))), η = $(fmt(η))")
end
row("κ(A) ε", fmt(cond(A) * eps()),
    "κ(A²) ε = $(fmt(cond(A)^2 * eps()))")

# ------------------------------------------------ §4 attainable accuracy/refine
sec("4. Attainable accuracy: refinement working, and refinement stalling")

function refine_demo(name, A, x0; steps = 4)
    x = ones(size(A, 1))
    b = A * x
    F = lu(A)
    Ab = BigFloat.(A); bb = BigFloat.(b)
    xs = copy(x0)
    row("$name, initial", fmt(norm(xs - x) / norm(x)),
        "κ ε = $(fmt(cond(A) * eps()))")
    for it in 1:steps
        r = bb - Ab * BigFloat.(xs)
        row("  step $it: true ‖r‖/‖b‖", fmt(norm(Float64.(r)) / norm(b)),
            "‖x - x̂‖/‖x‖ = $(fmt(norm(xs - x) / norm(x)))")
        xs = xs + (F \ Float64.(r))
    end
    row("  final", fmt(norm(xs - x) / norm(x)),
        "computed ‖r‖/‖b‖ = $(fmt(norm(b - A * xs) / norm(b)))")
end

G = Matrix(qr(randn(30, 30)).Q)
A6 = G * Diagonal(10 .^ collect(range(0, 6, length = 30))) * G'
A6 = (A6 + A6') / 2
xex = ones(30)
refine_demo("SPD, κ = 1e6, x0 perturbed by 1e-2",
            A6, A6 \ (A6 * xex) .+ 1e-2 * randn(30))

H10 = hilbert(10)
refine_demo("Hilbert n = 10", H10, H10 \ (H10 * ones(10)) .+ 1e-2 * randn(10))

# --------------------------------------------- §5 residual measurement: energy form
sec("5. Measuring the residual: ‖b - Ax‖ versus the energy form")

function residual_forms(n, κtarget)
    G = Matrix(qr(randn(n, n)).Q)
    A = G * Diagonal(10 .^ collect(range(0, log10(κtarget), length = n))) * G'
    A = (A + A') / 2
    x = ones(n); b = A * x
    x̂ = x + 1e-9 * randn(n)
    r_direct = norm(b - A * x̂)
    r_e64 = sqrt(max(0.0, dot(x̂, A' * (A * x̂)) - 2 * dot(A * x̂, b) + dot(b, b)))  # trap-demo: intentional cancellation
    Ab = BigFloat.(A); xb = BigFloat.(x̂); bb = BigFloat.(b)
    r_ebf = Float64(sqrt(dot(xb, Ab' * (Ab * xb)) - 2 * dot(Ab * xb, bb) + dot(bb, bb)))  # trap-demo: BigFloat comparison
    row("κ(A)", fmt(cond(A)))
    row("‖b - Ax̂‖ direct", fmt(r_direct))
    row("energy form, Float64", fmt(r_e64), "catastrophic cancellation")
    row("energy form, BigFloat", fmt(r_ebf))
    row("√ε ‖b‖", fmt(sqrt(eps()) * norm(b)), "Float64 resolution floor")
    row("‖b‖", fmt(norm(b)))
    return nothing
end
residual_forms(40, 1e6)

# ------------------------------------------------------------- §6 scaling effect
sec("6. κ is a property of the matrix, not of the problem: scaling")

A4 = [1.0 2.0; 3.0 4.0]
D = Diagonal([1.0, 0.1])
row("κ(A), A = [[1,2],[3,4]]", fmt(cond(A4)))
row("κ(D A), D = diag(1, 0.1)", fmt(cond(D * A4)))
row("κ(A D)", fmt(cond(A4 * D)))
row("κ(diag(1, 1e-8))", fmt(cond(Diagonal([1.0, 1e-8]))),
    "same operator, rescaled")
row("κ(Q) for orthogonal Q", fmt(cond(Matrix(qr(randn(4, 4)).Q))),
    "unitary invariance: κ = 1")

# ------------------------------------------------------- §7 tunable-gap 2x2
sec("7. Tunable-gap 2x2 example: exact, QR, and normal equations")

x_gap = [1.0, -1.0]
for δ in (1e-4, 1e-7, 1e-8)
    A_gap = [1.0 1.0; 1.0 1.0 + δ]
    b_gap = [0.0, -δ]   # exact A(δ) * [1, -1]
    x_qr = qr(A_gap) \ b_gap
    err_qr = norm(x_qr - x_gap) / norm(x_gap)
    ne_str = try
        x_ne = (A_gap' * A_gap) \ (A_gap' * b_gap)
        fmt(norm(x_ne - x_gap) / norm(x_gap))
    catch e
        "singular (" * string(typeof(e)) * ")"
    end
    row("δ = $(δ): κ₂(A) = $(fmt(cond(A_gap))), κ₂(AᵀA) = $(fmt(cond(A_gap)^2))",
        "QR rel.err = $(fmt(err_qr))",
        "normal eqs rel.err = $(ne_str)")
end

# -------------------------------------- §8 4-site Heisenberg energy-form trap
sec("8. 4-site Heisenberg energy-form vs. direct residual (Δτ = 0.2)")

H4 = heisenberg(4)
ev4 = eigvals(Symmetric(H4))
A_h4 = Matrix(I, 16, 16) + 0.1 * (H4 - ev4[1] * I)
b_h4 = ones(16) / 4.0
x_h4 = A_h4 \ b_h4
ξ4 = normalize(randn(16))
for (lbl, x_cand) in (("exact solve x̂ = A\\b", x_h4),
                      ("perturbed x̂ = x + 1e-9 ξ", x_h4 + 1e-9 * ξ4))
    r_dir = norm(b_h4 - A_h4 * x_cand)
    r2_raw = dot(x_cand, A_h4' * (A_h4 * x_cand)) - 2 * dot(A_h4 * x_cand, b_h4) + dot(b_h4, b_h4)  # trap-demo: intentional cancellation
    r_e64 = sqrt(max(0.0, r2_raw))
    Ab4 = BigFloat.(A_h4); xb4 = BigFloat.(x_cand); bb4 = BigFloat.(b_h4)
    r_ebf = Float64(sqrt(max(BigFloat(0), dot(xb4, Ab4' * (Ab4 * xb4)) - 2 * dot(Ab4 * xb4, bb4) + dot(bb4, bb4))))  # trap-demo: BigFloat comparison
    row(lbl, "direct = $(fmt(r_dir))",
        "Float64 energy = $(fmt(r_e64)), BigFloat energy = $(fmt(r_ebf))")
end
row("4-site Heisenberg √ε‖b‖ floor", fmt(sqrt(eps()) * norm(b_h4)))

# ------------------------------------------- §9 ε-pseudospectra sensitivity
sec("9. ε-Pseudospectra and non-normal sensitivity")

D8 = Matrix(Diagonal(collect(1.0:8.0)))
J8 = Matrix(1.0I, 8, 8) + diagm(1 => ones(7))
B2 = [1.0 10.0; 0.0 1.0]
z_probe = 1.0 + 0.2im
ε_probe = 1e-4

for (name, M) in (("normal D₈ = diag(1..8)", D8),
                  ("Jordan block J₈(1)", J8),
                  ("2x2 shear B₂ = [[1,10],[0,1]]", B2))
    nM = size(M, 1)
    res_norm = 1.0 / svdvals(z_probe * I - M)[end]
    spec_M = eigvals(ComplexF64.(M))
    # Deterministic corner perturbation ε e_n e_1ᵀ plus random $\|E\|_2 = ε$ trials
    E_corner = zeros(nM, nM); E_corner[end, 1] = ε_probe
    shift_corner = maximum(minimum(abs.(λ .- spec_M)) for λ in eigvals(M + E_corner))
    max_rand_shift = 0.0
    for _ in 1:20
        Er = randn(nM, nM); Er .*= ε_probe / opnorm(Er, 2)
        sr = maximum(minimum(abs.(λ .- spec_M)) for λ in eigvals(M + Er))
        max_rand_shift = max(max_rand_shift, sr)
    end
    row(name, "‖(zI - A)⁻¹‖₂ at 1+0.2i = $(fmt(res_norm))",
        "corner Δλ = $(fmt(shift_corner)), max rand Δλ = $(fmt(max_rand_shift)) (ε = $(ε_probe))")
end
