# sym/01-lie-algebras-and-irreps.jl — executable checks for sym-01
# (Lie algebras u(1) and su(2), highest-weight irreps V_j, coproduct, Casimir, and O(2) counterexample).
# Dense LinearAlgebra only; no tensor-network or symmetry library is needed.
#
# Run from the vault root:
#
#     julia --project=checks checks/sym/01-lie-algebras-and-irreps.jl > checks/output/sym/01-lie-algebras-and-irreps.txt 2>&1

include(joinpath(dirname(Base.active_project()), "common.jl"))
using LinearAlgebra
using Printf

banner("sym/01-lie-algebras-and-irreps")

const σx = ComplexF64[0 1; 1 0]
const σy = ComplexF64[0 -im; im 0]
const σz = ComplexF64[1 0; 0 -1]

comm(A, B) = A * B - B * A

function site_op(o, i, n)
    m = ones(ComplexF64, 1, 1)
    for k in 1:n
        m = kron(m, k == i ? o : Matrix{ComplexF64}(I, 2, 2))
    end
    return m
end

function spin_irrep(j::Real)
    d = Int(round(2j + 1))
    ms = [j - k for k in 0:(d - 1)]
    Sz = Diagonal(ComplexF64.(ms)) |> Matrix
    Sp = zeros(ComplexF64, d, d)
    for k in 1:(d - 1)
        m = ms[k + 1]
        Sp[k, k + 1] = sqrt(j * (j + 1) - m * (m + 1))
    end
    Sm = copy(Sp')
    Sx = (Sp + Sm) / 2
    Sy = (Sp - Sm) / (2im)
    return (Sx, Sy, Sz, Sp, Sm)
end

# ---------------------------------------------------------------- §1 Lie algebra
sec("1. Tangent space su(2), skew vs Hermitian conventions, Jacobi, and BCH leading term")

X = (-im / 2) .* (σx, σy, σz)
S = (1 / 2) .* (σx, σy, σz)

skew_err = maximum(norm(Xa + Xa') for Xa in X)
trace_err = maximum(abs(tr(Xa)) for Xa in X)
herm_err = maximum(norm(Sa - Sa') for Sa in S)
conv_err = maximum(norm(S[a] - im * X[a]) for a in 1:3)

# Levi-Civita check for [X_a, X_b] = eps_{abc} X_c and [S_a, S_b] = i eps_{abc} S_c
eps3 = Dict((1, 2) => (1, 3), (2, 3) => (1, 1), (3, 1) => (1, 2),
            (2, 1) => (-1, 3), (3, 2) => (-1, 1), (1, 3) => (-1, 2))
comm_X_err = 0.0
comm_S_err = 0.0
for a in 1:3, b in 1:3
    rhs_X = haskey(eps3, (a, b)) ? eps3[(a, b)][1] * X[eps3[(a, b)][2]] : zeros(ComplexF64, 2, 2)
    rhs_S = haskey(eps3, (a, b)) ? im * eps3[(a, b)][1] * S[eps3[(a, b)][2]] : zeros(ComplexF64, 2, 2)
    global comm_X_err = max(comm_X_err, norm(comm(X[a], X[b]) - rhs_X))
    global comm_S_err = max(comm_S_err, norm(comm(S[a], S[b]) - rhs_S))
end

# Exponential map lands in SU(2)
A_gen = 0.7 * X[1] - 1.1 * X[2] + 0.4 * X[3]
U_exp = exp(A_gen)
unitary_err = norm(U_exp' * U_exp - I)
det_err = abs(det(U_exp) - 1.0)

# Jacobi identity
J_err = norm(comm(X[1], comm(X[2], X[3])) + comm(X[2], comm(X[3], X[1])) + comm(X[3], comm(X[1], X[2])))

row("max ||X_a + X_a^dag||, max |tr(X_a)|", @sprintf("%.3e, %.3e", skew_err, trace_err))
row("max ||S_a - S_a^dag||, max ||S_a - i X_a||", @sprintf("%.3e, %.3e", herm_err, conv_err))
row("commutator error [X_a,X_b], [S_a,S_b]", @sprintf("%.3e, %.3e", comm_X_err, comm_S_err))
row("exp(A) in SU(2): ||U^dag U - I||, |det U - 1|", @sprintf("%.3e, %.3e", unitary_err, det_err))
row("Jacobi identity error ||J(X_1,X_2,X_3)||", @sprintf("%.3e", J_err))

# BCH leading non-commutativity: log(exp(e X1) exp(e X2)) - e(X1+X2) - (e^2/2)[X1,X2] = O(e^3)
bch_errs = Float64[]
eps_vals = [1e-1, 1e-2, 1e-3]
for ε in eps_vals
    Z_exact = log(exp(ε * X[1]) * exp(ε * X[2]))
    Z_lin = ε * (X[1] + X[2])
    Z_bch2 = Z_lin + (ε^2 / 2) * comm(X[1], X[2])
    e1 = norm(Z_exact - Z_lin)
    e2 = norm(Z_exact - Z_bch2)
    push!(bch_errs, e2)
    row(@sprintf("BCH ε = %.0e: ||Z - Z1||, ||Z - Z2||", ε), @sprintf("%.6e, %.6e", e1, e2))
end
slope_bch = log10(bch_errs[1] / bch_errs[3]) / 2.0
row("BCH residual log-log slope (expected 3.0)", @sprintf("%.6f", slope_bch))

# Abelian u(1) contrast: exp(t X) exp(s Y) = exp((t+s) X)
u1_err = abs(exp(0.7im) * exp(-1.1im) - exp((0.7 - 1.1) * im))
row("u(1) Baker-Campbell-Hausdorff exactness", @sprintf("%.3e", u1_err))

# ---------------------------------------------------------------- §2 Irreps & Casimir
sec("2. Highest-weight irreps V_j and Casimir S^2 = j(j+1) I for j = 0 .. 5")

max_irrep_comm = 0.0
max_casimir_err = 0.0
max_central_err = 0.0
for two_j in 0:10
    j = two_j / 2
    d = two_j + 1
    Sx, Sy, Sz, Sp, Sm = spin_irrep(j)
    Sa = (Sx, Sy, Sz)
    c_err = 0.0
    for a in 1:3, b in 1:3
        rhs = haskey(eps3, (a, b)) ? im * eps3[(a, b)][1] * Sa[eps3[(a, b)][2]] : zeros(ComplexF64, d, d)
        c_err = max(c_err, norm(comm(Sa[a], Sa[b]) - rhs))
    end
    S2 = Sx * Sx + Sy * Sy + Sz * Sz
    cas_err = norm(S2 - j * (j + 1) * Matrix{ComplexF64}(I, d, d))
    cent_err = maximum(norm(comm(S2, A)) for A in Sa)
    global max_irrep_comm = max(max_irrep_comm, c_err)
    global max_casimir_err = max(max_casimir_err, cas_err)
    global max_central_err = max(max_central_err, cent_err)
    if two_j in (0, 1, 2, 3, 4, 10)
        row(@sprintf("j = %4.1f (d = %2d): j(j+1) = %5.2f", j, d, j * (j + 1)),
            @sprintf("comm=%.2e  cas=%.2e  cent=%.2e", c_err, cas_err, cent_err))
    end
end
row("max across all 11 irreps (j = 0..5)",
    @sprintf("comm=%.3e  cas=%.3e  cent=%.3e", max_irrep_comm, max_casimir_err, max_central_err))

# Dual representation V_j* ~= V_j and Frobenius-Schur indicator (-1)^(2j)
max_fs_intertwine = 0.0
max_fs_sym = 0.0
for two_j in (0, 1, 2, 3, 4)
    j = two_j / 2
    d = two_j + 1
    Sx, Sy, Sz = spin_irrep(j)
    ms = [j - (k - 1) for k in 1:d]
    eps_j = zeros(ComplexF64, d, d)
    for r in 1:d, c in 1:d
        if abs(ms[r] + ms[c]) < 1e-12
            p = round(Int, j - ms[r])
            eps_j[r, c] = iseven(p) ? 1.0 : -1.0
        end
    end
    fs_sgn = iseven(two_j) ? 1.0 : -1.0
    # Intertwining: eps_j * (-conj(S^a)) * eps_j^-1 == S^a
    int_err = maximum(norm(eps_j * (-conj(Sa)) * eps_j' - Sa) for Sa in (Sx, Sy, Sz))
    sym_err = max(norm(transpose(eps_j) - fs_sgn * eps_j), norm(eps_j * eps_j - fs_sgn * I))
    global max_fs_intertwine = max(max_fs_intertwine, int_err)
    global max_fs_sym = max(max_fs_sym, sym_err)
    if two_j in (1, 2, 3)
        row(@sprintf("dual V_%.1f*: FS=(-1)^(2j)=%+.0f", j, fs_sgn),
            @sprintf("intertwine=%.2e  (eps^T,eps^2)=%.2e", int_err, sym_err))
    end
end
row("max dual/FS err (j=0, 1/2, 1, 3/2, 2)",
    @sprintf("intertwine=%.3e  sym/sq=%.3e", max_fs_intertwine, max_fs_sym))

# ---------------------------------------------------------------- §3 Coproduct & O(2)
sec("3. Coproduct Leibniz rule, global SU(2) invariance of H (L=4), and O(2) counterexample")

# Leibniz rule: d/dt (exp(t X1) (x) exp(t X1))|_{t=0} = X1 (x) I + I (x) X1
ΔX1 = kron(X[1], Matrix{ComplexF64}(I, 2, 2)) + kron(Matrix{ComplexF64}(I, 2, 2), X[1])
h_fd = 1e-6
fd_deriv = (kron(exp(h_fd * X[1]), exp(h_fd * X[1])) - kron(exp(-h_fd * X[1]), exp(-h_fd * X[1]))) / (2h_fd)
row("Leibniz coproduct central-diff err (h=1e-6)", @sprintf("%.3e", norm(fd_deriv - ΔX1)))

# L=4 OBC Heisenberg chain invariance
L = 4
ΔS = [sum(site_op(S[a], i, L) for i in 1:L) for a in 1:3]
H4 = sum(sum(site_op(S[a], i, L) * site_op(S[a], i + 1, L) for a in 1:3) for i in 1:(L - 1))

# Homomorphism check for Δ(S^a) on L=4
hom_err = maximum(norm(comm(ΔS[a], ΔS[b]) - im * eps3[(a, b)][1] * ΔS[eps3[(a, b)][2]]) for (a, b) in keys(eps3))
alg_inv_err = maximum(norm(comm(H4, ΔS[a])) for a in 1:3)

# Global finite rotation U(g) = (x)_{i=1}^L exp(-i theta . S_i)
θ = (0.7, -1.1, 0.4)
u_site = exp(-im * (θ[1] * S[1] + θ[2] * S[2] + θ[3] * S[3]))
U_glob = foldl(kron, fill(u_site, L))
glob_inv_err = norm(U_glob * H4 * U_glob' - H4)
exp_coprod_err = norm(U_glob - exp(-im * (θ[1] * ΔS[1] + θ[2] * ΔS[2] + θ[3] * ΔS[3])))

row("L=4 coproduct homomorphism err", @sprintf("%.3e", hom_err))
row("L=4 ||[H, Δ(S^a)]|| (max over a=x,y,z)", @sprintf("%.3e", alg_inv_err))
row("L=4 ||U(g) H U(g)^dag - H||", @sprintf("%.3e", glob_inv_err))
row("L=4 ||U(g) - exp(-i θ·Δ(S))||", @sprintf("%.3e", exp_coprod_err))

# Disconnected O(2) = U(1) (x|) Z_2 counterexample: H = S^z_tot on L=3 spins-1/2
L3 = 3
Sz_tot3 = sum(site_op(S[3], i, L3) for i in 1:L3)
# Unitary reflection F = (x)_{i=1}^3 (2 S^x_i) = (x)_{i=1}^3 sigma^x_i in O(2) \ SO(2)
F_flip = foldl(kron, fill(2.0 * S[1], L3))
φ_test = 0.73
U_phi = exp(-im * φ_test * Sz_tot3)
U_mphi = exp(im * φ_test * Sz_tot3)

F_unitary_err = norm(F_flip' * F_flip - I)
F_invol_err = norm(F_flip * F_flip - I)
semidirect_err = norm(F_flip * U_phi * F_flip' - U_mphi)
u1_alg_err = norm(comm(Sz_tot3, Sz_tot3))
u1_grp_err = norm(U_phi * Sz_tot3 * U_phi' - Sz_tot3)
H_flipped = F_flip * Sz_tot3 * F_flip'
flip_sign_err = norm(H_flipped + Sz_tot3)

row("L=3 O(2) flip F: ||F^dag F - I||, ||F^2 - I||, ||F U(φ) F^dag - U(-φ)||",
    @sprintf("%.3e, %.3e, %.3e", F_unitary_err, F_invol_err, semidirect_err))
row("L=3 H=S^z_tot: ||[H, Δ(S^z)]||, ||U(φ) H U(φ)^dag - H||",
    @sprintf("%.3e, %.3e", u1_alg_err, u1_grp_err))
row("L=3 O(2) ||F H F^dag + H||", @sprintf("%.3e", flip_sign_err))
row("L=3 ||H||_F and ||F H F^dag - H||_F",
    @sprintf("%.6f, %.6f (exact sqrt(6), 2*sqrt(6))", norm(Sz_tot3), norm(H_flipped - Sz_tot3)))
