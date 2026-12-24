# sym/04-nonabelian-sweep-stack.jl — checks for sym-04 (non-Abelian symmetry: lifting the sweep stack).
# Dense LinearAlgebra only; no tensor-network or symmetry library is needed.
# Transcript: checks/output/sym/04-nonabelian-sweep-stack.txt.
#
# Run from the vault root:
#
#     julia --project=checks checks/sym/04-nonabelian-sweep-stack.jl > checks/output/sym/04-nonabelian-sweep-stack.txt 2>&1

include(joinpath(dirname(Base.active_project()), "common.jl"))
using LinearAlgebra
using Printf
using Random

banner("sym/04-nonabelian-sweep-stack")

const sx = [0 1; 1 0] / 2
const sy = [0 -im; im 0] / 2
const sz = [1 0; 0 -1] / 2

function site_op(o, i, n)
    m = ones(ComplexF64, 1, 1)
    for k in 1:n
        m = kron(m, k == i ? o : Matrix{ComplexF64}(I, 2, 2))
    end
    return m
end

spin_dot(i, j, n) = sum(site_op(o, i, n) * site_op(o, j, n) for o in (sx, sy, sz))

function total_S2(n)
    Sx = sum(site_op(sx, i, n) for i in 1:n)
    Sy = sum(site_op(sy, i, n) for i in 1:n)
    Sz = sum(site_op(sz, i, n) for i in 1:n)
    return Sx * Sx + Sy * Sy + Sz * Sz
end

# ---------------------------------------------------------------- §1 L=4 benchmark card
sec("1. L=4 OBC spin-1/2 Heisenberg benchmark card (bond & full chain, metric, non-Hermiticity)")

up, dn = [1.0, 0.0], [0.0, 1.0]
singlet = (kron(up, dn) - kron(dn, up)) / sqrt(2)
tp, tm = kron(up, up), kron(dn, dn)
t0 = (kron(up, dn) + kron(dn, up)) / sqrt(2)

# Coupling order (12)(34), Condon-Shortley phases:
# |ss> = |0,0>_12 (x) |0,0>_34
# |tt;0> = (1/sqrt(3))(|1,1>_12|1,-1>_34 - |1,0>_12|1,0>_34 + |1,-1>_12|1,1>_34)
ss = kron(singlet, singlet)
tt = (kron(tp, tm) + kron(tm, tp) - kron(t0, t0)) / sqrt(3)
B = hcat(ss, tt)

H_bond = spin_dot(2, 3, 4)
H_pairs = spin_dot(1, 2, 4) + spin_dot(3, 4, 4)
H_full = H_pairs + H_bond

Ha = real(B' * H_bond * B)
Hp = real(B' * H_pairs * B)
Hf = real(B' * H_full * B)

@printf("orthonormality error       %.3e\n", norm(B' * B - I))
@printf("bond closure error         %.3e\n", norm(H_bond * B - B * Ha))
@printf("full-chain closure error   %.3e\n", norm(H_full * B - B * Hf))

# Dense 16x16 ED
F4 = eigen(Hermitian(H_full))
E0_L4 = F4.values[1]
gs_L4 = real(F4.vectors[:, 1])
E0_ref = -0.75 - sqrt(3.0) / 2
@printf("[L4-E0] %.16f  ref=%.16f  err=%.3e\n", E0_L4, E0_ref, abs(E0_L4 - E0_ref))

# H_a and 6j recoupling unitary U = (1/2)[[-1, sqrt(3)], [sqrt(3), 1]]
U = 0.5 * [-1.0 sqrt(3.0); sqrt(3.0) 1.0]
Ha_rec = U * Diagonal([-0.75, 0.25]) * U'
@printf("[L4-Ha] [[%.7f, %.7f], [%.7f, %.7f]]\n", Ha[1,1], Ha[1,2], Ha[2,1], Ha[2,2])
@printf("[L4-Ha-eigs] [%.6f, %.6f]\n", sort(eigvals(Symmetric(Ha)))...)
@printf("[L4-Ha=U.diag.UT] err=%.3e\n", norm(Ha - Ha_rec))
@printf("[L4-pair-terms] diag(%.6f, %.6f)  offdiag=%.3e\n", Hp[1,1], Hp[2,2], abs(Hp[1,2]))

# Metric G = diag(1, 3) and H_theta = G^{-1/2} H G^{1/2}
G = Diagonal([1.0, 3.0])
Gmhalf = Diagonal([1.0, 1.0 / sqrt(3.0)])
Gphalf = Diagonal([1.0, sqrt(3.0)])

Ht_bond = Gmhalf * Ha * Gphalf
sym_bond = eigvals(Symmetric((Ht_bond + Ht_bond') / 2))
@printf("H_theta(bond) = [[%.6f, %.6f], [%.6f, %.6f]]\n", Ht_bond[1,1], Ht_bond[1,2], Ht_bond[2,1], Ht_bond[2,2])
@printf("[L4-Htheta-spectrum-bond] [%.6f, %.6f]\n", sort(real(eigvals(Ht_bond)))...)
@printf("[L4-unweighted-floor-bond] %.16f  ref=%.16f  upper=%.6f  err=%.3e\n",
        sym_bond[1], -(1 + sqrt(5.0)) / 4, (-1 + sqrt(5.0)) / 4, abs(sym_bond[1] + (1 + sqrt(5.0)) / 4))
@printf("weighted Rayleigh range(bond) [%.6f, %.6f]\n", extrema(eigvals(Symmetric(Ha)))...)

Ht_chain = Gmhalf * Hf * Gphalf
sym_chain = eigvals(Symmetric((Ht_chain + Ht_chain') / 2))
@printf("H_theta(chain) = [[%.6f, %.6f], [%.6f, %.6f]]\n", Ht_chain[1,1], Ht_chain[1,2], Ht_chain[2,1], Ht_chain[2,2])
@printf("[L4-Htheta-spectrum-chain] [%.7f, %.7f]\n", sort(real(eigvals(Ht_chain)))...)
@printf("[L4-unweighted-floor-chain] %.16f  ref=%.16f  err=%.3e\n",
        sym_chain[1], -(3 + sqrt(13.0)) / 4, abs(sym_chain[1] + (3 + sqrt(13.0)) / 4))

# Exact closed-form ground state |psi0> = cos(pi/12)|ss> - sin(pi/12)|tt;0>
psi0_exact = cos(pi / 12) * ss - sin(pi / 12) * tt
ov_L4 = abs(dot(psi0_exact, gs_L4))
@printf("[L4-|<psi0|GS>|] %.16f  err=%.3e\n", ov_L4, abs(1.0 - ov_L4))

# Two-step Hermitian Lanczos (ishermitian = true) in plain Euclidean vs G-weighted inner product (G2-6)
function lanczos_2step_ritz(A::AbstractMatrix{Float64}, v0::Vector{Float64}, M::AbstractMatrix{Float64})
    ip(u, w) = dot(u, M * w)
    nrm(u) = sqrt(ip(u, u))
    q1 = v0 / nrm(v0)
    w1 = A * q1
    α1 = ip(q1, w1)
    r1 = w1 - α1 * q1
    β1 = nrm(r1)
    if β1 < 1e-14
        return α1
    end
    q2 = r1 / β1
    α2 = ip(q2, A * q2)
    T2 = Symmetric([α1 β1; β1 α2])
    return eigvals(T2)[1]
end

I2 = Matrix{Float64}(I, 2, 2)
phis = range(0.0, pi; length = 20001)
for (label, A_op, e_exact) in [("bond", Ht_bond, -0.75), ("chain", Ht_chain, E0_ref)]
    r_ss_euc = lanczos_2step_ritz(A_op, [1.0, 0.0], I2)
    r_tt_euc = lanczos_2step_ritz(A_op, [0.0, 1.0], I2)
    r_min_euc = minimum(lanczos_2step_ritz(A_op, [cos(φ), sin(φ)], I2) for φ in phis)
    r_w_err = maximum(abs(lanczos_2step_ritz(A_op, [cos(φ), sin(φ)], Matrix(G)) - e_exact)
                      for φ in range(0.0, pi; length = 1001))
    @printf("[L4-lanczos-2step-%s] euc(|ss>)=%.6f  euc(|tt;0>)=%.6f  euc(min)=%.6f  weighted_max_err=%.2e\n",
            label, r_ss_euc, r_tt_euc, r_min_euc, r_w_err)
end

# ---------------------------------------------------------------- §2 Bond-2 MPS cut & truncation
sec("2. L=4 bond-2 Schmidt spectrum, storage conventions, truncation, and knapsack")

M_b2 = reshape(gs_L4, 4, 4)
sv_b2 = svdvals(M_b2)
s_sing_ref = cos(pi / 12)
s_trip_ref = sin(pi / 12) / sqrt(3.0)
s_trip_abs = sin(pi / 12)
disc_true = 3 * sv_b2[2]^2
disc_ref = sin(pi / 12)^2
disc_wrong = sv_b2[2]^2

@printf("[L4-bond2-schmidt] [%.7f, %.7f, %.7f, %.7f]  ref=[%.7f, %.7f x3]\n",
        sv_b2[1], sv_b2[2], sv_b2[3], sv_b2[4], s_sing_ref, s_trip_ref)
@printf("triplet degeneracy spread %.3e\n", maximum(sv_b2[2:4]) - minimum(sv_b2[2:4]))
@printf("[L4-sqrt(d)-absorbed-triplet] %.16f  ref=%.16f  err=%.3e\n",
        sqrt(3.0) * sv_b2[2], s_trip_abs, abs(sqrt(3.0) * sv_b2[2] - s_trip_abs))
@printf("[L4-discarded-maxdim1] %.16f  ref=%.16f  unweighted_wrong=%.7f\n",
        disc_true, disc_ref, disc_wrong)

# Explicit A^[2] non-zero entry count in U(1) basis:
# Left bond is site 1 (dim 2: up, dn); site 2 (dim 2: up, dn); right bond (bond 2) is (j=0:1, j=1:3) (dim 4).
# Basis on sites (1,2) in coupled basis: [singlet, tp, t0, tm] has exactly 6 non-zero CG amplitudes!
V12 = hcat(singlet, tp, t0, tm)
nnz_A2_u1 = count(x -> abs(x) > 1e-12, V12)
@printf("A^[2] U(1) non-zero CG entries = %d -> SU(2) reduced scalars = 2 (j=0, j=1)\n", nnz_A2_u1)

# 6-state knapsack counterexample defeating both sigma-order and d*sigma^2-order (§4, S1)
mults = [(0.6, 3), (0.6, 1), (0.5, 5), (0.5, 3)]
budget = 6
function greedy_knapsack(items, cap)
    w, used = 0.0, 0
    for (s, dd) in items
        if used + dd <= cap
            w += dd * s^2
            used += dd
        end
    end
    return w
end
w_sigma = greedy_knapsack(sort(mults; by = x -> x[1], rev = true), budget)
w_dsigma2 = greedy_knapsack(sort(mults; by = x -> x[2] * x[1]^2, rev = true), budget)
best = 0.0
for mask in 0:(2^length(mults) - 1)
    global best
    sel = [mults[k] for k in 1:length(mults) if (mask >> (k - 1)) & 1 == 1]
    sum(last, sel; init = 0) <= budget || continue
    best = max(best, sum(dd * s^2 for (s, dd) in sel; init = 0.0))
end
@printf("knapsack (budget=6 states): sigma-order %.4f, d*sigma^2-order %.4f, optimal %.4f\n",
        w_sigma, w_dsigma2, best)

# ---------------------------------------------------------------- §3 Locking & Neel weights
sec("3. 1-site locking from |ss> (SU(2) & U(1)) and Neel total-spin weights")

E_ss = real(ss' * H_full * ss)
@printf("[L4-<ss|H|ss>] %.16f  ref=-1.5\n", E_ss)

# Check 1-site tangent-space gradient at |ss> when bond 2 has chi = 1 (only j = 0, |l>_12 (x) |r>_34)
# For an SU(2)-invariant state with bond 2 restricted to j = 0, the ONLY invariant vectors on (1,2) and (3,4)
# are |singlet>_12 and |singlet>_34; any 1-site SU(2)-invariant variation is proportional to |ss> itself,
# so the projected tangent-space gradient vanishes identically.
# Even in U(1) (S^z = 0 on bond 2, chi = 1), psi = |l>_12 (x) |r>_34 with l, r in span{|ud>, |du>}:
# minimise <psi|H|psi> by alternating 2x2 eigensolves from 200 seeded random starts.
ud, du = kron(up, dn), kron(dn, up)
P_m0 = hcat(ud, du) # 4 x 2 isometry onto S^z = 0 subspace of two spins
H_full_real = real(H_full)

function u1_locked_min(n_starts::Int)
    rng = MersenneTwister(0)
    min_E = Inf
    for _ in 1:n_starts
        l = randn(rng, 2); l ./= norm(l)
        r = randn(rng, 2); r ./= norm(r)
        E_cur = Inf
        for _ in 1:30
            # Fix r, optimise l (2x2 Hermitian eigsolve)
            vr = P_m0 * r
            Pr = kron(P_m0, vr)
            Fl = eigen(Symmetric(Pr' * H_full_real * Pr))
            l = Fl.vectors[:, 1]
            # Fix l, optimise r
            vl = P_m0 * l
            Pl = kron(vl, P_m0)
            Fr = eigen(Symmetric(Pl' * H_full_real * Pl))
            r = Fr.vectors[:, 1]
            E_cur = Fr.values[1]
        end
        min_E = min(min_E, E_cur)
    end
    return min_E
end

E_u1_lock = u1_locked_min(200)
# Direct 1-site tangent-space gradient norm on the U(1) chi=1 manifold at |ss>
r0 = [1.0, -1.0] / sqrt(2)
v_s = P_m0 * r0
Pr0 = kron(P_m0, v_s)
Hl_ss = Pr0' * H_full_real * Pr0
grad_l = norm((Hl_ss - (r0' * Hl_ss * r0) * I) * r0)
@printf("[L4-U1-1site-locked-min] %.16f  ref=-1.5  err=%.3e\n", E_u1_lock, abs(E_u1_lock + 1.5))
@printf("1-site tangent gradient at |ss> (U(1) bond-2 chi=1) %.3e\n", grad_l)

# Neel state |udud> total-spin sector weights
neel = kron(up, dn, up, dn)
S2_4 = real(total_S2(4))
F_S2 = eigen(Symmetric(S2_4))
neel_w = Dict{Int,Float64}()
for Sval in (0, 1, 2)
    target = Sval * (Sval + 1.0)
    idx = findall(λ -> abs(λ - target) < 1e-8, F_S2.values)
    V_S = F_S2.vectors[:, idx]
    neel_w[Sval] = norm(V_S' * neel)^2
end
@printf("[L4-neel-weights] S=0: %.7f (1/3), S=1: %.7f (1/2), S=2: %.7f (1/6)  sum=%.12f\n",
        neel_w[0], neel_w[1], neel_w[2], neel_w[0] + neel_w[1] + neel_w[2])

# ---------------------------------------------------------------- §4 L=8 centre-bond Schmidt spectrum
sec("4. L=8 OBC Heisenberg ground state: centre-bond per-j Schmidt weights and ranking")

L8 = 8
H8 = real(sum(spin_dot(i, i + 1, L8) for i in 1:(L8 - 1)))
F8 = eigen(Symmetric(H8))
E0_L8 = F8.values[1]
gs_L8 = F8.vectors[:, 1]
@printf("[L8-E0] %.16f\n", E0_L8)

M8 = reshape(gs_L8, 16, 16)
sv8_all = svdvals(M8)
rank_L8 = count(s -> s > 1e-12, sv8_all)
@printf("[L8-centre-schmidt-rank] %d\n", rank_L8)

# Project reduced density matrix rho = M8 * M8' onto left-block S^2 eigenspaces (j = 0, 1, 2)
rho8 = M8 * M8'
S2_left = real(total_S2(4))
F_Sl = eigen(Symmetric(S2_left))
mult_list = Tuple{Int,Float64,Float64}[] # (j, sigma_per_state, multiplet_weight d_j sigma^2)
max_deg_spread = 0.0

for jval in (0, 1, 2)
    dj = 2 * jval + 1
    idx = findall(λ -> abs(λ - jval * (jval + 1.0)) < 1e-8, F_Sl.values)
    Vj = F_Sl.vectors[:, idx]
    evals = sort(max.(eigvals(Symmetric(Vj' * rho8 * Vj)), 0.0); rev = true)
    sigmas = sqrt.(evals)
    # Group into blocks of size dj
    m_j = length(sigmas) ÷ dj
    per_mult_sigma = Float64[]
    per_mult_w = Float64[]
    for k in 1:m_j
        grp = sigmas[((k - 1) * dj + 1):(k * dj)]
        global max_deg_spread = max(max_deg_spread, maximum(grp) - minimum(grp))
        s_bar = sum(grp) / dj
        push!(per_mult_sigma, s_bar)
        push!(per_mult_w, dj * s_bar^2)
        push!(mult_list, (jval, s_bar, dj * s_bar^2))
    end
    sig_str = join([@sprintf("%.7f", s) for s in per_mult_sigma], ", ")
    w_str = join([@sprintf("%.7g", w) for w in per_mult_w], ", ")
    @printf("[L8-centre-j=%d-sigma(per-state)] [%s]\n", jval, sig_str)
    @printf("[L8-centre-j=%d-weights d_j sigma^2] [%s]\n", jval, w_str)
end
@printf("L=8 multiplet degeneracy spread %.3e  total weight=%.12f\n",
        max_deg_spread, sum(x[3] for x in mult_list))

order_sigma = [x[1] for x in sort(mult_list; by = x -> x[2], rev = true)]
order_weight = [x[1] for x in sort(mult_list; by = x -> x[3], rev = true)]
@printf("[L8-ranking] by_sigma=%s  by_sqrt(d)*sigma=%s  identical=%s\n",
        string(order_sigma), string(order_weight), string(order_sigma == order_weight))

# Compression ratio chi_U1 / chi_SU2 at full rank and under discarded-weight cutoffs
# Compare whole-multiplet SU(2) cutoff (sum d_j sigma^2 <= thr) against U(1) per-state
# docut cutoff (individual states dropped once their per-state weight sigma^2 falls below
# the threshold; tied states in the same multiplet drop together under block-sparse docut).
sorted_w = sort(mult_list; by = x -> x[3])   # ascending multiplet weight d_j sigma^2
sorted_s = sort(mult_list; by = x -> x[2]^2) # ascending per-state weight sigma^2
for (lbl, thr) in [("full", 0.0), ("disc<=2e-8", 2e-8), ("disc<=1e-7", 1e-7), ("disc<=1e-6", 1e-6)]
    # SU(2): drop whole multiplets while cumulative multiplet weight <= thr
    dropped_su2 = 0.0
    kept_su2 = 0
    kept_u1_intact = 0
    for (jval, _, w) in sorted_w
        if dropped_su2 + w <= thr
            dropped_su2 += w
        else
            kept_su2 += 1
            kept_u1_intact += 2 * jval + 1
        end
    end
    # U(1) block-sparse docut model: find docut from per-state cumulative weights, then drop all states with sigma^2 <= docut
    all_p = sort(vcat([fill(s^2, 2 * jval + 1) for (jval, s, _) in mult_list]...))
    cum_p = 0.0
    docut = -1.0
    for p in all_p
        if cum_p + p <= thr
            cum_p += p
            docut = p
        else
            break
        end
    end
    kept_u1_docut = count(p -> p > docut * (1.0 + 1e-12), all_p)
    @printf("[L8-chi-ratio-%s] chi_U1(docut)=%d  chi_U1(intact)=%d  chi_SU2=%d  ratio(docut)=%.2f  ratio(intact)=%.2f\n",
            lbl, kept_u1_docut, kept_u1_intact, kept_su2,
            kept_u1_docut / kept_su2, kept_u1_intact / kept_su2)
end

# ---------------------------------------------------------------- §5 Full-rank cost table & Catalan counts
sec("5. Full-rank bond cost table (n = 1..4) and global ED Catalan ratio")

for n_half in 1:4
    # U(1) sector sizes at m = (n - 2k)/2 for k = 0..n
    chi_m = [binomial(n_half, k) for k in 0:n_half]
    # m_j for j = (n % 2)/2 .. n/2
    mj_pairs = Tuple{Float64,Int}[]
    for two_j in (n_half % 2):2:n_half
        k = (n_half - two_j) ÷ 2
        m_j = binomial(n_half, k) - (k > 0 ? binomial(n_half, k - 1) : 0)
        push!(mj_pairs, (two_j / 2, m_j))
    end
    sum_m3 = sum(m^3 for (_, m) in mj_pairs)
    sum_m = sum(m for (_, m) in mj_pairs)
    chi_min_m = binomial(n_half, n_half ÷ 2)
    sum_chim3 = sum(c^3 for c in chi_m)
    m_min_str = iseven(n_half) ? "0" : "1/2"
    mj_str = join([@sprintf("%g:%d", j, m) for (j, m) in mj_pairs], ", ")
    @printf("n=%d: m={%s} | sum m^3=%d | (sum m)^3=%d | chi_(%s)=%d | sum chi_m^3=%d\n",
            n_half, mj_str, sum_m3, sum_m^3, m_min_str, chi_min_m, sum_chim3)
end

# Catalan ratio dim(Sz=0)/dim(S=0) = n + 1 for L = 2n (global ED vector)
for n_cat in 1:4
    L_cat = 2 * n_cat
    dim_Sz0 = binomial(L_cat, n_cat)
    dim_S0 = binomial(L_cat, n_cat) ÷ (n_cat + 1)
    @printf("Catalan L=%d (n=%d): dim(Sz=0)=%d, dim(S=0)=%d, ratio=%d (n+1=%d)\n",
            L_cat, n_cat, dim_Sz0, dim_S0, dim_Sz0 ÷ dim_S0, n_cat + 1)
end

# L=4 operator counts End_T vs End_G
dim_EndT_L4 = sum(binomial(4, k)^2 for k in 0:4)
dim_EndG_L4 = 2^2 + 3^2 + 1^2
@printf("L=4 operator count: dim End_T = %d, dim End_G = %d, ratio = %d\n",
        dim_EndT_L4, dim_EndG_L4, dim_EndT_L4 ÷ dim_EndG_L4)

# ---------------------------------------------------------------- §6 Retained N=6 half-chain check
sec("6. Half-chain Schmidt spectrum of the N = 6 Heisenberg ground state (§7)")

n6 = 6
H6 = sum(spin_dot(i, i + 1, n6) for i in 1:(n6 - 1))
F6 = eigen(Hermitian(H6))
psi6 = F6.vectors[:, 1]
@printf("E0 = %.10f, gap to next level = %.3e\n", F6.values[1], F6.values[2] - F6.values[1])
S2_6 = total_S2(n6)
@printf("<S^2> of ground state = %.3e (total singlet)\n", real(psi6' * S2_6 * psi6))
sv6 = svdvals(reshape(psi6, 2^(n6 ÷ 2), 2^(n6 ÷ 2)))
sv6 = sv6[sv6 .> 1e-12]
println("Schmidt values (U(1) view, rounded): ", round.(sv6; digits = 6))
groups = Dict{Float64,Int}()
for s in round.(sv6; digits = 8)
    groups[s] = get(groups, s, 0) + 1
end
println("degeneracies (multiplet dimensions): ", sort(collect(values(groups)); rev = true))
