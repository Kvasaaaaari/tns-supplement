# sym/02-cg-and-recoupling.jl — executable checks for sym-02
# (Clebsch-Gordan recurrences, independent Rational{BigInt} Racah oracle, singlet closed form,
# isotypic decomposition, d_q-weighted trace identity, and 6j recoupling unitary U).
# Dense LinearAlgebra only; no tensor-network or symmetry library is needed.
#
# Run from the vault root:
#
#     julia --project=checks checks/sym/02-cg-and-recoupling.jl > checks/output/sym/02-cg-and-recoupling.txt 2>&1

include(joinpath(dirname(Base.active_project()), "common.jl"))
using LinearAlgebra
using Printf

banner("sym/02-cg-and-recoupling")

# ---------------------------------------------------------------- Spin irrep & ladder CG
function spin_irrep(j::Real)
    d = Int(round(2j + 1))
    ms = [j - k for k in 0:(d - 1)]
    Sz = Diagonal(Float64.(ms)) |> Matrix
    Sp = zeros(Float64, d, d)
    for k in 1:(d - 1)
        m = ms[k + 1]
        Sp[k, k + 1] = sqrt(j * (j + 1) - m * (m + 1))
    end
    Sm = copy(Sp')
    Sx = (Sp + Sm) / 2
    Sy = (Sp - Sm) / (2im)
    return (Sx, Sy, Sz, Sp, Sm, ms)
end

"""
Construct Clebsch-Gordan isometries iota_J : V_J -> V_{j1} (x) V_{j2} via:
(1) two-term kernel recurrence for S^+ on the M = J weight subspace (Condon-Shortley phase),
(2) three-term S^- lowering across M = J .. -J.
Returns Dict(two_J => Matrix{Float64}(d1*d2, two_J+1)) with basis ordering |m1>|m2>, m descending.
"""
function cg_ladder(j1::Real, j2::Real)
    two_j1 = Int(round(2j1))
    two_j2 = Int(round(2j2))
    d1, d2 = two_j1 + 1, two_j2 + 1
    _, _, _, Sp1, Sm1, ms1 = spin_irrep(j1)
    _, _, _, Sp2, Sm2, ms2 = spin_irrep(j2)
    I1 = Matrix{Float64}(I, d1, d1)
    I2 = Matrix{Float64}(I, d2, d2)
    Sm_tot = kron(Sm1, I2) + kron(I1, Sm2)

    iotas = Dict{Int,Matrix{Float64}}()
    for two_J in abs(two_j1 - two_j2):2:(two_j1 + two_j2)
        J = two_J / 2
        dJ = two_J + 1
        # Allowed m1 values in the M = J weight subspace: m2 = J - m1 in [-j2, j2]
        # m1 goes from m1_max down to m1_min in steps of 1.
        two_m1_max = min(two_j1, two_J + two_j2)
        two_m1_min = max(-two_j1, two_J - two_j2)
        two_m1s = collect(two_m1_max:-2:two_m1_min)

        # Two-term recurrence from S^+ |J, J> = 0:
        # sqrt(j1(j1+1) - m1(m1+1)) c(m1) + sqrt(j2(j2+1) - (m2-1)m2) c(m1+1) = 0
        # where m2 = J - m1. Start with c(m1_max) = 1.0 (Condon-Shortley: <j1, m1_max; j2, J-m1_max | J, J> > 0).
        coeffs = zeros(Float64, length(two_m1s))
        coeffs[1] = 1.0
        for idx in 1:(length(two_m1s) - 1)
            m1_hi = two_m1s[idx] / 2      # m1 + 1
            m1_lo = two_m1s[idx + 1] / 2  # m1
            m2_hi = J - m1_hi             # m2 - 1
            m2_lo = J - m1_lo             # m2
            a_up = sqrt(j1 * (j1 + 1) - m1_lo * m1_hi)
            b_up = sqrt(j2 * (j2 + 1) - m2_hi * m2_lo)
            coeffs[idx + 1] = -(b_up / a_up) * coeffs[idx]
        end
        coeffs ./= norm(coeffs)

        # Embed highest-weight state |J, J> into V_{j1} (x) V_{j2}
        v_top = zeros(Float64, d1 * d2)
        for (idx, two_m1) in enumerate(two_m1s)
            two_m2 = two_J - two_m1
            i1 = (two_j1 - two_m1) ÷ 2 + 1
            i2 = (two_j2 - two_m2) ÷ 2 + 1
            v_top[(i1 - 1) * d2 + i2] = coeffs[idx]
        end

        iota = zeros(Float64, d1 * d2, dJ)
        iota[:, 1] = v_top
        for col in 1:(dJ - 1)
            M = J - (col - 1)
            norm_fac = sqrt(J * (J + 1) - M * (M - 1))
            iota[:, col + 1] = (Sm_tot * iota[:, col]) / norm_fac
        end
        iotas[two_J] = iota
    end
    return iotas
end

# ---------------------------------------------------------------- Exact Rational{BigInt} Racah oracle
fact_big(n::Int) = factorial(BigInt(n))

"""
Independent exact Rational{BigInt} Racah formula oracle for Clebsch-Gordan coefficient
<j1 m1; j2 m2 | J M>. Returns (sign::Int, abs_squared::Rational{BigInt}) so that
CG = sign * sqrt(Float64(abs_squared)), with zero floating-point cancellation.
"""
function cg_racah_exact(j1::Real, j2::Real, m1::Real, m2::Real, J::Real, M::Real)
    two_j1 = Int(round(2j1)); two_j2 = Int(round(2j2)); two_J = Int(round(2J))
    two_m1 = Int(round(2m1)); two_m2 = Int(round(2m2)); two_M = Int(round(2M))
    if two_m1 + two_m2 != two_M || abs(two_m1) > two_j1 || abs(two_m2) > two_j2 || abs(two_M) > two_J
        return (0, zero(Rational{BigInt}))
    end
    if two_J < abs(two_j1 - two_j2) || two_J > two_j1 + two_j2 || isodd(two_j1 + two_j2 - two_J)
        return (0, zero(Rational{BigInt}))
    end

    a = (two_j1 + two_j2 - two_J) ÷ 2
    b = (two_j1 - two_j2 + two_J) ÷ 2
    c = (-two_j1 + two_j2 + two_J) ÷ 2
    s_tot = (two_j1 + two_j2 + two_J) ÷ 2 + 1

    p1 = (two_j1 + two_m1) ÷ 2; q1 = (two_j1 - two_m1) ÷ 2
    p2 = (two_j2 + two_m2) ÷ 2; q2 = (two_j2 - two_m2) ÷ 2
    p3 = (two_J + two_M) ÷ 2;   q3 = (two_J - two_M) ÷ 2

    pref_sq = Rational{BigInt}(two_J + 1) *
              (fact_big(a) * fact_big(b) * fact_big(c) // fact_big(s_tot)) *
              (fact_big(p1) * fact_big(q1) * fact_big(p2) * fact_big(q2) * fact_big(p3) * fact_big(q3))

    kmin = max(0, (two_j2 - two_J - two_m1) ÷ 2, (two_j1 - two_J + two_m2) ÷ 2)
    kmax = min(a, q1, p2)

    rsum = zero(Rational{BigInt})
    for k in kmin:kmax
        denom = (fact_big(k) * fact_big(a - k) * fact_big(q1 - k) * fact_big(p2 - k) *
                 fact_big((two_J - two_j2 + two_m1) ÷ 2 + k) *
                 fact_big((two_J - two_j1 - two_m2) ÷ 2 + k))
        term = (iseven(k) ? one(BigInt) : -one(BigInt)) // denom
        rsum += term
    end
    if rsum == 0
        return (0, zero(Rational{BigInt}))
    end
    sgn = rsum > 0 ? 1 : -1
    return (sgn, pref_sq * (rsum * rsum))
end

cg_racah_float(j1, j2, m1, m2, J, M) = begin
    sgn, sq = cg_racah_exact(j1, j2, m1, m2, J, M)
    sgn == 0 ? 0.0 : sgn * sqrt(Float64(sq))
end

"""Naive Float64 alternating Racah sum (to illustrate catastrophic cancellation at large j)."""
function cg_racah_naive_f64(j1::Real, j2::Real, m1::Real, m2::Real, J::Real, M::Real)
    two_j1 = Int(round(2j1)); two_j2 = Int(round(2j2)); two_J = Int(round(2J))
    two_m1 = Int(round(2m1)); two_m2 = Int(round(2m2)); two_M = Int(round(2M))
    a = (two_j1 + two_j2 - two_J) ÷ 2
    b = (two_j1 - two_j2 + two_J) ÷ 2
    c = (-two_j1 + two_j2 + two_J) ÷ 2
    s_tot = (two_j1 + two_j2 + two_J) ÷ 2 + 1
    p1 = (two_j1 + two_m1) ÷ 2; q1 = (two_j1 - two_m1) ÷ 2
    p2 = (two_j2 + two_m2) ÷ 2; q2 = (two_j2 - two_m2) ÷ 2
    p3 = (two_J + two_M) ÷ 2;   q3 = (two_J - two_M) ÷ 2
    lfac(n) = sum(log(float(i)) for i in 2:n; init = 0.0)
    log_pref = 0.5 * (log(float(two_J + 1)) + lfac(a) + lfac(b) + lfac(c) - lfac(s_tot) +
                      lfac(p1) + lfac(q1) + lfac(p2) + lfac(q2) + lfac(p3) + lfac(q3))
    kmin = max(0, (two_j2 - two_J - two_m1) ÷ 2, (two_j1 - two_J + two_m2) ÷ 2)
    kmax = min(a, q1, p2)
    s = 0.0
    for k in kmin:kmax
        log_d = (lfac(k) + lfac(a - k) + lfac(q1 - k) + lfac(p2 - k) +
                 lfac((two_J - two_j2 + two_m1) ÷ 2 + k) +
                 lfac((two_J - two_j1 - two_m2) ÷ 2 + k))
        s += (iseven(k) ? 1.0 : -1.0) * exp(log_pref - log_d)
    end
    return s
end

# ---------------------------------------------------------------- §1 CG checks
sec("1. Ladder recurrence vs exact Rational{BigInt} Racah oracle, unitarity, and intertwining")

test_pairs = [(0.5, 0.5), (1.0, 0.5), (1.0, 1.0), (1.5, 1.0), (2.0, 1.5), (2.5, 2.0), (3.0, 3.0)]
global_oracle_err = 0.0
global_unit_err = 0.0
global_intertwine_err = 0.0

for (j1, j2) in test_pairs
    iotas = cg_ladder(j1, j2)
    d1, d2 = Int(round(2j1 + 1)), Int(round(2j2 + 1))
    Sx1, Sy1, Sz1, _, _, ms1 = spin_irrep(j1)
    Sx2, Sy2, Sz2, _, _, ms2 = spin_irrep(j2)
    I1, I2 = Matrix{ComplexF64}(I, d1, d1), Matrix{ComplexF64}(I, d2, d2)
    ΔS = (kron(Sx1, I2) + kron(I1, Sx2),
          kron(Sy1, I2) + kron(I1, Sy2),
          kron(Sz1, I2) + kron(I1, Sz2))

    Js_sorted = sort(collect(keys(iotas)))
    Phi = hcat([iotas[two_J] for two_J in Js_sorted]...)
    u_err = max(norm(Phi' * Phi - I), norm(Phi * Phi' - I))

    o_err = 0.0
    i_err = 0.0
    for two_J in Js_sorted
        J = two_J / 2
        iota = iotas[two_J]
        SxJ, SyJ, SzJ, _, _, msJ = spin_irrep(J)
        SJ = (SxJ, SyJ, SzJ)
        for a in 1:3
            i_err = max(i_err, norm(ΔS[a] * iota - iota * SJ[a]))
        end
        for (col, M) in enumerate(msJ)
            for (i1, m1) in enumerate(ms1), (i2, m2) in enumerate(ms2)
                c_lad = iota[(i1 - 1) * d2 + i2, col]
                c_rac = cg_racah_float(j1, j2, m1, m2, J, M)
                o_err = max(o_err, abs(c_lad - c_rac))
            end
        end
    end
    global global_oracle_err = max(global_oracle_err, o_err)
    global global_unit_err = max(global_unit_err, u_err)
    global global_intertwine_err = max(global_intertwine_err, i_err)
    row(@sprintf("(j1=%.1f, j2=%.1f) dim=%2d", j1, j2, d1 * d2),
        @sprintf("oracle=%.2e  unit=%.2e  intertwine=%.2e", o_err, u_err, i_err))
end
row("max across all 7 tensor products",
    @sprintf("oracle=%.3e  unit=%.3e  intertwine=%.3e",
             global_oracle_err, global_unit_err, global_intertwine_err))

# Floating-point Racah cancellation, plain Float64 ladder instability, MGS-reorthogonalised ladder,
# and Schulten-Gordon inward three-term recurrence at large j
function cg_ladder_M0_plain(j::Int, J::Int)
    # Exact sparse equivalent of cg_ladder() lowering from M = J down to M = 0 for j1 = j2 = j,
    # acting strictly within each weight subspace W_M (avoids forming a (2j+1)^2 dense matrix).
    # Highest weight |J, J>: m1 from j down to J - j.
    m1s = collect(j:-1:(J - j))
    v = zeros(Float64, length(m1s))
    v[1] = 1.0
    for idx in 1:(length(m1s) - 1)
        m1_hi = float(m1s[idx])
        m1_lo = float(m1s[idx + 1])
        m2_hi = float(J - m1s[idx])
        m2_lo = float(J - m1s[idx + 1])
        a_up = sqrt(j * (j + 1) - m1_lo * m1_hi)
        b_up = sqrt(j * (j + 1) - m2_hi * m2_lo)
        v[idx + 1] = -(b_up / a_up) * v[idx]
    end
    v ./= norm(v)
    cur_m1s = m1s
    for M in J:-1:1
        next_m1s = collect(min(j, (M - 1) + j):-1:max(-j, (M - 1) - j))
        w = zeros(Float64, length(next_m1s))
        pos = Dict(m1 => idx for (idx, m1) in enumerate(cur_m1s))
        for (idx, m1) in enumerate(next_m1s)
            m2 = (M - 1) - m1
            acc = 0.0
            if haskey(pos, m1 + 1)
                acc += sqrt(float(j * (j + 1) - m1 * (m1 + 1))) * v[pos[m1 + 1]]
            end
            if haskey(pos, m1)
                acc += sqrt(float(j * (j + 1) - m2 * (m2 + 1))) * v[pos[m1]]
            end
            w[idx] = acc / sqrt(float(J * (J + 1) - M * (M - 1)))
        end
        v = w
        cur_m1s = next_m1s
    end
    return (cur_m1s, v)
end

function cg_ladder_M0_reorth(j::Int, J_target::Int)
    # Same ladder lowering, sweeping M = 2j down to 0 across all J' >= J_target simultaneously
    # and applying two-pass modified Gram-Schmidt against J' > J on each weight subspace W_M.
    J_max = 2 * j
    vecs = Dict{Int,Vector{Float64}}()
    for M in J_max:-1:0
        m1s_M = collect(min(j, M + j):-1:max(-j, M - j))
        # Lower existing J' > M from W_{M+1} to W_M
        if M < J_max
            m1s_prev = collect(min(j, (M + 1) + j):-1:max(-j, (M + 1) - j))
            pos = Dict(m1 => idx for (idx, m1) in enumerate(m1s_prev))
            for Jp in J_max:-1:(M + 1)
                Jp >= J_target || continue
                v_prev = vecs[Jp]
                w = zeros(Float64, length(m1s_M))
                norm_fac = sqrt(float(Jp * (Jp + 1) - (M + 1) * M))
                for (idx, m1) in enumerate(m1s_M)
                    m2 = M - m1
                    acc = 0.0
                    if haskey(pos, m1 + 1)
                        acc += sqrt(float(j * (j + 1) - m1 * (m1 + 1))) * v_prev[pos[m1 + 1]]
                    end
                    if haskey(pos, m1)
                        acc += sqrt(float(j * (j + 1) - m2 * (m2 + 1))) * v_prev[pos[m1]]
                    end
                    w[idx] = acc / norm_fac
                end
                # Two-pass MGS against all higher J'' > Jp in W_M
                for _ in 1:2
                    for Jpp in J_max:-1:(Jp + 1)
                        q = vecs[Jpp]
                        w .-= dot(q, w) .* q
                    end
                end
                w ./= norm(w)
                vecs[Jp] = w
            end
        end
        # Seed new highest weight |M, M> if M >= J_target
        if M >= J_target
            v = zeros(Float64, length(m1s_M))
            v[1] = 1.0
            for idx in 1:(length(m1s_M) - 1)
                m1_hi = float(m1s_M[idx]); m1_lo = float(m1s_M[idx + 1])
                m2_hi = float(M - m1s_M[idx]); m2_lo = float(M - m1s_M[idx + 1])
                v[idx + 1] = -(sqrt(j * (j + 1) - m2_hi * m2_lo) / sqrt(j * (j + 1) - m1_lo * m1_hi)) * v[idx]
            end
            for _ in 1:2
                for Jpp in J_max:-1:(M + 1)
                    q = vecs[Jpp]
                    v .-= dot(q, v) .* q
                end
            end
            v ./= norm(v)
            if v[1] < 0
                v .= -v
            end
            vecs[M] = v
        end
    end
    return (collect(j:-1:(-j)), vecs[J_target])
end

function cg_sg_inward_M0(j::Int, J::Int)
    # Three-term recurrence for f(m) = <j, m; j, -m | J, 0> (m = -j .. j):
    #   c(m+1) f(m+1) + d(m) f(m) + c(m) f(m-1) = 0,
    # where c(m) = (j - m + 1)*(j + m) for j1 = j2 = j,
    # and   d(m) = 2 j(j+1) - 2 m^2 - J(J+1)  (from J^2 = J1^2 + J2^2 + 2 J1z J2z + J1+ J2- + J1- J2+).
    # Integrate inward from boundary m = j down to m = 0 (classically allowed interior),
    # mirror via f(-m) = (-1)^(2j - J) f(m) for full M = 0 column (m = j .. -j),
    # and normalise sum_m f(m)^2 = 1 with Condon-Shortley phase f(j) > 0.
    c_coeff(m) = float((j - m + 1) * (j + m))
    d_coeff(m) = float(2 * j * (j + 1) - 2 * m^2 - J * (J + 1))
    f_nonneg = zeros(Float64, j + 1) # index k = m + 1 for m = 0..j
    f_nonneg[j + 1] = 1.0            # m = j
    for m in j:-1:1
        # c(m+1) f(m+1) + d(m) f(m) + c(m) f(m-1) = 0  =>  f(m-1) = -(d(m) f(m) + c(m+1) f(m+1)) / c(m)
        f_hi = (m < j) ? c_coeff(m + 1) * f_nonneg[m + 2] : 0.0
        f_nonneg[m] = -(d_coeff(m) * f_nonneg[m + 1] + f_hi) / c_coeff(m)
    end
    # Mirror to full column m = j, j-1, ..., 0, ..., -j
    sgn_mirror = iseven(2 * j - J) ? 1.0 : -1.0
    m1s = collect(j:-1:(-j))
    col = Vector{Float64}(undef, 2 * j + 1)
    for (idx, m) in enumerate(m1s)
        col[idx] = m >= 0 ? f_nonneg[m + 1] : sgn_mirror * f_nonneg[-m + 1]
    end
    col ./= norm(col)
    # Condon-Shortley phase at m = j: <j, j; j, -j | J, 0> > 0
    if col[1] < 0
        col .= -col
    end
    return (m1s, col)
end

# Instability table for plain Float64 ladder on M = 0 column vs exact Rational{BigInt}
for (jj, JJ) in [(3, 2), (10, 6), (20, 12), (30, 18), (50, 30)]
    m1s, v_plain = cg_ladder_M0_plain(jj, JJ)
    v_exact = [cg_racah_float(jj, jj, m1, -m1, JJ, 0) for m1 in m1s]
    err_plain = maximum(abs.(v_plain .- v_exact))
    row(@sprintf("plain ladder M=0 (j=%2d, J=%2d)", jj, JJ),
        @sprintf("max_err=%.2e  ||col||=%.4f", err_plain, norm(v_plain)))
end

j_big, J_big = 50, 30
m1s_50, v_plain_50 = cg_ladder_M0_plain(j_big, J_big)
_, v_reorth_50 = cg_ladder_M0_reorth(j_big, J_big)
_, v_sg_50 = cg_sg_inward_M0(j_big, J_big)
v_exact_50 = [cg_racah_float(j_big, j_big, m1, -m1, J_big, 0) for m1 in m1s_50]
idx_m0 = findfirst(==(0), m1s_50)
sgn_ex, sq_ex = cg_racah_exact(j_big, j_big, 0, 0, J_big, 0)
c_exact = sgn_ex * sqrt(Float64(sq_ex))
c_naive = cg_racah_naive_f64(j_big, j_big, 0, 0, J_big, 0)
c_sg = v_sg_50[idx_m0]
c_plain = v_plain_50[idx_m0]
c_reorth = v_reorth_50[idx_m0]
row("j=50, J=30, M=0, m1=m2=0: exact Rational{BigInt}", @sprintf("%.12e", c_exact))
row("j=50, J=30, M=0, m1=m2=0: plain Float64 ladder", @sprintf("%.6e (err %.2e)", c_plain, abs(c_plain - c_exact)))
row("j=50, J=30, M=0, m1=m2=0: reorth Float64 ladder", @sprintf("m0_err=%.3e  col_max_err=%.3e", abs(c_reorth - c_exact), maximum(abs.(v_reorth_50 .- v_exact_50))))
row("j=50, J=30, M=0: Schulten-Gordon inward", @sprintf("m0_err=%.3e  col_max_err=%.3e", abs(c_sg - c_exact), maximum(abs.(v_sg_50 .- v_exact_50))))
row("j=50, J=30, M=0, m1=m2=0: naive Float64 Racah err", @sprintf("%.3e (catastrophic cancellation)", abs(c_naive - c_exact)))

# Odd-j full-column Schulten-Gordon checks (catches diagonal sign flip (-1)^(j-m))
for (jj, JJ) in [(3, 2), (51, 30)]
    m1s_o, v_sg_o = cg_sg_inward_M0(jj, JJ)
    v_ex_o = [cg_racah_float(jj, jj, m1, -m1, JJ, 0) for m1 in m1s_o]
    idx0_o = findfirst(==(0), m1s_o)
    row(@sprintf("odd-j SG full col (j=%2d, J=%2d)", jj, JJ),
        @sprintf("m0_err=%.3e  col_max_err=%.3e  f(0)=%+.6e", abs(v_sg_o[idx0_o] - v_ex_o[idx0_o]), maximum(abs.(v_sg_o .- v_ex_o)), v_sg_o[idx0_o]))
end

# ---------------------------------------------------------------- §2 Closed forms & multiplicity counting
sec("2. Closed forms: 1/2 (x) 1/2 = Lambda^2 (+) Sym^2, singlet formula, and mult(V_J)")

iotas_half = cg_ladder(0.5, 0.5)
# Swap operator P on C^2 (x) C^2
P_swap = zeros(Float64, 4, 4)
for a in 0:1, b in 0:1
    P_swap[2a + b + 1, 2b + a + 1] = 1.0
end
sing_err = norm(P_swap * iotas_half[0] + iotas_half[0])  # eigenvalue -1 -> Lambda^2
trip_err = norm(P_swap * iotas_half[2] - iotas_half[2])  # eigenvalue +1 -> Sym^2
row("V_{1/2}(x)V_{1/2}: ||P iota_0 + iota_0||, ||P iota_1 - iota_1||",
    @sprintf("%.3e, %.3e", sing_err, trip_err))

max_singlet_err = 0.0
for two_j in 0:10
    j = two_j / 2
    iotas_jj = cg_ladder(j, j)
    iota0 = iotas_jj[0][:, 1]
    d = two_j + 1
    ms = [j - k for k in 0:(d - 1)]
    for (i1, m) in enumerate(ms)
        i2 = d + 1 - i1 # -m
        c_lad = iota0[(i1 - 1) * d + i2]
        c_closed = ((-1)^Int(round(j - m))) / sqrt(2j + 1)
        c_rac = cg_racah_float(j, j, m, -m, 0.0, 0.0)
        global max_singlet_err = max(max_singlet_err, abs(c_lad - c_closed), abs(c_rac - c_closed))
    end
end
row("singlet (-1)^(j-m)/sqrt(2j+1) max err (j=0..5)", @sprintf("%.3e", max_singlet_err))

# Multiplicity counting mult(V_J) = d(J) - d(J+1) on (1/2)^{(x)L}
for L in (2, 4, 6, 8)
    d_M(two_M) = begin
        # Number of states with 2 M = L - 2k => k = (L - two_M)/2
        if abs(two_M) > L || isodd(L - two_M)
            return 0
        end
        return binomial(L, (L - two_M) ÷ 2)
    end
    mults = [(two_J / 2, d_M(two_J) - d_M(two_J + 2)) for two_J in (L % 2):2:L]
    dim_check = sum(Int(round(2J + 1)) * m for (J, m) in mults)
    endG = sum(m^2 for (_, m) in mults)
    endT = sum(d_M(two_M)^2 for two_M in (-L):2:L)
    m_str = join([@sprintf("%g:%d", J, m) for (J, m) in mults], ", ")
    row(@sprintf("L=%d: {J:m_J} = {%s}", L, m_str),
        @sprintf("dim=%d  End_G=%d  End_T=%d", dim_check, endG, endT))
end

# ---------------------------------------------------------------- §3 Isotypic trace & 6j unitary U
sec("3. Isotypic d_q-weighted trace identity and 6j recoupling unitary U on L=4 singlet")

const σx = ComplexF64[0 1; 1 0]
const σy = ComplexF64[0 -im; im 0]
const σz = ComplexF64[1 0; 0 -1]
function site_op4(o, i)
    m = ones(ComplexF64, 1, 1)
    for k in 1:4
        m = kron(m, k == i ? o : Matrix{ComplexF64}(I, 2, 2))
    end
    return m
end
spin_dot4(i, j) = sum(site_op4(σ / 2, i) * site_op4(σ / 2, j) for σ in (σx, σy, σz))

# Build full 16x16 CG isotypic isometries W_q : M_q (x) V_q -> V_{1/2}^{(x)4} via pair tree (12)(34)
iota_hh = cg_ladder(0.5, 0.5)
iota_00 = cg_ladder(0.0, 0.0)[0]
iota_01 = cg_ladder(0.0, 1.0)[2]
iota_10 = cg_ladder(1.0, 0.0)[2]
iotas_11 = cg_ladder(1.0, 1.0)
iota_11 = iotas_11[0]

W0_ch = [kron(iota_hh[0], iota_hh[0]) * iota_00,
         kron(iota_hh[2], iota_hh[2]) * iotas_11[0]]            # m_0 = 2, d_0 = 1
W1_ch = [kron(iota_hh[0], iota_hh[2]) * iota_01,
         kron(iota_hh[2], iota_hh[0]) * iota_10,
         kron(iota_hh[2], iota_hh[2]) * iotas_11[2]]            # m_1 = 3, d_1 = 3
W2_ch = [kron(iota_hh[2], iota_hh[2]) * iotas_11[4]]            # m_2 = 1, d_2 = 5
W_isotypic = [(0, 1, W0_ch), (1, 3, W1_ch), (2, 5, W2_ch)]
W_all = hcat([hcat(chs...) for (_, _, chs) in W_isotypic]...)

# Build two nontrivial non-Hermitian SU(2)-invariant operators S, T directly from 16D spin operators
# Note: K = [S12, S23] is anti-Hermitian (K^dag = -K), so real multiples make both S and T genuinely non-Hermitian
S12, S23, S34 = spin_dot4(1, 2), spin_dot4(2, 3), spin_dot4(3, 4)
S13, S14 = spin_dot4(1, 3), spin_dot4(1, 4)
K123 = S12 * S23 - S23 * S12
S_full = 1.3 * S12 - 0.7 * S23 + 0.5 * S34 + 0.4 * S14 + 0.6 * K123
T_full = -0.4 * S12 + 1.1 * S23 + 0.9 * S13 - 0.8 * (S12 * S34) + 0.3 * Matrix{ComplexF64}(I, 16, 16) + 0.5 * K123

ΔS4 = [sum(site_op4(σ / 2, i) for i in 1:4) for σ in (σx, σy, σz)]
inv_err_ST = maximum(max(norm(S_full * dSa - dSa * S_full), norm(T_full * dSa - dSa * T_full)) for dSa in ΔS4)

# Extract reduced blocks S_q, T_q from the 16D operators via CG isometries and verify Schur's lemma
S_blocks = Matrix{ComplexF64}[]
T_blocks = Matrix{ComplexF64}[]
schur_err = 0.0
for (idx_q, (_, d_q, chs)) in enumerate(W_isotypic)
    m_q = length(chs)
    Wq = hcat(chs...)
    Sq = zeros(ComplexF64, m_q, m_q)
    Tq = zeros(ComplexF64, m_q, m_q)
    for α in 1:m_q, β in 1:m_q
        Sq[α, β] = tr(chs[α]' * S_full * chs[β]) / d_q
        Tq[α, β] = tr(chs[α]' * T_full * chs[β]) / d_q
    end
    push!(S_blocks, Sq)
    push!(T_blocks, Tq)
    Idq = Matrix{ComplexF64}(I, d_q, d_q)
    global schur_err = max(schur_err,
                           norm(Wq' * S_full * Wq - kron(Sq, Idq)),
                           norm(Wq' * T_full * Wq - kron(Tq, Idq)))
    # Also check cross-sector blocks vanish
    for (idx_p, (_, _, chs_p)) in enumerate(W_isotypic)
        idx_p == idx_q && continue
        Wp = hcat(chs_p...)
        global schur_err = max(schur_err, norm(Wp' * S_full * Wq), norm(Wp' * T_full * Wq))
    end
end

herm_S = norm(S_full - S_full')
herm_T = norm(T_full - T_full')
tr_full = real(tr(S_full' * T_full))
tr_no_adj = real(tr(S_full * T_full))
tr_weighted = real(sum(d_q * tr(S_blocks[i]' * T_blocks[i]) for (i, (_, d_q, _)) in enumerate(W_isotypic)))
tr_unweighted = real(sum(tr(S_blocks[i]' * T_blocks[i]) for i in 1:length(W_isotypic)))
row("16D spin operators: ||W^dag W - I||, inv_err, Schur err",
    @sprintf("%.2e, %.2e, %.2e", norm(W_all' * W_all - I), inv_err_ST, schur_err))
row("16D non-Hermiticity: ||S - S^dag||, ||T - T^dag||",
    @sprintf("%.6f, %.6f", herm_S, herm_T))
row("Tr(S^dag T) full vs sum d_q Tr(S_q^dag T_q)",
    @sprintf("%.10f vs %.10f (err %.2e)", tr_full, tr_weighted, abs(tr_full - tr_weighted)))
row("unweighted sum Tr(S_q^dag T_q) vs omitted-adjoint Tr(S T)",
    @sprintf("%.10f (diff %.6f), Tr(S T)=%.10f", tr_unweighted, abs(tr_full - tr_unweighted), tr_no_adj))

# Build L=4 total-singlet bases directly from cg_ladder (planar left-to-right order, no leg crossings):
# 1. Pair tree (12)(34): ((1,2) -> j12, (3,4) -> j34) -> J=0
ss_1234 = kron(iota_hh[0], iota_hh[0]) * iota_00[:, 1]
tt_1234 = kron(iota_hh[2], iota_hh[2]) * iota_11[:, 1]
B_1234 = hcat(ss_1234, tt_1234)

# 2. Left-associative 3-spin tree ((1,2) -> j12, 3) -> J123 = 1/2, then with 4 -> J=0
I2_mat = Matrix{Float64}(I, 2, 2)
iota_0h = cg_ladder(0.0, 0.5)[1]  # 0 (x) 1/2 -> 1/2
iota_1h = cg_ladder(1.0, 0.5)[1]  # 1 (x) 1/2 -> 1/2
iota_h0 = cg_ladder(0.5, 0.0)[1]  # 1/2 (x) 0 -> 1/2
iota_h1 = cg_ladder(0.5, 1.0)[1]  # 1/2 (x) 1 -> 1/2

# 3-spin isometries into V_{1/2}^{(x)3} for J123 = 1/2 (8 x 2 matrices)
V_L0 = kron(iota_hh[0], I2_mat) * iota_0h
V_L1 = kron(iota_hh[2], I2_mat) * iota_1h
V_R0 = kron(I2_mat, iota_hh[0]) * iota_h0
V_R1 = kron(I2_mat, iota_hh[2]) * iota_h1

# 3-spin 6j F-matrix F^{1/2, 1/2, 1/2}_{1/2} on M = +1/2 slice (column 1)
F_6j = hcat(V_L0[:, 1], V_L1[:, 1])' * hcat(V_R0[:, 1], V_R1[:, 1])

# Couple J123 = 1/2 with spin 4 to J_tot = 0 via iota_hh[0]
wL0 = kron(V_L0, I2_mat) * iota_hh[0][:, 1]
wL1 = kron(V_L1, I2_mat) * iota_hh[0][:, 1]
wR0 = kron(V_R0, I2_mat) * iota_hh[0][:, 1]
wR1 = kron(V_R1, I2_mat) * iota_hh[0][:, 1]
B_L = hcat(wL0, wL1) # (((12)3)4)
B_R = hcat(wR0, wR1) # ((1(23))4), where S_2 . S_3 = diag(-3/4, 1/4)

U_rec = B_1234' * B_R
U_ref = 0.5 * [-1.0 sqrt(3.0); sqrt(3.0) 1.0]

# Compute H_a = B_1234' (S_2 . S_3) B_1234 explicitly
Ha = real(B_1234' * S23 * B_1234)
Ha_from_U = U_rec * Diagonal([-0.75, 0.25]) * U_rec'

row("||B_(12)(34)^T B_(((12)3)4) - I||", @sprintf("%.3e", norm(B_1234' * B_L - I)))
row("6j F-matrix F^{1/2,1/2,1/2}_{1/2}", @sprintf("[[%.6f, %.6f], [%.6f, %.6f]]", F_6j[1,1], F_6j[1,2], F_6j[2,1], F_6j[2,2]))
row("6j unitary U = B_(12)(34)^T B_((1(23))4)", @sprintf("[[%.6f, %.6f], [%.6f, %.6f]]", U_rec[1,1], U_rec[1,2], U_rec[2,1], U_rec[2,2]))
row("||U - (1/2)[[-1, sqrt3], [sqrt3, 1]]||", @sprintf("%.3e", norm(U_rec - U_ref)))
row("||U^T U - I||, ||U - U^T||", @sprintf("%.3e, %.3e", norm(U_rec' * U_rec - I), norm(U_rec - U_rec')))
row("||H_a - U diag(-3/4, 1/4) U^T||", @sprintf("%.3e", norm(Ha - Ha_from_U)))

# Independent exact Racah 6j-symbol check for Eq. (14) on both all-1/2 and nontrivial spin-1 (1,1,1; 1)
function tri_sq(a2::Int, b2::Int, c2::Int)::Rational{BigInt}
    # Squared triangle coefficient Delta(a,b,c)^2 for doubled spins a2=2a, b2=2b, c2=2c
    s1 = (a2 + b2 - c2) ÷ 2
    s2 = (a2 - b2 + c2) ÷ 2
    s3 = (-a2 + b2 + c2) ÷ 2
    s4 = (a2 + b2 + c2) ÷ 2 + 1
    (s1 < 0 || s2 < 0 || s3 < 0) && return Rational{BigInt}(0)
    return (factorial(big(s1)) * factorial(big(s2)) * factorial(big(s3))) // factorial(big(s4))
end

function wigner_6j_racah(j1::Real, j2::Real, j3::Real, j4::Real, j5::Real, j6::Real)::Float64
    a1, a2, a3 = round(Int, 2 * j1), round(Int, 2 * j2), round(Int, 2 * j3)
    a4, a5, a6 = round(Int, 2 * j4), round(Int, 2 * j5), round(Int, 2 * j6)
    d2 = tri_sq(a1, a2, a3) * tri_sq(a1, a5, a6) * tri_sq(a4, a2, a6) * tri_sq(a4, a5, a3)
    d2 == 0 && return 0.0
    t_min = max((a1 + a2 + a3) ÷ 2, (a1 + a5 + a6) ÷ 2, (a4 + a2 + a6) ÷ 2, (a4 + a5 + a3) ÷ 2)
    t_max = min((a1 + a2 + a4 + a5) ÷ 2, (a2 + a3 + a5 + a6) ÷ 2, (a3 + a1 + a6 + a4) ÷ 2)
    total = Rational{BigInt}(0)
    for t in t_min:t_max
        num = (iseven(t) ? big(1) : big(-1)) * factorial(big(t + 1))
        den = factorial(big(t - (a1 + a2 + a3) ÷ 2)) *
              factorial(big(t - (a1 + a5 + a6) ÷ 2)) *
              factorial(big(t - (a4 + a2 + a6) ÷ 2)) *
              factorial(big(t - (a4 + a5 + a3) ÷ 2)) *
              factorial(big((a1 + a2 + a4 + a5) ÷ 2 - t)) *
              factorial(big((a2 + a3 + a5 + a6) ÷ 2 - t)) *
              factorial(big((a3 + a1 + a6 + a4) ÷ 2 - t))
        total += num // den
    end
    return Float64(total) * sqrt(Float64(d2))
end

function F_matrix_from_racah(j1::Real, j2::Real, j3::Real, J::Real, j12s, j23s)
    F = zeros(Float64, length(j12s), length(j23s))
    ph = iseven(round(Int, j1 + j2 + j3 + J)) ? 1.0 : -1.0
    for (r, j12) in enumerate(j12s), (c, j23) in enumerate(j23s)
        F[r, c] = ph * sqrt((2 * j12 + 1) * (2 * j23 + 1)) * wigner_6j_racah(j1, j2, j12, j3, J, j23)
    end
    return F
end

F_half_racah = F_matrix_from_racah(0.5, 0.5, 0.5, 0.5, [0.0, 1.0], [0.0, 1.0])
row("||F^{1/2,1/2,1/2}_{1/2} tree - Racah 6j Eq.(14)||", @sprintf("%.3e", norm(F_6j - F_half_racah)))

# Nontrivial 3x3 spin-1 recoupling matrix F^{1,1,1}_1 (j12, j23 in {0, 1, 2})
I3_mat = Matrix{Float64}(I, 3, 3)
cg_11 = cg_ladder(1.0, 1.0)
VL_1 = [kron(cg_11[2 * j12], I3_mat) * cg_ladder(float(j12), 1.0)[2] for j12 in (0, 1, 2)]
VR_1 = [kron(I3_mat, cg_11[2 * j23]) * cg_ladder(1.0, float(j23))[2] for j23 in (0, 1, 2)]
F_111_tree = hcat([v[:, 1] for v in VL_1]...)' * hcat([v[:, 1] for v in VR_1]...)
F_111_racah = F_matrix_from_racah(1.0, 1.0, 1.0, 1.0, [0.0, 1.0, 2.0], [0.0, 1.0, 2.0])
row("||F^{1,1,1}_1 tree - Racah 6j Eq.(14)|| (3x3)", @sprintf("%.3e (||F^T F - I||=%.3e)",
    norm(F_111_tree - F_111_racah), norm(F_111_tree' * F_111_tree - I)))
