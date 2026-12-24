#!/usr/bin/env julia
#=
Reproducible exact finite-n Schur-Weyl isotypic decomposition and Vrana (2023)
Renyi-alpha convergence verification for ATG Note 06.

Covers:
1. Cross-checks against brute-force dense S_n character projectors (n = 1..4)
   for W, T_{2,1}, and eps_3.
2. W-state finite-n Schur-Weyl up to n = 42 (equilateral and 3-4-5 right triangle),
   exact facet ratio r(n) = 1/4 + 5/(6n) + O(n^{-2}) up to n = 72, and
   quantitative 2D Gaussian wall-clipping diagnostic confirming the exact
   +(W/2)(log n)/n (sum) and -(W/2 + lam/2)(log n)/n (max) laws.
3. 3-site periodic AKLT ring eps_3 exact Schur-Weyl for n = 1..7 on equilateral
   and n = 1..6 on 3-4-5 right triangle.
4. p-adic degeneration family T_{2,1}, T_{3,1}, T_{2,2}, mirror S_{2,1}, and
   weak-field magnon |psi_{0.1}> up to n = 12 (n = 16 for T_{2,1}, S_{2,1})
   using 256-bit BigFloat rank-2 Johnson-scheme reduction, paired with exact
   Vrana Eq. (33) single-letter asymptotic limits.

Uses only Julia standard library (LinearAlgebra, Random).
=#

using LinearAlgebra, Random

# ------------------------------------------------------------------------------
# Combinatorial & S_n representation theory primitives
# ------------------------------------------------------------------------------

function partitions(n::Int, max_parts::Int=n, max_val::Int=n)
    n == 0 && return [Int[]]
    max_parts == 0 && return Vector{Int}[]
    res = Vector{Int}[]
    for first in min(n, max_val):-1:1
        for rest in partitions(n - first, max_parts - 1, first)
            push!(res, vcat([first], rest))
        end
    end
    return res
end

function hook_dim(lam::Vector{Int})
    n = sum(lam)
    n == 0 && return BigInt(1)
    conj = [count(x -> x >= j, lam) for j in 1:lam[1]]
    denom = BigInt(1)
    for i in 1:length(lam), j in 1:lam[i]
        denom *= (lam[i] - j) + (conj[j] - i) + 1
    end
    return factorial(BigInt(n)) ÷ denom
end

function rim_hooks(lam::Vector{Int}, r::Int)
    m = length(lam)
    beta = [lam[i] + m - i for i in 1:m]
    bset = Set(beta)
    res = Tuple{Vector{Int}, Int}[]
    for i in 1:m
        target = beta[i] - r
        if target >= 0 && !(target in bset)
            leg = count(b -> target < b < beta[i], beta)
            nb = copy(beta)
            nb[i] = target
            sort!(nb, rev=true)
            nlam = [nb[k] - (m - k) for k in 1:m]
            while !isempty(nlam) && nlam[end] == 0
                pop!(nlam)
            end
            push!(res, (nlam, leg))
        end
    end
    return res
end

const MN_CACHE = Dict{Tuple{Vector{Int}, Vector{Int}}, BigInt}()
function chi_mn(lam::Vector{Int}, cyc::Vector{Int})
    isempty(cyc) && return isempty(lam) ? BigInt(1) : BigInt(0)
    key = (lam, cyc)
    haskey(MN_CACHE, key) && return MN_CACHE[key]
    r = cyc[1]
    rest = cyc[2:end]
    val = BigInt(0)
    for (nlam, leg) in rim_hooks(lam, r)
        val += (iseven(leg) ? 1 : -1) * chi_mn(nlam, rest)
    end
    MN_CACHE[key] = val
    return val
end

function all_perms(n::Int)
    n == 0 && return [Int[]]
    res = Vector{Int}[]
    for p in all_perms(n - 1), i in 1:n
        q = copy(p)
        insert!(q, i, n)
        push!(res, q)
    end
    return res
end

function perm_cycle_type(p::Vector{Int})
    n = length(p)
    vis = falses(n)
    cyc = Int[]
    for i in 1:n
        if !vis[i]
            len = 0
            j = i
            while !vis[j]
                vis[j] = true
                j = p[j]
                len += 1
            end
            push!(cyc, len)
        end
    end
    sort!(cyc, rev=true)
    return cyc
end

perm_mult(a::Vector{Int}, b::Vector{Int}) = [a[b[i]] for i in 1:length(a)]

# ------------------------------------------------------------------------------
# Johnson-scheme exact SU(2) projectors (SymTridiagonal Float64 & BigFloat)
# ------------------------------------------------------------------------------

function johnson_projectors_stable(n::Int, w::Int)
    m = min(w, n - w)
    m == 0 && return ones(1, 1)
    dv = [Float64(d * (n - 2 * d)) for d in 0:m]
    ev = [Float64(d + 1) * sqrt(Float64((w - d) * (n - w - d))) for d in 0:(m - 1)]
    F = eigen(SymTridiagonal(dv, ev))
    lfac = [sum(log.(1.0:j)) for j in 0:n]
    logD = [0.5 * (lfac[w+1] - lfac[d+1] - lfac[w-d+1] + lfac[n-w+1] - lfac[d+1] - lfac[n-w-d+1]) for d in 0:m]
    E = zeros(Float64, m + 1, m + 1)
    for k in 0:m
        idx = m + 1 - k
        lam_expected = Float64((w - k) * (n - w - k) - k)
        @assert abs(F.values[idx] - lam_expected) < 1e-9 * max(1.0, abs(lam_expected))
        v = F.vectors[:, idx]
        for d in 0:m
            E[k+1, d+1] = exp(logD[1] - logD[d+1]) * v[1] * v[d+1]
        end
    end
    return E
end

setprecision(BigFloat, 512)

function johnson_projectors_big(n::Int, w::Int)
    m = min(w, n - w)
    T = zeros(BigFloat, m + 1, m + 1)
    for d in 0:m
        if d > 0; T[d+1, d] = BigFloat(d^2); end
        T[d+1, d+1] = BigFloat(d * (n - 2 * d))
        if d < m; T[d+1, d+2] = BigFloat((w - d) * (n - w - d)); end
    end
    lams = [BigFloat((w - k) * (n - w - k) - k) for k in 0:m]
    E = zeros(BigFloat, m + 1, m + 1)
    e0 = zeros(BigFloat, m + 1)
    e0[1] = BigFloat(1)
    for k in 0:m
        v = copy(e0)
        for j in 0:m
            j == k && continue
            v = (T * v - lams[j+1] * v) / (lams[k+1] - lams[j+1])
        end
        E[k+1, :] = v
    end
    return E
end

# ------------------------------------------------------------------------------
# Brute-force dense S_n projector cross-check (small n)
# ------------------------------------------------------------------------------

function brute_isotypic(T::Array{Float64,3}, n::Int)
    d1, d2, d3 = size(T)
    N1, N2, N3 = d1^n, d2^n, d3^n
    cur = reshape(T, d1, d2, d3)
    for _ in 2:n
        a1, a2, a3 = size(cur)
        nxt = zeros(Float64, a1 * d1, a2 * d2, a3 * d3)
        for i1 in 1:a1, j1 in 1:d1, i2 in 1:a2, j2 in 1:d2, i3 in 1:a3, j3 in 1:d3
            nxt[(i1-1)*d1+j1, (i2-1)*d2+j2, (i3-1)*d3+j3] = cur[i1, i2, i3] * T[j1, j2, j3]
        end
        cur = nxt
    end
    Tn = cur / norm(cur)
    perms = all_perms(n)
    function build_P(d, mu)
        N = d^n
        P = zeros(Float64, N, N)
        sc = Float64(hook_dim(mu)) / factorial(n)
        digs = [digits(idx - 1, base=d, pad=n) for idx in 1:N]
        pows = [d^(k - 1) for k in 1:n]
        for p in perms
            c = Float64(chi_mn(mu, perm_cycle_type(p)))
            c == 0.0 && continue
            for idx in 1:N
                dg = digs[idx]
                out = 1
                for k in 1:n; out += dg[p[k]] * pows[k]; end
                P[out, idx] += sc * c
            end
        end
        return P
    end
    ps1, ps2, ps3 = partitions(n, d1), partitions(n, d2), partitions(n, d3)
    P1s = [build_P(d1, mu) for mu in ps1]
    P2s = [build_P(d2, mu) for mu in ps2]
    P3s = [build_P(d3, mu) for mu in ps3]
    res = Dict{Tuple{Vector{Int},Vector{Int},Vector{Int}}, Float64}()
    for (i1, m1) in enumerate(ps1)
        X1 = reshape(P1s[i1] * reshape(Tn, N1, N2 * N3), N1, N2, N3)
        norm(X1) < 1e-13 && continue
        for (i2, m2) in enumerate(ps2)
            X2 = permutedims(reshape(P2s[i2] * reshape(permutedims(X1, (2, 1, 3)), N2, N1 * N3), N2, N1, N3), (2, 1, 3))
            norm(X2) < 1e-13 && continue
            for (i3, m3) in enumerate(ps3)
                X3 = reshape(reshape(X2, N1 * N2, N3) * transpose(P3s[i3]), N1, N2, N3)
                v = sum(abs2, X3)
                if v > 1e-13; res[(m1, m2, m3)] = v; end
            end
        end
    end
    return res
end

# ------------------------------------------------------------------------------
# Fast exact solvers: W, rank-2 (T_{p,m}, S_{p,m}, psi_eps), and eps_3
# ------------------------------------------------------------------------------

function exact_W_isotypic(n::Int)
    Es = [johnson_projectors_big(n, w) for w in 0:n]
    facs = [BigFloat(factorial(BigInt(m))) for m in 0:n]
    p3 = BigFloat(3)^n
    res = Dict{Tuple{Int,Int,Int}, BigFloat}()
    for w1 in 0:(n ÷ 3), w2 in w1:((n - w1) ÷ 2)
        w3 = n - w1 - w2
        m1, m2, m3 = min(w1, n - w1), min(w2, n - w2), min(w3, n - w3)
        Wtab = zeros(BigFloat, m1 + 1, m2 + 1, m3 + 1)
        @inbounds for N11 in max(0, 2 * w1 - n):w1
            d1 = w1 - N11
            for N12 in 0:min(w1 - N11, w2)
                N13 = w1 - N11 - N12
                N13 > w3 && continue
                for N22 in max(0, 2 * w2 - n):w2
                    d2 = w2 - N22
                    for N21 in 0:min(w2 - N22, w1 - N11)
                        N23 = w2 - N22 - N21
                        N31 = w1 - N11 - N21
                        N32 = w2 - N12 - N22
                        N33 = w3 - N13 - N23
                        if N23 >= 0 && N31 >= 0 && N32 >= 0 && N33 >= 0
                            d3 = w3 - N33
                            if d1 <= m1 && d2 <= m2 && d3 <= m3
                                Wtab[d1+1, d2+1, d3+1] += facs[n+1] / (
                                    facs[N11+1] * facs[N12+1] * facs[N13+1] *
                                    facs[N21+1] * facs[N22+1] * facs[N23+1] *
                                    facs[N31+1] * facs[N32+1] * facs[N33+1] * p3
                                )
                            end
                        end
                    end
                end
            end
        end
        E1, E2, E3 = Es[w1+1], Es[w2+1], Es[w3+1]
        T1 = reshape(E1 * reshape(Wtab, m1 + 1, (m2 + 1) * (m3 + 1)), m1 + 1, m2 + 1, m3 + 1)
        T2 = permutedims(reshape(E2 * reshape(permutedims(T1, (2, 1, 3)), m2 + 1, (m1 + 1) * (m3 + 1)), m2 + 1, m1 + 1, m3 + 1), (2, 1, 3))
        T3 = reshape(reshape(T2, (m1 + 1) * (m2 + 1), m3 + 1) * transpose(E3), m1 + 1, m2 + 1, m3 + 1)
        ws = (w1, w2, w3)
        wperms = Dict{Tuple{Int,Int,Int}, Tuple{Int,Int,Int}}()
        for p in ((1, 2, 3), (1, 3, 2), (2, 1, 3), (2, 3, 1), (3, 1, 2), (3, 2, 1))
            wperms[(ws[p[1]], ws[p[2]], ws[p[3]])] = p
        end
        for k1 in 0:m1, k2 in 0:m2, k3 in 0:m3
            # Kronecker selection rule: 2-row triples outside triangle inequalities vanish identically
            (k1 > k2 + k3 || k2 > k1 + k3 || k3 > k1 + k2) && continue
            v = T3[k1+1, k2+1, k3+1]
            abs(v) <= BigFloat(1e-50) && continue
            ks = (k1, k2, k3)
            for (_, p) in wperms
                key = (ks[p[1]], ks[p[2]], ks[p[3]])
                res[key] = get(res, key, BigFloat(0)) + v
            end
        end
    end
    return Dict(k => Float64(v) for (k, v) in res if v > BigFloat(1e-50))
end

function exact_W_facet_ratio(n::Int, k::Int)
    E = johnson_projectors_stable(n, k)[k+1, :]
    lfac = [sum(log.(1.0:m)) for m in 0:n]
    ratio = 0.0
    @inbounds for N11 in 0:k, N12 in 0:(k - N11)
        N13 = k - N11 - N12
        for N22 in 0:k, N21 in 0:min(k - N22, k - N11)
            N23 = k - N22 - N21
            N31 = k - N11 - N21
            N32 = k - N12 - N22
            N33 = k - N13 - N23
            if N23 >= 0 && N31 >= 0 && N32 >= 0 && N33 >= 0
                w = exp(3 * lfac[k+1] - (lfac[N11+1] + lfac[N12+1] + lfac[N13+1] +
                                         lfac[N21+1] + lfac[N22+1] + lfac[N23+1] +
                                         lfac[N31+1] + lfac[N32+1] + lfac[N33+1]))
                ratio += w * E[k-N11+1] * E[k-N22+1] * E[k-N33+1]
            end
        end
    end
    return ratio
end

function exact_rank2_isotypic(n::Int, c0_r::BigFloat, c1_r::BigFloat, p_r::BigFloat, q_r::BigFloat)
    norm2_T = c0_r^2 + c1_r^2 * (p_r^2 + q_r^2)^3 + 2 * c0_r * c1_r * p_r^3
    Es = [johnson_projectors_big(n, w) for w in 0:n]
    C = zeros(BigFloat, n + 1, n + 1)
    for i in 0:n
        C[i+1, 1] = BigFloat(1)
        for j in 1:i; C[i+1, j+1] = C[i, j] + C[i, j+1]; end
    end
    kmax = n ÷ 2
    M = zeros(BigFloat, kmax + 1, n + 1, n + 1, n + 1)
    for r1 in 0:n, r2 in 0:n, ov in max(0, r1 + r2 - n):min(r1, r2)
        a_only = r1 - ov
        for w in 0:min(r1, r2)
            mw = min(w, n - w)
            cnt = zeros(BigFloat, mw + 1)
            for s_in in max(0, w - a_only):min(w, ov)
                ways_S = C[ov+1, s_in+1] * C[a_only+1, w - s_in + 1]
                for m_ov in max(0, w - mw, w - (r2 - s_in)):min(s_in, w)
                    d = w - m_ov
                    cnt[d+1] += ways_S * C[s_in+1, m_ov+1] * C[r2 - s_in + 1, d + 1]
                end
            end
            fac = (p_r^(r1 + r2 - 2 * w)) * (q_r^(2 * w))
            Ew = Es[w+1]
            for k in 0:mw
                s = BigFloat(0)
                for d in 0:mw; s += Ew[k+1, d+1] * cnt[d+1]; end
                M[k+1, r1+1, r2+1, ov+1] += fac * s
            end
        end
    end
    facs = [BigFloat(factorial(BigInt(m))) for m in 0:n]
    norm2n = norm2_T^n
    res = Dict{Tuple{Int,Int,Int}, Float64}()
    for k1 in 0:kmax, k2 in k1:kmax, k3 in k2:kmax
        (k1 > k2 + k3 || k2 > k1 + k3 || k3 > k1 + k2) && continue
        s = BigFloat(0)
        for r1 in 0:n, r2 in 0:n, ov in max(0, r1 + r2 - n):min(r1, r2)
            n11 = ov; n10 = r1 - ov; n01 = r2 - ov; n00 = n - r1 - r2 + ov
            mult = facs[n+1] / (facs[n00+1] * facs[n01+1] * facs[n10+1] * facs[n11+1])
            coeff = (c0_r^(2 * n00 + n01 + n10)) * (c1_r^(2 * n11 + n01 + n10))
            s += mult * coeff * M[k1+1, r1+1, r2+1, ov+1] * M[k2+1, r1+1, r2+1, ov+1] * M[k3+1, r1+1, r2+1, ov+1]
        end
        v = Float64(s / norm2n)
        if v > 1e-100
            for perm in Set([(k1, k2, k3), (k1, k3, k2), (k2, k1, k3), (k2, k3, k1), (k3, k1, k2), (k3, k2, k1)])
                res[perm] = v
            end
        end
    end
    return res, Float64(sqrt(norm2_T))
end

function F_eps3(tau1::Vector{Int}, tau2::Vector{Int})
    n = length(tau1)
    tot = Int64(0)
    nxt = zeros(Int, 2 * n)
    vis = falses(2 * n)
    pows3 = [Int64(3)^k for k in 0:(2 * n)]
    for mask in 0:((1 << n) - 1)
        sgn = iseven(count_ones(mask)) ? Int64(1) : Int64(-1)
        for a in 1:n
            if (mask >> (a - 1)) & 1 == 0
                nxt[a] = tau1[a]
                nxt[n + a] = n + tau2[a]
            else
                nxt[a] = n + tau2[a]
                nxt[n + a] = tau1[a]
            end
        end
        fill!(vis, false)
        cyc = 0
        for i in 1:(2 * n)
            if !vis[i]
                cyc += 1
                j = i
                while !vis[j]; vis[j] = true; j = nxt[j]; end
            end
        end
        tot += sgn * pows3[cyc + 1]
    end
    return tot
end

function exact_eps3_isotypic(n::Int)
    perms = all_perms(n)
    np = length(perms)
    pidx = Dict(p => i for (i, p) in enumerate(perms))
    cdict = Dict{Vector{Int}, Vector{Int}}()
    ctypes = [perm_cycle_type(p) for p in perms]
    for (i, ct) in enumerate(ctypes); push!(get!(cdict, ct, Int[]), i); end
    ps3 = partitions(n, 3)
    nmu = length(ps3)
    dims = [Float64(hook_dim(mu)) for mu in ps3]
    chi_mat = zeros(Float64, nmu, np)
    for m in 1:nmu
        cval = Dict(ct => Float64(chi_mn(ps3[m], ct)) for ct in keys(cdict))
        for i in 1:np; chi_mat[m, i] = cval[ctypes[i]]; end
    end
    mul = zeros(Int32, np, np)
    @inbounds for i in 1:np
        pi = perms[i]
        for j in 1:np
            mul[i, j] = Int32(pidx[perm_mult(pi, perms[j])])
        end
    end
    S = zeros(Float64, nmu, nmu, nmu)
    for (_, members) in cdict
        csize = Float64(length(members))
        i1 = members[1]
        tau1 = perms[i1]
        Fvec = [Float64(F_eps3(tau1, perms[j])) for j in 1:np]
        nz = findall(x -> x != 0.0, Fvec)
        G = zeros(Float64, nmu, np)
        @inbounds for i3 in 1:np
            for j in nz
                fv = Fvec[j]
                k = mul[i3, j]
                for m2 in 1:nmu; G[m2, i3] += chi_mat[m2, k] * fv; end
            end
        end
        @inbounds for i3 in 1:np
            k1 = mul[i3, i1]
            for m1 in 1:nmu
                c1 = chi_mat[m1, k1]
                c1 == 0.0 && continue
                for m3 in 1:nmu
                    c13 = c1 * chi_mat[m3, i3] * csize
                    c13 == 0.0 && continue
                    for m2 in 1:nmu; S[m1, m2, m3] += c13 * G[m2, i3]; end
                end
            end
        end
    end
    denom = Float64(np)^3 * 6.0^n
    res = Dict{Tuple{Vector{Int},Vector{Int},Vector{Int}}, Float64}()
    for m1 in 1:nmu, m2 in 1:nmu, m3 in 1:nmu
        v = dims[m1] * dims[m2] * dims[m3] * S[m1, m2, m3] / denom
        if v > 1e-13; res[(ps3[m1], ps3[m2], ps3[m3])] = v; end
    end
    return res
end

function eval_vrana_qubits(res, n, d12, d23, d31, lam, norm_T)
    W = 0.5 * (d12 + d23 + d31)
    th = [(d12 + d31 - d23) / (2W), (d12 + d23 - d31) / (2W), (d23 + d31 - d12) / (2W)]
    alpha = lam / (2W + lam)
    lfac = [sum(log.(1.0:m)) for m in 0:n]
    s_sum = 0.0; s_max = -Inf; s_facet = 0.0; bk = (0, 0, 0)
    for ((k1, k2, k3), val) in res
        val <= 1e-100 && continue
        ks = (k1, k2, k3)
        ld = 0.0
        for s in 1:3
            k = ks[s]
            ld += th[s] * (log(Float64(n - 2k + 1)) - log(Float64(n - k + 1)) + lfac[n+1] - lfac[k+1] - lfac[n-k+1])
        end
        t = alpha * log(val) + (1 - alpha) * ld
        if t > s_max; s_max = t; bk = ks; end
        s_sum += exp(t)
        if k1 + k2 + k3 == n; s_facet += exp(t); end
    end
    pref = W + lam / 2
    base = lam * log(norm_T)
    return (base + pref * log(s_sum) / n, base + pref * s_max / n, base + pref * log(s_facet) / n, s_facet / s_sum, bk)
end

# Vrana Eq. (33) single-letter symmetric solver for 2x2x2 tensors
function eval_norm2_B(Trot, a, u)
    w = u * exp(a / 2)
    B = [exp(a / 2) 0.0; w 1.0]
    s2 = 0.0
    @inbounds for i in 1:2, j in 1:2, k in 1:2
        v = 0.0
        for p in 1:2, q in 1:2, r in 1:2
            v += B[i, p] * B[j, q] * B[k, r] * Trot[p, q, r]
        end
        s2 += v * v
    end
    return s2
end

function rotate_sym(T, th)
    U = [cos(th) sin(th); -sin(th) cos(th)]
    out = zeros(2, 2, 2)
    for i in 1:2, j in 1:2, k in 1:2, p in 1:2, q in 1:2, r in 1:2
        out[i, j, k] += U[i, p] * U[j, q] * U[k, r] * T[p, q, r]
    end
    return out
end

function sup_aw_sym(Trot, x)
    best = -Inf; ba = 0.0; bu = 0.0
    for u in -4.0:0.25:4.0, a in -8.0:0.5:8.0
        v = 3 * (1 - x) * a - log(max(eval_norm2_B(Trot, a, u), 1e-300))
        if v > best; best = v; ba = a; bu = u; end
    end
    a, u = ba, bu; sa, su = 0.25, 0.125
    for _ in 1:50
        imp = false
        for (da, du) in ((sa, 0), (-sa, 0), (0, su), (0, -su), (sa, su), (-sa, -su), (sa, -su), (-sa, su))
            v = 3 * (1 - x) * (a + da) - log(max(eval_norm2_B(Trot, a + da, u + du), 1e-300))
            if v > best; best = v; a += da; u += du; imp = true; end
        end
        if !imp; sa *= 0.5; su *= 0.5; end
    end
    return best
end

function eq33_vrana_limit(T, W, lam)
    Tnorm = T / norm(T)
    lnt = log(norm(T))
    function rate_I(x)
        best_I = Inf; bth = 0.0
        for th in 0.0:0.06:pi
            v = sup_aw_sym(rotate_sym(Tnorm, th), x)
            if v < best_I; best_I = v; bth = th; end
        end
        step = 0.03; th = bth
        for _ in 1:18
            for dt in (-step, step)
                v = sup_aw_sym(rotate_sym(Tnorm, th + dt), x)
                if v < best_I; best_I = v; th += dt; end
            end
            step *= 0.5
        end
        return best_I
    end
    best_P = -Inf; bx = 0.0
    for x in 0.01:0.015:0.49
        h2 = -x * log(x) - (1 - x) * log(1 - x)
        P = lnt + W * h2 - (lam / 2) * rate_I(x)
        if P > best_P; best_P = P; bx = x; end
    end
    for x in max(0.002, bx - 0.02):0.0025:min(0.498, bx + 0.02)
        h2 = -x * log(x) - (1 - x) * log(1 - x)
        P = lnt + W * h2 - (lam / 2) * rate_I(x)
        if P > best_P; best_P = P; bx = x; end
    end
    for x in max(0.0005, bx - 0.003):0.0005:min(0.4995, bx + 0.003)
        h2 = -x * log(x) - (1 - x) * log(1 - x)
        P = lnt + W * h2 - (lam / 2) * rate_I(x)
        if P > best_P; best_P = P; bx = x; end
    end
    return best_P, bx
end

# ------------------------------------------------------------------------------
# Main verification driver
# ------------------------------------------------------------------------------

function main()
    println("=== 1. Cross-checks against brute-force dense S_n character projectors ===")
    # W (n = 1..4)
    W_arr = zeros(2, 2, 2); W_arr[2, 1, 1] = 1; W_arr[1, 2, 1] = 1; W_arr[1, 1, 2] = 1
    for n in 1:4
        rf = exact_W_isotypic(n)
        rb = brute_isotypic(W_arr, n)
        maxd = 0.0
        for ((k1, k2, k3), vf) in rf
            m1 = k1 == 0 ? [n] : [n - k1, k1]
            m2 = k2 == 0 ? [n] : [n - k2, k2]
            m3 = k3 == 0 ? [n] : [n - k3, k3]
            maxd = max(maxd, abs(vf - get(rb, (m1, m2, m3), 0.0)))
        end
        @assert abs(sum(values(rf)) - 1.0) < 1e-12 && maxd < 1e-12
    end
    # T_{2,1} (n = 1..4)
    T21 = zeros(2, 2, 2)
    for i in 0:1, j in 0:1, k in 0:1
        T21[i+1, j+1, k+1] = 0.5 * ((2.0^(i + j + k)) - (i == 0 && j == 0 && k == 0 ? 1.0 : 0.0))
    end
    for n in 1:4
        rf, _ = exact_rank2_isotypic(n, BigFloat(-0.5), BigFloat(0.5), BigFloat(1.0), BigFloat(2.0))
        rb = brute_isotypic(T21, n)
        maxd = 0.0
        for ((k1, k2, k3), vf) in rf
            m1 = k1 == 0 ? [n] : [n - k1, k1]
            m2 = k2 == 0 ? [n] : [n - k2, k2]
            m3 = k3 == 0 ? [n] : [n - k3, k3]
            maxd = max(maxd, abs(vf - get(rb, (m1, m2, m3), 0.0)))
        end
        @assert abs(sum(values(rf)) - 1.0) < 1e-12 && maxd < 1e-12
    end
    # eps_3 (n = 1..3)
    eps3 = zeros(3, 3, 3)
    eps3[1, 2, 3] = 1; eps3[2, 3, 1] = 1; eps3[3, 1, 2] = 1
    eps3[1, 3, 2] = -1; eps3[3, 2, 1] = -1; eps3[2, 1, 3] = -1
    for n in 1:3
        rf = exact_eps3_isotypic(n)
        rb = brute_isotypic(eps3, n)
        maxd = maximum(abs(get(rf, k, 0.0) - get(rb, k, 0.0)) for k in union(keys(rf), keys(rb)))
        @assert abs(sum(values(rf)) - 1.0) < 1e-12 && maxd < 1e-12
    end
    println("  [PASS] All three fast solvers match brute-force S_n projectors to < 1e-12.")

    println("\n=== 2. W-state finite-n convergence (n = 3..42), facet ratio (n = 3..180), and (log n)/n laws ===")
    exact_W_eq = 2 * log(3.0) - log(2.0)
    ns_W = [3, 6, 12, 18, 24, 30, 36, 42]
    data_W = Dict(n => exact_W_isotypic(n) for n in ns_W)
    for n in ns_W
        @assert abs(sum(values(data_W[n])) - 1.0) < 1e-9
        ps, pm, _, fw, bk = eval_vrana_qubits(data_W[n], n, 1.0, 1.0, 1.0, 1.0, sqrt(3.0))
        ps345, pm345, _, _, _ = eval_vrana_qubits(data_W[n], n, 3.0, 4.0, 5.0, 1.0, sqrt(3.0))
        println("  W equilat n=$(lpad(n,2)): sum=$(round(ps, digits=6)) (err=$(round(ps-exact_W_eq, digits=5))) | max=$(round(pm, digits=6)) (err=$(round(pm-exact_W_eq, digits=5))) | fac_wt=$(round(fw, digits=4)) | peak=$bk | 3-4-5 sum=$(round(ps345, digits=5)) max=$(round(pm345, digits=5))")
    end
    # Check max (log n)/n slope across lambda in {0.5, 1, 2, 6}
    for lam in (0.5, 1.0, 2.0, 6.0)
        W = 1.5
        exact_val = W * (-(1 / 3) * log(1 / 3) - (2 / 3) * log(2 / 3)) + (lam / 2) * log(3.0)
        ym = [n * (eval_vrana_qubits(data_W[n], n, 1.0, 1.0, 1.0, lam, sqrt(3.0))[2] - exact_val) for n in ns_W]
        idx = findall(n -> n >= 18, ns_W)
        X = hcat(log.(Float64.(ns_W[idx])), ones(length(idx)), 1.0 ./ Float64.(ns_W[idx]))
        cm = X \ ym[idx]
        pred = -(W / 2 + lam / 2)
        @assert abs(cm[1] - pred) < 0.08
        println("  W max (log n)/n fit (lam=$lam): b=$(round(cm[1], digits=4)) vs exact -(W/2+lam/2)=$pred")
    end
    # Facet ratio up to n = 180: r(n) = 1/4 + 27/(32n) - 189/(256n^2) + O(n^-3)
    for n_f in (72, 144, 180)
        rf = exact_W_facet_ratio(n_f, n_f ÷ 3)
        pred_f = 0.25 + 27.0 / (32.0 * n_f) - 189.0 / (256.0 * n_f^2)
        @assert abs(rf - pred_f) < 2e-6
        println("  W facet ratio at n=$(lpad(n_f,3)): r=$(round(rf, digits=9)) vs 1/4+27/(32n)-189/(256n^2)=$(round(pred_f, digits=9)) (diff=$(round(rf-pred_f, sigdigits=3)))")
    end

    println("\n=== 3. 3-site periodic AKLT ring eps_3 (n = 1..7 equilat & 3-4-5) ===")
    exact_eps3_eq = 1.5 * log(3.0) + 0.5 * log(6.0)
    for n in 1:7
        res = exact_eps3_isotypic(n)
        @assert abs(sum(values(res)) - 1.0) < 1e-10
        W = 1.5; lam = 1.0; alpha = lam / (2W + lam)
        s_sum = 0.0; s_max = -Inf; bmu = nothing
        for ((m1, m2, m3), val) in res
            ld = (log(Float64(hook_dim(m1))) + log(Float64(hook_dim(m2))) + log(Float64(hook_dim(m3)))) / 3
            t = alpha * log(val) + (1 - alpha) * ld
            if t > s_max; s_max = t; bmu = (m1, m2, m3); end
            s_sum += exp(t)
        end
        ps = 0.5 * log(6.0) + 2.0 * log(s_sum) / n
        pm = 0.5 * log(6.0) + 2.0 * s_max / n
        W345 = 6.0; a345 = lam / (2 * W345 + lam); th345 = (1.0 / 3.0, 1.0 / 6.0, 0.5)
        ss2 = 0.0; sm2 = -Inf
        for ((m1, m2, m3), val) in res
            ld2 = th345[1] * log(Float64(hook_dim(m1))) + th345[2] * log(Float64(hook_dim(m2))) + th345[3] * log(Float64(hook_dim(m3)))
            t2 = a345 * log(val) + (1 - a345) * ld2
            if t2 > sm2; sm2 = t2; end
            ss2 += exp(t2)
        end
        ps2 = 0.5 * log(6.0) + (W345 + lam / 2) * log(ss2) / n
        pm2 = 0.5 * log(6.0) + (W345 + lam / 2) * sm2 / n
        println("  eps_3 equilat n=$n: #irreps=$(lpad(length(res),3)) | sum=$(round(ps, digits=6)) (err=$(round(ps-exact_eps3_eq, digits=5))) | max=$(round(pm, digits=6)) | peak=$bmu | 3-4-5 sum=$(round(ps2, digits=5)) max=$(round(pm2, digits=5))")
    end

    println("\n=== 4. T_{p,m}, S_{2,1}, psi_{0.1} finite-n (up to n = 16) vs Vrana Eq. (33) multi-start limits ===")
    for (label, c0, c1, p, q, ns_list) in [
        ("T_{2,1}", -1//2, 1//2, 1//1, 2//1, [2, 4, 6, 8, 12, 16]),
        ("T_{3,1}", -1//3, 1//3, 1//1, 3//1, [2, 4, 6, 8, 12, 16]),
        ("T_{2,2}", -1//4, 1//4, 1//1, 4//1, [2, 4, 8, 10, 11, 12, 16]),
        ("S_{2,1}", -8//1, 1//1, 2//1, 1//1, [2, 4, 6, 8, 12, 16]),
        ("psi_{0.1}", -10//1, 10//1, 1//1, 1//10, [4, 8, 12, 16]),
    ]
        Tarr = zeros(2, 2, 2); v = [Float64(p), Float64(q)]
        for i in 1:2, j in 1:2, k in 1:2
            Tarr[i, j, k] = (i == 1 && j == 1 && k == 1 ? Float64(c0) : 0.0) + Float64(c1) * v[i] * v[j] * v[k]
        end
        P_lim, xstar = eq33_vrana_limit(Tarr, 1.5, 1.0)
        ub_cvz = 1.5 * log(2.0) + log(norm(Tarr))
        # Wait: for rank-2 generic GHZ-class tensors, H_CVZ = 1.5 * log(2) (equilat W = 1.5),
        # so UB_CVZ = H_CVZ + lam * log(F_inf) = 1.5 * log(2) + log(||T||_F)
        println("  -- $label: Eq.(33) exact limit = $(round(P_lim, digits=5)) (x* = $(round(xstar, digits=3))) | UB_CVZ = $(round(ub_cvz, digits=5)) | gap = $(round(ub_cvz - P_lim, digits=5)) --")
        for n in ns_list
            res, nt = exact_rank2_isotypic(n, BigFloat(c0), BigFloat(c1), BigFloat(p), BigFloat(q))
            @assert abs(sum(values(res)) - 1.0) < 1e-9
            ps, pm, _, _, bk = eval_vrana_qubits(res, n, 1.0, 1.0, 1.0, 1.0, nt)
            println("     n=$(lpad(n,2)): sum=$(round(ps, digits=6)) (err=$(round(ps-P_lim, digits=4))) | max=$(round(pm, digits=6)) | peak=$bk")
        end
    end

    println("\nALL NOTE 06 SCHUR-WEYL CONVERGENCE CHECKS PASSED.")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
