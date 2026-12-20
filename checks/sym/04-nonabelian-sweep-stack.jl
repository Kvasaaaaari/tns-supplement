# sym/04-nonabelian-sweep-stack.jl — checks for sym-04 (non-Abelian symmetry: lifting the sweep stack).
# Dense LinearAlgebra only; no tensor-network library is needed.
# Transcript: checks/output/sym/04-nonabelian-sweep-stack.txt.

include(joinpath(dirname(Base.active_project()), "common.jl"))
using LinearAlgebra
using Printf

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

println("## 1. Four-spin singlet sector, bond operator S_2 . S_3 (Eq. (6))")
up, dn = [1.0, 0.0], [0.0, 1.0]
singlet = (kron(up, dn) - kron(dn, up)) / sqrt(2)
tp, tm = kron(up, up), kron(dn, dn)
t0 = (kron(up, dn) + kron(dn, up)) / sqrt(2)
ss = kron(singlet, singlet)
tt = (kron(tp, tm) + kron(tm, tp) - kron(t0, t0)) / sqrt(3)
B = hcat(ss, tt)
H = spin_dot(2, 3, 4)
Ha = real(B' * H * B)
@printf("orthonormality error      %.3e\n", norm(B' * B - I))
@printf("invariance (closure) error %.3e\n", norm(H * B - B * Ha))
println("H_a = ", round.(Ha; digits = 6))
d = [1.0, 3.0]
Ht = Diagonal(d .^ -0.5) * Ha * Diagonal(d .^ 0.5)
println("H_theta = ", round.(Ht; digits = 6))
println("eigenvalues(H_theta) = ", round.(sort(real(eigvals(Ht))); digits = 6))
sym = eigvals(Symmetric((Ht + Ht') / 2))
@printf("unweighted Rayleigh range [%.6f, %.6f]; (-1 -/+ sqrt5)/4 = %.6f, %.6f\n",
        sym[1], sym[2], (-1 - sqrt(5)) / 4, (-1 + sqrt(5)) / 4)
@printf("weighted Rayleigh range   [%.6f, %.6f]\n", extrema(eigvals(Symmetric(Ha)))...)

println("\n## 2. Multiplet knapsack at a 3-state budget (§4)")
mults = [(1.0, 1), (0.95, 3), (0.5, 1), (0.5, 1)]
budget = 3
greedy_w, used = 0.0, 0
for (s, dd) in mults
    global greedy_w, used
    if used + dd <= budget
        greedy_w += dd * s^2
        used += dd
    end
end
best = 0.0
for mask in 0:(2^length(mults) - 1)
    global best
    sel = [mults[k] for k in 1:length(mults) if (mask >> (k - 1)) & 1 == 1]
    sum(last, sel; init = 0) <= budget || continue
    best = max(best, sum(dd * s^2 for (s, dd) in sel; init = 0.0))
end
@printf("sigma-ordered weight %.4f, optimal weight %.4f\n", greedy_w, best)

println("\n## 3. Half-chain Schmidt spectrum of the N = 6 Heisenberg ground state (§7)")
n = 6
Hn = sum(spin_dot(i, i + 1, n) for i in 1:(n - 1))
F = eigen(Hermitian(Hn))
psi = F.vectors[:, 1]
@printf("E0 = %.10f, gap to next level = %.3e\n", F.values[1], F.values[2] - F.values[1])
S2 = let Sx = sum(site_op(sx, i, n) for i in 1:n), Sy = sum(site_op(sy, i, n) for i in 1:n),
         Sz = sum(site_op(sz, i, n) for i in 1:n)
    Sx * Sx + Sy * Sy + Sz * Sz
end
@printf("<S^2> of ground state = %.3e (total singlet)\n", real(psi' * S2 * psi))
sv = svdvals(reshape(psi, 2^(n ÷ 2), 2^(n ÷ 2)))
sv = sv[sv .> 1e-12]
println("Schmidt values (U(1) view, rounded): ", round.(sv; digits = 6))
groups = Dict{Float64,Int}()
for s in round.(sv; digits = 8)
    groups[s] = get(groups, s, 0) + 1
end
println("degeneracies (multiplet dimensions): ", sort(collect(values(groups)); rev = true))
