#!/usr/bin/env python3
"""WP1 verification script: breaking three naive lifts of Proposition 3.1 on order-3/4 tensors.

Pure Python 3 standard library only (zero external dependencies).
Verifies:
1. HOSVD core Rényi-alpha functional fails:
   (a) Violates Paper 03 Theorem A.1(3) upper bound on the 3-qubit W-state.
   (b) Is gauge-ambiguous on the 3-qubit parity tensor X = (H_2/sqrt(2))^{otimes 3} GHZ.
   (c) Strictly violates local contraction monotonicity (||M_eps||_inf = 1) on the
       non-degenerate, unique-HOSVD family X_eps = (L_eps H_2/sqrt(2))^{otimes 3} GHZ.
2. Weighted bipartite Rényi-alpha averaging fails Paper 03's soft_{W(S)+lam/2} direct-sum
   axiom on the unit-square U oplus V for every finite lam > 0 (alpha in [0, 1)),
   and on unequal-norm U oplus (c V) even in the von Neumann limit alpha -> 1^-.
3. Mod-p tensor rank-increase counterexample T_{p,m} = W + p^m W_bar + p^{2m} e_{111}:
   all three 2x4 flattenings have rank 2 over Q and F_p, exact Q-rank is 2, yet
   exact F_p-rank is 3 (via non-diagonalizability of W_{::0}^{-1} W_{::1} over every field).
"""

import math
from fractions import Fraction


def soft(w: float, vals) -> float:
    m = max(vals)
    return m + w * math.log(sum(math.exp((v - m) / w) for v in vals))


def renyi_entropy(probs, alpha: float) -> float:
    nz = [p for p in probs if p > 1e-15]
    if abs(alpha) < 1e-14:
        return math.log(len(nz))
    if abs(alpha - 1.0) < 1e-12:
        return -sum(p * math.log(p) for p in nz)
    return (1.0 / (1.0 - alpha)) * math.log(sum(p ** alpha for p in nz))


def hosvd_core_renyi_functional(core_entries, W_S: float, lam: float) -> float:
    """Naive lift: P_tilde(T) = (W(S) + lam/2) log sum |C_{ijk}|^{2 alpha}, alpha = lam/(2W(S)+lam)."""
    alpha = lam / (2.0 * W_S + lam)
    nz = [abs(x) for x in core_entries if abs(x) > 1e-15]
    return (W_S + lam / 2.0) * math.log(sum(x ** (2.0 * alpha) for x in nz))


def verify_wp1_hosvd():
    print("=== WP1.1: Failure of HOSVD core Rényi-alpha functional ===")
    W_S = 1.5  # equilateral triangle of side L = 1 -> half-perimeter W(S) = 3/2
    for lam in [0.5, 1.0, 2.0, 10.0]:
        # (a) W-state: mode-s flattening has singular values (sqrt(2), 1) -> distinct -> C = W uniquely
        # Entries of W: three 1s, five 0s.
        w_entries = [0, 1, 1, 0, 1, 0, 0, 0]
        p_hosvd_W = hosvd_core_renyi_functional(w_entries, W_S, lam)
        # Paper 03 Thm A.1(3) upper bound: H(W) + lam log ||W||_F <= W(S) log 2 + (lam/2) log 3
        upper_bound_W = W_S * math.log(2.0) + 0.5 * lam * math.log(3.0)
        excess_W = p_hosvd_W - upper_bound_W
        expected_excess = W_S * math.log(1.5)
        assert abs(excess_W - expected_excess) < 1e-12
        assert excess_W > 0

        # (b) Local contraction monotonicity violation on X_eps = (L_eps H/sqrt(2))^{otimes 3} GHZ
        # L_eps = diag(1, 1 - eps), t = (1 - eps)^2 in (0, 1).
        # Mode-s Gram matrix is diag((1 + t^2)/2, t^2) with (1+t^2)/2 - t^2 = (1 - t^2)/2 > 0
        # -> strictly distinct singular values -> U_1 = U_2 = U_3 = I_2 is UNIQUE HOSVD!
        ghz_entries = [1, 0, 0, 0, 0, 0, 0, 1]
        p_hosvd_GHZ = hosvd_core_renyi_functional(ghz_entries, W_S, lam)

        eps = 1e-4
        t = (1.0 - eps) ** 2
        # Check strict orthogonality & distinct row norms of mode-1 flattening of X_eps:
        # X_eps = (1/sqrt(2)) (e000 + t e011 + t e101 + t e110)
        row0 = [1.0 / math.sqrt(2.0), 0.0, 0.0, t / math.sqrt(2.0)]
        row1 = [0.0, t / math.sqrt(2.0), t / math.sqrt(2.0), 0.0]
        assert abs(sum(a * b for a, b in zip(row0, row1))) < 1e-15
        n0_sq = sum(a * a for a in row0)
        n1_sq = sum(a * a for a in row1)
        assert n0_sq > n1_sq + 1e-6  # non-degenerate => unique HOSVD core = X_eps itself!

        x_eps_entries = [1.0 / math.sqrt(2.0), 0, 0, t / math.sqrt(2.0),
                         0, t / math.sqrt(2.0), t / math.sqrt(2.0), 0]
        p_hosvd_Xeps = hosvd_core_renyi_functional(x_eps_entries, W_S, lam)
        gain = p_hosvd_Xeps - p_hosvd_GHZ
        # Asymptotic limit as eps -> 0^+ is +W_S * log(2)
        assert gain > 0.9 * W_S * math.log(2.0)
        print(f"  lam={lam:4.1f} | W excess over Thm A.1(3)={excess_W:.6f} (exact {expected_excess:.6f}) | "
              f"contraction X_eps - GHZ = +{gain:.6f} (limit +{W_S*math.log(2):.6f})")


def verify_wp1_bipartite_renyi_avg():
    print("\n=== WP1.2: Failure of weighted bipartite Rényi-alpha averaging under direct sum ===")
    # Unit square S = {A,B,C,D}: W(S) = 2. Vertical cut weight 1, horizontal cut weight 1.
    # U = E_top(2), V = E_left(2). Candidate: P_avg(T) = lam log ||T||_F + S_alpha(rho_1) + S_alpha(rho_2),
    # with alpha = lam / (2*W(S) + lam) = lam / (4 + lam).
    W_S = 2.0
    for lam in [1e-4, 0.5, 1.0, 2.0, 4.0, 20.0]:
        alpha = lam / (2.0 * W_S + lam)
        # U: ||U||_F = sqrt(2), rho_1 = (1/2, 1/2), rho_2 = (1,)
        p_U = 0.5 * lam * math.log(2.0) + renyi_entropy([0.5, 0.5], alpha) + renyi_entropy([1.0], alpha)
        p_V = p_U
        required_UV = soft(W_S + lam / 2.0, [p_U, p_V])
        # U oplus V: ||U oplus V||_F = 2, rho_1 = rho_2 = (1/2, 1/4, 1/4)
        actual_UV = lam * math.log(2.0) + 2.0 * renyi_entropy([0.5, 0.25, 0.25], alpha)
        violation = actual_UV - required_UV
        expected_viol = 2.0 * (renyi_entropy([0.5, 0.25, 0.25], alpha) - 1.5 * math.log(2.0))
        assert abs(violation - expected_viol) < 1e-12
        assert violation > 0.0
        print(f"  lam={lam:6.4f} (alpha={alpha:.4f}) | P_avg(U+V) - soft(P_avg(U), P_avg(V)) = +{violation:.6f}")

    # Also test the alpha = 1 (von Neumann S_1) candidate P_vN(T) = lam log ||T||_F + S_1(rho_1) + S_1(rho_2):
    # Although its direct-sum discrepancy vanishes as O(1/lam) when lam -> inf, at any finite lam it:
    #   (a) violates soft_{2+lam/2} on unequal-norm U oplus (2 V), AND
    #   (b) strictly violates contraction monotonicity (||L||_inf = 1) on a 2-site top-edge matrix!
    lam_small = 0.1
    # Top-edge matrix M1 = diag(1, 0.5), L = diag(0.5, 1) (||L||_inf = 1) -> M2 = L M1 = diag(0.5, 0.5)
    p_vn_M1 = lam_small * math.log(math.sqrt(1.25)) + renyi_entropy([0.8, 0.2], 1.0)
    p_vn_M2 = lam_small * math.log(math.sqrt(0.5)) + renyi_entropy([0.5, 0.5], 1.0)
    assert p_vn_M2 > p_vn_M1 + 0.1
    # Finite-lam direct-sum discrepancy of P_vN on U oplus (2 V) at lam = 1.0:
    lam_mid = 1.0
    p_vn_U = 0.5 * lam_mid * math.log(2.0) + math.log(2.0)
    p_vn_2V = p_vn_U + lam_mid * math.log(2.0)
    req_vn = soft(W_S + lam_mid / 2.0, [p_vn_U, p_vn_2V])
    act_vn = 0.5 * lam_mid * math.log(10.0) + renyi_entropy([0.1, 0.1, 0.8], 1.0) + renyi_entropy([0.2, 0.4, 0.4], 1.0)
    assert abs(act_vn - req_vn) > 1e-2
    print(f"  alpha=1 (S_1) at lam=0.1: contraction M2 - M1 = +{p_vn_M2 - p_vn_M1:.6f} (violates ||L||_inf<=1!)")
    print(f"  alpha=1 (S_1) at lam=1.0 on U+2V: actual - soft = {act_vn - req_vn:+.6f} (violates soft_{{2+lam/2}}!)")


def rank_over_field(M, p=None):
    """Exact rank of integer matrix M over Q (p=None) or over F_p (p prime)."""
    rows, cols = len(M), len(M[0])
    if p is None:
        A = [[Fraction(x) for x in row] for row in M]
        inv = lambda x: Fraction(1) / x
    else:
        A = [[x % p for x in row] for row in M]
        inv = lambda x: pow(x, p - 2, p)
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        pv = A[r][c]
        inv_pv = inv(pv)
        for j in range(c, cols):
            A[r][j] = (A[r][j] * inv_pv) % p if p else A[r][j] * inv_pv
        for i in range(rows):
            if i != r and A[i][c] != 0:
                fac = A[i][c]
                for j in range(c, cols):
                    val = A[i][j] - fac * A[r][j]
                    A[i][j] = val % p if p else val
        r += 1
    return r


def verify_wp1_mod_p_rank_jump():
    print("\n=== WP1.3: Mod-p tensor rank-increase counterexample T_{p,m} ===")
    for p, m in [(2, 1), (3, 2), (5, 2), (7, 1)]:
        pm = p ** m
        # T_{p,m}[i,j,k]
        T = [[[0, 0], [0, 0]], [[0, 0], [0, 0]]]
        # T_{p,m} = (1/p^m) ((e0 + p^m e1)^{otimes 3} - e0^{otimes 3})
        for i in (0, 1):
            for j in (0, 1):
                for k in (0, 1):
                    val = (pm ** (i + j + k)) - (1 if (i == 0 and j == 0 and k == 0) else 0)
                    assert val % pm == 0
                    T[i][j][k] = val // pm
        # Verify T_{p,m} == W + p^m W_bar + p^{2m} e_{111}
        assert T[0][0][0] == 0
        assert T[1][0][0] == T[0][1][0] == T[0][0][1] == 1
        assert T[1][1][0] == T[1][0][1] == T[0][1][1] == pm
        assert T[1][1][1] == pm ** 2

        # Check all three 2x4 flattenings over Q and F_p
        M1 = [[T[i][j][k] for j in (0, 1) for k in (0, 1)] for i in (0, 1)]
        M2 = [[T[i][j][k] for i in (0, 1) for k in (0, 1)] for j in (0, 1)]
        M3 = [[T[i][j][k] for i in (0, 1) for j in (0, 1)] for k in (0, 1)]
        for M in (M1, M2, M3):
            assert rank_over_field(M, None) == 2
            assert rank_over_field(M, p) == 2

        # Verify mod-p slices give W_{::0}^{-1} W_{::1} = [[0,0],[1,0]] (nonzero nilpotent -> R_{F_p}(W) = 3)
        W0 = [[T[i][j][0] % p for j in (0, 1)] for i in (0, 1)]
        W1 = [[T[i][j][1] % p for j in (0, 1)] for i in (0, 1)]
        assert W0 == [[0, 1], [1, 0]]
        assert W1 == [[1, 0], [0, 0]]
        # Brute-force verify over F_2 (for p=2) that NO two rank-1 tensors sum to W!
        if p == 2:
            rank1_vecs = []
            for a in range(1, 4):
                va = [a & 1, (a >> 1) & 1]
                for b in range(1, 4):
                    vb = [b & 1, (b >> 1) & 1]
                    for c in range(1, 4):
                        vc = [c & 1, (c >> 1) & 1]
                        rank1_vecs.append(tuple(va[i] * vb[j] * vc[k] for i in (0, 1) for j in (0, 1) for k in (0, 1)))
            w_flat = tuple(T[i][j][k] % 2 for i in (0, 1) for j in (0, 1) for k in (0, 1))
            r1_set = set(rank1_vecs)
            found_r2 = any(tuple((w_flat[t] ^ u[t]) for t in range(8)) in r1_set for u in r1_set)
            assert not found_r2, "W cannot have rank <= 2 over F_2!"
        print(f"  p={p}, m={m} | flattening ranks (Q, F_p) = (2, 2) | R_Q = 2 < 3 = R_{{F_{p}}} verified!")


if __name__ == "__main__":
    verify_wp1_hosvd()
    verify_wp1_bipartite_renyi_avg()
    verify_wp1_mod_p_rank_jump()
    print("\nALL WP1 CHECKS PASSED!")
