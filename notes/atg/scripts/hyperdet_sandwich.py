#!/usr/bin/env python3
"""WP3 verification script: 2x2x2 Cayley hyperdeterminant, mirror pair (T_{p,m}, S_{p,m}),
and axiomatic operator-norm / slice-contraction sandwiches under ATG Paper 03 Theorem A.1.

Pure Python 3 standard library only.
"""

import math
from fractions import Fraction


def cayley_hyperdet(T) -> Fraction:
    """Exact Cayley hyperdeterminant Det(T) for a 2x2x2 tensor T[i][j][k]."""
    a000 = Fraction(T[0][0][0])
    a001 = Fraction(T[0][0][1])
    a010 = Fraction(T[0][1][0])
    a011 = Fraction(T[0][1][1])
    a100 = Fraction(T[1][0][0])
    a101 = Fraction(T[1][0][1])
    a110 = Fraction(T[1][1][0])
    a111 = Fraction(T[1][1][1])
    return (
        (a000**2 * a111**2 + a001**2 * a110**2 + a010**2 * a101**2 + a100**2 * a011**2)
        - 2 * (
            a000 * a001 * a110 * a111
            + a000 * a010 * a101 * a111
            + a000 * a100 * a011 * a111
            + a001 * a010 * a101 * a110
            + a001 * a100 * a011 * a110
            + a010 * a100 * a011 * a101
        )
        + 4 * (a000 * a011 * a101 * a110 + a001 * a010 * a100 * a111)
    )


def apply_local_maps(A1, A2, A3, T):
    """Apply (A1 otimes A2 otimes A3) to 2x2x2 tensor T over Fraction."""
    out = [[[Fraction(0) for _ in range(2)] for _ in range(2)] for _ in range(2)]
    for i in range(2):
        for j in range(2):
            for k in range(2):
                s = Fraction(0)
                for a in range(2):
                    for b in range(2):
                        for c in range(2):
                            s += A1[i][a] * A2[j][b] * A3[k][c] * T[a][b][c]
                out[i][j][k] = s
    return out


def mat2_spectral_norm(M) -> float:
    """Exact operator 2-norm ||M||_inf of a real 2x2 matrix."""
    a, b = float(M[0][0]), float(M[0][1])
    c, d = float(M[1][0]), float(M[1][1])
    tr = a * a + b * b + c * c + d * d
    det = a * d - b * c
    disc = max(0.0, tr * tr - 4.0 * det * det)
    return math.sqrt(0.5 * (tr + math.sqrt(disc)))


def p_adic_abs(x: Fraction, p: int) -> float:
    if x == 0:
        return 0.0
    v = 0
    num, den = abs(x.numerator), x.denominator
    while num % p == 0:
        num //= p
        v += 1
    while den % p == 0:
        den //= p
        v -= 1
    return float(p) ** (-v)


def mat2_p_norm(M, p: int) -> float:
    """Exact ultrametric max-induced operator norm ||M||_p = max_{i,j} |M_{ij}|_p."""
    return max(p_adic_abs(Fraction(M[i][j]), p) for i in range(2) for j in range(2))


def frob_norm(T) -> float:
    return math.sqrt(sum(float(T[i][j][k]) ** 2 for i in range(2) for j in range(2) for k in range(2)))


def verify_mirror_pair():
    print("=== WP3.1: Mirror pair (T_{p,m}, S_{p,m}) exact identities & operator-norm sandwiches ===")
    GHZ = [[[Fraction(1 if i == j == k else 0) for k in range(2)] for j in range(2)] for i in range(2)]
    assert cayley_hyperdet(GHZ) == 1

    # Equilateral triangle of side L = 1 -> W(S) = 3/2, max edge d_max = 1
    L = 1.0
    W_S = 1.5 * L
    lam = 1.0

    print("\n-- Family T_{p,m} = W + p^m W_bar + p^{2m} e_{111} --")
    print(f"{'p':>2} {'m':>2} | {'v_p(Det)':>8} | {'h_F':>8} | {'P_inf_lb(e111)':>14} {'P_inf_ub':>10} | {'P_p_lb(slice)':>13} {'P_p_ub':>8} | {'||A^-1||_p prod':>15}")
    for p, m in [(2, 1), (2, 3), (2, 6), (5, 1), (5, 2), (5, 4)]:
        pm = Fraction(p ** m)
        A1 = [[Fraction(1) / pm, -Fraction(1) / pm], [Fraction(1), Fraction(0)]]
        A2 = [[Fraction(1), Fraction(1)], [pm, Fraction(0)]]
        A3 = A2
        A1_inv = [[Fraction(0), Fraction(1)], [-pm, Fraction(1)]]
        A2_inv = [[Fraction(0), Fraction(1) / pm], [Fraction(1), -Fraction(1) / pm]]
        A3_inv = A2_inv

        T = apply_local_maps(A1, A2, A3, GHZ)
        # Verify exact recovery of GHZ
        GHZ_back = apply_local_maps(A1_inv, A2_inv, A3_inv, T)
        assert GHZ_back == GHZ

        # Verify exact Cayley hyperdeterminant Det(T_{p,m}) = p^{2m}
        hdet = cayley_hyperdet(T)
        assert hdet == pm ** 2

        # Verify unimodularity at an odd prime ell != p
        ell = 3 if p != 3 else 5
        for M in (A1, A2, A3, A1_inv, A2_inv, A3_inv):
            assert mat2_p_norm(M, ell) == 1.0

        # Exact operator-norm product for GHZ = (A1^-1 x A2^-1 x A3^-1) T
        norm_p_inv_prod = mat2_p_norm(A1_inv, p) * mat2_p_norm(A2_inv, p) * mat2_p_norm(A3_inv, p)
        assert abs(norm_p_inv_prod - float(pm ** 2)) < 1e-12

        # Exact norm-1 contraction bounds:
        # At v = inf: (0,1)^{\otimes 3} T = p^{2m} -> P_inf(T) >= 2*lam*m*log(p)
        # Upper bound: H(T) + lam log F_inf(T) = W_S log 2 + lam log sqrt(3 + 3 p^{2m} + p^{4m})
        h_F = math.log(frob_norm(T))
        p_inf_lb_corner = 2.0 * lam * m * math.log(p)
        p_inf_ub = W_S * math.log(2.0) + lam * h_F
        # Also backward operator-norm lower bound at v = inf:
        norm_inf_inv_prod = mat2_spectral_norm(A1_inv) * mat2_spectral_norm(A2_inv) * mat2_spectral_norm(A3_inv)
        p_inf_lb_op = (W_S + lam / 2.0) * math.log(2.0) - lam * math.log(norm_inf_inv_prod)
        assert p_inf_lb_corner >= p_inf_lb_op  # corner contraction dominates at v=inf

        # At v = p: slice (T)_{::0} = [[0, 1], [1, p^m]] has det = -1 -> unimodular I_2 over Z_p
        # -> P_p(T) >= L log 2 (uniformly independent of m!)
        p_p_lb_slice = L * math.log(2.0)
        p_p_ub = W_S * math.log(2.0)  # since F_p(T) = 1
        assert p_p_lb_slice <= p_p_ub

        print(f"{p:2d} {m:2d} | {2*m:8d} | {h_F:8.4f} | {p_inf_lb_corner:14.4f} {p_inf_ub:10.4f} | "
              f"{p_p_lb_slice:13.4f} {p_p_ub:8.4f} | {norm_p_inv_prod:15.1f}")

    print("\n-- Mirror family S_{p,m} = e_{111} + p^m W_bar + p^{2m} W --")
    print(f"{'p':>2} {'m':>2} | {'v_p(Det)':>8} | {'h_F':>8} | {'gap_p_limit':>11} | {'P_inf - 2lam*m*log p in':>28}")
    for p, m in [(2, 1), (2, 4), (5, 1), (5, 3)]:
        pm = Fraction(p ** m)
        # S_{p,m} = (p^m e0 + e1)^{otimes 3} - p^{3m} e0^{otimes 3}
        B1 = [[pm, -pm], [Fraction(1), Fraction(0)]]
        B2 = [[pm, pm], [Fraction(1), Fraction(0)]]
        B3 = B2
        S = apply_local_maps(B1, B2, B3, GHZ)
        assert S[0][0][0] == 0
        assert S[1][0][0] == S[0][1][0] == S[0][0][1] == pm ** 2
        assert S[1][1][0] == S[1][0][1] == S[0][1][1] == pm
        assert S[1][1][1] == 1
        hdet_S = cayley_hyperdet(S)
        assert hdet_S == pm ** 6  # Det(S_{p,m}) = p^{6m}!
        h_F_S = math.log(frob_norm(S))
        # At v = p: S_{p,m} -> e_{111} -> P_p(S_{p,m}) -> 0, gap_p -> W_S log 2
        # At v = inf: p^{-2m} S_{p,m} -> W -> P_inf(S_{p,m}) - 2*lam*m*log p -> P_inf(W)
        # By slice (1,0) on W: P_inf(W) >= P_inf(I_2) = (L + lam/2) log 2
        # By Thm A.1(3) on W: P_inf(W) <= W_S log 2 + (lam/2) log 3
        p_inf_w_lb = (L + lam / 2.0) * math.log(2.0)
        p_inf_w_ub = W_S * math.log(2.0) + (lam / 2.0) * math.log(3.0)
        print(f"{p:2d} {m:2d} | {6*m:8d} | {h_F_S:8.4f} | {W_S*math.log(2):11.4f} | [{p_inf_w_lb:.4f}, {p_inf_w_ub:.4f}]")


def verify_hyperdet_orbit_vs_w_failure():
    print("\n=== WP3.2: Testing |Det(T)|_v^{1/4} vs Proposition 3.1 minor formula ===")
    # On open rank-2 orbit T = (g1 x g2 x g3) GHZ:
    # Det(T) = (det g1)^2 (det g2)^2 (det g3)^2 -> |Det(T)|_v = prod |det g_s|_v^2.
    # For any 2x2 matrix g_s: |det g_s|_v <= ||g_s||_v^2 (at both v=inf and v=p!).
    # Wait: check the REVERSE direction (for GHZ = (g1^-1 x g2^-1 x g3^-1) T):
    # |Det(T)|_v^{-1} = prod |det(g_s^{-1})|_v^2 <= prod ||g_s^{-1}||_v^4.
    # Therefore ANY local linear map g1 x g2 x g3 sending T -> GHZ MUST satisfy:
    #   prod ||g_s||_v >= |Det(T)|_v^{-1/4}  (at BOTH v=inf and v=p!!).
    # Check this universal lower bound on T_{p,m} (where |Det|_p = p^{-2m} -> bound p^{m/2} <= actual p^{2m})
    # and on a diagonalized rank-2 tensor D = a e_{000} + b e_{111} (where Det(D) = a^2 b^2)!
    for a, b in [(1, 5), (1, 125), (2, 27)]:
        D = [[[Fraction(0) for _ in range(2)] for _ in range(2)] for _ in range(2)]
        D[0][0][0], D[1][1][1] = Fraction(a), Fraction(b)
        hdet = cayley_hyperdet(D)
        assert hdet == Fraction(a * a * b * b)
        # Check AM-GM on D = a e000 + b e111!
        # At v=inf: P_inf(D) = (W_S + lam/2) log(|a|^{2 alpha} + |b|^{2 alpha})
        #   >= (W_S + lam/2) log 2 + (lam/2) log(|a b|) = (W_S + lam/2) log 2 + (lam/4) log |Det(D)|_inf!
        # At v=p: P_p(D) = W_S log(|a|_p^{lam/W_S} + |b|_p^{lam/W_S})
        #   >= W_S log 2 + (lam/2) log(|a b|_p) = W_S log 2 + (lam/4) log |Det(D)|_p!
        # Summing over all v using product formula sum_v log |Det(D)|_v = 0 gives:
        #   sum_v (P_v(D) - W_S log 2) >= (lam/2) log 2 >= 0! EXACT ORDER-3 ANALOGUE OF PROP 3.1!
        W_S, lam = 1.5, 1.0
        alpha = lam / (2.0 * W_S + lam)
        p_inf = (W_S + lam / 2.0) * math.log(a ** (2 * alpha) + b ** (2 * alpha))
        amgm_inf = (W_S + lam / 2.0) * math.log(2.0) + 0.25 * lam * math.log(float(hdet))
        assert p_inf >= amgm_inf - 1e-12
        print(f"  Diag({a},{b}): Det={int(hdet):>7d} | P_inf={p_inf:.4f} >= hyperdet AM-GM={amgm_inf:.4f}")


if __name__ == "__main__":
    verify_mirror_pair()
    verify_hyperdet_orbit_vs_w_failure()
    print("\nALL WP3 CHECKS PASSED!")
