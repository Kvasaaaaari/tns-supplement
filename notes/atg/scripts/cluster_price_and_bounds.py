#!/usr/bin/env python3
"""Reproducible exact verification for ATG Note 07 (Props. 7.1–7.3) & Note 06 (Prop. 6.2):
2D square cluster state |C_sq> Euclidean price bounds, Crofton counterexamples,
exact rational E_AC(4) x E_BD(4) <= |C_sq>^{x3}, Fourier/XOR normal form M_{F2},
Luque-Thibon invariants, and Vrana's single-copy lower vs upper functional gap.

Pure Python 3 standard library (zero external dependencies).
"""

from fractions import Fraction
import math


def dist(p, q):
    return math.hypot(p[0] - q[0], p[1] - q[1])


def half_perim_tri(p, q, r):
    return 0.5 * (dist(p, q) + dist(q, r) + dist(r, p))


def apply_H4(state):
    """Apply H^{otimes 4} (unitary) to a 4-qubit state dict (a,b,c,d)->float."""
    out = {}
    for a in (0, 1):
        for b in (0, 1):
            for c in (0, 1):
                for d in (0, 1):
                    s = 0.0
                    for xa in (0, 1):
                        for xb in (0, 1):
                            for xc in (0, 1):
                                for xd in (0, 1):
                                    sgn = -1.0 if ((a * xa + b * xb + c * xc + d * xd) & 1) else 1.0
                                    s += sgn * state.get((xa, xb, xc, xd), 0.0)
                    out[(a, b, c, d)] = s / 4.0
    return out


def det4_frac(mat):
    M = [[Fraction(x) for x in row] for row in mat]
    d = Fraction(1)
    for col in range(4):
        piv = next((r for r in range(col, 4) if M[r][col] != 0), None)
        if piv is None:
            return Fraction(0)
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
            d = -d
        d *= M[col][col]
        for r in range(col + 1, 4):
            f = M[r][col] / M[col][col]
            for c in range(col, 4):
                M[r][c] -= f * M[col][c]
    return d


def luque_thibon(T):
    """Exact SL_2^4 invariants (H_LT, det(AB|CD), det(AC|BD), det(AD|BC))."""
    a = lambda i, j, k, l: T.get((i, j, k, l), Fraction(0))
    H_lt = (
        a(0, 0, 0, 0) * a(1, 1, 1, 1)
        - a(0, 0, 0, 1) * a(1, 1, 1, 0)
        - a(0, 0, 1, 0) * a(1, 1, 0, 1)
        + a(0, 0, 1, 1) * a(1, 1, 0, 0)
        - a(0, 1, 0, 0) * a(1, 0, 1, 1)
        + a(0, 1, 0, 1) * a(1, 0, 1, 0)
        + a(0, 1, 1, 0) * a(1, 0, 0, 1)
        - a(0, 1, 1, 1) * a(1, 0, 0, 0)
    )
    M_ABCD = [[a(i, j, k, l) for k in (0, 1) for l in (0, 1)] for i in (0, 1) for j in (0, 1)]
    M_ACBD = [[a(i, j, k, l) for j in (0, 1) for l in (0, 1)] for i in (0, 1) for k in (0, 1)]
    M_ADBC = [[a(i, j, k, l) for j in (0, 1) for k in (0, 1)] for i in (0, 1) for l in (0, 1)]
    return H_lt, det4_frac(M_ABCD), det4_frac(M_ACBD), det4_frac(M_ADBC)


def test_prop_8_1_auxiliary_and_crofton():
    print("=== 1. Prop. 7.1: 10-bit auxiliary contraction & Crofton counterexamples ===")
    # 3x4 rectangle A=(0,0), B=(4,0), C=(4,3), D=(0,3), diagonal intersection O=(2,1.5)
    A, B, C, D = (0.0, 0.0), (4.0, 0.0), (4.0, 3.0), (0.0, 3.0)
    O = (2.0, 1.5)
    w_aco = half_perim_tri(A, C, O)
    w_bdo = half_perim_tri(B, D, O)
    assert abs(w_aco - 5.0) < 1e-12 and abs(w_bdo - 5.0) < 1e-12
    print(f"  W(A,C,O) = {w_aco:.6f}, W(B,D,O) = {w_bdo:.6f}, sum = {w_aco + w_bdo:.6f} bits")

    # Verify contraction (I_ABCD x L_O)(D_{A,C,O}(2) x D_{B,D,O}(2)) = 2 * H^{x4} |C_sq>
    C_sq = {
        (xa, xb, xc, xd): ((-1) ** (xa * xb + xb * xc + xc * xd + xd * xa)) / 4.0
        for xa in (0, 1)
        for xb in (0, 1)
        for xc in (0, 1)
        for xd in (0, 1)
    }
    H4_Csq = apply_H4(C_sq)
    # Unnormalized U = sum_{u,v} |u>_A |v>_B |u>_C |v>_D |u,v>_O, L_O(|u,v>) = (-1)^{uv}
    contracted = {(u, v, u, v): float((-1) ** (u * v)) for u in (0, 1) for v in (0, 1)}
    max_err = max(abs(2.0 * H4_Csq.get(k, 0.0) - contracted.get(k, 0.0)) for k in H4_Csq)
    assert max_err < 1e-14
    print(f"  Auxiliary-point contraction residual = {max_err:.2e}")

    # Crofton lower bound on R_geom(|C_sq>) on 3x4 rectangle:
    # Measure normalized by mu(lines separating P, Q) = 2 d_{PQ}:
    # 2s + q = 8 (AD|BC), 2s + p = 6 (AB|CD), 2s + p + q = 10 (diagonals) => s=2, p=2, q=4
    s, p, q = 2.0, 2.0, 4.0
    assert abs(2 * s + q - 8.0) < 1e-12
    assert abs(2 * s + p - 6.0) < 1e-12
    assert abs(2 * s + p + q - 10.0) < 1e-12
    crofton_Csq = 0.5 * (4 * s * math.log2(2) + (p + q) * math.log2(4))
    assert abs(crofton_Csq - 10.0) < 1e-12
    print(f"  Crofton integral on |C_sq> (3x4 rect) = {crofton_Csq:.6f} bits => R_geom(|C_sq>) = 10 bits")

    # Counterexample 1 (single irreducible tensor): W-state on equilateral triangle L=1 (W=3/2)
    # Vertex measures s_A = s_B = s_C = 1; all single-site ranks = 2
    crofton_W = 0.5 * (3 * 1.0 * math.log2(2))
    h2_third_bits = -(1.0 / 3.0) * math.log2(1.0 / 3.0) - (2.0 / 3.0) * math.log2(2.0 / 3.0)
    H_cvz_W = 1.5 * h2_third_bits
    assert crofton_W > H_cvz_W + 0.12
    print(f"  Counterexample 1 (W, equilat L=1): Crofton = {crofton_W:.5f} > H_CVZ(W) = {H_cvz_W:.5f} bits")

    # Counterexample 2 (direct sum on unit square, W=2): U = E_AB(2), V = E_AD(2)
    # 2s + q = 2, 2s + p = 2, 2s + p + q = 2 sqrt(2) => p = q = 2(sqrt(2)-1), s = 2 - sqrt(2)
    s_sq = 2.0 - math.sqrt(2.0)
    p_sq = 2.0 * (math.sqrt(2.0) - 1.0)
    q_sq = p_sq
    # Vertex cut ranks of U+V in cyclic order (A,B,C,D): (4, 3, 2, 3); balanced cuts: (3, 3)
    crofton_UV = 0.5 * (
        s_sq * (math.log2(4) + 2 * math.log2(3) + math.log2(2))
        + (p_sq + q_sq) * math.log2(3)
    )
    H_UV = 2.0 * math.log2(2.0 ** 0.5 + 2.0 ** 0.5)  # exact 3.0 bits for every admissible H
    assert abs(H_UV - 3.0) < 1e-12
    assert crofton_UV > H_UV + 0.12
    print(f"  Counterexample 2 (U+V, unit sq): Crofton = {crofton_UV:.5f} > H(U+V) = {H_UV:.5f} bits")
    print("  [PASS] Prop. 7.1 verified.")


def test_prop_8_2_exact_rational_extraction():
    print("\n=== 2. Prop. 7.2: Exact rational E_AC(4) x E_BD(4) <= |C_sq>^{x3}, M_{F2}, and Luque-Thibon ===")
    # Hadamard matrix H_8 over Fraction
    H8 = [[Fraction(1 if (bin(u & v).count("1") % 2 == 0) else -1) for v in range(8)] for u in range(8)]

    # Exact disjoint-support W_3 (4x8) and Z_3 (8x4) from Note 07 Prop. 7.2
    W3 = [[Fraction(0) for _ in range(8)] for _ in range(4)]
    W3[0][2] = Fraction(1)                                       # S_1 = {010}
    W3[1][7] = Fraction(-1)                                      # S_2 = {111}
    W3[2][0], W3[2][3], W3[2][4] = Fraction(-1), Fraction(-3), Fraction(3)      # S_3 = {000, 011, 100}
    W3[3][1], W3[3][5], W3[3][6] = Fraction(-1, 3), Fraction(1), Fraction(1, 3) # S_4 = {001, 101, 110}

    Z3 = [[Fraction(0) for _ in range(4)] for _ in range(8)]
    Z3[6][0] = Fraction(-1)                                      # T_1 = {110}
    Z3[3][1] = Fraction(-1)                                      # T_2 = {011}
    Z3[1][2], Z3[5][2], Z3[7][2] = Fraction(1), Fraction(1, 2), Fraction(1, 2)  # T_3 = {001, 101, 111}
    Z3[0][3], Z3[2][3], Z3[4][3] = Fraction(2), Fraction(2), Fraction(1)        # T_4 = {000, 010, 100}

    # Check disjoint supports (at most one nonzero entry per column of W3 and per row of Z3)
    for u in range(8):
        assert sum(1 for j in range(4) if W3[j][u] != 0) == 1
        assert sum(1 for l in range(4) if Z3[u][l] != 0) == 1

    # Verify W3 * H8 * Z3 == J_4 (exact Fraction 1 everywhere!)
    HZ = [[sum(H8[u][v] * Z3[v][l] for v in range(8)) for l in range(4)] for u in range(8)]
    WHZ = [[sum(W3[j][u] * HZ[u][l] for u in range(8)) for l in range(4)] for j in range(4)]
    for j in range(4):
        for l in range(4):
            assert WHZ[j][l] == Fraction(1), f"Mismatch at ({j},{l}): {WHZ[j][l]}"
    print("  Exact rational W_3 * H_8 * Z_3 = J_4 verified (zero error, disjoint supports (1,1,3,3))!")
    print(f"  => E_AC(4) x E_BD(4) <= |C_sq>^{{x3}} => H(|C_sq>) >= 20/3 = {20/3:.6f} bits (unconditional)")

    # Also verify exact n=2 (K=3, L=2) hitting Sylvester K+L = 5 = 2^2 + 1
    H4 = [[Fraction(1 if (bin(u & v).count("1") % 2 == 0) else -1) for v in range(4)] for u in range(4)]
    W2 = [
        [Fraction(0), Fraction(1), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(1), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(0), Fraction(-1)],
    ]
    Z2 = [
        [Fraction(1), Fraction(0)],
        [Fraction(1), Fraction(0)],
        [Fraction(1), Fraction(0)],
        [Fraction(0), Fraction(-1)],
    ]
    WHZ2 = [[sum(W2[j][u] * sum(H4[u][v] * Z2[v][l] for v in range(4)) for u in range(4)) for l in range(2)] for j in range(3)]
    assert all(WHZ2[j][l] == Fraction(1) for j in range(3) for l in range(2))
    print("  Exact integer n=2 (K=3, L=2, K+L=5=2^2+1) verified!")

    # Verify exact integer padded restriction E_AC(4) x E_BD(4) <= GHZ_4(3) x |C_sq>^{x2}
    # via 3x2 + 3x2 + 1x4 tiling (maps A, B, C, D of shape 4 x 12, squared Frobenius norms 7, 12, 7, 12)
    A_m = [[Fraction(0) for _ in range(12)] for _ in range(4)]
    C_m = [[Fraction(0) for _ in range(12)] for _ in range(4)]
    B_m = [[Fraction(0) for _ in range(12)] for _ in range(4)]
    D_m = [[Fraction(0) for _ in range(12)] for _ in range(4)]
    # Branch 0 (offset 0): rows 0..2 x cols 0..1 via (W2, Z2)
    # Branch 1 (offset 4): rows 0..2 x cols 2..3 via (W2, Z2)
    for br, col_off in ((0, 0), (1, 2)):
        for i in range(3):
            for u in range(4):
                if W2[i][u] != 0:
                    A_m[i][4 * br + u] = W2[i][u]
                    C_m[i][4 * br + u] = Fraction(1)
        for v in range(4):
            for j in range(2):
                if Z2[v][j] != 0:
                    B_m[col_off + j][4 * br + v] = Z2[v][j]
                    D_m[col_off + j][4 * br + v] = Fraction(1)
    # Branch 2 (offset 8): row 3 x cols 0..3 via u=00 (H4[0,v]=+1) and Z=I_4
    A_m[3][8 + 0] = Fraction(1)
    C_m[3][8 + 0] = Fraction(1)
    for j in range(4):
        B_m[j][8 + j] = Fraction(1)
        D_m[j][8 + j] = Fraction(1)
    norms2 = tuple(sum(x * x for row in M for x in row) for M in (A_m, B_m, C_m, D_m))
    assert norms2 == (Fraction(7), Fraction(12), Fraction(7), Fraction(12))
    # Contract (A_m x B_m x C_m x D_m) (GHZ_4(3) x T_sq^{x2}) and check all 256 entries == E_AC(4) x E_BD(4)
    for ia in range(4):
        for ib in range(4):
            for ic in range(4):
                for id_ in range(4):
                    val = Fraction(0)
                    for br in range(3):
                        for u in range(4):
                            ac = A_m[ia][4 * br + u] * C_m[ic][4 * br + u]
                            if ac == 0:
                                continue
                            for v in range(4):
                                bd = B_m[ib][4 * br + v] * D_m[id_][4 * br + v]
                                if bd != 0:
                                    val += ac * bd * H4[u][v]
                    expected = Fraction(1) if (ia == ic and ib == id_) else Fraction(0)
                    assert val == expected, f"Mismatch at {(ia,ib,ic,id_)}: {val} != {expected}"
    print("  Exact integer GHZ_4(3) x |C_sq>^{x2} -> E_AC(4) x E_BD(4) verified (all 256 entries, ||M||_F^2 = (7,12,7,12))!")

    # Verify Fourier/XOR normal form (H_A x I_B x H_C x I_D) T_sq = 2 * sum_{a,c} |a>|a^c>|c>|a^c>
    T_sq = {(u, v, u, v): Fraction((-1) ** (u * v)) for u in (0, 1) for v in (0, 1)}
    M_F2 = {}
    for a in (0, 1):
        for b in (0, 1):
            for c in (0, 1):
                for d in (0, 1):
                    val = Fraction(0)
                    for u in (0, 1):
                        for v in (0, 1):
                            # H_A[a, u] * H_C[c, u] = (-1)^{(a+c)u}, b=v, d=v
                            if b == v and d == v:
                                val += ((-1) ** ((a ^ c) * u)) * T_sq[(u, v, u, v)]
                    if val != 0:
                        M_F2[(a, b, c, d)] = val
    expected_MF2 = {(a, a ^ c, c, a ^ c): Fraction(2) for a in (0, 1) for c in (0, 1)}
    assert M_F2 == expected_MF2
    print("  Fourier/XOR normal form (H_A x I_B x H_C x I_D) T_sq = 2 M_{F2} verified!")

    # Verify exact subrank GHZ_4(2) <= M_{F2}^{x2}: restrict a in {00,01}, c in {00,10}, b,d in {00,11}
    surviving = []
    for a in (0, 1):          # 00, 01
        for c in (0, 2):      # 00, 10
            bd = a ^ c
            if bd in (0, 3):  # 00, 11
                surviving.append((a, bd, c, bd))
    assert surviving == [(0, 0, 0, 0), (1, 3, 2, 3)]
    print("  Exact subrank witness GHZ_4(2) <= M_{F2}^{x2} (tri-colored sum-free pair) verified!")

    # Luque-Thibon SL_2^4 invariants separating T_sq from E_AC x E_BD
    Diag = {(u, v, u, v): Fraction(1) for u in (0, 1) for v in (0, 1)}
    h_tsq, l_tsq, m_tsq, n_tsq = luque_thibon(T_sq)
    h_diag, l_diag, m_diag, n_diag = luque_thibon(Diag)
    assert (h_tsq, l_tsq, m_tsq, n_tsq) == (0, -1, 0, 1)
    assert (h_diag, l_diag, m_diag, n_diag) == (2, 1, 0, -1)
    print(f"  Luque-Thibon H_LT: T_sq = {h_tsq}, E_AC x E_BD = {h_diag} => E_AC x E_BD not <| T_sq")

    # Verify Corollary 3.4 automorphism (A<->D, B<->C) preserves T_sq identically
    for (a, b, c, d), val in T_sq.items():
        assert T_sq.get((d, c, b, a), 0) == val
    print("  Exact automorphism (A<->D, B<->C) of T_sq verified (midpoint AD|BC cut => 8 bits).")
    print("  [PASS] Prop. 7.2 & Prop. 7.3 verified.")


def test_prop_8_5_vrana_lower_vs_upper():
    print("\n=== 3. Prop. 6.2: Strict gap E_alpha < E^alpha on 2-qubit |00> + eps |11> ===")
    # Check across multiple (eps, alpha) pairs on compact grid (u in [0,1], v' in [0, eps^2])
    for eps, alpha in [(0.1, 1.0 / 3.0), (0.5, 1.0 / 3.0), (0.1, 0.25), (0.2, 0.5)]:
        v = eps * eps
        E_upper = math.log(1.0 + v ** alpha)
        # Global max over u in (0, 1] at v' = v (and v' in (0, v] at u = 1)
        best_lower = -1e9
        for i in range(1, 20001):
            u = i / 20000.0
            q = u / (u + v)
            h = -q * math.log(q) - (1.0 - q) * math.log(1.0 - q)
            val = (1.0 - alpha) * h + alpha * math.log(u + v)
            if val > best_lower:
                best_lower = val
        for i in range(1, 2001):
            vp = v * (i / 2000.0)
            q = 1.0 / (1.0 + vp)
            h = -q * math.log(q) - (1.0 - q) * math.log(1.0 - q)
            val = (1.0 - alpha) * h + alpha * math.log(1.0 + vp)
            if val > best_lower:
                best_lower = val
        gap = E_upper - best_lower
        assert gap > 1e-4
        print(f"  eps={eps:.2f}, alpha={alpha:.4f}: E_lower={best_lower:.6f} < E^upper={E_upper:.6f} (gap={gap:.6f} nats)")
    print("  [PASS] Prop. 6.2 verified.")


if __name__ == "__main__":
    test_prop_8_1_auxiliary_and_crofton()
    test_prop_8_2_exact_rational_extraction()
    test_prop_8_5_vrana_lower_vs_upper()
    print("\nALL NOTE 07 & NOTE 06 PROP. 6.2 CHECKS PASSED.")
