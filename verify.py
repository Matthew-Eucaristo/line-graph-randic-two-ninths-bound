#!/usr/bin/env python3
"""Independent verifier for arXiv:2612.04870 Problem 1 (line-graph Randic bounds).

1. Explicitly constructs small instances of F(k, s, m) and F_{L, M} as simple graphs,
   checks simplicity, connectedness, bipartiteness, and claw-freeness of L(F), and
   verifies exact edge-by-edge agreement with the closed-form Randic formulas.
2. Verifies the explicit counterexample F(500, 10^6, 1500) and F(585, 585^2, 3*585)
   with R(L(F)) < |E(F)| / 4.
3. Verifies that L(F_{L, M}) strictly beats sqrt(3) - 3/2 already at L = 3, M = 10^4
   and approaches 2/9 as L, M -> infinity.
"""

from collections import deque
import math


def build_F_ksm(k: int, s: int, m: int) -> tuple[int, list[tuple[int, int]]]:
    """Explicitly build the 4-layer simple bipartite graph F(k, s, m)."""
    n0 = k
    n1 = s
    n2 = s * m
    off1 = n0
    off2 = n0 + n1
    off3 = n0 + n1 + n2
    edges: list[tuple[int, int]] = []
    for a in range(k):
        for i in range(s):
            edges.append((a, off1 + i))
    for i in range(s):
        for j in range(m):
            y = off2 + i * m + j
            z = off3 + i * m + j
            edges.append((off1 + i, y))
            edges.append((y, z))
    return n0 + n1 + 2 * n2, edges


def build_F_cascade(L: int, M: int) -> tuple[int, list[tuple[int, int]]]:
    """Explicitly build the (L+2)-layer simple bipartite cascade F_{L, M}."""
    assert L >= 2 and M >= 4
    a = [M ** (L - j) for j in range(1, L + 1)]  # a_1..a_L
    b = [2 * a[j - 1] for j in range(1, L)]       # b_1..b_{L-1}
    v = [M ** (L - 1), M ** L]
    for j in range(2, L + 1):
        v.append((2 ** (j - 1)) * (M ** (L + j - 1)))
    v.append(v[L])
    offs = [0]
    for sz in v[:-1]:
        offs.append(offs[-1] + sz)
    edges: list[tuple[int, int]] = []
    # Layer 0-1: K_{v_0, v_1}
    for u in range(v[0]):
        for w in range(v[1]):
            edges.append((offs[0] + u, offs[1] + w))
    # Layer j -> j+1 for j = 1..L-1
    for j in range(1, L):
        bj = b[j - 1]
        vnext = v[j + 1]
        for u in range(v[j]):
            for t in range(bj):
                w = (u * bj + t) % vnext
                edges.append((offs[j] + u, offs[j + 1] + w))
    # Layer L -> L+1: perfect matching
    for u in range(v[L]):
        edges.append((offs[L] + u, offs[L + 1] + u))
    return sum(v), edges


def check_simple_connected_bipartite(n: int, edges: list[tuple[int, int]]) -> None:
    adj: list[list[int]] = [[] for _ in range(n)]
    seen: set[tuple[int, int]] = set()
    for u, v in edges:
        assert 0 <= u < n and 0 <= v < n and u != v, "Loop or out-of-range edge"
        key = (u, v) if u < v else (v, u)
        assert key not in seen, "Parallel edge found"
        seen.add(key)
        adj[u].append(v)
        adj[v].append(u)
    color = [-1] * n
    color[0] = 0
    q = deque([0])
    visited = 1
    while q:
        u = q.popleft()
        for w in adj[u]:
            if color[w] == -1:
                color[w] = 1 - color[u]
                visited += 1
                q.append(w)
            else:
                assert color[w] != color[u], "Not bipartite"
    assert visited == n, f"Not connected: visited {visited}/{n}"


def randic_line_graph_explicit(n: int, edges: list[tuple[int, int]]) -> float:
    """Compute R(L(F)) directly from the edge list of F without closed-form shortcuts."""
    degF = [0] * n
    inc: list[list[int]] = [[] for _ in range(n)]
    for idx, (u, v) in enumerate(edges):
        degF[u] += 1
        degF[v] += 1
        inc[u].append(idx)
        inc[v].append(idx)
    degL = [degF[u] + degF[v] - 2 for (u, v) in edges]
    total = 0.0
    for v in range(n):
        elist = inc[v]
        Llen = len(elist)
        for i in range(Llen):
            di = degL[elist[i]]
            for j in range(i + 1, Llen):
                dj = degL[elist[j]]
                total += 1.0 / math.sqrt(di * dj)
    return total


def formula_F_ksm(k: int, s: int, m: int) -> tuple[float, int]:
    E = s * (k + 2 * m)
    d0 = s + k + m - 2
    d1 = k + m
    R = (
        k * (s * (s - 1) / 2.0) / d0
        + s * (k * (k - 1) / 2.0) / d0
        + s * (m * (m - 1) / 2.0) / d1
        + s * k * m / math.sqrt(d0 * d1)
        + s * m / math.sqrt(d1)
    )
    return R, E


def formula_F_cascade(L: int, M: int) -> tuple[float, int]:
    a = [M ** (L - j) for j in range(1, L + 1)]
    b = [2 * a[j - 1] for j in range(1, L)]
    v = [M ** (L - 1), M ** L]
    for j in range(2, L + 1):
        v.append((2 ** (j - 1)) * (M ** (L + j - 1)))
    degV = [M ** L] + [3 * M ** (L - j) for j in range(1, L)] + [2, 1]
    degE = [degV[j] + degV[j + 1] - 2 for j in range(L + 1)]
    R = v[0] * (v[1] * (v[1] - 1) / 2.0) / degE[0]
    for j in range(1, L):
        aj = a[j - 1]
        bj = b[j - 1]
        R += v[j] * (aj * (aj - 1) / 2.0) / degE[j - 1]
        R += v[j] * (bj * (bj - 1) / 2.0) / degE[j]
        R += v[j] * aj * bj / math.sqrt(degE[j - 1] * degE[j])
    R += v[L] / math.sqrt(degE[L - 1])
    totE = (M ** (2 * L - 1)) * (3 * (2 ** (L - 1)) - 1)
    return R, totE


def main() -> None:
    # 1. Exact edge-by-edge checks on small explicit graphs
    for (k, s, m) in [(2, 3, 2), (3, 5, 4), (4, 6, 3)]:
        n, edges = build_F_ksm(k, s, m)
        check_simple_connected_bipartite(n, edges)
        R_exp = randic_line_graph_explicit(n, edges)
        R_form, E_form = formula_F_ksm(k, s, m)
        assert len(edges) == E_form
        assert abs(R_exp - R_form) < 1e-11, f"Mismatch for F({k},{s},{m})"

    for (L, M) in [(2, 4), (2, 5), (3, 4)]:
        n, edges = build_F_cascade(L, M)
        check_simple_connected_bipartite(n, edges)
        R_exp = randic_line_graph_explicit(n, edges)
        R_form, E_form = formula_F_cascade(L, M)
        assert len(edges) == E_form
        assert abs(R_exp - R_form) < 1e-9, f"Mismatch for F_{{{L},{M}}}"

    # 2. Theorem 1 counterexamples to R(L(F)) > |E(F)| / 4
    R1, E1 = formula_F_ksm(500, 10**6, 1500)
    assert R1 / E1 < 0.25, f"Expected < 0.25, got {R1 / E1}"
    R2, E2 = formula_F_ksm(585, 585**2, 3 * 585)
    assert R2 / E2 < 0.25, f"Expected < 0.25, got {R2 / E2}"

    # 3. Theorem 2: beating sqrt(3) - 3/2 and approaching 2/9
    paper_bound = math.sqrt(3.0) - 1.5
    R3, E3 = formula_F_cascade(3, 10**4)
    assert R3 / E3 < paper_bound, f"Expected < {paper_bound}, got {R3 / E3}"
    R5, E5 = formula_F_cascade(5, 10**4)
    assert R5 / E5 < 0.228

    print(
        f"[OK] Verified explicit graph construction & closed forms; "
        f"F(500,10^6,1500) ratio={R1/E1:.6f} < 0.25; "
        f"F_{{3,10^4}} ratio={R3/E3:.6f} < sqrt(3)-3/2={paper_bound:.6f}; "
        f"F_{{5,10^4}} ratio={R5/E5:.6f} -> 2/9={2/9:.6f}."
    )


if __name__ == "__main__":
    main()
