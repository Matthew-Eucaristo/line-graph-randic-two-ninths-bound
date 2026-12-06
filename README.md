# Simple-Graph Counterexamples and a $2/9$ Upper Bound for the Claw-Free Randic Problem (`arXiv:2612.04870`)

This repository settles the second question and improves the upper bound in the first question of **Problem 1 (`prob`)** from *A sharp lower bound for line graphs and counterexamples to two claw-free Randic conjectures* ([arXiv:2612.04870](https://arxiv.org/abs/2612.04870), December 2026).

## Main Results

Let $R(G) = \sum_{uv \in E(G)} (d_G(u) d_G(v))^{-1/2}$ be the Randic index of a graph $G$, and let $L(F)$ be the line graph of $F$.

1. **Disproof of Problem 1 (Part 2) for simple bipartite graphs (Theorem 1):**
   For integers $k, s, m \ge 2$, the 4-layer connected simple bipartite graph $F(k, s, m)$ on $k + s + 2sm$ vertices has $|E(F)| = s(k + 2m)$ edges and
   $$R(L(F(k, s, 3k))) < \frac{|E(F(k, s, 3k))|}{4}$$
   for all sufficiently large $k, s$ (explicitly, $k = 500, s = 10^6, m = 1500$ gives $R(L(F))/|E(F)| \approx 0.246299 < 1/4$; and $k \ge 577, s = k^2, m = 3k$ works analytically for all $k \ge 577$). In particular, the answer to *"Does $R(L(F)) > |E(F)|/4$ hold for every connected simple graph $F$ with at least two edges?"* is **no**.

2. **Improved upper bound $\inf R(G)/|V(G)| \le 2/9$ (Theorem 2):**
   For every $L \ge 2$ and $M \ge 4$, the $(L+2)$-layer connected simple bipartite cascade $F_{L, M}$ (built from $K_{M^{L-1}, M^L}$, explicit simple circulant biregular bipartite layers of branching ratio $2$, and a pendant matching) satisfies
   $$\lim_{M \to \infty} \frac{R(L(F_{L, M}))}{|E(F_{L, M})|} = \frac{2 \cdot 2^L - 1}{9 \cdot 2^L - 6} \xrightarrow{L \to \infty} \frac{2}{9} = 0.2222\ldots < \sqrt{3} - \frac{3}{2} \approx 0.23205.$$
   Since every line graph is claw-free, this strictly improves the upper bound $\sqrt{3} - 3/2$ of `arXiv:2612.04870` (Remark 1(b)) for both connected claw-free graphs and line graphs of connected simple bipartite graphs. Already at $L = 3, M = 10^4$, $R(L(F_{3, 10^4})) / |E(F_{3, 10^4})| \approx 0.231616 < \sqrt{3} - 3/2$.

## Open Scope

The exact value of $\inf R(G)/|V(G)|$ over all connected claw-free graphs (and over all line graphs of connected simple graphs) remains open; it now lies in $[0, 2/9]$.

## Files

- `proof.tex` — Complete self-contained analytic proof of Theorems 1 and 2.
- `verify.py` — Independent verifier: explicitly constructs small $F(k, s, m)$ and $F_{L, M}$ graphs and their line graphs edge-by-edge to confirm simplicity, connectedness, bipartiteness, and exact agreement with the closed-form Randic formulas, then checks the finite counterexample and $L=3,4,5$ bounds.
- `test_verify.py` — Unit tests (`python3 -W error -m unittest`).

## Usage

```bash
python3 -W error verify.py
python3 -W error -m unittest -v
```
