# Theoretical Analysis of Single-Cell Results

This would be section 5 of our paper, where we try to
explain the results from our single-cell experiments
using the geometric properties of our algorithms.

## Cell-Type Preservation

### Theorem 6 (Rare-type preservation under geometric separation)

**Theorem 6 (Rare-type margin bound vs. uniform sampling).**
Let $P \subset \mathbb{R}^D$ be a finite dataset of size $n$, and let $T \subseteq P$ be a nonempty cell type of size $m = |T|$ with $P \setminus T \neq \varnothing$. Define the deepest inter-type margin of $T$ by

$$
r_T = \max_{x \in T} \min_{y \in P \setminus T} \|x - y\|_2.
$$

1. *(Deterministic sufficient condition for valid covers.)* For any radius $d < r_T$, every valid $d$-cover $S \subseteq P$ contains at least one point of $T$ ($S \cap T \neq \varnothing$).
2. *(Exact miss probability for uniform sampling.)* Let $S_{\mathrm{unif}} \subseteq P$ be a uniform random subset of size $k$ drawn without replacement ($1 \le k \le n$). Then

$$
\Pr(S_{\mathrm{unif}} \cap T = \varnothing)
= \frac{\binom{n - m}{k}}{\binom{n}{k}}
= \prod_{j=0}^{k-1} \frac{n - m - j}{n - j},
$$

with $\binom{n - m}{k} = 0$ if $k > n - m$. In particular, whenever $k \le n/2$ and $m \le n/4$,

$$
e^{-4mk/n} \le \Pr(S_{\mathrm{unif}} \cap T = \varnothing) \le \left(1 - \frac{m}{n}\right)^k \le e^{-mk/n},
$$

so any rare cell type with $mk = O(n)$ is missed by uniform sampling with constant probability $\Omega(1)$, regardless of its geometric separation $r_T$.

**Proof:**
(1) Let $x^* \in T$ be a point attaining $r_T$, so $\|x^* - y\|_2 \ge r_T$ for all $y \in P \setminus T$. Since $S$ is a $d$-cover, some point $c \in S$ must satisfy $\|x^* - c\|_2 \le d < r_T$. Hence $c$ cannot lie in $P \setminus T$, and since $c \in S \subseteq P$ we must have $c \in T$. Therefore, $S \cap T \neq \varnothing$.

(2) All of the $\binom{n}{k}$ possible $k$-sets are equally likely to be chosen, and there are $\binom{n - m}{k}$ ways to choose a subset avoiding $T$, giving the exact formula above. For $0 \le j \le k - 1$, we have $\frac{n - m - j}{n - j} = 1 - \frac{m}{n - j} \le 1 - \frac{m}{n}$, from which the first upper bound follows; the second upper bound is obtained using the standard fact that $1 + x \le e^x$ for all $x \in \mathbb{R}$. To obtain the lower bound, when $k \le n/2$ we have $n - j > n/2$ for all $0 \le j \le k - 1$ and so $\frac{m}{n - j} < \frac{2m}{n}$. Since we assume that $m \le n/4$, this means that $\frac{2m}{n} \le \frac{1}{2}$, and applying the elementary inequality $1 - u \ge e^{-2u}$ on $[0, 1/2]$ term by term completes the proof. $\square$

**Remark.** Part (1) requires no assumptions about the distribution or the geometry of the disks, no minimum size requirement on $T$, and holds for any $d$-cover (`CLUSTERFUCKS-L`, `CLUSTERFUCKS-AM`, `CLUSTERFUCKS-W`, `centroid`, `Hopper`, etc.). At a fixed sketch size $k$, any covering algorithm with smaller covering radius $d$ satisfies the sufficient condition $d < r_T$ for more rare populations. Theorems 6 and 7 together provide an explanation as to why geometric covers preserve rare populations which would be missed with uniform sampling.

## CLUSTERFUCKS-AM: Sketching Separated Cell Populations

**Theorem 7 (CLUSTERFUCKS-AM achieves perfect macro recall on separated random disks).**
Suppose each disk in Theorem 4 represents a distinct cell type.
Then CLUSTERFUCKS-AM with offset $d$ achieves perfect macro
recall under 1-NN classification of held-out cells using
exactly one representative per cell type w.h.p. as $n\to\infty$.

**Proof:**
By Theorem 4, AM selects exactly one center per disk and covers
all training points with radius $d$ w.h.p.

Since the training samples become arbitrarily dense w.h.p.,
every held-out point is within distance $d+\epsilon$ of its
own representative for any fixed $\epsilon>0$.

Since the gaps between disks are fixed and strictly greater
than $d$, we can choose $\epsilon$ small enough that every
held-out point is closer to its own representative than to
any representative of another cell type.

Therefore, every held-out cell is correctly classified by
1-NN, giving perfect macro recall w.h.p. $\square$


## Comparison with Uniform Random Sampling

TODO: Show that AM can achieve higher expected macro recall
at the same sketch budget by preserving rare cell types.

## Comparison with Gonzalez/Hopper

TODO: Show that AM can achieve higher expected macro recall
at the same sketch budget, even when both algorithms
preserve every cell type.
