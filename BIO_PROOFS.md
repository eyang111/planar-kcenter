# Theoretical Analysis of Single-Cell Results

This would be section 5 of our paper, where we try to
explain the results from our single-cell experiments
using the geometric properties of our algorithms.

## Cell-Type Preservation

Why are geometric covering algorithms able to preserve rare
cell types without knowing anything about biology?
Unlike uniform sampling, geometric covering depends on
where the points are rather than how many points belong
to each cell type.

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

TODO: Rewrite Theorem 6 into the Rare-type margin bound, and move the uniform miss probability into Lemma 2.

## Uniform Sampling Misses Rare Cell Types

Unlike geometric covering, uniform sampling does not take the spatial distribution of the points into account. We now show that even a well-separated cell type can be missed with constant probability if it is sufficiently rare.

**Lemma 2 (Uniform sampling miss probability).**
Suppose we have $n$ points, of which $m$ belong to cell type $T$. Let $S$ be a uniform random sample of $k$ distinct points, where $1\leq k\leq n$.

Then the probability of missing $T$ is

$$
\Pr(S\cap T=\varnothing)
=\frac{\binom{n-m}{k}}{\binom{n}{k}}.
$$

If $k\leq n/2$ and $m\leq n/4$, then

$$
\Pr(S\cap T=\varnothing)\geq e^{-4mk/n}.
$$

In particular, if $mk=O(n)$ under these assumptions, uniform sampling misses $T$ with probability $\Omega(1)$.

**Proof:**
There are $\binom{n}{k}$ possible ways to select $k$ points, of which $\binom{n-m}{k}$ contain no points from $T$. This gives the exact probability, where $\binom{n-m}{k}=0$ if $k>n-m$.

To obtain the lower bound, we rewrite the probability as

$$
\Pr(S\cap T=\varnothing)
=\prod_{j=0}^{k-1}\left(1-\frac{m}{n-j}\right).
$$

Since $k\leq n/2$, the fraction of remaining points belonging to $T$, conditioned on missing $T$ so far, can at most double during sampling. Furthermore, since $m\leq n/4$, we have $2m/n\leq 1/2$.

Using $1-x\geq e^{-2x}$ for $0\leq x\leq 1/2$, we obtain

$$
\Pr(S\cap T=\varnothing)
\geq\left(1-\frac{2m}{n}\right)^k
\geq e^{-4mk/n}.
$$

Thus, if $mk=O(n)$, the probability of missing $T$ is bounded below by a positive constant. $\square$

Note that $mk/n$ is the expected number of points from $T$ in a uniform random sample. Therefore, under the assumptions above, even if we increase the dataset size, uniform sampling can still miss a cell type with nonvanishing probability if the expected number of sampled points from that type remains bounded.


## Optimally Clusterfucking Cells with CLUSTERFUCKS-AM

We now return to the separated random disk model from Theorem 4, where each disk represents a distinct cell type. Under this model, we show that CLUSTERFUCKS-AM achieves both geometric and biological optimality without using cell-type labels during representative selection.

As in our experiments, we select representatives from the training set and evaluate macro recall using $1$-NN classification on held-out cells. Let $n$ be the number of training points, and assume every cell type is present in the held-out set. For fixed-budget comparisons with $k=m$, we retain only the first $m$ representatives if AM selects more than $m$.

**Theorem 7 (CLUSTERFUCKS-AM achieves perfect macro recall on separated random disks).**
Suppose each disk in Theorem 4 represents a distinct cell type. Then CLUSTERFUCKS-AM with offset $d$ achieves perfect macro recall under $1$-NN classification of held-out cells using exactly one representative per cell type w.h.p. as $n\to\infty$.

**Proof:**
By Theorem 4, AM selects exactly one center per disk and covers all training points with radius $d$ w.h.p.

Since the training samples become arbitrarily dense w.h.p., every held-out point is within distance $d+\epsilon$ of its own representative for any fixed $\epsilon>0$.

Since the gaps between disks are fixed and strictly greater than $d$, we can choose $\epsilon$ small enough that every held-out point is closer to its own representative than to any representative of another cell type.

Therefore, every held-out cell is correctly classified by $1$-NN, giving perfect macro recall w.h.p. $\square$


### Asymptotic Separation from Uniform Sampling in Macro Recall

We now show that AM achieves higher expected macro recall than uniform sampling at the same sketch budget, regardless of the relative sizes of the cell populations.

**Theorem 8 (Uniform sampling gets asymptotically clusterfucked on separated random disks).**
Under the separated random disk model from Theorem 7, with $m\geq 2$ cell types and sketch budget $k=m$, CLUSTERFUCKS-AM achieves a constant asymptotic advantage in expected macro recall over uniform sampling, i.e., as $n\to\infty$,

$$
\mathbb{E}[\mathrm{MR}_{\mathrm{AM}}]
-\mathbb{E}[\mathrm{MR}_{\mathrm{unif}}]
\geq\left(1-\frac{1}{m}\right)^m-o(1)
=\Omega(1).
$$

**Proof:**
By Theorem 7, AM achieves perfect macro recall using exactly $m$ representatives w.h.p. Thus, $\mathbb{E}[\mathrm{MR}_{\mathrm{AM}}]=1-o(1)$.

By Lemma 2, the probability that uniform sampling misses cell type $i$ is

$$
p_i=\frac{\binom{n-n_i}{m}}{\binom{n}{m}}=\left(1-\frac{n_i}{n}\right)^m+o(1),
$$

since $m$ is fixed as $n\to\infty$.

If uniform sampling misses a cell type, its recall for that type is zero. By linearity of expectation,

$$
\mathbb{E}[\mathrm{MR}_{\mathrm{unif}}]\leq 1-\frac{1}{m}\sum_{i=1}^m p_i.
$$

Since $f(x)=(1-x)^m$ is convex on $[0,1]$, the average of the function values is at least the function evaluated at the average (Jensen's inequality). Therefore,

$$
\frac{1}{m}\sum_{i=1}^m\left(1-\frac{n_i}{n}\right)^m
\geq\left(1-\frac{1}{m}\sum_{i=1}^m\frac{n_i}{n}\right)^m
=\left(1-\frac{1}{m}\right)^m.
$$

In other words, the expected fraction of missing cell types under uniform sampling is asymptotically minimized when all cell populations are equally sized. Therefore,

$$
\mathbb{E}[\mathrm{MR}_{\mathrm{AM}}]-\mathbb{E}[\mathrm{MR}_{\mathrm{unif}}]
\geq\left(1-\frac{1}{m}\right)^m-o(1)=\Omega(1).
$$

$\square$


## Asymptotic Separation from Gonzalez/Hopper in Macro Recall

TODO: Show that AM can achieve higher expected macro recall
at the same sketch budget, even when both algorithms
preserve every cell type.
