# Theoretical Analysis
This would be section 2 of our paper, where we analyze the algorithms we introduce in section 1!

## Approximation guarantee
**Theorem 1 (Approximation guarantee).**
All our algorithms preserve the standard 2-approximation
guarantee for the $k$-center problem.

**Proof:**
Since we always select an uncovered point as the next
center, any two selected centers are at distance greater
than $d$, so no disk of radius $d/2$ can contain two
selected centers.

Therefore, we select at most $\mathrm{OPT}(d/2)$ centers,
where $\mathrm{OPT}(r)$ is the minimum number of centers
needed to cover all points with radius $r$.

In particular, if $r^*$ is the optimal radius for a given
$k$, running any of our algorithms with $d=2r^*$ gives a
cover with at most $k$ centers. Therefore, the standard 2-approximation guarantee applies to all the CLUSTERFUCKS and Centroid variants. $\square$

## CLUSTERFUCKS-AM: Optimality on Random Disks

**Theorem 2 (Asymptotic optimality on a random disk).**
Suppose we have $n$ points sampled independently and
uniformly from a disk of radius $R$, where $R<d<2R$
and $R$ and $d$ are fixed.

CLUSTERFUCKS-AM with offset $d$ and

$$
\delta=2d\sqrt{\frac{\log n}{n}}
$$

covers the entire set of points using exactly one
center w.h.p. as $n\to\infty$.

### The good circle

Without loss of generality, assume the disk is centered
at the origin. Let $P$ be the set of sampled points.

Since our points lie within distance $R$ of the origin,
any center within distance $d-R$ of the origin can cover
the entire disk. We call this region the good circle:

$$
G=B(0,d-R).
$$

Indeed, for any $c\in G$ and $u\in P$,

$$
\|u-c\|\leq\|u\|+\|c\|
\leq R+(d-R)=d.
$$

Now let $p=(x,y)$ be the leftmost point. AM shifts $p$
to the right by $d$ to obtain the target $q=(x+d,y)$
and considers all candidates in the delta circle

$$
Q=B(q,\delta).
$$

Since AM chooses the candidate that covers the most
points, we just need one sampled point in $G\cap Q$.

### Making the circles intersect

Ideally, if the leftmost point were exactly $(-R,0)$,
then our target would be $(d-R,0)$, which lies on the
boundary of the good circle.

As $n$ increases, we expect the leftmost point to get
closer to $(-R,0)$. However, the delta circle is also
shrinking, so we need to make sure that the target
approaches the good circle fast enough.

Instead of bounding the distance between $p$ and
$(-R,0)$, we cut off a small cap of width $h$ on the
left side of the disk:

$$
S=\{(x,y)\in B(0,R):x\leq -R+h\}.
$$

If any sampled point lies in this cap, then the leftmost
point must also lie in the cap.

We want to choose $h$ such that shifting any point in
the cap to the right by $d$ gives us a target within
distance $\delta/2$ of the good circle.

For any $p=(x,y)\in S$,

$$
\begin{aligned}
\|q\|^2
&=(x+d)^2+y^2\\
&=x^2+y^2+2dx+d^2\\
&\leq R^2+2d(-R+h)+d^2\\
&=(d-R)^2+2dh.
\end{aligned}
$$

Since we want $\|q\|\leq d-R+\delta/2$, it suffices
to have

$$
(d-R)^2+2dh
\leq
\left(d-R+\frac{\delta}{2}\right)^2.
$$

Expanding and canceling $(d-R)^2$ gives

$$
2dh\leq(d-R)\delta+\frac{\delta^2}{4}.
$$

We can ignore the positive quadratic term and simply
choose

$$
h=\frac{d-R}{2d}\delta.
$$

With this choice of $h$, any point in the cap gives us

$$
\operatorname{dist}(q,G)\leq\frac{\delta}{2}.
$$

Thus, if the cap contains a sampled point, the delta
circle must intersect the good circle.

### Is the cap large enough?

We now need to show that the cap is not so small that
it is unlikely to contain any sampled points.

Since $R$ and $d$ are fixed, our cap has width

$$
h=\Theta(\delta).
$$

The cap has width $h$ and contains a rectangle of
width $h/2$ and height $\Theta(\sqrt h)$. Thus,

$$
|S|=\Omega(h^{3/2})
=\Omega(\delta^{3/2}).
$$

The probability that none of our $n$ points land in
the cap is

$$
\begin{aligned}
\Pr(P\cap S=\varnothing)
&=\left(1-\frac{|S|}{\pi R^2}\right)^n\\
&\leq e^{-n|S|/(\pi R^2)}\\
&\leq e^{-\Omega(n\delta^{3/2})}.
\end{aligned}
$$

Plugging in our choice of $\delta$,

$$
n\delta^{3/2}
=\Theta\left(n^{1/4}(\log n)^{3/4}\right)
\to\infty.
$$

Hence, the probability that the cap is empty tends
to zero. Therefore, the leftmost point lies in the
cap w.h.p., which means that

$$
\operatorname{dist}(q,G)\leq\frac{\delta}{2}
$$

w.h.p.

### Is the intersection large enough?

So far, we know that the two circles intersect w.h.p.
However, this does not necessarily mean that there
is a sampled point in their intersection.

Fortunately, since $q$ is at most $\delta/2$ away from
the good circle, we can fit a smaller circle of radius
$\delta/4$ inside their intersection.

To see this, move from $q$ toward the origin by
$3\delta/4$ and call the resulting point $s$.
Since $\|q\|\geq d-R>0$ and $\delta\to 0$, this is
well-defined for sufficiently large $n$. By the triangle inequality,

$$
B(s,\delta/4)\subseteq G\cap Q
$$

Therefore,

$$
|G\cap Q|\geq\frac{\pi\delta^2}{16}
=\Omega(\delta^2).
$$

Since the delta circle depends on the leftmost point,
we condition on the location of $p$. The remaining
$n-1$ points are independently and uniformly distributed
over the portion of the original disk to the right
of $p$.

When $p$ lies in the cap, this portion contains the
entire good circle for sufficiently large $n$.
Its area is at most $\pi R^2$, so the probability
that a remaining point lands in the intersection
is at least

$$
\frac{|G\cap Q|}{\pi R^2}
\geq\frac{\delta^2}{16R^2}.
$$

Therefore, conditioned on any $p\in S$, the probability
that none of the remaining points land in the
intersection is at most

$$
\begin{aligned}
\left(1-\frac{\delta^2}{16R^2}\right)^{n-1}
&\leq e^{-(n-1)\delta^2/(16R^2)}\\
&=n^{-\Omega(1)},
\end{aligned}
$$

since $n\delta^2=4d^2\log n$.

Since the leftmost point lies in the cap w.h.p.,
the intersection also contains a sampled point w.h.p.

### Conclusion

We have shown that

$$
P\cap G\cap Q\neq\varnothing
$$

w.h.p. as $n\to\infty$.

Thus, at least one of AM's candidates covers the entire
cluster. Since AM chooses the candidate that covers
the most points, it covers all points in one iteration.

Therefore, CLUSTERFUCKS-AM with offset $d$ converges
to the optimal one-center solution w.h.p. for any
fixed $R<d<2R$.

## CLUSTERFUCKS-AM: Runtime Analysis

The reason we chose an adaptive $\delta$ was to reduce
the number of candidates we need to evaluate without
sacrificing optimality. We now show that our choice of
$\delta$ achieves this.

**Lemma 1 (Candidate count).**
Under the assumptions of Theorem 2, CLUSTERFUCKS-AM
considers $O(\log n)$ candidate centers in its first
iteration w.h.p.

Recall that

$$
\delta=2d\sqrt{\frac{\log n}{n}}.
$$

The area of the delta circle is

$$
|Q|=\pi\delta^2
=4\pi d^2\frac{\log n}{n}.
$$

As in Theorem 2, condition on the location of the
leftmost point $p$. Since $p$ lies in the cap w.h.p.,
the region to its right has area at least $\pi R^2/2$
for sufficiently large $n$.

The remaining $n-1$ points are independently and
uniformly distributed over this region. Let $X$ be
the number of these points in $Q$. Then

$$
\mathbb{E}[X\mid p]
\leq\frac{2n\delta^2}{R^2}
=\frac{8d^2}{R^2}\log n
=O(\log n).
$$

By a Chernoff bound, conditioned on any $p$ in the
cap, $X=O(\log n)$ w.h.p. Since $p$ lies in the cap
w.h.p., AM considers $O(\log n)$ candidates w.h.p.
The possible fallback to $p$ adds at most one
candidate. $\square$

**Theorem 3 (Runtime).**
Under the assumptions of Theorem 2, CLUSTERFUCKS-AM
runs in $O(n\log n)$ time w.h.p. using linear scans
for candidate retrieval and coverage evaluation.

By Theorem 2, AM terminates after one iteration w.h.p.
By Lemma 1, AM considers $O(\log n)$ candidates in
that iteration w.h.p.

Finding the leftmost point and retrieving the candidates
takes $O(n)$ time. Evaluating the coverage of each
candidate also takes $O(n)$ time. Therefore, the total
runtime is

$$
O(n)+O(\log n)\cdot O(n)=O(n\log n)
$$

w.h.p. $\square$

Thus, by shrinking the delta circle as $n$ increases,
we reduce the number of candidate centers we need to
evaluate while still finding an optimal solution w.h.p.
on uniformly sampled disks.


## CLUSTERFUCKS-AM: Optimality on Multiple Separated Disks

**Theorem 4 (Asymptotic optimality on separated random disks).**
Suppose we have $m$ disks $D_1,\ldots,D_m$ with fixed radii $R_1,\ldots,R_m$, where $\frac{d}{2}<R_i<d$ for every $i$, and the distance between any two disks is strictly greater than $d$.

Each disk $D_i$ contains $n_i$ points sampled independently and uniformly, where $n=\sum_{i=1}^m n_i$ and $n_i=\Theta(n)$ for every $i$.

For fixed $m$ and $d$, CLUSTERFUCKS-AM with offset $d$ and

$$
\delta=2d\sqrt{\frac{\log n}{n}}
$$

covers all points using exactly $m$ centers w.h.p. as $n\to\infty$, attaining the optimal solution.

**Proof:**
Since the gaps between disks are fixed and strictly
greater than $d$ and $\delta\to 0$, shifting the leftmost
point by $d$ and searching within radius $\delta$ cannot
reach another disk for sufficiently large $n$.

Furthermore, selecting a center in one disk cannot
cover any points in another disk since the gaps are
greater than $d$. Thus, as long as AM removes an entire
disk per iteration, each remaining disk can be treated
independently.

The only difference from Theorem 2 is that $\delta$
depends on the total number of points $n$, rather than
the number of points $n_i$ in each disk. However, since
$n_i=\Theta(n)$, we still have

$$
n_i\delta^{3/2}\to\infty
\qquad\text{and}\qquad
n_i\delta^2\to\infty.
$$

Therefore, both probability arguments from Theorem 2
still hold for each individual disk.

Let $E_i$ be the event that AM covers disk $D_i$ in
one iteration when processed in isolation using the
global $\delta$. By the above argument,

$$
\Pr(E_i^c)=o(1).
$$

Since $m$ is fixed, by a union bound,

$$
\Pr\left(\bigcup_{i=1}^m E_i^c\right)
\leq\sum_{i=1}^m\Pr(E_i^c)
=o(1).
$$

Thus, w.h.p., all $E_i$ hold, so AM removes exactly
one disk per iteration and terminates after $m$ iterations.

Since no input center can cover points from two
different disks, any valid cover requires at least
$m$ centers. Therefore, AM attains the optimal
solution w.h.p. $\square$

## CLUSTERFUCKS-AM: Asymptotic Separation from Gonzalez

**Theorem 5 (Gonzalez gets clusterfucked fourfold on exponentially spaced disks).**
Suppose we have $m$ disks of radius $R$ arranged horizontally,
with consecutive center-to-center distances $5R,10R,20R,\ldots$,
under the assumptions of Theorem 4.

Then w.h.p. as $n\to\infty$, CLUSTERFUCKS-AM with offset $d$
uses exactly $m$ centers (OPT), while Gonzalez uses at least
$4m-3$ centers if $R<d<\sqrt{2}R$, and at least $2m-1$ centers
if $\sqrt{2}R<d<2R$.

**Proof:**
By Theorem 4, AM uses exactly $m$ centers w.h.p.
It remains to analyze Gonzalez.

Since the minimum distance between points in different disks
is $3R>2R$, Gonzalez selects one center from each disk before
selecting a second center from any disk.

Consider any disk $D_i$ other than the disk containing the
initial center. By our exponential spacing, the distances
from the origin of $D_i$ to the origins of any two other
disks differ by at least $5R$. Since moving the endpoints
within their respective disks changes each distance by at
most $2R$, all points in $D_i$ have the same nearest existing
center when Gonzalez first visits $D_i$. Thus, the first
center $c_1$ selected in $D_i$ maximizes its distance from
a single external center.

For any fixed $\epsilon>0$, we can partition each disk into
finitely many regions of positive area and diameter at most
$\epsilon$. By a union bound, every region contains a sampled
point w.h.p. as $n\to\infty$. Thus, the sample becomes
arbitrarily dense w.h.p.

As the sample becomes dense, $c_1$ approaches the boundary
of $D_i$. Once $c_1$ is selected, centers in other disks
are irrelevant, since every point in $D_i$ is within $2R$
of $c_1$ and at least $3R$ from any external center.
Therefore, the second center $c_2$ maximizes its distance
from $c_1$ and approaches the opposite boundary point.
Since $d<2R$, Gonzalez needs at least two centers in $D_i$.

Now suppose $d<\sqrt{2}R$. Consider the limiting configuration,
where w.l.o.g.,

$$
c_1=(-R,0),\qquad c_2=(R,0).
$$

Both $p=(0,R)$ and $q=(0,-R)$ are uncovered since their
distances from both centers are $\sqrt{2}R>d$.

Let $c_3=(x,y)$ be the third center selected in $D_i$.
W.l.o.g., assume $y\geq 0$. Since $c_3$ must be uncovered
before its selection, in the limit we have

$$
(R-|x|)^2+y^2
=\min\{\|c_3-c_1\|^2,\|c_3-c_2\|^2\}
\geq d^2.
$$

Since $|x|\leq R$ and $d>R$,

$$
y\geq\sqrt{d^2-R^2}>0.
$$

Therefore,

$$
\begin{aligned}
\|c_3-q\|^2
&=x^2+y^2+R^2+2Ry\\
&\geq d^2+2R\sqrt{d^2-R^2}\\
&>d^2.
\end{aligned}
$$

Thus, $q$ remains uncovered. Similarly, if $y<0$, then
$p$ remains uncovered. Hence, regardless of which uncovered
point Gonzalez selects as its third center, it needs at
least four centers.

These lower bounds also hold for sufficiently dense samples.
Otherwise, there would exist a sequence of increasingly dense
samples covered by fewer centers than the respective lower
bound. By compactness, we can pass to a subsequence on which
the selected centers and the nearest external center converge.
By continuity and density, the limiting farthest-point
selections are farthest points of the continuous disk, and
the limiting centers must cover the entire disk. However,
our argument above shows that a point remains uncovered by
a strictly positive margin, a contradiction.

Therefore, w.h.p., Gonzalez needs at least four centers in
every noninitial disk if $R<d<\sqrt{2}R$, and at least two
if $\sqrt{2}R<d<2R$.

Since $m$ is fixed and the initial disk needs at least one
center, by a union bound, Gonzalez uses at least
$4(m-1)+1=4m-3$ centers in the first case and at least
$2(m-1)+1=2m-1$ centers in the second case w.h.p.
$\square$

**Corollary.**
For $R<d<\sqrt{2}R$, Gonzalez uses at least

$$
\frac{4m-3}{m}=4-\frac{3}{m}
$$

times as many centers as CLUSTERFUCKS-AM w.h.p.
By choosing $m$ sufficiently large and then taking $n\to\infty$,
we can make this lower bound arbitrarily close to four.
