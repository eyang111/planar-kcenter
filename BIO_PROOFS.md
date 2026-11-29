# Theoretical Analysis of Single-Cell Results

This would be section 5 of our paper, where we try to
explain the results from our single-cell experiments
using the geometric properties of our algorithms.

## Cell-Type Preservation

### Theorem 6 (Rare-type preservation under geometric separation)

TODO: Alexander's theorem and proof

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
