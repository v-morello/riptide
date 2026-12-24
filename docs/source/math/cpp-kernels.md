# Miscellaneous C++ kernel notes

This note records implementation details for real-valued downsampling and FFA
period cutoffs. For the boxcar-filter height and baseline, see
[S/N normalisation](snr-normalisation.md).

## Real-valued downsampling

Let an input time series contain $N$ samples, and let $f>1$ be the
downsampling factor. The output contains

$$
n = \left\lfloor \frac{N}{f} \right\rfloor
$$

samples. Output sample $k$, for $0 \le k < n$, covers the input-coordinate
interval $[kf, (k+1)f)$. Input sample $i$ covers $[i, i+1)$, so the
associated input index range is defined by

$$
i_{\min} = \lfloor kf \rfloor,
\qquad
i_{\max} = \min\!\left(\lfloor (k+1)f \rfloor, N-1\right).
$$

**Clipping $i_{\max}$ to $N - 1$ is necessary to avoid an out-of-bounds access when $f$ divides $N$.**
The first and last samples have overlap weights

$$
w_{\min} = i_{\min} + 1 - kf,
\qquad
w_{\max} = (k+1)f - i_{\max},
$$

and samples strictly between them have weight 1. An integral right edge inside
the input can leave the last candidate with weight 0; this is harmless and
keeps the index calculation uniform.

## FFA shifts below a period limit

Consider an FFA transform with $m$ rows and a base trial period of $b$ time
samples. Let $\tau$ be the sampling interval. As derived in the paper, the
trial period associated with shift / output row index $s$ is

$$
P_s = \frac{\tau b^2}{b - s/(m-1)}.
$$

There is an edge case for $m = 1$ that we treat below.
For the last row $s = m - 1$, this exceeds the base period $b + 1$ of the next
FFA transform, which means some of the last few rows may be redundant trials
that should be ignored. Considering a maximum trial period $P_{\max}$, and
rewriting the above to express $s$ as a function of $P_s$, define

$$
x = b(m-1)\left(1 - \frac{b\tau}{P_{\max}}\right);
$$

the first shift whose period is equal to or greater than $P_{\max}$ is
$\lceil x\rceil$. For the common case $P_{\max}=(b+1)\tau$, this
reduces to

$$
x = \frac{b(m-1)}{b+1}.
$$

The code therefore only considers the first $n_{\mathrm{eval}}$ rows defined as

$$
n_{\mathrm{eval}} = \min\!\left(m, \lceil x\rceil\right).
$$

For a trivial $m = 1$ FFA transform, the sole row is valid if $P_{\max} > b\tau$.
