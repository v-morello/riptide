# S/N normalisation for non-integer downsampling

`riptide` internally uses iterative downsampling by *non-integer* factors to maintain nearly uniform duty-cycle resolution across a wide pulse-period search range. While convenient and computationally efficient, this has some surprising effects on the noise statistics of the downsampled time series, and not all of them were addressed in the original paper or the code as of v0.2.7.

Scott Ransom found some [long-standing issues](https://github.com/v-morello/riptide/issues/14) while working with Claude on a Fourier-domain equivalent of an FFA search. Incorrect data normalisation can overestimate S/N by up to 22% in rare cases. This document explains the correct approach for future reference.

## Context and problem statement

Consider a noisy time series where the noise components in every bin are normally distributed with zero mean and variance $\sigma^2$, and are uncorrelated with each other. Downsampling by an integer factor $k$ consists of summing consecutive blocks of $k$ samples. The output remains zero-mean, normally distributed, and uncorrelated, but its noise variance becomes $k\sigma^2$.

It is possible to perform the same process using a **non-integer** downsampling factor $f$. Appendix A of [the reference paper](https://arxiv.org/abs/2004.03701) provides a visual illustration and shows that, as long as $f$ is "distant enough" from a rational number, the average output noise variance is $(f - 1/3)\sigma^2$. However, two things were not addressed:
- The non-integer downsampling process introduces noise covariance between consecutive output bins, which propagates to folded profiles and biases the S/N statistics to higher values *in a way that is pulse-width-trial dependent*. This is the more important point.
- The interesting case of downsampling factors that are small-denominator rational fractions.

To quote the paper:

> It is interesting to note that if $f$ is a rational number with a small denominator, $\phi$ cycles through a small set of rational values and the above is not quite correct; we neglect that edge case in riptide

It may have been a strategic mistake to treat the general real-valued downsampling-factor case as primary and the rational case as a secondary edge case. Here we will do the opposite: solve the rational case and use it to approximate the real-valued case whenever possible. We'll also explicitly derive S/N formulas along the way.

## Average downsampled statistics for a rational factor

Consider a downsampling factor $f = p/q > 1$, where $p$ and $q$ are coprime integers. The left edge of the summation window starts at phase $\phi = 0$, and the right edge at $\phi + p/q$. Both phases then increase by $p/q$ to produce the next output sample. Because $p$ and $q$ are coprime, the left edge visits each of the $q$ possible phases $\{0, 1/q, 2/q, \ldots, (q-1)/q\}$ exactly once, in some order, then returns to $\phi = 0$ and starts a new cycle.

These $q$ possible phases form lattice points, as illustrated below for a factor $f = 7/5$:

```
+------------------------+------------------------+------------------------+
|      Input sample      |                        |                        |
|          x[0]          |          x[1]          |          x[2]          |
|                        |                        |                        |
O----O----O----O----O----+----+----X----X----X----X----X----+----+----+----+
0   1/5  2/5  3/5  4/5            2/5  3/5  4/5   0   1/5
```

The `O` and `X` symbols mark the left and right window-edge lattice points, respectively; their phases within the corresponding input sample are annotated. For each window phase $\phi$, the output sample is made up of:
- a partially weighted input sample at the left edge, with weight $W_l$
- a partially weighted input sample at the right edge, with weight $W_r$
- $m$ fully weighted input samples in between

These contributions always add to $f = p/q$. By convention, partial weights lie in $[0, 1)$: a weight of zero means there is no partial sample at that edge, and any fully weighted sample is counted in $m$. In particular, $W_l = 0$ for $\phi = 0$.

### Variance

The noise variance of the output sample is $V(\phi) = \sigma^2 (W_l^2 + W_r^2 + m)$. We are interested in the **average** noise variance across all $q$ possible phases, so we need only average the $V(\phi)$ values over those phases. The order of the phase cycle is therefore irrelevant.

Write the Euclidean division of $p$ by $q$ as $p = kq + r$. Note that:
- Both $W_l$ and $W_r$ take each value in $\{0, 1/q, 2/q, \ldots, (q-1)/q\}$ exactly once, so their squares have the same sum over all $q$ phases.
- The number of fully weighted samples, $m$, takes the value $k$ exactly $r + 1$ times and the value $k - 1$ exactly $q - r - 1$ times.

Tedious but straightforward algebra then gives the following average noise variance:

$$
\bar{V} = \sigma^2 \left( f - \frac{1}{3} + \frac{1}{3q^2} \right)
$$

### 1-lag Covariance

Two consecutive output samples usually share contributions from one input sample, which introduces covariance. Let $X_n$ denote the input samples and $Y_n$ the output samples. Each $Y_n$ is a weighted sum of the $X_n$:

$$
Y_n = \sum_{i=0}^{N-1} a_i X_i,
$$

where $N$ is the length of the input time series. We can write $Y_{n+1}$ the same way, with different weights $b_i$:

$$
Y_{n+1} = \sum_{i=0}^{N-1} b_i X_i
$$

The covariance between the two output samples is:

$$
\mathrm{Cov}(Y_n, Y_{n+1}) = \sum_{i=0}^{N-1} \sum_{j=0}^{N-1} a_i b_j \mathrm{Cov}(X_i, X_j)
$$

$\mathrm{Cov}(X_i, X_j)$ is zero for $i \ne j$ and $\sigma^2$ for $i = j$. Since almost all weights are zero, only one term in the double sum is nonzero: the one corresponding to the shared input sample. Let $w$ be that sample's weight in $Y_n$; its weight in $Y_{n+1}$ is $1 - w$, so:

$$
\mathrm{Cov}(Y_n, Y_{n+1}) = \sigma^2 w (1 - w)
$$

We can now compute the average covariance across all $q$ phases, noting that $w$ cycles through the values in $\{0, 1/q, 2/q, \ldots, (q-1)/q\}$:

$$
\bar{C_1} = \sigma^2 \left( \frac{1}{6} - \frac{1}{6q^2} \right)
$$

### The real-valued case

In practice, any floating-point number is a rational number with a potentially large denominator. A near-irrational number therefore corresponds to a large value of $q$, leading to what we will call the "continuum approximations" below. The first appears in the original paper and was historically used in the code, while the 1-lag covariance was ignored:

$$
\bar{V} \approx \sigma^2 \left( f - \frac{1}{3} \right), \quad \bar{C_1} \approx \frac{\sigma^2}{6}
$$

The continuum approximations would almost always be valid if downsampling factors were chosen randomly. In a practical `riptide` pipeline run, however, they are powers of the ratio `bins_max / bins_min`, which can realistically be a small-denominator fraction. Given a floating-point value $f$, we therefore need a rule to choose between the continuum and rational formulas. Throughout, we assume the number of output samples satisfies $N_\mathrm{out} \gg q$, so the phase cycle is completed many times.

Proposed method:
- Find the irreducible fraction $p/q$ closest to $f$, subject to $q \le q_\mathrm{max}$ (a large preset cap, e.g. $1000$). Python's standard `Fraction(f).limit_denominator(DENOM_MAX)` algorithm provides one option; here, we'll use a C/C++ implementation.
- Accept $p/q$ only if it is (almost) the true value of $f$, meaning the phase drift stays well below the lattice spacing $1/q$ over the whole run: $N_\mathrm{out}\, q\, |f - p/q| \ll 1$. If so, use the rational formulas.
- Otherwise, use the continuum approximations. For example, the closest fraction to $f = 1.5001$ with $q \le 1000$ is $3/2$, but the phase drifts by about $10^{-4}$ cycles per output sample, so it equidistributes and the continuum formulas are appropriate.

Note that a similar check already exists in riptide v0.2.7 to decide whether $f$ is "close enough" to an integer -- [see related discussion in issue #13](https://github.com/v-morello/riptide/issues/13). This is an extension of that check.

## S/N calculation revisited

S/N calculation relies on convolving folded profiles with matched filters or pulse templates, which are normalised to zero mean and unit square sum; this normalisation is justified in the paper. Here we derive the noise variance in folded-profile bins. Assume we start with a time series of uncorrelated Gaussian noise, downsample it by a factor $f = p/q$, and then fold it at various trial periods using the FFA. Consider one such folded profile with bins $n_i$. Each S/N trial is the scalar product of a pulse template $t_i$ with $n_i$, where $t_i$ depends on trial phase and trial width. One such trial can be written as:

$$
S = \sum_i t_i n_i
$$

Its noise variance is:

$$
\mathrm{Var}(S) = \sum_i \sum_j t_i t_j \mathrm{Cov}(n_i, n_j)
$$

Let $m$ be the number of pulse periods accumulated into the folded profile. Then $\mathrm{Cov}(n_i, n_i) = m\bar{V}$ and $\mathrm{Cov}(n_i, n_{i+1}) = m\bar{C_1}$, with the latter relation understood circularly, modulo the number of bins. All other covariances are zero. Since each 1-lag covariance appears twice in the double sum, we can write:

$$
\mathrm{Var}(S) = m \bar{V} \sum_i t_i^2  + 2 m \bar{C_1} \sum_i t_i t_{i+1},
$$

The first sum is $1$ by definition of the template normalisation, and the second sum is the lag-1 circular autocovariance of the template, which we denote by $A_1$. Thus:

$$
\mathrm{Var}(S) = m \bar{V} + 2 m \bar{C_1} A_1,
$$

The square root of this variance is the proper normalisation factor when computing S/N. `riptide` uses top-hat matched filters with various widths. Let $w$ be the width in bins, $h$ the height of the top-hat, $b$ its baseline value, and $n$ the number of bins. Applying the zero-mean, unit square sum normalisation gives:

$$
h = \sqrt{\frac{n-w}{nw}}, \quad b = -\sqrt{\frac{w}{n(n-w)}},
$$

The value of $A_1$ is a simple function of pulse width, derived by counting baseline/baseline, baseline/top-hat, and top-hat/top-hat pairs:

$$
A_1(w) = 1 - \frac{n}{w(n-w)}
$$

## Conclusion

The new S/N calculation differs from the old one in two ways: it accounts for the 1-lag covariance and uses the rational formulas when appropriate. Ignoring the latter, more subtle point, the ratio between the new and old S/N is the inverse square root of the ratio between their noise variances:

$$
\mathrm{S/N}_\mathrm{new} = \mathrm{S/N}_\mathrm{old} \left( 1 + \frac{2 \bar{C_1} A_1}{\bar{V}} \right)^{-1/2}
$$

Substituting the continuum approximations above and using the expression for $A_1(w)$ for top-hat filters gives:

$$
\mathrm{S/N}_\mathrm{new} = \mathrm{S/N}_\mathrm{old} \left( 1 + \frac{1}{3f - 1} \left( 1 - \frac{n}{w(n-w)} \right) \right)^{-1/2}
$$
