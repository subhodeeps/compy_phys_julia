# The logistic map

The logistic map models a population $x_n \in [0, 1]$ that grows at a rate $\alpha$ and is limited by crowding [1],

$$x_{n+1} = f(x_n), \qquad f(x) = \alpha\, x (1 - x), \qquad 0 \le \alpha \le 4. \tag{1}$$

## Fixed points

The condition $f(x^*) = x^*$ gives $x^* = 0$ and $x^* = 1 - 1/\alpha$. A fixed point is stable if $|f'(x^*)| < 1$, where $f'(x) = \alpha(1 - 2x)$. The slope is $\alpha$ at the first point and $2 - \alpha$ at the second, so the first is stable for $\alpha < 1$ and the second for $1 < \alpha < 3$.

## Period doubling

At $\alpha = 3$ the slope at the second fixed point reaches $-1$, and the orbit settles on a cycle of period 2,

$$x_\pm = \frac{\alpha + 1 \pm \sqrt{(\alpha - 3)(\alpha + 1)}}{2\alpha}. \tag{2}$$

The product of the slopes at $x_+$ and $x_-$ is $4 + 2\alpha - \alpha^2$. It reaches $-1$ at $\alpha = 1 + \sqrt{6}$, about 3.449, where the period doubles to 4. Let $\alpha_k$ be the value at which period $2^k$ appears. The intervals between these values shrink by a ratio that tends to

$$\delta = \lim_{k \to \infty} \frac{\alpha_k - \alpha_{k-1}}{\alpha_{k+1} - \alpha_k} = 4.6692\ldots, \tag{3}$$

which is the same for all smooth maps with a single quadratic maximum that double their period in this way [2].

## Chaos

The values $\alpha_k$ converge to $\alpha_\infty$, about 3.5699. The Lyapunov exponent

$$\lambda = \lim_{N \to \infty} \frac{1}{N} \sum_{n=0}^{N-1} \ln \left| f'(x_n) \right| \tag{4}$$

is the mean rate at which nearby orbits separate, and an orbit that stays bounded with $\lambda > 0$ is chaotic. Above $\alpha_\infty$, chaos is interrupted by windows of periodic motion. The widest starts at $\alpha = 1 + \sqrt{8}$, about 3.828, with period 3.

At $\alpha = 4$ the substitution $x = \sin^2(\pi y / 2)$ turns Eq. (1) into the tent map, whose slope is $\pm 2$. Hence $\lambda = \ln 2$. The variable $y$ is uniformly distributed, so the density of $x$ is

$$\rho(x) = \frac{1}{\pi \sqrt{x (1 - x)}}. \tag{5}$$

This density diverges at both ends of the interval. Near its maximum the map is flat, so many values of $x$ close to $1/2$ are sent to values just below 1, and the next iteration sends those to values just above 0.

## The figure

Each column of [bifurcation.png](bifurcation.png) is a histogram of 100,000 iterates at one value of $\alpha$, taken after the first 20,000 are dropped. The color is the logarithm of the count, relative to the largest count in the column. The bright curves are the iterates $f^k(1/2)$ of the maximum, where $f' = 0$ and the density peaks.

## References

1. R. M. May, "Simple mathematical models with very complicated dynamics", [Nature 261, 459 (1976)](https://doi.org/10.1038/261459a0).
2. M. J. Feigenbaum, "Quantitative universality for a class of nonlinear transformations", [J. Stat. Phys. 19, 25 (1978)](https://doi.org/10.1007/BF01020332).
