# Scope and independent checks

## Literature and overlap

A prior exploration considered the band filter and a tentative fourth-order integral. We chose bounded three-point innovations to permit uniform estimates for the transfer matrices while matching four-point Gaussian contractions. We searched for correlated-disorder weak-coupling expansions, localized waves beyond a spectral cutoff, Lyapunov exponents for nonlocal sampling and effective mobility edges. See p. 12 of the note for the closest comparisons. The proposal concerns a fixed energy and an exact infinite filter. It does not ask for a new general theory of mobility edges.

As of 29 December 2026, searches of Physics Commons issues and the two catalogs found no earlier formulation of (1). Issue #7923 considers power-law disorder with a Kac normalization. PC-90706 concerns multichannel wires. Neither is this filtered chain. Searches may miss related work.

## Analytical checks

1. The Fourier convention advances a sequence by multiplying its response by the positive exponential. With right-moving basis column (1, exp(−ik)), the upper off-diagonal under conjugation rotates by exp(−2ik). Thus the spectral density is required at **positive** 2k in (8). Reversing only the frequency in the numerical covariance sum gives about 0.00557209, a factor of four smaller.
2. Exponential conjugations retain the flux group. In the shifted sums a local piece of radius j has at most 2j+1 conditional differences and needs at most j further shifts for each. The loss of two powers of j is harmless under rapid decay. Both angular harmonics used in (9) are nonresonant even at k = π/3. This does not assert nonresonance for all harmonics.
3. In (12) the exact remainder may use future noise. Each such factor must be bounded in norm before conditioning on any earlier segment. This comparison only controls finite rescaled lengths. For the truncated theorem the entering direction L sites earlier uses symbols at most through site n−1. Its adapted surrogate incurs an O(ε⁴) angular error since L = O(1/ε). Infinite memory invalidates that particular independence step.
4. A filter with finite Fourier support in the **site index** would give an analytic trigonometric polynomial in frequency and could not have this exact gap. The truncation in (4) introduces leakage despite a uniformly superpolynomially small coefficient error. No quantitative continuity of the infinite-length exponent in that norm is assumed.

## Numerical checks

The real integral in the definition of C is split at 31/32. On each complex neighborhood used by the validated quadrature the real parts of both 1−z² and 2 cos(πz/6)−1 must be positive. Otherwise the callback returns an indeterminate enclosure. On the remaining real interval the numerator is at most its value at the split and the denominator before squaring is at least √3−1. This certifies the stated interval at 192-bit working precision.

Independent 72-decimal-digit quadrature uses the original difference of two resolvents. The covariance check inverts the responses for both entries of the first basis change, contracts shifted coefficients in real space and then takes the resonant sum. The filter radii 128, 512 and 1024 test sensitivity to truncation. Four direct transmission experiments use 512 samples at each of four couplings. Details and outputs are included only as diagnostics.

The selected record contains time bounds on tool calls. A command started by a call may finish later. Exploratory inputs can differ from the final text.
