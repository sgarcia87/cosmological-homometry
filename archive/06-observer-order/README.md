# Observer order and stress fluctuations: a translation-ensemble toy model

Working addendum, 2026-12-04. Research direction: Sergi Garcia Mecinas; original numerical phase construction: Claude-assisted; independent replay, qualifications and exact controls: ChatGPT-assisted. AI-reviewed, not human peer-reviewed. No claim of priority or a new law of gravity. See the repository's LICENSE.md (rights reserved to the extent applicable).

## Result and scope

Let x be a real field on the circular lattice Z/nZ. Observe its mean and all circular two-point correlations, normalized by n. These observations are translation-invariant; a local first-order observation can distinguish different configurations. Take e_i = (x_(i+1)-x_i)^2/2 + x_i^2/4, the static lattice scalar energy with mass squared 1/2. By expanding the square, mean energy equals (5/4) C(0) - C(1), so equal two-point functions imply equal spatial mean energy exactly in the mathematical model.

The original numerical construction fixes Fourier amplitudes and changes phases (n=256, NumPy random seed 20261204). It yields equal mean energy 14.2065602275, energy variances 189.8259967835 and 172.8712921634, and unequal complex bispectra (reported relative difference 0.09264219). The diagonal bispectrum magnitudes are equal; the triad phases differ. Our replay of the supplied original JSON was exact (NumPy 2.3.5; output paths adapted). The independent direct-sum calculation in observability.py also confirms the result, including a nonzero third-moment difference and a local energy RMS difference of 12.04875025. Floating point zeros are not interval certificates; equality follows from the construction and Parseval.

To interpret these as *classical ensemble* moments, choose a uniform random translation U of each field separately, and set X_i=x_(i+U). Then E[X_i X_j]=C(j-i), E[e_i] is identical at every site, and Cov(e_i,e_j) is the connected circular energy correlation. This is an exact ensemble identity, not an ergodicity assumption. Two individual snapshots need not have equal local e_i. The ensemble is static and one-dimensional, not a covariant quantum field or an Einstein-Langevin solution.

## Exact witnesses and a negative control

Use a=(1,3,3,-1,-6,0,0,0) and b=(-2,-3,-3,5,3,0,0,0). They arise by convoluting (1,2,3) with (1,1,-2) and with its reversal, respectively, and padding to length 8. Reversal preserves the power of the second factor. Direct rational sums give the common autocorrelation (7,15/8,-9/4,-19/8,-3/2,-19/8,-9/4,15/8) and common mean energy 55/8. Third moments are -81/4 and 45/4; energy variances are 5031/64 and 7359/64. Thus order three is sufficient and orders one and two insufficient for this pair of translation-invariant ensembles.

Compare a with -a instead. Their means vanish, second moments coincide, and their third moments are opposite and nonzero. Yet their entire pointwise energy fields are identical. Therefore even a third-order distinction does not imply a distinction by stress fluctuations; the original observation is an example, not a universal equivalence. Likewise, not every homometric pair is separated by order three. No universal phase retrieval or information-gravity law is claimed.

## Physical boundary

The semiclassical Einstein equation uses the local quantum expectation of the stress tensor, not a spatial average of a classical snapshot. Stochastic gravity uses its symmetrized connected two-point function (the noise kernel), which contains fourth-order field data for a free scalar. The classical translation-ensemble construction is an analogy to this hierarchy, not a calculation of the covariant quantum noise kernel, metric fluctuations, attraction, or a test of the equivalence principle. A quantum extension needs well-defined states and smearing or point separation, a common background, and a gravitational response calculation. For background and definitions see B. L. Hu and E. Verdaguer, *Stochastic Gravity: Theory and Applications*, Living Reviews in Relativity 11, 3 (2008), https://doi.org/10.12942/lrr-2008-3, especially equations (12)-(13). The previously published FLRW transfer construction is independent of this addendum.

## Reproduction

Run `python archive/06-observer-order/observability.py` from the repository root with Python 3 and NumPy (tested with 2.3.5). The exact witnesses use Python Fraction; the original phase toy uses floating point. The script prints results and asserts the expected contrasts. The received original archive is preserved privately, not republished with its overstrong gravitational interpretation or machine-specific paths.
