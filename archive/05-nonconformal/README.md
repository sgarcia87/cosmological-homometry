# Extension to nonconformal scalar probes (working note, 2026-12-01)

Response to the Gemini review of cosmological-homometry v0.1.1 (commit 56c3db0). This is a separate addendum; the public repository is not modified here.

For the same prescribed flat FLRW profiles, set B=a²=1+εΣh((η-c)/w), with disjoint identical smooth pulses and constant flat ends. For a free scalar with arbitrary fixed real curvature coupling ξ, the rescaled mode equation in the conventions of the original note is

χ''+[k²+m²a²+(6ξ−1)a''/a]χ=0.

Write ω²=k²+m²>0. Since a=1 outside pulses, and each pulse and its derivatives have compact support, the difference between the bracket and ω² is a sum of translates of exactly one real compactly supported profile

U(s)=m²εh(s)+(6ξ−1)/w² [εh''(s)/(2(1+εh(s)))−ε²h'(s)²/(4(1+εh(s))²)].

Thus each pulse has the same SU(1,1) transfer matrix for the chosen (ξ,m,k), independently of position. Reality of the ODE gives conservation of the Wronskian and the same conjugation structure even when the effective squared frequency is temporarily negative. The free gaps are diagonal, and the previous exact reversal lemma and recursive proof apply verbatim. Consequently α and |β|² coincide for all histories, all fixed real ξ, and all modes with ω>0. They need not equal their values at ξ=1/6. In particular minimal coupling is not by itself a way to break the occupation degeneracy. Combining any number of such occupation-only probes also fails. Phase-sensitive data can differ.

For tensor modes the same reasoning is conditional on the usual source-free linear equation μ''+(k²−a''/a)μ=0, which is the m=0,ξ=0 case. This does not establish a self-consistent solution of Einstein's equations with matter or its perturbations, nonlinear tensor dynamics, or no anisotropic stress in a physical realization. The NEC and reference-frame limitations remain. The original resource bound was derived for the conformally coupled mass term; it cannot be carried over without a new estimate, because the curvature term scales with w^{-2}.

Numerical check: direct integration of the entire profile using DOP853 and analytic derivatives of the bump, with two resolutions, 4 histories at r=2, 6 parameter settings, 48 integrations. Maximum errors are read from results/nonconformal.json. No interval certification or human review. The equality is analytic, not inferred from simulations.

Reproduce: `python code/check_nonconformal.py` (NumPy, SciPy). This script rewrites the results JSON. The log preserves the present run. Standard scalar mode equation: https://qft.org/curved-spacetime/flrw-scalar-modes/ . Direct transfer mechanism and limitations: https://github.com/sgarcia87/cosmological-homometry/tree/56c3db02150bfbc7d4d97bdb2de7c8e0fd0f3ef4 . No novelty claim for the transfer method or field equation.
