# Cosmological homometry

**Exact joint ambiguity of classical boundary data and quantum occupation spectra**  
Research working note · 2026-12-01 · v0.1.2 nonconformal extension · not peer reviewed

This repository constructs distinct smooth, spatially flat FLRW backgrounds with identical cross-slice Lorentzian time separation, vacuum Maxwell boundary evolution and mode occupation spectra of a free scalar field with any fixed real curvature coupling ξ (including the conformal and minimal cases). The latter equality is exact, not merely a Born approximation. Phase-sensitive measurements can break the ambiguity.

The backgrounds are prescribed, not solutions of a common gravitational matter model. This is an inverse problem in geometry and quantum fields on external backgrounds, **not a theory of quantum gravity or the origin of time**.

## Main result

For each integer r ≥ 1, choose r binary digits. At position j choose the set {0,1,3} or {0,2,3}, and form all sums of digits weighted by 5^j. Place identical nonoverlapping smooth pulses at those positions, rescaled to a common conformal interval. There are 2^r distinct histories with 3^r pulses. All have the same autocorrelation of pulse centers, distribution of scale factor values, and complex transmission coefficient (equivalently, diagonal Bogoliubov coefficient α). Therefore their vacuum particle occupations N=|β|² agree at every mode and mass with positive asymptotic frequency, for each fixed real curvature coupling ξ in the specified model. For symmetric pulses, 2^(r−1) histories remain after quotienting global reflection. The transfer identity also holds for asymmetric pulses.

| Observation | Result within the model |
|---|---|
| Intrinsic and extrinsic geometry at the two cuts | Identical |
| Unparametrized null rays and source-free Maxwell evolution between cuts | Identical |
| Cross-cut time-separation function | Identical |
| Complex α and all occupation distributions from vacuum | Identical |
| Complex reflection / squeezing parameter z | Generically distinguishes the finite catalog with a calibrated phase reference |
| Independent phase averaging of every mode | Exactly indistinguishable |
| Common phase averaging across modes | Relative phase can distinguish under this specific model |
| Unknown time origin (unbounded delay average) | Rationally independent mode frequencies lose all phase information; commensurate frequencies can retain selected coherences. See the [delay analysis](docs/NOTE.md#51-unknown-time-origin) |

## Extension beyond conformal coupling

The [nonconformal addendum](archive/05-nonconformal/README.md) extends the exact transfer identity to

$\chi_k''+[k^2+m^2a^2+(6\xi-1)a''/a]\chi_k=0.$

For disjoint identical compact smooth pulses of a², the additional curvature term is itself a sum of translates of a common real compact pulse. Consequently each block still has the same SU(1,1) transfer matrix, so the gap-reversal and recursive arguments continue to apply. Equality of α and N holds across histories for every fixed real ξ, including ξ=0. The usual source-free linear tensor equation is included formally (m=0, ξ=0), but this does not imply a self-consistent solution of gravitational or matter dynamics. Forty-eight direct integrations at two resolutions support the extension; these results and proof are pending independent and human expert review. The previous conformal resolution bound is NOT extended, because the added curvature term scales with inverse pulse width squared.

## What the resource bound means

For the original conformally coupled probe and a specified pair differing in the lowest digit, the number of independent vacuum mode-pair probes required for a fixed binary error threshold is Ω((625/9)^r), at fixed mass, amplitude and conformal duration. **This is a small-displacement resolution bound, not an extra cost caused by homometry.** An independent nonhomometric control moving the same number of pulses by the same distance has almost identical optimal binary costs in the sampled grid. The homometric pair is instead exactly invisible to occupation-only measurements, regardless of sample count. The bound also covers classical adaptive frequency selection under the restrictions in the note; it does not cover arbitrary quantum channel discrimination.

## Related work and scope of the contribution

- C. F. Schmidt and S. Floerchinger, [Inverse Scattering & Isospectrality in (Analog) Cosmology](https://arxiv.org/abs/2611.13871), arXiv:2611.13871 (10 Nov 2026). Their Darboux construction for a massless minimally coupled field gives expansion–contraction isospectrality. Appendix A, Eq. (A6), also gives identical **complex transmission** when W₊=W₋=0, with a sign change in reflection. Equal complex transmission alone is therefore not a distinguishing novelty of this repository.
- W. Kim, L. Covaci and F. Marsiglio, [Hidden Symmetries of Electronic Transport in a Disordered One-Dimensional Lattice](https://doi.org/10.1103/PhysRevB.73.195109), Phys. Rev. B 73, 195109 (2006); [preprint](https://arxiv.org/abs/cond-mat/0601323). The complex transmission amplitude is invariant under reversal of the impurity sequence. This is a direct precedent for our elementary reversal mechanism; our proof treats repeated blocks, including asymmetric pulses, by diagonal conjugation.

The specific question still open to priority review is the recursive catalog of 2^r profiles with 3^r compact pulses and **simultaneous** equality of classical boundary data and quantum occupation spectra in our prescribed model. Neither general cosmological isospectrality nor reversal invariance nor complex transmission equality is claimed as new.

## Unknown time origin

A common phase average and an unknown physical delay are different nuisance models. Under ideal unbounded delay averaging, two rationally independent frequencies are fully dephased; a commensurate pair may retain information, but in higher-number sectors. With both an unknown common phase and a delay, three equally spaced frequencies can retain a second phase difference. The follow-up Claude review reports much weaker numerical discrimination for its commensurate two- and three-frequency tests; the new raw runs were not supplied here. The exact selection rules and qualifications are in the note. No universal quantitative advantage without a calibrated reference is claimed.

## Documentation and evidence

- [Consolidated mathematical note](docs/NOTE.md): assumptions, proofs, limitations.
- [Spanish summary](docs/RESUMEN.md).
- [Audit and claim status](docs/AUDIT.md): includes the independent Claude review and the correction of interpretation.
- [References and novelty status](docs/REFERENCES.md).
- `archive/01-construction/`, `02-resolution/`, `03-addendum/`: unchanged original reports, scripts, numerical outputs and their original SHA-256 manifests.
- `archive/04-independent-review/`: supplied independent review code and outputs (no original manifest was supplied).
- `archive/05-nonconformal/`: original addendum, code, 48-integration numerical results and original manifest.

## Reproduction

Python 3, NumPy, SciPy. Install the pinned environment in `requirements.txt` or compatible versions. Run `sha256sum -c SHA256SUMS` for the whole snapshot and `python verify.py` for archive integrity and lightweight exact/analytic sanity checks. See `docs/REPRODUCE.md` for the full historical scripts, which write results; run them in a copy of the archive to preserve its hashes. The consolidation is not a new complete numerical rerun. Original results are numerical checks, not interval-certified computations; analytic identities do not rely on them.

## Research status

The construction and the original resolution bound have been independently reproduced in the supplied review. A follow-up Claude review, relayed by the project owner on 2026-12-01, reports analytic and independent-integrator checks of the general fidelity formula, adaptive extension and common-phase result. These are AI-reviewed, not human peer-reviewed; the follow-up raw scripts/results have not yet been archived. The original independent review remains preserved. Classical inverse scattering, reciprocity, homometric factorization, conformal invariance and state discrimination are established methods. Priority of their specific combination here has not been established. No claim is made of a new law of physics or of realistic cosmological indistinguishability under arbitrary observations.

Credits: Sergi Garcia Mecinas, research direction and project; ChatGPT-assisted derivations, code and consolidation; Claude-assisted independent review and control. Human expert review and publication decisions remain pending. No general open-source license is granted; see the rights notice below.

Companion mathematical project: [modular-homometry](https://github.com/sgarcia87/modular-homometry) studies exact modular ambiguities of binary words. Its catalogue theorem and the cosmological transfer construction are separate results; neither is claimed to imply the other.

## Copyright and reuse

**All rights reserved.** See [LICENSE.md](LICENSE.md) for the rights notice, third-party and legal exceptions, and the absence of a general reuse license. Academic citation is welcome; this is a public research repository, not a grant of open-source rights.

## Observer order and stress fluctuations

A separate [translation-ensemble addendum](archive/06-observer-order/README.md) reproduces a phase-only scalar-field toy and gives exact rational witnesses with equal two-point functions but different energy covariance. A sign-reversal control shows that third-order distinguishability does not imply different stress fluctuations. This is a static classical ensemble, not a covariant quantum noise-kernel calculation or a new gravitational law. The FLRW results above are unchanged.

## Quadratic observability: local and coupled sources

The [g2 addendum](archive/07-quadratic-observability/README.md) consolidates the corrected v3 ensemble experiment. Exact rational examples distinguish ultralocal invisibility at every order from a gradient-coupled source that first distinguishes the pair at its third central moment (sixth field order). The deterministic Wick calculation establishes the linear skewness and quadratic covariance-difference scaling in the specified matched-covariance model. A separate elementary fibre lemma characterizes the sign ambiguity of individually measured squares and edge products on a graph. These are classical source-observability results, not a covariant quantum noise-kernel calculation or a gravitational response theory. The prior FLRW and translation-ensemble results remain unchanged.

## Phase observability — research snapshot (7 December 2026)

The separate [three-frequency, six-mode and phase-rule snapshot](https://github.com/sgarcia87/cosmological-homometry/tree/51373628afc51633be9227ac6ee57cdc26b8e5d3/research/phase-observability-2026-12-07) retains the original numerical evidence, scripts, manifests and the exact three-frequency ZIP. Six-mode selection on 16 histories followed by evaluation on 32 gives a 4.43-fold contrast relative to the selected triple and 1.48-fold relative to the fixed six-mode comparator, but the worst-pair contrast remains approximately 8.29e-16. These are numerical estimates, not certified quadrature bounds or experimentally measurable effects. The [companion phase-probe selector](https://github.com/sgarcia87/modular-homometry/tree/2af105b05a28f897105b031eaa35df4bb1ad79e8/research/phase-probes-2026-12-07) is a separate synthetic model; its lattice examples and risk guarantees are not established physical properties of the FLRW catalogue. This is a documentation-only reference; the original theorem, limitations and archive are unchanged.
