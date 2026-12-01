# Cosmological homometry

**Exact joint ambiguity of classical boundary data and quantum occupation spectra**  
Research working note · 2026-12-01 · v0.1 consolidated · not peer reviewed

This repository constructs distinct smooth, spatially flat FLRW backgrounds with identical cross-slice Lorentzian time separation, vacuum Maxwell boundary evolution and mode occupation spectra of a free conformally coupled scalar field. The latter equality is exact, not merely a Born approximation. Phase-sensitive measurements can break the ambiguity.

The backgrounds are prescribed, not solutions of a common gravitational matter model. This is an inverse problem in geometry and quantum fields on external backgrounds, **not a theory of quantum gravity or the origin of time**.

## Main result

For each integer r ≥ 1, choose r binary digits. At position j choose the set {0,1,3} or {0,2,3}, and form all sums of digits weighted by 5^j. Place identical nonoverlapping smooth pulses at those positions, rescaled to a common conformal interval. There are 2^r distinct histories with 3^r pulses. All have the same autocorrelation of pulse centers, distribution of scale factor values, and complex transmission coefficient (equivalently, diagonal Bogoliubov coefficient α). Therefore their vacuum particle occupations N=|β|² agree at every mode and mass in the specified model. For symmetric pulses, 2^(r−1) histories remain after quotienting global reflection. The transfer identity also holds for asymmetric pulses.

| Observation | Result within the model |
|---|---|
| Intrinsic and extrinsic geometry at the two cuts | Identical |
| Unparametrized null rays and source-free Maxwell evolution between cuts | Identical |
| Cross-cut time-separation function | Identical |
| Complex α and all occupation distributions from vacuum | Identical |
| Complex reflection / squeezing parameter z | Generically distinguishes the finite catalog with a calibrated phase reference |
| Independent phase averaging of every mode | Exactly indistinguishable |
| Common phase averaging across modes | Relative phase can distinguish; not equivalent to unknown time origin |

## What the resource bound means

For a specified pair differing in the lowest digit, the number of independent vacuum mode-pair probes required for a fixed binary error threshold is Ω((625/9)^r), at fixed mass, amplitude and conformal duration. **This is a small-displacement resolution bound, not an extra cost caused by homometry.** An independent nonhomometric control moving the same number of pulses by the same distance has almost identical optimal binary costs in the sampled grid. The homometric pair is instead exactly invisible to occupation-only measurements, regardless of sample count. The bound also covers classical adaptive frequency selection under the restrictions in the note; it does not cover arbitrary quantum channel discrimination.

## Documentation and evidence

- [Consolidated mathematical note](docs/NOTE.md): assumptions, proofs, limitations.
- [Spanish summary](docs/RESUMEN.md).
- [Audit and claim status](docs/AUDIT.md): includes the independent Claude review and the correction of interpretation.
- [References and novelty status](docs/REFERENCES.md).
- `archive/01-construction/`, `02-resolution/`, `03-addendum/`: unchanged original reports, scripts, numerical outputs and their original SHA-256 manifests.
- `archive/04-independent-review/`: supplied independent review code and outputs (no original manifest was supplied).

## Reproduction

Python 3, NumPy, SciPy. Install the pinned environment in `requirements.txt` or compatible versions. Run `python verify.py` for integrity and new lightweight exact/analytic sanity checks. See `docs/REPRODUCE.md` for the full historical scripts, which write results; run them in a copy of the archive to preserve its hashes. The consolidation is not a new complete numerical rerun. Original results are numerical checks, not interval-certified computations; analytic identities do not rely on them.

## Research status

The construction and the original resolution bound have been independently reproduced in the supplied review. The adaptive and relative-phase extensions remain pending independent audit. Classical inverse scattering, reciprocity, homometric factorization, conformal invariance and state discrimination are established methods. Priority of their specific combination here has not been established. No claim is made of a new law of physics or of realistic cosmological indistinguishability under arbitrary observations.

Credits: Sergi Garcia Mecinas, research direction and project; ChatGPT-assisted derivations, code and consolidation; Claude-assisted independent review and control. Human expert review and publication decisions remain pending. No license selected; do not infer an open-source license from this archive.
