# Consolidated mathematical note

## 1. Setting and definitions

Use units c=1. On [0,1] × R³ let g=a(η)²(-dη²+dx²), with a smooth positive function equal to 1 near the two labeled boundary slices. We use a free real scalar field, conformal coupling ξ=1/6, mass m≥0, vacuum in the initial flat region, and no backreaction. The rescaled modes solve χ''+[k²+m²a²]χ=0. Sections 1–7 retain the original conformally coupled probe unless stated otherwise. Section 8 extends the exact transfer identity (not the resolution bound) to other fixed curvature couplings. All claims refer to these prescribed backgrounds. The coordinate η, its order, and Lorentzian geometry are assumptions, not emergent results.

Let h be a common nonnegative smooth nonzero compactly supported pulse in (-1,1), e.g. exp(1−1/(1−s²)) there and 0 elsewhere. Let ε>0, L_r=3(5^r−1)/4, d=1/(L_r+2), w=d/4. For b∈{0,1}^r let S_b={Σ_j 5^j d_j : d_j∈D_bj}, D_0={0,1,3}, D_1={0,2,3}. Define a_b²=1+ε Σ_{s∈S_b} h((η−(s+1)d)/w). Distinct base-five expansions ensure 3^r different positions per history and 2^r different sets. The margins agree and the pulses do not overlap. For symmetric h, global reflection complements all bits, so 2^(r−1) classes remain. For asymmetric h, reflection of positions is not reflection of the full profile.

## 2. Exact joint ambiguity

**Theorem.** All these backgrounds share the observations in sections 2.1–2.3. They are distinct with the boundary labels and orientation fixed. In particular for r≥2 there are examples not related by global reflection of the symmetric-pulse profiles.

### 2.1 Homometry and classical observations

P_b(z)=∏_j (Σ_{s∈D_bj} z^(5^j s)). Switching a bit replaces one factor by its reciprocal, up to a monomial. Hence P_b(z)P_b(z⁻¹) is independent of b, and the same is true of the autocorrelation of pulse profiles. Independently, the histories are equimeasurable: every pulse contributes the same integral of any continuous function of a, and the flat parts have identical total length. The boundary metric and extrinsic curvature coincide since a=1 near both cuts.

Unparametrized null rays are unchanged by conformal rescaling. In four spacetime dimensions the Hodge star on 2-forms is unchanged by a conformal rescaling; dF=0 and d⋆F=0 are therefore the same Maxwell equations for the same two-form F. Identical initial free-field data give identical final data in the common flat end regions. This does not include material detectors or local probes of the interior.

For timelike curves between (0,x) and (1,y), writing v=dx/dη gives proper time ∫ a√(1−|v|²)dη. Concavity at |v|<1 and a fixed integral of v show that the maximizer is parallel to y−x with magnitude p/√(a²+p²), p≥0 constant. Thus

D(p)=∫₀¹ p/√(a²+p²)dη,  T(p)=∫₀¹ a²/√(a²+p²)dη.

D increases strictly from 0 to 1, so for every separation |y−x|<1 these equations determine the same maximum proper time in each history. For |y−x|≥1 the time separation is zero. Equimeasurability proves equality exactly. Different placements of nonzero-curvature pulse regions give different geometry; the scalar R=6a''/a³ generally differs. An isometry fixing the initial cut pointwise and preserving the future normal must preserve its normal geodesics and their proper-time curvature profiles. The flat intervals between pulses in those profiles differ. This is not a claim about all unrestricted isometries of extensions of these metrics.

### 2.2 Transfer lemma

In a locally referenced positive/negative frequency basis, a real pulse has transfer M=[[α,β*],[β,α*]], |α|²−|β|²=1. Free gaps have diagonal transfer D(l)=diag(e^(−iωl),e^(iωl)), ω=√(k²+m²)>0. For β≠0, U=diag(e^(i argβ/2),e^(−i argβ/2)) symmetrizes M by conjugation; β=0 is immediate. D commutes with U and is symmetric. Transposition of a product of identical symmetrized blocks and symmetric free gaps reverses the order of gaps without changing its diagonal. The conjugation also preserves the diagonal. Thus reversing gaps leaves α and |β| unchanged, for any real common block, without temporal symmetry of the pulse. All end margins are common; converting to globally referenced amplitudes multiplies the entries by common phases.

### 2.3 Recursive construction

At each level, the three subblocks are copies of one lower-level block, separated by the two gaps whose order is reversed by switching the next bit. Two SU(1,1) matrices having the same α and |β| differ only by a diagonal conjugation, which commutes with the free gaps. Hence substituting one lower-level block for another preserves the diagonal of the full product. Induction from the single pulse proves equality of α and N=|β|² at all levels, for every k,m (excluding ω=0). This is nonperturbative for this particular block construction. It does NOT assert that arbitrary homometric position sets have identical exact transfer spectra. For the scalar vacuum, the pair state is |z>=√(1−|z|²) Σ_n z^n |n,n>, z=β/α in a consistent convention. Occupations have the geometric distribution (1−q)q^n, q=|z|²=N/(N+1); all product occupation statistics agree.

## 3. Identifiability with phase (conditional on standard inverse-scattering theorem)

For fixed m>0 the mode equation corresponds to a real potential V=−m²εf with known compact support. In the global convention with left solution e^(−iωη) and right solution α e^(−iωη)+β e^(iωη), z=β/α is right reflection. The half-line-support uniqueness theorem for complex reflection from the right applies because the potential vanishes to the right of a known cut (see Aktosun 1995 and references). Reflection is real-analytic on positive real ω for these potentials; equality on an open interval would imply equality on the positive axis and then equality of potentials by this theorem. Thus for each distinct pair, zeros of z_A−z_B are isolated on k>0. A finite union remains discrete. Outside it, a single exact complex measurement of z at one frequency distinguishes a finite known catalog, with common phase conventions. Because q is equal, phase alone suffices at nonexceptional frequencies. This is not identification of arbitrary geometry from one measurement or from one quantum sample. It uses a known uniqueness theorem rather than a new inverse-scattering proof; independent verification of the cited theorem's application is pending.

## 4. Resolution bound (NOT a homometry penalty)

For two pure pair states the squared overlap is F=1/(1+|α_Aβ_B−β_Aα_B|²), using |α|²−|β|²=1 and the geometric sum. For common α this is F=1/[1+(N+1)|β_A−β_B|²]=1/[1+4N(N+1)sin²(Δφ/2)].

Choose histories differing only at the lowest bit; 3^(r−1) pulses shift by d, preserving their order. For I=∫h, let q_p=m²εwI/(2ω). In interaction amplitudes the diagonal generator terms are imaginary, hence they do not contribute to d|β|/dη. The off-diagonal term has modulus m²εh/(2ω), giving d|β|/dη≤m²εh√(1+|β|²)/(2ω). Integration of arcsinh yields |β_p|≤sinh q_p and ||M_p||≤e^q_p. Translation conjugates M_p by a diagonal phase, changing it by norm 2|β_p||sin ωd|. A telescoping product and sinh q_p≤q_p e^q_p give ||M_A−M_B||≤D_r, with

Q=m ε 3^r wI/2,  D_r=3^(r−1)m² ε wI d exp(Q).

Here ||M||≤exp(Q), N+1≤cosh²Q. For the homometric pair F≥(1+B_r)⁻¹ with B_r=cosh²(Q)D_r²; for any matched control obeying the same displacement bound use B_r=e^(2Q)D_r² by bounding the determinant of the first columns. For n independent vacuum probes of arbitrary selected frequencies, product fidelity is at least (1+B_r)^(-n). Equal-prior binary Helstrom error ≤δ requires

n≥ log(1/[4δ(1−δ)])/log(1+B_r).

At fixed m>0, ε>0 and interval, w,d=Θ(5^(-r)), Q=O((3/5)^r), D_r=Θ((3/25)^r), hence n=Ω((625/9)^r). The width and integrated pulse area shrink; the bound may be vacuous if per-pulse area is fixed. It is not a tight asymptotic equality, a bound for arbitrary probes or a proof that homometry costs extra. The independent nonhomometric control changes the low digit {0,1,3} to {0,1,2}, moving the same number of pulses the same distance. The supplied numerical results nearly coincide in optimal binary cost.

### Adaptive extension

A classical history register h and arbitrary quantum memory form a classical-quantum state. Root fidelity is Σ_h √(p_A(h)p_B(h)) f(σ_A(h),σ_B(h)). Choosing the next frequency by h and appending an independent vacuum probe multiplies each summand by ≥(1+B_r)^(-1/2). A hypothesis-independent quantum instrument cannot decrease root fidelity. Induction and the fidelity–trace-distance inequality give the same necessary bound for fixed maximum rounds. This excludes coherent frequency queries, initially entangled/excited probes, and expected-cost variable stopping guarantees. Follow-up AI review reported by the project owner; human review pending. New follow-up code/results not supplied.

## 5. Relational phase under a specified averaging model

For two independent pairs z_1,z_2, independent phase averages delete all number coherences. Since q_j=|z_j|² agree across histories, their averaged density operators are identical. A single common U(1) phase average instead preserves sectors of total pair number. In the sector with one total pair the unnormalized vector is √((1−q_1)(1−q_2))(z_1|1,0>+z_2|0,1>). For two histories its contribution to trace distance is

D_1=2(1−q_1)(1−q_2)√(q_1 q_2)|sin((Δφ_1−Δφ_2)/2)|.

This follows from the trace distance between rank-one projectors on equal-norm vectors. It is nonzero if both occupied and the phase differences disagree. For any finite number of channels, equality after common averaging is equivalent to equality of all phase differences on occupied channels modulo a common constant, by the one-pair sector and the converse action of a common phase. A physical time-origin shift gives frequency-dependent phase rotations, not necessarily this common U(1); this model presupposes joint number-conserving observables and does not establish feasibility. The six-level numerical result is for one selected pair and sampled frequencies, not all catalog members. Follow-up AI review reported by the project owner; human review pending. New follow-up code/results not supplied.

### 5.1 Unknown time origin

Let the pair amplitudes transform as z_j → z_j exp(iθ + 2iω_j t), with θ a common phase and t an unknown delay. For number vectors n,m the corresponding matrix element acquires exp[iθ Σ_j(n_j−m_j) + 2it Σ_j ω_j(n_j−m_j)]. A complete delay average is the limit of the uniform average over t∈[−T,T] as T→∞. The multiplier tends to 1 if Σ_j ω_j(n_j−m_j)=0 and to 0 otherwise. A separate complete common-phase average additionally requires Σ_j(n_j−m_j)=0. These statements follow by direct integration of the exponential. For finitely many modes, finite-number truncations justify the density-operator limit in trace norm because the omitted probability tails tend to zero uniformly in the nuisance phases.

With two rationally independent positive frequencies, the only integer solution to the delay condition is n=m; homometric occupation distributions then give identical averaged states. This is not an assertion about a finite delay prior, a calibrated clock, or an arbitrary unknown but fixed delay across repeated preparations. For ω₂=2ω₁, differences proportional to (2,−1) survive a delay average, and can retain the phase combination 2φ₁−φ₂. If both averages are applied, two distinct frequencies allow no nonzero difference vector. For three equally spaced distinct frequencies the vector (1,−2,1) meets both conditions and can retain φ₁−2φ₂+φ₃ in higher-number sectors, provided the relevant occupations and phase difference are nonzero. These are selection rules, not a universal discrimination advantage or an experimental implementation. A finite delay prior instead multiplies each coherence by the corresponding characteristic function, and shared delays across multiple copies must be treated by a joint average rather than independent twirls.

Claude's follow-up review reports substantially weaker distances for its tested commensurate pairs/triples (see AUDIT). The quantitative factors are not adopted as general results because the new raw scripts and settings were not supplied.

## 6. Physical limitations

The backgrounds are kinematic. In fact, a nontrivial spatially flat FLRW background that is static near both ends cannot solve ordinary Einstein gravity with homogeneous isotropic matter satisfying the null energy condition throughout: in proper time H=ȧ/a and dH/dτ=−4πG(ρ+p)≤0 (a cosmological constant cancels). H=0 at both ends forces H=0 everywhere. This elementary standard consequence explains why the chosen pulses cannot be presented as an ordinary NEC-respecting cosmological solution. The observation does not exclude external analogue media, nonstandard matter or different boundary conditions. No backreaction, dynamical gravitational action, emergence of dimensions, or physical resource budget including energy and detector costs is derived.

## 7. Direct precedents and novelty

Schmidt–Floerchinger (arXiv:2611.13871, Appendix A, Eq. A6) already obtain equal complex transmission for their zero-energy-resonant Darboux partners; Kim–Covaci–Marsiglio (Phys. Rev. B 73, 195109, 2006) prove transmission-amplitude reversal invariance. Our elementary transfer lemma therefore has direct precedents. The recursive repeated-block catalog and its joint equality with the specified classical boundary observables are the limited candidate contribution, not a verified priority claim. See REFERENCES.md.

## 8. Exact transfer identity for arbitrary fixed curvature coupling

For the same positive scale factors let B=a²=1+ε Σ_s h((η−c_s)/w). The supports are disjoint, and a=1 near both cuts. The general free scalar mode equation is χ''+[k²+m²a²+(6ξ−1)a''/a]χ=0, where ξ is a fixed real curvature coupling. Put ω²=k²+m²>0. Within any pulse, using a=√B, one obtains

U(s)=m²εh(s)+(6ξ−1)/w² [εh''(s)/(2(1+εh(s)))−ε²h'(s)²/(4(1+εh(s))²)].

Thus the full frequency-squared perturbation from ω² is a sum of translates of the same real compactly supported profile U. The transfer matrices in the flat regions have the same SU(1,1) form by Wronskian conservation, even if the effective squared frequency is temporarily negative inside a pulse. Sections 2.2–2.3 apply without modification for each fixed (ξ,m,k). Hence α and |β|² are exactly identical across histories, including for massless minimally coupled scalar modes with k>0. Combining occupation-only probes with several such couplings does not break the ambiguity within the free-probe model. Phase-sensitive data can differ. The identifiability statement in section 3 was proved for the original massive conformal probe; we do not claim it for all ξ here.

The usual source-free linear tensor equation μ''+(k²−a''/a)μ=0 has the same mathematical form for m=0, ξ=0. This observation is conditional on that equation being applicable and establishes no solution of the coupled Einstein–matter system, nonlinear gravitational dynamics, or physical realization without anisotropic stress. The NEC limitation in section 6 remains. The curvature term is proportional to w^{-2}, so section 4's conformal small-displacement resolution bound cannot be carried over without a new estimate.

The archived addendum (archive/05-nonconformal/) records the original proof and 48 direct ODE integrations across four r=2 histories, six settings and two resolutions. Numerical errors are floating-point errors, not interval-certified bounds. Independent review of this extension and human expert review remain pending. The result is a consequence of the existing transfer lemma, not a claim of a new field equation or verified priority.
