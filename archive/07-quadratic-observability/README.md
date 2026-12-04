# Quadratic observability: local squares, coupled sources and odd moments

Working addendum (g2), 2026-12-05. Research direction: Sergi Garcia Mecinas. Claude-assisted corrected v3 experiment; ChatGPT-assisted analytic consolidation and exact checks. This is AI-assisted review, not independent human peer review or formal verification. No bibliographic priority is claimed. The repository's rights notice applies.

## 1. Scope and provenance

The supplied observabilidad_gravedad_v3.zip has SHA-256 da256dbcbae45d6c23ce8dc5e8dc96c94555bc2773b5f7280ccedf23f5edc439. All eight manifest entries were checked. It corrects the normalization of the two noise comparisons in v2. The original packets remain unchanged in private continuity storage. This public addendum uses a new deterministic calculation instead of the original Monte Carlo scripts and records the corrected numerical and mathematical statements. It does not publish private discussions or machine-specific paths.

The model is a static classical ensemble on a finite periodic one-dimensional lattice, not a covariant quantum calculation. Its quadratic source is rho_i = (X_(i+1)-X_i)^2/2 + X_i^2/4. The mass parameter squared is 1/2. Define mu=E[rho_i], N(r)=Cov(rho_i,rho_(i+r)). All ensembles below are translation invariant. The mean is local as an ensemble expectation, rather than a spatial average of a single realization.

## 2. Exactly matched covariance with different higher moments

Let g be a centered Gaussian field with covariance c(r), and v=c(0). For real eps construct S_i=g_i+eps(g_i^2-v). Its exact covariance is T(r)=c(r)+2 eps^2 c(r)^2, by Wick's formula. This covariance is positive semidefinite because it is the covariance of S (equivalently by the Schur product theorem). Compare it with G, a centered Gaussian field of covariance T, and K=M G, where the independent scalar M has M^2=1/4 or 7/4 with equal probabilities.

Thus G,K,S have exactly the same two-point function, E[M^2]=1 and E[M^4]=25/16. Their common energy mean is (5/4)T(0)-T(1). The fields G and K have zero odd moments; the skewness of S is (6 eps v^2+8 eps^3 v^3)/(v+2 eps^2 v^2)^(3/2). The energy covariance for K is N_K=(25/16)N_G+(9/16)mu^2, including at nonzero separation.

The corrected v3 uses max_r |N_X(r)-N_G(r)| / max_r |N_G(r)|. Its v2 code instead divided by the norm of the compared state. At eps=0.15, on the 64-site lattice with power exp(-(k/9)^2)+0.3 exp(-((|k|-20)/5)^2) and zero mode set to zero, the results are:

| Quantity | Corrected v3 Monte Carlo | Direct Wick evaluation |
|---|---:|---:|
| Skewness of S | 0.500631 | 0.500542 |
| Relative covariance difference K/G | 0.983209 | 0.984441 |
| Relative covariance difference S/G | 0.172980 | 0.171116 |

The Monte Carlo estimates are supplied results, not a new Monte Carlo replay. The new checker evaluates all Gaussian moments by recursive pairings, without random sampling. Its floating-point evaluation is not interval arithmetic.

## 3. Analytic scaling rather than just a fitted slope

All expectations of an even-degree product of S are even functions of eps, by Gaussian sign symmetry. With the covariance matched as above, N_S-N_G is an even polynomial in eps of degree at most four, with zero constant term. At lag zero, direct Wick expansion gives

    N_S(0)-N_G(0) = eps^2 D2 + eps^4 D4
    D2 = 28 w^3 - 32 w^2 v - 32 w v^2 + 39 v^3
    D4 = 28 w^4 - 64 w^2 v^2 + 39 v^4

where w=c(1). For v>0 put t=w/v, |t|<=1. The identities

    D2/v^3 = 3+(1-t)(36+4t-28t^2)
    D4/v^4 = 3+(1-t^2)(36-28t^2)

show D2>=3v^3 and D4>=3v^4. The lag-zero coefficient is therefore strictly positive for eps!=0. At fixed finite lattice size, the normalized covariance difference is Theta(eps^2) as eps approaches zero, whereas |skewness(S)| is Theta(|eps|). The Gaussian energy variance at eps=0 is nonzero for v>0, so its normalization is regular. This establishes the scaling in this model; the finite-range log-log fits (0.986378 and 1.964717 for the direct calculation) corroborate it.

The reason is not a universal rule that all odd information is invisible to every quadratic observable. At fixed centered two-point function, covariance of two quadratic observables depends on a contraction of the connected fourth field cumulant plus the fixed cross-pairings. It is not the connected fourth cumulant alone. A finite fit by itself would not establish this identity.

## 4. An exact ultralocal/gradient witness

Take independent identically distributed sites, with laws A and B on (-2,-1,1,2) of weights (4,4,4,4)/16 and (5,2,6,3)/16. Both are centered and have the same square law (1 and 4 equiprobable), hence all even one-site moments coincide. Their third moments are 0 and -3/4. Independence is important: matching one-site square marginals alone does not ensure the full joint square law for dependent fields.

For the ultralocal source X_i^2/4, the complete source process has the same law, hence no statistic of this source distinguishes A from B. For the gradient source rho_i on a cycle of length >=4, exact enumeration gives:

| Observable | A | B |
|---|---:|---:|
| E[rho_i] | 25/8 | 25/8 |
| Var(rho_i) | 517/64 | 517/64 |
| Cov(rho_i,rho_(i+1)) | 27/32 | 27/32 |
| Third central moment of rho_i | 675/32 | 1233/64 |

All other nonzero-separation covariances vanish except at the other adjacent lag. Thus the whole energy covariance agrees, but the third central energy moment differs by -117/64. This is not a raw third moment comparison.

More generally for independent centered sites with matched even moments, consider R=a X^2+b Y^2-XY, with X,Y identically distributed. In R^3, the only potentially different surviving odd-exponent term is -(1+6ab)X^3Y^3; terms containing a first moment vanish. The first and second moments of R agree. Hence the difference of third central moments is -(1+6ab) times the difference of squared third field moments. Setting a=3/4,b=1/2 gives the exact difference above. This also explains why the sign of the third moment is not recovered.

## 5. The complete invariant depends on the specified observable algebra

For a fixed simple undirected graph E on n vertices define Q_E(x)=((x_i^2)_i,(x_i x_j)_(ij in E)) for x in R^n. This is the information from separately known squares and squared edge differences, since (x_i-x_j)^2=x_i^2+x_j^2-2x_i x_j. It is a richer observer than a single combined density per site.

**Fibre lemma.** Let S be the nonzero support of x and b the number of connected components of the induced graph E[S]. Then Q_E(y)=Q_E(x) if and only if y is obtained from x by an independent global sign change on each of these b components. In particular the fibre has 2^b elements (including the singleton zero vector).

Proof: the squares determine S and the absolute values. On S write y_i=s_i x_i with s_i in {-1,1}. Each edge with both endpoints in S forces s_i s_j=1, precisely constancy of s on every component. Edges with a zero endpoint add no constraint. The converse follows by substitution. For nonzero fields on a connected graph, a spanning tree suffices and n-1 selected edges are necessary for recovering the field up to global sign. If arbitrary zero supports are allowed, a complete graph is necessary to guarantee only the global sign ambiguity, since a two-vertex nonadjacent support has two components.

For random fields, equality of the pushforward laws of Q_E is necessary and sufficient for indistinguishability by all bounded measurable functions of Q_E. In finite-support models all polynomial moments of this observer suffice as well; no general moment determinacy is asserted. An ultralocal observer corresponds to E empty. Coupling reduces sign ambiguity but does not in general eliminate it. Nonfactorization through squares is not sufficient to guarantee that a given pair is distinguished. Global sign reversal remains invisible to every purely quadratic observer. These are elementary consequences of the specified map, not new physical laws or claims of priority.

The checker exhaustively verifies both directions of the fibre lemma for all simple labeled graphs on one through four vertices and all fields in {-2,-1,0,1,2}^n: 41,055 graph-field cases. This is a finite corroboration of the general proof.

## 6. Cumulant hierarchy and physical limits

For centered classical fields, q products of quadratic sources have field degree at most 2q, including after centering. The first two source cumulants can use only field cumulants up to orders two and four; in the second, a third field cumulant would require a singleton, which vanishes. At source order three, products of two third field cumulants can occur along with sixth, fourth-times-second, and second-times-second-times-second cumulants, subject to the contractions of the actual source. More generally an odd field cumulant of order 2j+1 (j>=1) can occur only paired with other odd cumulants; for a centered field the minimum possible total degree is 2j+4, so q>=j+2 is necessary, not sufficient. If the only nonzero odd cumulant available is of order 2j+1, the necessary threshold is q>=2j+1. These degree constraints do not guarantee observability. They are classical moment-cumulant counting statements; quantum products require attention to ordering, smearing and renormalization.

In semiclassical gravity, the source is the local renormalized quantum expectation of the stress tensor on a fixed background. For a free scalar, matching the complete appropriate two-point functions (with derivatives and a common renormalization prescription) matches quadratic stress expectations; it does not establish a unique identical self-consistent geometry. The stochastic-gravity noise kernel is the symmetrized connected two-point function of the quantum stress tensor, with regularization or smearing as needed. See B. L. Hu and E. Verdaguer, Stochastic Gravity: Theory and Applications, Living Reviews in Relativity 11, 3 (2008), https://doi.org/10.12942/lrr-2008-3, Eqs. (12)-(13). The lattice energy covariance here is only a classical analogue. Higher moments of this source are not automatically predictions of the standard leading Gaussian Einstein-Langevin description. No covariant noise kernel, Einstein-Langevin solution, new gravitational coupling, or metric difference is derived in this supplement. In particular it does not prove that the field's third moment becomes observable universally at order six.

## 7. Reproduction

Run python archive/07-quadratic-observability/verify_quadratic.py from the repository root with Python 3 and NumPy. It prints exact fractions for the A/B example, five deterministic Wick calculations, and the graph census count. Assertions must remain enabled. The pre-existing FLRW construction and previous addendum are unchanged. The central mathematical question is the information retained by a specified algebra of observables, rather than a universal hierarchy indexed only by cumulant order.
