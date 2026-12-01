# Audit and claim register

| Claim | Status | Evidence |
|---|---|---|
| Exact equal classical boundary observations | Analytic, original report | 01-construction README; geodesics.csv |
| Exact α and N for recursive families | Analytic, independently checked | 01-construction; 04-independent-review/verif.py, salida_verif.txt |
| Asymmetric pulse generalization | Analytic; independently checked to r=4 | 04-independent-review |
| Exact α and N for arbitrary fixed real ξ | Analytic extension; 48 direct integrations; independent audit pending | NOTE §8; 05-nonconformal |
| Generic frequency identifies finite catalog | Application of classical uniqueness theorem | 02-resolution README; theorem application not independently audited |
| Uniform resource bound for small displacement | Analytic; independently checked | 02-resolution; 04-independent-review |
| Extra optimal cost specifically due to homometry | NOT established; matched numerical control nearly identical | 04-independent-review/verif2.py |
| Adaptive bound | Analytic; follow-up AI review reported; human review pending | 03-addendum; follow-up review summary below |
| Common phase average retains relative information | Analytic + numerical selected pairs; follow-up AI review reported; human review pending | 03-addendum; follow-up review summary below |
| Unknown time origin | Exact selection rule under ideal unbounded averaging; quantitative follow-up reported only | NOTE §5.1; follow-up review summary below |
| Physical origin of time or quantum gravity | NOT established | Outside scope |
| Novelty | NOT established | References and expert assessment pending |

## Independent control (provided outputs, not new runs)

| r | Homometric pair, optimal binary copies on grid | Nonhomometric control, optimal binary copies on grid |
|---:|---:|---:|
|1|164|159|
|2|4646|4645|
|3|796981|796983|
|4|61419090|61409790|
|5|4204290282|4204207566|

The counts are binary Helstrom thresholds for the best sampled frequency, not globally optimized or catalog-identification costs. Counting-only figures for the control in salida_verif3.txt are necessary (lower) Bhattacharyya bounds, not sufficient bounds or exact minimum counts. The homometric occupation distributions coincide identically. The independent scripts report max deviation 4.09e−15 for asymmetric pulses, fidelity test error 8.88e−16 and transfer/ODE discrepancy 2.02e−14. No original SHA256SUMS was supplied with the independent review; this consolidation records hashes of the extracted files without implying independent authentication.

The supplied numerical work is floating point, not interval arithmetic. The consolidated quick check uses a fresh direct ODE test and exact integer autocorrelations; it is not a full rerun of historical scans. See verification.json.

## Follow-up AI review (reported 2026-12-01)

The project owner relayed Claude's analytic and independent-integrator review of the common-phase distances, general fidelity and classical adaptive bound. It also reported that an unknown time delay removes the phase advantage for two incommensurate frequencies under complete averaging, and that commensurate tests retained weaker discrimination (reported 10–700× for a 2:1 frequency pair and 230–3200× for three equally spaced frequencies with both nuisance parameters). These numerical factors are review-reported comparisons only: the new source code, precise settings and raw outputs have not been supplied in this exchange, so they have not been reproduced or adopted as general bounds. The exact analytic averaging assumptions and selection rules are specified in NOTE §5.1. Human expert review remains pending.

The literature comparison was strengthened after inspecting Schmidt–Floerchinger's Appendix A and Kim et al.'s introduction and formalism. Complex transmission equality is itself already present in both antecedents under their respective hypotheses. No priority claim is made.

## Nonconformal extension (v0.1.2)

The Gemini review suggested that minimally coupled scalar and source-free tensor modes necessarily break the occupation degeneracy. For this specific compact-pulse construction that is not so: the real effective potential still consists of translated identical pulses, as shown in NOTE §8. The 48-integration check is archived with its original manifest. It is not a new independent review and no full historical sweep was rerun for this repository update. The original resolution and inverse-scattering claims retain their original hypotheses.
