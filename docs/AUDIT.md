# Audit and claim register

| Claim | Status | Evidence |
|---|---|---|
| Exact equal classical boundary observations | Analytic, original report | 01-construction README; geodesics.csv |
| Exact α and N for recursive families | Analytic, independently checked | 01-construction; 04-independent-review/verif.py, salida_verif.txt |
| Asymmetric pulse generalization | Analytic; independently checked to r=4 | 04-independent-review |
| Generic frequency identifies finite catalog | Application of classical uniqueness theorem | 02-resolution README; theorem application not independently audited |
| Uniform resource bound for small displacement | Analytic; independently checked | 02-resolution; 04-independent-review |
| Extra optimal cost specifically due to homometry | NOT established; matched numerical control nearly identical | 04-independent-review/verif2.py |
| Adaptive bound | Analytic extension, external audit pending | 03-addendum |
| Common phase average retains relative information | Analytic + numerical selected pairs; external audit pending | 03-addendum |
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

The counts are binary Helstrom thresholds for the best sampled frequency, not globally optimized or catalog-identification costs. Counting-only figures for the control in salida_verif3.txt are sufficient Bhattacharyya bounds, not exact minimum counts. The homometric occupation distributions coincide identically. The independent scripts report max deviation 4.09e−15 for asymmetric pulses, fidelity test error 8.88e−16 and transfer/ODE discrepancy 2.02e−14. No original SHA256SUMS was supplied with the independent review; this consolidation records hashes of the extracted files without implying independent authentication.

The supplied numerical work is floating point, not interval arithmetic. The consolidated quick check uses a fresh direct ODE test and exact integer autocorrelations; it is not a full rerun of historical scans. See verification.json.
