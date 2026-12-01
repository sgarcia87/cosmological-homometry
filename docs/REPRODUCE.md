# Reproduction

Run `sha256sum -c SHA256SUMS` and `python verify.py` from repository root. For full historical reproduction, copy the archive first (scripts overwrite outputs):

```sh
cp -r archive /tmp/cosmo-archive
cd /tmp/cosmo-archive/01-construction
python test.py
python independent.py
cd ../02-resolution
python phase.py
python bound_check.py
cd ../03-addendum
python check.py
cd ../04-independent-review
python verif.py
python verif2.py
python verif3.py
cd ../05-nonconformal
python code/check_nonconformal.py
```

Run the independent review scripts from their own directory; they load each other's source. Compare regenerated numerical results with stored JSON/CSV/text using tolerances, not exact output hashes across platforms. The original manifests validate the archived bytes, not the numerical truth. The top-level manifest validates this consolidated snapshot. The nonconformal check rewrites its JSON results; run it in the copied archive. The root verification JSON remains the historical v0.1 quick-check output.
