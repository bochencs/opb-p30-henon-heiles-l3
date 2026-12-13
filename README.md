# Hénon–Heiles: a 200-box return-map certificate

At **E = 10259/200000 = 0.051295**, the official checker verified all 201 coverings in 152.8 seconds with four workers (L3, score 50.0573). The certified graph gives entropy greater than 0.019687895383976 per return.

The submission is `submission/certificate.json`. It specifies 200 disjoint section boxes, a directed ring with a self-loop at box 0, and one global integration configuration. `Proof.md` derives the entropy estimate. `log.md` records the checker output and search results.

## Verify

From the package root, using Python 3:

```sh
python3 -B verify.py
python3 -BO verify.py
python3 -BOO verify.py
python3 -B verify.py --checker "$HH_TESTS/check.py"
```

Set `HH_TESTS` to the directory containing the original task checker. The first three commands use only the standard library. They validate the specific ring-and-loop schema, rational geometry, graph and entropy calculation. The fourth also launches the supplied checker with `RSI_CHECK_WORKERS=4`, displays its output and requires an affirmative verdict at the same energy. The interval calculation is essential: static verification alone says nothing about the truth of a claimed covering.

## Reproduce the search

The search uses Python with NumPy, SciPy and mpmath, plus a C++17 compiler. The saved rational certificate is the proof input; the floating-point search is unnecessary for checking it. To generate a separate candidate without replacing that input:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export RSI_CHECK_WORKERS=4
clang++ -O3 -std=c++17 -shared -fPIC scratch/map.cpp -o scratch/map.so
clang++ -O3 -std=c++17 -shared -fPIC -ffp-contract=off -DPRECISE scratch/map.cpp -o scratch/dd.so
python3 -B scratch/loop.py .051295 -62 62 .7 .46 1.003 28 0.068 176 2 scratch/rebuilt
cmp submission/certificate.json scratch/rebuilt/certificate.json
python3 -B "$HH_TESTS/check.py" scratch/rebuilt
```

The negative first index selects the interior excursion. The two absolute indices and the two phase guesses initialize the shooting variables. The next parameter scales the fitted quadratic losses. The final numeric arguments give Taylor order, nominal step, fixed-point bits and edge-model degree. Floating-point libraries can change the last digits; verify any regenerated file independently. `scratch/survey.py` runs the separate periodic-point and splitting diagnostics.

## Geometry of the search

The central saddle A lies on the reversal line. A forward launch from A and a reversed launch from its other unstable branch are matched near the upper saddle B. The match is a passage near B, not a second branching box. A multiple-shooting correction makes the 199 excursion centers nearly consistent under the return map. The first and last centers connect to opposite ends of the shifted saddle box.

The search transports an exit vector forward and an entry vector backward. In these moving coordinates the nominal linear map is the identity. Centered second differences estimate each local quadratic map. The iteration shifts centers, transports the axes again using the displaced Jacobians, and fits edge widths to the estimated variation. On a fixed exit or entry edge the quadratic becomes a scalar parabola. Its two endpoints and any interior stationary point determine a midpoint correction and a half-range loss. The exit losses accumulate backward and the entry losses forward. This replaces a fixed geometric loss at every return. The finite iteration and subsequent sampling select candidates; the interval tests decide acceptance.

The search source scripts are under `scratch/`. Only `submission/` is passed to the checker for the reported result.
