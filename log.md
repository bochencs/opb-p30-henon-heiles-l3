# Verification and search record

## Accepted certificate — December 14, 2026

| Item | Value |
|---|---|
| Energy | 10259/200000 |
| Certificate SHA-256 | `97d4944802f8f1d18c2878c1d2eedca836dbf140547241b9021058e3307775ff` |
| Official checker SHA-256 | `b298d6cf4bb78883f90d2257798184f40b63784525f1d75853698fc309eafc16` |
| Graph | 200 vertices, 201 edges |
| Global settings | order 28, step 0.068, 176 bits, model degree 2 |
| Initial segments | 1 per edge, adaptive subdivision by the checker |
| Workers | 4 |
| Elapsed | 152.8 s reported by checker; 154.22 s wall clock including static verifier |
| Platform | Darwin arm64, Python 3.13.13, Apple clang 21.0.0 |
| Search dependencies | NumPy 2.5.5, SciPy 1.18.1, mpmath 1.3.0 |

The command `python3 -B verify.py --checker "$HH_TESTS/check.py"` launched the unmodified checker on `submission/`. Its complete JSON result was:

```json
{"valid": true, "level": "A", "milestone": "L3", "score": 50.0573, "message": "all 201 covering relations verified at E = 10259/200000 (= 0.05129500); covering graph has an irreducible component of 200 h-sets with spectral radius >= 1.019079, so the Poincare map has topological entropy >= 0.018899; 2166 segment integrations, 153s; records: built-in copy (no organiser records file)", "certified_E": "10259/200000", "records_version": "d97901d18c0e", "segment_integrations": 2166, "work_units": 419700000000.0, "seconds": 152.8, "entropy_lower_bound": 0.018899}
```

Static verification succeeded under `-B`, `-BO` and `-BOO`. Regeneration followed by `cmp` gave identical bytes. The graph-specific integer bound in `Proof.md` is sharper than the checker's general bound. The checked score and records version above come directly from this run.

## Search results

The first accepted interior loop was at 0.05132 (230.4 s, score 49.9618). Its SHA-256 was `695c45bb0583ddb8c5eee9e1340cf365b3b81ff0906365d48397ad2b305ca754`. The final loop uses different phases and tighter saddle padding. Its 198 internal transitions, two connections to box 0 and one self-loop account for the 201 verified relations.

For the finite periodic search, `scratch/survey.py` starts a Jacobian-based solver at 169 section seeds for each trial period from 1 to 5. At each of 0.040, 0.045 and 0.050 it found seven distinct fixed points, three hyperbolic, and no additional primitive periodic points. The three saddle multipliers agreed numerically at each energy.

The table reports numerical diagnostics, not interval bounds. The splitting proxy is the first harmonic amplitude of the product of local saddle coordinates at four launch phases. The final column is a length extrapolation for the interior family, **not** a minimum count. Let $a$ denote the proxy, $d$ the logarithm of the unstable multiplier, and use subscript 0 for the accepted control at 0.05132. The model uses one logarithmic delay for passage near B and two for the narrow return through A:

```math
L_{\mathrm{model}}=2+\frac{198d_0+3\log(a_0/a)}{d}.
```

| Energy | Multiplier | Splitting proxy | Model count |
|---:|---:|---:|---:|
| 0.05132 | 1.3864744 | 1.608364e-12 | 200.0 |
| 0.050 | 1.3682534 | 4.687859e-13 | 220.2 |
| 0.045 | 1.3039190 | 1.832149e-15 | 322.4 |
| 0.042 | 1.2687009 | 2.834740e-17 | 411.8 |
| 0.040 | 1.2465591 | 1.115644e-18 | 488.6 |
| 0.038 | 1.2254497 | 2.813610e-20 | 583.8 |

At 0.051294, the seed `-62 62 .7 .46 1.001` produced a negative sampled exit margin near box 65. Several 0.050 shots matched, but the quadratic width iteration diverged. At 0.045, `-40 40 .22 .45` and `-39 40 .35 .75` matched with approximate end stretches 41.4 and 52.8; neither width fit succeeded. At 0.040 the seed `-15 15 .2 .5` failed during shooting. These failures were in candidate construction, before interval subdivision. Increasing the initial segment count can tighten enclosures of a valid covering; it cannot change an actual image of an exit edge.

The lowest accepted energy in this search is 0.051295. The target below 0.046 and the L4 energy 0.040 remain open for this construction. The numerical searches give no exclusion theorem for other geometries or energies.
