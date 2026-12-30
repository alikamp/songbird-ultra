# STATUS

Working state of the region-resolved conservation layer. Technical only —
measured results, what is open, what has been ruled out.

Last updated: 30 December 2026

---

## What the layer is

Per block, alongside the codec's own bitstream, three float64:

    mu   exact block mean
    s    correction scalar
    E    exact block energy

Decode: `y = mu + s * (hat - mean(hat))`

- **mass exact** — `mu` is stored exactly and the residual is zero-mean
- **energy exact** — `s` solves `s² = (E - N·mu²) / Σ(hat - mean_hat)²`
- **region reads exact and decode-free** — sum stored `E` or `mu` over the
  region's blocks; no decompression, no codec linked

Nothing above inspects the codec. Only the three backend classes are
codec-specific, about five lines each.

---

## Measured

### Across three codecs, 2D and 3D

Tolerance 0.02σ for ZFP and SZ3, precision 20 for fpzip. Per-block energy
error with the layer vs without:

| codec | with layer | without | rate cost |
|---|---|---|---|
| ZFP (transform, fixed-accuracy) | 2.6e-16 – 6.1e-16 | 1.6e-05 – 1.1e-04 | 1.01–1.10× |
| fpzip (predictive, fixed-precision) | 1.3e-16 – 6.1e-16 | 2.4e-03 – 3.0e-03 | 0.99–1.13× |
| SZ3 (prediction + quantisation) | 2.6e-16 – 6.1e-16 | 2.4e-04 – 9.9e-03 | 1.13–1.96× |

Eight to twelve orders of magnitude, and it holds regardless of how good the
codec is — fpzip at precision 20 is ~100× less accurate than ZFP here and the
guarantee is identical.

Rate cost is the price of region-addressability (blocks compressed
independently, plus three float64 each) against the same codec compressing the
whole array in one call. SZ3 loses most because its predictor benefits most
from long contiguous runs.

### Point-wise tolerance and headroom

The correction perturbs the codec's output by a mean shift plus a scale
stretch, so it needs slack between achieved and requested error. Codecs differ
sharply in how much they leave:

| | achieved / requested | after correction | violations |
|---|---|---|---|
| ZFP | 0.21 – 0.37 | 0.21 – 0.37 | none |
| SZ3 | **1.000, every time** | 1.07 – 1.28 | 0.11 – 0.61% of points |

Clamping `s` into its feasible interval restores the bound exactly but
surrenders the conservation on the blocks that need it — block energy error
returns to ~1e-3, roughly the uncorrected level, on 10–25 blocks of 64. At
SZ3's native operating point you can have the bound or the invariant, not both.

**The fix is headroom at the encoder.** Request `tol/k` and test against the
tolerance actually wanted:

| k | max / tol | violations | energy error | size |
|---|---|---|---|---|
| 1.00 | 1.11 – 1.28 | 0.11 – 0.61% | 1e-16 | — |
| 1.25 | 0.86 – 0.96 | **0%** | 1e-16 | 1–7% |
| 1.50 | 0.73 – 0.82 | **0%** | 1e-16 | 0–13% |

The user never sees this: they request τ and get τ, with the invariant exact.
Measured on three 2D solver fields — **not yet confirmed on Isabel**.

### Conditioning (why S_MAX exists)

`s = sqrt(resid/rr)` is ill-conditioned as `rr → 0`. ZFP and fpzip flatten a
near-uniform block outright (`rr = 0` exactly); SZ3 leaves a tiny nonzero
residual, so `s` became enormous and amplified the codec's own rounding noise —
9.8e-09 instead of 1e-16 on one field.

Fix: cap amplification at `S_MAX = 4.0` and synthesise the residual above the
cap. Restores 2.8e-16. Measured cost: none — reconstruction RMSE identical to
four digits, because the blocks a codec flattens were nearly constant already.

**The synthesis pattern must be zero-mean.** A deterministic non-zero-mean
pattern gave 1.26e-10, because a nonzero mean corrupts the
`mu + zero-mean-residual` decomposition. Currently a unit-norm checkerboard.

A single-codec test would not have surfaced any of this.

### Invariant strata

- every **linear** invariant is free once the block mean is pinned
- any **one quadratic** costs one float per block — 0% infeasible across every
  field tested
- **two quadratics** is field-dependent, limited by spectral breadth

So mass, momentum and energy together is feasible per region.

### Boundary/interior (bubble) decomposition

Splitting block coefficients into boundary and interior modes decouples the
per-block corrections. Face drift measured at exactly **0.00e+00** under 30%
random perturbation of every interior coefficient.

### Region-level findings (Hurricane Isabel)

- a global correction pins the total but leaves the worst sub-region **4.6%** off
- **extrema are silently wrong**: 41.7% of blocks overshoot their true maximum,
  91.7% undershoot their minimum — threshold queries return wrong region
  membership with no indication of error
- six-species water budget required to close at zero: **1.4e-16** from the
  sidecar against **2.0e-3** worst case from the compressed data alone
- **174 MB** sidecar indexes a 1 TB archive — 5,742× less I/O
- temporal differencing amplifies compression error by up to **103×** (TC at
  Δt = 1 h)

---

## Ruled out

Keeping these so they are not re-attempted.

- **Additive "memory hole" routing** is bit-identical to uniform quantisation
  (`counts == round(C/q)` → True). Ordering carries no information.
  Non-commuting holes under a greedy router were worse — diverged at θ ≥ 0.3.
- **MDCT coefficients into ZFP** collapses the ratio: 17–29× → 4.7–7.5×.
- **Attention-routed / band-tilted allocation** — no gain.
- **Histogram error was an artifact.** An earlier 22.7% mean L1 figure came from
  `np.histogram` silently dropping values outside the bin range. Clamped
  properly, histograms are accurate: 0.014–0.671% global, 0.042% mean per
  region. Retracted.
- **Spatial slab amplification does not hold.** Built as a proxy for temporal
  differencing; amplification stayed flat at 1–2× because growing a region
  shrinks its relative error as fast as thinning the slab raises amplification.
  Retracted. The *temporal* version is real (103× above) — the hypothesis was
  right and the proxy was wrong.
- **"Compress N× harder" oversells it.** Measured ≈2.2× at a 0.1% target. Ratio
  grows roughly logarithmically in tolerance, so this is structurally capped —
  a real gain, not a category change. Quote it with the headroom cost included.

---

## Open

- [ ] **Non-block-aligned region queries** — not implemented. Current claims
      cover any *union of blocks*. Do not overstate this.
- [ ] **Re-run tolerance/headroom on Isabel** — current numbers are the 2D
      solver corpus
- [ ] **NYX** as a second community benchmark
- [ ] **MGARD** as a fourth codec
- [ ] **SZ3 predictor sweep** (`LORENZO_REG`, `INTERP`, `NOPRED`) — does the
      1.13–1.96× rate ceiling lift?
- [ ] **float32 sidecar** — measure the accuracy/size trade
- [ ] Large-scale run

---

## Related work to position against

Published, and close enough that any write-up has to address them.

- Tyree et al., *Compression Safeguards: Building Trust into Lossy Data
  Compression*, EGUsphere preprint 2026-4266, July 2026. Codec-agnostic
  wrapper, declared requirements, corrections stored as differences,
  requirements that vary by region. **Closest prior art.** Bounds declared
  requirements rather than making anything exact; does not address conserved
  quantities directly; decode-free reading not established.
- Qin et al., *Accelerating Scientific Data Analytics Using Reconstruction-Free
  Error Control*, CIKM '26, November 2026. Uses global statistics from the
  original data to bound QoI error before reconstruction. QoIs are **pointwise**
  (`max_i |f(x_i) − f(x̂_i)|`), not integrals; bounds are conservative, not
  exact; statistics are global, not per-block; reconstruction still happens.
- Gong et al., *Error-controlled progressive retrieval of scientific data under
  derivable quantities of interest*, SC24. Progressive, MGARD-based, bounded.
- Li et al., *EXaCTz*, arXiv 2604.01397, April 2026. Corrects lossy-compressed
  data to preserve extremum graphs and contour trees — topological invariants
  rather than integral ones, same post-hoc correction shape.
- Bias-correction line: Enhancing ZFP (SIAM), and the DRBSD-5 climate paper.
  Bias correction targets the *linear* integral statistically; the rescale
  removes the *quadratic* residual deterministically. Distinct mechanisms.

---

## Files

| file | what it is |
|---|---|
| `songbird_layer.py` | canonical layer, dimension-general, three codecs |
| `tolerance.py` | tolerance violation + clamped-`s` variant |
| `tol_headroom.py` | over-delivery fix, `tol/k` sweep |
| `sz3py.py`, `szwrap/sz3wrap.cpp` | SZ3 ctypes binding and C++ wrapper |
| `BUILD_SZ3.md` | SZ3 build, step by step |
| `corpus.py` | generates `data/*.npy` solver fields |

ZFP and fpzip need no compilation (`pip install zfpy fpzip`). SZ3 has no PyPI
package — see `BUILD_SZ3.md`.

---

## Constraints

- Repository is **private**. Licensing is unresolved; the Apache 2.0 patent
  grant would conflict with the filing, so no OSI licence has been applied.
- **Patent pending** — U.S. Provisional Application No. 64/229,400, filed
  24 December 2026. Non-provisional deadline **24 December 2027**.
- The published global layer (`conserved-field-compression`) is separate,
  Apache 2.0, and unaffected by any of the above.
