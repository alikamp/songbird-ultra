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

### Point-wise tolerance: the error decomposition

Confirmed on Hurricane Isabel (100x500x500, timestep 48, fields P / TC /
QCLOUD / U, B=20, full 3D, 3125 blocks per field, 25M points).

The corrected value decomposes exactly as

    corr - blk  =  (mu - mean(hat))  +  (s-1)*r  +  (hat - blk)
                     mean shift         stretch     codec error

Only the third term is bounded by the tolerance. `r` is the decoded block's
deviation from its own mean -- the **signal**, not the error -- so the stretch
term scales with the block's dynamic range and is unbounded by tau.

Measured maxima, as multiples of the requested tolerance (0.02 sigma):

| field / codec | codec | mean shift | stretch | max abs(s-1) | observed total |
|---|---|---|---|---|---|
| QCLOUD / sz3 | 1.000 | 0.109 | **2.971** | 1.3154 | 3.626 |
| P / sz3      | 1.000 | 0.276 | **0.656** | 0.2227 | 1.648 |
| QCLOUD / zfp | 0.325 | 0.002 | 0.082     | 0.9908 | 0.324 |
| P / zfp      | 0.206 | 0.003 | 0.012     | 0.0019 | 0.206 |

**The stretch term dominates under SZ3 and is negligible under ZFP.** Not
because ZFP's `s` stays near 1 everywhere -- QCLOUD/zfp reaches abs(s-1) =
0.99 -- but because ZFP's deviations land on low-amplitude blocks where `r` is
small. SZ3 saturates its tolerance uniformly, which damages block variance
most where the signal sits nearest the tolerance, i.e. exactly where `r` is
largest. The two error sources are anti-correlated under ZFP and correlated
under SZ3.

Consequence: **a point-wise guarantee requires constraining `s`, not loosening
the codec.** Clamping `s` into its feasible interval is the only mechanism
that produced max/tol = 1.000 in every configuration tested. It is structural,
not a fallback.

### Isabel 3D, 0.02 sigma, B=20

| field | codec | plain | corr | clamp | violations | E corr | E clamp |
|---|---|---|---|---|---|---|---|
| P      | zfp | 0.206 | 0.206 | 0.206 | 0     | 7.1e-16 | 7.1e-16 |
| P      | sz3 | 1.000 | 1.648 | 1.000 | 51456 | 1.0e-15 | 4.4e-04 |
| TC     | zfp | 0.225 | 0.228 | 0.228 | 0     | 2.0e-15 | 2.0e-15 |
| TC     | sz3 | 1.000 | 1.449 | 1.000 | 44443 | 2.0e-15 | 2.6e-03 |
| QCLOUD | zfp | 0.325 | 0.324 | 0.324 | 0     | 3.5e-15 | 3.5e-15 |
| QCLOUD | sz3 | 1.000 | 3.626 | 1.000 | 10280 | 7.9e-16 | 5.7e-05 |
| U      | zfp | 0.181 | 0.182 | 0.182 | 0     | 7.9e-16 | 7.9e-16 |
| U      | sz3 | 1.000 | 1.289 | 1.000 | 75743 | 1.3e-15 | 3.7e-04 |

Violation counts out of 25M points. **ZFP carries both guarantees on every
field with no violations and no headroom request.** Under SZ3 the choice is
exact conservation with point-wise violations, or the point-wise bound via
clamping with energy error ~1e-4.

### Cost: the layer vs the blocking

The sidecar is tiered. Decode needs only `mu` and `s`; `E` is stored solely so
energy can be read *without* decoding (after a decode, N*mu^2 + s^2*rr = E
identically):

- `mu` (8 B/block): decode-free exact mass
- `mu, s` (16 B/block): + exact reconstruction of both invariants
- `mu, s, E` (24 B/block): + decode-free exact energy

Isabel 3D, B=20, sidecar as a fraction of the blocked stream:

| field | codec | bits/pt | blocking | 8 B | 16 B | 24 B |
|---|---|---|---|---|---|---|
| P      | zfp | 2.875 | 1.01x | 0.28% | 0.56% | 0.83% |
| P      | sz3 | 0.491 | 2.63x | 1.63% | 3.26% | 4.88% |
| TC     | zfp | 2.285 | 1.01x | 0.35% | 0.70% | 1.05% |
| TC     | sz3 | 0.321 | 5.23x | 2.50% | 4.99% | 7.49% |
| QCLOUD | zfp | 0.997 | 1.02x | 0.80% | 1.60% | 2.41% |
| QCLOUD | sz3 | 0.632 | 1.71x | 1.27% | 2.53% | 3.80% |
| U      | zfp | 4.176 | 1.00x | 0.19% | 0.38% | 0.57% |
| U      | sz3 | 0.913 | 1.67x | 0.88% | 1.75% | 2.63% |

Two separate costs, previously conflated. **Blocking** is the price of
region-resolved access and is paid whether or not the layer is used:
1.00-1.02x under ZFP, 1.67-5.23x under SZ3, whose prediction stencil loses
cross-block context. **The layer itself** costs 0.57-2.41% under ZFP and
2.63-7.49% under SZ3.

Overhead scales as 24/B^d bytes per point, making 2D the adversarial geometry:
the same QCLOUD/ZFP configuration costs **118.82%** on one 500x500 slice at
B=20, against 2.41% in 3D. Keep the 2D figure in any writeup -- it is the
honest worst case, and the sidecar there is larger than the data it annotates.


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

- **Over-delivery (`tol/k`) as a general point-wise fix.** Held on three 2D
  solver fields at k=1.25, fails on Isabel. QCLOUD/sz3 still violates at k=2.0
  (max/tol 1.307, 3 points) and the sweep is non-monotone: 1.25 -> 1.963,
  1.50 -> 2.120, 2.00 -> 1.307. Tightening the codec shrinks `hat - blk` but
  barely moves `(s-1)*r`, which is the dominant term. Dense fields do clear at
  k=1.5 (P needs 1.5, U 1.375, TC and QCLOUD 1.25 in 2D) but this is not a
  guarantee, only an observation per field.
- **The synthesis fallback is not the cause of the SZ3 violations.** It fires on
  2156 of 3125 QCLOUD blocks, but 1956 of those are all-zero (resid = 0, so the
  correction is identically zero and harmless). Re-encoding every fallback block
  at successively tighter tolerance -- 200 retried, 93 unresolved after 4096x --
  returned *bit-identical* error and violation counts. The violations come from
  the 969 structured blocks on the normal path.
- **Per-block adaptive re-encoding** therefore buys nothing for this failure
  mode, though it provably terminates (as tau -> 0, rr -> resid and s -> 1).
- **Cost-thresholded sidecar skipping** would break the guarantee precisely in
  the regions skipped. If a presence bitmap is added, the trigger must be
  *bit-identical codec output* (the block is already exact, so the sidecar is
  pure waste), never a cost threshold.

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

- Repository is **public** as of 28 December 2026, under an explicit
  all-rights-reserved `LICENSE`: readable and forkable under GitHub's terms,
  no licence granted to use it, licensing inquiries by email. No OSI licence
  has been applied — Apache 2.0's patent grant would conflict with the filing.
- **Patent pending** — U.S. Provisional Application No. 64/229,400, filed
  24 December 2026. Non-provisional deadline **24 December 2027**.
  The filing precedes the repository going public, so US patentability and
  foreign rights are both preserved. But the method is now published, which
  makes that deadline hard: a miss puts it in the public domain rather than
  leaving a refiling open.
- The published global layer (`conserved-field-compression`) is separate,
  Apache 2.0, and unaffected by any of the above.
