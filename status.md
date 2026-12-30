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


### Against QPET (the baseline that matters)

QPET (Liu et al. 2025) is the closest published system: it bounds the error of a
derived quantity over fixed blocks, and its regional mode takes the same block
edge we use. Run on Isabel at 20^3 bounding the mean of x^2, with `-M` set so
both methods hold the same point-wise bound, each at its best operating point:

| field | codec | layer bits/pt | QPET bits/pt | ratio | layer E err | QPET E err |
|---|---|---|---|---|---|---|
| P      | sz3 | 0.515 | 0.884 | **0.58x** | 1e-15 | 1.00e-04 |
| P      | zfp | 1.741 | 1.033 | 1.69x | 1e-15 | 1.87e-04 |
| QCLOUD | sz3 | 0.656 | 0.369 | 1.78x | 1e-15 | 5.75e-05 |
| QCLOUD | zfp | 0.919 | 0.692 | 1.33x | 1e-15 | 3.88e-05 |

**Exactness costs 1.33-1.78x, and in one configuration costs nothing.** That is
the cost claim. The 0.57-2.41% sidecar figure measures the layer against the
same codec without it, which is not an alternative anyone would weigh.

Two details worth keeping:

- QPET hits its requested tolerance exactly (1.00e-02, 1.00e-03, 1.00e-04). No
  over-delivery, so the comparison is honest on the error axis.
- On QCLOUD its two tolerance settings give byte-identical files: the point-wise
  bound is already tighter than the QoI bound needs, so its machinery never
  engages. Where a field is sparse and the data bound tight, an approximate
  scheme has nothing left to optimise.

Without `-M` the comparison is meaningless and favours QPET by 2-3x, because it
spends bits only on the derived quantity while the layer also holds the field.
Build: cmake pulls SZ3/SZo/ZFP/SPERR itself (`cmake -S . -B build && cmake
--build build -j`). CLI: `-b <backend> -f -3 nx ny nz -i <in> -q "x^2"
-r <edge> -m REL <tol> -M ABS <bound> -z <out>`.

### Operating point: ZFP quantises to bit planes

ZFP settles on the bit plane below whatever absolute tolerance is requested, so
it systematically under-delivers and the naive operating point overpays. P:

| request | achieved | corrected | violations | bits/pt |
|---|---|---|---|---|
| 1x  | 0.206 | 0.206 | 0      | 2.899 |
| 2x  | 0.425 | 0.419 | 0      | 2.268 |
| 4x  | 0.792 | 0.783 | 0      | 1.741 |
| 8x  | 1.604 | 1.600 | 3443   | 1.329 |
| 16x | 3.659 | 3.650 | 68603  | 1.022 |
| 32x | 6.854 | 6.805 | 498397 | 0.802 |

**The correction never breaks.** Corrected tracks achieved at every multiplier
out to 32x and is marginally better than the codec alone; the layer introduces
no violation anywhere. Violations past 4x are the codec exceeding the science
tolerance because it was asked to. Last safe request: 4x for P (1.741 bits/pt
against 2.899), 2x for QCLOUD.

An earlier theory -- that ZFP's unused headroom is what makes the correction
free, so recovering it would cost the guarantee -- is **wrong**. max|s-1| is
0.0019 on P/zfp. There is nothing to spend.

### Region I/O

Payload bytes per block divided by the 24 the sidecar reads. Scales with block
volume and with codec bitrate.

| B | zfp | sz3 |
|---|---|---|
| 20 | 42-174x | 20-38x |
| 25 | 93-422x | 25-58x |
| 50 | 672-2972x | 160-412x |

Against the raw array instead: 1333x (20^3, f32), 41667x (50^3, f64). Not the
comparison that matters -- anyone holding the raw array has no use for this.

The README's 92x-5742x is ZFP-only; including SZ3 the floor is 20x, because
SZ3's smaller payload is what the fixed sidecar replaces. 5742x is U/zfp
extrapolated to 64^3. Note the tension: tuning ZFP from 1x to 4x cuts the
bitrate by a third and cuts this ratio by the same factor. Compressing harder
and reading regions cheaply pull against each other.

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

- **The "headroom economics" theory.** The idea that ZFP's correction is free
  *because* it leaves error budget unused, so recovering that budget (as QPET
  does by auto-tuning) would cost the guarantee. Measured: at a 32x looser
  request the correction is still free and still introduces no violation.
  max|s-1| on P/zfp is 0.0019 -- the stretch term is negligible outright, not
  conditionally. Tuning the request for size is free money.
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

- [ ] **Non-block-aligned region queries** -- not implemented. Current claims
      cover any *union of blocks*. Do not overstate this.
- [ ] **NYX** as a second benchmark. The draft's weakest point is that
      everything is Isabel; this is the one a referee will press.
- [ ] **Two quadratics (energy + enstrophy) simultaneously.** Three
      constructions attempted, none works on smooth fields, and the gap between
      what a degrees-of-freedom count suggests and what the constructions reach
      is unexplained. Open question, not a known limitation.
- [ ] **Extrema overshoot.** Codecs return values outside the original's range;
      a downstream clamp then silently discards error the invariants were
      computed before. The correction can worsen it, since s>1 stretches
      excursions outward. Observed causing silent data loss in one test.
- [ ] **Re-measure region I/O** at 100x500x500 (README figures are from grids
      no larger than 96x256x256).
- [ ] **float32 sidecar** -- would halve the cost if mu survives it. The mean
      must be pinned exactly for the mass argument, so the question is whether
      f32 is exact enough relative to the data's own precision.
- [ ] **MGARD** as a fourth codec; **SZ3 predictor sweep**
      (`LORENZO_REG`, `INTERP`, `NOPRED`).
- [ ] **GPU / large-scale run** -- Martin's SLEEK, if he takes it up.
- [ ] Figures: the over-delivery sweep (the non-monotone QCLOUD excursion is
      far more legible as a curve crossing the tolerance line), and
      error-vs-bitrate against QPET.

---

## Related work to position against

All five read in full as of 30 Dec 2026. Positioning rests on two axes: whether
the region must be fixed at compression time, and whether the result is exact.
Every published system is approximate; only TOPIQ lets the region be chosen
afterward. The remaining cell is empty.

- **Tyree et al., *Compression Safeguards: building trust into lossy data
  compression*, GMD 19(22) 11265-11335, DOI 10.5194/gmd-19-11265-2026,
  published 25 Nov 2026.** Codec-agnostic wrapper; declared requirements
  (point-wise abs/rel/ratio, derived QoIs, sign and value preservation,
  stencils); corrections as point-wise binary differences, one pass from
  intersected safe intervals; requirements may vary by region. States that its
  implementation "does not yet support preserving global safety requirements"
  and lists them as future work needing "iterative or incremental corrections";
  also provides no unbiasedness safeguard. No decode-free reading, no per-block
  statistics stored. **The closest prior art names our contribution as an open
  problem** -- the ideal citation relationship. Robert Underwood is a co-author.
- **QPET (Liu et al. 2025), VLDB vol 18 / arXiv 2412.02799.** Bounds the error
  of a derived QoI, including the mean of x, x^2, x^3 over fixed blocks.
  Point-wise bounds from a 2nd-order Taylor approximation plus, for multivariate
  QoIs, a probabilistic argument at confidence beta that the paper says gives no
  strict guarantee alone; the strict bound comes from a validation pass that
  decompresses, measures, and losslessly stores out-of-bound points until it
  holds. Outliers under 1% in their experiments, no formal scaling law. One QoI
  per run; mean + second moment together not evaluated. Evaluated at 4^3 blocks.
  **The real competitor. Bring this one to the attorney, not Tyree.**
- **TOPIQ, arXiv 2608.26912 (2026).** Closest in architecture: stores per-block
  error metadata (data mean and variance, error bias, error variance,
  data-error covariance, spatial correlation index), ~9 KB per CESM field,
  <0.1% of the data, and answers QoI queries at O(1) with **no decompression**.
  Output is a calibrated confidence interval, "statistical, not deterministic".
  So per-block metadata with decode-free regional aggregates **is published** --
  claim exactness, not the architecture.
- **MGARD-QoI.** Bounded linear functionals on a regular grid, mass included.
  Computes an operator norm R_s and compresses at tau/R_s so the derived error
  is bounded. Linear only; energy out of scope. Mechanism is over-delivery,
  which our Isabel results show is insufficient for exactness.
- **Qin et al., CIKM '26.** QoIs are point-wise (max over grid points of a
  per-point transformation), statistics global not per-block, reconstruction
  still happens. No integrals anywhere. Not a competitor on either axis.
- Also: Gong et al. SC24 (progressive, MGARD-based, bounded); Li et al.
  *EXaCTz* arXiv 2604.01397 (topological invariants, not integral ones);
  bias-correction line (Enhancing ZFP, DRBSD-5 climate) -- targets the linear
  integral statistically, distinct mechanism.

**Our own prior work:** Parks & Burtscher, *Codec-Agnostic Exact Conservation in
Lossy Scientific Data Compression*, IWBDR-6 at IEEE Big Data 2026. Global
integrals exact across four codecs, 1D/2D/3D, single and multiple invariants.
One correction has one degree of freedom, so it pins a total while leaving
sub-regions wrong: on Isabel the worst sub-region was still 4.6% off with the
global total exact. That gap is what the region-resolved layer addresses.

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
