# songbird-ultra

**Exact conserved quantities for any sub-region of a compressed scientific field, read without decoding it.**

Patent pending. U.S. Provisional Application No. 64/229,400, filed 24 December 2026

The groundwork is our published layer, [*Codec-Agnostic Exact Conservation in
Lossy Scientific Data Compression*](https://github.com/alikamp/conserved-field-compression)
(Parks & Burtscher, IEEE Big Data 2026): a closed-form correction that makes a
field's total integral exact after any error-bounded lossy compressor — over any
codec, from two stored scalars per field.

An exact total is a different guarantee from an exact sub-region, and sub-regions
are what analysts query: a storm cell, a cluster, a wake, a slab. A global
correction redistributes error rather than removing it, so it can pile up in one
region and cancel against another. On Hurricane Isabel, the worst case sub-region
still sits 4.6% off after the total has been pinned exactly.

That gap is what this repository closes.

| field | global E error after correction | worst region, no correction | worst region, global correction | worst region, per-block |
|---|---|---|---|---|
| diffusion_blobs | 2.22e-16 | 4.586% | 4.391% | **0.000%** |
| kolmogorov_synth | 1.11e-16 | 3.375% | 1.459% | **0.000%** |
| ns2d_turbulence | 0.00e+00 | 2.371% | 1.678% | **0.000%** |
| shear_layer | 1.11e-16 | 4.781% | 4.598% | **0.000%** |

A single global scale pins the total to 2e-16 while leaving the worst sub-region off by
4.4–4.6% on smooth fields — barely moved from doing nothing. Cost to upgrade from one
guarantee to the other: **one float per block.**

(`0.000%` in that last column is three-decimal rounding of a relative error around 1e-16,
not exactness in a stronger sense than the tables further down. Every "exact" claim in
this repo means *to float64 round-off*.)

This repo is the storage-case mechanism: which conserved quantities can be made exact
per region, how, and where the boundary is.

---

## What changes for someone using an archive

Before, reading a conserved quantity for part of a compressed dataset meant fetching that
region's bytes, running the codec, and accepting an approximation. Now it is read
directly, exactly, without decompressing anything.

| | before | after | change |
|---|---|---|---|
| accuracy vs the original | 3.1e-05 avg, 1.0e-04 worst | exact | approximate → exact |
| I/O per region query | the region's compressed bytes | 8 bytes per block | 92×–5,742× less |
| query time | decompress + sum | sum | tens of times faster |
| storage | baseline | +3 float64 per block | 1.00–1.31× with ZFP |

The I/O figure is the robust one — it is a property of the layout and widens with block
size (92× at B=8, 720× at B=16, 5,742× at B=32). The timing figure comes from a Python
implementation and would move with a real one.

The consequence worth leading with: **a 1 TB compressed archive screens from a 174 MB
sidecar.** The conservation summary of a terabyte fits in memory, which turns a batch job
into an interactive one.

### Budget closure — the sharpest case

Isabel ships all six hydrometeor species, so the sum of the species against the summed
field is a real atmospheric closure check, and it is a quantity that **must be exactly
zero**:

```
residual from the codec  : median 3.679e-06   worst 2.013e-03
residual from the sidecar: median 1.403e-16   worst 7.330e-16
```

Four parts per million typically is fine for most science. A **0.2% residual on a budget
that must be zero** is the kind of number that makes a reviewer ask whether your closure
is physics or compression artifact. That is the case this removes, and it needs no
multiplier to state.

### Why differences are where it bites

A conservation check is a difference of two large nearly-equal quantities, and
differencing amplifies relative error by the ratio of total to change. Measured on
consecutive Isabel timesteps, same region, ZFP at 0.02σ:

| field | Δt | change / total | error on the quantity | error on the change | amplification |
|---|---|---|---|---|---|
| TC | 1 h | 0.136% | 8.8e-06 | 9.1e-04 | **103×** |
| TC | 4 h | 0.301% | 8.8e-06 | 5.2e-04 | 58× |
| CLOUD | 1 h | 32.6% | 1.3e-05 | 8.3e-05 | 6× |
| CLOUD | 4 h | 68.5% | 1.3e-05 | 4.3e-05 | 3× |

Amplification tracks 1/(relative change) across both fields, both quantities and three
intervals. **The slower a quantity varies, the worse the corruption of its change** — so
nearly-conserved quantities are the worst case, and nearly-conserved quantities are
exactly what conservation checks are about. From the sidecar every one of those is 0.

Two honest bounds on this. Codec errors at adjacent timesteps are correlated, so they
partly cancel — the naive prediction for TC at Δt=1 is ~700× and the measurement is 103×.
And the same geometry does *not* amplify for spatial slab differences, where growing the
region shrinks its relative error as fast as the thinning difference raises the
amplification; those cancel and the factor stays at 1–2×.

### What that is worth in compression ratio

Removing the tendency constraint lets you compress to whatever the *field* needs rather
than what its differences need. At matched tendency accuracy:

| target | tendency-limited | field-limited | gain |
|---|---|---|---|
| 5% | 85.1× | 110.3× | 1.3× |
| 1% | 58.6× | 110.3× | 1.9× |
| 0.1% | 26.2× | 58.6× | **2.2×** |

About 2×, consistent across TC and CLOUD, growing as the target tightens. It is capped
structurally and more work will not raise it: TC's amplification is ~5×, so the layer
buys 5× looser tolerance, but compression ratio grows roughly *logarithmically* in
tolerance, so 5× of tolerance headroom converts to under 2× of ratio. Halving an archive
at equal science is a real budget line; it is not a category change and should not be
sold as one.

---

## It's a layer, not a codec

The guarantee rides on top of whatever codec a facility already runs. Nothing in it
inspects the codec's internals. Per block, alongside the codec's own bitstream, store
three numbers — the exact block mean `mu`, one correction scalar `s`, and the block's
exact energy `E` — and decode the block as `mu + s*(block_hat - mean(block_hat))`.

Mass is exact because `mu` is stored exactly and the residual is zero-mean. Energy is
exact because `s` was solved to make it so, `s² = (E - N·mu²) / Σ(block_hat - mean_hat)²`,
taking the **positive** root so the fluctuation field keeps its sign, and clamping the
numerator at zero before the square root — Cauchy–Schwarz guarantees it is non-negative
analytically, but rounding can put it a hair below for a near-constant block, and the
clamp is what stops that becoming a `NaN`.
Region reads need no decompression at all: sum the stored `E` or `mu` over the region's
blocks, and the correction guarantees the data you decompress actually carries them.

Measured over **three codecs of three different algorithm classes**, in 2D and 3D, from
one dimension-general implementation:

**ZFP** — transform, fixed-accuracy (tolerance 0.02σ)

| field | dim | B | mass | E block | E region | E plain | rate | synth |
|---|---|---|---|---|---|---|---|---|
| astro_2d | 2 | 32 | 1.97e-16 | 2.55e-16 | 5.36e-16 | 1.58e-05 | 1.04× | 0.0% |
| fmri_slice | 2 | 32 | 2.81e-16 | 2.69e-16 | 3.97e-16 | 5.57e-04 | 1.05× | 16.7% |
| ns2d_turbulence | 2 | 32 | 5.32e-16 | 3.51e-16 | 3.06e-16 | 1.65e-04 | 1.03× | 0.0% |
| fmri_3d | 3 | 16 | 5.37e-16 | 2.76e-16 | 4.90e-16 | 6.59e-05 | **1.01×** | 16.7% |
| fmri_3d | 3 | 8 | 6.67e-16 | 6.09e-16 | 1.59e-15 | 1.10e-04 | 1.10× | 33.0% |

**fpzip** — predictive, fixed-precision (precision 20)

| field | dim | B | mass | E block | E region | E plain | rate | synth |
|---|---|---|---|---|---|---|---|---|
| astro_2d | 2 | 32 | 9.85e-17 | 1.28e-16 | 3.55e-16 | 2.88e-03 | 1.04× | 0.0% |
| fmri_slice | 2 | 32 | 4.68e-16 | 2.69e-16 | 5.27e-16 | 2.70e-03 | **0.99×** | 16.7% |
| ns2d_turbulence | 2 | 32 | 3.99e-16 | 5.27e-16 | 4.38e-16 | 2.95e-03 | 1.06× | 0.0% |
| fmri_3d | 3 | 16 | 4.29e-16 | 4.15e-16 | 3.33e-16 | 2.38e-03 | 1.01× | 16.7% |

**SZ3** — prediction + quantisation, absolute error bound (0.02σ)

| field | dim | B | mass | E block | E region | E plain | rate | synth |
|---|---|---|---|---|---|---|---|---|
| astro_2d | 2 | 32 | 1.97e-16 | 2.55e-16 | 3.93e-16 | 2.44e-04 | 1.59× | 0.0% |
| fmri_slice | 2 | 32 | 2.81e-16 | 2.69e-16 | 3.97e-16 | 5.04e-03 | 1.44× | 16.7% |
| ns2d_turbulence | 2 | 32 | 4.26e-16 | 3.51e-16 | 4.18e-16 | 1.44e-03 | 1.38× | 0.0% |
| fmri_3d | 3 | 16 | 6.44e-16 | 4.84e-16 | 6.35e-16 | 9.95e-03 | 1.13× | 0.0% |

`E plain` is the same quantity without the layer, so the layer buys eight to twelve orders
of magnitude on per-block energy. The guarantee doesn't depend on how good the codec is —
fpzip at precision 20 is ~100× less accurate than ZFP here and lands at the same 1e-16.

`rate` is the price of region-addressability: blocks compressed independently, plus three
float64 per block, against the same codec compressing the whole array in one call. Values
below 1.00× are real, not a denominator bug — fpzip alone, with none of this layer's code
involved, compresses some fields *smaller* in blocks than whole. Two candidate
explanations (predictor-state resets, and per-block homogeneity) were tested and neither
held: blocking cost correlates **+0.27** with field heterogeneity, the opposite sign the
homogeneity account predicts. The effect is measured and currently unexplained. It's
**codec-dependent** — 1.01–1.10× for ZFP, 0.99–1.13× for fpzip, but 1.13–1.96× for SZ3,
whose predictor benefits most from long contiguous runs and so loses most from blocking.
Larger blocks narrow the gap.

### Validated on Hurricane Isabel

The community benchmark (SDRBench, 100×500×500, two fields: `CLOUDf48` and `Uf48`),
cropped to 96×256×256 with a mid-depth slice for the 2D rows. Every codec, both
dimensions, both fields:

| codec | field | dim | B | mass | E block | E region | E plain | rate | synth |
|---|---|---|---|---|---|---|---|---|---|
| zfp | CLOUD | 2 | 32 | 3.99e-16 | 3.56e-16 | 3.41e-16 | 5.94e-05 | 1.10× | 65.6% |
| zfp | U | 2 | 32 | 2.95e-16 | 2.92e-16 | 2.92e-16 | 1.03e-04 | 1.05× | 0.0% |
| zfp | CLOUD | 3 | 16 | 1.40e-15 | 1.32e-15 | 1.49e-15 | 9.97e-06 | 1.04× | 56.6% |
| zfp | U | 3 | 16 | 8.28e-16 | 6.90e-16 | 3.49e-16 | 1.64e-05 | **1.02×** | 0.0% |
| fpzip | CLOUD | 3 | 16 | 1.85e-15 | 1.24e-15 | 1.34e-15 | 2.84e-03 | 1.09× | 56.6% |
| fpzip | U | 3 | 16 | 8.28e-16 | 5.17e-16 | 4.69e-16 | 2.96e-03 | 1.06× | 0.0% |
| sz3 | CLOUD | 3 | 16 | 9.79e-16 | 8.90e-16 | 1.49e-15 | 5.16e-05 | 2.27× | 0.0% |
| sz3 | U | 3 | 16 | 7.24e-16 | 5.17e-16 | 3.43e-16 | 3.27e-04 | 1.93× | 0.0% |

Mass and energy exact to 1e-16 per block and per region, on the benchmark, over three
codecs. Uncorrected error on the same quantities runs 1e-5 to 3e-3.

**The SZ3 rate ceiling sets the product's granularity.** In 3D, SZ3 costs 1.16–1.23× at
B=32, 1.93–2.27× at B=16, and 5.55–7.12× at B=8; in 2D it costs 2.25–2.59× even at B=32.
ZFP stays at 1.00–1.31× throughout and fpzip at 0.96–1.68×. So with SZ3 the usable
envelope is 32³ regions in 3D, and finer granularity needs ZFP. That is a constraint to
state up front rather than discover in deployment.

### The synthesis fallback, measured

Where a codec flattens a block outright there is no residual to scale, and a
deterministic zero-mean pattern carries the energy instead. On Isabel this fires on
56–72% of CLOUD blocks under ZFP and fpzip, so it is load-bearing on real data rather
than an edge case.

Two cases hide under "flattened" and they behave differently. A block that was genuinely
**constant** has `E = N·mu²` exactly, so the residual is zero and *nothing* is injected.
A block that was **near-constant but below tolerance** had real variation `σ`, which the
codec discarded; there the pattern carries `σ` back.

Its cost in the second case is bounded by construction: the injected per-sample amplitude
is that same `σ`, and the codec discarded it *because* it fell below tolerance.
Local RMS error on synthesised blocks goes up by exactly √2 (measured
1.111e-07 against 7.855e-08 for flattening); global NRMSE is identical to five digits.
In the emptiest region of a test field the injected standard deviation was 3.80e-07 —
1.9e-05 of the codec tolerance, and four orders below the original's own variation.
Flattening instead produces visible blocking at the same amplitude, so this replaces one
artifact with another and gains exact energy: 6e-16 against flattening's 6.4e-13.

**The pattern must be zero-mean.** A deterministic *random* pattern was tested and gives
1.26e-10 rather than 1e-16, because a nonzero mean corrupts the `mu + zero-mean-residual`
decomposition both mass and energy exactness rest on. A checkerboard and the lowest DCT
mode both qualify; anything noise-like must be centred first.

### A conditioning bug a single codec wouldn't have found

`s = sqrt(resid/rr)` is ill-conditioned as `rr → 0`. ZFP and fpzip flatten a near-uniform
block outright, giving `rr = 0` exactly, which the synthesis path already handled. SZ3
instead leaves a *tiny nonzero* residual — so `s` went enormous and amplified the codec's
own numerical noise, landing at 9.8e-09 instead of 1e-16 on `fmri_slice`. Capping
amplification at `S_MAX` and synthesising above the cap restores machine precision. Worth
recording as an argument for testing a layer like this on more than one backend.

### Two further things the archive gets wrong

**Extrema, badly.** 41.7% of blocks overshoot the true maximum and 91.7% undershoot the
true minimum. The failure mode this causes is silent: anything downstream that assumes
the compressed data respects the original's range will misplace or discard values. A test
in this repo's own development tripped on exactly that and threw away 43% of its data
without raising an error, because `np.histogram` drops values below its first bin edge
and ZFP had pushed a constant background a thousandth below it. Two more floats per block
fix it.

(Histograms themselves are *not* badly wrong, contrary to an earlier reading of that same
bug — clamped properly they come back at 0.014%–0.671% global L1 error, and 0.042% mean
per region. Distributional queries on compressed archives are in good shape.)

**Nothing is certified.** A codec's error bound is a box constraint per cell — the true
value is in `[x̂ − τ, x̂ + τ]` — and that is information nobody uses. It gives rigorous
bounds on any monotone query for free, with no sidecar at all. Measured on a real volume,
the true threshold count landed inside the box-derived interval every time, and the
ambiguous fraction was 0.002%–2.2%; only cells within τ of the decision boundary can be
wrong at all. Projecting the codec output onto the feasible set (box, plus the stored
extrema, mass and energy) also improves reconstruction NRMSE by 1.00×–1.15× for free,
without ever violating the box.

Each backend is a five-line class. Adding MGARD or anything else block-decomposable means
writing one more.

**Sidecar requirements.** `mu` and `E` must be stored as **float64** — the 1e-16 claims
are float64 round-off, and float32 scalars would cap the guarantee near 1e-7, which is
worse than some codecs' own error. The three scalars should live in a fixed-stride
sidecar rather than interleaved after variable-length codec frames, so a region query can
seek directly to a block's record without walking the stream, and so a truncated store
still has a well-formed prefix of the sidecar.

**Block-aligned regions only.** Every exactness claim here is for regions whose bounds
fall on block boundaries. An arbitrary bounding box is exact over its interior blocks and
needs its fractional rim decoded and summed directly, so the cost of an arbitrary query
scales with its surface rather than its volume. That is a property worth designing a
query API around, not a limitation to discover later.

---

## What you get, by invariant kind

The whole result splits into two regimes, and they are implemented by different parts of
this repo:

| | what it gives | how | cost |
|---|---|---|---|
| **Mass + one quadratic** | sub-region exact, codec treated as a black box | `songbird_layer.py` over ZFP, fpzip or SZ3 | three float64 per block, 1.00–1.31× rate with ZFP |
| **Mass + two quadratics** | sub-region exact including enstrophy and its face couplings | `songbird_region_reads.py` + `songbird_bubble_split.py`, own transform, not black-box | boundary/interior decoupling, and spectral-breadth limited |

The first is the practical, adoptable one. The second is where the research question lives.

### Linear invariants — free, any number

Pin each block's DC coefficient. DC *is* the block mean, so mass is exact with no
correction at all. For a vector field, each component's DC gives that momentum component
the same way — a 3D velocity field gets mass plus three momenta per block for the cost of
four unquantised numbers.

Measured per-block mass error: `6.7e-15` to `6.8e-16` across all fields and block sizes.

### Any one quadratic invariant — one float per block, always feasible

Scale the AC coefficients only, with DC pinned, so the linear invariants stay untouched
while the quadratic one lands exactly.

| field | B | infeasible blocks | per-block error |
|---|---|---|---|
| diffusion_blobs | 32 | 0.0% | 2.92e-16 |
| kolmogorov_synth | 32 | 0.0% | 4.81e-16 |
| ns2d_turbulence | 32 | 0.0% | 2.85e-16 |
| shear_layer | 32 | 0.0% | 1.67e-16 |

It need not be energy. Enstrophy alone corrects to `1.7e-16` the same way; any
positive-definite diagonal quadratic form in the block basis qualifies.

### Two quadratic invariants — field-dependent, and predictable in advance

Feasibility tracks **spectral breadth**, and a single smoothness number predicts it
before the solve is attempted. Broadband content leaves the surviving coefficients
spanning enough of the (energy, enstrophy) plane for the two-target solve to close;
steep-spectrum fields do not.

Isabel tested that prediction on data the rule had never seen, and it held — including
against my own expectation about which field would be which. `CLOUD` is *rough*
(smoothness 0.099 in 3D, 0.135 on a slice) because cloud boundaries are sharp, and the
two-quadratic solve largely closes. `U` is *smoother than my shear layer* (0.013 / 0.016)
because velocity fields are large-scale, and it does not close at all:

Nine Isabel fields in 3D at B=16, sorted by smoothness — the prediction holds as a
**gradient rather than a threshold**:

| field | smoothness | 2-quad infeasible |
|---|---|---|
| TC | 0.0017 | 100.0% |
| QVAPOR | 0.0106 | 98.4% |
| U | 0.0132 | 99.8% |
| QGRAUP | 0.0323 | 94.7% |
| QSNOW | 0.0453 | 89.4% |
| QRAIN | 0.0563 | 87.1% |
| QICE | 0.0593 | 48.5% |
| QCLOUD | 0.0967 | **24.7%** |
| CLOUD | 0.0993 | 39.0% |

Monotone except QCLOUD and CLOUD swapping at nearly identical smoothness, so feasibility
is forecastable approximately rather than sharply.

Two things that table settles. **No real 3D atmospheric field got below 24.7%**, where
instrument data reached 4.2% — real simulation output is harder than instrument data
across the board. And **dimension matters as much as smoothness**: CLOUD reads 0.0% in 2D
at B=32 and 39.0% in 3D at B=16, so 2D slices are far more feasible than 3D volumes and
the earlier 2D numbers overstated the 3D case.

So two quadratics is **field-dependent, not discipline-dependent** — it is not that CFD
output can't do it, but that smooth fields can't, whatever their provenance. One awkward
pairing follows and is worth stating rather than burying: enstrophy is the invariant you
would most want alongside energy *for a velocity field*, and velocity is exactly where
the solve fails.

| field | B | blocks where both are infeasible |
|---|---|---|
| Isabel CLOUD 2D | 32 | **0.0%** |
| astro_2d (Hubble) | 64 | **4.2%** |
| astro_2d (Hubble) | 32 | 37.5% |
| fmri_slice (real) | 32 | 14.3% |
| fmri_3d (real) | 8 / 16 | 19.7% / 23.3% |
| turb_3d (k^-11/3) | 8 / 16 | **0.0%** |
| diffusion_blobs | 32 | 100.0% |
| ns2d_turbulence | 32 | 95.3% |
| shear_layer | 32 | 29.7% |

Larger blocks help for the same reason — more coefficients, more spectral span — which is
the 37.5% → 4.2% jump on the astronomical image. So on real instrument data both
quadratics are largely obtainable, and the hard case is very smooth idealised fields
rather than the rule.

Where it *is* obstructed, the obstruction is understood rather than guessed. Three
constructions were built and tested on the smooth fields:

1. **Multiplicative two-band scaling** — 95–100% of blocks infeasible on every field
   except broadband noise.
2. **Additive refill** of top-band slots quantisation had zeroed — rescues smooth fields
   partially (100% → 55.6% infeasible on diffusion, 96.9% → 29.7% on shear) but goes
   0% → 100% infeasible on broadband.
3. **Unified bidirectional top-band parameter**, able to attenuate *or* refill — reaches
   0% infeasible on broadband but doubles its reconstruction error (1.71e-2 → 3.85e-2),
   and still 84–100% infeasible on physical turbulence.

A band-width sweep (0.25, 0.10, 0.04) moved feasibility not at all on the three solver
fields. And on those fields the infeasible blocks are not a negligible remainder to patch
over — they hold 48–100% of the field's energy and enstrophy.

**Diagnosis.** Once quantisation has fixed a block's spectral shape, reweighting what
survives cannot hit two independent spectral moments: the surviving coefficients do not
span enough of the (energy, enstrophy) plane. An earlier reading — "the high band is
empty, you cannot amplify zero" — is incomplete, since construction 3 can refill the high
band and still fails.

The direction this points: any construction adding degrees of freedom the *surviving*
coefficients don't have — a second transform, a coarse residual layer — rather than
reweighting. Open, and a good problem.

---

## How it works

1. **Transform block-locally.** Orthonormal DCT per non-overlapping block. Blocks are
   orthogonal subspaces, so Parseval holds per block and energies sum over any
   block-aligned region exactly.
2. **Pin DC.** Mass (and each momentum component, for vector fields) becomes exact by
   construction — no correction pass, no iteration.
3. **Quantise the AC coefficients.** The only lossy step.
4. **Correct one quadratic invariant per block.** One scale on the AC coefficients,
   closed form, solved per block.
5. **Split boundary from interior so the corrections decouple.** Faces depend only on
   boundary modes; corrections act only on interior modes. Neighbours need to *agree* on
   boundary values, not store them exactly, so boundaries are quantised at the same
   tolerance. This is static condensation; the interior modes are bubble functions.
6. **Read a region.** Sum the per-block contributions over its blocks, plus the stored
   face-coupling scalars for its internal edges. No inverse transform.

Step 5 is what makes step 4 possible at all: band scaling changes a block's boundary
values, which changes the faces it shares, so without the split no block can be solved
alone. With it, the decoupling is exact — perturbing *every* interior coefficient by 30%
random noise leaves every face term bit-identical (`face drift = 0.00e+00`).

### What the faces cost

Energy has zero coupling range, so region reads are free. Enstrophy couples across block
edges, so the intra-block read alone is short by the boundary terms — measurably
perimeter-over-area, halving with each doubling of B:

```
diffusion_blobs   B=4  2.50e-01   B=8  1.25e-01   B=16  6.25e-02   B=32  3.22e-02
```

Storing two face scalars per block restores exactness, for 3.12% overhead at B=8, 0.78%
at B=16, **0.20% at B=32**. In 3D a block has three faces, so B=32 costs three floats per
32,768 values — about 0.01%. The overhead gets cheaper in 3D, which is the target.

With faces stored, both invariants read exactly for arbitrary block-aligned regions:

| field | B | overhead | global E | global Z | region E | region Z |
|---|---|---|---|---|---|---|
| diffusion_blobs | 32 | 0.20% | 2.22e-16 | 1.35e-16 | 3.59e-16 | 3.61e-16 |
| ns2d_turbulence | 32 | 0.20% | 0.00e+00 | 1.97e-16 | 0.00e+00 | 3.21e-16 |
| shear_layer | 32 | 0.20% | 2.22e-16 | 0.00e+00 | 3.45e-16 | 2.32e-16 |
| kolmogorov_synth | 32 | 0.20% | 2.18e-16 | 0.00e+00 | 2.18e-16 | 3.01e-16 |

### In 3D

A block has three faces, so the overhead is three scalars per `B³` values and falls as
`1/B³`. Measured, not extrapolated:

| field | B | overhead | global E | global Z | region E | region Z |
|---|---|---|---|---|---|---|
| fmri_3d (real) | 8 | 0.586% | 3.94e-16 | 1.42e-16 | 3.56e-16 | 2.00e-16 |
| fmri_3d (real) | 16 | **0.073%** | 3.94e-16 | 2.89e-16 | 5.81e-16 | 3.81e-16 |
| turb_3d | 8 | 0.586% | 4.39e-16 | 2.15e-16 | 4.33e-16 | 2.10e-16 |
| turb_3d | 16 | **0.073%** | 4.39e-16 | 0.00e+00 | 5.22e-16 | 2.91e-16 |

---

## Why not just put the number in a header

A header value can disagree with the data it describes, can't answer for a sub-region,
and doesn't survive truncation. A value the correction *enforces* can't drift from the
reconstruction, holds for any subset of blocks, and holds at any prefix of the store —
truncate it and the partial store still reports exactly what it currently holds.

---

## Files

| file | what it does |
|---|---|
| `corpus.py` | Generates `data/*.npy`: four 2D regimes spanning three orders of magnitude in smoothness. Three are solver output (pseudo-spectral Navier–Stokes, a Kelvin–Helmholtz shear layer, diffusion), one synthetic `k^-5/3` control. |
| `songbird_region_reads.py` | The region-read mechanism: per-block invariants, face couplings, exact queries on arbitrary block-aligned regions. |
| `songbird_bubble_split.py` | The boundary/interior split. Demonstrates exact decoupling and the per-block energy correction; records the enstrophy obstruction. |
| `songbird_layer.py` | The layer, dimension-general, over ZFP, fpzip and SZ3 — exact regional mass and energy at three floats per block, codec treated as a black box. **Start here.** |
| `isabel_benchmark.py`, `isabel_benchmark_colab.ipynb` | The Hurricane Isabel benchmark, self-contained: downloads from the SDRBench mirror, builds SZ3, runs the layer, the strata and the rate curve. Script and notebook forms of the same thing. |
| `sz3py.py`, `szwrap/`, `BUILD_SZ3.md` | Optional SZ3 backend: a ctypes binding and a small C++ wrapper, with step-by-step build notes. SZ3 has no PyPI package; the layer skips it if absent. |
| `songbird_invariant_strata.py` | How many invariants are obtainable and of which kinds: all three strata with their evidence, including the two-quadratic boundary. |
| `strata3d.py` | The 3D mechanism and the real-data confirmation: per-block 3D DCT, three face scalars per block, measured overhead, and the strata run on a Hubble image, an fMRI slice and a real 3D fMRI volume. |

### Paused line: in-loop compressed-state LBM

Kept because the findings stand on their own, though the direction is parked in favour
of the storage case.

| file | what it does |
|---|---|
| `songbird_inloop_2d.py` | Error *structure*, not magnitude, is what destabilises a solver reading from a compressed store. A whole-domain quantiser never diverges on a D2Q9 cylinder, degrading gracefully to ~14% velocity error; a blockwise quantiser of the same nominal error diverges every time, faster as tolerance loosens. |
| `songbird_lapped.py` | Critically-sampled MDCT (Princen–Bradley window, perfect reconstruction to 1e-14). Block-local *and* boundary-continuous. Stable where independent blocks diverge, at 3–7× better compression. |
| `realcodec.py` | Against real ZFP: lapped + per-node restore holds 0.35–2.4% velocity error at ~31×, where ZFP + the same restore gives 3.8–9.1% at 19–25× — while carrying a cruder entropy coder. |
| `lapzfp.py` | A negative result worth keeping: feeding MDCT coefficients to ZFP collapses the ratio from 17–29× to 4.7–7.5×. ZFP is a spatial codec, not a general entropy coder; stacking two decorrelating transforms subtracts. |
| `songbird_allocation.py` | Attention-routed and band-tilted bit allocation over lapped blocks. Under zero-sum allocation routing cannot improve the ratio by construction, and it didn't improve accuracy either — flat per-block quantisation with the restore won. `make_codec(0, 0)` is that winning configuration. |

---

## Scope

The strata are confirmed in 2D and 3D, on solver fields (`corpus.py`) and on real measured
data — a Hubble image and an fMRI volume, both bundled with `astropy` and `nibabel` so the
checks run without a download. The 3D fields are 96×96×16 (real) and 64³ (synthetic);
the 2D fields 256² to 256×384.

Hurricane Isabel (SDRBench) is done, and more thoroughly than a single snapshot: thirteen
fields are available and nine were swept for the strata, the six hydrometeor species were
used for budget closure, and consecutive timesteps (44, 45, 46, 48) of TC and CLOUD were
used for the differencing results. Three codecs, 2D and 3D.

Still open:

- **A second community benchmark.** NYX is the natural next one since cosmology is a named
  use case; SCALE-LetKF and Miranda are the usual companions.
- **MGARD as a fourth codec.** Not on PyPI, so it needs a CMake build with protobuf —
  hours rather than the minutes SZ3 took. Three codecs across three algorithm classes
  already support the codec-agnostic claim, so this is breadth rather than evidence.
- **SZ3 predictor modes.** Its rate ceiling is what pins usable granularity at 32³, and
  only the default `ALGO_INTERP_LORENZO` has been tested. `LORENZO_REG`, `INTERP` and
  `NOPRED` have different block sensitivity and one of them may lift the ceiling.
- **A float32 sidecar.** The float64 requirement above is argued, not measured.
- **Non-block-aligned region queries.** The fractional-rim decode is specified but not
  implemented, so "arbitrary bounding box" is currently true in principle only.
- **Scale.** Nothing here exceeds 96×256×256. Nothing in the method depends on size, but
  the sidecar-fits-in-memory figure deserves one honest large run.

The in-loop results in the paused section use one real codec (ZFP), a crude divergence
criterion, and a self-consistency reference rather than a literature value.

## Related

- [conserved-field-compression](https://github.com/alikamp/conserved-field-compression) —
  the codec-agnostic closed-form layer this builds on. Its guarantee is the global
  integral; this repo's is the regional one.
- [kpbm](https://github.com/alikamp/kpbm) — D3Q19 solver with a field-local stabiliser.
  Validation Section 3 is the in-loop compressed-state case the paused line above
  reproduces and reframes.

Patent pending. U.S. Provisional Application No. 64/229,400, filed 24 December 2026
