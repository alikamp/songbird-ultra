"""
songbird_allocation.py -- does attention-routed / band-tilted bit allocation help
a LAPPED in-loop codec?  Answer, in this setting: no.

Setup: D2Q9 cylinder, Re=10, compressed EVERY step, 4x4 lapped (MDCT) blocks,
per-block adaptive scale, optional per-node mass+momentum restore. Two routing
priors layered on the flat quantizer:

  alpha -- spatial, from smoothed |vorticity| averaged to block level
  beta  -- spectral, from the band frequency weight

Both are applied ZERO-SUM in log space, so the bit budget is preserved and the
question is purely accuracy-at-fixed-rate.

RESULT (800 steps, real compressed bytes via zstd on int16 + per-block overhead):

    config                eps   ratio   outcome            vel err
    flat                 0.20    25.1   stable              11.149%
    flat+restore         0.20    25.1   stable               0.320%   <- best
    attn a=0.5           0.20    25.1   diverged step 38          -
    attn a=1.0           0.20    25.0   diverged step 26          -
    band b=0.5           0.20    25.1   diverged step 10          -
    attn0.5+band0.5      0.20    25.1   diverged step 10          -

Every routed arm without the restore diverges where flat survives; with the restore
the routed arms are inconsistent in both directions. Ratio is ~25x regardless.

WHY. Per-block modulation is piecewise-constant by construction, so routing makes
the error AMPLITUDE step across block edges even though the lapped basis made the
error itself continuous. The overlap window blends neighbouring reconstructions but
cannot blend away a large amplitude ratio between them. Smoothing the block-level
attention map reduces but does not remove this.

An earlier version of this test used a one-sided modulation (refine only, never
coarsen), which spent bits rather than reallocating them -- ratio 23.0 against flat's
24.9 for no accuracy gain. That version was not a fair test; this one is.

NOTE. conserved-field-compression's README attributes the standalone codec's
2.97x -> 5.56x to block-local quantisation (per-block min/max), not to attention
routing. The lapped pipeline already contains per-block local range -- it is the
per-block scale quantised against here -- so the ingredient credited with the gain
is present, and the layer that failed to add to it is the one not credited.

SCOPE. In-loop stability only, 2D, Re=10, against this solver's own uncompressed run.
Says nothing about the attention map's value for the storage/archival path, where the
original measurements were made.

Requires songbird_inloop_2d.py and lapzfp.py alongside. pip install blosc2 scipy.
"""
import numpy as np, time, blosc2
from scipy.ndimage import gaussian_filter
from songbird_inloop_2d import (Q, build, step, equilibrium, moments,
                                vel_error, with_node_restore)
from lapzfp import mdct2, imdct2          # orthonormal MDCT, norm ratio 1.0

N = 4

def vorticity_attention(ux, uy, sigma=0.6):
    w = np.gradient(uy, axis=0) - np.gradient(ux, axis=1)
    a = gaussian_filter(np.abs(w), sigma)
    return a/a.max() if a.max() > 0 else np.zeros_like(a)

_LAM = None
def band_weights(N):
    global _LAM
    if _LAM is None:
        k = np.arange(N) + 0.5
        w = k[:,None]**2 + k[None,:]**2
        _LAM = w/w.mean()
    return _LAM

def _bytes(cnt, nblocks, store_attention):
    b = len(blosc2.compress2(np.ascontiguousarray(cnt.astype(np.int16)),
                             codec=blosc2.Codec.ZSTD, clevel=5))
    return b + nblocks*4 + (nblocks if store_attention else 0)

def make_codec(alpha=0.0, beta=0.0, block_smooth=1.0):
    """alpha=beta=0 is the flat per-block quantizer (the configuration that won)."""
    def codec(f, eps, tally=None):
        nx, ny = f.shape[1], f.shape[2]
        mod_s = mod_b = None
        if alpha:
            _, ux, uy = moments(f)
            ab = vorticity_attention(ux, uy).reshape(nx//N, N, ny//N, N).mean(axis=(1,3))
            if block_smooth:
                ab = gaussian_filter(ab, block_smooth, mode='nearest')
            ab = np.round(ab*255)/255.0            # as actually stored: 1 byte/block
            l = -alpha*ab
            mod_s = 2.0**(l - l.mean())            # zero-sum: preserves bit budget
        if beta:
            l = -(beta/2.0)*np.log2(band_weights(N))
            mod_b = 2.0**(l - l.mean())
        out = np.empty_like(f); tot = 0
        for i in range(Q):
            cb = mdct2(f[i], N).reshape(nx//N, N, ny//N, N)
            m = np.abs(cb).max(axis=(1,3), keepdims=True)   # per-block local range
            q = np.where(m == 0, 1.0, eps*m)
            if mod_s is not None: q = q*mod_s[:,None,:,None]
            if mod_b is not None: q = q*mod_b[None,:,None,:]
            cnt = np.round(cb/q)
            if tally is not None:
                tot += _bytes(cnt, (nx//N)*(ny//N), alpha != 0)
            out[i] = imdct2((cnt*q).reshape(nx, ny), N)
        if tally is not None: tally.append(tot)
        return out
    return codec

GRID = [('flat', 0.0, 0.0), ('attn a=0.5', 0.5, 0.0), ('attn a=1.0', 1.0, 0.0),
        ('band b=0.5', 0.0, 0.5), ('attn0.5+band0.5', 0.5, 0.5)]
ARMS = {'none': None}
for _nm, _a, _b in GRID:
    ARMS[_nm] = make_codec(_a, _b)
    ARMS[_nm + '+restore'] = with_node_restore(make_codec(_a, _b))

def run(arm, eps, steps=800, nx=200, ny=80, D=16, U=0.06, Re=10, bytes_every=40):
    solid, tau = build(nx, ny, D, U, Re)
    rho = np.ones((nx,ny)); ux = np.full((nx,ny), U); uy = np.zeros((nx,ny))
    ux[solid] = uy[solid] = 0
    f = equilibrium(rho, ux, uy); comp = ARMS[arm]; tally = []
    for s in range(steps):
        f, rho, ux, uy = step(f, solid, tau, U)
        if comp is not None:
            want = tally if (s % bytes_every == 0) else None
            try:    f = comp(f, eps, tally=want)
            except TypeError: f = comp(f, eps)
        if not np.isfinite(f).all() or rho.max() > 5 or rho.min() < 0.05:
            return None, s+1, tally
    return f, steps, tally

if __name__ == '__main__':
    t0 = time.time(); raw = 200*80*9*8
    ref, _, _ = run('none', 0.0)
    print(f"D2Q9 cylinder Re=10, 800 steps, compressed every step, {N}x{N} lapped")
    print(f"zero-sum allocation, smoothed block attention  (ref OK {time.time()-t0:.0f}s)\n")
    print(f"{'config':>22} {'eps':>6} {'real ratio':>11} {'outcome':>19} {'vel err':>9}")
    for eps in [0.1, 0.2]:
        for nm, _, _ in GRID:
            for sfx in ['', '+restore']:
                fo, reached, tally = run(nm+sfx, eps)
                ratio = raw/(sum(tally)/len(tally)) if tally else float('nan')
                tag = 'stable' if fo is not None else f'DIVERGED {reached}'
                err = f"{vel_error(fo, ref):9.3%}" if fo is not None else f"{'-':>9}"
                print(f"{nm+sfx:>22} {eps:6.2f} {ratio:11.1f} {tag:>19} {err}")
        print()
    print(f"{time.time()-t0:.0f}s")
