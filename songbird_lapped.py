"""
songbird_lapped.py -- is the stabilizer requirement in compressed-state LBM a
codec artifact?

Hypothesis (from songbird_inloop_2d.py): what destabilises an in-loop compressed
LBM is not error magnitude but error STRUCTURE -- specifically the discontinuity a
blockwise codec leaves at block edges, which a collision operator reads as a real
gradient.

Test: hold block size and per-block adaptive scaling fixed, and change only whether
the basis overlaps block edges. A critically-sampled MDCT (Princen-Bradley sine
window, 50% overlap) is block-local like ZFP but boundary-continuous, so it isolates
exactly that variable.

Result on a D2Q9 cylinder at Re=10, compressed every step, 4x4 blocks:

    eps      basis            outcome              vel err   ratio
    0.05     blockwise        diverged step 873          -    13.7
    0.05     lapped           stable                10.417%    93.7
    0.10     blockwise        diverged step 344          -    19.1
    0.10     lapped           stable                11.037%    94.4
    0.20     blockwise        diverged step 109          -    37.3
    0.20     lapped           stable                11.137%    94.9
    0.40     blockwise        diverged step  15          -  1114.8
    0.40     lapped           diverged step  14          -    85.5

So basis overlap buys a wide stability margin, not immunity -- both fail at 0.40.
Lapped also compresses 3-7x better here, since the MDCT decorrelates and a spatial
blockwise quantiser does not.

CAVEATS. The velocity error is non-monotonic in eps (21.5% at 0.01 against 10.4% at
0.05, falling to 1.6% at 0.0005), so the accuracy column is not a fidelity curve and
should not be quoted as one. The MDCT here wraps circularly in x, which conflicts with
the inflow/outflow boundary; symmetric extension is the fix and is not implemented.
2D, Re=10, against this solver's own uncompressed run -- a self-consistency result.

Companion to github.com/alikamp/kpbm (Validation Section 3).
Requires songbird_inloop_2d.py alongside it.
"""
import numpy as np, time
from songbird_inloop_2d import (Q, build, step, equilibrium, moments,
                                vel_error, with_node_restore)

# ---------------- critically-sampled MDCT ----------------
def _mats(N):
    n = np.arange(2*N); k = np.arange(N)
    return (np.sin(np.pi*(n+0.5)/(2*N)),                       # Princen-Bradley
            np.cos(np.pi/N*(n[:,None]+0.5+N/2)*(k[None,:]+0.5)))

def mdct_axis0(x, N):
    L, M = x.shape; nb = L//N
    w, Cm = _mats(N)
    idx = (np.arange(nb)[:,None]*N + np.arange(2*N)[None,:]) % L
    return np.einsum('bnm,nk->bkm', x[idx]*w[None,:,None], Cm).reshape(L, M)

def imdct_axis0(coef, N):
    L, M = coef.shape; nb = L//N
    w, Cm = _mats(N)
    y = np.einsum('bkm,nk->bnm', coef.reshape(nb, N, M), Cm)*(2.0/N)*w[None,:,None]
    return (y[:, :N, :] + np.roll(y[:, N:, :], 1, axis=0)).reshape(L, M)

def mdct2(x, N):   return mdct_axis0(mdct_axis0(x, N).T, N).T
def imdct2(c, N):  return imdct_axis0(imdct_axis0(c.T, N).T, N)

# ---------------- the two quantisers under test ----------------
def _entropy_bits(sym):
    _, c = np.unique(sym, return_counts=True); p = c/c.sum()
    return float(-(p*np.log2(p)).sum()*sym.size)

def c_lapped(f, eps, N=4, tally=None):
    """Block-local, per-block adaptive scale, OVERLAPPING basis."""
    out = np.empty_like(f); nx, ny = f.shape[1], f.shape[2]; bits = 0.0
    for i in range(Q):
        cb = mdct2(f[i], N).reshape(nx//N, N, ny//N, N)
        m = np.abs(cb).max(axis=(1,3), keepdims=True)
        q = np.where(m == 0, 1.0, eps*m)
        cnt = np.round(cb/q)
        if tally is not None: bits += _entropy_bits(cnt.astype(np.int64).ravel())
        out[i] = imdct2((cnt*q).reshape(nx, ny), N)
    if tally is not None: tally.append(bits)
    return out

def c_blockwise(f, eps, bs=4, tally=None):
    """Block-local, per-block adaptive scale, INDEPENDENT blocks (ZFP-like)."""
    out = np.empty_like(f); nx, ny = f.shape[1], f.shape[2]; bits = 0.0
    for i in range(Q):
        a = f[i].reshape(nx//bs, bs, ny//bs, bs)
        m = np.abs(a).max(axis=(1,3), keepdims=True)
        q = np.where(m == 0, 1.0, eps*m)
        cnt = np.round(a/q)
        if tally is not None: bits += _entropy_bits(cnt.astype(np.int64).ravel())
        out[i] = (cnt*q).reshape(nx, ny)
    if tally is not None: tally.append(bits)
    return out

QUANTISERS = {'blockwise': c_blockwise, 'lapped': c_lapped, 'none': None}

def run(mode, eps, nx=200, ny=80, D=16, U=0.06, Re=10, steps=1500):
    solid, tau = build(nx, ny, D, U, Re)
    rho = np.ones((nx,ny)); ux = np.full((nx,ny), U); uy = np.zeros((nx,ny))
    ux[solid] = uy[solid] = 0
    f = equilibrium(rho, ux, uy); comp = QUANTISERS[mode]; tally = []
    for s in range(steps):
        f, rho, ux, uy = step(f, solid, tau, U)
        if comp is not None:
            f = comp(f, eps, tally=tally)
        if not np.isfinite(f).all() or rho.max() > 5 or rho.min() < 0.05:
            return None, s+1, tally
    return f, steps, tally

if __name__ == '__main__':
    t0 = time.time()
    # perfect reconstruction first -- the transform must be lossless before quantising
    rng = np.random.default_rng(0)
    for N in (4, 8, 16):
        x = rng.normal(size=(64, 48))
        print(f"  MDCT N={N:2d} perfect-reconstruction error: "
              f"{np.abs(imdct2(mdct2(x, N), N) - x).max():.2e}")

    ref, _, _ = run('none', 0.0)
    raw = 200*80*9*32
    print(f"\nD2Q9 cylinder Re=10, 1500 steps, compressed EVERY step, 4x4 blocks")
    print(f"reference OK ({time.time()-t0:.0f}s)\n")
    print(f"{'eps':>6} {'basis':>12} {'outcome':>22} {'vel err':>9} {'ratio':>8}")
    for eps in [0.05, 0.10, 0.20, 0.40]:
        for mode in ['blockwise', 'lapped']:
            fo, reached, tally = run(mode, eps)
            ratio = raw/(sum(tally)/len(tally)) if tally else float('nan')
            tag = 'stable' if fo is not None else f'DIVERGED step {reached}'
            err = f"{vel_error(fo, ref):9.3%}" if fo is not None else f"{'-':>9}"
            print(f"{eps:6.2f} {mode:>12} {tag:>22} {err} {ratio:8.1f}")
    print(f"\n{time.time()-t0:.0f}s")
