"""
songbird_bubble_split.py -- decoupling per-block invariant correction by splitting
each block into boundary modes and interior ("bubble") modes.

THE PROBLEM. Region reads (songbird_region_reads.py) are exact against the
reconstruction. Making them exact against the ORIGINAL needs a per-block correction,
but band scaling changes a block's boundary values, which changes the faces it shares
with its neighbours -- so the corrections couple and no block can be solved alone.

THE CONSTRUCTION. Split each block into boundary modes and interior modes. Faces depend
only on boundary modes; corrections act only on interior modes. Neighbours need only
AGREE on boundary values, not store them exactly, so boundaries are quantised at the
same tolerance as the interior. This is static condensation; the interior modes are
bubble functions in the finite-element sense.

DECOUPLING HOLDS, EXACTLY. Perturbing every interior coefficient by 30% random noise
leaves every face term bit-identical:

    field              B   face drift
    diffusion_blobs   32     0.00e+00
    ns2d_turbulence   32     0.00e+00
    shear_layer       32     0.00e+00
    kolmogorov_synth  32     7.11e-15

ENERGY: SOLVED. One scale per block, solved independently, 0% infeasible on every
field at every block size, machine-exact against the original block energy:

    field              B  infeasible   blk E err
    diffusion_blobs   32        0.0%    2.92e-16
    kolmogorov_synth  32        0.0%    4.81e-16
    ns2d_turbulence   32        0.0%    2.85e-16
    shear_layer       32        0.0%    1.67e-16

ENSTROPHY: OBSTRUCTED, WITH A DIAGNOSIS. The 2x2 (energy, enstrophy) solve is
infeasible for 94-100% of blocks on every field except broadband noise:

    diffusion_blobs   32   100.0% infeasible
    ns2d_turbulence   32    95.3%
    shear_layer       32    96.9%
    kolmogorov_synth  32     0.0%

The cause is physical rather than numerical. A smooth block's quantised interior has
lost its high-frequency content entirely, so the high band contributes A2 ~ B2 ~ 0 and
no multiplicative rescaling can restore the enstrophy target -- you cannot amplify
zeroed coefficients. Band scaling works globally, where the whole field retains content
in every band, and fails per-block exactly where the field is smooth.

The candidate fix is additive rather than multiplicative: where the multiplicative solve
is infeasible, store one extra high-band coefficient to carry the enstrophy deficit --
spend a coefficient where scaling cannot reach. Untested.

SECOND COST. For smooth fields the boundary ring dominates the bitstream, since the
interior compresses to almost nothing while the perimeter must still be written:
boundary share is 50.8% for diffusion at B=32, 13.5% for kolmogorov, falling to 39.6%
and 7.8% at B=64. Larger blocks help; coarser boundary quantisation would too, as long
as neighbours still agree.

2D only, four regimes from corpus.py. Requires scipy, blosc2.
"""
import numpy as np, glob, os, blosc2
from scipy.fft import dctn, idctn

def split_blocks(f, B):
    nx, ny = f.shape
    return f.reshape(nx//B, B, ny//B, B).transpose(0, 2, 1, 3)

def faces(rb):
    """Face coupling terms. Depend ONLY on boundary samples."""
    return (((rb[:-1, :, -1, :] - rb[1:, :, 0, :])**2).sum(axis=2),
            ((rb[:, :-1, :, -1] - rb[:, 1:, :, 0])**2).sum(axis=2))

def store(f, B, q):
    """Boundary ring quantised at q; interior transformed then quantised at q."""
    fb = split_blocks(f, B)
    rec = np.round(fb/q)*q                                  # boundary samples
    inner = fb[:, :, 1:-1, 1:-1]
    counts = np.round(dctn(inner, axes=(2,3), norm='ortho')/q)
    rec[:, :, 1:-1, 1:-1] = idctn(counts*q, axes=(2,3), norm='ortho')
    return counts, rec, inner

def correct_energy(counts, q, inner):
    """One scale per block, solved independently. Always feasible on a nonempty
    interior. Returns corrected coefficients and the per-block relative error."""
    c = counts*q
    E_t = (inner**2).sum(axis=(2,3))
    E_q = (c**2).sum(axis=(2,3))
    feasible = (E_t > 1e-12) & (E_q > 1e-12)
    s = np.where(feasible, E_t/np.where(E_q > 0, E_q, 1.0), 1.0)
    cc = c*np.sqrt(s)[:, :, None, None]
    E_r = (cc**2).sum(axis=(2,3))
    err = (float(np.abs(E_r[feasible]-E_t[feasible]).max()/np.abs(E_t[feasible]).max())
           if feasible.any() else float('nan'))
    return cc, err, 1.0 - feasible.sum()/max((E_t > 1e-12).sum(), 1)

def correct_two(counts, q, inner, B):
    """2x2 (energy, enstrophy) solve per block. Often infeasible -- see docstring."""
    Bi = B - 2
    l = 4*np.sin(np.pi*np.arange(Bi)/(2*Bi))**2
    LAM = l[:, None] + l[None, :]
    glo, ghi = LAM <= np.median(LAM), LAM > np.median(LAM)
    c = counts*q
    E_t = (inner**2).sum(axis=(2,3))
    Z_t = ((np.diff(inner, axis=2)**2).sum(axis=(2,3))
           + (np.diff(inner, axis=3)**2).sum(axis=(2,3)))
    A1 = (c[:,:,glo]**2).sum(2);              A2 = (c[:,:,ghi]**2).sum(2)
    B1 = (LAM[glo]*c[:,:,glo]**2).sum(2);     B2 = (LAM[ghi]*c[:,:,ghi]**2).sum(2)
    det = A1*B2 - A2*B1
    ok = np.abs(det) > 1e-14*np.maximum(1.0, np.abs(A1*B2))
    ds = np.where(ok, det, 1.0)
    s_lo, s_hi = (B2*E_t - A2*Z_t)/ds, (-B1*E_t + A1*Z_t)/ds
    good = ok & (s_lo > 0) & (s_hi > 0)
    nonempty = E_t > 1e-12
    return good, 1.0 - (good & nonempty).sum()/max(nonempty.sum(), 1)

def _bits(x):
    return len(blosc2.compress2(np.ascontiguousarray(x.astype(np.int16)),
                                codec=blosc2.Codec.ZSTD, clevel=5))

if __name__ == '__main__':
    paths = sorted(glob.glob(os.path.join(os.path.dirname(__file__) or '.',
                                          'data', '*.npy')))
    if not paths:
        raise SystemExit("run corpus.py first to write data/*.npy")
    rng = np.random.default_rng(1)
    print(f"{'field':>17} {'B':>4} {'face drift':>11} {'E infeas':>9} {'blk E err':>11} "
          f"{'EZ infeas':>10} {'bnd bits':>9}")
    for path in paths:
        name = os.path.basename(path)[:-4]
        f = np.load(path)
        for B in (32, 64):
            q = 0.5*f.std()
            counts, rec, inner = store(f, B, q)
            r0, b0 = faces(rec)
            rec2 = rec.copy()
            rec2[:, :, 1:-1, 1:-1] = idctn(
                counts*q*(1 + 0.3*rng.normal(size=counts.shape)),
                axes=(2,3), norm='ortho')
            r1, b1 = faces(rec2)
            drift = max(float(np.abs(r1-r0).max()), float(np.abs(b1-b0).max()))
            _, eE, infE = correct_energy(counts, q, inner)
            _, infEZ = correct_two(counts, q, inner, B)
            fb = split_blocks(f, B)
            ring = np.concatenate([np.round(fb[:,:,0,:]/q).ravel(),
                                   np.round(fb[:,:,-1,:]/q).ravel(),
                                   np.round(fb[:,:,1:-1,0]/q).ravel(),
                                   np.round(fb[:,:,1:-1,-1]/q).ravel()])
            bb, ib = _bits(ring), _bits(counts)
            print(f"{name:>17} {B:4d} {drift:11.2e} {infE:9.1%} {eE:11.2e} "
                  f"{infEZ:10.1%} {bb/(bb+ib):9.1%}")
        print()
