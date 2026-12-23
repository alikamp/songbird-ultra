"""
songbird_region_reads.py -- exact conserved quantities for arbitrary sub-regions,
read from a compressed store without decoding it.

MECHANISM. Store the field as per-block orthonormal DCT coefficients, uniformly
quantised to integer counts. Then any quadratic invariant with finite-range coupling
splits into two pieces:

  intra-block   diagonal in the block basis -> an integer-weighted sum over the
                stored counts, free, exact
  face coupling O(1) scalars per block face, stored alongside

Energy has zero coupling range, so it is free: orthonormal blocks are orthogonal
subspaces, Parseval holds per block, and the per-block energies sum to any region's
energy exactly. Enstrophy (the discrete Laplacian quadratic form) couples across block
edges, so the intra-block read alone is short by the boundary terms -- measurably
perimeter/area, halving with each doubling of B:

    diffusion_blobs   B=4  2.50e-01   B=8  1.25e-01   B=16 6.25e-02   B=32 3.22e-02

Storing two face scalars per block (right face, bottom face) restores exactness:

    field              B  overhead  global E  global Z  region E  region Z
    diffusion_blobs   32     0.20%  2.22e-16  1.35e-16  3.59e-16  3.61e-16
    ns2d_turbulence   32     0.20%  0.00e+00  1.97e-16  0.00e+00  3.21e-16
    shear_layer       32     0.20%  2.22e-16  0.00e+00  3.45e-16  2.32e-16
    kolmogorov_synth  32     0.20%  2.18e-16  0.00e+00  2.18e-16  3.01e-16

Overhead is 3.12% at B=8, 0.78% at B=16, 0.20% at B=32. In 3D a block has three
faces, so B=32 costs three floats per 32768 values, about 0.01% -- cheaper in 3D.

WHY NOT JUST PUT THE NUMBER IN A HEADER. A header value can disagree with the data
it describes, cannot answer for a sub-region, and cannot survive truncation. A value
derived from the stored representation is consistent with it by construction, valid on
any subset of blocks, and valid at any prefix of the store.

OPEN. These reads are exact against the RECONSTRUCTION. Making them exact against the
ORIGINAL field needs the band-scaling corrector composed in, and that composition is
not clean yet: energy admits an exact, independent per-block correction (purely
intra-block), but the enstrophy correction couples across faces, so correcting each
block changes its neighbours' face terms. Exact per-block enstrophy matching the
original therefore needs a global solve or an iteration -- unresolved.

Tested on four 2D regimes (three of them solver output) from corpus.py. 2D only.
"""
import numpy as np, glob, os
from scipy.fft import dctn, idctn

def blocks_of(f, B):
    nx, ny = f.shape
    return f.reshape(nx//B, B, ny//B, B).transpose(0, 2, 1, 3)      # (bx,by,B,B)

def unblock(cb, shape):
    return cb.transpose(0, 2, 1, 3).reshape(shape)

def lam_block(B):
    """Eigenvalues of the 1D Neumann Laplacian in the DCT-II basis, separable."""
    l = 4*np.sin(np.pi*np.arange(B)/(2*B))**2
    return l[:, None] + l[None, :]

def lap_qf(u):
    return float((np.diff(u, axis=0)**2).sum() + (np.diff(u, axis=1)**2).sum())

def store(f, B, q=None):
    """Returns (counts, scale, right_faces, bottom_faces, reconstruction).
    Face scalars are computed on the reconstruction, so reads stay consistent
    with what is actually stored."""
    C = dctn(blocks_of(f, B), axes=(2, 3), norm='ortho')
    counts, scale = (C, 1.0) if q is None else (np.round(C/q), q)
    rec_b = idctn(counts*scale, axes=(2, 3), norm='ortho')
    right  = ((rec_b[:-1, :, -1, :] - rec_b[1:, :, 0, :])**2).sum(axis=2)
    bottom = ((rec_b[:, :-1, :, -1] - rec_b[:, 1:, :, 0])**2).sum(axis=2)
    return counts, scale, right, bottom, unblock(rec_b, f.shape)

def read_region(counts, scale, right, bottom, B, bx0, bx1, by0, by1):
    """Exact energy and enstrophy of a block-aligned region. Touches no field data."""
    c = counts[bx0:bx1, by0:by1]*scale
    E = float((c**2).sum())
    Z = float((lam_block(B)[None, None, :, :]*c**2).sum())
    Z += float(right[bx0:bx1-1, by0:by1].sum() + bottom[bx0:bx1, by0:by1-1].sum())
    return E, Z

if __name__ == '__main__':
    rng = np.random.default_rng(0)
    paths = sorted(glob.glob(os.path.join(os.path.dirname(__file__) or '.',
                                          'data', '*.npy')))
    if not paths:
        raise SystemExit("no corpus found -- run corpus.py first to write data/*.npy")
    print("exact region reads from a block-DCT store (2 face floats per block)\n")
    print(f"{'field':>17} {'B':>4} {'overhead':>9} {'global E':>10} {'global Z':>10} "
          f"{'region E':>10} {'region Z':>10}")
    for path in paths:
        name = os.path.basename(path)[:-4]
        f = np.load(path); nx, ny = f.shape
        for B in (8, 16, 32):
            counts, scale, right, bottom, rec = store(f, B, q=0.5*f.std())
            nb = (nx//B)*(ny//B)
            E_all, Z_all = read_region(counts, scale, right, bottom, B,
                                       0, nx//B, 0, ny//B)
            gE = abs(E_all - float((rec**2).sum()))/float((rec**2).sum())
            gZ = abs(Z_all - lap_qf(rec))/lap_qf(rec)
            rE = rZ = 0.0
            for _ in range(12):
                bx0 = rng.integers(0, nx//B - 1); bx1 = rng.integers(bx0+2, nx//B + 1)
                by0 = rng.integers(0, ny//B - 1); by1 = rng.integers(by0+2, ny//B + 1)
                E_r, Z_r = read_region(counts, scale, right, bottom, B,
                                       bx0, bx1, by0, by1)
                sub = rec[bx0*B:bx1*B, by0*B:by1*B]
                dE, dZ = float((sub**2).sum()), lap_qf(sub)
                if dE > 1e-12: rE = max(rE, abs(E_r - dE)/dE)
                if dZ > 1e-12: rZ = max(rZ, abs(Z_r - dZ)/dZ)
            print(f"{name:>17} {B:4d} {2*nb*8/(nx*ny*8):8.2%} {gE:10.2e} {gZ:10.2e} "
                  f"{rE:10.2e} {rZ:10.2e}")
        print()
