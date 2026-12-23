"""
songbird_layer.py -- exact regional conservation as a layer over ANY block-decomposable
lossy codec. Dimension-general (2D and 3D), demonstrated over three codecs of three
different algorithm classes.

Per block, alongside the codec's own bitstream, store three numbers:

    mu  the exact block mean
    s   one correction scalar
    E   the block's exact energy

Decode a block as  mu + s * (block_hat - mean(block_hat)).

    mass   exact: mu is stored exactly and the residual is zero-mean
    energy exact: s solves  s^2 = (E - N*mu^2) / sum((block_hat - mean_hat)^2)
    region reads exact and decode-free: sum the stored E (or mu) over the region's
           blocks, and the correction guarantees the decompressed data carries them

Nothing above inspects the codec. Only the three backend classes below are
codec-specific, and each is about five lines.

MEASURED (tolerance 0.02 sigma for ZFP and SZ3, precision 20 for fpzip):

  zfp (transform, fixed-accuracy)
    field            dim   B      mass     E blk     E reg   E plain    rate   flat
    astro_2d           2  32  1.97e-16  2.55e-16  5.36e-16  1.58e-05   1.04x   0.0%
    fmri_slice         2  32  2.81e-16  2.69e-16  3.97e-16  5.57e-04   1.05x  16.7%
    ns2d_turbulence    2  32  5.32e-16  3.51e-16  3.06e-16  1.65e-04   1.03x   0.0%
    fmri_3d            3  16  5.37e-16  2.76e-16  4.90e-16  6.59e-05   1.01x  16.7%
    fmri_3d            3   8  6.67e-16  6.09e-16  1.59e-15  1.10e-04   1.10x  33.0%

  fpzip (predictive, fixed-precision)
    astro_2d           2  32  9.85e-17  1.28e-16  3.55e-16  2.88e-03   1.04x   0.0%
    fmri_slice         2  32  4.68e-16  2.69e-16  5.27e-16  2.70e-03   0.99x  16.7%
    ns2d_turbulence    2  32  3.99e-16  5.27e-16  4.38e-16  2.95e-03   1.06x   0.0%
    fmri_3d            3  16  4.29e-16  4.15e-16  3.33e-16  2.38e-03   1.01x  16.7%
    fmri_3d            3   8  8.89e-16  6.09e-16  1.59e-15  2.70e-03   1.13x  33.0%

  sz3 (prediction + quantisation, abs error bound)
    astro_2d           2  32  1.97e-16  2.55e-16  3.93e-16  2.44e-04   1.59x   0.0%
    fmri_slice         2  32  2.81e-16  2.69e-16  3.97e-16  5.04e-03   1.44x  16.7%
    ns2d_turbulence    2  32  4.26e-16  3.51e-16  4.18e-16  1.44e-03   1.38x   0.0%
    fmri_3d            3  16  6.44e-16  4.84e-16  6.35e-16  9.95e-03   1.13x   0.0%
    fmri_3d            3   8  8.89e-16  6.09e-16  1.59e-15  5.48e-03   1.96x   0.0%

"E plain" is the same quantity without the layer, so the layer buys eight to twelve
orders of magnitude on per-block energy. It holds regardless of how good the codec is:
fpzip at precision 20 is ~100x less accurate than ZFP here and the guarantee is identical.

"rate" is the cost of region-addressability -- blocks compressed independently, plus three
float64 per block -- against the same codec compressing the whole array in one call. It is
codec-dependent: 1.01-1.10x for ZFP, 0.99-1.13x for fpzip, but 1.13-1.96x for SZ3, whose
predictor benefits most from long contiguous runs and so loses most from blocking.

NUMERICAL NOTE, found by testing a third codec. s = sqrt(resid/rr) is ill-conditioned as
rr -> 0. ZFP and fpzip flatten a near-uniform block outright (rr = 0 exactly), but SZ3
leaves a tiny nonzero residual, so s became enormous and amplified the codec's own
numerical noise -- 9.8e-09 instead of 1e-16 on fmri_slice. Capping amplification at S_MAX
and synthesising the residual above that cap restores machine precision. A single-codec
test would not have surfaced this.

Where a block must be synthesised, a deterministic unit-norm checkerboard carries the
residual. Measured cost: none -- reconstruction RMSE is identical to four digits, because
the blocks a codec flattens are the ones that were nearly constant already.

Requires: pip install zfpy fpzip. SZ3 is optional and must be compiled -- see BUILD_SZ3.md.
"""
import numpy as np, os, glob, zfpy, fpzip
try:
    import sz3py
    HAVE_SZ3 = True
except Exception:
    HAVE_SZ3 = False

# ---------------- codec backends: the ONLY codec-specific code ----------------
class ZFP:
    name = 'zfp (transform, fixed-accuracy)'
    def __init__(self, tol_sigma): self.k = tol_sigma
    def param(self, f): return self.k*f.std()
    def enc(self, blk, p): return zfpy.compress_numpy(np.ascontiguousarray(blk), tolerance=p)
    def dec(self, s, shape): return zfpy.decompress_numpy(s)

class FPZIP:
    name = 'fpzip (predictive, fixed-precision)'
    def __init__(self, precision): self.k = precision
    def param(self, f): return self.k
    def enc(self, blk, p): return fpzip.compress(np.ascontiguousarray(blk), precision=int(p), order='C')
    def dec(self, s, shape): return fpzip.decompress(s, order='C').reshape(shape)

class SZ3:
    name = 'sz3 (prediction + quantisation, abs error bound)'
    def __init__(self, eb_sigma): self.k = eb_sigma
    def param(self, f): return self.k*f.std()
    def enc(self, blk, p): return sz3py.compress(blk, p)[0]
    def dec(self, s, shape): return sz3py.decompress(s, tuple(shape))

# ---------------- dimension-general blocking ----------------
def blockify(f, B):
    d = f.ndim
    shp = []
    for n in f.shape: shp += [n//B, B]
    x = f.reshape(shp)
    perm = list(range(0, 2*d, 2)) + list(range(1, 2*d, 2))
    return x.transpose(perm)                 # (b1..bd, B..B)

def unblockify(cb, shape):
    d = len(shape)
    perm = []
    for i in range(d): perm += [i, d+i]
    x = cb.transpose(perm)
    return x.reshape(shape)

# ---------------- the layer ----------------
S_MAX = 4.0   # cap on residual amplification; above this, synthesise instead

def encode(f, B, codec, s_max=S_MAX):
    fb = blockify(f, B)
    d = f.ndim
    nb = fb.shape[:d]; N = B**d
    ax = tuple(range(d, 2*d))
    mu = fb.mean(axis=ax)
    E  = (fb**2).sum(axis=ax)
    p  = codec.param(f)
    streams = {}
    sc = np.empty(nb); flat = np.zeros(nb, bool)
    nbytes = 0
    for idx in np.ndindex(*nb):
        blk = fb[idx]
        s = codec.enc(blk, p); streams[idx] = s; nbytes += len(s)
        hat = codec.dec(s, blk.shape)
        r = hat - hat.mean(); rr = float((r**2).sum())
        resid = max(float(E[idx]) - N*float(mu[idx])**2, 0.0)   # >=0 by Cauchy-Schwarz
        # s = sqrt(resid/rr) is ill-conditioned as rr -> 0: a codec that leaves a
        # tiny residual instead of flattening would have that residual's numerical
        # noise amplified by s. Above s_max, synthesise the residual instead.
        if rr > 1e-30 and resid <= (s_max**2)*rr:
            sc[idx] = np.sqrt(resid/rr)
        else:
            sc[idx] = np.sqrt(resid); flat[idx] = True
    bits = nbytes*8 + 3*64*int(np.prod(nb))
    return dict(streams=streams, mu=mu, sc=sc, E=E, flat=flat, bits=bits,
                shape=f.shape, B=B, N=N, nb=nb, codec=codec, d=d)

def _checker(B, d, N):
    g = np.indices((B,)*d).sum(axis=0)
    return np.where(g % 2 == 0, 1.0, -1.0)/np.sqrt(N)

def decode(st, corrected=True):
    B, d, N = st['B'], st['d'], st['N']
    chk = _checker(B, d, N)
    out = np.empty(tuple(st['nb']) + (B,)*d)
    for idx in np.ndindex(*st['nb']):
        hat = st['codec'].dec(st['streams'][idx], (B,)*d)
        if not corrected:
            out[idx] = hat
        elif st['flat'][idx]:
            out[idx] = st['mu'][idx] + chk*st['sc'][idx]
        else:
            out[idx] = st['mu'][idx] + st['sc'][idx]*(hat - hat.mean())
    return unblockify(out, st['shape'])

def read_region(st, lo, hi):
    """Exact mass and energy of a block-aligned region. No decompression."""
    sl = tuple(slice(a, b) for a, b in zip(lo, hi))
    return float(st['mu'][sl].sum())*st['N'], float(st['E'][sl].sum())

# ---------------- evaluation ----------------
def evaluate(f, B, codec, rng, n_regions=150):
    st = encode(f, B, codec)
    rec = decode(st, corrected=True)
    pln = decode(st, corrected=False)
    d = f.ndim; ax = tuple(range(d, 2*d))
    rb, pb, fb = blockify(rec, B), blockify(pln, B), blockify(f, B)
    M_o = fb.sum(axis=ax)
    me = float(np.abs(rb.sum(axis=ax)-M_o).max()/max(np.abs(M_o).max(), 1e-30))
    ok = st['E'] > 1e-12
    E_r = (rb**2).sum(axis=ax); E_p = (pb**2).sum(axis=ax)
    ee = float(np.abs(E_r[ok]-st['E'][ok]).max()/np.abs(st['E'][ok]).max())
    ep = float(np.abs(E_p[ok]-st['E'][ok]).max()/np.abs(st['E'][ok]).max())
    wr = 0.0
    for _ in range(n_regions):
        lo, hi = [], []
        for n in st['nb']:
            a = rng.integers(0, max(n-1,1)); b = rng.integers(a+1, n+1)
            lo.append(a); hi.append(b)
        _, Er = read_region(st, lo, hi)
        sl = tuple(slice(a*B, b*B) for a, b in zip(lo, hi))
        true = float((rec[sl]**2).sum())
        if true > 1e-12: wr = max(wr, abs(Er-true)/true)
    mono = len(codec.enc(f, codec.param(f)))*8
    rngf = f.max()-f.min()
    return dict(mass=me, e_blk=ee, e_reg=wr, e_plain=ep, rate=st['bits']/mono,
                nr_plain=float(np.sqrt(((f-pln)**2).mean())/rngf),
                nr_corr=float(np.sqrt(((f-rec)**2).mean())/rngf),
                flat=float(st['flat'].mean()))

if __name__ == '__main__':
    rng = np.random.default_rng(0)
    jobs = [('real/astro_2d.npy', 32), ('real/fmri_slice.npy', 32),
            ('data/ns2d_turbulence.npy', 32),
            ('real/fmri_3d.npy', 16), ('real/fmri_3d.npy', 8)]
    codecs = [ZFP(0.02), FPZIP(20)] + ([SZ3(0.02)] if HAVE_SZ3 else [])
    if not HAVE_SZ3:
        print('(sz3 not built -- see BUILD_SZ3.md; running zfp and fpzip only)')
    for codec in codecs:
        print(f"\n=== {codec.name} ===")
        print(f"{'field':>16} {'dim':>4} {'B':>3} {'mass':>9} {'E blk':>9} {'E reg':>9} "
              f"{'E plain':>9} {'rate':>7} {'flat':>6}")
        for path, B in jobs:
            if not os.path.exists(path): continue
            f = np.load(path)
            if any(n % B for n in f.shape): continue
            r = evaluate(f, B, codec, rng)
            print(f"{os.path.basename(path)[:-4]:>16} {f.ndim:4d} {B:3d} {r['mass']:9.2e} "
                  f"{r['e_blk']:9.2e} {r['e_reg']:9.2e} {r['e_plain']:9.2e} "
                  f"{r['rate']:6.2f}x {r['flat']:6.1%}")
