
Songbird invariant strata
 · PY
"""
songbird_invariant_strata.py -- how many conserved quantities can be made exact for
an arbitrary SUB-REGION of a compressed store, and of which kinds.
 
Context: a global conservation layer (conserved-field-compression) makes the field's
TOTAL integral exact. That is a different guarantee from making every sub-region exact
-- correcting the total redistributes error rather than removing it:
 
    field              B  global E err  worst region, no corr  global corr  per-block corr
    diffusion_blobs   32      2.22e-16                 4.586%       4.391%          0.000%
    kolmogorov_synth  32      1.11e-16                 3.375%       1.459%          0.000%
    ns2d_turbulence   32      0.00e+00                 2.371%       1.678%          0.000%
    shear_layer       32      1.11e-16                 4.781%       4.598%          0.000%
 
A single global scale leaves the worst sub-region off by 4.4-4.6% on smooth fields,
essentially unimproved from no correction at all. Analysts query sub-volumes, so
regional exactness is the guarantee they consume. Cost to upgrade: one float per block.
 
THE STRATA, measured on four 2D regimes (three of them solver output):
 
  LINEAR INVARIANTS -- free, any number.
    Pin each block's DC coefficient. DC *is* the block mean, so mass is exact with no
    correction at all (1e-14 to 1e-16 across all fields). For a vector field each
    component's DC gives that momentum component the same way: a 3D velocity field
    gets mass plus three momenta per block for the cost of four unquantised numbers.
 
  ANY ONE QUADRATIC INVARIANT -- one float per block, always feasible.
    Scale the AC coefficients only, leaving DC pinned, so the linear invariants are
    untouched while the quadratic one lands exactly. 0% infeasible on every field at
    every block size:
 
        field              B  infeasible   blk E err
        diffusion_blobs   32        0.0%    2.92e-16
        kolmogorov_synth  32        0.0%    4.81e-16
        ns2d_turbulence   32        0.0%    2.85e-16
        shear_layer       32        0.0%    1.67e-16
 
    It need not be energy -- enstrophy alone corrects to 1e-16 the same way. Any
    positive-definite diagonal quadratic form in the block basis qualifies.
 
  TWO QUADRATIC INVARIANTS -- not achieved. A characterised boundary.
    Three constructions were tried and all fail on the blocks carrying most of the
    field's content:
      1. multiplicative 2-band scaling  -- 95-100% infeasible except on broadband noise
      2. additive refill of zeroed top-band slots -- rescues smooth fields partially
         (100% -> 55.6% on diffusion, 96.9% -> 29.7% on shear) but goes 0% -> 100%
         infeasible on broadband
      3. unified bidirectional top-band parameter (attenuate OR refill) -- reaches 0%
         on broadband but doubles its error (1.71e-2 -> 3.85e-2), and still 84-100%
         infeasible on physical turbulence
    A top-band-width sweep (0.25, 0.10, 0.04) moved feasibility not at all on the three
    solver fields.
 
    The infeasible blocks are not negligible -- they hold 48-100% of the field's energy
    and enstrophy -- so storing their invariants explicitly is not a cheap patch over a
    small remainder:
 
        field              B  blocks infeas  their E share  their Z share
        diffusion_blobs   32         55.6%         50.02%         48.03%
        ns2d_turbulence   64        100.0%        100.00%        100.00%
        shear_layer       32         29.7%         53.59%         69.84%
 
    Diagnosis: once quantisation has fixed a block's spectral shape, reweighting what
    survives cannot hit two independent spectral moments, because the surviving content
    does not span enough of the (energy, enstrophy) plane. An earlier reading -- "the
    high band is empty, you cannot amplify zero" -- is incomplete: construction 3 can
    both attenuate and refill the high band and still fails.
 
Face coupling across block boundaries is handled by the boundary/interior split in
songbird_bubble_split.py, which decouples the per-block corrections exactly.
 
2D only. Requires scipy. Run corpus.py first for data/*.npy.
"""
import numpy as np, glob, os
from scipy.fft import dctn, idctn
 
def split_blocks(f, B):
    nx, ny = f.shape
    return f.reshape(nx//B, B, ny//B, B).transpose(0, 2, 1, 3)
 
def lam_interior(B):
    l = 4*np.sin(np.pi*np.arange(B-2)/(2*(B-2)))**2
    return l[:, None] + l[None, :]
 
def strata(f, B, q):
    """Returns per-block exactness for: mass (free), energy alone, enstrophy alone,
    and the feasibility of both quadratics together."""
    fb = split_blocks(f, B)
    inner = fb[:, :, 1:-1, 1:-1]
    Bi, LAM = B-2, lam_interior(B)
 
    C = dctn(inner, axes=(2,3), norm='ortho')
    c = np.round(C/q)*q
    dc = C[:, :, 0, 0].copy()                 # pinned -> mass exact, no correction
    ac = c.copy(); ac[:, :, 0, 0] = 0.0
 
    M_t = inner.sum(axis=(2,3))
    E_t = (inner**2).sum(axis=(2,3)) - dc**2  # AC share
    Z_t = ((np.diff(inner, axis=2)**2).sum(axis=(2,3))
           + (np.diff(inner, axis=3)**2).sum(axis=(2,3)))
    AC_E = (ac**2).sum(axis=(2,3))
    AC_Z = (LAM[None,None]*ac**2).sum(axis=(2,3))
 
    mass_err = np.abs(dc*Bi - M_t)/np.maximum(np.abs(M_t), 1e-12)
 
    okE = (E_t > 0) & (AC_E > 1e-18)
    E_r = dc**2 + np.where(okE, E_t/np.where(AC_E > 0, AC_E, 1), 1.0)*AC_E
    err_E = np.abs(E_r - (E_t + dc**2))/np.maximum(E_t + dc**2, 1e-12)
 
    okZ = (Z_t > 0) & (AC_Z > 1e-18)
    Z_r = np.where(okZ, Z_t/np.where(AC_Z > 0, AC_Z, 1), 1.0)*AC_Z
    err_Z = np.abs(Z_r - Z_t)/np.maximum(Z_t, 1e-12)
 
    glo, ghi = LAM <= np.median(LAM), LAM > np.median(LAM)
    A1 = (ac[:,:,glo]**2).sum(2);            A2 = (ac[:,:,ghi]**2).sum(2)
    B1 = (LAM[glo]*ac[:,:,glo]**2).sum(2);   B2 = (LAM[ghi]*ac[:,:,ghi]**2).sum(2)
    det = A1*B2 - A2*B1
    ok2 = np.abs(det) > 1e-18
    ds = np.where(ok2, det, 1.0)
    both = ok2 & ((B2*E_t - A2*Z_t)/ds > 0) & ((-B1*E_t + A1*Z_t)/ds > 0)
 
    ne = (E_t > 1e-12) & (Z_t > 1e-12)
    pick = lambda a, m: float(np.abs(a[m]).max()) if m.any() else float('nan')
    return dict(mass=pick(mass_err, np.abs(M_t) > 1e-9),
                energy=pick(err_E, okE & ne),
                enstrophy=pick(err_Z, okZ & ne),
                both_infeasible=1.0 - (both & ne).sum()/max(ne.sum(), 1),
                bad_share=float(E_t[ne & ~both].sum()/max(E_t[ne].sum(), 1e-30)))
 
if __name__ == '__main__':
    paths = sorted(glob.glob(os.path.join(os.path.dirname(__file__) or '.',
                                          'data', '*.npy')))
    if not paths:
        raise SystemExit("run corpus.py first to write data/*.npy")
    print("per-block exactness by invariant kind (DC pinned, AC scaled)\n")
    print(f"{'field':>17} {'B':>4} {'mass':>10} {'energy':>10} {'enstrophy':>10} "
          f"{'2-quad infeas':>14} {'its E share':>12}")
    for path in paths:
        name = os.path.basename(path)[:-4]
        f = np.load(path)
        for B in (32, 64):
            r = strata(f, B, 0.5*f.std())
            print(f"{name:>17} {B:4d} {r['mass']:10.2e} {r['energy']:10.2e} "
                  f"{r['enstrophy']:10.2e} {r['both_infeasible']:14.1%} "
                  f"{r['bad_share']:12.1%}")
        print()
 
