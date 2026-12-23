import numpy as np, glob, os
from scipy.fft import dctn, idctn

# ---------------- 2D check on real measured fields ----------------
import importlib.util
spec = importlib.util.spec_from_file_location('s','songbird_invariant_strata.py')
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)

print("=== 2D strata on REAL measured data ===")
print(f"{'field':>16} {'B':>4} {'mass':>10} {'energy':>10} {'enstrophy':>10} {'2-quad infeas':>14}")
for p, Bs in [('real/astro_2d.npy',(32,64)), ('real/fmri_slice.npy',(32,))]:
    f = np.load(p); name = os.path.basename(p)[:-4]
    for B in Bs:
        r = m.strata(f, B, 0.5*f.std())
        print(f"{name:>16} {B:4d} {r['mass']:10.2e} {r['energy']:10.2e} "
              f"{r['enstrophy']:10.2e} {r['both_infeasible']:14.1%}")

# ---------------- 3D mechanism ----------------
def blocks3(f, B):
    nx, ny, nz = f.shape
    return (f.reshape(nx//B,B, ny//B,B, nz//B,B)
             .transpose(0,2,4,1,3,5))                    # (bx,by,bz,B,B,B)
def lam3(B):
    l = 4*np.sin(np.pi*np.arange(B)/(2*B))**2
    return l[:,None,None] + l[None,:,None] + l[None,None,:]
def lap_qf3(u):
    return float((np.diff(u,axis=0)**2).sum() + (np.diff(u,axis=1)**2).sum()
                 + (np.diff(u,axis=2)**2).sum())

def strata3(f, B, q):
    fb = blocks3(f, B)
    C  = dctn(fb, axes=(3,4,5), norm='ortho')
    c  = np.round(C/q)*q
    dc = C[:,:,:,0,0,0].copy()                           # pinned -> mass exact
    ac = c.copy(); ac[:,:,:,0,0,0] = 0.0
    LAM = lam3(B)

    M_t = fb.sum(axis=(3,4,5))
    E_t = (fb**2).sum(axis=(3,4,5)) - dc**2
    Z_t = ((np.diff(fb,axis=3)**2).sum(axis=(3,4,5))
           + (np.diff(fb,axis=4)**2).sum(axis=(3,4,5))
           + (np.diff(fb,axis=5)**2).sum(axis=(3,4,5)))
    AC_E = (ac**2).sum(axis=(3,4,5))
    AC_Z = (LAM[None,None,None]*ac**2).sum(axis=(3,4,5))

    mass_err = np.abs(dc*(B**1.5) - M_t)/np.maximum(np.abs(M_t),1e-12)
    okE = (E_t>0)&(AC_E>1e-18)
    E_r = dc**2 + np.where(okE, E_t/np.where(AC_E>0,AC_E,1),1.0)*AC_E
    err_E = np.abs(E_r-(E_t+dc**2))/np.maximum(E_t+dc**2,1e-12)
    okZ = (Z_t>0)&(AC_Z>1e-18)
    Z_r = np.where(okZ, Z_t/np.where(AC_Z>0,AC_Z,1),1.0)*AC_Z
    err_Z = np.abs(Z_r-Z_t)/np.maximum(Z_t,1e-12)

    glo, ghi = LAM<=np.median(LAM), LAM>np.median(LAM)
    A1=(ac[:,:,:,glo]**2).sum(3); A2=(ac[:,:,:,ghi]**2).sum(3)
    B1=(LAM[glo]*ac[:,:,:,glo]**2).sum(3); B2=(LAM[ghi]*ac[:,:,:,ghi]**2).sum(3)
    det=A1*B2-A2*B1; ok2=np.abs(det)>1e-18; ds=np.where(ok2,det,1.0)
    both = ok2 & ((B2*E_t-A2*Z_t)/ds>0) & ((-B1*E_t+A1*Z_t)/ds>0)
    ne = (E_t>1e-12)&(Z_t>1e-12)
    pk = lambda a,msk: float(np.abs(a[msk]).max()) if msk.any() else float('nan')
    return dict(mass=pk(mass_err,np.abs(M_t)>1e-9), energy=pk(err_E,okE&ne),
                enstrophy=pk(err_Z,okZ&ne),
                both=1.0-(both&ne).sum()/max(ne.sum(),1))

def region3(f, B, q):
    """Exact 3D region reads with THREE face scalars per block. Measured overhead."""
    fb = blocks3(f, B)
    C = dctn(fb, axes=(3,4,5), norm='ortho')
    cnt = np.round(C/q); c = cnt*q
    rb = idctn(c, axes=(3,4,5), norm='ortho')
    fx = ((rb[:-1,:,:,-1,:,:] - rb[1:,:,:,0,:,:])**2).sum(axis=(3,4))
    fy = ((rb[:,:-1,:,:,-1,:] - rb[:,1:,:,:,0,:])**2).sum(axis=(3,4))
    fz = ((rb[:,:,:-1,:,:,-1] - rb[:,:,1:,:,:,0])**2).sum(axis=(3,4))
    LAM = lam3(B)
    nb = np.prod(np.array(f.shape)//B)
    overhead = 3*nb/ f.size
    # full-field read
    E = float((c**2).sum())
    Z = float((LAM[None,None,None]*c**2).sum()) + float(fx.sum()+fy.sum()+fz.sum())
    rec = (rb.transpose(0,3,1,4,2,5).reshape(f.shape))
    gE = abs(E-float((rec**2).sum()))/float((rec**2).sum())
    gZ = abs(Z-lap_qf3(rec))/lap_qf3(rec)
    # random block-aligned boxes
    rng = np.random.default_rng(0); nx,ny,nz = np.array(f.shape)//B
    wE=wZ=0.0
    for _ in range(10):
        x0=rng.integers(0,max(nx-1,1)); x1=rng.integers(x0+1,nx+1)
        y0=rng.integers(0,max(ny-1,1)); y1=rng.integers(y0+1,ny+1)
        z0=rng.integers(0,max(nz-1,1)); z1=rng.integers(z0+1,nz+1)
        cs = c[x0:x1,y0:y1,z0:z1]
        Er = float((cs**2).sum())
        Zr = float((LAM[None,None,None]*cs**2).sum()) \
           + float(fx[x0:x1-1,y0:y1,z0:z1].sum() + fy[x0:x1,y0:y1-1,z0:z1].sum()
                   + fz[x0:x1,y0:y1,z0:z1-1].sum())
        sub = rec[x0*B:x1*B, y0*B:y1*B, z0*B:z1*B]
        dE, dZ = float((sub**2).sum()), lap_qf3(sub)
        if dE>1e-12: wE=max(wE,abs(Er-dE)/dE)
        if dZ>1e-12: wZ=max(wZ,abs(Zr-dZ)/dZ)
    return overhead, gE, gZ, wE, wZ

def turb3(n=64, seed=5):
    r=np.random.default_rng(seed); k1=np.fft.fftfreq(n)*n
    KX,KY,KZ=np.meshgrid(k1,k1,k1,indexing='ij')
    k=np.sqrt(KX**2+KY**2+KZ**2); k[0,0,0]=1
    f=np.fft.ifftn((k**(-11/6.))*np.exp(2j*np.pi*r.random((n,n,n)))).real
    return (f-f.mean())/f.std()

print("\n=== 3D strata ===")
print(f"{'field':>16} {'B':>4} {'mass':>10} {'energy':>10} {'enstrophy':>10} {'2-quad infeas':>14}")
fields3 = {'fmri_3d (real)': np.load('real/fmri_3d.npy'), 'turb_3d': turb3(64)}
for nm, v in fields3.items():
    for B in (8, 16):
        if any(s % B for s in v.shape): continue
        r = strata3(v, B, 0.5*v.std())
        print(f"{nm:>16} {B:4d} {r['mass']:10.2e} {r['energy']:10.2e} "
              f"{r['enstrophy']:10.2e} {r['both']:14.1%}")

print("\n=== 3D region reads, face overhead MEASURED (3 scalars per block) ===")
print(f"{'field':>16} {'B':>4} {'overhead':>9} {'global E':>10} {'global Z':>10} "
      f"{'region E':>10} {'region Z':>10}")
for nm, v in fields3.items():
    for B in (8, 16):
        if any(s % B for s in v.shape): continue
        o,gE,gZ,wE,wZ = region3(v, B, 0.5*v.std())
        print(f"{nm:>16} {B:4d} {o:8.3%} {gE:10.2e} {gZ:10.2e} {wE:10.2e} {wZ:10.2e}")
