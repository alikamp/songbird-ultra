import numpy as np, os
os.makedirs('/home/claude/songbird/data', exist_ok=True)
N = 256

# ---------------- pseudo-spectral 2D Navier-Stokes (vorticity form) ----------
def ns2d(N=256, nu=1e-4, steps=600, dt=2e-3, seed=5, forced=False):
    r = np.random.default_rng(seed)
    k1 = np.fft.fftfreq(N)*N
    KX, KY = np.meshgrid(k1, k1, indexing='ij')
    K2 = KX**2 + KY**2; K2[0,0] = 1.0
    dealias = (np.abs(KX) < N/3) & (np.abs(KY) < N/3)
    # initial vorticity: random field with energy at mid wavenumbers
    k = np.sqrt(K2)
    amp = (k**2) * np.exp(-k**2/(2*18.0**2))
    w = np.fft.ifft2(amp*np.exp(2j*np.pi*r.random((N,N)))).real
    w -= w.mean(); w /= w.std()
    wh = np.fft.fft2(w)
    def rhs(wh):
        psih = wh/K2
        u =  np.fft.ifft2(1j*KY*psih).real
        v = -np.fft.ifft2(1j*KX*psih).real
        wx = np.fft.ifft2(1j*KX*wh).real
        wy = np.fft.ifft2(1j*KY*wh).real
        return -np.fft.fft2(u*wx + v*wy)*dealias
    for s in range(steps):
        k1_ = rhs(wh)
        w2  = (wh + 0.5*dt*k1_)*np.exp(-nu*K2*0.5*dt)
        k2_ = rhs(w2)
        wh  = (wh + dt*k2_)*np.exp(-nu*K2*dt)
    return np.fft.ifft2(wh).real

# ---------------- diffusion of a hot blob (very smooth) ----------------------
def diffusion(N=256, steps=400, dt=0.2, D=1.0, seed=2):
    r = np.random.default_rng(seed)
    f = np.zeros((N,N))
    for _ in range(6):
        cx, cy = r.integers(40, N-40, 2)
        xx, yy = np.ogrid[:N, :N]
        f += r.uniform(0.5,1.5)*np.exp(-(((xx-cx)**2+(yy-cy)**2)/(2*12.0**2)))
    k1 = np.fft.fftfreq(N)*N
    KX, KY = np.meshgrid(k1, k1, indexing='ij'); K2 = KX**2+KY**2
    fh = np.fft.fft2(f)
    fh *= np.exp(-D*K2*dt*steps*(2*np.pi/N)**2)
    return np.fft.ifft2(fh).real

# ---------------- Kelvin-Helmholtz style shear layer (sharp fronts) ----------
def shear_layer(N=256, steps=500, nu=2e-5, dt=2e-3, seed=4):
    r = np.random.default_rng(seed)
    y = np.linspace(0, 1, N, endpoint=False)
    prof = np.tanh((y-0.25)/0.02) - np.tanh((y-0.75)/0.02) - 1.0
    w = np.tile(prof[None,:], (N,1))*0 + np.gradient(np.tile(prof[None,:],(N,1)), axis=1)*N
    w += 0.15*w.std()*np.fft.ifft2(np.fft.fft2(r.normal(size=(N,N)))*
          (np.abs(np.fft.fftfreq(N)*N)[:,None] < 6)).real
    k1 = np.fft.fftfreq(N)*N
    KX, KY = np.meshgrid(k1, k1, indexing='ij'); K2 = KX**2+KY**2; K2[0,0]=1.0
    dealias = (np.abs(KX) < N/3) & (np.abs(KY) < N/3)
    wh = np.fft.fft2(w)
    def rhs(wh):
        psih = wh/K2
        u =  np.fft.ifft2(1j*KY*psih).real
        v = -np.fft.ifft2(1j*KX*psih).real
        wx = np.fft.ifft2(1j*KX*wh).real
        wy = np.fft.ifft2(1j*KY*wh).real
        return -np.fft.fft2(u*wx + v*wy)*dealias
    for s in range(steps):
        k1_ = rhs(wh)
        w2  = (wh + 0.5*dt*k1_)*np.exp(-nu*K2*0.5*dt)
        k2_ = rhs(w2)
        wh  = (wh + dt*k2_)*np.exp(-nu*K2*dt)
    return np.fft.ifft2(wh).real

def kolmo(N=256, slope=-5/3, seed=7):
    r = np.random.default_rng(seed)
    k1 = np.fft.fftfreq(N)*N
    KX, KY = np.meshgrid(k1, k1, indexing='ij')
    k = np.sqrt(KX**2+KY**2); k[0,0]=1.0
    f = np.fft.ifft2((k**(slope/2.0))*np.exp(2j*np.pi*r.random((N,N)))).real
    return f

def spectrum_slope(f):
    F = np.abs(np.fft.fft2(f))**2
    k1 = np.fft.fftfreq(f.shape[0])*f.shape[0]
    KX, KY = np.meshgrid(k1, k1, indexing='ij')
    k = np.sqrt(KX**2+KY**2).ravel(); P = F.ravel()
    m = (k>3)&(k<60)
    A = np.polyfit(np.log(k[m]), np.log(P[m]), 1)
    return A[0]

def smoothness(f):
    """mean |second difference| / std  -- small = long smooth runs"""
    d2 = np.diff(f, n=2, axis=1)
    return float(np.abs(d2).mean()/f.std())

fields = {
 'ns2d_turbulence': ns2d(),
 'diffusion_blobs': diffusion(),
 'shear_layer':     shear_layer(),
 'kolmogorov_synth':kolmo(),
}
print(f"{'field':>18} {'shape':>10} {'spec slope':>11} {'smoothness':>11} {'dyn range':>11}")
for name, f in fields.items():
    f = f.astype(np.float64)
    fn = (f - f.mean())/f.std()
    np.save(f'/home/claude/songbird/data/{name}.npy', fn)
    print(f"{name:>18} {str(fn.shape):>10} {spectrum_slope(fn):11.3f} "
          f"{smoothness(fn):11.4f} {fn.max()-fn.min():11.3f}")
