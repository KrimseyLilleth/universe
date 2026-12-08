# Self-consistent-field (Hachisu 1986) solver for a uniformly rotating,
# uniform-density, self-gravitating fluid body in Newtonian gravity (G=rho=1).
# Used for the "On its own (Dyson ring)" mode of klimax_fluid_ring.html.
# Run: python3 klimax_dyson_ring_solver.py 150 90   (needs numpy, scipy; about 2 GB of memory)
# First solves a spinning spheroid with a known exact answer as a check, then the ring
# whose inner and outer edges have the Klimax ratio phi^-3.
import numpy as np, sys, time
from scipy.special import ellipk
from scipy.interpolate import RegularGridInterpolator
from scipy import ndimage
PHI=(1+5**.5)/2

def build(nw, nz, wmax=1.05, zmax=0.65, sub=4):
    dw, dz = wmax/nw, zmax/nz
    w = (np.arange(nw)+0.5)*dw; z = (np.arange(nz)+0.5)*dz
    Wt, Zt = np.meshgrid(w, z, indexing='ij'); Wt=Wt.ravel(); Zt=Zt.ravel()
    N = nw*nz
    def kern(tw, tz, sw, sz):   # potential at target from unit-density source point (ring), incl. mirror
        out = 0
        for s in (sz, -sz):
            d2 = (tw+sw)**2 + (tz-s)**2
            m = np.clip(4*tw*sw/d2, 0, 1-1e-15)
            out = out - 4*sw*ellipk(m)/np.sqrt(d2)
        return out
    K = np.empty((N, N))
    for i in range(N):
        K[i] = kern(Wt[i], Zt[i], Wt, Zt)*dw*dz
    # near-field correction with sub-sampling
    off = (np.arange(sub)+0.5)/sub - 0.5
    iw = np.repeat(np.arange(nw), nz); iz = np.tile(np.arange(nz), nw)
    for i in range(N):
        near = np.where((abs(iw-iw[i])<=2) & (abs(iz-iz[i])<=2))[0]
        acc = 0
        for a in off:
            for b in off:
                acc = acc + kern(Wt[i], Zt[i], Wt[near]+a*dw, Zt[near]+b*dz)
        K[i, near] = acc/sub**2*dw*dz
    return w, z, K

def solve(w, z, K, pA, pB, init, iters=300):
    nw, nz = len(w), len(z)
    rho = init.astype(float)
    for it in range(iters):
        Phi = (K@rho.ravel()).reshape(nw, nz)
        f = RegularGridInterpolator((w, z), Phi, bounds_error=False, fill_value=None)
        PA, PB = f([pA])[0], f([pB])[0]
        Om2 = 2*(PA-PB)/(pA[0]**2-pB[0]**2) if pA[0]!=pB[0] else None
        C = PB - Om2*pB[0]**2/2
        H = C - Phi + Om2*w[:,None]**2/2
        new = H > 0
        lab, _ = ndimage.label(new)
        # keep component containing the midpoint between the two fixed points (on equator)
        ic = np.argmin(abs(w-(pA[0]+pB[0])/2)) if pA[1]==0 and pB[1]==0 else np.argmin(abs(w-0.0))
        new = lab == lab[ic, 0]
        change = np.abs(new.astype(float)-rho).sum()
        rho = new.astype(float)
        if change == 0 and it > 5: break
    return rho, H, Om2, Phi, it

if __name__ == '__main__':
    nw, nz = int(sys.argv[1]), int(sys.argv[2])
    t=time.time(); w, z, K = build(nw, nz); print('kernel', time.time()-t, 's', flush=True)
    dw, dz = w[1]-w[0], z[1]-z[0]
    # --- validation: Maclaurin spheroid with polar/equatorial axis ratio q ---
    q = 0.6
    init = (w[:,None]**2 + (z[None,:]/q)**2) < 1
    rho, H, Om2, Phi, it = solve(w, z, K, (1.0, 0.0), (0.0, q), init)
    e = np.sqrt(1-q*q)
    exact = (2*np.sqrt(1-e*e)/e**3*(3-2*e*e)*np.arcsin(e) - 6*(1-e*e)/e**2)
    print('Maclaurin q=%.2f  Omega^2/(pi G rho): SCF %.5f  exact %.5f  (iters %d)'%(q, Om2/np.pi, exact, it))
    # --- Klimax Dyson ring: inner edge A = phi^-3, outer edge 1 ---
    A = PHI**-3
    init = ((w[:,None]-PHI**-1)**2 + z[None,:]**2) < (PHI**-2)**2
    rho, H, Om2, Phi, it = solve(w, z, K, (A, 0.0), (1.0, 0.0), init)
    mass = (rho*2*np.pi*w[:,None]).sum()*dw*dz*2
    Hin = np.where(rho>0, H, -np.inf)
    i, j = np.unravel_index(np.argmax(Hin), H.shape)
    # cross-section half-height and its location
    heights = [(z[rho[k]>0].max()+dz/2) if rho[k].any() else 0 for k in range(nw)]
    k = int(np.argmax(heights))
    # equatorial pressure maximum (refine with parabola)
    eq = Hin[:,0]; m = int(np.argmax(eq))
    a_, b_, c_ = eq[m-1], eq[m], eq[m+1]; wpk = w[m] + dw*0.5*(a_-c_)/(a_-2*b_+c_)
    print('Klimax ring: iters %d  Omega^2/(pi G rho)=%.5f  mass=%.5f'%(it, Om2/np.pi, mass))
    print('  pressure max at w=%.4f  (Klimax units r=1: %.4f)'%(wpk, wpk/PHI**-2))
    print('  max half-height %.4f at w=%.4f ; half-width %.4f ; height/halfwidth %.4f'%(heights[k], w[k], (1-A)/2, heights[k]/((1-A)/2)))
    np.savez('dyson_%d.npz'%nw, w=w, z=z, rho=rho, H=H, Om2=Om2)
