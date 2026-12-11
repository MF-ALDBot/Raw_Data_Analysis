"""Optical model for the refellips fit of the FilmSense data.

Stack: air | TiO2 (Cauchy) | SiO2 (2.8 nm) | Si; 7 wavelength channels (the UV channel is not used, TiO2 absorbs there);
angle of incidence 71.022 deg (instrument value) plus an optional small per-wafer offset (|offset| <= 0.3 deg).
The model N, C, S are averaged over each LED's emission band (Gaussian, FWHM from the FilmSense file header) and
renormalized like the instrument export. The TiO2 optical constants are shared by all runs on one wafer stack
(n633 in [2.2, 2.55], Cauchy B, C >= 0); the TiO2 thickness is fitted for every data point."""
import os, math, numpy as np, pandas as pd
from scipy.optimize import least_squares
import refellips
from refellips.reflect_modelSE import ReflectModelSE
from refellips.dispersion import RI, Cauchy, load_material

R = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'ellipsometry_data') + os.sep
CHS = ['Blue', 'Green', 'Yellow', 'Red', 'IR735', 'IR850', 'IR950']
AOI0 = 71.022
L633 = 0.633
Q = np.linspace(-1.5, 1.5, 11)          # bandwidth quadrature in units of 2 sigma (+-3 sigma)


def header(path):
    L = open(path).read().split('\n')[2:10]
    h = {n: (float(l.split()[0]), float(l.split()[1])) for n, l in zip(['UV'] + CHS, L)}
    return np.array([h[c][0] for c in CHS]), np.array([h[c][1] for c in CHS])


def load_run(rid, path=None):
    """FilmSense export of one experiment: normalized N, C, S of the 7 channels, psi/delta, LED centres and FWHM, and
    the thickness reported by the FilmSense software (fs_thickness; used for the stack detection and as start values)."""
    path = path or (R + rid + '.txt')
    d = pd.read_csv(path, sep='\t', skiprows=10)
    wl, fw = header(path)
    N = np.stack([d[f'{c}_N'].values for c in CHS], 1); Cc = np.stack([d[f'{c}_C'].values for c in CHS], 1)
    S = np.stack([d[f'{c}_S'].values for c in CHS], 1)
    nrm = np.sqrt(N**2 + Cc**2 + S**2); N, Cc, S = N/nrm, Cc/nrm, S/nrm
    psi = np.degrees(0.5*np.arccos(np.clip(N, -1, 1))); delta = np.degrees(np.arctan2(S, Cc))
    return dict(time=d['Time'].values, fs_thickness=d['Thick(nm).2'].values, wl=wl, fw=fw,
                ncs=np.stack([N, Cc, S], 2), psi=psi, delta=delta)


def cauchy_A(n633, B, C): return n633 - B/L633**2 - C/L633**4


class Stack:
    def __init__(self):
        air = RI(os.path.join(os.path.dirname(refellips.__file__), "materials", "air.csv"))
        self.tio2 = Cauchy(2.16, 0.024, 0.005); self.layer = self.tio2(100.0); self.ox = RI([1.4563, 0])(28.0)
        for l in (self.layer, self.ox): l.vfsolv.setp(vary=False, value=0)
        self.m = ReflectModelSE(air | self.layer | self.ox | load_material("silicon")())
        self.m.delta_offset.setp(value=0, vary=False)

    def set(self, n633, B, C, sio2, t):
        self.tio2.A.value, self.tio2.B.value, self.tio2.C.value = cauchy_A(n633, B, C), B, C
        self.ox.thick.value = sio2*10; self.layer.thick.value = t*10

    def psi_delta(self, wl, aoi):
        return self.m(np.c_[wl, np.full(len(wl), aoi)])

    def ncs(self, wl, fw, aoi, bw=1.0):
        if bw <= 0:
            p, d = self.psi_delta(wl, aoi); p, d = np.radians(p), np.radians(d)
            return np.stack([np.cos(2*p), np.sin(2*p)*np.cos(d), np.sin(2*p)*np.sin(d)], 1)
        sig = fw*bw/2.3548
        g = wl[:, None] + Q[None, :]*2*sig[:, None]
        w = np.exp(-0.5*((g - wl[:, None])/sig[:, None])**2); w /= w.sum(1, keepdims=True)
        p, d = self.psi_delta(g.ravel(), aoi); p, d = np.radians(p).reshape(g.shape), np.radians(d).reshape(g.shape)
        v = np.stack([(w*np.cos(2*p)).sum(1), (w*np.sin(2*p)*np.cos(d)).sum(1), (w*np.sin(2*p)*np.sin(d)).sum(1)], 1)
        return v/np.linalg.norm(v, axis=1, keepdims=True)


def pd_resid(M, run, i, aoi=AOI0):
    p, d = M.psi_delta(run['wl'], aoi)
    return np.r_[p - run['psi'][i], (d - run['delta'][i] + 180.0) % 360.0 - 180.0]


def fit_thickness_trace(run, g):
    """Per point TiO2 thickness with the stack optical constants g (dict n633, B, C, sio2, daoi, bw)."""
    M = Stack(); n = len(run['time']); aoi = AOI0 + g['daoi']
    out = dict(thick=np.zeros(n), rmse_ncs=np.zeros(n), rmse_pd=np.zeros(n))
    t = max(run['fs_thickness'][0], 0.05)
    for i in range(n):
        def F(z): M.set(g['n633'], g['B'], g['C'], g['sio2'], z[0]); return (M.ncs(run['wl'], run['fw'], aoi, g['bw']) - run['ncs'][i]).ravel()
        s = least_squares(F, [t], bounds=([0.0], [900.0]))
        t = s.x[0]; M.set(g['n633'], g['B'], g['C'], g['sio2'], t)
        out['thick'][i] = t; out['rmse_ncs'][i] = np.sqrt(np.mean(s.fun**2))
        out['rmse_pd'][i] = np.sqrt(np.mean(pd_resid(M, run, i, aoi)**2))
    return out


GLB = dict(n633=(2.2, 2.55), B=(0.0, 0.1), C=(0.0, 0.05), sio2=(0.0, 5.0), daoi=(-0.3, 0.3))   # SiO2 is kept fixed at 2.8 nm
DEF = dict(n633=2.42, B=0.024, C=0.005, sio2=2.8, daoi=0.0, bw=1.0)


def fit_stack_globals(points, free, g0=None):
    """points: list of (run_dict, row_index, t0). Shared parameters in `free`, one thickness per point. NCS residuals."""
    from scipy.sparse import lil_matrix
    M = Stack(); G = dict(DEF); G.update(g0 or {}); ng, n, m = len(free), len(points), 3*len(CHS)
    x0 = np.r_[[G[k] for k in free], [t for _, _, t in points]]
    lo = np.r_[[GLB[k][0] for k in free], np.zeros(n)]; hi = np.r_[[GLB[k][1] for k in free], np.full(n, 900.0)]
    x0 = np.clip(x0, lo + 1e-9, hi - 1e-9)
    def unpack(x): g = dict(G); g.update(dict(zip(free, x[:ng]))); return g, x[ng:]
    def F(x):
        g, ts = unpack(x); res = []
        for (run, i, _), t in zip(points, ts):
            M.set(g['n633'], g['B'], g['C'], g['sio2'], t)
            res.append((M.ncs(run['wl'], run['fw'], AOI0 + g['daoi'], g['bw']) - run['ncs'][i]).ravel())
        return np.concatenate(res)
    J = lil_matrix((n*m, ng + n), dtype=int); J[:, :ng] = 1
    for i in range(n): J[i*m:(i+1)*m, ng + i] = 1
    s = least_squares(F, x0, bounds=(lo, hi), jac_sparsity=J, x_scale='jac', max_nfev=300)
    g, ts = unpack(s.x)
    return g, ts, np.sqrt(np.mean(s.fun.reshape(n, m)**2, axis=1))
