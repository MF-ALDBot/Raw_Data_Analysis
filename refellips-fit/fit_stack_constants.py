"""Step 1: TiO2 optical constants per wafer stack.

Wafer stacks: experiments deposited on top of each other on the same wafer. They are identified by sorting all
experiments by run_start_time_utc and starting a new stack whenever an experiment starts on a (nearly) bare wafer,
i.e. its initial thickness is below half of the previous experiment's final thickness, or below 3 nm after a film
thicker than 6 nm.
Calibration points: the last data point of every experiment on the stack plus the first point of the stack. Free
shared parameters: n633, Cauchy B and C; an angle-of-incidence offset (|offset| <= 0.3 deg) is added only if it
lowers the median N, C, S residual by more than 2 %. SiO2 is fixed at 2.8 nm. One TiO2 thickness per calibration point.
Usage: python fit_stack_constants.py [stack ...]   -> optical_constants_new.csv (per experiment) and a comparison
with the refellips_* columns of the data files."""
import os, sys, warnings, numpy as np, pandas as pd
from multiprocessing import Pool
warnings.filterwarnings('ignore')
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from optics import load_run, fit_stack_globals
from runs import load_runs

def stacks(runs):
    s, out, prev_end = 0, [], None
    for rid in runs.index:
        th = load_run(rid)['fs_thickness']
        if prev_end is not None and (th[0] < 0.5*prev_end or (th[0] < 3 and prev_end > 6)): s += 1
        out.append(s); prev_end = th[-1]
    return pd.Series(out, index=runs.index)

def fit(ids):
    pts = []
    for k, rid in enumerate(ids):
        run = load_run(rid)
        if k == 0: pts.append((run, 0, max(run['fs_thickness'][0], 0.05)))
        pts.append((run, len(run['time']) - 1, max(run['fs_thickness'][-1], 0.05)))
    g, _, rm = fit_stack_globals(pts, ['n633', 'B', 'C']); best = (np.median(rm), g, ['n633', 'B', 'C'])
    g2, _, rm2 = fit_stack_globals(pts, best[2] + ['daoi'], g)
    if np.median(rm2) < 0.98*best[0]: best = (np.median(rm2), g2, best[2] + ['daoi'])
    return best[1]

if __name__ == '__main__':
    runs = load_runs(); st = stacks(runs)
    sel = [int(a) for a in sys.argv[1:]] or sorted(st.unique())
    print('stacks:', st.value_counts().sort_index().to_dict(), flush=True)
    with Pool(min(8, len(sel))) as p: res = p.map(fit, [list(st.index[st == s]) for s in sel])
    rows = []
    for s, g in zip(sel, res):
        for rid in st.index[st == s]:
            rows.append(dict(run_id=rid, stack=s, refellips_n633=g['n633'], refellips_cauchy_B=g['B'], refellips_cauchy_C=g['C'], refellips_aoi_offset_deg=g['daoi']))
    new = pd.DataFrame(rows).set_index('run_id'); new.to_csv(os.path.join(HERE, 'optical_constants_new.csv'))
    cols = ['refellips_n633', 'refellips_cauchy_B', 'refellips_cauchy_C', 'refellips_aoi_offset_deg']
    print('max |difference| to the data files:', (new[cols] - runs.loc[new.index, cols]).abs().max().round(6).to_dict())
