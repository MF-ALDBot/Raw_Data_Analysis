"""Step 3: growth per cycle of every run from the fitted thickness traces (thickness_refellips/).

The thickness is sampled at the end of every ALD cycle (cycle_end_times.csv: cycle end times on the time axis of the
ellipsometry file, from the ALDBot run logs) and the growth per cycle is the slope of a linear fit of thickness vs
cycle number from cycle 11 to the last cycle - the same definition ALDBot uses for dep_rate_fit
(ald_data_processing.py), including its rule that a run without any per-cycle growth > 0.001 nm counts as 0.
Runs aborted before enough cycles have no entry in cycle_end_times.csv and get 0.
Usage: python compute_gpc.py [run_id ...]   -> prints the result and compares it with dep_rate_refellips in the
data files"""
import os, sys, numpy as np, pandas as pd
from scipy.stats import linregress
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from runs import load_runs
TRACES = os.path.join(HERE, '..', 'thickness_refellips')
ENDS = pd.read_csv(os.path.join(HERE, 'cycle_end_times.csv'))
REF = load_runs()['dep_rate_refellips']

def gpc(rid):
    e = ENDS[ENDS.run_id == rid].sort_values('cycle').cycle_end_time_s.values
    if len(e) == 0: return 0.0
    d = pd.read_csv(os.path.join(TRACES, rid + '.csv')); t, th = d.time_s.values, d.thickness_nm.values
    y = th[np.clip(np.searchsorted(t, e, side='right') - 1, 0, len(t) - 1)]
    x = np.arange(1, len(y) + 1); growth = np.diff(y)[1:][9:]
    return linregress(x[10:], y[10:]).slope if (growth > 0.001).any() else 0.0

if __name__ == '__main__':
    ids = sys.argv[1:] or [f[:-4] for f in sorted(os.listdir(TRACES))]
    out = pd.DataFrame([dict(run_id=r, gpc=gpc(r), published=REF[r]) for r in ids])
    out['diff'] = out.gpc - out.published
    print(out.to_string(index=False)); print('max |difference|: %.2e nm/cycle' % out['diff'].abs().max())
