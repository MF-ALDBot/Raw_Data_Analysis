"""Step 2: TiO2 thickness at every data point of every experiment, with the optical constants stored for that
experiment (refellips_* columns). Writes ../thickness_refellips/<run_id>.csv (time, thickness, N/C/S residual).
Usage: python fit_thickness.py [run_id ...] [--nproc N]"""
import os, sys, warnings, pandas as pd
from multiprocessing import Pool
warnings.filterwarnings('ignore')
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from optics import load_run, fit_thickness_trace
from runs import load_runs, constants
RUNS = load_runs(); OUT = os.path.join(HERE, '..', 'thickness_refellips'); os.makedirs(OUT, exist_ok=True)

def work(rid):
    run = load_run(rid); r = fit_thickness_trace(run, constants(RUNS.loc[rid]))
    pd.DataFrame({'time_s': run['time'], 'thickness_nm': r['thick'].round(5), 'rmse_ncs': r['rmse_ncs'].round(6)}).to_csv(
        os.path.join(OUT, rid + '.csv'), index=False)
    return rid

if __name__ == '__main__':
    args = sys.argv[1:]; nproc = 8
    if '--nproc' in args: i = args.index('--nproc'); nproc = int(args[i+1]); args = args[:i] + args[i+2:]
    ids = args or list(RUNS.index)
    with Pool(nproc) as p:
        for k, _ in enumerate(p.imap_unordered(work, ids)):
            if k % 50 == 0: print(k, '/', len(ids), flush=True)
