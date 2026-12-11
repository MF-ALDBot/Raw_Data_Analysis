"""All experiments of the analysis (campaign overview YAML files + sweep and repeatability JSON files) with their start time,
dep_rate_refellips and the refellips optical constants used for them."""
import os, glob, json, yaml, pandas as pd
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
COLS = ['run_start_time_utc', 'dep_rate_refellips', 'refellips_n633', 'refellips_cauchy_B', 'refellips_cauchy_C', 'refellips_aoi_offset_deg']

def load_runs():
    rows = []
    for f in sorted(glob.glob(os.path.join(ROOT, 'campaigns', '*', '*_campaign_overview.yaml'))):
        rows += [{'run_id': r['run_id'], **{c: r[c] for c in COLS}} for r in yaml.safe_load(open(f))['runs']]
    for f in sorted(glob.glob(os.path.join(ROOT, 'Sweeps', '*.json')) + glob.glob(os.path.join(ROOT, 'Repeatability', '*.json'))):
        runs = json.load(open(f))['runs']
        rows += [{'run_id': runs['run_id'][k], **{c: runs[c][k] for c in COLS}} for k in runs['run_id']]
    return pd.DataFrame(rows).drop_duplicates('run_id').set_index('run_id').sort_values('run_start_time_utc')

def constants(row):
    """Optical-model parameters of one run (SiO2 2.8 nm, LED bandwidth from the file header)."""
    return dict(n633=row['refellips_n633'], B=row['refellips_cauchy_B'], C=row['refellips_cauchy_C'], sio2=2.8,
                daoi=row['refellips_aoi_offset_deg'], bw=1.0)
