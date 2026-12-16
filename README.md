# Raw_Data_Analysis

Data analysis code and experimental datasets accompanying:

> **An automated materials acceleration platform for active-learning-driven atomic layer deposition**  
> M.B. Alghalayini\*, T. Kodalle\*, A. Gashi, A. Razumtcev, M. Surendran, S. Aloni, A.M. Schwartzberg, E.S. Barnard  
> *Digital Discovery*, 2026 (DOI: TBD)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25297261.svg)](https://doi.org/10.5281/zenodo.25297261)

This repository contains the Gaussian process (GP) modeling pipeline used to process PE-ALD experimental campaign data. It loads the ellipsometry-derived growth rate of [ALDBot](https://github.com/MF-ALDBot/ALDBot) experiments, fits GP models, computes predictive accuracy (RMSE) and information gain metrics, and generates the synthesis-property relationship analysis (including SHAP feature importance) reported in the paper.

## Repository structure

```
Raw_Data_Analysis/
├── analyze_full_campaign.ipynb      # Main analysis notebook (start here)
├── models/
│   ├── gpmodel_base.py              # Abstract GP base class
│   └── gpmodel_constant_PriorMean.py  # Constant prior mean GP (used in paper)
├── campaigns/
│   ├── AL_4D/                       # 4D active learning campaign (paper Fig. 2)
│   │   ├── AL_4D_campaign_overview.yaml          # Full per-run metadata (the runs used in the analysis)
│   │   ├── <campaign_id>_runs.csv                # Runs of one ALDBot run batch
│   │   ├── <campaign_id>_optimizer.csv           # GP optimizer recommendations of one ALDBot run batch
│   │   ├── combined_runs_df.csv                  # All runs with parameters and growth rates
│   │   ├── combined_optimizer_df.csv             # GP optimizer recommendations per step
│   │   ├── RMSE.json                             # RMSE vs. experiment count (100 trials)
│   │   ├── RMSE_baselines.json                   # Same for the baseline models (mean predictor, linear regression, random forest)
│   │   ├── merged_df.pkl                         # Cached GP hyperparameters after every experiment
│   │   └── exp_info_gain.csv                     # Cumulative information gain per step
│   ├── Random_4D/                   # 4D random sampling campaign (paper Fig. 2 baseline)
│   │   └── ...                      # Same structure as AL_4D
│   ├── AL_12D/                      # 12D active learning campaign (paper Fig. 3)
│   │   └── ...
│   └── Random_12D/                  # 12D random sampling campaign (paper Fig. 3 baseline)
│       └── ...
├── Sweeps/
│   ├── precursor_dose_time_sweep.json   # Validation sweep: p₄ (Fig. 3b)
│   ├── plasma_purge_time_sweep.json     # Validation sweep: p₁₂ (Fig. 3c)
│   ├── process_pressure_sweep.json      # Validation sweep: p₂ (Fig. 3d)
│   ├── Ar_process_flow_rate_sweep.json  # Validation sweep: p₃ (Fig. 3e)
│   └── ALD_purge_time_sweep.json        # Validation sweep: p₆ (Fig. 3f)
├── Repeatability/
│   └── repeatability_runs.json          # 96 depositions with identical parameters (GP noise level)
├── ellipsometry_data/               # Raw FilmSense ellipsometry export of every run, named <run_id>.txt
├── thickness_refellips/             # TiO₂ thickness vs. time from the refellips fit, named <run_id>.csv
├── refellips-fit/                   # Code and inputs of the refellips fit that gives dep_rate_refellips
├── RMSE_heldout_sets_4d.json        # Pooled held-out test sets for 4D RMSE comparison
├── RMSE_heldout_sets_12d.json       # Pooled held-out test sets for 12D RMSE comparison
└── pyproject.toml                   # Python dependencies
```

## Experimental campaigns

Four PE-ALD TiO₂ campaigns are included, corresponding to the two experimental designs (active learning and random sampling) applied to two parameter spaces:

| Folder | Dimensionality | Experiments | Role in paper |
|---|---|---|---|
| `AL_4D` | 4D subspace | 100 (5 random init + 95 GP) | Fig. 2 — active learning campaign |
| `Random_4D` | 4D subspace | 100 (5 shared init + 95 random) | Fig. 2 — random sampling baseline |
| `AL_12D` | 12D full space | 200 (15 random init + 185 GP) | Fig. 3 — active learning campaign |
| `Random_12D` | 12D full space | 200 (15 shared init + 185 random) | Fig. 3 — random sampling baseline |

The 4D and 12D active learning / random sampling pairs share the same initialization experiments to ensure a fair comparison.

## Installation

This project uses [uv](https://github.com/astral-sh/uv) for dependency management. Python 3.11 is required.

```bash
# Install uv if needed
pip install uv

# Install all dependencies
uv sync
```

Alternatively, install the dependencies listed in `pyproject.toml` with pip. Core dependencies: `gpcam`, `scikit-learn`, `scipy`, `numpy`, `pandas`, `matplotlib`, `plotly`, `shap`, `pyyaml`.

## Usage

Open `analyze_full_campaign.ipynb` in Jupyter and run the cells sequentially. The notebook:

1. Loads the campaign overview YAML from the relevant `campaigns/` subfolder
2. Fits `GPModelConstMean` to the accumulated experimental data, sequentially over all run indices
3. Computes RMSE on 100 randomly drawn held-out test sets (50 experiments each), drawn from the pooled data of both the active learning and random sampling campaigns so that the same test sets are used for both
4. Computes per-step information gain (KL divergence between consecutive GP posteriors)
5. Generates GP posterior predictions, uncertainty maps, and SHAP feature importance analysis
6. Writes processed results to the campaign's subfolder under `campaigns/`

To switch between campaigns (e.g., 4D vs. 12D), set the index in `campaign_folder = campaign_folders[...]` at the top of the notebook.

## Data format

### Campaign overview YAML (`campaigns/<name>/<name>_campaign_overview.yaml`)

Each campaign folder contains a YAML file with the full campaign metadata and one entry per experiment. The same fields appear as columns in the `*_runs.csv` and `combined_runs_df.csv` tables. The column names carry no units; the units of every field are given in the table below (times in ms, pressures in mTorr, flows in sccm, RF power in W, thicknesses in nm, growth rate in nm/cycle). The growth rate (film thickness gained per ALD cycle) is stored in the `dep_rate_*` columns, which keep the field names used internally by ALDBot. Key fields per run:

| Field | Description | Range in the 12D campaigns |
|---|---|---|
| `run_id` | Unique experiment identifier | |
| `precursor_dose_time` | TDMAT dose duration (ms) | 100–5000 |
| `ALD_purge_time` | Post-precursor purge time (ms) | 5–5000 |
| `plasma_prep_time` | O₂ plasma preparation time (ms) | 10–5000 |
| `plasma_duration` | Plasma exposure time (ms) | 100–5000 |
| `plasma_purge_time` | Post-plasma purge time (ms) | 10–10000 |
| `ALD_prep_time` | Precursor preparation time (ms) | 100–4000 |
| `process_pressure` | Chamber pressure during precursor half-cycle (mTorr) | 5–300 |
| `plasma_pressure` | Chamber pressure during plasma half-cycle (mTorr) | 25–300 |
| `RF_power_setpoint` | RF source power (W) | 25–300 |
| `H2_plasma_flow_rate` | Gas flow through plasma source (sccm) - In this study, O₂ was used instead of H₂ | 25–100 |
| `Ar_process_flow_rate` | Ar flow through plasma source (sccm) | 25–90 |
| `ALD_purge_flow_rate` | Ar flow through precursor line (sccm) | 1–20 |
| `precursor_purge_time` | Precursor line purge duration (ms); not varied independently, always equal to `ALD_purge_time` | |
| `dep_rate_mean` | Growth rate computed by ALDBot during the campaign from the FilmSense thickness — mean over cycles 10–25 (nm/cycle) | |
| `dep_rate_deviation` | Standard deviation of the ALDBot growth rate (nm/cycle) | |
| `dep_rate_fit` | ALDBot growth rate from a linear thickness fit (nm/cycle) | |
| `dep_rate_refellips` | Growth rate from the refellips fit of the ellipsometry data (nm/cycle); used in the analysis (see below) | |
| `refellips_n633`, `refellips_cauchy_B`, `refellips_cauchy_C` | TiO₂ Cauchy dispersion used in the refellips fit: refractive index at 633 nm and Cauchy B (µm²), C (µm⁴) | |
| `refellips_aoi_offset_deg` | Angle-of-incidence offset used in the refellips fit (deg, relative to 71.022°) | |
| `Initial_thickness` | Cumulative film thickness at experiment start (nm) | |
| `Number_of_ALD_cycles` | ALD cycles per experiment (fixed at 25) | |
| `campaign_id` | ID of the ALDBot run batch this experiment belongs to | |
| `run_start_time_utc` | Start time of the experiment (UTC), decoded from `run_id` | |

The 4D campaigns vary `plasma_prep_time` (10–4000 ms), `precursor_dose_time` (100–6000 ms), `plasma_purge_time` (10–6000 ms) and `ALD_purge_time` (10–6000 ms); all other parameters are fixed at the values in the `params` section of the YAML file.

The `dep_rate_*` columns are the values ALDBot computed during the campaigns from the thickness reported by the FilmSense software, discarding the first 9 of 25 cycles to remove inter-experiment effects. The analysis uses `dep_rate_refellips`, the slope of the refellips thickness vs. cycle number over cycles 11–25 (see below). Experiments that were aborted before completion (13 in `AL_12D` and 4 in `Random_12D`, two of them shared initialization runs) are recorded with a growth rate of 0, as in ALDBot.

### Validation sweeps (`Sweeps/`)

The JSON files in `Sweeps/` contain the independent parameter sweep experiments used to validate the GP model predictions (Fig. 3b–f). Each file corresponds to a single-parameter sweep where all other parameters are held fixed:

| File | Parameter swept | Figure |
|---|---|---|
| `precursor_dose_time_sweep.json` | p₄ — precursor dose time | Fig. 3b |
| `plasma_purge_time_sweep.json` | p₁₂ — plasma purge time | Fig. 3c |
| `process_pressure_sweep.json` | p₂ — process pressure | Fig. 3d |
| `Ar_process_flow_rate_sweep.json` | p₃ — Ar process flow rate | Fig. 3e |
| `ALD_purge_time_sweep.json` | p₆ — precursor purge time | Fig. 3f |

These sweep experiments were conducted independently and were not included in the GP model's training data.

### Repeatability (`Repeatability/`)

`repeatability_runs.json` contains 96 consecutive depositions with identical process parameters on one wafer, in the same format as the sweep files. The standard deviation of their growth rate (`dep_rate_refellips`) is the run-to-run repeatability used as the GP noise level. These experiments were not included in the GP model's training data.

### Growth rate from the refellips fit (`dep_rate_refellips`, `refellips-fit/`)

The growth rate used throughout the analysis is obtained by fitting the raw ellipsometry data in `ellipsometry_data/` with [refellips](https://github.com/refnx/refellips), using one consistent optical model for all runs: air | TiO₂ (Cauchy) | SiO₂ (2.8 nm) | Si, with the seven visible/near-infrared channels (the UV channel is not used), the instrument angle of incidence of 71.022° (plus a per-wafer offset of at most ±0.3° where it improves the fit), and the LED bandwidths from the FilmSense file header. The TiO₂ optical constants are shared by all runs grown on the same wafer stack; the thickness is fitted at every data point. The growth rate is the slope of thickness vs. cycle number from cycle 11 to cycle 25 (the same definition as `dep_rate_fit` in ALDBot).

The result is stored as `dep_rate_refellips`, together with the optical constants used for each experiment (`refellips_n633`, `refellips_cauchy_B`, `refellips_cauchy_C`, `refellips_aoi_offset_deg`), in the campaign overview YAML files, the run tables (`*_runs.csv`, `combined_runs_df.csv`) and the sweep and repeatability JSON files. Experiments grown on the same wafer share the same optical constants. The fitted TiO₂ thickness of every experiment is stored in `thickness_refellips/<run_id>.csv` (`time_s`: time on the axis of the ellipsometry file (s); `thickness_nm`: fitted TiO₂ thickness (nm); `rmse_ncs`: RMS residual of the fitted N, C, S). The thickness reported by the FilmSense software is the `Thick(nm).2` column of the raw files.

| File | Content |
|---|---|
| `refellips-fit/cycle_end_times.csv` | End time of every ALD cycle on the time axis of the ellipsometry file (from the ALDBot run logs) |
| `refellips-fit/optics.py` | Optical model |
| `refellips-fit/runs.py` | Reads the experiments and their `refellips_*` columns from the data files |
| `refellips-fit/fit_stack_constants.py` | Step 1: identifies the wafer stacks and fits the optical constants of each stack |
| `refellips-fit/fit_thickness.py` | Step 2: thickness at every data point of an experiment, using its `refellips_*` constants (writes `thickness_refellips/`) |
| `refellips-fit/compute_gpc.py` | Step 3: growth rate from the thickness at the end of each cycle (compared with `dep_rate_refellips`) |

The fit requires `refellips` (0.0.6) and `refnx` (0.1.68) in addition to the analysis dependencies (`uv sync --extra refellips` or `pip install refellips==0.0.6 refnx==0.1.68`).

The GP models use a fixed noise level of 0.011 nm/cycle, the standard deviation of the growth rate of the 96 identical depositions in `Repeatability/`.

## GP model

The model class **`GPModelConstMean`** (`models/gpmodel_constant_PriorMean.py`) inherits from `GPModelBase` (`models/gpmodel_base.py`) and uses a constant prior mean $\mu(\mathbf{x}) = c_1$ with $c_1$ estimated from data. This is the model used throughout the paper.

The model uses an ARD Matérn-3/2 kernel with independent length scales per parameter dimension, fit by maximizing the log marginal likelihood via `gpCAM`.

## Citation

If you use this code or data, please cite:

The repository itself is archived on Zenodo: v1.0.1 is [10.5281/zenodo.25303978](https://doi.org/10.5281/zenodo.25303978); [10.5281/zenodo.25297261](https://doi.org/10.5281/zenodo.25297261) always resolves to the latest version.

```
@article{alghalayini2026aldbot,
  title   = {An automated materials acceleration platform for active-learning-driven atomic layer deposition},
  author  = {Alghalayini, Maher B. and Kodalle, Tim and Gashi, Arian and Razumtcev, Aleksandr and Surendran, Mythili and Aloni, Shaul and Schwartzberg, Adam M. and Barnard, Edward S.},
  journal = {Digital Discovery},
  year    = {2026},
  doi     = {TBD}
}
```
