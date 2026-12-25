# `SAMPLE-CRN`
**S**emi-**A**utomated **M**odel selection and **P**erformance prediction for **L**eaky **E**xperimental **C**hemical **R**eaction **N**etworks

*A modular Python workflow for fitting experimental time courses to candidate SBML models, validating the selected model with leave-one-out (LOO) analysis, and predicting circuit performance metrics.*

<p align="center">
  <img src="GraphicalAbstract.png" alt="SAMPLE-CRN graphical abstract" width="800">
</p>

---

## Contents

1. [High-Level Architecture](#1-high-level-architecture)
2. [Quick Start](#2-quick-start)
3. [Project Map & Config Auto-Discovery](#3-project-map--config-auto-discovery)
4. [Module 1: Model Selection & LOO Validation](#4-module-1-model-selection--loo-validation)
5. [Module 2: Performance Prediction](#5-module-2-performance-prediction)
6. [SBML Engine, Output Naming & Troubleshooting](#6-sbml-engine-output-naming--troubleshooting)

---

## 1. High-Level Architecture

`SAMPLE-CRN` separates **experimental fitting & model selection** (Module 1) from **forward performance prediction** (Module 2), connected by a single handoff record (`results/selected_model.json`) and a shared SBML-to-ODE simulation adapter (`sbmltoodepy_solveivp_adapter.py`).

```text
  Experimental Excel (.xls/.xlsx)  +  Candidate SBML models (models/*.xml)  +  Fitting JSON
                                               |
                                               v
                      +-------------------------------------------------+
                      |  Module 1: Module1_SelectionAndValidation.py    |
                      |  Fits candidates in parallel (log10 Sobol TRF), |
                      |  computes nRMSE, and ranks candidate models     |
                      +-------------------------------------------------+
                                               |
                                 results/selected_model.json
                                 results/<model>_fit.npz
                                 results/selected_model.xml
                                     /                   \
                                    v                     v
      +-----------------------------------+   +----------------------------------------+
      |  Optional LOO Validation          |   |  Module 2: Module2_Prediction.py       |
      |  workflow_steps.py                |   |  Reads self-contained Prediction JSON  |
      |  Refits selected model N times,   |   |    -> metrics/*.py (requests & math)   |
      |  withholding 1 condition per fold |   |    -> properties/*.py (ODE sweeps)     |
      |  -> Module1_LOOCumulativePlots.py |   |  Plots & saves figures/ + results/     |
      +-----------------------------------+   +----------------------------------------+
```

**Design principles:**
- **SBML XML files are the single source of truth** for biochemical reactions and equations (`models/*.xml`). Python ODEs are generated and cached automatically in `generated_models/`.
- **Each problem is configured by one self-contained JSON** in `configs/`.
- **`RUNME.py` is an optional launcher with zero scientific math.** You can run the full pipeline interactively through `RUNME.py`, or run Module 1 and Module 2 independently from the terminal.

---

## 2. Quick Start

### Environment setup (once)

```powershell
conda env create -f environment.yml
conda activate SBMLtoODEpyWorkflow
```

### Launch the interactive workflow

From the project folder:

```powershell
python .\RUNME.py
```

`RUNME.py` walks through four prompts:
1. **Fitting settings**: Lists all compatible fitting JSONs found in `configs/` (pick by number, filename, or custom path).
2. **Mode (`fit` or `load`)**:
   - `fit`: Fits and compares every candidate SBML model matching the fitting JSON.
   - `load`: Reuses a previous `selected_model.json` (or results folder) without refitting candidates.
3. **Leave-one-out validation (`yes`/`no`)**: Always performs fresh fits on the **selected model only**, omitting one condition per fold.
4. **Performance prediction (`yes`/`no`)**: Lists available metrics in `metrics/` and matching prediction JSONs in `configs/`, then runs Module 2 using the full-dataset fit (never a LOO fold).

All detailed output from Module 1, LOO folds, and Module 2 streams **live to your terminal** and is simultaneously saved to `.log` files in `results/`.

### Useful launcher flags

```powershell
# Skip the fitting-config prompt by passing it directly
python .\RUNME.py --fit-config configs/Problem2_FitFuelPerturbationData.json

# Dry-run check: verify Excel path, SBML models, and conditions without running any ODEs
python .\RUNME.py --fit-config configs/Problem2_FitFuelPerturbationData.json --check
```

---

## 3. Project Map & Config Auto-Discovery

### Repository structure

| File / Folder | Role |
|---|---|
| [`RUNME.py`](RUNME.py) | Interactive CLI launcher for Module 1, optional LOO, and Module 2 (orchestration only—no numerical math). |
| [`workflow_steps.py`](workflow_steps.py) | Subprocess runner (live terminal + log streaming), previous-fit loader, and automated LOO loop. |
| [`sbmltoodepy_solveivp_adapter.py`](sbmltoodepy_solveivp_adapter.py) | Converts SBML `.xml` files via `SBMLtoODEpy` into cached Python ODEs and integrates them with `scipy.integrate.solve_ivp`. |
| [`Module1_SelectionAndValidation.py`](Module1_SelectionAndValidation.py) | Module 1 entry point: fits candidate models, evaluates held-out predictions, ranks models, and writes `selected_model.json`. |
| [`Module1_helpers.py`](Module1_helpers.py) | Shared Module 1 math core: Excel loading, plateau auto-cutoff, residuals/nRMSE, 1D cost scans, and parallel Sobol optimization. |
| [`Module1_LOOCumulativePlots.py`](Module1_LOOCumulativePlots.py) | Builds cumulative $n \times n$ LOO grids and overlaid 1D cost-landscape plots across all LOO folds. |
| [`Module2_Prediction.py`](Module2_Prediction.py) | Module 2 entry point: loads the selected model & fitted parameters, executes property sweeps, applies the metric formula, and saves plots/arrays. |
| [`Module2_configuration.py`](Module2_configuration.py) | Reads and validates observable, control, initial species, fixed parameter, and optional input-control settings from the prediction JSON. |
| `properties/` | General simulation engine: [`model_properties.py`](properties/model_properties.py) (sweep coordinator), [`time_course_simulation.py`](properties/time_course_simulation.py) (concentrations & rates), [`steady_state_simulation.py`](properties/steady_state_simulation.py) (steady states & output plateaus), [`PropertyTemplate.py`](properties/PropertyTemplate.py). |
| `metrics/` | Pluggable metric formulas: [`amplification.py`](metrics/amplification.py), [`sensitivity.py`](metrics/sensitivity.py), [`MetricTemplate.py`](metrics/MetricTemplate.py). |
| `configs/` | Self-contained JSON configs for each problem (older/experimental configs live in `configs/archive/`). |
| `models/` | Candidate SBML `.xml` models (and readable `.txt` summaries). |
| `data/` | Experimental time-course Excel workbooks (`.xls` / `.xlsx`). |
| `generated_models/` | Auto-generated Python ODE files cached by SBML SHA-256 hash. |
| `results/` & `figures/` | Numerical outputs (`.npz`, `.csv`, `.json`, `.log`) and saved plots (`.png`). |

### Included problem configurations

| Config file | Stage | Purpose |
|---|---|---|
| [`configs/Problem1_FitFuelAbsentData.json`](configs/Problem1_FitFuelAbsentData.json) | Module 1 | Fits `model0_transcriptional.xml` to fuel-absent experimental data (`data/ctrsd_FuelAbsent.xls`). |
| [`configs/Problem2_FitFuelPerturbationData.json`](configs/Problem2_FitFuelPerturbationData.json) | Module 1 | Fits and compares `model0`–`model3` on fuel-perturbation data (`data/ctrsd_FuelPerturbation.xls`). |
| [`configs/Problem3_AmplificationPredictionSettings.json`](configs/Problem3_AmplificationPredictionSettings.json) | Module 2 | Predicts normalized amplification $A(t, f)$ across fuel and `basal_frac` sweeps using `metrics/amplification.py`. |
| [`configs/Problem4_SensitivityPredictionSettings.json`](configs/Problem4_SensitivityPredictionSettings.json) | Module 2 | Predicts normalized output-plateau sensitivity $S(\theta)$ across `basal_frac` using `metrics/sensitivity.py`. |

### How `RUNME.py` auto-discovers compatible JSON files

`RUNME.py` does **not** rely on hardcoded filenames. When scanning top-level files in `configs/*.json` (ignoring subfolders like `configs/archive/`), it classifies each file by its keys:

| Menu in `RUNME.py` | Required keys inside the JSON to be listed |
|---|---|
| **Fitting settings (Module 1)** | Must contain all four keys: `excel_file`, `models_dir`, `all_conditions`, and `conditions`. |
| **Prediction settings (Module 2)** | Must contain `metric.definition_file` whose resolved path matches the `.py` file you picked from `metrics/`. |

### Where to make a change

| What you want to change | Where to edit |
|---|---|
| Biochemical reactions or ODE equations | `models/*.xml` (then refit with Module 1) |
| Experimental data, conditions, bounds, cutoff, or Sobol count | Fitting JSON in `configs/` (e.g. `Problem2_FitFuelPerturbationData.json`) |
| Observable, initial species, control grid, sweeps, or solver tolerances | Prediction JSON in `configs/` (e.g. `Problem3_AmplificationPredictionSettings.json`) |
| Metric-specific options (ON/OFF values, `rate_floor`, `response_property`) | `metric.settings` inside the Prediction JSON |
| Which simulations a metric requests / its mathematical formula | `build_requests(...)` and `calculate_metric(...)` in `metrics/<name>.py` |
| A new calculated model property | New `.py` file in `properties/`, registered under `property_definitions` in the Prediction JSON |

---

## 4. Module 1: Model Selection & LOO Validation

### High-level workflow

Module 1 loads the experimental Excel curves, trims each curve to its transient fitting window, discovers every candidate `.xml` matching `model_pattern`, fits each candidate in $\log_{10}$ parameter space from parallel Sobol starting points using SciPy `least_squares`, evaluates any held-out conditions, ranks candidates by `selection_metric`, and saves the winning model and fitted parameters for Module 2.

#### Running Module 1 standalone

```powershell
# Interactive prompt to choose from fitting JSONs in configs/
python .\Module1_SelectionAndValidation.py

# Explicit config, mode, optional model subset, and worker count
python .\Module1_SelectionAndValidation.py --config configs/Problem2_FitFuelPerturbationData.json --mode fit --workers auto
python .\Module1_SelectionAndValidation.py --config configs/Problem2_FitFuelPerturbationData.json --mode load --model models/model1_activegate_fuel.xml
```

### Low-level configuration details

#### 1. Experimental Excel layout
Both `.xls` (`xlrd`) and `.xlsx` (`openpyxl`) are auto-detected from the file extension. The sheet layout is controlled by `condition_header_row`, `data_start_row`, and `time_column_index`:

| Row | Column A (`time_column_index: 0`) | Column B | Column C | ... |
|---|---|---|---|---|
| Header (`condition_header_row: 0`) | Blank / Time | Condition 1 name | Condition 2 name | ... |
| Data rows (`data_start_row`) | Time values (min) | Signal 1 | Signal 2 | ... |

- Each condition's `data_column` in the fitting JSON must match its column header in the workbook.
- Measurements are multiplied by `data_signal_multiplier` (e.g. `500.0` to convert reacted fraction to nM; use `1.0` if already in model units).
- `model_time_units_per_minute` converts experimental minutes to SBML model time units (`60.0` for models in seconds).

#### 2. Conditions, species aliases, and per-model parameters
- `all_conditions` lists every curve in the experiment. If `fit_conditions` is omitted, every condition in `all_conditions` is fitted; any condition in `all_conditions` but omitted from `fit_conditions` is held out and predicted without fitting.
- Each entry in `conditions` maps a condition name to its `data_column` and `initial_values` (only species initialized away from SBML defaults need to be listed).
- If candidate models use different SBML IDs for the same role, map shared names to model-specific IDs using optional `model_species_aliases` and `model_observable_ids`.
- Fitted parameters and positive bounds (`0 < lower < upper`, since optimization runs in $\log_{10}$ space) can be shared (`fit_params`, `custom_param_bounds`) or specified per model (`model_fit_params`, `model_param_bounds`), with optional `model_fixed_parameters`.

#### 3. Transient-to-plateau auto-cutoff
When `use_transient_cutoff` is `true`, [`estimate_cutoff_index`](Module1_helpers.py) separates the transient rise from late-time plateaus for each curve:
1. **Minimum plateau check (`cutoff_min_plateau_frac`, `max_reporter_nm`)**: Compares the mean of the final 10% of the trace against `cutoff_min_plateau_frac * max_reporter_nm`. If below threshold, plateau detection is skipped and `cutoff_fallback_time_min` (optional scalar or per-condition dict with `"default"`) is applied if set; otherwise the full trace is kept.
2. **Tail drift check (`cutoff_drift_tol`)**: If the final 10% is still drifting beyond `cutoff_drift_tol`, the full trace is kept.
3. **Sustained crossing (`cutoff_frac`, `cutoff_hold_points`)**: Cuts at the first point that reaches and stays at or above `cutoff_frac * final_level` for `cutoff_hold_points` consecutive points.
4. Manual row indices can override auto-detection via `row_end_map`.

#### 4. Optimization, parallel workers, and diagnostics
- Residuals are normalized per condition as $(x_{\text{model}} - x_{\text{exp}}) / (\max(x_{\text{exp}}) \sqrt{N_{\text{points}}})$ so every curve contributes equal weight regardless of amplitude or length.
- `n_starts` is rounded up to the nearest power of two ($2^m$) for balanced scrambled Sobol sampling (`random_seed`, `max_nfev`, `optimizer_method`).
- Sobol starts run in parallel across CPU cores (`--workers auto` or `n_workers` in JSON; `1` = sequential) with BLAS threads pinned to 1 per worker. Results are sorted back by start index before selecting the best fit so outcomes are deterministic. Live progress prints as `[completed/total] Start #k | cost = ... | success = ... | elapsed = ...s`.
- **Diagnostics**:
  - `<model>_sobolsamples.png`: Starting guesses, best fit, and bounds (saved in fit mode).
  - `<model>_cost_landscapes.png`: 1D $\Delta\text{SSE}$ slices around the best fit when `"save_cost_landscapes": true` (log10 scan by default; list fractional parameters like `basal_frac` or `misfold_frac` under `cost_linear_scan_ranges` for linear `[0, 1]` scans).
  - Boundary proximity checks (within 5% of bound range on log10 or linear scale via `linear_boundary_params` / `cost_linear_scan_ranges`) are recorded in `<model>_summary.txt` and CSV tables.

#### 5. Automated LOO validation
Choosing **yes** to LOO in `RUNME.py` calls [`workflow_steps.run_leave_one_out`](workflow_steps.py):
- Refits **only the winning/loaded model** once per condition in `all_conditions`, withholding one condition at a time (`loo_01_`, `loo_02_`, ...). Model identity stays fixed (LOO evaluates parameter generalization of the selected model, not cross-validated model selection).
- Saves per-fold fits/RMSEs plus `<model>_loo_summary.csv` / `.json`.
- Automatically runs [`Module1_LOOCumulativePlots.py`](Module1_LOOCumulativePlots.py) to generate:
  - `figures/<prefix><model>_loo_grid.png` ($n \times n$ grid of fits off-diagonal and held-out predictions on the diagonal; `save_loo_grid_plot`).
  - `figures/<prefix><model>_loo_cost_overlay.png` (overlaid 1D cost profiles across all folds; `save_loo_cost_overlay`).
- You can regenerate or restyle LOO cumulative plots standalone without refitting:
  ```powershell
  python .\Module1_LOOCumulativePlots.py --loo-summary results/<model>_loo_summary.json
  ```

#### Key Module 1 outputs
- `results/model_comparison.csv`: Model scores and ranks (`global_normalized_rmse` or `held_out_normalized_rmse`).
- `results/selected_model.json` & `results/selected_model.xml`: Winning model record and archived SBML copy read by Module 2.
- `results/<model>_fit.npz`: Machine-readable `best_x` (in $\log_{10}$ space), `fit_params`, and optimizer status.
- `results/<model>_parameters.csv`, `<model>_summary.txt`, `<model>_held_out_rmse.csv`: Human-readable tables and reports.
- `figures/fitting_windows.png`, `<model>_fit.png`, `<model>_held_out_prediction.png`, `<model>_sobolsamples.png`, `<model>_cost_landscapes.png`.

---

## 5. Module 2: Performance Prediction

### High-level workflow

Module 2 decouples **run settings**, **ODE property simulation**, and **performance metric math** into three clean pieces:
1. **Self-contained Prediction JSON + [`Module2_configuration.py`](Module2_configuration.py)**: Defines the observable, initial species, control grid, optional secondary sweep, solver tolerances, and which metric plugin to load.
2. **Property engine (`properties/`)**: Executes named simulation requests across the control grid—calling [`time_course_simulation.py`](properties/time_course_simulation.py) for `concentrations`/`rates`, or [`steady_state_simulation.py`](properties/steady_state_simulation.py) for `steady_state`/`output_plateau`.
3. **Metric plugin (`metrics/*.py`)**: Exposes two plain functions—`build_requests(experiment, settings)` to declare which simulations it needs, and `calculate_metric(properties, experiment, settings)` to combine the returned arrays into the final metric.

#### Running Module 2 standalone

```powershell
python .\Module2_Prediction.py --config configs/Problem3_AmplificationPredictionSettings.json
python .\Module2_Prediction.py --config configs/Problem4_SensitivityPredictionSettings.json
```

*(When running standalone, make sure `selected_model_file` in the prediction JSON points to your Module 1 `selected_model.json`, e.g. `results/Fig4H_after6C/selected_model.json`. When launched via `RUNME.py`, this path and the output folders are linked automatically.)*

### Low-level configuration details

#### 1. Self-contained prediction JSON fields & override precedence
Each prediction JSON specifies its model interface directly:
- `observable_id` and `observable_units`: Measured SBML species ID and display unit label (no unit conversion is applied).
- `initial_species`: Baseline initial species concentrations (e.g. `{"RSD_temp": 25, "DRL": 500, "F_temp": 0}`). Unlisted species keep their SBML initial values.
- `fixed_parameters`: Optional explicit parameter overrides (empty `{}` uses Module 1's fitted values).
- `analysis_control`: Main grid variable—either `{"type": "species_initial_concentration", "id": "..."}` or `{"type": "parameter", "id": "..."}`.
- `input_control` *(optional)*: Used by ON/OFF metrics such as amplification to map `on_value`/`off_value` onto a species or parameter (omit or set `null` when not needed, e.g. sensitivity).
- `control_values`: Explicit list or `{"start", "stop", "points", "spacing": "linear"|"log"}`, optional `values_to_plot` subset, and optional `"include_fitted_value": true` (for parameter controls; the fitted value must lie inside `[start, stop]`).
- `sweep_parameter` / `sweep_values` *(optional)*: Repeats the full analysis across side-by-side figure panels (`null` disables).
- `time_end_min` & `time_points` (or explicit `time_values_min`), `model_time_units_per_minute`, `rtol`, `atol`: Time grid and solver accuracy (limit-only runs do not require a time grid).

**Override precedence inside every simulation** (each condition starts fresh from $t = 0$):
- **Initial species**: SBML XML → `initial_species` → metric request `initial_values` → `analysis_control` value.
- **Parameters**: SBML XML → Module 1 `best_x` ($10^{\text{best\_x}}$) → `sweep_parameter` → `fixed_parameters` / request `parameters` / `analysis_control`.

#### 2. Built-in properties (`properties/`)

| Property | Shape of `values` | Meaning |
|---|---|---|
| `concentrations` | `(N, T)` | Observable concentration at each requested time. |
| `rates` | `(N, T)` | Instantaneous observable ODE derivative (concentration per model time unit). |
| `steady_state` | `(N,)` | Verified limiting output after **every** dynamic species settles. |
| `output_plateau` | `(N,)` | Verified limiting output after the **observable** passes local + extended-horizon plateau checks (other species may still change). |

#### 3. Built-in metrics (`metrics/`)

**Amplification ([`metrics/amplification.py`](metrics/amplification.py), Problem 3):**
- Requests four `rates` sweeps: `on_rates`, `off_rates`, `reference_on`, and `reference_off` (using `input_control`, `metric.settings.input_values`, and `metric.settings.reference_value`).
- Computes normalized amplification:
  $$A(t, a) = \frac{v_{\text{ON}}(t, a)\, v_{\text{OFF}}(t, a_{\text{ref}})}{v_{\text{OFF}}(t, a)\, v_{\text{ON}}(t, a_{\text{ref}})}$$
- Masks any time point where any of the four $|v| < \text{rate\_floor}$ as `NaN`.

**Sensitivity ([`metrics/sensitivity.py`](metrics/sensitivity.py), Problem 4):**
- Requests one limiting property (`steady_state` or `output_plateau`, selected via `metric.settings.response_property`) over a positive, strictly increasing parameter grid ($\ge 3$ points).
- Computes normalized sensitivity via 2nd-order `np.gradient`:
  $$S(\theta) = \frac{d x_{\text{lim}}}{d\theta} \cdot \frac{\theta}{x_{\text{lim}}}$$
- Unconverged points or values below `concentration_floor` become `NaN` and invalidate any 3-point derivative stencil touching them. Controlled by `limit_settings` (`max_time_min`, `check_interval_min`, `consecutive_checks`, `samples_per_check`, `plateau_extension_factor`, `rate_tolerance`, `change_atol`, `change_rtol`).
- *Note on `ROL` vs. `basal_frac`*: In systems with ongoing transcription (`RSD_temp > 0`), total gate species grow monotonically so a full-system `steady_state` does not exist, while `ROL` still forms an `output_plateau` near total reporter (`500 nM`) with $S \approx 0$.

#### 4. Adding a custom metric or property
- **New metric**: Copy [`metrics/MetricTemplate.py`](metrics/MetricTemplate.py), implement `build_requests(experiment, settings)` and `calculate_metric(properties, experiment, settings)` returning `{"kind": "time_series"|"per_control", "values": ..., "label": ..., "units": ...}`, and point a prediction JSON's `metric.definition_file` to it.
- **New property**: Copy [`properties/PropertyTemplate.py`](properties/PropertyTemplate.py), implement `calculate_property(simulator, experiment, parameters, settings)`, and register it under `property_definitions` in the prediction JSON.

#### 5. Saved Module 2 outputs
Saved as `<prefix><model>_<metric>.*` (where `<metric>` is the metric filename stem, e.g. `amplification` or `sensitivity`):

| File | Contents |
|---|---|
| `figures/<name>.png` | 400 DPI performance plot (1 × $N$ sweep panels). |
| `results/<name>.npz` | `metric_values` (`(panels, controls, times)` or `(panels, controls)`), grids, labels, and every raw property under `property_<alias>_<field>`. |
| `results/<name>.settings.json` | Exact run configuration used. |
| `results/<name>.model_interface.json` | Resolved interface and exact named property requests. |
| `results/<name>.csv` *(limit runs)* | Per-point convergence diagnostics (`xss`/`x_plateau`, `converged`, `status`, rates, stopping times). |

---

## 6. SBML Engine, Output Naming & Troubleshooting

### SBML-to-ODE adapter ([`sbmltoodepy_solveivp_adapter.py`](sbmltoodepy_solveivp_adapter.py))
- Translates each `.xml` once into `generated_models/<model>_generated.py` and embeds the SBML file's SHA-256 hash on line 1. Editing an `.xml` automatically triggers regeneration (and repairs `SBMLtoODEpy`'s extra leading-comma stoichiometric matrix bug).
- Supports standard SBML reaction-network models with reaction-controlled species, global/local parameters, compartments (converting concentration ↔ amount via `compartment.size`), and function definitions. Models with rate rules, algebraic rules, or events require separate validation.

### Keeping runs separate (`output_prefix` & load mode)
- **Repeating a run overwrites matching filenames.** Set `"output_prefix": "experiment_A_"` in the fitting JSON to keep runs separate across Module 1, LOO, and Module 2.
- In `RUNME.py` **load mode**, `results/loaded_model.json` stores pointers to the existing SBML and `.npz` fit without copying them—keep those source files intact.

### Quick troubleshooting
- **Fitted value outside range (`ValueError` in Module 2)**: When `include_fitted_value: true` is set on a parameter control (e.g. Problem 4's `basal_frac` grid), ensure `[start, stop]` covers Module 1's fitted parameter value—or set `include_fitted_value: false`.
- **Gaps / `NaN` in amplification plots**: One of the four rates (`v_ON`, `v_OFF`, or references) fell below `metric.settings.rate_floor` (in concentration per model time unit).
- **Model changed in `models/*.xml`**: Always refit in `--mode fit`; use `--mode load` only for results from the exact same data, conditions, and model equations.
- **Parameter stuck at a bound**: Inspect `<model>_cost_landscapes.png` and `<model>_summary.txt`—the parameter may be weakly identifiable or need physically updated bounds.
