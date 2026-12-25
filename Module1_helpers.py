#---------------------------
# SHARED HELPERS FOR CODE 1 FITTING AND CUMULATIVE LOO PLOTTING
#---------------------------
#
# PYTHON FILES USING THIS MODULE
#---------------------------
# Module1_SelectionAndValidation.py : main fitting & model comparison
# Module1_LOOCumulativePlots.py     : cumulative LOO grid & cost overlay
#
# PYTHON FILES USED
#---------------------------
# sbmltoodepy_solveivp_adapter.py : model generation and ODE integration
#
# PURPOSE
#---------------------------
# Centralize shared helper routines used by both Code 1 fitting and cumulative
# leave-one-out (LOO) plotting so both scripts apply the exact same rules for:
#
#   1. Excel workbook auto-detection (.xls via xlrd, .xlsx via openpyxl) and loading.
#   2. Automatic transient/plateau cutoff detection with minimum plateau threshold
#      and manual fallback cutoff time (in minutes).
#   3. Model-specific fitted-parameter, bound, species-alias, observable, and
#      fixed-parameter resolution.
#   4. SBML inspection, pre-fit validation, and SBMLtoODEpy/solve_ivp simulation.
#   5. Residual, RMSE, normalized RMSE, and 1D cost landscape scan calculations.
#   6. Safe sequential or parallel Sobol multi-start least_squares optimization.
#
#---------------------------


#-------------------------------------------------------------------------------
# 1) PACKAGES                                                                 #|
                                                                              #|
from __future__ import annotations                                            #|
                                                                              #|
from concurrent.futures import ProcessPoolExecutor, as_completed              #|
import contextlib                                                             #|
import importlib.util                                                         #|
import multiprocessing                                                        #|
import os                                                                     #|
import time                                                                   #|
import xml.etree.ElementTree as ET                                            #|
from pathlib import Path                                                      #|
                                                                              #|
import numpy as np                                                            #|
import pandas as pd                                                           #|
from scipy.optimize import least_squares                                      #|
#-------------------------------------------------------------------------------


#-------------------------------------------------------------------------------------------------------
# 2) EXCEL LOADING (.xls AND .xlsx AUTO-DETECTION)                                                    #|
                                                                                                      #|
def detect_excel_engine(excel_file):                                                                  #|
    # Purpose of function:                                                                            #|
    # Select the pandas Excel engine from the file extension                                          #|
    # (.xls -> xlrd, .xlsx/.xlsm/.xltx/.xltm -> openpyxl).                                            #|
    suffix = Path(excel_file).suffix.lower()                                                          #|
    if suffix == ".xls":                                                                              #|
        if importlib.util.find_spec("xlrd") is None:                                                  #|
            raise ImportError(                                                                        #|
                "Reading .xls files requires the 'xlrd' package. "                                    #|
                "Install it in your environment (e.g., 'pip install xlrd' or 'conda install xlrd') "  #|
                "or convert the workbook to .xlsx."                                                   #|
            )                                                                                         #|
        return "xlrd"                                                                                 #|
    if suffix in (".xlsx", ".xlsm", ".xltx", ".xltm"):                                                #|
        return "openpyxl"                                                                             #|
    return None                                                                                       #|
#-------------------------------------------------------------------------------------------------------


#----------------------------------------------------------------------------------------------
def load_excel_sheet(excel_file, sheet_name, config):                                        #|
    # Purpose of function:                                                                   #|
    # Load the experimental Excel sheet once and pre-extract the condition                   #|
    # headers and shared time grid according to the JSON row/column settings.                #|
    excel_file = Path(excel_file)                                                            #|
    engine = detect_excel_engine(excel_file)                                                 #|
    raw_data = pd.read_excel(excel_file, sheet_name=sheet_name, header=None, engine=engine)  #|
                                                                                             #|
    condition_header_row = int(config.get("condition_header_row", 0))                        #|
    measurement_header_row = int(config.get("measurement_header_row", 1))                    #|
    data_start_row = int(config.get("data_start_row", 2))                                    #|
    time_column_index = int(config.get("time_column_index", 0))                              #|
                                                                                             #|
    condition_headers = {                                                                    #|
        str(raw_data.iloc[condition_header_row, column_index]).strip(): column_index         #|
        for column_index in range(raw_data.shape[1])                                         #|
        if (                                                                                 #|
            column_index != time_column_index                                                #|
            and pd.notna(raw_data.iloc[condition_header_row, column_index])                  #|
        )                                                                                    #|
    }                                                                                        #|
                                                                                             #|
    time_full = pd.to_numeric(                                                               #|
        raw_data.iloc[data_start_row:, time_column_index],                                   #|
        errors="coerce",                                                                     #|
    ).to_numpy(dtype=float)                                                                  #|
                                                                                             #|
    valid_time = np.isfinite(time_full)                                                      #|
    time_full = time_full[valid_time]                                                        #|
                                                                                             #|
    return {                                                                                 #|
        "raw_data": raw_data,                                                                #|
        "condition_header_row": condition_header_row,                                        #|
        "measurement_header_row": measurement_header_row,                                    #|
        "data_start_row": data_start_row,                                                    #|
        "time_column_index": time_column_index,                                              #|
        "condition_headers": condition_headers,                                              #|
        "time_full": time_full,                                                              #|
        "valid_time": valid_time,                                                            #|
        "engine": engine,                                                                    #|
    }                                                                                        #|
#----------------------------------------------------------------------------------------------


#-------------------------------------------------------------------------------------------------
def read_condition_column(excel_data, condition_name, condition_info, data_signal_multiplier):  #|
    # Purpose of function:                                                                      #|
    # Read one experimental trajectory from the loaded Excel sheet and scale                    #|
    # the measured signal into model concentration units.                                       #|
    if condition_name not in condition_info:                                                    #|
        raise KeyError(f"Condition {condition_name!r} is missing from config['conditions'].")   #|
                                                                                                #|
    data_column_name = str(condition_info[condition_name]["data_column"]).strip()               #|
    condition_headers = excel_data["condition_headers"]                                         #|
                                                                                                #|
    if data_column_name not in condition_headers:                                               #|
        raise KeyError(                                                                         #|
            f"Excel column {data_column_name!r} was not found.\n"                               #|
            f"Available condition headers: {list(condition_headers)}"                           #|
        )                                                                                       #|
                                                                                                #|
    column_index = condition_headers[data_column_name]                                          #|
    raw_data = excel_data["raw_data"]                                                           #|
    data_start_row = excel_data["data_start_row"]                                               #|
    valid_time = excel_data["valid_time"]                                                       #|
    time_full = excel_data["time_full"]                                                         #|
                                                                                                #|
    signal_full = pd.to_numeric(                                                                #|
        raw_data.iloc[data_start_row:, column_index],                                           #|
        errors="coerce",                                                                        #|
    ).to_numpy(dtype=float)                                                                     #|
                                                                                                #|
    signal_full = signal_full[valid_time]                                                       #|
    valid_signal = np.isfinite(signal_full)                                                     #|
                                                                                                #|
    t = time_full[valid_signal]                                                                 #|
    x = signal_full[valid_signal] * float(data_signal_multiplier)                               #|
                                                                                                #|
    return np.asarray(t, dtype=float), np.asarray(x, dtype=float)                               #|
#-------------------------------------------------------------------------------------------------


#--------------------------------------------------------------------------------------------
# 3) AUTOMATIC TRANSIENT / PLATEAU CUTOFF AND MANUAL FALLBACK TIME CUTOFF                  #|
                                                                                           #|
def resolve_fallback_time(condition_name, fallback_cfg):                                   #|
    # Purpose of function:                                                                 #|
    # Look up the manual fallback cutoff time (in minutes) for one condition.              #|
    # Supports:                                                                            #|
    #   - None           : no manual fallback time                                         #|
    #   - numeric scalar : global fallback time (in minutes)                               #|
    #   - dict           : per-condition mapping with optional 'default' key               #|
    if fallback_cfg is None:                                                               #|
        return None                                                                        #|
    if isinstance(fallback_cfg, dict):                                                     #|
        val = (                                                                            #|
            fallback_cfg[condition_name]                                                   #|
            if condition_name in fallback_cfg                                              #|
            else fallback_cfg.get("default", None)                                         #|
        )                                                                                  #|
        return float(val) if val is not None else None                                     #|
    return float(fallback_cfg)                                                             #|
                                                                                           #|
                                                                                           #|
def time_to_cutoff_index(t, cutoff_time):                                                  #|
    # Purpose of function:                                                                 #|
    # Convert a cutoff time (in minutes) into a slice index keeping all t <= cutoff_time.  #|
    idx = int(np.searchsorted(t, float(cutoff_time), side="right"))                        #|
    if idx < 2:                                                                            #|
        raise ValueError(                                                                  #|
            f"cutoff_fallback_time_min={cutoff_time} leaves fewer than 2 points "          #|
            f"(time starts at {t[0]} min)."                                                #|
        )                                                                                  #|
    return idx                                                                             #|
#--------------------------------------------------------------------------------------------


#------------------------------------------------------------------------------------------
def estimate_cutoff_index(                                                               #|
    t,                                                                                   #|
    x,                                                                                   #|
    frac=0.95,                                                                           #|
    hold_points=20,                                                                      #|
    drift_tol=0.03,                                                                      #|
    min_plateau_frac=0.0,                                                                #|
    max_reporter=500.0,                                                                  #|
    fallback_time=None,                                                                  #|
):                                                                                       #|
    # Purpose of function:                                                               #|
    # Estimate the transient-to-plateau cutoff index and return (idx, cutoff_info).      #|
    #                                                                                    #|
    # Decision logic:                                                                    #|
    #   1. Threshold check: compare the final 10% mean against                           #|
    #      min_plateau_frac * max_reporter. If below, skip plateau detection             #|
    #      and use fallback_time if provided (else keep the full trajectory).            #|
    #   2. Plateau check: if at/above the threshold, check whether the final 10%         #|
    #      drift is within drift_tol. If still drifting, keep the full trajectory.       #|
    #   3. Transient cutoff: if plateaued, cut at the first index where the              #|
    #      signal stays >= frac * final_level for hold_points consecutive points.        #|
    t = np.asarray(t, dtype=float)                                                       #|
    x = np.asarray(x, dtype=float)                                                       #|
    max_reporter = float(max_reporter)                                                   #|
    min_plateau_frac = float(min_plateau_frac)                                           #|
                                                                                         #|
    tail_start = int(0.9 * len(x))                                                       #|
    tail = x[tail_start:] if len(x[tail_start:]) >= 1 else x                             #|
    final_level = float(np.mean(tail)) if len(tail) > 0 else float("nan")                #|
    final_pct = (                                                                        #|
        100.0 * final_level / max_reporter                                               #|
        if (np.isfinite(final_level) and max_reporter > 0)                               #|
        else float("nan")                                                                #|
    )                                                                                    #|
                                                                                         #|
    # Step 1: Minimum plateau threshold check.                                           #|
    if min_plateau_frac > 0.0 and (                                                      #|
        (not np.isfinite(final_level)) or final_level < min_plateau_frac * max_reporter  #|
    ):                                                                                   #|
        if fallback_time is not None:                                                    #|
            idx = time_to_cutoff_index(t, fallback_time)                                 #|
            source = f"manual ({float(fallback_time):g} min)"                            #|
        else:                                                                            #|
            idx = len(x)                                                                 #|
            source = "end_of_data (no manual fallback set)"                              #|
                                                                                         #|
        return idx, {                                                                    #|
            "final_level_nm": final_level,                                               #|
            "final_pct": final_pct,                                                      #|
            "reached_threshold": False,                                                  #|
            "plateau_detected": None,                                                    #|
            "cutoff_source": source,                                                     #|
        }                                                                                #|
                                                                                         #|
    # Guard for very short trajectories or flat zero signals.                            #|
    if len(x) < max(int(hold_points) + 2, 10) or len(tail) < 2:                          #|
        return len(x), {                                                                 #|
            "final_level_nm": final_level,                                               #|
            "final_pct": final_pct,                                                      #|
            "reached_threshold": True,                                                   #|
            "plateau_detected": False,                                                   #|
            "cutoff_source": "end_of_data (too few points)",                             #|
        }                                                                                #|
                                                                                         #|
    # Step 2: Plateau drift check.                                                       #|
    if (not np.isfinite(final_level)) or abs(final_level) < 1e-12:                       #|
        return len(x), {                                                                 #|
            "final_level_nm": final_level,                                               #|
            "final_pct": final_pct,                                                      #|
            "reached_threshold": True,                                                   #|
            "plateau_detected": False,                                                   #|
            "cutoff_source": "end_of_data (zero final level)",                           #|
        }                                                                                #|
                                                                                         #|
    tail_drift = float((tail[-1] - tail[0]) / final_level)                               #|
    if abs(tail_drift) > float(drift_tol):                                               #|
        return len(x), {                                                                 #|
            "final_level_nm": final_level,                                               #|
            "final_pct": final_pct,                                                      #|
            "reached_threshold": True,                                                   #|
            "plateau_detected": False,                                                   #|
            "cutoff_source": "end_of_data (above threshold, no plateau)",                #|
        }                                                                                #|
                                                                                         #|
    # Step 3: Sustained threshold crossing.                                              #|
    threshold = float(frac) * final_level                                                #|
    hold_points = int(hold_points)                                                       #|
    for i in range(len(x) - hold_points):                                                #|
        if np.all(x[i:i + hold_points] >= threshold):                                    #|
            return i, {                                                                  #|
                "final_level_nm": final_level,                                           #|
                "final_pct": final_pct,                                                  #|
                "reached_threshold": True,                                               #|
                "plateau_detected": True,                                                #|
                "cutoff_source": "auto_plateau",                                         #|
            }                                                                            #|
                                                                                         #|
    return len(x), {                                                                     #|
        "final_level_nm": final_level,                                                   #|
        "final_pct": final_pct,                                                          #|
        "reached_threshold": True,                                                       #|
        "plateau_detected": False,                                                       #|
        "cutoff_source": "end_of_data (no sustained crossing)",                          #|
    }                                                                                    #|
#------------------------------------------------------------------------------------------


#------------------------------------------------------------------------------------------------
# 4) DATASET CONSTRUCTION                                                                      #|
                                                                                               #|
def build_dataset(condition_name, excel_data, config):                                         #|
    # Purpose of function:                                                                     #|
    # Build one condition's dataset dictionary containing the fitted transient                 #|
    # window, excluded plateau region, cutoff diagnostics, and initial species.                #|
    condition_info = config["conditions"]                                                      #|
    data_signal_multiplier = float(config.get("data_signal_multiplier", 1.0))                  #|
    max_reporter_nm = float(config.get("max_reporter_nm", data_signal_multiplier))             #|
                                                                                               #|
    row_end_map_cfg = config.get("row_end_map") or {}                                          #|
    row_end_map = {str(k): int(v) for k, v in row_end_map_cfg.items()}                         #|
                                                                                               #|
    use_transient_cutoff = bool(config.get("use_transient_cutoff", True))                      #|
    cutoff_frac = float(config.get("cutoff_frac", 0.95))                                       #|
    cutoff_hold_points = int(config.get("cutoff_hold_points", 20))                             #|
    cutoff_drift_tol = float(config.get("cutoff_drift_tol", 0.03))                             #|
    cutoff_min_plateau_frac = float(config.get("cutoff_min_plateau_frac", 0.0))                #|
    cutoff_fallback_time_cfg = config.get("cutoff_fallback_time_min", None)                    #|
                                                                                               #|
    t_all, x_all = read_condition_column(                                                      #|
        excel_data=excel_data,                                                                 #|
        condition_name=condition_name,                                                         #|
        condition_info=condition_info,                                                         #|
        data_signal_multiplier=data_signal_multiplier,                                         #|
    )                                                                                          #|
                                                                                               #|
    tail = x_all[int(0.9 * len(x_all)):] if len(x_all) > 0 else x_all                          #|
    final_level = float(np.mean(tail)) if len(tail) > 0 else float("nan")                      #|
    final_pct = (                                                                              #|
        100.0 * final_level / max_reporter_nm                                                  #|
        if (np.isfinite(final_level) and max_reporter_nm > 0)                                  #|
        else float("nan")                                                                      #|
    )                                                                                          #|
                                                                                               #|
    if condition_name in row_end_map:                                                          #|
        row_end = row_end_map[condition_name]                                                  #|
        cutoff_info = {                                                                        #|
            "final_level_nm": final_level,                                                     #|
            "final_pct": final_pct,                                                            #|
            "reached_threshold": None,                                                         #|
            "plateau_detected": None,                                                          #|
            "cutoff_source": f"manual_row_end_map (row {row_end})",                            #|
        }                                                                                      #|
    elif use_transient_cutoff:                                                                 #|
        fallback_time = resolve_fallback_time(condition_name, cutoff_fallback_time_cfg)        #|
        row_end, cutoff_info = estimate_cutoff_index(                                          #|
            t_all,                                                                             #|
            x_all,                                                                             #|
            frac=cutoff_frac,                                                                  #|
            hold_points=cutoff_hold_points,                                                    #|
            drift_tol=cutoff_drift_tol,                                                        #|
            min_plateau_frac=cutoff_min_plateau_frac,                                          #|
            max_reporter=max_reporter_nm,                                                      #|
            fallback_time=fallback_time,                                                       #|
        )                                                                                      #|
    else:                                                                                      #|
        row_end = len(x_all)                                                                   #|
        cutoff_info = {                                                                        #|
            "final_level_nm": final_level,                                                     #|
            "final_pct": final_pct,                                                            #|
            "reached_threshold": None,                                                         #|
            "plateau_detected": None,                                                          #|
            "cutoff_source": "end_of_data (use_transient_cutoff=False)",                       #|
        }                                                                                      #|
                                                                                               #|
    row_end = max(2, min(int(row_end), len(x_all)))                                            #|
                                                                                               #|
    return {                                                                                   #|
        "name": condition_name,                                                                #|
        "t_exp": t_all[:row_end],                                                              #|
        "x_exp": x_all[:row_end],                                                              #|
        "t_full": t_all,                                                                       #|
        "x_full": x_all,                                                                       #|
        "t_plateau": t_all[row_end:],                                                          #|
        "x_plateau": x_all[row_end:],                                                          #|
        "max_reporter_nm": max_reporter_nm,                                                    #|
        "cutoff_info": cutoff_info,                                                            #|
        "initial_values": {                                                                    #|
            str(species_id): float(value)                                                      #|
            for species_id, value in condition_info[condition_name]["initial_values"].items()  #|
        },                                                                                     #|
    }                                                                                          #|
#------------------------------------------------------------------------------------------------


#--------------------------------------------------------------------------------------------
# 5) MODEL PARAMETER, SPECIES, AND FIXED-PARAMETER SETUP                                   #|
                                                                                           #|
def get_model_fit_setup(config, model_name):                                               #|
    # Purpose of function:                                                                 #|
    # Assemble the fitted parameter list and validated log10-compatible bounds             #|
    # for one candidate model by merging shared defaults with model overrides.             #|
    default_fit_params = list(config["fit_params"])                                        #|
    model_fit_params = {                                                                   #|
        str(name): [str(p) for p in params]                                                #|
        for name, params in config.get("model_fit_params", {}).items()                     #|
    }                                                                                      #|
    fit_params = list(model_fit_params.get(model_name, default_fit_params))                #|
                                                                                           #|
    parameter_bounds = {                                                                   #|
        str(p): tuple(map(float, bounds))                                                  #|
        for p, bounds in config["custom_param_bounds"].items()                             #|
    }                                                                                      #|
    parameter_bounds.update({                                                              #|
        str(p): tuple(map(float, bounds))                                                  #|
        for p, bounds in config.get("model_param_bounds", {}).get(model_name, {}).items()  #|
    })                                                                                     #|
                                                                                           #|
    missing_bounds = [p for p in fit_params if p not in parameter_bounds]                  #|
                                                                                           #|
    if missing_bounds:                                                                     #|
        raise ValueError(                                                                  #|
            f"{model_name}: missing bounds: " + ", ".join(missing_bounds)                  #|
        )                                                                                  #|
                                                                                           #|
    for p in fit_params:                                                                   #|
        lower, upper = parameter_bounds[p]                                                 #|
        if not (lower > 0 and upper > lower):                                              #|
            raise ValueError(                                                              #|
                f"{model_name}: log10 fitting requires "                                   #|
                f"0 < lower < upper for {p}; "                                             #|
                f"received ({lower}, {upper})."                                            #|
            )                                                                              #|
                                                                                           #|
    return fit_params, parameter_bounds                                                    #|
#--------------------------------------------------------------------------------------------


#---------------------------------------------------------------------------------------------------------
def get_model_species_setup(config, model_name):                                                        #|
    # Purpose of function:                                                                              #|
    # Map the shared experimental species interface and observable ID onto one                          #|
    # candidate model's local SBML species IDs.                                                         #|
    species_aliases = {                                                                                 #|
        str(shared_id): str(local_id)                                                                   #|
        for shared_id, local_id in config.get("model_species_aliases", {}).get(model_name, {}).items()  #|
    }                                                                                                   #|
    observable_id = str(                                                                                #|
        config.get("model_observable_ids", {}).get(model_name, config["observable_id"])                 #|
    )                                                                                                   #|
    return species_aliases, observable_id                                                               #|
                                                                                                        #|
                                                                                                        #|
def get_model_fixed_parameters(config, model_name):                                                     #|
    # Purpose of function:                                                                              #|
    # Return model-specific fixed parameters as a dict[str, float].                                     #|
    return {                                                                                            #|
        str(p): float(v)                                                                                #|
        for p, v in config.get("model_fixed_parameters", {}).get(model_name, {}).items()                #|
    }                                                                                                   #|
#---------------------------------------------------------------------------------------------------------


#-------------------------------------------------------------------------------
# 6) SBML INSPECTION AND VALIDATION                                           #|
                                                                              #|
def strip_namespace(tag):                                                     #|
    return tag.split("}", 1)[-1]                                              #|
                                                                              #|
                                                                              #|
def inspect_sbml(model_file):                                                 #|
    # Purpose of function:                                                    #|
    # Inspect an SBML file's species, global parameters, and reactions using  #|
    # ElementTree before generating executable Python ODE equations.          #|
    tree = ET.parse(model_file)                                               #|
                                                                              #|
    species_ids = []                                                          #|
    global_parameter_ids = []                                                 #|
    reaction_ids = []                                                         #|
                                                                              #|
    for element in tree.getroot().iter():                                     #|
        element_type = strip_namespace(element.tag)                           #|
        element_id = element.attrib.get("id")                                 #|
        if not element_id:                                                    #|
            continue                                                          #|
        if element_type == "species":                                         #|
            species_ids.append(element_id)                                    #|
        elif element_type == "parameter":                                     #|
            global_parameter_ids.append(element_id)                           #|
        elif element_type == "reaction":                                      #|
            reaction_ids.append(element_id)                                   #|
                                                                              #|
    return {                                                                  #|
        "species_ids": species_ids,                                           #|
        "global_parameter_ids": global_parameter_ids,                         #|
        "reaction_ids": reaction_ids,                                         #|
    }                                                                         #|
#-------------------------------------------------------------------------------


#----------------------------------------------------------------------------------------------------
def validate_and_load_model(model_file, model_name, config, datasets, generated_models_dir):       #|
    # Purpose of function:                                                                         #|
    # Validate that an SBML model defines every required species, observable,                      #|
    # fitted parameter, and fixed parameter, then load its ODE adapter.                            #|
    from sbmltoodepy_solveivp_adapter import SBMLtoODEpySolveIVPModel                              #|
                                                                                                   #|
    model_file = Path(model_file)                                                                  #|
    model_fit_params, _ = get_model_fit_setup(config, model_name)                                  #|
    fixed_parameters = get_model_fixed_parameters(config, model_name)                              #|
    inventory = inspect_sbml(model_file)                                                           #|
    species_aliases, observable_id = get_model_species_setup(config, model_name)                   #|
                                                                                                   #|
    required_species = {observable_id}                                                             #|
    for d in datasets:                                                                             #|
        required_species.update(                                                                   #|
            species_aliases.get(species_id, species_id)                                            #|
            for species_id in d["initial_values"]                                                  #|
        )                                                                                          #|
                                                                                                   #|
    missing_species = sorted(required_species.difference(inventory["species_ids"]))                #|
                                                                                                   #|
    required_parameters = set(model_fit_params)                                                    #|
    required_parameters.update(fixed_parameters)                                                   #|
    missing_params = sorted(                                                                       #|
        parameter_name                                                                             #|
        for parameter_name in required_parameters                                                  #|
        if parameter_name not in inventory["global_parameter_ids"]                                 #|
    )                                                                                              #|
                                                                                                   #|
    if missing_species or missing_params:                                                          #|
        messages = []                                                                              #|
        if missing_species:                                                                        #|
            messages.append("missing species: " + ", ".join(missing_species))                      #|
        if missing_params:                                                                         #|
            messages.append("missing configured global parameters: " + ", ".join(missing_params))  #|
        raise ValueError(f"{model_file.name}: " + "; ".join(messages))                             #|
                                                                                                   #|
    try:                                                                                           #|
        model = SBMLtoODEpySolveIVPModel(                                                          #|
            sbml_file=model_file,                                                                  #|
            generated_models_dir=Path(generated_models_dir),                                       #|
        )                                                                                          #|
    except Exception as exc:                                                                       #|
        raise RuntimeError(                                                                        #|
            f"SBMLtoODEpy could not generate/import {model_file.name}: {exc}"                      #|
        ) from exc                                                                                 #|
                                                                                                   #|
    model.configured_species_aliases = species_aliases                                             #|
    model.configured_observable_id = observable_id                                                 #|
    return model, inventory                                                                        #|
#----------------------------------------------------------------------------------------------------


#-----------------------------------------------------------------------------------
# 7) SIMULATION AND RESIDUAL / RMSE CALCULATIONS                                  #|
                                                                                  #|
def predict(                                                                      #|
    rr,                                                                           #|
    dataset,                                                                      #|
    params,                                                                       #|
    fixed_parameters,                                                             #|
    model_time_units_per_minute=60.0,                                             #|
    rtol=1e-6,                                                                    #|
    atol=1e-6,                                                                    #|
):                                                                                #|
    # Purpose of function:                                                        #|
    # Simulate one experimental condition and return the configured observable    #|
    # trajectory. Failed or non-finite solves return a large penalty vector.      #|
    t_eval_min = np.asarray(dataset["t_exp"], dtype=float)                        #|
    t_eval_model = t_eval_min * float(model_time_units_per_minute)                #|
                                                                                  #|
    if len(t_eval_model) < 2 or t_eval_model[-1] <= t_eval_model[0]:              #|
        return np.full_like(t_eval_min, 1e9, dtype=float)                         #|
                                                                                  #|
    try:                                                                          #|
        model_initial_values = {                                                  #|
            rr.configured_species_aliases.get(species_id, species_id): value      #|
            for species_id, value in dataset["initial_values"].items()            #|
        }                                                                         #|
        model_parameters = {                                                      #|
            parameter_id: value                                                   #|
            for parameter_id, value in params.items()                             #|
            if parameter_id in rr.parameter_ids                                   #|
        }                                                                         #|
        prediction = rr.simulate(                                                 #|
            initial_values=model_initial_values,                                  #|
            parameters=model_parameters,                                          #|
            fixed_parameters=fixed_parameters,                                    #|
            t_eval=t_eval_model,                                                  #|
            observable_id=rr.configured_observable_id,                            #|
            method="LSODA",                                                       #|
            rtol=float(rtol),                                                     #|
            atol=float(atol),                                                     #|
        )                                                                         #|
    except Exception as exc:                                                      #|
        if not hasattr(predict, "first_error_reported"):                          #|
            print(                                                                #|
                "\nFirst simulation failure: "                                    #|
                f"{type(exc).__name__}: {exc}"                                    #|
            )                                                                     #|
            predict.first_error_reported = True                                   #|
        return np.full_like(t_eval_min, 1e9, dtype=float)                         #|
                                                                                  #|
    prediction = np.asarray(prediction, dtype=float)                              #|
    if prediction.shape != t_eval_min.shape or np.any(~np.isfinite(prediction)):  #|
        return np.full_like(t_eval_min, 1e9, dtype=float)                         #|
                                                                                  #|
    return prediction                                                             #|
#-----------------------------------------------------------------------------------


#----------------------------------------------------------------------------------
def compute_normalized_residual(                                                 #|
    rr,                                                                          #|
    dataset,                                                                     #|
    params,                                                                      #|
    fixed_parameters,                                                            #|
    model_time_units_per_minute=60.0,                                            #|
    rtol=1e-6,                                                                   #|
    atol=1e-6,                                                                   #|
):                                                                               #|
    # Normalized residual weighted by condition peak signal and sqrt(N_points).  #|
    x_model = predict(                                                           #|
        rr=rr,                                                                   #|
        dataset=dataset,                                                         #|
        params=params,                                                           #|
        fixed_parameters=fixed_parameters,                                       #|
        model_time_units_per_minute=model_time_units_per_minute,                 #|
        rtol=rtol,                                                               #|
        atol=atol,                                                               #|
    )                                                                            #|
    res = x_model - dataset["x_exp"]                                             #|
    scale = np.max(dataset["x_exp"]) if np.max(dataset["x_exp"]) > 0 else 1.0    #|
    points = len(dataset["x_exp"])                                               #|
    return res / scale / np.sqrt(points)                                         #|
                                                                                 #|
                                                                                 #|
def compute_rmse(                                                                #|
    rr,                                                                          #|
    dataset,                                                                     #|
    params,                                                                      #|
    fixed_parameters,                                                            #|
    model_time_units_per_minute=60.0,                                            #|
    rtol=1e-6,                                                                   #|
    atol=1e-6,                                                                   #|
):                                                                               #|
    # Physical-unit RMSE for one experimental condition.                         #|
    x_model = predict(                                                           #|
        rr=rr,                                                                   #|
        dataset=dataset,                                                         #|
        params=params,                                                           #|
        fixed_parameters=fixed_parameters,                                       #|
        model_time_units_per_minute=model_time_units_per_minute,                 #|
        rtol=rtol,                                                               #|
        atol=atol,                                                               #|
    )                                                                            #|
    return float(np.sqrt(np.mean((x_model - dataset["x_exp"]) ** 2)))            #|
                                                                                 #|
                                                                                 #|
def compute_normalized_rmse(                                                     #|
    rr,                                                                          #|
    dataset,                                                                     #|
    params,                                                                      #|
    fixed_parameters,                                                            #|
    model_time_units_per_minute=60.0,                                            #|
    rtol=1e-6,                                                                   #|
    atol=1e-6,                                                                   #|
):                                                                               #|
    # Peak-normalized RMSE for one experimental condition.                       #|
    rmse = compute_rmse(                                                         #|
        rr=rr,                                                                   #|
        dataset=dataset,                                                         #|
        params=params,                                                           #|
        fixed_parameters=fixed_parameters,                                       #|
        model_time_units_per_minute=model_time_units_per_minute,                 #|
        rtol=rtol,                                                               #|
        atol=atol,                                                               #|
    )                                                                            #|
    scale = np.max(dataset["x_exp"]) if np.max(dataset["x_exp"]) > 0 else 1.0    #|
    return float(rmse / scale)                                                   #|
                                                                                 #|
                                                                                 #|
def compute_global_rmse(                                                         #|
    rr,                                                                          #|
    dataset_list,                                                                #|
    params,                                                                      #|
    fixed_parameters,                                                            #|
    model_time_units_per_minute=60.0,                                            #|
    rtol=1e-6,                                                                   #|
    atol=1e-6,                                                                   #|
):                                                                               #|
    # Global normalized RMSE across all supplied conditions.                     #|
    all_residuals = np.concatenate([                                             #|
        compute_normalized_residual(                                             #|
            rr=rr,                                                               #|
            dataset=d,                                                           #|
            params=params,                                                       #|
            fixed_parameters=fixed_parameters,                                   #|
            model_time_units_per_minute=model_time_units_per_minute,             #|
            rtol=rtol,                                                           #|
            atol=atol,                                                           #|
        )                                                                        #|
        for d in dataset_list                                                    #|
    ])                                                                           #|
    return float(np.sqrt(np.mean(all_residuals ** 2)))                           #|
#----------------------------------------------------------------------------------


#-------------------------------------------------------------------------------
# 8) 1D COST LANDSCAPE SCAN AND BOUNDARY HELPERS                              #|
                                                                              #|
def read_cost_scan_settings(config):                                          #|
    # Purpose of function:                                                    #|
    # Read optional 1D cost landscape scan settings from the JSON config.     #|
    # All parameters use log10 scans unless listed in                         #|
    # cost_linear_scan_ranges.                                                #|
    half_width_log10 = float(config.get("cost_scan_half_width_log10", 3.0))   #|
    n_scan = int(config.get("cost_scan_points", 50))                          #|
                                                                              #|
    raw_linear = config.get("cost_linear_scan_ranges") or {}                  #|
    linear_scan_ranges = {                                                    #|
        str(p): (float(bounds[0]), float(bounds[1]))                          #|
        for p, bounds in raw_linear.items()                                   #|
    }                                                                         #|
                                                                              #|
    raw_custom_widths = config.get("cost_custom_log_scan_widths") or {}       #|
    custom_log_scan_widths = {                                                #|
        str(p): (float(widths[0]), float(widths[1]))                          #|
        for p, widths in raw_custom_widths.items()                            #|
    }                                                                         #|
                                                                              #|
    return {                                                                  #|
        "half_width_log10": half_width_log10,                                 #|
        "n_scan": n_scan,                                                     #|
        "linear_scan_ranges": linear_scan_ranges,                             #|
        "custom_log_scan_widths": custom_log_scan_widths,                     #|
    }                                                                         #|
                                                                              #|
                                                                              #|
def read_linear_boundary_params(config):                                      #|
    # Purpose of function:                                                    #|
    # Return the list of parameters whose boundary proximity is measured on   #|
    # a linear scale. Uses linear_boundary_params if set in the JSON config;  #|
    # otherwise falls back to the keys of cost_linear_scan_ranges (or []).    #|
    raw_params = config.get("linear_boundary_params")                         #|
    if raw_params is not None:                                                #|
        return [str(p) for p in raw_params]                                   #|
    raw_linear = config.get("cost_linear_scan_ranges") or {}                  #|
    return [str(p) for p in raw_linear]                                       #|
#-------------------------------------------------------------------------------


#---------------------------------------------------------------------------------------------
def build_1d_scan_grid(param_name, center_values, scan_settings):                           #|
    # Purpose of function:                                                                  #|
    # Build a linear or log10 parameter scan array and return                               #|
    # (param_values, use_log_x).                                                            #|
    n_scan = int(scan_settings["n_scan"])                                                   #|
    linear_ranges = scan_settings["linear_scan_ranges"]                                     #|
                                                                                            #|
    if param_name in linear_ranges:                                                         #|
        scan_lower, scan_upper = linear_ranges[param_name]                                  #|
        return np.linspace(scan_lower, scan_upper, n_scan), False                           #|
                                                                                            #|
    values = np.asarray(center_values, dtype=float).reshape(-1)                             #|
    if len(values) == 0 or np.any(~np.isfinite(values)) or np.any(values <= 0.0):           #|
        raise ValueError(                                                                   #|
            f"Cannot perform a logarithmic scan for {param_name!r} with values {values}. "  #|
            "Add it to 'cost_linear_scan_ranges'."                                          #|
        )                                                                                   #|
                                                                                            #|
    center_log10 = float(np.mean(np.log10(values)))                                         #|
    custom_widths = scan_settings["custom_log_scan_widths"]                                 #|
    if param_name in custom_widths:                                                         #|
        left_width, right_width = custom_widths[param_name]                                 #|
    else:                                                                                   #|
        left_width = right_width = float(scan_settings["half_width_log10"])                 #|
                                                                                            #|
    param_values = np.logspace(                                                             #|
        center_log10 - left_width,                                                          #|
        center_log10 + right_width,                                                         #|
        n_scan,                                                                             #|
    )                                                                                       #|
    return param_values, True                                                               #|
#---------------------------------------------------------------------------------------------


#-------------------------------------------------------------------------------
def evaluate_1d_cost_curve(                                                   #|
    rr,                                                                       #|
    dataset_list,                                                             #|
    base_params,                                                              #|
    fixed_parameters,                                                         #|
    param_name,                                                               #|
    param_values,                                                             #|
    model_time_units_per_minute=60.0,                                         #|
    rtol=1e-6,                                                                #|
    atol=1e-6,                                                                #|
):                                                                            #|
    # Purpose of function:                                                    #|
    # Evaluate normalized SSE and delta-cost along a 1D parameter grid while  #|
    # holding every other parameter fixed at base_params.                     #|
    cost_vals = []                                                            #|
    for p_test in param_values:                                               #|
        scan_params = dict(base_params)                                       #|
        scan_params[param_name] = float(p_test)                               #|
        try:                                                                  #|
            res_all = np.concatenate([                                        #|
                compute_normalized_residual(                                  #|
                    rr=rr,                                                    #|
                    dataset=d,                                                #|
                    params=scan_params,                                       #|
                    fixed_parameters=fixed_parameters,                        #|
                    model_time_units_per_minute=model_time_units_per_minute,  #|
                    rtol=rtol,                                                #|
                    atol=atol,                                                #|
                )                                                             #|
                for d in dataset_list                                         #|
            ])                                                                #|
            cost = float(np.sum(res_all ** 2))                                #|
            if not np.isfinite(cost):                                         #|
                cost = np.nan                                                 #|
        except Exception:                                                     #|
            cost = np.nan                                                     #|
        cost_vals.append(cost)                                                #|
                                                                              #|
    cost_vals = np.asarray(cost_vals, dtype=float)                            #|
    if np.any(np.isfinite(cost_vals)):                                        #|
        delta_cost = cost_vals - np.nanmin(cost_vals)                         #|
    else:                                                                     #|
        delta_cost = np.full_like(cost_vals, np.nan)                          #|
    return cost_vals, delta_cost                                              #|
#-------------------------------------------------------------------------------


#-------------------------------------------------------------------------------
# 9) PARALLEL SOBOL MULTI-START OPTIMIZATION                                  #|
#                                                                             #|
# How parallelisation works safely on Windows (and macOS/Linux):              #|
#   1. The main process validates and generates the SBML Python equations     #|
#      ONCE before any workers start, so workers never race to write the      #|
#      same generated_models/<model>_generated.py file.                       #|
#   2. Only simple, picklable data (file paths, NumPy arrays, dicts) are      #|
#      sent to workers. The live SBMLtoODEpySolveIVPModel object (``rr``)     #|
#      is NOT sent across processes.                                          #|
#   3. Each worker loads and caches its own read-only adapter in              #|
#      _WORKER_MODEL_CACHE so it imports each generated model at most once.   #|
#   4. Results are sorted back by start index before selecting the best fit,  #|
#      so the chosen minimum is deterministic and matches sequential mode.    #|

_WORKER_MODEL_CACHE = {}

_BLAS_THREAD_ENV_VARS = (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
)


def resolve_n_workers(n_workers_setting, n_starts):
    # Purpose of function:
    # Convert the user's n_workers setting ("auto", None, or a positive int)
    # into the exact worker count to use for a given number of Sobol starts.
    n_starts = int(n_starts)
    if n_starts < 1:
        raise ValueError(f"n_starts must be at least 1; received {n_starts}.")

    if n_workers_setting is None:
        requested = os.cpu_count() or 1
    elif isinstance(n_workers_setting, bool):
        raise ValueError("n_workers must be 'auto' or a positive integer, not a boolean.")
    elif isinstance(n_workers_setting, str):
        cleaned = n_workers_setting.strip().lower()
        if cleaned == "auto":
            requested = os.cpu_count() or 1
        else:
            try:
                requested = int(cleaned)
            except ValueError as exc:
                raise ValueError(
                    f"n_workers must be 'auto' or a positive integer; received {n_workers_setting!r}."
                ) from exc
    elif isinstance(n_workers_setting, int):
        requested = n_workers_setting
    else:
        raise ValueError(
            f"n_workers must be 'auto' or a positive integer; received {n_workers_setting!r}."
        )

    if requested < 1:
        raise ValueError(f"n_workers must be at least 1; received {requested}.")

    # Never spawn more worker processes than there are Sobol starts to run.
    return min(requested, n_starts)


@contextlib.contextmanager
def create_sobol_worker_pool(n_workers):
    # Purpose of function:
    # Create a reusable process pool for Sobol starts, or yield None when
    # running sequentially (n_workers <= 1).
    #
    # While the pool is active, BLAS/OpenMP thread counts are pinned to 1 in
    # the environment inherited by newly spawned worker processes so workers
    # do not oversubscribe CPU cores.
    n_workers = int(n_workers)
    if n_workers <= 1:
        yield None
        return

    previous_env = {var: os.environ.get(var) for var in _BLAS_THREAD_ENV_VARS}
    for var in _BLAS_THREAD_ENV_VARS:
        os.environ[var] = "1"

    try:
        # Use "spawn" consistently across Windows, macOS, and Linux so worker
        # processes start cleanly without inheriting parent GUI/BLAS state.
        mp_context = multiprocessing.get_context("spawn")
        with ProcessPoolExecutor(max_workers=n_workers, mp_context=mp_context) as pool:
            yield pool
    finally:
        for var, old_value in previous_env.items():
            if old_value is None:
                os.environ.pop(var, None)
            else:
                os.environ[var] = old_value


def _get_worker_model(model_file, generated_models_dir, species_aliases, observable_id):
    # Load and cache one read-only SBMLtoODEpySolveIVPModel inside a worker.
    # Because the main process already validated/generated the model file,
    # its SHA-256 header already matches and this performs no file writes.
    from sbmltoodepy_solveivp_adapter import SBMLtoODEpySolveIVPModel

    cache_key = (
        str(model_file),
        str(generated_models_dir),
        tuple(sorted(species_aliases.items())),
        str(observable_id),
    )
    rr = _WORKER_MODEL_CACHE.get(cache_key)
    if rr is None:
        rr = SBMLtoODEpySolveIVPModel(
            sbml_file=Path(model_file),
            generated_models_dir=Path(generated_models_dir),
        )
        rr.configured_species_aliases = dict(species_aliases)
        rr.configured_observable_id = str(observable_id)
        _WORKER_MODEL_CACHE[cache_key] = rr
    return rr


def _optimize_one_sobol_start(
    rr,
    start_index,
    x0,
    lower_bounds,
    upper_bounds,
    model_fit_params,
    fixed_parameters,
    datasets,
    optimizer_method,
    max_nfev,
    model_time_units_per_minute,
    rtol,
    atol,
):
    # Shared core routine for both sequential and parallel execution so both
    # paths run the exact same objective and optimizer call.
    def residuals(log_params):
        params = {
            p: 10 ** log_params[i]
            for i, p in enumerate(model_fit_params)
        }
        return np.concatenate([
            compute_normalized_residual(
                rr=rr,
                dataset=d,
                params=params,
                fixed_parameters=fixed_parameters,
                model_time_units_per_minute=model_time_units_per_minute,
                rtol=rtol,
                atol=atol,
            )
            for d in datasets
        ])

    result = least_squares(
        residuals,
        x0,
        bounds=(lower_bounds, upper_bounds),
        method=str(optimizer_method),
        max_nfev=int(max_nfev),
    )

    # Return a small plain dict (easy to pickle and inspect) rather than the
    # full SciPy OptimizeResult object containing large Jacobian arrays.
    return {
        "start_index": int(start_index),
        "x": np.asarray(result.x, dtype=float),
        "cost": float(result.cost),
        "success": bool(result.success),
        "message": str(result.message),
    }


def _run_sobol_start_in_worker(task):
    # Top-level worker entry point (must be at module top level for Windows
    # multiprocessing pickling).
    rr = _get_worker_model(
        model_file=task["model_file"],
        generated_models_dir=task["generated_models_dir"],
        species_aliases=task["species_aliases"],
        observable_id=task["observable_id"],
    )
    return _optimize_one_sobol_start(
        rr=rr,
        start_index=task["start_index"],
        x0=task["x0"],
        lower_bounds=task["lower_bounds"],
        upper_bounds=task["upper_bounds"],
        model_fit_params=task["model_fit_params"],
        fixed_parameters=task["fixed_parameters"],
        datasets=task["datasets"],
        optimizer_method=task["optimizer_method"],
        max_nfev=task["max_nfev"],
        model_time_units_per_minute=task["model_time_units_per_minute"],
        rtol=task["rtol"],
        atol=task["atol"],
    )


def _strip_datasets_for_worker(datasets):
    # Keep only the fields needed to simulate and compute residuals so each
    # worker task payload stays small and fast to pickle.
    return [
        {
            "t_exp": np.asarray(d["t_exp"], dtype=float),
            "x_exp": np.asarray(d["x_exp"], dtype=float),
            "initial_values": dict(d["initial_values"]),
        }
        for d in datasets
    ]


def run_sobol_starts(
    x0_all,
    lower_bounds,
    upper_bounds,
    model_file,
    generated_models_dir,
    rr,
    model_fit_params,
    fixed_parameters,
    datasets,
    optimizer_method="trf",
    max_nfev=1000,
    model_time_units_per_minute=60.0,
    rtol=1e-6,
    atol=1e-6,
    n_workers="auto",
    worker_pool=None,
    verbose=True,
):
    # Purpose of function:
    # Run least_squares from every Sobol starting point, either sequentially
    # (effective_workers == 1) or across worker processes (effective_workers > 1),
    # and return (best_result, all_results_ordered_by_start_index).
    n_starts = len(x0_all)
    if n_starts == 0:
        raise ValueError("x0_all must contain at least one Sobol starting point.")

    effective_workers = resolve_n_workers(n_workers, n_starts)
    results = []
    t_start = time.monotonic()
    completed = 0

    if effective_workers == 1:
        # Sequential path: reuse the already-loaded adapter ``rr`` directly.
        for i, x0 in enumerate(x0_all):
            start_result = _optimize_one_sobol_start(
                rr=rr,
                start_index=i,
                x0=x0,
                lower_bounds=lower_bounds,
                upper_bounds=upper_bounds,
                model_fit_params=model_fit_params,
                fixed_parameters=fixed_parameters,
                datasets=datasets,
                optimizer_method=optimizer_method,
                max_nfev=max_nfev,
                model_time_units_per_minute=model_time_units_per_minute,
                rtol=rtol,
                atol=atol,
            )
            results.append(start_result)
            completed += 1
            if verbose:
                elapsed = time.monotonic() - t_start
                print(
                    f"  [{completed}/{n_starts}] Start #{i + 1} | "
                    f"cost = {start_result['cost']:.4e} | "
                    f"success = {start_result['success']} | "
                    f"elapsed = {elapsed:.1f}s",
                    flush=True,
                )
    else:
        # Parallel path: package only picklable inputs for each start.
        light_datasets = _strip_datasets_for_worker(datasets)
        tasks = [
            {
                "start_index": i,
                "x0": np.asarray(x0, dtype=float),
                "lower_bounds": np.asarray(lower_bounds, dtype=float),
                "upper_bounds": np.asarray(upper_bounds, dtype=float),
                "model_file": str(Path(model_file).resolve()),
                "generated_models_dir": str(Path(generated_models_dir).resolve()),
                "species_aliases": dict(rr.configured_species_aliases),
                "observable_id": str(rr.configured_observable_id),
                "model_fit_params": list(model_fit_params),
                "fixed_parameters": dict(fixed_parameters),
                "datasets": light_datasets,
                "optimizer_method": str(optimizer_method),
                "max_nfev": int(max_nfev),
                "model_time_units_per_minute": float(model_time_units_per_minute),
                "rtol": float(rtol),
                "atol": float(atol),
            }
            for i, x0 in enumerate(x0_all)
        ]

        # Reuse the caller's pool across models when supplied, or create a
        # temporary pool for this single call.
        pool_context = (
            contextlib.nullcontext(worker_pool)
            if worker_pool is not None
            else create_sobol_worker_pool(effective_workers)
        )
        with pool_context as pool:
            futures = [pool.submit(_run_sobol_start_in_worker, task) for task in tasks]
            for future in as_completed(futures):
                start_result = future.result()
                results.append(start_result)
                completed += 1
                if verbose:
                    idx = start_result["start_index"]
                    elapsed = time.monotonic() - t_start
                    print(
                        f"  [{completed}/{n_starts}] Start #{idx + 1} | "
                        f"cost = {start_result['cost']:.4e} | "
                        f"success = {start_result['success']} | "
                        f"elapsed = {elapsed:.1f}s",
                        flush=True,
                    )

    # Sort back into original Sobol start order (0..n_starts-1) before picking
    # the best result so tie-breaking is deterministic and identical to
    # sequential execution regardless of which worker finished first.
    results.sort(key=lambda item: item["start_index"])

    best = None
    for item in results:
        if best is None or item["cost"] < best["cost"]:
            best = item

    return best, results
#-------------------------------------------------------------------------------
