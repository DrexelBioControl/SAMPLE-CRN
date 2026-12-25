#---------------------------
# CUMULATIVE LOO PLOTS: N x N LOO GRID AND OVERLAID 1D COST LANDSCAPES
#---------------------------
#
# INPUT FILES
#---------------------------
# results/<prefix><model>_loo_summary.json  : LOO summary metadata and fold list
# results/<prefix>loo_XX_fitting_settings.json : per-fold fitting configuration
# results/<prefix>loo_XX_<model>_fit.npz    : per-fold fitted parameter vectors
# data/*.xls(x)                             : experimental time-course data
# models/*.xml                              : selected SBML model
#
# PYTHON FILES USED
#---------------------------
# Module1_helpers.py                        : Excel loading, cutoffs, simulation, 1D cost scans
# sbmltoodepy_solveivp_adapter.py           : model generation and ODE integration (via Module1_helpers)
#
# OUTPUT FILES
#---------------------------
# figures/<prefix><model>_loo_grid.png          : n x n fit/prediction LOO validation grid
# figures/<prefix><model>_loo_cost_overlay.png  : overlaid 1D cost landscapes across LOO folds
#
#---------------------------
#
# PURPOSE
#---------------------------
# Generate cumulative visual diagnostics across all leave-one-out (LOO) folds
# after Code 1 LOO fitting completes:
#
#   1. Cumulative n x n LOO grid: rows correspond to LOO folds, columns to
#      experimental conditions, highlighting each fold's held-out prediction.
#   2. Overlaid 1D cost landscapes: evaluates delta normalized SSE for each
#      fitted parameter across every LOO fold on a shared scan grid.
#
# WHAT THE SCRIPT DOES
#---------------------------
# 1. Parses command-line options before importing scientific libraries so
#    --help stays fast.
# 2. Loads the LOO summary JSON, fold configs, datasets, SBML model, and
#    saved per-fold .npz fits.
# 3. Generates and saves the cumulative n x n LOO grid figure (if enabled).
# 4. Generates and saves the overlaid 1D cost landscape figure (if enabled).
#
# STANDALONE USAGE
#---------------------------
# Can be run automatically by workflow_steps.run_leave_one_out(), or invoked
# standalone to regenerate or customize plots without re-running LOO fits:
#
#   python Module1_LOOCumulativePlots.py --loo-summary results/<model>_loo_summary.json
#
#---------------------------


#-----------------------------------------------------------------------------
# 1) PACKAGES AND BASE PATH                                                 #|
                                                                            #|
from __future__ import annotations                                          #|
                                                                            #|
import argparse                                                             #|
import json                                                                 #|
import math                                                                 #|
from pathlib import Path                                                    #|
                                                                            #|
BASE_DIR = Path(__file__).resolve().parent                                  #|
#-----------------------------------------------------------------------------


#------------------------------------------------------------------------------------------
# 2) COMMAND-LINE INTERFACE                                                              #|
# Parses command-line options before importing scientific packages so                    #|
# --help requires only the Python standard library.                                      #|
                                                                                         #|
def read_command_line(base_dir, argv=None):                                              #|
    parser = argparse.ArgumentParser(                                                    #|
        description=(                                                                    #|
            "Generate cumulative n x n LOO grid and overlaid 1D cost landscape plots "   #|
            "from a saved <model>_loo_summary.json file."                                #|
        )                                                                                #|
    )                                                                                    #|
    parser.add_argument(                                                                 #|
        "--config",                                                                      #|
        "--loo-summary",                                                                 #|
        dest="loo_summary",                                                              #|
        required=True,                                                                   #|
        help="Path to <prefix><model>_loo_summary.json.",                                #|
    )                                                                                    #|
    group = parser.add_mutually_exclusive_group()                                        #|
    group.add_argument(                                                                  #|
        "--grid-only",                                                                   #|
        action="store_true",                                                             #|
        help="Generate only the cumulative n x n LOO grid figure.",                      #|
    )                                                                                    #|
    group.add_argument(                                                                  #|
        "--cost-only",                                                                   #|
        action="store_true",                                                             #|
        help="Generate only the cumulative LOO 1D cost overlay figure.",                 #|
    )                                                                                    #|
    parser.add_argument(                                                                 #|
        "--title-grid",                                                                  #|
        default=None,                                                                    #|
        help="Optional title override for the n x n LOO grid figure.",                   #|
    )                                                                                    #|
    parser.add_argument(                                                                 #|
        "--title-cost",                                                                  #|
        default=None,                                                                    #|
        help="Optional title override for the overlaid 1D cost landscape figure.",       #|
    )                                                                                    #|
    parser.add_argument(                                                                 #|
        "--scan-param",                                                                  #|
        action="append",                                                                 #|
        default=None,                                                                    #|
        help="Parameter to include in the cost overlay; repeat to select multiple.",     #|
    )                                                                                    #|
    parser.add_argument(                                                                 #|
        "--exclude-param",                                                               #|
        action="append",                                                                 #|
        default=None,                                                                    #|
        help="Parameter to exclude from the cost overlay; repeat to exclude multiple.",  #|
    )                                                                                    #|
    args = parser.parse_args(argv)                                                       #|
    args.loo_summary = (Path(base_dir) / args.loo_summary).resolve()                     #|
    return args                                                                          #|
#------------------------------------------------------------------------------------------


#-----------------------------------------------------------------------------------
# 3) PATH, PREFIX, AND AXIS-TICK HELPERS                                          #|
                                                                                  #|
def choose_x_tick_spacing(xmax):                                                  #|
    # Purpose of function:                                                        #|
    # Choose readable x-axis tick spacing automatically across short and long     #|
    # experimental time courses.                                                  #|
    if xmax > 1000.0:                                                             #|
        return 300.0                                                              #|
    if xmax > 700.0:                                                              #|
        return 250.0                                                              #|
    if xmax > 500.0:                                                              #|
        return 150.0                                                              #|
    if xmax > 300.0:                                                              #|
        return 100.0                                                              #|
    if xmax > 150.0:                                                              #|
        return 50.0                                                               #|
    if xmax > 50.0:                                                               #|
        return 25.0                                                               #|
    if xmax > 20.0:                                                               #|
        return 10.0                                                               #|
    if xmax > 5.0:                                                                #|
        return 2.0                                                                #|
    return None                                                                   #|
                                                                                  #|
                                                                                  #|
def _resolve_path(path_value, base_dir):                                          #|
    # Resolve absolute paths as-is and relative paths against base_dir.           #|
    path = Path(path_value)                                                       #|
    if path.is_absolute():                                                        #|
        return path                                                               #|
    return (Path(base_dir) / path).resolve()                                      #|
                                                                                  #|
                                                                                  #|
def _infer_output_prefix(summary, summary_path, model_name):                      #|
    # Recover the optional output_prefix from summary metadata or its filename.   #|
    if "output_prefix" in summary and isinstance(summary["output_prefix"], str):  #|
        return summary["output_prefix"]                                           #|
    suffix = f"{model_name}_loo_summary.json"                                     #|
    if summary_path.name.endswith(suffix):                                        #|
        return summary_path.name[:-len(suffix)]                                   #|
    return ""                                                                     #|
#-----------------------------------------------------------------------------------


#------------------------------------------------------------------------------------------------
# 4) LOAD LOO SUMMARY, DATASETS, MODEL, AND FOLD FITS                                          #|
                                                                                               #|
def load_loo_context(summary_path, base_dir=BASE_DIR):                                         #|
    # Purpose of function:                                                                     #|
    # Load LOO summary metadata, per-fold configs and .npz fits, experimental                  #|
    # datasets, and the validated SBML ODE model into one context dictionary.                  #|
    import numpy as np                                                                         #|
    import Module1_helpers as c1h                                                              #|
                                                                                               #|
    summary_path = Path(summary_path).resolve()                                                #|
    if not summary_path.is_file():                                                             #|
        raise FileNotFoundError(f"LOO summary file not found:\n{summary_path}")                #|
                                                                                               #|
    summary = json.loads(summary_path.read_text(encoding="utf-8-sig"))                         #|
    model_name = str(summary["model_name"])                                                    #|
    model_file = _resolve_path(summary["model_file"], base_dir)                                #|
    condition_pool = list(summary["condition_pool"])                                           #|
    folds = list(summary["folds"])                                                             #|
                                                                                               #|
    if not folds:                                                                              #|
        raise ValueError(f"No LOO folds found in {summary_path}")                              #|
                                                                                               #|
    first_cfg_path = _resolve_path(folds[0]["config_file"], base_dir)                          #|
    if not first_cfg_path.is_file():                                                           #|
        raise FileNotFoundError(f"First LOO fold configuration not found:\n{first_cfg_path}")  #|
    first_cfg = json.loads(first_cfg_path.read_text(encoding="utf-8"))                         #|
                                                                                               #|
    figures_dir = _resolve_path(                                                               #|
        summary.get("figures_dir", first_cfg.get("figures_dir", "figures")),                   #|
        base_dir,                                                                              #|
    )                                                                                          #|
    figures_dir.mkdir(parents=True, exist_ok=True)                                             #|
    output_prefix = _infer_output_prefix(summary, summary_path, model_name)                    #|
#------------------------------------------------------------------------------------------------


    #----------------------------------------------------------------------------------------
    # Build all experimental datasets in the LOO pool and validate the SBML model once.    #|
    excel_file = _resolve_path(first_cfg["excel_file"], base_dir)                          #|
    excel_sheet = first_cfg["excel_sheet"]                                                 #|
    excel_data = c1h.load_excel_sheet(excel_file, excel_sheet, first_cfg)                  #|
                                                                                           #|
    all_datasets = {                                                                       #|
        cond: c1h.build_dataset(cond, excel_data, first_cfg)                               #|
        for cond in condition_pool                                                         #|
    }                                                                                      #|
                                                                                           #|
    generated_models_dir = _resolve_path(                                                  #|
        first_cfg.get("generated_models_dir", "generated_models"),                         #|
        base_dir,                                                                          #|
    )                                                                                      #|
    rr, _ = c1h.validate_and_load_model(                                                   #|
        model_file=model_file,                                                             #|
        model_name=model_name,                                                             #|
        config=first_cfg,                                                                  #|
        datasets=list(all_datasets.values()),                                              #|
        generated_models_dir=generated_models_dir,                                         #|
    )                                                                                      #|
                                                                                           #|
    model_fit_params, model_param_bounds = c1h.get_model_fit_setup(first_cfg, model_name)  #|
    fixed_parameters = c1h.get_model_fixed_parameters(first_cfg, model_name)               #|
    #----------------------------------------------------------------------------------------


    #-------------------------------------------------------------------------------------------------------
    # Read each fold's saved parameter vector and verify it matches its fold config.                      #|
    loo_data = []                                                                                         #|
    for fold_idx, fold in enumerate(folds, start=1):                                                      #|
        cfg_path = _resolve_path(fold["config_file"], base_dir)                                           #|
        if not cfg_path.is_file():                                                                        #|
            raise FileNotFoundError(f"LOO fold configuration not found:\n{cfg_path}")                     #|
        fold_cfg = json.loads(cfg_path.read_text(encoding="utf-8"))                                       #|
                                                                                                          #|
        fit_params, _ = c1h.get_model_fit_setup(fold_cfg, model_name)                                     #|
        fit_conds = list(fold["fit_conditions"])                                                          #|
        held_out = str(fold["held_out_condition"])                                                        #|
                                                                                                          #|
        npz_path = _resolve_path(fold["fit_results_file"], base_dir)                                      #|
        if not npz_path.is_file():                                                                        #|
            raise FileNotFoundError(f"LOO fold fit results not found:\n{npz_path}")                       #|
                                                                                                          #|
        with np.load(npz_path, allow_pickle=True) as npz_data:                                            #|
            best_x_loo = np.asarray(npz_data["best_x"], dtype=float)                                      #|
            if "fit_params" in npz_data:                                                                  #|
                saved_params = [str(p) for p in npz_data["fit_params"]]                                   #|
                if saved_params != fit_params:                                                            #|
                    raise ValueError(                                                                     #|
                        f"Parameter mismatch in {npz_path}: saved {saved_params} vs config {fit_params}"  #|
                    )                                                                                     #|
                                                                                                          #|
        if len(best_x_loo) != len(fit_params):                                                            #|
            raise ValueError(                                                                             #|
                f"Parameter-count mismatch in {npz_path}: "                                               #|
                f"best_x has {len(best_x_loo)} values, expected {len(fit_params)}."                       #|
            )                                                                                             #|
                                                                                                          #|
        loo_best_params = {                                                                               #|
            param_name: 10.0 ** float(best_x_loo[idx])                                                    #|
            for idx, param_name in enumerate(fit_params)                                                  #|
        }                                                                                                 #|
                                                                                                          #|
        loo_data.append({                                                                                 #|
            "fold_idx": int(fold.get("fold", fold_idx)),                                                  #|
            "held_out": held_out,                                                                         #|
            "fit_conds": fit_conds,                                                                       #|
            "best_params": loo_best_params,                                                               #|
        })                                                                                                #|
                                                                                                          #|
    return {                                                                                              #|
        "summary": summary,                                                                               #|
        "summary_path": summary_path,                                                                     #|
        "first_cfg": first_cfg,                                                                           #|
        "model_name": model_name,                                                                         #|
        "model_file": model_file,                                                                         #|
        "condition_pool": condition_pool,                                                                 #|
        "all_datasets": all_datasets,                                                                     #|
        "rr": rr,                                                                                         #|
        "fit_params": model_fit_params,                                                                   #|
        "param_bounds": model_param_bounds,                                                               #|
        "fixed_parameters": fixed_parameters,                                                             #|
        "loo_data": loo_data,                                                                             #|
        "figures_dir": figures_dir,                                                                       #|
        "output_prefix": output_prefix,                                                                   #|
        "time_units_per_min": float(first_cfg.get("model_time_units_per_minute", 60.0)),                  #|
        "rtol": float(first_cfg.get("rtol", 1e-6)),                                                       #|
        "atol": float(first_cfg.get("atol", 1e-6)),                                                       #|
        "max_reporter_nm": float(                                                                         #|
            first_cfg.get("max_reporter_nm", first_cfg.get("data_signal_multiplier", 500.0))              #|
        ),                                                                                                #|
    }                                                                                                     #|
    #-------------------------------------------------------------------------------------------------------


#--------------------------------------------------------------------------------------------
# 5) CUMULATIVE N x N LOO FIT / PREDICTION GRID FIGURE                                     #|
                                                                                           #|
def plot_loo_grid(context, title_override=None):                                           #|
    # Purpose of function:                                                                 #|
    # Generate and save the cumulative n x n LOO fit/prediction grid figure.               #|
    # Each row is one LOO fold; each column is one experimental condition.                 #|
    import matplotlib.pyplot as plt                                                        #|
    from matplotlib.lines import Line2D                                                    #|
    from matplotlib.ticker import MaxNLocator                                              #|
    import numpy as np                                                                     #|
    import Module1_helpers as c1h                                                          #|
                                                                                           #|
    condition_pool = context["condition_pool"]                                             #|
    loo_data = context["loo_data"]                                                         #|
    all_datasets = context["all_datasets"]                                                 #|
    rr = context["rr"]                                                                     #|
    fixed_parameters = context["fixed_parameters"]                                         #|
    first_cfg = context["first_cfg"]                                                       #|
    model_name = context["model_name"]                                                     #|
    output_prefix = context["output_prefix"]                                               #|
    figures_dir = context["figures_dir"]                                                   #|
                                                                                           #|
    nrows = len(loo_data)                                                                  #|
    ncols = len(condition_pool)                                                            #|
    fig_size = (max(6.5, 1.15 * ncols), max(6.5, 1.15 * nrows))                            #|
                                                                                           #|
    fig, axes = plt.subplots(                                                              #|
        nrows=nrows,                                                                       #|
        ncols=ncols,                                                                       #|
        figsize=fig_size,                                                                  #|
        sharex="col",                                                                      #|
        sharey=True,                                                                       #|
        squeeze=False,                                                                     #|
        constrained_layout=True,                                                           #|
    )                                                                                      #|
                                                                                           #|
    grid_title = (                                                                         #|
        title_override                                                                     #|
        or first_cfg.get("loo_grid_title")                                                 #|
        or f"LOO Validation: {model_name}"                                                 #|
    )                                                                                      #|
    fig.suptitle(grid_title, fontsize=10, fontweight="bold")                               #|
                                                                                           #|
    legend_handles = [                                                                     #|
        Line2D(                                                                            #|
            [0], [0],                                                                      #|
            marker="o",                                                                    #|
            linestyle="None",                                                              #|
            color="#4994c9",                                                               #|
            markersize=4,                                                                  #|
            label="Data",                                                                  #|
        ),                                                                                 #|
        Line2D([0], [0], color="black", linewidth=1.0, label="Fit"),                       #|
        Line2D([0], [0], color="red", linestyle="--", linewidth=1.2, label="Prediction"),  #|
    ]                                                                                      #|
    fig.legend(                                                                            #|
        handles=legend_handles,                                                            #|
        loc="lower center",                                                                #|
        ncol=3,                                                                            #|
        frameon=False,                                                                     #|
        fontsize=7,                                                                        #|
        bbox_to_anchor=(0.5, -0.035),                                                      #|
    )                                                                                      #|
#--------------------------------------------------------------------------------------------


    #-------------------------------------------------------------------------------------
    # Simulate and plot every (fold, condition) panel, highlighting the held-out cell.  #|
    observed_y_max = 0.0                                                                #|
    for row_idx, fold in enumerate(loo_data):                                           #|
        held_out_cond = fold["held_out"]                                                #|
        loo_params = fold["best_params"]                                                #|
                                                                                        #|
        for col_idx, cond_name in enumerate(condition_pool):                            #|
            ax = axes[row_idx, col_idx]                                                 #|
            d = all_datasets[cond_name]                                                 #|
                                                                                        #|
            x_sim = c1h.predict(                                                        #|
                rr=rr,                                                                  #|
                dataset=d,                                                              #|
                params=loo_params,                                                      #|
                fixed_parameters=fixed_parameters,                                      #|
                model_time_units_per_minute=context["time_units_per_min"],              #|
                rtol=context["rtol"],                                                   #|
                atol=context["atol"],                                                   #|
            )                                                                           #|
                                                                                        #|
            observed_y_max = max(observed_y_max, float(np.nanmax(d["x_exp"])))          #|
                                                                                        #|
            ax.scatter(                                                                 #|
                d["t_exp"],                                                             #|
                d["x_exp"],                                                             #|
                s=3,                                                                    #|
                color="#4994c9",                                                        #|
                alpha=0.8,                                                              #|
                zorder=2,                                                               #|
            )                                                                           #|
                                                                                        #|
            if cond_name == held_out_cond:                                              #|
                ax.plot(                                                                #|
                    d["t_exp"],                                                         #|
                    x_sim,                                                              #|
                    "--",                                                               #|
                    color="red",                                                        #|
                    linewidth=1.2,                                                      #|
                    zorder=3,                                                           #|
                )                                                                       #|
                ax.set_facecolor("#fff5f5")                                             #|
            else:                                                                       #|
                ax.plot(                                                                #|
                    d["t_exp"],                                                         #|
                    x_sim,                                                              #|
                    "-",                                                                #|
                    color="black",                                                      #|
                    linewidth=1.2,                                                      #|
                    zorder=3,                                                           #|
                )                                                                       #|
                                                                                        #|
            ax.tick_params(axis="both", which="major", labelsize=6, length=2, pad=2)    #|
            for spine in ax.spines.values():                                            #|
                spine.set_linewidth(0.6)                                                #|
                                                                                        #|
            if row_idx == 0:                                                            #|
                ax.set_title(cond_name, fontsize=6.5, fontweight="bold", pad=2)         #|
    #-------------------------------------------------------------------------------------


    #----------------------------------------------------------------------------------------
    # Y-axis limits and ticks (uses explicit overrides, 500 nM default, or auto scaling).  #|
    max_rep = context["max_reporter_nm"]                                                   #|
    custom_ylim = first_cfg.get("loo_grid_ylim")                                           #|
    custom_yticks = first_cfg.get("loo_grid_yticks")                                       #|
    if custom_ylim is not None:                                                            #|
        ylim = (float(custom_ylim[0]), float(custom_ylim[1]))                              #|
    elif abs(max_rep - 500.0) < 1e-6 and observed_y_max <= 510.0:                          #|
        ylim = (0.0, 510.0)                                                                #|
    else:                                                                                  #|
        ylim = (0.0, max(observed_y_max, max_rep) * 1.05)                                  #|
                                                                                           #|
    for ax in axes.flat:                                                                   #|
        ax.set_ylim(*ylim)                                                                 #|
        if custom_yticks is not None:                                                      #|
            ax.set_yticks([float(v) for v in custom_yticks])                               #|
        elif ylim == (0.0, 510.0):                                                         #|
            ax.set_yticks([0, 100, 300, 500])                                              #|
        else:                                                                              #|
            ax.yaxis.set_major_locator(MaxNLocator(nbins=4))                               #|
                                                                                           #|
    # X-axis limits and adaptive ticks shared vertically per column.                       #|
    for col_idx, cond_name in enumerate(condition_pool):                                   #|
        d = all_datasets[cond_name]                                                        #|
        xmax = float(np.max(d["t_exp"]))                                                   #|
        ax = axes[-1, col_idx]                                                             #|
        ax.set_xlim(0.0, xmax)                                                             #|
                                                                                           #|
        tick_spacing = choose_x_tick_spacing(xmax)                                         #|
        if tick_spacing is not None:                                                       #|
            last_tick = math.floor(xmax / tick_spacing) * tick_spacing                     #|
            xticks = np.arange(0.0, last_tick + 0.5 * tick_spacing, tick_spacing)          #|
            ax.set_xticks(xticks)                                                          #|
        else:                                                                              #|
            ax.xaxis.set_major_locator(MaxNLocator(nbins=4))                               #|
                                                                                           #|
    observable_label = str(first_cfg.get("observable_label", "Reacted reporter (nM)"))     #|
    fig.supxlabel("Time (min)", fontsize=8, fontweight="bold")                             #|
    fig.supylabel(observable_label, fontsize=8, fontweight="bold")                         #|
                                                                                           #|
    out_path = figures_dir / f"{output_prefix}{model_name}_loo_grid.png"                   #|
    fig.savefig(out_path, dpi=300, bbox_inches="tight", pad_inches=0.05)                   #|
    plt.close(fig)                                                                         #|
    print(f"Saved {nrows}x{ncols} LOO grid figure: {out_path}")                            #|
    return out_path                                                                        #|
    #----------------------------------------------------------------------------------------


#-----------------------------------------------------------------------------------------------
# 6) OVERLAID LOO 1D COST LANDSCAPE FIGURE                                                    #|
                                                                                              #|
def plot_loo_cost_overlay(                                                                    #|
    context,                                                                                  #|
    title_override=None,                                                                      #|
    scan_params_override=None,                                                                #|
    excluded_params_override=None,                                                            #|
):                                                                                            #|
    # Purpose of function:                                                                    #|
    # Generate and save the cumulative LOO 1D cost landscape overlay figure.                  #|
    # For each scanned parameter, overlays the delta normalized SSE curve from                #|
    # every LOO fold on a shared scan grid with the fitting bounds shaded.                    #|
    import matplotlib.pyplot as plt                                                           #|
    import numpy as np                                                                        #|
    import Module1_helpers as c1h                                                             #|
                                                                                              #|
    first_cfg = context["first_cfg"]                                                          #|
    model_name = context["model_name"]                                                        #|
    output_prefix = context["output_prefix"]                                                  #|
    figures_dir = context["figures_dir"]                                                      #|
    all_datasets = context["all_datasets"]                                                    #|
    loo_data = context["loo_data"]                                                            #|
    rr = context["rr"]                                                                        #|
    fixed_parameters = context["fixed_parameters"]                                            #|
    param_bounds = context["param_bounds"]                                                    #|
    available_fit_params = list(context["fit_params"])                                        #|
                                                                                              #|
    # Determine which fitted parameters to include and exclude from the scan.                 #|
    scan_requested = (                                                                        #|
        list(scan_params_override)                                                            #|
        if scan_params_override is not None                                                   #|
        else first_cfg.get("loo_cost_scan_params", None)                                      #|
    )                                                                                         #|
    if scan_requested is None:                                                                #|
        candidate_params = list(available_fit_params)                                         #|
    else:                                                                                     #|
        candidate_params = [str(p) for p in scan_requested]                                   #|
        unknown = [p for p in candidate_params if p not in available_fit_params]              #|
        if unknown:                                                                           #|
            raise ValueError(                                                                 #|
                f"Requested scan parameters are not in fitted parameters for {model_name}: "  #|
                f"{unknown}. Available: {available_fit_params}"                               #|
            )                                                                                 #|
                                                                                              #|
    excluded = list(first_cfg.get("loo_cost_excluded_params", []) or [])                      #|
    if excluded_params_override:                                                              #|
        excluded.extend(str(p) for p in excluded_params_override)                             #|
    excluded_set = set(excluded)                                                              #|
                                                                                              #|
    scan_params = [p for p in candidate_params if p not in excluded_set]                      #|
    if not scan_params:                                                                       #|
        raise ValueError(                                                                     #|
            "No parameters remain to scan after applying loo_cost_scan_params "               #|
            "and loo_cost_excluded_params."                                                   #|
        )                                                                                     #|
                                                                                              #|
    scan_settings = c1h.read_cost_scan_settings(first_cfg)                                    #|
#-----------------------------------------------------------------------------------------------


    #------------------------------------------------------------------------------------
    # Configure panel layout, title, and per-fold colour palette.                      #|
    max_ncols = 3                                                                      #|
    panel_width = 4.5                                                                  #|
    panel_height = 3.4                                                                 #|
    n_params = len(scan_params)                                                        #|
    ncols = min(max_ncols, n_params)                                                   #|
    nrows = math.ceil(n_params / ncols)                                                #|
    fig_width = panel_width * ncols                                                    #|
    fig_height = panel_height * nrows + 1.6                                            #|
                                                                                       #|
    fig, axes = plt.subplots(                                                          #|
        nrows=nrows,                                                                   #|
        ncols=ncols,                                                                   #|
        figsize=(fig_width, fig_height),                                               #|
        squeeze=False,                                                                 #|
        constrained_layout=False,                                                      #|
    )                                                                                  #|
                                                                                       #|
    overlay_title = (                                                                  #|
        title_override                                                                 #|
        or first_cfg.get("loo_cost_overlay_title")                                     #|
        or f"LOO Cost Landscapes: {model_name}"                                        #|
    )                                                                                  #|
    fig.suptitle(overlay_title, fontsize=12, fontweight="bold", y=0.97)                #|
                                                                                       #|
    axes_flat = axes.ravel()                                                           #|
    if len(loo_data) <= 10:                                                            #|
        cmap = plt.get_cmap("tab10")                                                   #|
        colours = [cmap(i) for i in range(len(loo_data))]                              #|
    else:                                                                              #|
        cmap = plt.get_cmap("tab20")                                                   #|
        colours = [cmap(i % 20) for i in range(len(loo_data))]                         #|
                                                                                       #|
    # Evaluate and overlay the 1D cost curve for each parameter across all LOO folds.  #|
    for ax_idx, parameter in enumerate(scan_params):                                   #|
        ax = axes_flat[ax_idx]                                                         #|
        best_fit_values = [fold["best_params"][parameter] for fold in loo_data]        #|
        parameter_values, use_log_x = c1h.build_1d_scan_grid(                          #|
            parameter, best_fit_values, scan_settings                                  #|
        )                                                                              #|
                                                                                       #|
        if parameter in param_bounds:                                                  #|
            lower_bound, upper_bound = param_bounds[parameter]                         #|
            ax.axvspan(                                                                #|
                lower_bound,                                                           #|
                upper_bound,                                                           #|
                alpha=0.15,                                                            #|
                color="grey",                                                          #|
                label="Fit bounds",                                                    #|
                zorder=1,                                                              #|
            )                                                                          #|
                                                                                       #|
        for loo_idx, fold in enumerate(loo_data):                                      #|
            fit_datasets = [all_datasets[cond] for cond in fold["fit_conds"]]          #|
            cost_vals, delta_cost = c1h.evaluate_1d_cost_curve(                        #|
                rr=rr,                                                                 #|
                dataset_list=fit_datasets,                                             #|
                base_params=fold["best_params"],                                       #|
                fixed_parameters=fixed_parameters,                                     #|
                param_name=parameter,                                                  #|
                param_values=parameter_values,                                         #|
                model_time_units_per_minute=context["time_units_per_min"],             #|
                rtol=context["rtol"],                                                  #|
                atol=context["atol"],                                                  #|
            )                                                                          #|
            if np.all(np.isnan(cost_vals)):                                            #|
                print(                                                                 #|
                    f"Warning: all costs are NaN for parameter '{parameter}', "        #|
                    f"LOO fold {fold['fold_idx']} ({fold['held_out']})."               #|
                )                                                                      #|
                                                                                       #|
            legend_label = f"Held out: {fold['held_out']}"                             #|
            if use_log_x:                                                              #|
                ax.semilogx(                                                           #|
                    parameter_values,                                                  #|
                    delta_cost,                                                        #|
                    linewidth=1.5,                                                     #|
                    color=colours[loo_idx],                                            #|
                    alpha=0.85,                                                        #|
                    label=legend_label,                                                #|
                    zorder=3,                                                          #|
                )                                                                      #|
            else:                                                                      #|
                ax.plot(                                                               #|
                    parameter_values,                                                  #|
                    delta_cost,                                                        #|
                    linewidth=1.5,                                                     #|
                    color=colours[loo_idx],                                            #|
                    alpha=0.85,                                                        #|
                    label=legend_label,                                                #|
                    zorder=3,                                                          #|
                )                                                                      #|
                                                                                       #|
        ax.set_xlabel(parameter, fontweight="bold")                                    #|
        ax.set_ylabel(r"$\Delta$ Cost")                                                #|
        ax.set_title(f"Cost curve: {parameter}", fontsize=10)                          #|
        ax.grid(True, alpha=0.5)                                                       #|
    #------------------------------------------------------------------------------------


    #----------------------------------------------------------------------------------------------
    # Hide unused subplot slots, assemble a single shared legend, and save the figure.           #|
    for unused_ax in axes_flat[n_params:]:                                                       #|
        unused_ax.set_visible(False)                                                             #|
                                                                                                 #|
    legend_entries = {}                                                                          #|
    for ax in axes_flat[:n_params]:                                                              #|
        handles, labels = ax.get_legend_handles_labels()                                         #|
        for handle, label in zip(handles, labels):                                               #|
            if label and label not in legend_entries:                                            #|
                legend_entries[label] = handle                                                   #|
                                                                                                 #|
    legend_labels = list(legend_entries.keys())                                                  #|
    legend_handles = [legend_entries[label] for label in legend_labels]                          #|
                                                                                                 #|
    fig.subplots_adjust(left=0.08, right=0.95, top=0.88, bottom=0.15, hspace=0.35, wspace=0.28)  #|
    fig.legend(                                                                                  #|
        legend_handles,                                                                          #|
        legend_labels,                                                                           #|
        loc="lower center",                                                                      #|
        ncol=min(4, max(1, len(legend_labels))),                                                 #|
        bbox_to_anchor=(0.5, 0.03),                                                              #|
        frameon=False,                                                                           #|
        fontsize=9,                                                                              #|
        columnspacing=2.0,                                                                       #|
        handletextpad=0.6,                                                                       #|
    )                                                                                            #|
                                                                                                 #|
    out_path = figures_dir / f"{output_prefix}{model_name}_loo_cost_overlay.png"                 #|
    fig.savefig(out_path, dpi=300, bbox_inches="tight")                                          #|
    plt.close(fig)                                                                               #|
    print(f"Saved LOO cost overlay figure: {out_path}")                                          #|
    return out_path                                                                              #|
    #----------------------------------------------------------------------------------------------


#--------------------------------------------------------------------------------------------
# 7) WORKFLOW ENTRY POINTS                                                                 #|
                                                                                           #|
def generate_loo_plots(                                                                    #|
    summary_path,                                                                          #|
    base_dir=BASE_DIR,                                                                     #|
    grid_only=False,                                                                       #|
    cost_only=False,                                                                       #|
    title_grid=None,                                                                       #|
    title_cost=None,                                                                       #|
    scan_params=None,                                                                      #|
    excluded_params=None,                                                                  #|
):                                                                                         #|
    # Purpose of function:                                                                 #|
    # Load the LOO context once and generate whichever cumulative LOO figures              #|
    # are requested by the CLI flags or the fold fitting configuration.                    #|
    context = load_loo_context(summary_path, base_dir=base_dir)                            #|
    first_cfg = context["first_cfg"]                                                       #|
                                                                                           #|
    run_grid = (                                                                           #|
        True if grid_only                                                                  #|
        else (False if cost_only else bool(first_cfg.get("save_loo_grid_plot", True)))     #|
    )                                                                                      #|
    run_cost = (                                                                           #|
        True if cost_only                                                                  #|
        else (False if grid_only else bool(first_cfg.get("save_loo_cost_overlay", True)))  #|
    )                                                                                      #|
                                                                                           #|
    outputs = {}                                                                           #|
    if run_grid:                                                                           #|
        outputs["loo_grid_figure"] = plot_loo_grid(context, title_override=title_grid)     #|
    if run_cost:                                                                           #|
        outputs["loo_cost_overlay_figure"] = plot_loo_cost_overlay(                        #|
            context,                                                                       #|
            title_override=title_cost,                                                     #|
            scan_params_override=scan_params,                                              #|
            excluded_params_override=excluded_params,                                      #|
        )                                                                                  #|
    return outputs                                                                         #|
                                                                                           #|
                                                                                           #|
def main(argv=None):                                                                       #|
    args = read_command_line(BASE_DIR, argv=argv)                                          #|
    generate_loo_plots(                                                                    #|
        summary_path=args.loo_summary,                                                     #|
        base_dir=BASE_DIR,                                                                 #|
        grid_only=args.grid_only,                                                          #|
        cost_only=args.cost_only,                                                          #|
        title_grid=args.title_grid,                                                        #|
        title_cost=args.title_cost,                                                        #|
        scan_params=args.scan_param,                                                       #|
        excluded_params=args.exclude_param,                                                #|
    )                                                                                      #|
                                                                                           #|
                                                                                           #|
if __name__ == "__main__":                                                                 #|
    main()                                                                                 #|
#--------------------------------------------------------------------------------------------
