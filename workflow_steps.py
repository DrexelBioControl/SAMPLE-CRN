#---------------------------
# WORKFLOW STEPS
#---------------------------
# Input:  Module 1/2 scripts, settings and a new or previously selected model.
# Output: Logs and LOO results in the shared results folder.
#
# Runs each script using the same Python environment as the launcher.
# In load mode, reads the existing model and fit without copying them.
# For LOO, refits the selected model after withholding one condition.
# Each fold has its own filename prefix; the identification fit stays intact.
#---------------------------


#------------------------------------------------------------------------------
import copy                                                                   #|
import csv                                                                    #|
import json                                                                   #|
import math                                                                   #|
import os                                                                     #|
from pathlib import Path                                                      #|
import subprocess                                                             #|
import sys                                                                    #|
                                                                              #|
# The shared model-selection record lookup, also used by Module 2.            #|
from selection_record import read_selection_record, resolve_selection_files   #|
#------------------------------------------------------------------------------


#---------------------------------------------------------------------------------------------
# 1) Finds the files from a previous model identification.                                   #|
                                                                                             #|
# The lookup itself lives in selection_record.py, so that RUNME and Module 2                 #|
# resolve the same record to the same files. This section only turns what the                #|
# user typed into the record to read.                                                        #|
                                                                                             #|
# Reads a previous selection and locates its saved model and fitted parameters.              #|
def read_previous_identification(project_dir, results_folder):                               #|
    # Start every relative path from the project folder.                                     #|
    project_dir = Path(project_dir).resolve()                                                #|
    entered_path = Path(results_folder).expanduser()                                         #|
    if not entered_path.is_absolute():                                                       #|
        entered_path = project_dir / entered_path                                            #|
    entered_path = entered_path.resolve()                                                    #|
                                                                                             #|
    # Accepts the selection JSON itself, or the results folder holding it.                   #|
    if entered_path.is_file():                                                               #|
        selection_file = entered_path                                                        #|
    else:                                                                                    #|
        selection_file = entered_path / "selected_model.json"                                #|
    # Stop here rather than look elsewhere for a same-named record.                          #|
    if not selection_file.is_file():                                                         #|
        raise ValueError(f"Cannot find selected_model.json in the previous results: {entered_path}")#|
                                                                                             #|
    # Read the record and check that it can be used.                                         #|
    selected = read_selection_record(selection_file)                                         #|
    # Find the SBML, the fitted results and the parameter CSV it points at.                  #|
    found = resolve_selection_files(selection_file, selected, project_dir)                   #|
                                                                                             #|
    # Hand back the record together with the three files it points at.                       #|
    return {                                                                                 #|
        "selection_file": selection_file.resolve(),                                          #|
        "selected": selected,                                                                #|
        "model_file": found["model_file"],                                                   #|
        "fit_file": found["fit_file"],                                                       #|
        "parameters_file": found["parameters_file"],                                         #|
    }                                                                                        #|
#---------------------------------------------------------------------------------------------


#---------------------------------------------------------------------------------------------
# 1b) Chooses which fitting settings file to use.                                            #|
#                                                                                            #|
# RUNME asks this question before a run, and Module 1 asks it when it is started             #|
# on its own without --config. Both ask it the same way from here, so the two                #|
# cannot come to accept different files.                                                     #|
                                                                                             #|
# Lists the fitting JSONs in configs/ and lets the user pick one or enter a path.            #|
def choose_fit_config(project_dir):                                                          #|
    configs_dir = Path(project_dir) / "configs"                                              #|
    # A fitting JSON is one carrying all four of these keys; a prediction JSON               #|
    # does not, which is how the two are told apart.                                         #|
    required = ("excel_file", "models_dir", "all_conditions", "conditions")                  #|
                                                                                             #|
    # Scan configs/*.json for files that look like Module 1 fitting configs.                 #|
    fit_configs = []                                                                         #|
    for path in sorted(configs_dir.glob("*.json"), key=lambda p: p.name.lower()):            #|
        # A file that cannot be read as JSON is simply not offered.                          #|
        try:                                                                                 #|
            settings = json.loads(path.read_text(encoding="utf-8"))                          #|
        except (OSError, ValueError):                                                        #|
            continue                                                                         #|
        if isinstance(settings, dict) and all(key in settings for key in required):          #|
            fit_configs.append(path)                                                         #|
                                                                                             #|
    # Show the numbered menu, or say that configs/ holds none.                               #|
    print("\nAvailable fitting settings in " + str(configs_dir) + ":")                       #|
    if fit_configs:                                                                          #|
        for index, path in enumerate(fit_configs, 1):                                        #|
            print("  {}. {}".format(index, path.name))                                       #|
        prompt = "Fitting settings filename, number, or path: "                              #|
    else:                                                                                    #|
        print("  (No fitting JSON files found directly in configs/)")                        #|
        prompt = "Fitting settings filename or path: "                                       #|
                                                                                             #|
    # Keep asking until an answer names a usable fitting JSON.                               #|
    while True:                                                                              #|
        answer = input(prompt).strip().strip('"').strip("'")                                 #|
                                                                                             #|
        # An empty answer is not a choice, so ask again.                                     #|
        if not answer:                                                                       #|
            print("Please enter a fitting JSON filename, number, or path.")                  #|
            continue                                                                         #|
                                                                                             #|
        # Match against a menu number, full filename, or filename stem from the list.        #|
        for index, path in enumerate(fit_configs, 1):                                        #|
            if answer.lower() in (str(index), path.name.lower(), path.stem.lower()):         #|
                return path.resolve()                                                        #|
                                                                                             #|
        # Otherwise treat the answer as a filename in configs/ or a path of its own.         #|
        filename = Path(answer).expanduser()                                                 #|
        # A bare name is taken to mean a .json in configs/.                                  #|
        if not filename.suffix:                                                              #|
            filename = filename.with_suffix(".json")                                         #|
        if filename.parent == Path("."):                                                     #|
            filename = Path("configs") / filename                                            #|
        fit_file = (Path(project_dir) / filename).resolve()                                  #|
                                                                                             #|
        # Read the JSON and confirm it is a fitting config, not a prediction one.            #|
        try:                                                                                 #|
            settings = json.loads(fit_file.read_text(encoding="utf-8"))                      #|
            if not isinstance(settings, dict) or any(key not in settings for key in required):#|
                raise ValueError("Choose a fitting JSON containing: " + ", ".join(required)) #|
        except (OSError, ValueError) as error:                                               #|
            print("Cannot use that settings file: " + str(error))                            #|
            continue                                                                         #|
                                                                                             #|
        return fit_file                                                                      #|
#---------------------------------------------------------------------------------------------


#----------------------------------------------------------------------------------------------------
# 2) Runs a script and reads its saved results.                                                     #|
                                                                                                    #|
# Runs one workflow step and keeps its detailed messages in a log.                                  #|
def run_script(project_dir, script_name, config_file, log_file, extra_args=None):                   #|
    project_dir = Path(project_dir).resolve()                                                       #|
    config_file = (project_dir / config_file).resolve()                                             #|
    log_file = (project_dir / log_file).resolve()                                                   #|
    log_file.parent.mkdir(parents=True, exist_ok=True)                                              #|
                                                                                                    #|
    command = [sys.executable, "-u", str(project_dir / script_name), "--config", str(config_file)]  #|
    if extra_args:                                                                                  #|
        command.extend(str(value) for value in extra_args)                                          #|
                                                                                                    #|
    # Saves plots without opening windows that would pause the workflow.                            #|
    environment = os.environ.copy()                                                                 #|
    environment["MPLBACKEND"] = "Agg"                                                               #|
    environment["PYTHONIOENCODING"] = "utf-8"                                                       #|
    environment["PYTHONUNBUFFERED"] = "1"                                                           #|
    print(f"  Log file: {log_file}", flush=True)                                                    #|
    try:                                                                                            #|
        with log_file.open("w", encoding="utf-8") as log:                                           #|
            process = subprocess.Popen(                                                             #|
                command, cwd=str(project_dir), env=environment,                                     #|
                stdout=subprocess.PIPE, stderr=subprocess.STDOUT,                                   #|
                text=True, encoding="utf-8", errors="replace", bufsize=1,                           #|
            )                                                                                       #|
            try:                                                                                    #|
                # Stream every line live to both the terminal and the log file.                     #|
                assert process.stdout is not None                                                   #|
                for line in process.stdout:                                                         #|
                    log.write(line)                                                                 #|
                    log.flush()                                                                     #|
                    try:                                                                            #|
                        sys.stdout.write(line)                                                      #|
                    except UnicodeEncodeError:                                                      #|
                        enc = sys.stdout.encoding or "ascii"                                        #|
                        sys.stdout.write(line.encode(enc, errors="replace").decode(enc))            #|
                    sys.stdout.flush()                                                              #|
                return_code = process.wait()                                                        #|
            except KeyboardInterrupt:                                                               #|
                process.terminate()                                                                 #|
                process.wait()                                                                      #|
                raise                                                                               #|
            if return_code != 0:                                                                    #|
                raise subprocess.CalledProcessError(return_code, command)                           #|
    except (subprocess.CalledProcessError, OSError) as error:                                       #|
        raise RuntimeError(                                                                         #|
            f"{script_name} did not complete. See the log:\n{log_file}\n{error}"                    #|
        ) from error                                                                                #|
#----------------------------------------------------------------------------------------------------


#------------------------------------------------------------------------------------
# Reads a saved error table and explains missing or incomplete results.             #|
def read_result_rows(filename):                                                     #|
    try:                                                                            #|
        with Path(filename).open("r", encoding="utf-8-sig", newline="") as handle:  #|
            return list(csv.DictReader(handle))                                     #|
    except (OSError, csv.Error) as error:                                           #|
        raise RuntimeError(f"Cannot read workflow results: {filename}") from error  #|
#------------------------------------------------------------------------------------


#-----------------------------------------------------------------------------------
# Requires a usable error value before reporting a fold as completed.              #|
def read_error(row, name, filename):                                               #|
    try:                                                                           #|
        value = float(row[name])                                                   #|
    except (KeyError, TypeError, ValueError) as error:                             #|
        raise RuntimeError(f"Missing or invalid {name} in {filename}") from error  #|
    if not math.isfinite(value) or value < 0:                                      #|
        raise RuntimeError(f"Non-finite or negative {name} in {filename}")         #|
    return value                                                                   #|
#-----------------------------------------------------------------------------------


#--------------------------------------------------------------------------------------------------------------------------------------------
# 3) Refits the selected model with one condition omitted each time.                                                                        #|
                                                                                                                                            #|
def run_leave_one_out(project_dir, fit_config, condition_names, model_file, model_name=None):                                               #|
    project_dir = Path(project_dir).resolve()                                                                                               #|
    model_file = (project_dir / model_file).resolve()                                                                                       #|
    model_name = model_name or model_file.stem                                                                                              #|
    results_dir = (project_dir / fit_config.get("results_dir", "results")).resolve()                                                        #|
    figures_dir = (project_dir / fit_config.get("figures_dir", "figures")).resolve()                                                        #|
    base_prefix = fit_config.get("output_prefix", "")                                                                                       #|
    condition_names = list(condition_names)                                                                                                 #|
                                                                                                                                            #|
    # Checks the chosen pool before creating any fold files.                                                                                #|
    if (                                                                                                                                    #|
        len(condition_names) < 2                                                                                                            #|
        or any(not isinstance(name, str) or not name for name in condition_names)                                                           #|
        or len(set(condition_names)) != len(condition_names)                                                                                #|
    ):                                                                                                                                      #|
        raise ValueError("LOO requires at least two distinct condition names.")                                                             #|
    configured_names = fit_config.get("all_conditions", [])                                                                                 #|
    condition_settings = fit_config.get("conditions", {})                                                                                   #|
    for name in condition_names:                                                                                                            #|
        if name not in configured_names or name not in condition_settings:                                                                  #|
            raise ValueError(f"LOO condition {name!r} is missing from the fitting settings.")                                               #|
    if not model_file.is_file():                                                                                                            #|
        raise ValueError(f"The selected model file does not exist: {model_file}")                                                           #|
    for label, value in (("model_name", model_name), ("output_prefix", base_prefix)):                                                       #|
        if not isinstance(value, str) or ".." in value or any(character in value for character in '\\/:*?"<>|\x00'):                        #|
            raise ValueError(f"The {label} must be a simple filename label.")                                                               #|
                                                                                                                                            #|
    # Clears the old summary; a new one is written only after all folds succeed.                                                            #|
    results_dir.mkdir(parents=True, exist_ok=True)                                                                                          #|
    summary_csv = results_dir / f"{base_prefix}{model_name}_loo_summary.csv"                                                                #|
    summary_json = summary_csv.with_suffix(".json")                                                                                         #|
    for path in (summary_csv, summary_json):                                                                                                #|
        if path.is_file():                                                                                                                  #|
            path.unlink()                                                                                                                   #|
                                                                                                                                            #|
    rows = []                                                                                                                               #|
    for index, held_out in enumerate(condition_names, start=1):                                                                             #|
        print(f"LOO fold {index}/{len(condition_names)}: withholds {held_out}.", flush=True)                                                #|
        fold_prefix = f"{base_prefix}loo_{index:02d}_"                                                                                      #|
        config_file = results_dir / f"{fold_prefix}fitting_settings.json"                                                                   #|
        errors_file = results_dir / f"{fold_prefix}{model_name}_held_out_rmse.csv"                                                          #|
        comparison_file = results_dir / f"{fold_prefix}fit_scores.csv"                                                                      #|
        fit_file = results_dir / f"{fold_prefix}{model_name}_fit.npz"                                                                       #|
                                                                                                                                            #|
        # Keeps the Excel file intact; only the fitting condition list changes.                                                             #|
        fold_config = copy.deepcopy(fit_config)                                                                                             #|
        fitted_names = [name for name in condition_names if name != held_out]                                                               #|
        fold_config["fit_conditions"] = fitted_names                                                                                        #|
        fold_config["all_conditions"] = condition_names.copy()                                                                              #|
        fold_config["results_dir"] = str(results_dir)                                                                                       #|
        fold_config["figures_dir"] = str(figures_dir)                                                                                       #|
        fold_config["output_prefix"] = fold_prefix                                                                                          #|
        fold_config["save_model_selection"] = False                                                                                         #|
        # Individual per-fold 1D cost scans are off by default during LOO; enable via save_loo_fold_cost_landscapes.                        #|
        fold_config["save_cost_landscapes"] = bool(fit_config.get("save_loo_fold_cost_landscapes", False))                                  #|
        config_file.write_text(json.dumps(fold_config, indent=2) + "\n", encoding="utf-8")                                                  #|
                                                                                                                                            #|
        # Removes old fold tables so a missing new result cannot look successful.                                                           #|
        for path in (errors_file, comparison_file, fit_file):                                                                               #|
            if path.is_file():                                                                                                              #|
                path.unlink()                                                                                                               #|
                                                                                                                                            #|
        # Forces a fresh fit of this one model using only the remaining conditions.                                                         #|
        run_script(                                                                                                                         #|
            project_dir, "Module1_SelectionAndValidation.py",                                                                               #|
            config_file, results_dir / f"{fold_prefix}fit.log",                                                                             #|
            extra_args=["--mode", "fit", "--model", str(model_file), "--model-name", model_name],                                           #|
        )                                                                                                                                   #|
                                                                                                                                            #|
        # Confirms that the saved prediction belongs to this fold and this model.                                                           #|
        errors = read_result_rows(errors_file)                                                                                              #|
        if len(errors) != 1 or errors[0].get("condition") != held_out:                                                                      #|
            raise RuntimeError(f"Expected only held-out condition {held_out!r} in {errors_file}")                                           #|
        comparison = read_result_rows(comparison_file)                                                                                      #|
        if len(comparison) != 1 or comparison[0].get("model") != model_name:                                                                #|
            raise RuntimeError(f"Expected only selected model {model_name!r} in {comparison_file}")                                         #|
        if not fit_file.is_file():                                                                                                          #|
            raise RuntimeError(f"Cannot find the fitted parameters from this fold: {fit_file}")                                             #|
                                                                                                                                            #|
        # Records optimizer status separately from whether the script finished.                                                             #|
        success_text = str(comparison[0].get("optimizer_success", "")).strip().lower()                                                      #|
        optimizer_success = None                                                                                                            #|
        if success_text in ("true", "1"):                                                                                                   #|
            optimizer_success = True                                                                                                        #|
        elif success_text in ("false", "0"):                                                                                                #|
            optimizer_success = False                                                                                                       #|
        elif success_text:                                                                                                                  #|
            raise RuntimeError(f"Invalid optimizer_success in {comparison_file}")                                                           #|
                                                                                                                                            #|
        row = {                                                                                                                             #|
            "fold": index,                                                                                                                  #|
            "model": model_name,                                                                                                            #|
            "held_out_condition": held_out,                                                                                                 #|
            "fit_conditions": fitted_names,                                                                                                 #|
            "raw_rmse": read_error(errors[0], "raw_rmse", errors_file),                                                                     #|
            "normalized_rmse": read_error(errors[0], "normalized_rmse", errors_file),                                                       #|
            "training_normalized_rmse": read_error(comparison[0], "global_normalized_rmse", comparison_file),                               #|
            "optimizer_success": optimizer_success,                                                                                         #|
            "config_file": str(config_file),                                                                                                #|
            "results_dir": str(results_dir),                                                                                                #|
            "fit_results_file": str(fit_file),                                                                                              #|
        }                                                                                                                                   #|
        rows.append(row)                                                                                                                    #|
        status_note = " Optimizer did not report success." if optimizer_success is False else ""                                            #|
        print(f"  Held-out nRMSE = {row['normalized_rmse']:.6g}.{status_note}", flush=True)                                                 #|
                                                                                                                                            #|
    # Saves each held-out condition's score in the summary files.                                                                           #|
    with summary_csv.open("w", encoding="utf-8", newline="") as handle:                                                                     #|
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))                                                                           #|
        writer.writeheader()                                                                                                                #|
        for row in rows:                                                                                                                    #|
            writer.writerow(dict(row, fit_conditions=json.dumps(row["fit_conditions"])))                                                    #|
    summary = {                                                                                                                             #|
        "model_name": model_name,                                                                                                           #|
        "model_file": str(model_file),                                                                                                      #|
        "figures_dir": str(figures_dir),                                                                                                    #|
        "output_prefix": base_prefix,                                                                                                       #|
        "validation_scope": "Selected-model LOO: the model identity is fixed before these folds; model selection is not cross-validated.",  #|
        "condition_pool": condition_names,                                                                                                  #|
        "number_of_folds": len(rows),                                                                                                       #|
        "folds": rows,                                                                                                                      #|
    }                                                                                                                                       #|
    summary_json.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")                                        #|
    print(f"Saved LOO results: {summary_csv}", flush=True)                                                                                  #|
                                                                                                                                            #|
    save_loo_grid = bool(fit_config.get("save_loo_grid_plot", True))                                                                        #|
    save_loo_cost = bool(fit_config.get("save_loo_cost_overlay", True))                                                                     #|
    if save_loo_grid or save_loo_cost:                                                                                                      #|
        print("Generating cumulative LOO plots.", flush=True)                                                                               #|
        run_script(                                                                                                                         #|
            project_dir, "Module1_LOOCumulativePlots.py",                                                                                   #|
            summary_json, results_dir / f"{base_prefix}{model_name}_loo_plots.log",                                                         #|
        )                                                                                                                                   #|
        cumulative_plots = {}                                                                                                               #|
        if save_loo_grid:                                                                                                                   #|
            cumulative_plots["loo_grid_figure"] = str(figures_dir / f"{base_prefix}{model_name}_loo_grid.png")                              #|
        if save_loo_cost:                                                                                                                   #|
            cumulative_plots["loo_cost_overlay_figure"] = str(                                                                              #|
                figures_dir / f"{base_prefix}{model_name}_loo_cost_overlay.png"                                                             #|
            )                                                                                                                               #|
        summary["cumulative_plots"] = cumulative_plots                                                                                      #|
        summary_json.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")                                    #|
    return summary_csv                                                                                                                      #|
#--------------------------------------------------------------------------------------------------------------------------------------------
