# ============================================================
# SAMPLE-CRN LAUNCHER (RUNME.py)
# Fitting, optional leave-one-out (LOO) validation,
# and performance prediction
# ============================================================
# Input:
#   - Fitting JSON config (data, candidate models, bounds)
#   - Or a previous results folder when reusing a saved fit
#   - Optional prediction JSON config (metric & sweep settings)
#
# Output:
#   - figures/ : saved plots
#   - results/ : fitted parameters, summaries, settings, logs
#
# High-level flow:
#   1. Ask which fitting JSON to use, then whether to fit or load.
#   2. Ask whether to run LOO validation and performance prediction.
#   3. Run Module 1 (or load a previous fit), then optional LOO,
#      then optional Module 2 performance prediction.
#   4. Save outputs with fixed filenames (or an optional
#      output_prefix from the fitting JSON to keep runs separate).
#
# Note: This file only orchestrates prompts, paths, and subprocess
# calls. All ODE integration, fitting, and metric math stay in
# Module 1 and Module 2.
# ============================================================


# ============================================================
# 0) PACKAGES
# ============================================================

import argparse
import copy
import json
from pathlib import Path

from workflow_steps import (
    run_script,
    run_leave_one_out,
    read_previous_identification,
)


# ============================================================
# 1) FILE, JSON, AND PROMPT HELPERS
# ============================================================

# ------------------------------------------------------------
# Convert a project-relative (or absolute) filename into a
# resolved absolute Path anchored at the project folder.
# ------------------------------------------------------------
def project_path(project_dir, filename):
    """Return an absolute path, including when the filename is project-relative."""
    return (Path(project_dir) / filename).resolve()


# ------------------------------------------------------------
# Open a JSON file and return its contents as a Python object.
# ------------------------------------------------------------
def read_json(filename):
    with Path(filename).open('r', encoding='utf-8') as handle:
        return json.load(handle)


# ------------------------------------------------------------
# Write a Python dictionary/list to a nicely indented JSON
# file, creating parent folders automatically if needed.
# ------------------------------------------------------------
def save_json(filename, values):
    Path(filename).parent.mkdir(parents=True, exist_ok=True)
    Path(filename).write_text(json.dumps(values, indent=2), encoding='utf-8')


# ------------------------------------------------------------
# Ask a yes/no question in the terminal and repeat until the
# user enters yes/y, no/n, or presses Enter for the default.
# ------------------------------------------------------------
def ask_yes_no(question, default=False):
    """Keeps asking until the answer is yes or no."""
    default_text = 'yes' if default else 'no'

    while True:
        answer = input('{} [yes/no; default {}]: '.format(question, default_text)).strip().lower()

        # Pressing Enter accepts the displayed default
        if not answer:
            return default

        if answer in ('yes', 'y'):
            return True

        if answer in ('no', 'n'):
            return False

        print('Please type yes or no.')


# ------------------------------------------------------------
# Display a numbered list of candidate files and let the user
# pick one by number, full filename, filename without extension,
# or by pressing Enter to accept the default.
# ------------------------------------------------------------
def choose_file(question, files, default=None):
    """Accepts a listed filename, its name without the extension, or its number."""
    if not files:
        raise ValueError('No suitable files were found for: ' + question)

    # Fall back to the first file if the preferred default is not in the list
    default = default if default in files else files[0]

    # Print each available option with a 1-based menu number
    for index, path in enumerate(files, 1):
        print('  {}. {}'.format(index, path.name))

    while True:
        answer = input('{} [{}]: '.format(question, default.name)).strip().strip('"')

        # Pressing Enter accepts the default file
        if not answer:
            return default

        # Match against menu number, full filename, or filename stem
        for index, path in enumerate(files, 1):
            if answer.lower() in (str(index), path.name.lower(), path.stem.lower()):
                return path

        print('Please enter one of the listed filenames or numbers.')


# ------------------------------------------------------------
# Verify that the Excel data file, candidate SBML models (or
# a single selected model for LOO), and condition lists in the
# fitting JSON all exist and are consistent before running.
# ------------------------------------------------------------
def detect_inputs(project_dir, config, model_file=None):
    """Checks the workbook and lists the models Code 1 will fit."""

    # Confirm the experimental Excel workbook exists
    excel_file = project_path(project_dir, config['excel_file'])
    if not excel_file.is_file():
        raise FileNotFoundError('The configured Excel data file was not found: ' + str(excel_file))

    # In normal fit mode, discover every SBML file matching model_pattern
    if model_file is None:
        models_dir = project_path(project_dir, config['models_dir'])
        model_files = sorted(
            (path for path in models_dir.glob(config.get('model_pattern', '*.xml')) if path.is_file()),
            key=lambda path: path.name.lower(),
        )
        if not model_files:
            raise ValueError('No candidate models matched the fitting settings in: ' + str(models_dir))

    # In load mode with LOO, only the single previously selected SBML file is needed
    else:
        model_files = [Path(model_file)]
        if not model_files[0].is_file():
            raise FileNotFoundError('The saved model file was not found: ' + str(model_file))

    # Validate that all_conditions and fit_conditions are non-empty, unique, and defined
    all_conditions = config['all_conditions']
    fit_conditions = config.get('fit_conditions', all_conditions)

    for label, names in (('fit_conditions', fit_conditions), ('all_conditions', all_conditions)):
        if not names or len(names) != len(set(names)):
            raise ValueError(label + ' must contain a nonempty list of distinct conditions.')
        if any(name not in config['conditions'] for name in names):
            raise ValueError(label + ' contains a condition missing from the conditions settings.')

    # Every fitted condition must also belong to all_conditions
    if not set(fit_conditions).issubset(all_conditions):
        raise ValueError('Every fit condition must also appear in all_conditions.')

    # Print a quick summary of what was found
    print('\nData detected: ' + str(excel_file))
    if model_file is None:
        print('{} candidate models detected.'.format(len(model_files)))
    else:
        print('Selected model available for fresh LOO fits:')

    for path in model_files:
        print('  ' + path.name)

    print('{} conditions specified in the fitting JSON.'.format(len(all_conditions)))
    return model_files


# ============================================================
# 2) INTERACTIVE USER CHOICES
# ============================================================

# ------------------------------------------------------------
# Find all valid fitting JSON configs inside configs/, list
# them with numbers, and let the user pick by number, filename
# (with or without .json), or a custom relative/absolute path.
# ------------------------------------------------------------
def choose_fit_config(project_dir):
    """Lists fitting JSONs in configs/ and lets the user pick one or enter a path."""
    configs_dir = Path(project_dir) / 'configs'
    required = ('excel_file', 'models_dir', 'all_conditions', 'conditions')

    # Scan configs/*.json for files that look like Module 1 fitting configs
    fit_configs = []
    for path in sorted(configs_dir.glob('*.json'), key=lambda p: p.name.lower()):
        try:
            settings = read_json(path)
        except (OSError, ValueError):
            continue
        if isinstance(settings, dict) and all(key in settings for key in required):
            fit_configs.append(path)

    print('\nAvailable fitting settings in ' + str(configs_dir) + ':')
    if fit_configs:
        for index, path in enumerate(fit_configs, 1):
            print('  {}. {}'.format(index, path.name))
        prompt = 'Fitting settings filename, number, or path: '
    else:
        print('  (No fitting JSON files found directly in configs/)')
        prompt = 'Fitting settings filename or path: '

    while True:
        answer = input(prompt).strip().strip('"').strip("'")

        if not answer:
            print('Please enter a fitting JSON filename, number, or path.')
            continue

        # Match against a menu number, full filename, or filename stem from the list
        for index, path in enumerate(fit_configs, 1):
            if answer.lower() in (str(index), path.name.lower(), path.stem.lower()):
                return path

        # Otherwise treat the input as a filename in configs/ or a custom path
        filename = Path(answer).expanduser()
        if not filename.suffix:
            filename = filename.with_suffix('.json')
        if filename.parent == Path('.'):
            filename = Path('configs') / filename

        fit_file = project_path(project_dir, filename)

        # Read the JSON and confirm it is a fitting config (not a prediction config)
        try:
            settings = read_json(fit_file)
            if not isinstance(settings, dict) or any(key not in settings for key in required):
                raise ValueError('Choose a fitting JSON containing: ' + ', '.join(required))
        except (OSError, ValueError) as error:
            print('Cannot use that settings file: ' + str(error))
            continue

        return fit_file


# ------------------------------------------------------------
# Ask whether to run a fresh fit ('fit') or reuse a previously
# saved selected model and parameter fit ('load').
# ------------------------------------------------------------
def choose_mode():
    """Defaults to a new fit; load reuses the selected model and saved parameters."""
    while True:
        mode = input('\nModel identification mode [fit/load; default fit]: ').strip().lower()

        if mode in ('', 'fit'):
            return 'fit'

        if mode == 'load':
            return 'load'

        print('Please type fit or load.')


# ------------------------------------------------------------
# In load mode, ask for a previous results folder (or selection
# JSON) and verify that its saved model and fit .npz exist.
# ------------------------------------------------------------
def choose_previous_identification(project_dir):
    """Checks the previous results folder before accepting it."""
    print('Enter a saved selection JSON or its results folder. Older workflow run folders also work.')

    while True:
        folder = input('Previous results folder: ').strip().strip('"').strip("'")

        if not folder:
            print('Please enter the previous results folder.')
            continue

        # Locate selected_model.json, the archived SBML, and the fitted .npz
        try:
            previous = read_previous_identification(project_dir, Path(folder).expanduser())
        except (OSError, ValueError, KeyError) as error:
            print('Cannot use that folder: ' + str(error))
            continue

        print('Previous model: ' + previous['selected']['model_name'])
        return previous


# ------------------------------------------------------------
# Let the user choose a performance metric Python file from
# metrics/, then find and pick a matching prediction JSON in
# configs/ whose metric.definition_file points to that metric.
# ------------------------------------------------------------
def choose_prediction(project_dir):
    """Pairs a metric file with a run JSON that already points to that metric."""

    # List all non-template Python files in metrics/
    metrics_dir = Path(project_dir) / 'metrics'
    metrics = sorted(
        (
            path for path in metrics_dir.glob('*.py')
            if not path.name.startswith('_') and path.name != 'MetricTemplate.py'
        ),
        key=lambda path: path.name.lower(),
    )

    print('\nAvailable performance metrics:')
    metric_file = choose_file('Metric filename or number', metrics)

    # Scan configs/*.json to find every prediction JSON pointing to the chosen metric
    settings_files = []
    for path in sorted((Path(project_dir) / 'configs').glob('*.json')):
        try:
            settings = read_json(path)
        except (ValueError, OSError):
            continue

        metric = settings.get('metric', {}) if isinstance(settings, dict) else {}
        if isinstance(metric, dict) and metric.get('definition_file'):
            if project_path(project_dir, metric['definition_file']) == metric_file.resolve():
                settings_files.append(path)

    if not settings_files:
        raise ValueError(
            'No JSON in configs/ points to {}. Set metric.definition_file in your '
            'prediction settings to metrics/{}.'.format(metric_file.name, metric_file.name)
        )

    # Prompt the user to select among the matching prediction configs
    print('\nMatching prediction settings:')
    settings_file = choose_file('Prediction settings filename or number', settings_files)
    return settings_file


# ============================================================
# 3) PREPARE CONFIG SNAPSHOTS FOR MODULE 1 AND MODULE 2
# ============================================================

# ------------------------------------------------------------
# Build a normalized copy of the fitting JSON for Module 1:
#   - Fit all conditions in all_conditions (no held-out split)
#   - Resolve all input/output paths to absolute paths
#   - Validate output_prefix and enable saving selected_model.json
# ------------------------------------------------------------
def prepare_fit_config(project_dir, config):
    settings = copy.deepcopy(config)

    # Model identification fits the full dataset; LOO is handled separately later
    settings['fit_conditions'] = list(settings['all_conditions'])

    # Without a held-out condition, rank models by global training nRMSE
    if settings.get('selection_metric') == 'held_out_normalized_rmse':
        settings['selection_metric'] = 'global_normalized_rmse'

    # Convert input paths to absolute paths
    for key in ('excel_file', 'models_dir'):
        settings[key] = str(project_path(project_dir, settings[key]))

    # Convert output folder paths to absolute paths (using standard defaults)
    for key, default in (
        ('results_dir', 'results'),
        ('figures_dir', 'figures'),
        ('generated_models_dir', 'generated_models'),
    ):
        settings[key] = str(project_path(project_dir, settings.get(key, default)))

    # Validate optional filename prefix (e.g. "experiment_A_") to keep runs separate
    prefix = settings.get('output_prefix', '')
    if not isinstance(prefix, str) or any(
        ord(character) < 32 or character in '<>:"/\\|?*' for character in prefix
    ):
        raise ValueError('output_prefix must be a filename prefix, for example experiment_A_.')

    settings['output_prefix'] = prefix
    settings['save_model_selection'] = True
    return settings


# ------------------------------------------------------------
# Build a normalized copy of the prediction JSON for Module 2:
#   - Point selected_model_file to Module 1's selected (or loaded) record
#   - Resolve metric and custom property script paths
#   - Share the same output folders and output_prefix as Module 1
# ------------------------------------------------------------
def prepare_prediction_config(project_dir, config, selected_file, fit_settings):
    settings = copy.deepcopy(config)

    # Link Module 2 directly to the model selected/loaded in this workflow run
    settings['selected_model_file'] = str(selected_file)

    # Resolve the metric Python file and any custom property plugin paths
    settings['metric']['definition_file'] = str(
        project_path(project_dir, settings['metric']['definition_file'])
    )
    for definition in settings.get('property_definitions', {}).values():
        definition['definition_file'] = str(
            project_path(project_dir, definition['definition_file'])
        )

    # Keep prediction outputs in the same folders and prefix as fitting and LOO
    for key in ('results_dir', 'figures_dir', 'generated_models_dir', 'output_prefix'):
        settings[key] = fit_settings[key]

    # If a custom figure filename was set, place it inside figures_dir
    if settings.get('output_file'):
        filename = Path(settings['output_file']).name
        settings['output_file'] = str(Path(settings['figures_dir']) / filename)

    return settings


# ============================================================
# 4) EXECUTE WORKFLOW STEPS IN ORDER
# ============================================================

# ------------------------------------------------------------
# Run the complete requested workflow:
#   Step A: Model identification (Module 1 fit) or load previous fit
#   Step B: Optional automated LOO refits on the selected model
#   Step C: Optional performance prediction (Module 2)
# Records progress and errors in <prefix>workflow_summary.json.
# ------------------------------------------------------------
def execute_workflow(
    project_dir,
    fit_file,
    config,
    loo_conditions,
    prediction_file,
    mode='fit',
    previous_identification=None,
):
    """Fits or loads an identification, then runs fresh LOO and/or prediction."""

    # Sanity-check the requested mode and inputs
    if mode not in ('fit', 'load'):
        raise ValueError('Workflow mode must be fit or load.')
    if mode == 'load' and previous_identification is None:
        raise ValueError('Load mode needs a previous model identification.')

    # Prepare normalized settings and output paths
    project_dir = Path(project_dir).resolve()
    fit_settings = prepare_fit_config(project_dir, config)
    results_dir = Path(fit_settings['results_dir'])
    figures_dir = Path(fit_settings['figures_dir'])
    prefix = fit_settings['output_prefix']

    # Safety check: in load mode, ensure planned LOO fold filenames won't overwrite the loaded .npz
    if mode == 'load':
        model_name = previous_identification['selected']['model_name']
        for index in range(1, len(loo_conditions) + 1):
            fold_file = results_dir / '{}loo_{:02d}_{}_fit.npz'.format(prefix, index, model_name)
            if fold_file.resolve() == Path(previous_identification['fit_file']).resolve():
                raise ValueError('This LOO would replace the loaded fit. Choose a different output_prefix.')

    # Create output directories and initialize the live workflow summary record
    results_dir.mkdir(parents=True, exist_ok=True)
    figures_dir.mkdir(parents=True, exist_ok=True)

    summary_file = results_dir / (prefix + 'workflow_summary.json')
    summary = {
        'fitting_settings_source': str(fit_file),
        'identification_mode': mode,
        'previous_selection_file': (
            str(previous_identification['selection_file']) if mode == 'load' else None
        ),
        'prediction_settings_source': str(prediction_file) if prediction_file else None,
        'loo_conditions': list(loo_conditions),
        'completed_steps': [],
        'status': 'running',
    }
    save_json(summary_file, summary)

    print('\nResults: ' + str(results_dir), flush=True)
    print('Figures: ' + str(figures_dir), flush=True)
    print('Matching output filenames are replaced when a calculation is repeated.', flush=True)

    try:
        # Read the chosen prediction JSON upfront so edits made during a long fit don't affect this run
        prediction_config = read_json(prediction_file) if prediction_file else None

        # ------------------------------------------------------------
        # Step A: Fit candidate models (Module 1) OR load previous fit
        # ------------------------------------------------------------
        if mode == 'fit':
            fit_snapshot = results_dir / (prefix + 'fitting_settings.json')
            save_json(fit_snapshot, fit_settings)

            selected_file = results_dir / (prefix + 'selected_model.json')

            # Delete any stale selection record so an interrupted fit cannot look complete
            if selected_file.is_file():
                selected_file.unlink()

            print('\nRunning model identification. Fitting may take several minutes.', flush=True)
            run_script(
                project_dir,
                'Module1_SelectionAndValidation.py',
                fit_snapshot,
                results_dir / (prefix + 'identification.log'),
                extra_args=['--mode', 'fit'],
            )
            identification = read_previous_identification(project_dir, selected_file)

        else:
            # Reuse the previously selected model by writing a small pointer JSON (no file copying)
            identification = previous_identification
            selected_file = results_dir / (prefix + 'loaded_model.json')

            selected = dict(identification['selected'])
            selected['model_file'] = str(identification['model_file'])
            selected['archived_model_file'] = str(identification['model_file'])
            selected['fit_results_file'] = str(identification['fit_file'])
            if identification.get('parameters_file'):
                selected['fitted_parameters_file'] = str(identification['parameters_file'])
            selected['loaded_from'] = str(identification['selection_file'])
            save_json(selected_file, selected)

        # Update summary after identification/load completes
        selected = identification['selected']
        summary['selected_model_file'] = str(selected_file)
        summary['completed_steps'].append('model_identification' if mode == 'fit' else 'load_identification')
        save_json(summary_file, summary)

        message = 'Completed model identification: ' if mode == 'fit' else 'Loaded previous model identification: '
        print(message + selected['model_name'], flush=True)

        # Prepare prediction settings and output filenames before starting LOO or prediction
        prediction_snapshot = None
        if prediction_config is not None:
            prediction_settings = prepare_prediction_config(
                project_dir,
                prediction_config,
                selected_file,
                fit_settings,
            )
            if prediction_settings.get('output_file'):
                prediction_stem = Path(prediction_settings['output_file']).stem
            else:
                metric_name = Path(prediction_settings['metric']['definition_file']).stem
                prediction_stem = prefix + selected['model_name'] + '_' + metric_name

            prediction_snapshot = results_dir / (prediction_stem + '.pending_settings.json')

        # ------------------------------------------------------------
        # Step B (optional): Automated leave-one-out (LOO) validation
        # Refits only the selected model, omitting one condition per fold
        # ------------------------------------------------------------
        if loo_conditions:
            loo_table = run_leave_one_out(
                project_dir,
                fit_settings,
                loo_conditions,
                identification['model_file'],
                model_name=selected['model_name'],
            )
            summary['loo_summary_file'] = str(loo_table)
            summary['completed_steps'].append('loo')
            save_json(summary_file, summary)
            print('Completed LOO.', flush=True)

        # ------------------------------------------------------------
        # Step C (optional): Performance prediction (Module 2)
        # Uses the full-dataset identification/loaded fit (never a LOO fold)
        # ------------------------------------------------------------
        if prediction_snapshot:
            # Write temporary pending settings so previous completed settings stay intact on failure
            save_json(prediction_snapshot, prediction_settings)
            print('\nRunning performance metric prediction.', flush=True)

            run_script(
                project_dir,
                'Module2_Prediction.py',
                prediction_snapshot,
                results_dir / (prediction_stem + '.log'),
            )

            # Module 2 saves <stem>.settings.json on success, so clean up the temporary snapshot
            saved_settings = results_dir / (prediction_stem + '.settings.json')
            prediction_snapshot.unlink()

            summary['prediction_settings_file'] = str(saved_settings)
            summary['completed_steps'].append('performance_prediction')
            save_json(summary_file, summary)
            print('Completed performance metric prediction.', flush=True)

        # Mark the whole workflow as completed
        summary['status'] = 'completed'
        save_json(summary_file, summary)

    except (Exception, KeyboardInterrupt) as error:
        # Record why the run stopped before re-raising the error
        summary['status'] = 'stopped'
        summary['error'] = str(error) or 'Interrupted by the user.'
        save_json(summary_file, summary)
        raise

    print('\nDone. Results: ' + str(results_dir), flush=True)
    return results_dir


# ============================================================
# 5) COMMAND-LINE ENTRY POINT
# ============================================================

def main():
    # Anchor all relative paths to the folder containing RUNME.py
    project_dir = Path(__file__).resolve().parent

    # Parse optional command-line flags (--fit-config and --check)
    parser = argparse.ArgumentParser(
        description='Run SAMPL fitting, optional LOO, and performance prediction.'
    )
    parser.add_argument(
        '--fit-config',
        help='Fitting JSON path; skips the filename prompt when supplied.',
    )
    parser.add_argument(
        '--check',
        action='store_true',
        help='Check data/model paths and exit without fitting.',
    )
    args = parser.parse_args()

    # Load the fitting JSON either from --fit-config or by prompting the user
    if args.fit_config:
        fit_file = project_path(project_dir, args.fit_config)
    else:
        fit_file = choose_fit_config(project_dir)

    config = read_json(fit_file)
    print('Fitting settings: ' + str(fit_file))

    # Dry-run check mode: validate paths/conditions and exit before running anything
    if args.check:
        detect_inputs(project_dir, config)
        print('Input paths and condition settings checked. No calculations were run.')
        return

    # Ask whether to run a fresh fit or load a previous model selection
    mode = choose_mode()
    previous = None
    if mode == 'fit':
        detect_inputs(project_dir, config)
    else:
        previous = choose_previous_identification(project_dir)

    # Ask whether to perform leave-one-out validation on the selected model
    loo_conditions = []
    if ask_yes_no('\nPerform LOO after model identification?'):
        loo_conditions = list(config['all_conditions'])
        if len(loo_conditions) < 2:
            raise ValueError('LOO needs at least two conditions.')

        # In load mode, LOO still runs fresh fits, so verify Excel data and saved model
        if mode == 'load':
            print('Fresh LOO fits use the data and settings in: ' + str(fit_file))
            detect_inputs(project_dir, config, model_file=previous['model_file'])

        print('LOO will refit the selected model {} times, leaving out one condition each time.'.format(
            len(loo_conditions)
        ))

    # Ask whether to run Module 2 performance prediction and which metric/config to use
    prediction_file = None
    if ask_yes_no('\nPerform performance metric prediction?', default=True):
        prediction_file = choose_prediction(project_dir)

    # Execute all requested steps in order
    execute_workflow(
        project_dir,
        fit_file,
        config,
        loo_conditions,
        prediction_file,
        mode=mode,
        previous_identification=previous,
    )


# ------------------------------------------------------------
# Run the interactive launcher when executed as a script
# ------------------------------------------------------------
if __name__ == '__main__':
    try:
        main()
    except (EOFError, KeyboardInterrupt):
        print('\nStopped by the user.')
        raise SystemExit(1)
    except (OSError, ValueError, KeyError, RuntimeError) as error:
        print('\nStopped: ' + str(error))
        raise SystemExit(1)
