#---------------------------
# READING A MODEL-SELECTION RECORD
#---------------------------
#
# PURPOSE
#---------------------------
# Module 1 writes <prefix>selected_model.json when it picks a model, and beside
# it writes a copy of the chosen SBML, the fitted .npz and the parameter CSV.
# Two readers then have to find those three files again: RUNME, through
# workflow_steps, and Module 2. This file holds that lookup once, so both find
# the same file for the same record.
#
# THE RULE
#---------------------------
# A file is taken from beside the record first, because a results folder that
# has been copied or moved keeps its own files together while the absolute
# paths written at fitting time no longer point anywhere. The recorded path is
# used next. If neither exists the lookup stops with an error naming both: it
# never falls through to a same-named file belonging to a different run. Only
# the parameter CSV may be missing, since the .npz holds the fitted values too.
#
# A load pointer, <prefix>loaded_model.json, is the exception. It deliberately
# points at another run's files, so for it the recorded paths are used as they
# stand and no local file is substituted.
#
# PYTHON FILES USING THIS MODULE
#---------------------------
# workflow_steps.py     : finds a previous identification for RUNME
# Module2_Prediction.py : finds the model and fit to predict from
#
#---------------------------


#----------------------------------------------------------------------------------------------------
# 1) PACKAGES                                                                                       #|
                                                                                                    #|
# Read the record, which is written as JSON.                                                        #|
import json                                                                                         #|
                                                                                                    #|
# Build and test file paths without writing them out by hand.                                       #|
from pathlib import Path                                                                            #|
                                                                                                    #|
                                                                                                    #|
#----------------------------------------------------------------------------------------------------
# 2) THE KEYS A RECORD MUST CARRY                                                                   #|
                                                                                                    #|
# Without these three there is no model to simulate and no fit to simulate it                       #|
# with, so a record missing any of them is rejected rather than half-used.                          #|
REQUIRED_KEYS = ("model_name", "model_file", "fit_results_file")                                    #|
                                                                                                    #|
# A record's model_name is used to build output filenames, so reject anything                       #|
# that is not usable as one.                                                                        #|
FORBIDDEN_NAME_CHARACTERS = '\\/:*?"<>|\x00'                                                        #|
                                                                                                    #|
                                                                                                    #|
#----------------------------------------------------------------------------------------------------
# 3) READING AND CHECKING ONE RECORD                                                                #|
                                                                                                    #|
def read_selection_record(selection_file):                                                          #|
    """Reads <prefix>selected_model.json and checks it can be used."""                              #|
    # Accept the byte-order mark Windows editors sometimes add.                                     #|
    selection_file = Path(selection_file)                                                           #|
    try:                                                                                            #|
        selected = json.loads(selection_file.read_text(encoding="utf-8-sig"))                       #|
    except (OSError, ValueError) as error:                                                          #|
        raise ValueError(f"Cannot read the previous model selection: {selection_file}") from error  #|
                                                                                                    #|
    # The record must be one JSON object, not a list or a bare value.                               #|
    if not isinstance(selected, dict):                                                              #|
        raise ValueError(                                                                           #|
            f"The previous model selection must contain a JSON object: {selection_file}")           #|
                                                                                                    #|
    # Every required key must be present and must name something.                                   #|
    for key in REQUIRED_KEYS:                                                                       #|
        if not isinstance(selected.get(key), str) or not selected[key].strip():                     #|
            raise ValueError(f"The previous model selection is missing {key}: {selection_file}")    #|
                                                                                                    #|
    # Reject a model name that cannot be part of a filename.                                        #|
    model_name = selected["model_name"]                                                             #|
    if (                                                                                            #|
        model_name != model_name.strip() or model_name.endswith(".")                                #|
        or ".." in model_name                                                                       #|
        or any(character in model_name for character in FORBIDDEN_NAME_CHARACTERS)                  #|
    ):                                                                                              #|
        raise ValueError(f"The saved model_name is not a usable filename: {model_name!r}")          #|
                                                                                                    #|
    # Hand back the checked record.                                                                 #|
    return selected                                                                                 #|
                                                                                                    #|
                                                                                                    #|
#----------------------------------------------------------------------------------------------------
# 4) FINDING ONE RECORDED FILE                                                                      #|
                                                                                                    #|
def basename_of(recorded_path):                                                                     #|
    """Reads the filename out of a recorded path, Windows or Unix."""                               #|
    # Backslashes are ordinary characters off Windows, so normalise them first.                     #|
    return Path(str(recorded_path).replace("\\", "/")).name                                         #|
                                                                                                    #|
                                                                                                    #|
def resolve_recorded_file(recorded_path, local_path, project_dir, description):                     #|
    """Returns the file beside the record, else the recorded one, else stops."""                    #|
    # The copy beside the record, when one was saved there.                                         #|
    if local_path is not None and local_path.is_file():                                             #|
        return local_path.resolve()                                                                 #|
                                                                                                    #|
    # The path written at fitting time, absolute or relative to the project.                        #|
    if isinstance(recorded_path, str) and recorded_path.strip():                                    #|
        recorded = Path(recorded_path).expanduser()                                                 #|
        if not recorded.is_absolute():                                                              #|
            recorded = Path(project_dir) / recorded                                                 #|
        if recorded.is_file():                                                                      #|
            return recorded.resolve()                                                               #|
    else:                                                                                           #|
        recorded = None                                                                             #|
                                                                                                    #|
    # Name both places that were tried, rather than reaching for another run's                      #|
    # file of the same name.                                                                        #|
    raise ValueError(                                                                               #|
        f"Cannot find the {description} for this selection.\n"                                      #|
        f"  beside the record : {local_path}\n"                                                     #|
        f"  recorded path     : {recorded}"                                                         #|
    )                                                                                               #|
                                                                                                    #|
                                                                                                    #|
#----------------------------------------------------------------------------------------------------
# 5) FINDING ALL THREE FILES OF ONE RECORD                                                          #|
                                                                                                    #|
def resolve_selection_files(selection_file, selected, project_dir):                                 #|
    """Returns the SBML, the fitted .npz and the parameter CSV of one record."""                    #|
    selection_file = Path(selection_file)                                                           #|
    # Everything saved with this record sits in the same folder.                                    #|
    results_dir = selection_file.parent                                                             #|
    # A load pointer names another run's files on purpose.                                          #|
    is_load_pointer = bool(selected.get("loaded_from"))                                             #|
                                                                                                    #|
    # The archived SBML copy carries the record's own prefix and sits beside it,                    #|
    # so later edits to models/ cannot change what this fit was made with.                          #|
    archived_model = selection_file.with_suffix(".xml") if not is_load_pointer else None            #|
    model_file = resolve_recorded_file(                                                             #|
        selected.get("archived_model_file") or selected["model_file"],                              #|
        archived_model, project_dir, "saved SBML model")                                            #|
                                                                                                    #|
    # The fitted results keep their own filename inside the results folder.                         #|
    recorded_fit = selected["fit_results_file"]                                                     #|
    local_fit = None if is_load_pointer else results_dir / basename_of(recorded_fit)                #|
    fit_file = resolve_recorded_file(                                                               #|
        recorded_fit, local_fit, project_dir, "saved fitted results")                               #|
                                                                                                    #|
    # The parameter CSV is optional: the .npz holds the fitted values too.                          #|
    parameters_file = None                                                                          #|
    recorded_parameters = selected.get("fitted_parameters_file")                                    #|
    if recorded_parameters:                                                                         #|
        local_parameters = (None if is_load_pointer                                                 #|
                            else results_dir / basename_of(recorded_parameters))                    #|
        # Leave it as None when it is missing, instead of stopping the run.                         #|
        try:                                                                                        #|
            parameters_file = resolve_recorded_file(                                                #|
                recorded_parameters, local_parameters, project_dir, "saved fitted parameters")      #|
        except ValueError:                                                                          #|
            parameters_file = None                                                                  #|
                                                                                                    #|
    # Hand back the three files this record points at.                                              #|
    return {                                                                                        #|
        "model_file": model_file,                                                                   #|
        "fit_file": fit_file,                                                                       #|
        "parameters_file": parameters_file,                                                         #|
    }                                                                                               #|
