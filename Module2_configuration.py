# ============================================================
# CODE 2: RUN MODEL INTERFACE SETTINGS
# ============================================================
# Input: the chosen prediction JSON configuration.
# Output: one dictionary of model settings returned to Code 2.
# No files are written here.
#
# 1. Reads initial species concentrations and fixed parameters directly from the run JSON.
# 2. Reads which species to observe and which quantity to sweep.
# 3. Reads any optional input_control mapping used by ON/OFF metrics.
# 4. Returns a plain settings dictionary used by the simulation code.
#
# A metric can use input_control to translate a named input into an SBML ID.
# The metric's requests decide the simulation conditions; this helper does not.
# Code 1 uses its own fitting configuration.
# ============================================================


#-------------------------------------------------------------------------------------------------
def load_model_interface(config, model_name=None, base_dir=None):                                #|
    """Read model interface settings directly from the prediction JSON configuration."""          #|
    # 1) Reject the retired external model_interfaces_file indirection with a clear message.     #|
    if "model_interfaces_file" in config or "model_interfaces" in config:                        #|
        raise ValueError(                                                                        #|
            "model_interfaces_file is no longer used. Put initial_species, fixed_parameters, "   #|
            "observable_units, and (if needed) input_control directly in the prediction JSON."   #|
        )                                                                                        #|
                                                                                                 #|
    # 2) Read initial species concentrations and fixed parameter overrides.                      #|
    initial_values = config.get("initial_species", {})                                           #|
    initial_overrides = config.get("initial_species_overrides", {})                              #|
    fixed_values = config.get("fixed_parameters", {})                                            #|
    for name, values in [                                                                        #|
        ("initial_species", initial_values),                                                     #|
        ("initial_species_overrides", initial_overrides),                                        #|
        ("fixed_parameters", fixed_values),                                                      #|
    ]:                                                                                           #|
        if not isinstance(values, dict):                                                         #|
            raise ValueError(f"{name} must be a JSON object.")                                   #|
    initial_values = dict(initial_values)                                                        #|
    initial_values.update(initial_overrides)                                                     #|
    fixed_values = dict(fixed_values)                                                            #|
                                                                                                 #|
    # 3) Read what to observe, what to vary, and any optional ON/OFF input control.              #|
    observable = config.get("observable_id")                                                     #|
    if not isinstance(observable, str) or not observable:                                        #|
        raise ValueError("The run configuration must specify a nonempty observable_id.")         #|
    control = config.get("analysis_control")                                                     #|
    if not isinstance(control, dict) or not control.get("id") or not control.get("type"):        #|
        raise ValueError("The run configuration must specify analysis_control with type and id.")#|
    input_control = config.get("input_control")                                                  #|
    if input_control is not None and (                                                           #|
        not isinstance(input_control, dict) or not input_control.get("id")                       #|
        or not input_control.get("type")                                                         #|
    ):                                                                                           #|
        raise ValueError("input_control must have type and id, or be null.")                     #|
                                                                                                 #|
    # Return the plain interface dictionary used by the simulation code.                         #|
    return {                                                                                     #|
        "input_control": dict(input_control) if input_control is not None else None,             #|
        "observable_id": observable,                                                             #|
        "observable_units": config.get("observable_units", "model concentration units"),         #|
        "analysis_control": dict(control),                                                       #|
        "fixed_initial_species": initial_values,                                                 #|
        "fixed_parameters": fixed_values,                                                        #|
    }                                                                                            #|
#-------------------------------------------------------------------------------------------------
