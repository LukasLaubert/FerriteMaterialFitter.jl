# Optimizer.jl
# Core optimization director using Optim/BlackBoxOptim

mutable struct OptimizationState
    iter::Int
    progress_log_path::String
    history_csv_path::String
    lock::ReentrantLock
    partial_failed_candidates::Dict{String,Any}
end
OptimizationState() = OptimizationState(0, "", "", ReentrantLock(), Dict{String,Any}())

function configure_interrupt_handling!()
    if isdefined(Base, :exit_on_sigint)
        Base.exit_on_sigint(false)
    end
    return nothing
end

"""Format a params Dict in the order defined by _parameter_rows for deterministic log output."""
function format_params_ordered(params::Dict, config::Dict)
    param_rows = get(config, "_parameter_rows", Vector{Dict{String,Any}}())
    if isempty(param_rows)
        return string(params)
    end
    parts = ["$(r["name"])=$(get(params, r["name"], "?"))" for r in param_rows if haskey(params, r["name"])]
    return "{" * join(parts, ", ") * "}"
end

function make_run_results_dir(base_dir::String, run_kind::String)
    start_stamp = Dates.format(now(), dateformat"yyyymmddTHHMMSS")
    run_dir = joinpath(base_dir, "results_$(run_kind)_$(start_stamp)_running")
    mkpath(run_dir)
    return run_dir, start_stamp
end

function finalize_run_results_dir(run_dir::String, run_kind::String, start_stamp::String)
    end_stamp = Dates.format(now(), dateformat"yyyymmddTHHMMSS")
    final_dir = joinpath(dirname(run_dir), "results_$(run_kind)_$(start_stamp)_$(end_stamp)")
    
    # On Windows, file handles can sometimes linger for a few ms after closing.
    # We retry a few times and force GC to be sure.
    success = false
    max_retries = 5
    for attempt in 1:max_retries
        try
            # Close any potential lingering handles from this process
            GC.gc()
            
            if ispath(final_dir)
                rm(final_dir; recursive=true, force=true)
            end
            mv(run_dir, final_dir)
            success = true
            break
        catch e
            if (e isa Base.IOError || e isa Base.SystemError) && attempt < max_retries
                @warn "Final directory move failed (resource busy). Retrying (attempt $attempt/$max_retries)..."
                sleep(1.0)
            else
                rethrow(e)
            end
        end
    end
    return final_dir, end_stamp
end

function append_progress_log(state::OptimizationState, message::String)
    isempty(state.progress_log_path) && return
    timestamp = Dates.format(now(), dateformat"yyyy-mm-ddTHH:MM:SS")
    lock(state.lock) do
        open(state.progress_log_path, "a") do io
            write(io, "[$timestamp] ", message, "\n")
        end
    end
end

function initialize_progress_log(state::OptimizationState, run_dir::String, message::String)
    state.progress_log_path = joinpath(run_dir, "Progress.log")
    open(state.progress_log_path, "w") do io
        write(io, "")
    end
    append_progress_log(state, message)
end

function log_history(state::OptimizationState, iteration::Int, error_val::Float64, params_dict::Dict, names::Vector{String})
    lock(state.lock) do
        if !isfile(state.history_csv_path)
            open(state.history_csv_path, "w") do io
                write(io, "Iteration,Error")
                for name in names
                    write(io, ",", name)
                end
                write(io, "\n")
            end
        end

        open(state.history_csv_path, "a") do io
            write(io, string(iteration), ",", string(error_val))
            for name in names
                write(io, ",", string(params_dict[name]))
            end
            write(io, "\n")
        end
    end
end

function save_best_params(state::OptimizationState, filepath::String, params_dict::Dict, error_val::Float64, config::Dict)
    lock(state.lock) do
        open(filepath, "w") do io
            # Write a header
            write(io, "# FerriteMaterialFitter - Best Parameters\n")
            write(io, "# Generated on: $(Dates.now())\n")
            write(io, "_BestErrorVal = $(error_val)\n\n")

            # Write parameters in original XLSX order
            param_rows = get(config, "_parameter_rows", Vector{Dict{String,Any}}())
            if !isempty(param_rows)
                # Standard section
                for row in param_rows
                    name = row["name"]
                    val = get(params_dict, name, NaN)
                    write(io, "$(name) = $(val)\n")
                end

                # Plain value section for copy-paste
                write(io, "\n# Copy paste values\n")
                for row in param_rows
                    name = row["name"]
                    val = get(params_dict, name, NaN)
                    write(io, "$(val)\n")
                end
            else
                # Fallback to sorted TOML if rows are missing
                TOML.print(io, params_dict)
            end
        end
    end
end

function record_partial_failed_candidate!(state::OptimizationState, exp_name::String, partial_error::Float64, params::Dict{String,Float64}, config::Dict)
    isfinite(partial_error) || return
    lock(state.lock) do
        current = get(state.partial_failed_candidates, exp_name, nothing)
        if isnothing(current) || partial_error < current["error"]
            state.partial_failed_candidates[exp_name] = Dict{String,Any}(
                "error" => partial_error,
                "params" => copy(params),
            )
            append_progress_log(state, "Tracked partial failed candidate experiment=$exp_name partial_error=$partial_error params=$(format_params_ordered(params, config))")
        end
    end
end

function load_experiments_for_config(config_path::String, config::Dict, state::OptimizationState)
    experiments = Dict[]
    if get(config, "_config_format", "") == "xlsx"
        xlsx_file = config["_config_path"]
        println("Auto-discovering experiments from: ", xlsx_file)
        xf = XLSX.readxlsx(xlsx_file)
        for sheetname in XLSX.sheetnames(xf)
            startswith(sheetname, "_") && continue
            !isnothing(material_registry_key(sheetname)) && continue
            lowercase(sheetname) == "config" && continue
            try
                exp_conf = parse_experiment_sheet(xlsx_file, sheetname, config)
                push!(experiments, exp_conf)
                println("  - Loaded experiment: ", sheetname, " (T=", exp_conf["total_time"], ", Targets=", join(exp_conf["outputs"], ", "), ")")
                append_progress_log(state, "Loaded experiment name=$sheetname total_time=$(exp_conf["total_time"]) outputs=$(exp_conf["outputs"])")
                for warning in get(exp_conf, "_warnings", String[])
                    println(warning)
                    append_progress_log(state, warning)
                end
                for unknown in get(exp_conf, "_ignored_headers", String[])
                    msg = "Ignored non-target/non-input column $unknown"
                    println(msg)
                    append_progress_log(state, msg)
                end
            catch e
                @warn "Failed to parse experiment sheet `$sheetname`" exception = (e, catch_backtrace())
                append_progress_log(state, "Failed to parse experiment sheet `$sheetname`: $e")
            end
        end
    else
        for (exp_name, exp_conf) in get(config, "Experiments", Dict())
            exp_conf["_name"] = exp_name
            df = load_experiment_data(exp_conf["data_file"])
            exp_conf["_loaded_data"] = df
            exp_conf["total_time"] = Float64(df.Time[end])
            exp_conf["n_timesteps"] = nrow(df) - 1
            push!(experiments, exp_conf)
            total_time = exp_conf["total_time"]
            n_timesteps = exp_conf["n_timesteps"]
            append_progress_log(state, "Loaded experiment name=$exp_name total_time=$total_time n_timesteps=$n_timesteps")
        end
    end

    return experiments
end

function resolve_material_builder(config::Dict, material_builder)
    if !isnothing(material_builder)
        return material_builder
    end
    haskey(config, "_material_builder") || error("No material builder provided and none could be resolved from the workbook.")
    return config["_material_builder"]
end

function contains_interrupt_exception(err)
    err isa InterruptException && return true
    if err isa Base.CapturedException
        return contains_interrupt_exception(err.ex)
    elseif err isa Base.CompositeException
        return any(contains_interrupt_exception, err.exceptions)
    elseif err isa LoadError
        return contains_interrupt_exception(err.error)
    end
    return occursin("InterruptException", sprint(showerror, err))
end

function is_blackboxoptim_empty_archive_error(err)
    err isa BoundsError || return false
    archive = getfield(err, :a)
    try
        isempty(archive) || return false
        return occursin("BlackBoxOptim.TopListIndividual", string(eltype(archive)))
    catch
        return false
    end
end

function start_parameter_dict(config::Dict; params_override::Dict{String,Float64}=Dict{String,Float64}())
    params = Dict{String,Float64}()
    for (name, val) in config["Parameters"]
        params[name] = haskey(val, "start") ? Float64(val["start"]) : 0.0
    end
    for (name, value) in params_override
        params[name] = value
    end
    apply_formulas!(params, config)
    return params
end

function material_params_for_config(params::Dict{String,Float64}, config::Dict)
    mat_params = copy(params)
    geom = get(get(config, "Model", Dict()), "Geometry", Dict())
    runtime = get(config, "Runtime", Dict())
    is_2d = get(geom, "is_2d", false)
    is_plane_stress = true

    if is_2d
        if haskey(runtime, "is_plane_stress")
            is_plane_stress = runtime["is_plane_stress"]
        elseif haskey(runtime, "is_plane_strain")
            is_plane_stress = !runtime["is_plane_strain"]
        else
            dropped_axis = get(geom, "dropped_axis", 3)
            if dropped_axis == 1 && !get(runtime, "allow_lateral_contraction_x", true)
                is_plane_stress = false
            elseif dropped_axis == 2 && !get(runtime, "allow_lateral_contraction_y", true)
                is_plane_stress = false
            elseif dropped_axis == 3 && !get(runtime, "allow_lateral_contraction_z", true)
                is_plane_stress = false
            end
        end
    end

    mat_params["is_2d"] = is_2d ? 1.0 : 0.0
    mat_params["is_plane_stress"] = is_plane_stress ? 1.0 : 0.0
    return mat_params
end

function validate_material_builder!(config::Dict, material_builder::Function; params_override::Dict{String,Float64}=Dict{String,Float64}())
    params = start_parameter_dict(config; params_override=params_override)
    model_name = get(config, "_material_model_name", get(config, "_material_registry_key", "?"))
    try
        mat = material_builder(material_params_for_config(params, config))
        if !(mat isa FerriteMaterials.AbstractMaterial)
            error("builder returned $(typeof(mat)); expected FerriteMaterials.AbstractMaterial")
        end
    catch err
        error("Material preflight failed for `$model_name`: $(sprint(showerror, err))")
    end
    return nothing
end

"""
    log_startup_overview(config, experiments, names, x0, lower, upper)

Print and log a comprehensive overview of all parsed configuration, material parameters,
and experiment details before starting the optimization or single run.
"""
function log_startup_overview(config::Dict, experiments::Vector{Dict}, names::Vector{String}, x0::Vector{Float64}, lower::Vector{Float64}, upper::Vector{Float64}, state::OptimizationState)
    lines = String[]

    push!(lines, "")
    push!(lines, "="^80)
    push!(lines, "  FERRITE MATERIAL FITTER — STARTUP OVERVIEW")
    push!(lines, "="^80)

    # Config settings
    push!(lines, "")
    push!(lines, "--- Configuration ---")
    opt = get(config, "Optimization", Dict())
    push!(lines, "  Method:            $(get(opt, "method", "ParticleSwarm"))")
    push!(lines, "  Max iterations:    $(get(opt, "max_iter", "N/A"))")
    push!(lines, "  Pop size:          $(get(opt, "pop_size", "N/A"))")
    push!(lines, "  CPU Threads Avail: $(Threads.nthreads())")

    runtime = get(config, "Runtime", Dict())
    push!(lines, "  Num simsteps:      $(get(runtime, "num_simsteps", "default"))")
    push!(lines, "  Start timestep:    $(get(runtime, "start_timestep", "auto"))")
    push!(lines, "  Max timestep:      $(get(runtime, "max_timestep", "auto"))")
    push!(lines, "  Min timestep:      $(get(runtime, "min_timestep", "1e-6"))")
    push!(lines, "  Max halvings:      $(get(runtime, "max_halvings", 12))")
    push!(lines, "  dt growth factor:  $(get(runtime, "timestep_increase_factor", 1.1))")
    push!(lines, "  Newton max iters:  $(get(runtime, "newton_max_iters", 25))")
    push!(lines, "  Newton tolerance:  $(get(runtime, "newton_tol", 1e-6))")
    push!(lines, "  Error factor:      $(get(runtime, "error_factor", 1.0))")
    push!(lines, "  Slope error factor:$(get(runtime, "slope_error_factor", 0.0))")
    push!(lines, "  Penalty value:     $(get(runtime, "penalty_value", 1e9))")
    push!(lines, "  Boundary handling: $(get(runtime, "boundary_handling", "minimal_anchor"))")
    push!(lines, "  Lat. Contract:     X=$(get(runtime, "allow_lateral_contraction_x", true)) | Y=$(get(runtime, "allow_lateral_contraction_y", true)) | Z=$(get(runtime, "allow_lateral_contraction_z", true))")

    geom = get(get(config, "Model", Dict()), "Geometry", Dict())
    push!(lines, "  Dimensions:        $(get(geom, "dimensions", [1,1,1]))")
    push!(lines, "  Elements:          $(get(geom, "nels", [1,1,1]))")
    push!(lines, "  Interp. order:     $(get(geom, "interpolation_order", 1))")
    element_family = get(geom, "element_type", "hypercube")
    push!(lines, "  Element type:      $element_family ($(concrete_element_type_name(element_family, get(geom, "is_2d", false))))")

    out_cfg = get(config, "Output", Dict())
    push!(lines, "  VTK mode:          $(get(out_cfg, "vtk_mode", "full"))")
    push!(lines, "  Save plots:        $(get(out_cfg, "save_plots", true))")
    push!(lines, "  Save CSV:          $(get(out_cfg, "save_csv", true))")
    push!(lines, "  Save VTK:          $(get(out_cfg, "save_vtk", true))")

    # Material parameters
    push!(lines, "")
    push!(lines, "--- Material Parameters ---")
    if haskey(config, "_material_model_name")
        push!(lines, "  Material model:    $(config["_material_model_name"])")
    end
    params = get(config, "Parameters", Dict())
    push!(lines, @sprintf("  %-20s %-8s %12s %12s %12s  %s", "Name", "Type", "Lower", "Initial", "Upper", "Formula"))
    push!(lines, "  " * "-"^76)
    for row in get(config, "_parameter_rows", Vector{Dict{String,Any}}())
        name = row["name"]
        ptype = row["type"]
        p = get(params, name, Dict())
        lo = get(p, "min", "—")
        hi = get(p, "max", "—")
        init = get(p, "start", "—")
        formula = get(row, "formula", "")
        push!(lines, @sprintf("  %-20s %-8s %12s %12s %12s  %s", name, ptype, lo, init, hi, formula))
    end

    # Unknown config keys
    unknowns = get(config, "_unknown_config_keys", String[])
    if !isempty(unknowns)
        push!(lines, "")
        push!(lines, "  Unknown config keys (ignored): $(join(unknowns, ", "))")
    end

    # Unnecessary parameters
    unnecessary = get(config, "_unnecessary_parameter_names", String[])
    if !isempty(unnecessary)
        push!(lines, "  Unnecessary parameters (not in material model, not in formulas): $(join(unnecessary, ", "))")
    end

    # Active optimization parameters
    push!(lines, "")
    push!(lines, "--- Active Optimization Parameters ---")
    for (i, name) in enumerate(names)
        push!(lines, @sprintf("  [%d] %-20s  x0=%-12g  bounds=[%g, %g]", i, name, x0[i], lower[i], upper[i]))
    end

    # Experiments
    push!(lines, "")
    push!(lines, "--- Experiments ---")
    for exp in experiments
        name = get(exp, "_name", "?")
        exp_geom = get(exp, "Geometry", Dict())
        push!(lines, "  Sheet: $name")

        # Get Time Unit
        t_unit = get(exp["_input_spec"], "kind", "") == "Time" ? get(exp["_input_spec"], "unit", "") : ""
        t_unit_str = isempty(t_unit) ? "" : " / $t_unit"

        push!(lines, "    Time range$t_unit_str:    [$(get(exp, "first_time_step", "?")), $(get(exp, "total_time", "?"))]")
        push!(lines, "    Data points:   $(length(get(exp, "raw_time_points", [])))")

        input_spec = get(exp, "_input_spec", Dict())
        if !isempty(input_spec)
            push!(lines, "    Input:         $(get(input_spec, "kind", "?")) $(get(input_spec, "direction", "?"))$(get(input_spec, "unit", "") == "" ? "" : " / " * input_spec["unit"])")
        end
        push!(lines, "    Load case:     $(get(exp, "load_case", "?")) | face_normal=$(get(exp, "face_normal_axis", "?")) | load_comp=$(get(exp, "load_component", "?"))")
        exp_family = get(exp_geom, "element_type", element_family)
        push!(lines, "    Cell type:     $(concrete_element_type_name(exp_family, get(exp_geom, "is_2d", false)))")

        target_specs = get(exp, "_target_specs", [])
        for spec in target_specs
            has_factor = any(isfinite, get(spec, "factors", []))
            has_slope = any(isfinite, get(spec, "slope_factors", []))
            push!(lines, "    Target:        $(get(spec, "kind", "?")) $(get(spec, "direction", "?"))$(get(spec, "unit", "") == "" ? "" : " / " * spec["unit"])  factor=$(has_factor ? "yes" : "default=1")  slope_factor=$(has_slope ? "yes" : "no")")
        end

        # Tab-specific overrides
        exp_runtime = get(exp, "Runtime", Dict())
        overrides = String[]
        for key in ["num_simsteps", "start_timestep", "max_timestep", "min_timestep", "error_factor", "slope_error_factor", "boundary_handling", "allow_lateral_contraction_x", "allow_lateral_contraction_y", "allow_lateral_contraction_z"]
            if haskey(exp_runtime, key) && exp_runtime[key] != get(runtime, key, nothing)
                push!(overrides, "$key=$(exp_runtime[key])")
            end
        end
        for key in ["dimensions", "nels", "element_type"]
            if haskey(exp_geom, key) && exp_geom[key] != get(geom, key, nothing)
                push!(overrides, "$key=$(exp_geom[key])")
            end
        end
        if !isempty(overrides)
            push!(lines, "    Overrides:     $(join(overrides, ", "))")
        end

        for w in get(exp, "_warnings", String[])
            push!(lines, "    ⚠  $w")
        end
        push!(lines, "")
    end

    push!(lines, "="^80)
    push!(lines, "")

    overview = join(lines, "\n")
    println(overview)
    append_progress_log(state, overview)
end

function _run_single_execution(config_path::String, material_builder::Union{Function,Nothing}=nothing, setup_builder::Function=default_build_fe_setup; params_override::Dict{String,Float64}=Dict{String,Float64}(), run_kind::String="single")
    configure_interrupt_handling!()
    state = OptimizationState()
    config = load_config(config_path)
    material_builder = resolve_material_builder(config, material_builder)
    out_dir, start_stamp = make_run_results_dir(dirname(config_path), run_kind)
    initialize_progress_log(state, out_dir, "Single run ($run_kind) started config_path=$config_path start_stamp=$start_stamp")

    experiments = load_experiments_for_config(config_path, config, state)
    calibrate_qp_solver!(experiments, config, material_builder, setup_builder, state)

    params = Dict{String,Float64}()
    for (name, val) in config["Parameters"]
        params[name] = haskey(val, "start") ? Float64(val["start"]) : 0.0
    end
    for (name, value) in params_override
        params[name] = value
    end
    apply_formulas!(params, config)
    validate_material_builder!(config, material_builder; params_override=params_override)

    # Startup overview (using all params as "active" names for display)
    names, x0, lower, upper = get_optimization_bounds(config)
    log_startup_overview(config, experiments, names, x0, lower, upper, state)

    append_progress_log(state, "Single run parameters=$(format_params_ordered(params, config))")
    save_best_params(state, joinpath(out_dir, "$(run_kind)_parameters.toml"), params, NaN, config)

    success = false
    while !success
        try
            export_and_plot_results(config, experiments, params, material_builder, setup_builder, out_dir)
            success = true
        catch e
            if e isa Base.IOError
                @warn "Export failed (file locked or busy by another software). Please close any open files in the output directory (e.g. Excel, ParaView, Image Viewer). Retrying in 5 seconds..."
                sleep(5)
            else
                rethrow(e)
            end
        end
    end
    append_progress_log(state, "Exported $run_kind results to out_dir=$out_dir")

    final_out_dir, end_stamp = finalize_run_results_dir(out_dir, run_kind, start_stamp)
    state.progress_log_path = joinpath(final_out_dir, "Progress.log")
    append_progress_log(state, "Single run finalized final_out_dir=$final_out_dir end_stamp=$end_stamp")

    println("Single execution ($run_kind) completed.")
    println("Outputs written to: ", final_out_dir)
    return final_out_dir
end

function objective_function(x::Vector{Float64}, names::Vector{String}, config::Dict, experiments::Vector{Dict}, material_builder::Function, setup_builder::Function, state::OptimizationState)
    # Thread-safe global counter for function evaluation ID
    iter_val = 0
    lock(state.lock) do
        state.iter += 1
        iter_val = state.iter
    end

    # 1. Map vector x to parameter Dict
    params = Dict{String,Float64}()
    # Load all base/start parameters including fixed ones
    for (name, val) in config["Parameters"]
        params[name] = haskey(val, "start") ? Float64(val["start"]) : 0.0
    end
    # Overwrite the active optimization variables
    for (i, name) in enumerate(names)
        params[name] = x[i]
    end

    # 2. Apply formulas to update dependent parameters
    apply_formulas!(params, config)


    # 3. Simulate and compute error for each experiment.
    # For a single load case, avoid nested threading because some optimization
    # backends already parallelize candidate evaluations.
    penalty_value = get(get(config, "Runtime", Dict()), "penalty_value", 1e9)
    errors = zeros(length(experiments))
    # Thread-safe buffer for results
    collected_results_arr = Vector{Any}(fill(nothing, length(experiments)))
    model_config = get(config, "Model", Dict())

    evaluate_experiment! = function (i)
        exp_config = experiments[i]
        # Use penalty (scaled by a small random jitter to prevent flat landscapes for Nelder Mead)
        err = penalty_value + rand(Random.default_rng()) * 1e3

        try
            result = run_simulation(params, exp_config, model_config, material_builder, setup_builder; penalty_mode=true, eval_id=iter_val)

            # Check for penalty return
            if length(result) >= 4 && result[4] === :penalty
                sim_time, sim_output = result[1], result[3]
                partial_error = try
                    compute_experiment_error(sim_time, sim_output, exp_config)
                catch
                    Inf
                end
                record_partial_failed_candidate!(state, exp_config["_name"], partial_error, params, config)
                errors[i] = penalty_value + rand(Random.default_rng()) * 1e3
                return
            end

            sim_time, sim_input, sim_output = result[1], result[2], result[3]
            collected_results_arr[i] = (exp_config["_name"], (sim_time, sim_input, sim_output))

            err = compute_experiment_error(sim_time, sim_output, exp_config)
        catch err_obj
            if contains_interrupt_exception(err_obj)
                throw(InterruptException())
            end
            exp_name = exp_config["_name"]
            @warn "Simulation failed during objective evaluation" experiment = exp_config["_name"] params exception = (err_obj, catch_backtrace())
            append_progress_log(state, "Simulation failed during objective evaluation for experiment=$exp_name params=$(format_params_ordered(params, config))")
        end
        errors[i] = err
    end

    # Parallel execution natively queued across available CPU threads.
    try
        if length(experiments) == 1
            evaluate_experiment!(1)
        elseif length(experiments) > 1
            Threads.@threads for i in 1:length(experiments)
                evaluate_experiment!(i)
            end
        end
    catch err
        contains_interrupt_exception(err) && throw(InterruptException())
        rethrow(err)
    end

    # Re-assemble the thread-safe results array back into the expected Dictionary
    collected_results = Dict{String,Any}()
    for item in collected_results_arr
        if item !== nothing
            collected_results[item[1]] = item[2]
        end
    end

    # Calculate the average error across all targets in all valid experiments
    total_error = 0.0
    total_targets = 0
    for i in eachindex(experiments)
        if !isnan(errors[i])
            total_error += errors[i]
            # Add the number of targets in this sheet
            exp_config = experiments[i]
            total_targets += length(get(exp_config, "_target_specs", []))
        end
    end
    avg_error = total_targets > 0 ? (total_error / total_targets) : Inf

    # Log to CSV
    log_history(state, iter_val, avg_error, params, names)
    append_progress_log(state, "Objective evaluation iteration=$iter_val avg_error=$avg_error params=$(format_params_ordered(params, config))")

    return avg_error, collected_results, iter_val
end

"""
    run_optimization(config_path; mode="")

`mode` keyword controls execution:
- `""` (default) or `"optim"` → full optimization
- contains `"test"`, `"init"`, `"start"`, or `"single"` → single run with **start** parameter values
- contains `"upper"` or `"max"`                         → single run with **upper bound** values
- contains `"lower"` or `"min"`                         → single run with **lower bound** values
- contains `"best"`                                     → finds best_parameters.toml / intermediate_best.toml in subdirectories, selects the one with the lowest error, and runs with those values
"""
function run_optimization(config_path::String, material_builder::Union{Function,Nothing}=nothing, setup_builder::Function=default_build_fe_setup; mode::String="")
    configure_interrupt_handling!()
    state = OptimizationState()
    config = load_config(config_path)
    material_builder = resolve_material_builder(config, material_builder)

    # ── Mode dispatching ──────────────────────────────────────────────────────
    mode_lc = lowercase(mode)
    names, x0, lower, upper = get_optimization_bounds(config)

    # ── Check for Named Parameter Sets (Custom Columns) ────────────────────────
    available_sets = get(config, "_available_named_sets", String[])
    matched_set_idx = findfirst(s -> lowercase(s) == mode_lc, available_sets)
    if !isnothing(matched_set_idx)
        set_name = available_sets[matched_set_idx]
        @info "Discovered $(length(available_sets)) custom parameter sets in material sheet: $(join(available_sets, ", "))"
        println("[mode=$mode] Detected custom parameter set: `$set_name`. Retrieving values from Material Sheet...")
        override = Dict{String,Float64}()
        for (p_name, p_props) in config["Parameters"]
            if haskey(p_props, "sets") && haskey(p_props["sets"], set_name)
                override[p_name] = p_props["sets"][set_name]
            end
        end
        isempty(override) && @warn "Named set `$set_name` was found but contains no valid numerical values for any parameter."
        return _run_single_execution(config_path, material_builder, setup_builder; params_override=override, run_kind=set_name)
    end

    if any(kw -> occursin(kw, mode_lc), ("test", "init", "single", "start"))
        println("[mode=$mode] Running single execution with initial (start) parameter values.")
        return _run_single_execution(config_path, material_builder, setup_builder; run_kind="test")

    elseif any(kw -> occursin(kw, mode_lc), ("upper", "max"))
        println("[mode=$mode] Running single execution with upper-bound parameter values.")
        override = Dict{String,Float64}(names[i] => upper[i] for i in eachindex(names))
        return _run_single_execution(config_path, material_builder, setup_builder; params_override=override, run_kind="upper")

    elseif any(kw -> occursin(kw, mode_lc), ("lower", "min"))
        println("[mode=$mode] Running single execution with lower-bound parameter values.")
        override = Dict{String,Float64}(names[i] => lower[i] for i in eachindex(names))
        return _run_single_execution(config_path, material_builder, setup_builder; params_override=override, run_kind="lower")

    elseif occursin("best", mode_lc)
        println("[mode=$mode] Scanning for best parameter files in subdirectories...")
        search_root = dirname(config_path)
        candidates = NamedTuple{(:path, :error, :mtime, :data),Tuple{String,Float64,Float64,Dict}}[]
        for (root, dirs, files) in walkdir(search_root)
            for f in files
                if f == "best_parameters.toml" || f == "intermediate_best.toml"
                    path = joinpath(root, f)
                    try
                        raw = TOML.parsefile(path)
                        err_val = get(raw, "_BestErrorVal", Inf)
                        push!(candidates, (path=path, error=err_val, mtime=stat(path).mtime, data=raw))
                    catch
                        continue
                    end
                end
            end
        end

        if isempty(candidates)
            error("[mode=best] No valid best_parameters.toml or intermediate_best.toml files found under $search_root")
        end

        # Sort by: 1. Error (ascending), 2. Modification time (descending)
        sort!(candidates; by=c -> (c.error, -c.mtime))

        best_candidate = candidates[1]
        println("[mode=best] Selected file with lowest error ($(best_candidate.error)): $(best_candidate.path)")

        override = Dict{String,Float64}(
            k => Float64(v) for (k, v) in best_candidate.data if !startswith(k, "_") && v isa Number
        )
        return _run_single_execution(config_path, material_builder, setup_builder; params_override=override, run_kind="best")
    end

    if !isempty(mode_lc) && !occursin("optim", mode_lc)
        error("Unsupported run mode `$mode`. Supported: \"optim\" (default), \"test\"/\"init\", \"min\"/\"lower\", \"max\"/\"upper\", \"best\".")
    end
    # ── End mode dispatching ──────────────────────────────────────────────────

    validate_material_builder!(config, material_builder)

    out_dir, start_stamp = make_run_results_dir(dirname(config_path), "optim")
    initialize_progress_log(state, out_dir, "Optimization run started config_path=$config_path start_stamp=$start_stamp")
    state.history_csv_path = joinpath(out_dir, "history.csv")

    experiments = load_experiments_for_config(config_path, config, state)
    calibrate_qp_solver!(experiments, config, material_builder, setup_builder, state)

    # Startup overview
    log_startup_overview(config, experiments, names, x0, lower, upper, state)

    println("--- Starting Ferrite Parameter Fitter ---")
    println("Optimizing Parameters: ", names)
    println("Bounds Lower: ", lower)
    println("Bounds Upper: ", upper)
    append_progress_log(state, "Optimizer initialized parameters=$(names) lower=$(lower) upper=$(upper)")

    # Optimization Engine Setup
    method = config["Optimization"]["method"]
    max_iter = config["Optimization"]["max_iter"]

    best_params = copy(x0)
    best_error = Inf

    # Tracking setup for graceful interruption (Ctrl+C) and snapshots
    best_params_tracker = copy(x0)
    best_error_tracker = Ref(Inf)
    best_results_tracker = Ref{Dict{String,Any}}(Dict{String,Any}())
    tracker_lock = ReentrantLock()

    # Snapshot configuration
    save_best_every = Int(get(config["Optimization"], "save_best_every", 0))
    save_best_mode = string(get(config["Optimization"], "save_best_mode", "plots"))
    preview_plot_every = Int(get(get(config, "Output", Dict()), "preview_plot_every", 0))
    last_snapshot_error = Ref(Inf)

    # Graceful stop signal that also works in multithreaded runs, where Ctrl+C
    # may be delivered to a worker thread with no handler and crash the process:
    # creating a `STOP` file in the run's output directory ends the optimization
    # through the same best-so-far finalization as Ctrl+C.
    stop_file = joinpath(out_dir, "STOP")
    println("To stop the run gracefully at any time, create the file: $stop_file")

    tracked_obj = function (x)
        if isfile(stop_file)
            append_progress_log(state, "STOP file detected at $stop_file. Ending the optimization gracefully.")
            throw(InterruptException())
        end
        # 1. Objective Evaluation (Outside lock)
        err, results, iter_val = objective_function(x, names, config, experiments, material_builder, setup_builder, state)

        # Variables to capture state for I/O if needed
        do_io = false
        local snap_err, snap_params, snap_results
        local time_for_snap, time_for_prev, has_improv

        # 2. CRITICAL SECTION: Fast and minimal
        lock(tracker_lock) do
            if err < best_error_tracker[]
                best_error_tracker[] = err
                best_params_tracker .= x
                best_results_tracker[] = results # O(1) pointer swap
            end

            # Evaluate triggers
            time_for_snap = (save_best_every > 0) && (iter_val % save_best_every == 0)
            time_for_prev = (preview_plot_every > 0) && (iter_val % preview_plot_every == 0)
            has_improv    = (best_error_tracker[] < last_snapshot_error[])

            if (time_for_snap && has_improv) || time_for_prev
                if !isempty(best_results_tracker[])
                    do_io = true
                    if time_for_snap && has_improv
                        last_snapshot_error[] = best_error_tracker[]
                    end
                    # Capture current best state for processing outside the lock
                    snap_err = best_error_tracker[]
                    snap_params = copy(best_params_tracker)
                    snap_results = best_results_tracker[] # Shallow copy
                end
            end
        end

        # 3. I/O, PLOTTING, AND ALLOCATIONS (Outside the lock)
        if do_io
            # Build parameter dictionary
            params_dict = Dict{String,Float64}()
            for (name, val) in config["Parameters"]
                params_dict[name] = haskey(val, "start") ? Float64(val["start"]) : 0.0
            end
            for (i, name) in enumerate(names)
                params_dict[name] = snap_params[i]
            end
            apply_formulas!(params_dict, config)

            # --- Physical Snapshot (File Export) ---
            if time_for_snap && has_improv
                println("\n--- Intermediate Snapshot (Objective Evaluation $iter_val) ---")
                println("Current Best Error: ", snap_err)
                
                snap_path = joinpath(out_dir, "intermediate_best.toml")
                save_best_params(state, snap_path, params_dict, snap_err, config)
            end

            # --- Results Export / Interactive Preview ---
            do_export = (time_for_snap && has_improv && save_best_mode != "params")

            if do_export || time_for_prev
                if time_for_prev && !do_export
                    println("\n--- Updating Interactive Plot Preview (Evaluation $iter_val) ---")
                end

                try
                    export_and_plot_results(
                        config, experiments, params_dict, material_builder, setup_builder, out_dir; 
                        cached_results  = snap_results, 
                        show_plot       = time_for_prev,
                        force_skip_vtk  = (do_export && save_best_mode == "plots"),
                        partial_failed_candidates = state.partial_failed_candidates
                    )
                catch e
                    if e isa Base.IOError
                        @warn "Snapshot/Preview export failed (resource busy). Skipping this iteration's export."
                    else
                        rethrow(e)
                    end
                end
            end
        end
        return err
    end

    local res = nothing
    interrupted = false
    try
        if method == "BlackBoxOptim"
            opt_space = [(lower[i], upper[i]) for i in eachindex(names)]
            pop_size = get(config["Optimization"], "pop_size", 50)
            res = BlackBoxOptim.bboptimize(tracked_obj;
                SearchRange=opt_space,
                NumDimensions=length(names),
                PopulationSize=pop_size,
                MaxSteps=max_iter,
                Method=:adaptive_de_rand_1_bin_radiuslimited)
            best_params = BlackBoxOptim.best_candidate(res)
            best_error = BlackBoxOptim.best_fitness(res)

        elseif method == "ParticleSwarm"
            pop_size = get(config["Optimization"], "pop_size", 16)
            inner_optimizer = ParticleSwarm(lower, upper, pop_size)
            opt_opts = Optim.Options(iterations=max_iter, show_trace=true)

            res = optimize(tracked_obj, x0, inner_optimizer, opt_opts)
            best_params = Optim.minimizer(res)
            best_error = Optim.minimum(res)

        else
            inner_optimizer = NelderMead()
            opt_opts = Optim.Options(iterations=max_iter, show_trace=true)

            res = optimize(tracked_obj, lower, upper, x0, Fminbox(inner_optimizer), opt_opts)
            best_params = Optim.minimizer(res)
            best_error = Optim.minimum(res)
        end
    catch e
        if contains_interrupt_exception(e) || (method == "BlackBoxOptim" && is_blackboxoptim_empty_archive_error(e))
            interrupted = true
            println("\n" * "="^80)
            println(" [!] OPTIMIZATION INTERRUPTED BY USER (Ctrl+C).")
            println("     Moving to final export with best-so-far parameters...")
            println("="^80 * "\n")
            if is_blackboxoptim_empty_archive_error(e)
                append_progress_log(state, "BlackBoxOptim returned an empty-archive BoundsError after interrupt. Treating it as a user interrupt.")
            end
            append_progress_log(state, "Optimization interrupted by user. Proceeding to final export with best-so-far parameters.")

            best_params .= best_params_tracker
            best_error = best_error_tracker[]
            if best_error == Inf
                println("No candidate strictly evaluated yet. Defaulting to initial parameters.")
                best_error = NaN
            end
        else
            rethrow(e)
        end
    end

    println("--- Optimization Complete ---")
    println("Best Error: ", best_error)
    println("Best Parameters: ", best_params)
    append_progress_log(state, "Optimization complete best_error=$best_error best_params=$(best_params)")

    # Save best parameters config
    best_params_dict = Dict{String,Float64}()
    for (name, val) in config["Parameters"]
        best_params_dict[name] = haskey(val, "start") ? Float64(val["start"]) : 0.0
    end
    for (i, name) in enumerate(names)
        best_params_dict[name] = best_params[i]
    end
    apply_formulas!(best_params_dict, config)

    # Checked QP mode: verify the single-point path against full FE at the optimum.
    final_check_qp_solver(experiments, config, material_builder, setup_builder, state, best_params_dict)

    best_params_path = joinpath(out_dir, "best_parameters.toml")
    save_best_params(state, best_params_path, best_params_dict, best_error, config)
    println("Saved best parameters to ", best_params_path)
    append_progress_log(state, "Saved best parameters to best_params_path=$best_params_path")

    # Clean up intermediate_best.toml — no longer needed after the final file is written
    snap_path = joinpath(out_dir, "intermediate_best.toml")
    isfile(snap_path) && rm(snap_path; force=true)
    if interrupted && isempty(best_results_tracker[])
        @warn "No completed candidate results are available after interrupt; skipping final result export."
        append_progress_log(state, "Skipped final export after interrupt because no completed candidate results were available.")
    else
        success = false
        while !success
            try
                export_and_plot_results(config, experiments, best_params_dict, material_builder, setup_builder, out_dir; cached_results=best_results_tracker[], show_plot=false, partial_failed_candidates=state.partial_failed_candidates)
                success = true
            catch e
                if e isa Base.IOError
                    @warn "Final export failed (file locked or busy). Please close any open files in the output directory (e.g. Excel, ParaView, Image Viewer)! Retrying in 5 seconds..."
                    sleep(5)
                else
                    rethrow(e)
                end
            end
        end
        append_progress_log(state, "Exported results to out_dir=$out_dir")
    end

    final_out_dir, end_stamp = finalize_run_results_dir(out_dir, "optim", start_stamp)
    state.progress_log_path = joinpath(final_out_dir, "Progress.log")
    append_progress_log(state, "Optimization run finalized final_out_dir=$final_out_dir end_stamp=$end_stamp")

    return best_error, best_params
end
