# Optimizer.jl - core optimization director using Optim/BlackBoxOptim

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
    base_final_dir = joinpath(dirname(run_dir), "results_$(run_kind)_$(start_stamp)_$(end_stamp)")

    # Windows may briefly retain file handles; retry with forced GC
    max_retries = 5
    final_dir = base_final_dir
    for attempt in 1:max_retries
        try
            # Close any potential lingering handles from this process
            GC.gc()

            final_dir = base_final_dir
            suffix_idx = 2
            while ispath(final_dir)
                final_dir = "$(base_final_dir)_$(suffix_idx)"
                suffix_idx += 1
            end
            mv(run_dir, final_dir)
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

function _format_toml_float(v::Real)
    x = Float64(v)
    isnan(x) && return "nan"
    isinf(x) && return x > 0 ? "inf" : "-inf"
    return repr(x)
end

function _format_toml_key(name::AbstractString)
    occursin(r"^[A-Za-z0-9_-]+$", name) && return String(name)
    return "\"" * escape_string(String(name)) * "\""
end

function save_best_params(state::OptimizationState, filepath::String, params_dict::Dict, error_val::Float64, config::Dict)
    lock(state.lock) do
        open(filepath, "w") do io
            # Write a header
            write(io, "# FerriteMaterialFitter - Best Parameters\n")
            write(io, "# Generated on: $(Dates.now())\n")
            write(io, "_BestErrorVal = $(_format_toml_float(error_val))\n\n")

            # Write parameters in original XLSX order
            param_rows = get(config, "_parameter_rows", Vector{Dict{String,Any}}())
            if !isempty(param_rows)
                # Standard section
                for row in param_rows
                    name = row["name"]
                    val = get(params_dict, name, NaN)
                    write(io, "$(_format_toml_key(name)) = $(_format_toml_float(val))\n")
                end

                # Plain value section for copy-paste (valid TOML multiline string)
                write(io, "\n_CopyPasteValues = \"\"\"\n")
                for row in param_rows
                    name = row["name"]
                    val = get(params_dict, name, NaN)
                    write(io, "$(_format_toml_float(val))\n")
                end
                write(io, "\"\"\"\n")
            else
                for name in sort!(collect(keys(params_dict)))
                    write(io, "$(_format_toml_key(string(name))) = $(_format_toml_float(params_dict[name]))\n")
                end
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

function load_experiments_for_config(config_path::String, config::Dict, state::OptimizationState=OptimizationState())
    experiments = Dict[]
    if get(config, "_config_format", "") == "xlsx"
        xlsx_file = config["_config_path"]
        println("Auto-discovering experiments from: ", xlsx_file)
        xf = XLSX.readxlsx(xlsx_file)
        for sheetname in XLSX.sheetnames(xf)
            startswith(sheetname, "_") && continue
            sheetname == get(config, "_material_model_name", "") && continue
            !isnothing(material_registry_key(sheetname)) && continue
            lowercase(sheetname) == "config" && continue
            try
                exp_conf = parse_experiment_sheet(xf, sheetname, config)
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
            haskey(exp_conf, "_target_specs") || error("TOML experiment `$exp_name` has no `_target_specs`; TOML configs with legacy `data_file` CSV loading are no longer supported — use xlsx workbooks.")
            exp_conf["total_time"] = Float64(get(exp_conf, "total_time", 1.0))
            push!(experiments, exp_conf)
            append_progress_log(state, "Loaded experiment name=$exp_name total_time=$(exp_conf["total_time"])")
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
    is_plane_stress = resolve_is_plane_stress(geom, runtime)
    mat_params["is_2d"] = is_2d ? 1.0 : 0.0
    mat_params["is_plane_stress"] = is_plane_stress ? 1.0 : 0.0
    return mat_params
end

function validate_material_builder!(config::Dict, material_builder::Function; params_override::Dict{String,Float64}=Dict{String,Float64}())
    params = start_parameter_dict(config; params_override=params_override)
    model_name = get(config, "_material_model_name", get(config, "_material_registry_key", "?"))
    try
        mat = material_builder(material_params_for_config(params, config))
        if !(mat isa FerriteSolidMechanics.AbstractMaterial)
            error("builder returned $(typeof(mat)); expected FerriteSolidMechanics.AbstractMaterial")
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
    push!(lines, "  Max iterations:    $(get(opt, "max_iter", "N/A")) (PSO: generations; BlackBoxOptim: MaxSteps/evaluations; NelderMead/Fminbox: inner iterations)")
    push!(lines, "  Pop size:          $(get(opt, "pop_size", "N/A")) (PSO/BlackBoxOptim only)")
    push!(lines, "  Seed:              $(get(opt, "seed", 0)) (0 = nondeterministic optimizer sampling)")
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
    push!(lines, "  VTU mode:          $(get(out_cfg, "vtk_mode", "final"))")
    push!(lines, "  Save plots:        $(get(out_cfg, "save_plots", true))")
    push!(lines, "  Save CSV:          $(get(out_cfg, "save_csv", true))")
    push!(lines, "  Save VTU:          $(get(out_cfg, "save_vtk", true))")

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

    # Config warnings (e.g. duplicate keys)
    cfg_warnings = get(config, "_config_warnings", String[])
    if !isempty(cfg_warnings)
        push!(lines, "")
        for w in cfg_warnings
            push!(lines, "  ⚠  $w")
        end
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
        time_spec = get(exp, "_time_spec", Dict())
        t_unit = get(time_spec, "unit", "")
        t_unit_str = isempty(t_unit) ? "" : " / $t_unit"

        raw_times = get(exp, "raw_time_points", Float64[])
        t_start_str = isempty(raw_times) ? "?" : string(first(raw_times))
        push!(lines, "    Time range$t_unit_str:    [$t_start_str, $(get(exp, "total_time", "?"))]")
        push!(lines, "    Data points:   $(length(raw_times))")
        enforced_times = get(exp, "enforced_times", Float64[])
        if !isempty(enforced_times)
            push!(lines, "    Enforced pts:  $(length(enforced_times))")
        end

        input_spec = get(exp, "_input_spec", Dict())
        if !isempty(input_spec)
            push!(lines, "    Input:         $(get(input_spec, "kind", "?")) $(get(input_spec, "direction", "?"))$(get(input_spec, "unit", "") == "" ? "" : " / " * input_spec["unit"])")
        end
        push!(lines, "    Load case:     $(get(exp, "load_case", "?")) | face_normal=$(get(exp, "face_normal_axis", "?")) | load_comp=$(get(exp, "load_component", "?"))")
        exp_family = get(exp_geom, "element_type", element_family)
        push!(lines, "    Cell type:     $(concrete_element_type_name(exp_family, get(exp_geom, "is_2d", false)))")

        target_specs = get(exp, "_target_specs", [])
        for spec in target_specs
            has_factor = get(spec, "has_factor_col", false)
            has_slope = any(isfinite, get(spec, "slope_factors", []))
            push!(lines, "    Target:        $(get(spec, "kind", "?")) $(get(spec, "direction", "?"))$(get(spec, "unit", "") == "" ? "" : " / " * spec["unit"])  factor=$(has_factor ? "yes" : "default=1")  slope_factor=$(has_slope ? "yes" : "no")")
        end

        # Tab-specific overrides
        exp_runtime = get(exp, "Runtime", Dict())
        overrides = String[]
        for key in sort!(collect(string.(keys(exp_runtime))))
            startswith(key, "_") && continue
            if exp_runtime[key] != get(runtime, key, nothing)
                push!(overrides, "$key=$(exp_runtime[key])")
            end
        end
        for key in sort!(collect(string.(keys(exp_geom))))
            startswith(key, "_") && continue
            if exp_geom[key] != get(geom, key, nothing)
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

function _run_single_execution(config_path::String, material_builder::Union{Function,Nothing}=nothing, setup_builder::Function=default_build_fe_setup; params_override::Dict{String,Float64}=Dict{String,Float64}(), run_kind::String="single", cached_results::Union{Dict,Nothing}=nothing)
    configure_interrupt_handling!()
    state = OptimizationState()
    config = load_config(config_path; allow_custom_material=!isnothing(material_builder))
    material_builder = resolve_material_builder(config, material_builder)
    out_dir, start_stamp = make_run_results_dir(dirname(config_path), run_kind)
    initialize_progress_log(state, out_dir, "Single run ($run_kind) started config_path=$config_path start_stamp=$start_stamp")

    params = start_parameter_dict(config; params_override=params_override)
    validate_material_builder!(config, material_builder; params_override=params_override)

    experiments = load_experiments_for_config(config_path, config, state)
    isnothing(cached_results) && calibrate_qp_solver!(experiments, config, material_builder, setup_builder, state; params=params)

    # Startup overview (using all params as "active" names for display)
    names, x0, lower, upper = get_optimization_bounds(config)
    log_startup_overview(config, experiments, names, x0, lower, upper, state)

    append_progress_log(state, "Single run parameters=$(format_params_ordered(params, config))")
    save_best_params(state, joinpath(out_dir, "$(run_kind)_parameters.toml"), params, NaN, config)

    max_io_retries = 12
    for attempt in 1:max_io_retries
        try
            export_and_plot_results(config, experiments, params, material_builder, setup_builder, out_dir; cached_results=cached_results)
            break
        catch e
            if e isa Base.IOError && attempt < max_io_retries
                @warn "Export failed (file locked or busy by another software). Please close any open files in the output directory (e.g. Excel, ParaView, Image Viewer). Retrying in 5 seconds (attempt $attempt/$max_io_retries)..."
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


    # 3. Simulate each experiment serially; solver backends parallelize across candidate evaluations
    penalty_value = Float64(get(get(config, "Runtime", Dict()), "penalty_value", 1e9))
    # Tiny deterministic tie-breaker nudges flat Nelder-Mead plateaus without swamping real errors
    penalty_nudge = max(1e-6, 16 * eps(penalty_value)) * (1.0 + 1e-4 * mod(iter_val, 10_000))
    errors = zeros(length(experiments))
    # Thread-safe buffer for results
    collected_results_arr = Vector{Any}(fill(nothing, length(experiments)))
    model_config = get(config, "Model", Dict())

    evaluate_experiment! = function (i)
        exp_config = experiments[i]
        err = penalty_value + penalty_nudge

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
                errors[i] = penalty_value + penalty_nudge
                return
            end

            sim_time, sim_input, sim_output = result[1], result[2], result[3]
            collected_results_arr[i] = (exp_config["_name"], (sim_time, sim_input, sim_output))

            err = compute_experiment_error(sim_time, sim_output, exp_config)
            if !isfinite(err)
                err = penalty_value + penalty_nudge
            end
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

    # Parallel execution natively queued across available CPU threads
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

    # Reassemble the thread-safe results array back into the expected Dictionary
    collected_results = Dict{String,Any}()
    for item in collected_results_arr
        if item !== nothing
            collected_results[item[1]] = item[2]
        end
    end

    # Calculate the average error across all targets in all experiments
    total_error = 0.0
    total_targets = 0
    for i in eachindex(experiments)
        exp_err = isfinite(errors[i]) ? errors[i] : (penalty_value + penalty_nudge)
        total_error += exp_err
        exp_config = experiments[i]
        total_targets += max(1, length(get(exp_config, "_target_specs", [])))
    end
    avg_error = total_targets > 0 ? (total_error / total_targets) : Inf

    # Log to CSV
    log_history(state, iter_val, avg_error, params, names)
    append_progress_log(state, "Objective evaluation iteration=$iter_val avg_error=$avg_error params=$(format_params_ordered(params, config))")

    return avg_error, collected_results, iter_val
end

function _parse_best_mode(mode_lc::String)
    if any(kw -> occursin(kw, mode_lc), ("exist", "curr", "csv", "rescore"))
        return :existing_csv
    elseif any(kw -> occursin(kw, mode_lc), ("rerun", "eval", "sim")) || endswith(mode_lc, "_re") || endswith(mode_lc, "-re")
        return :rerun
    end
    return :stored
end

function _extract_numeric_params(raw::Dict)
    return Dict{String,Float64}(
        k => Float64(v) for (k, v) in raw if !startswith(k, "_") && v isa Number
    )
end

function _params_signature(override::Dict{String,Float64})
    ks = sort!(collect(keys(override)))
    return Tuple((k, override[k]) for k in ks)
end

function _collect_best_candidates(search_root::String; skip_best_reruns::Bool=false)
    candidates = NamedTuple{(:path, :dir, :error, :mtime, :data),Tuple{String,String,Float64,Float64,Dict}}[]
    skipped_invalid = 0
    for (root, _, files) in walkdir(search_root)
        for f in files
            if f == "best_parameters.toml" || f == "intermediate_best.toml"
                path = joinpath(root, f)
                try
                    raw = TOML.parsefile(path)
                    err_val = Float64(get(raw, "_BestErrorVal", Inf))
                    if skip_best_reruns && startswith(basename(root), "results_best_") && isnan(err_val)
                        continue
                    end
                    push!(candidates, (path=path, dir=root, error=err_val, mtime=stat(path).mtime, data=raw))
                catch
                    skipped_invalid += 1
                    continue
                end
            end
        end
    end
    return candidates, skipped_invalid
end

function _series_data_matches(csv_vals::Vector{Float64}, cur_vals::Vector{Float64}; rtol::Float64=1e-3, atol::Float64=1e-9)
    length(csv_vals) == length(cur_vals) || return false, Inf
    fin = findall(i -> isfinite(csv_vals[i]) && isfinite(cur_vals[i]), eachindex(csv_vals))
    isempty(fin) && return true, 0.0
    ref_scale = rms_scale(cur_vals[fin])
    tol = max(atol, rtol * ref_scale)
    max_diff = 0.0
    for i in fin
        d = abs(csv_vals[i] - cur_vals[i])
        d > max_diff && (max_diff = d)
    end
    return max_diff <= tol, max_diff
end

function _rescore_candidate_from_csv(run_dir::String, experiments::Vector{Dict})
    warnings = String[]
    total_error = 0.0
    total_targets = 0
    folder_label = basename(run_dir)

    for exp_conf in experiments
        exp_name = exp_conf["_name"]
        csv_path = joinpath(run_dir, "BestFit_SimulationData_$(exp_name).csv")
        if !isfile(csv_path)
            return false, Inf, warnings, "missing `BestFit_SimulationData_$(exp_name).csv`"
        end

        df = try
            CSV.read(csv_path, DataFrame)
        catch e
            return false, Inf, warnings, "failed to read `BestFit_SimulationData_$(exp_name).csv`: $e"
        end
        col_names = Set(string.(names(df)))
        if !("Time" in col_names) || nrow(df) == 0
            return false, Inf, warnings, "CSV for `$exp_name` has no valid `Time` column"
        end

        sim_time = Float64.(df[!, "Time"])
        exp_total = Float64(exp_conf["total_time"])
        if sim_time[end] < exp_total - 1e-6 * max(1.0, exp_total)
            return false, Inf, warnings, "CSV for `$exp_name` ends at t=$(sim_time[end]) < current total_time=$(exp_total)"
        end

        # Verify saved input curve matches current workbook input (when present in CSV)
        inputs = get(exp_conf, "inputs", String[])
        if !isempty(inputs)
            input_col = String(first(inputs))
            if input_col in col_names
                csv_in = Float64.(df[!, input_col])
                cur_in = Float64[input_value_at(exp_conf, t) for t in sim_time]
                in_mask = findall(t -> t <= exp_total + 1e-12, sim_time)
                ok_in, max_diff = _series_data_matches(csv_in[in_mask], cur_in[in_mask])
                if !ok_in
                    push!(warnings, "CSV input `$input_col` in `$folder_label` (`$exp_name`) differs from current workbook input (max diff = $(@sprintf("%.3g", max_diff))); saved simulation data may be stale — consider `mode=\"best_rerun\"`.")
                end
            end
        end

        sim_output = Dict{String,Vector{Float64}}()
        target_specs = get(exp_conf, "_target_specs", Vector{Dict{String,Any}}())
        for spec in target_specs
            col_name = spec["name"]
            sim_col = "Sim_" * col_name
            if !(sim_col in col_names)
                return false, Inf, warnings, "missing column `$sim_col` in `BestFit_SimulationData_$(exp_name).csv`"
            end
            sim_output[col_name] = Float64.(df[!, sim_col])

            # Verify saved reference target matches current workbook target (when present in CSV)
            exp_col = "Exp_" * col_name
            if exp_col in col_names
                csv_exp = Float64.(df[!, exp_col])
                cur_exp = interpolate_series(Float64.(exp_conf["raw_time_points"]), Float64.(spec["values"]), sim_time)
                t_mask = findall(t -> t <= exp_total + 1e-12, sim_time)
                ok_exp, max_diff = _series_data_matches(csv_exp[t_mask], cur_exp[t_mask])
                if !ok_exp
                    push!(warnings, "CSV target `$exp_col` in `$folder_label` (`$exp_name`) differs from current workbook target data (max diff = $(@sprintf("%.3g", max_diff))); saved simulation data may be stale — consider `mode=\"best_rerun\"`.")
                end
            end
        end

        exp_err = compute_experiment_error(sim_time, sim_output, exp_conf)
        if !isfinite(exp_err)
            return false, Inf, warnings, "recomputed error is non-finite for `$exp_name`"
        end
        total_error += exp_err
        total_targets += max(1, length(target_specs))
    end

    avg_error = total_targets > 0 ? (total_error / total_targets) : Inf
    return isfinite(avg_error), avg_error, warnings, ""
end

function _evaluate_candidate_params(params_override::Dict{String,Float64}, config::Dict, experiments::Vector{Dict}, material_builder::Function, setup_builder::Function)
    params = start_parameter_dict(config; params_override=params_override)
    model_config = get(config, "Model", Dict())
    errors = fill(Inf, length(experiments))
    collected_arr = Vector{Any}(fill(nothing, length(experiments)))
    failed = Threads.Atomic{Bool}(false)

    eval_exp! = function (i)
        exp_conf = experiments[i]
        try
            res = run_simulation(params, exp_conf, model_config, material_builder, setup_builder; penalty_mode=true)
            if length(res) >= 4 && res[end] === :penalty
                failed[] = true
                return
            end
            err = compute_experiment_error(res[1], res[3], exp_conf)
            if !isfinite(err)
                failed[] = true
                return
            end
            errors[i] = err
            collected_arr[i] = (exp_conf["_name"], (res[1], res[2], res[3]))
        catch err_obj
            contains_interrupt_exception(err_obj) && throw(InterruptException())
            failed[] = true
        end
    end

    if length(experiments) == 1
        eval_exp!(1)
    elseif length(experiments) > 1
        Threads.@threads for i in eachindex(experiments)
            eval_exp!(i)
        end
    end

    failed[] && return false, Inf, Dict{String,Any}()
    total_error = 0.0
    total_targets = 0
    collected_results = Dict{String,Any}()
    for i in eachindex(experiments)
        isfinite(errors[i]) || return false, Inf, Dict{String,Any}()
        total_error += errors[i]
        total_targets += max(1, length(get(experiments[i], "_target_specs", [])))
        if collected_arr[i] !== nothing
            collected_results[collected_arr[i][1]] = collected_arr[i][2]
        end
    end
    avg_error = total_targets > 0 ? (total_error / total_targets) : Inf
    return isfinite(avg_error), avg_error, collected_results
end

"""
    run_optimization(config_path; mode="")

`mode` keyword controls execution:
- `""` (default) or `"optim"` → full optimization
- contains `"test"`, `"init"`, `"start"`, or `"single"` → single run with **start** parameter values
- contains `"upper"` or `"max"`                         → single run with **upper bound** values
- contains `"lower"` or `"min"`                         → single run with **lower bound** values
- `"best"`                                              → picks the previous `best_parameters.toml` / `intermediate_best.toml` with the lowest stored `_BestErrorVal` and runs with those values
- `"best_rescore"`                                      → re-scores previous runs' saved simulation CSVs under the current workbook's factors/error settings (warning if input/target data changed) and runs with the best
- `"best_rerun"`                                        → re-simulates each unique previous candidate parameter set under the current workbook and exports the lowest newly computed error
"""
function run_optimization(config_path::String, material_builder::Union{Function,Nothing}=nothing, setup_builder::Function=default_build_fe_setup; mode::String="")
    configure_interrupt_handling!()
    state = OptimizationState()
    config = load_config(config_path; allow_custom_material=!isnothing(material_builder))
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
        best_strategy = _parse_best_mode(mode_lc)
        println("[mode=$mode] Scanning for previous best parameter files in subdirectories (strategy=$best_strategy)...")
        search_root = dirname(config_path)
        candidates, skipped_invalid = _collect_best_candidates(search_root; skip_best_reruns=(best_strategy != :stored))
        if skipped_invalid > 0
            @warn "[mode=$mode] Skipped $skipped_invalid unreadable or invalid TOML parameter file(s) under $search_root."
        end
        if isempty(candidates)
            error("[mode=$mode] No valid best_parameters.toml or intermediate_best.toml files found under $search_root")
        end

        if best_strategy == :stored
            sort!(candidates; by=c -> (c.error, -c.mtime))
            best_candidate = candidates[1]
            println("[mode=$mode] Selected file with lowest stored error ($(best_candidate.error)): $(best_candidate.path)")
            override = _extract_numeric_params(best_candidate.data)
            return _run_single_execution(config_path, material_builder, setup_builder; params_override=override, run_kind="best")

        elseif best_strategy == :existing_csv
            experiments = load_experiments_for_config(config_path, config, state)
            isempty(experiments) && error("[mode=$mode] No experiments loaded from workbook; cannot re-score saved CSVs.")

            sort!(candidates; by=c -> -c.mtime)
            scored = NamedTuple{(:path, :stored_error, :current_error, :mtime, :override, :warnings),Tuple{String,Float64,Float64,Float64,Dict{String,Float64},Vector{String}}}[]
            seen_sigs = Set{Any}()
            skipped_reasons = String[]

            for c in candidates
                override = _extract_numeric_params(c.data)
                sig = _params_signature(override)
                sig in seen_sigs && continue
                ok, curr_err, warns, skip_reason = _rescore_candidate_from_csv(c.dir, experiments)
                if ok
                    push!(seen_sigs, sig)
                    push!(scored, (path=c.path, stored_error=c.error, current_error=curr_err, mtime=c.mtime, override=override, warnings=warns))
                else
                    push!(skipped_reasons, "$(basename(c.dir)): $skip_reason")
                end
            end

            if !isempty(skipped_reasons)
                @warn "[mode=$mode] Skipped $(length(skipped_reasons)) candidate(s) without compatible saved CSVs:\n  - " * join(skipped_reasons, "\n  - ")
            end
            if isempty(scored)
                error("[mode=$mode] No previous runs had compatible saved simulation CSVs for the current experiments/targets. Use `mode=\"best_rerun\"` to re-simulate candidates or `mode=\"best\"` to use stored errors.")
            end

            sort!(scored; by=s -> (s.current_error, -s.mtime))
            println("[mode=$mode] Re-scored $(length(scored)) previous run(s) from saved CSVs under current workbook factors:")
            for (rank, s) in enumerate(scored)
                println(@sprintf("  [%d] current=%.6g (stored=%.6g)  %s", rank, s.current_error, s.stored_error, s.path))
                for w in s.warnings
                    @warn "[mode=$mode] $w"
                end
            end
            best_s = scored[1]
            println("[mode=$mode] Selected lowest current error ($(best_s.current_error)): $(best_s.path)")
            return _run_single_execution(config_path, material_builder, setup_builder; params_override=best_s.override, run_kind="best")

        else # :rerun
            experiments = load_experiments_for_config(config_path, config, state)
            isempty(experiments) && error("[mode=$mode] No experiments loaded from workbook; cannot re-evaluate candidates.")
            validate_material_builder!(config, material_builder)
            calibrate_qp_solver!(experiments, config, material_builder, setup_builder, state)

            # Deduplicate identical parameter sets before re-simulating (keep lowest stored error, then newest)
            sort!(candidates; by=c -> (c.error, -c.mtime))
            unique_candidates = typeof(candidates)()
            seen_sigs = Set{Any}()
            for c in candidates
                sig = _params_signature(_extract_numeric_params(c.data))
                sig in seen_sigs && continue
                push!(seen_sigs, sig)
                push!(unique_candidates, c)
            end

            println("[mode=$mode] Re-simulating $(length(unique_candidates)) unique previous candidate(s) under current workbook settings...")
            scored = NamedTuple{(:path, :stored_error, :current_error, :mtime, :override, :results),Tuple{String,Float64,Float64,Float64,Dict{String,Float64},Dict{String,Any}}}[]
            failed_count = 0
            for (idx, c) in enumerate(unique_candidates)
                override = _extract_numeric_params(c.data)
                ok, curr_err, res_cache = _evaluate_candidate_params(override, config, experiments, material_builder, setup_builder)
                if ok
                    println(@sprintf("  [%d/%d] current=%.6g (stored=%.6g)  %s", idx, length(unique_candidates), curr_err, c.error, c.path))
                    push!(scored, (path=c.path, stored_error=c.error, current_error=curr_err, mtime=c.mtime, override=override, results=res_cache))
                else
                    failed_count += 1
                    @warn "[mode=$mode] Candidate [$idx/$(length(unique_candidates))] failed or diverged under current settings: $(c.path)"
                end
            end

            if isempty(scored)
                error("[mode=$mode] None of the $(length(unique_candidates)) previous candidate(s) converged under the current workbook settings ($failed_count failed).")
            end

            sort!(scored; by=s -> (s.current_error, -s.mtime))
            best_s = scored[1]
            println("[mode=$mode] Selected lowest re-simulated error ($(best_s.current_error), stored=$(best_s.stored_error)): $(best_s.path)")
            return _run_single_execution(config_path, material_builder, setup_builder; params_override=best_s.override, run_kind="best", cached_results=best_s.results)
        end
    end

    if !isempty(mode_lc) && !occursin("optim", mode_lc)
        error("Unsupported run mode `$mode`. Supported: \"optim\" (default), \"test\"/\"init\", \"min\"/\"lower\", \"max\"/\"upper\", \"best\", \"best_rescore\", \"best_rerun\".")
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
    seed = Int(get(config["Optimization"], "seed", 0))
    if seed != 0
        Random.seed!(seed)
        append_progress_log(state, "Global RNG seeded with seed=$seed for stochastic optimizer sampling.")
    end

    best_params = copy(x0)
    best_error = Inf

    # Tracking setup for graceful interruption (Ctrl+C) and snapshots
    best_params_tracker = copy(x0)
    best_error_tracker = Ref(Inf)
    best_results_tracker = Ref{Dict{String,Any}}(Dict{String,Any}())
    tracker_lock = ReentrantLock()

    # Snapshot configuration
    save_best_every = Int(get(config["Optimization"], "save_best_every", 0))
    preview_plot_every = Int(get(get(config, "Output", Dict()), "preview_plot_every", 0))
    last_snapshot_error = Ref(Inf)

    # Dropping a STOP file lets a multithreaded run (or Windows session where Ctrl+C is delayed) finalize cleanly with the lowest error outputs so far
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
            do_export = (time_for_snap && has_improv)

            if do_export || time_for_prev
                if time_for_prev && !do_export
                    println("\n--- Updating Interactive Plot Preview (Evaluation $iter_val) ---")
                end

                try
                    export_and_plot_results(
                        config, experiments, params_dict, material_builder, setup_builder, out_dir;
                        cached_results = snap_results,
                        show_plot = time_for_prev,
                        force_skip_vtk = true,
                        preview_only = (!do_export && time_for_prev),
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
        if isempty(names)
            @info "No active (`default`) parameters to optimize; evaluating fixed/formula parameter set once."
            append_progress_log(state, "No active parameters to optimize; evaluating fixed/formula parameter set once.")
            best_params = Float64[]
            best_error = tracked_obj(Float64[])
        elseif method == "BlackBoxOptim"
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
            outer_iters = min(10, max(1, max_iter))
            opt_opts = Optim.Options(iterations=max_iter, outer_iterations=outer_iters, show_trace=true)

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

    # Checked QP mode: verify QP against full FE at the optimum
    final_check_qp_solver(experiments, config, material_builder, setup_builder, state, best_params_dict)

    best_params_path = joinpath(out_dir, "best_parameters.toml")
    save_best_params(state, best_params_path, best_params_dict, best_error, config)
    println("Saved best parameters to ", best_params_path)
    append_progress_log(state, "Saved best parameters to best_params_path=$best_params_path")

    # Clean up intermediate_best.toml — no longer needed after the final file is written
    snap_path = joinpath(out_dir, "intermediate_best.toml")
    isfile(snap_path) && rm(snap_path; force=true)
    # On interrupt with no finished candidate, rerun the lowest error parameters once so the final VTK snapshot exists
    wants_vtk = get(get(config, "Output", Dict()), "save_vtk", true)
    if interrupted && isempty(best_results_tracker[]) && !wants_vtk
        @warn "No completed candidate results are available after interrupt; skipping final result export."
        append_progress_log(state, "Skipped final export after interrupt because no completed candidate results were available.")
    else
        max_io_retries = 12
        for attempt in 1:max_io_retries
            try
                export_and_plot_results(config, experiments, best_params_dict, material_builder, setup_builder, out_dir; cached_results=best_results_tracker[], show_plot=false, partial_failed_candidates=state.partial_failed_candidates)
                break
            catch e
                if e isa Base.IOError && attempt < max_io_retries
                    @warn "Final export failed (file locked or busy). Please close any open files in the output directory (e.g. Excel, ParaView, Image Viewer)! Retrying in 5 seconds (attempt $attempt/$max_io_retries)..."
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

    # Remove the consumed STOP flag after finalization
    final_stop_file = joinpath(final_out_dir, "STOP")
    if isfile(final_stop_file)
        try
            rm(final_stop_file; force=true)
            append_progress_log(state, "Removed consumed STOP file: $final_stop_file")
        catch e
            @warn "Could not remove consumed STOP file: $final_stop_file" exception=(e, catch_backtrace())
        end
    end

    return best_error, best_params
end
