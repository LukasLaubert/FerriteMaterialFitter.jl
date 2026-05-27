using Plots
using DataFrames
using CSV


function export_and_plot_results(config::Dict, experiments::Vector{Dict}, best_params::Dict{String,Float64}, material_builder::Function, setup_builder::Function, out_dir::String; cached_results::Union{Dict,Nothing}=nothing, show_plot::Bool=false, force_skip_vtk::Bool=false, partial_failed_candidates::Union{Dict,Nothing}=nothing)
    if isempty(experiments)
        @warn "No experiments loaded; skipping result export and plotting."
        return
    end
    mkpath(out_dir)
    output_options = get_output_options(config)
    if force_skip_vtk
        output_options["save_vtk"] = false
    end
    # Only clean up old output files when we're actually exporting (not on preview-only calls)
    is_exporting = output_options["save_csv"] || output_options["save_plots"] || output_options["save_input_plots"] || output_options["save_vtk"]
    if is_exporting
        for item in readdir(out_dir; join=true)
            bn = basename(item)
            if isdir(item) && startswith(bn, "vtk_")
                rm(item; recursive=true, force=true)
            elseif isfile(item) && startswith(bn, "BestFit_") && (endswith(bn, ".csv") || endswith(bn, ".png") || endswith(bn, ".vtu") || endswith(bn, ".pvtu") || endswith(bn, ".pvd"))
                rm(item; force=true)
            end
        end
    end
    model_config = get(config, "Model", Dict())

    # 1. Gather all individual targets to give each one a perfect, isolated graph (prevents Force vs Strain axis smashing)
    all_targets = []
    for exp in experiments
        for col in get(exp, "outputs", ["Output"])
            push!(all_targets, (exp, col))
        end
    end

    n_plots = length(all_targets)
    ncols = max(1, ceil(Int, sqrt(n_plots)))
    nrows = ceil(Int, n_plots / ncols)
    need_plot = output_options["save_plots"] || show_plot
    p = need_plot ? plot(layout=(nrows, ncols), size=(450 * ncols, 320 * nrows), plot_title="Best Fit vs Time") : nothing
    p_response = output_options["save_input_plots"] ? plot(layout=(nrows, ncols), size=(450 * ncols, 320 * nrows), plot_title="Best Fit vs Input") : nothing

    sim_results = Dict{String,Dict{String,Any}}()

    for (i, exp_config) in enumerate(experiments)
        name = exp_config["_name"]
        exp_df = exp_config["_loaded_data"]
        diagnostics = nothing
        is_failed = false
        if !output_options["save_vtk"] && !isnothing(cached_results) && haskey(cached_results, name)
            sim_time, sim_input, sim_output = cached_results[name]
        else
            sim_run = run_simulation(
                best_params,
                exp_config,
                model_config,
                material_builder,
                setup_builder;
                return_diagnostics=output_options["save_vtk"],
                penalty_mode=true,
            )
            
            # Handle potential penalty/failure. Failed VTK-enabled runs may
            # return diagnostics as the fourth item and :penalty as the fifth.
            is_failed = sim_run[end] === :penalty
            sim_time, sim_input, sim_output = sim_run[1], sim_run[2], sim_run[3]
            if output_options["save_vtk"] && length(sim_run) >= 4 && sim_run[4] isa Dict
                diagnostics = sim_run[4]
            end

            if is_failed && output_options["save_vtk"] && !isnothing(partial_failed_candidates) && !haskey(something(cached_results, Dict()), name) && haskey(partial_failed_candidates, name)
                candidate = partial_failed_candidates[name]
                candidate_params = candidate["params"]
                candidate_error = candidate["error"]
                @warn "Snapshot: Experiment `$name` failed for selected parameters. Re-running best tracked partial failed candidate for export only." partial_error=candidate_error
                sim_run = run_simulation(
                    candidate_params,
                    exp_config,
                    model_config,
                    material_builder,
                    setup_builder;
                    return_diagnostics=true,
                    penalty_mode=true,
                )
                is_failed = sim_run[end] === :penalty
                sim_time, sim_input, sim_output = sim_run[1], sim_run[2], sim_run[3]
                diagnostics = (length(sim_run) >= 4 && sim_run[4] isa Dict) ? sim_run[4] : nothing
            end
            
            if is_failed
                @warn "Snapshot: Experiment `$name` failed to converge. Plotting partial results."
            end
        end

        sim_results[name] = Dict(
            "exp_df" => exp_df,
            "sim_time" => sim_time,
            "sim_input" => sim_input,
            "sim_output" => sim_output,
            "diagnostics" => diagnostics,
            "is_failed" => is_failed
        )

        if output_options["save_csv"]
            res_df = DataFrame(Time=sim_time)

            if output_options["include_inputs_in_csv"]
                input_col = first(get(exp_config, "inputs", ["Input"]))
                res_df[!, String(input_col)] = sim_input
            end

            for spec in get(exp_config, "_target_specs", Vector{Dict{String,Any}}())
                col_name = spec["name"]
                haskey(sim_output, col_name) || continue
                sim_vec = sim_output[col_name]
                unit = get(spec, "unit", "")
                unit_suffix = isempty(unit) ? "" : " / $unit"
                sim_name = "Sim_" * col_name
                res_df[!, sim_name] = sim_vec
                exp_interp = interpolate_series(Float64.(exp_config["raw_time_points"]), Float64.(spec["values"]), sim_time)
                if output_options["include_targets_in_csv"]
                    res_df[!, "Exp_"*col_name] = exp_interp
                end
                if output_options["include_mismatch_in_csv"]
                    res_df[!, "Mismatch_"*col_name * unit_suffix] = sim_vec .- exp_interp
                end
            end

            CSV.write(joinpath(out_dir, "BestFit_SimulationData_$name.csv"), res_df)
        end

        if output_options["save_vtk"] && !isnothing(diagnostics)
            if is_failed
                failed_at = get(diagnostics, "failed_at_time", missing)
                last_ok = get(diagnostics, "last_converged_time", isempty(sim_time) ? missing : sim_time[end])
                @warn "Snapshot: Exporting partial VTK for experiment `$name` through time $last_ok; failed at $failed_at."
            end
            export_simulation_vtk(out_dir, name, diagnostics; vtk_mode=output_options["vtk_mode"], partial=is_failed)
        end
    end

    # Plotting loop
    for (idx, (exp_config, col)) in enumerate(all_targets)
        name = exp_config["_name"]
        result = sim_results[name]
        exp_df = result["exp_df"]
        sim_time = result["sim_time"]
        sim_input = result["sim_input"]
        sim_output = result["sim_output"]

        target_time = Float64.(exp_config["raw_time_points"])
        time_spec = get(exp_config, "_time_spec", Dict())
        time_unit = get(time_spec, "unit", "")
        xlabel_time = isempty(time_unit) ? "Time" : "Time / $time_unit"

        input_col_name = first(get(exp_config, "inputs", ["Input"]))
        input_unit = get(exp_config["_input_spec"], "unit", "")
        x_label = isempty(input_unit) ? String(input_col_name) : "$(input_col_name) / $input_unit"

        sim_vec = Float64.(sim_output[String(col)])
        # Get unit from target spec if available
        spec_match = findfirst(spec -> spec["name"] == String(col), get(exp_config, "_target_specs", Vector{Dict{String,Any}}()))
        unit = !isnothing(spec_match) ? get(exp_config["_target_specs"][spec_match], "unit", "") : ""
        ylabel_str = isempty(unit) ? String(col) : "$(col) / $unit"
        
        # Determine failure status for title
        is_failed = get(result, "is_failed", false)
        title_suffix = is_failed ? " (FAILED)" : ""
        full_title = "Exp: $name | Target: $col" * title_suffix

        # 1. Plot Experimental (Background)
        target_spec_idx = findfirst(spec -> spec["name"] == String(col), get(exp_config, "_target_specs", Vector{Dict{String,Any}}()))
        if !isnothing(target_spec_idx)
            spec = exp_config["_target_specs"][target_spec_idx]
            target_vec = Float64.(spec["values"])
            if need_plot
                plot!(p, target_time, target_vec, label="Exp $col", linestyle=:dash, linewidth=2, subplot=idx, title=full_title, xlabel=xlabel_time, ylabel=ylabel_str)
            end
            if output_options["save_input_plots"]
                exp_input = Float64.(exp_config["_input_spec"]["values"])
                plot!(p_response, exp_input, target_vec, label="Exp $col", linestyle=:dash, linewidth=2, subplot=idx, title=full_title, xlabel=x_label, ylabel=ylabel_str)
            end
        end

        # 2. Plot Simulation (Foreground)
        if need_plot
            plot!(p, sim_time, sim_vec, label="Sim $col", linewidth=2, subplot=idx)
        end
        if output_options["save_input_plots"]
            plot!(p_response, sim_input, sim_vec, label="Sim $col", linewidth=2, subplot=idx)
        end
    end

    for idx in (n_plots+1):(nrows*ncols)
        if need_plot
            plot!(p, [NaN], [NaN], subplot=idx, legend=false, grid=false, framestyle=:none, showaxis=false)
        end
        if output_options["save_input_plots"]
            plot!(p_response, [NaN], [NaN], subplot=idx, legend=false, grid=false, framestyle=:none, showaxis=false)
        end
    end

    if output_options["save_plots"]
        savefig(p, joinpath(out_dir, "BestFit_Overview.png"))
    end
    if output_options["save_input_plots"]
        savefig(p_response, joinpath(out_dir, "BestFit_InputOverview.png"))
    end
    
    if show_plot && !isnothing(p)
        display(p)
    end
    
    println("Saved graphs and simulation data to: $out_dir")
end
