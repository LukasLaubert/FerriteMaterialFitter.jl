const QUANTITY_ALIASES = Dict(
    "time" => "Time",
    "t" => "Time",
    "disp" => "Disp",
    "displacement" => "Disp",
    "u" => "Disp",
    "force" => "Force",
    "f" => "Force",
    "reaction" => "Force",
    "load" => "Force",
    "stress" => "Stress",
    "cauchy" => "Stress",
    "sigma" => "Stress",
    "s" => "Stress",
    "strain" => "Strain",
    "epsilon" => "Strain",
    "eps" => "Strain",
    "e" => "Strain",
    "shear" => "Strain",
    "gamma" => "Strain",
)

const ROLE_ALIASES = Dict(
    "input" => "input",
    "in" => "input",
    "target" => "target",
    "output" => "target",
    "out" => "target",
)

const FACTOR_HEADERS = Set(["factor", "active"])
const SLOPE_FACTOR_HEADERS = Set(["slopefactor", "activeslope", "slopeactive", "factorslope"])

function parse_numeric_cell(x; default=NaN)
    if is_blank_cell(x)
        return default
    end
    try
        return parse_float_like(x)
    catch
        return default
    end
end

function split_header_tokens(header::AbstractString)
    text = strip(string(header))
    unit = ""
    if occursin(r"\[[^\]]+\]", text)
        m = match(r"\[([^\]]+)\]", text)
        unit = isnothing(m) ? "" : strip(m.captures[1])
    elseif occursin("/", text)
        unit = strip(split(text, "/")[end])
    end

    clean = replace(lowercase(text), r"\[[^\]]+\]" => "")
    clean = replace(clean, "/" => " ")
    clean = replace(clean, "_" => " ")
    clean = replace(clean, "-" => " ")
    tokens = [strip(t) for t in split(clean) if !isempty(strip(t))]
    return tokens, unit
end

function canonical_quantity_name(header::AbstractString)
    tokens, unit = split_header_tokens(header)
    isempty(tokens) && return nothing

    quantity = nothing
    direction = nothing
    for token in tokens
        nt = normalize_text(token)
        if isnothing(quantity) && haskey(QUANTITY_ALIASES, nt)
            quantity = QUANTITY_ALIASES[nt]
        elseif nt in ("x", "y", "z", "xx", "yy", "zz", "xy", "yx", "xz", "zx", "yz", "zy")
            direction = uppercase(nt)
        end
    end

    isnothing(quantity) && return nothing
    quantity == "Time" && return Dict("kind" => "Time", "name" => "Time", "direction" => "", "unit" => unit)

    dir_suffix = isnothing(direction) ? "" : "_" * direction
    return Dict(
        "kind" => quantity,
        "name" => quantity * dir_suffix,
        "direction" => isnothing(direction) ? "" : direction,
        "unit" => unit,
    )
end

function role_value(cell)
    is_blank_cell(cell) && return ""
    return get(ROLE_ALIASES, normalize_text(cell), "")
end

function factor_header_kind(header::AbstractString)
    norm = normalize_text(header)
    norm in FACTOR_HEADERS && return "factor"
    norm in SLOPE_FACTOR_HEADERS && return "slope_factor"
    return ""
end

function detect_header_rows(data)
    for row in axes(data, 1)
        time_hits = 0
        quantity_hits = 0
        for col in axes(data, 2)
            cell = data[row, col]
            is_blank_cell(cell) && continue
            meta = canonical_quantity_name(string(cell))
            if !isnothing(meta)
                meta["kind"] == "Time" && (time_hits += 1)
                meta["kind"] != "Time" && (quantity_hits += 1)
            elseif factor_header_kind(string(cell)) != ""
                quantity_hits += 1
            end
        end
        if time_hits >= 1 && quantity_hits >= 1
            role_row = row < lastindex(data, 1) ? row + 1 : 0
            has_roles = role_row > 0 && any(col -> role_value(data[role_row, col]) != "", axes(data, 2))
            return row, has_roles ? role_row : 0
        end
    end
    error("Could not detect header row in experiment sheet.")
end

# Returns the canonical key that was applied (or nothing if the row was not a setting).
# `seen_keys` is mutated to track which keys have been set so far for duplicate detection.
function parse_sheet_settings!(exp_conf::Dict{String,Any}, data, row::Int,
    seen_keys::Union{Set{String},Nothing}=nothing,
    dup_warnings::Union{Vector{String},Nothing}=nothing,
    sheetname::String="")
    size(data, 2) < 2 && return nothing
    key_cell = data[row, 1]
    val_cell = data[row, 2]
    is_blank_cell(key_cell) && return nothing
    canonical = lookup_alias(string(key_cell), CONFIG_KEY_ALIASES)
    isnothing(canonical) && return nothing

    # Duplicate-key detection
    if !isnothing(seen_keys) && canonical in seen_keys
        msg = "CRITICAL WARNING sheet=`$sheetname` row=$row: setting `$(string(key_cell))` (`$canonical`) is defined MORE THAN ONCE. The LATTER value (`$(string(val_cell))`) will be used and the earlier one is silently overwritten!"
        @warn msg
        isnothing(dup_warnings) || push!(dup_warnings, msg)
    end
    isnothing(seen_keys) || push!(seen_keys, canonical)

    runtime = get!(exp_conf, "Runtime", Dict{String,Any}())
    geom = get!(exp_conf, "Geometry", Dict{String,Any}())
    output = get!(exp_conf, "Output", Dict{String,Any}())
    optim = get!(exp_conf, "Optimization", Dict{String,Any}())

    if canonical == "dimensions"
        geom["dimensions"] = parse_dimensions_value(val_cell)
    elseif canonical == "num_elements"
        geom["nels"] = parse_dimensions_value(val_cell; integers=true)
    elseif canonical == "interpolation_order"
        geom["interpolation_order"] = Int(round(parse_float_like(val_cell)))
    elseif canonical == "element_type"
        geom["element_type"] = parse_element_type_value(val_cell)
    elseif canonical == "num_simsteps"
        runtime["num_simsteps"] = Int(round(parse_float_like(val_cell)))
    elseif canonical == "start_timestep"
        runtime["start_timestep"] = parse_optional_float(val_cell)
    elseif canonical == "max_timestep"
        runtime["max_timestep"] = parse_optional_float(val_cell)
    elseif canonical == "min_timestep"
        runtime["min_timestep"] = parse_float_like(val_cell)
    elseif canonical == "max_halvings"
        runtime["max_halvings"] = Int(round(parse_float_like(val_cell)))
    elseif canonical == "max_sim_steps"
        runtime["max_sim_steps"] = Int(round(parse_float_like(val_cell)))
    elseif canonical == "solver"
        runtime["solver"] = lowercase(strip(string(val_cell)))
    elseif canonical == "timestep_increase_factor"
        runtime["timestep_increase_factor"] = parse_float_like(val_cell)
    elseif canonical == "newton_max_iters"
        runtime["newton_max_iters"] = Int(round(parse_float_like(val_cell)))
    elseif canonical == "newton_tol"
        runtime["newton_tol"] = parse_float_like(val_cell)
    elseif canonical == "error_factor"
        runtime["error_factor"] = parse_float_like(val_cell)
    elseif canonical == "slope_error_factor"
        runtime["slope_error_factor"] = parse_float_like(val_cell)
    elseif canonical == "penalty_value"
        runtime["penalty_value"] = parse_float_like(val_cell)
    elseif canonical == "adaptive_timestep"
        runtime["adaptive_timestep"] = parse_bool_like(val_cell)
    elseif canonical == "allow_lateral_contraction"
        val = parse_bool_like(val_cell)
        runtime["allow_lateral_contraction_x"] = val
        runtime["allow_lateral_contraction_y"] = val
        runtime["allow_lateral_contraction_z"] = val
    elseif canonical == "plane_stress"
        val = parse_bool_like(val_cell)
        runtime["is_plane_stress"] = val
        runtime["is_plane_strain"] = !val
    elseif canonical == "plane_strain"
        val = parse_bool_like(val_cell)
        runtime["is_plane_stress"] = !val
        runtime["is_plane_strain"] = val
    elseif canonical == "allow_lateral_contraction_x"
        runtime["allow_lateral_contraction_x"] = parse_bool_like(val_cell)
    elseif canonical == "allow_lateral_contraction_y"
        runtime["allow_lateral_contraction_y"] = parse_bool_like(val_cell)
    elseif canonical == "allow_lateral_contraction_z"
        runtime["allow_lateral_contraction_z"] = parse_bool_like(val_cell)
    elseif canonical == "boundary_handling"
        runtime["boundary_handling"] = parse_boundary_handling(val_cell)
    elseif canonical == "relative_error"
        optim["relative_error"] = parse_bool_like(val_cell)
    elseif canonical == "save_plots"
        output["save_plots"] = parse_bool_like(val_cell)
    elseif canonical == "save_input_plots"
        output["save_input_plots"] = parse_bool_like(val_cell)
    elseif canonical == "save_csv"
        output["save_csv"] = parse_bool_like(val_cell)
    elseif canonical == "save_vtk"
        output["save_vtk"] = parse_bool_like(val_cell)
    elseif canonical == "include_targets_in_csv"
        output["include_targets_in_csv"] = parse_bool_like(val_cell)
    elseif canonical == "include_inputs_in_csv"
        output["include_inputs_in_csv"] = parse_bool_like(val_cell)
    elseif canonical == "include_mismatch_in_csv"
        output["include_mismatch_in_csv"] = parse_bool_like(val_cell)
    elseif canonical == "vtk_mode"
        output["vtk_mode"] = string(val_cell)
    elseif canonical == "preview_plot_every"
        output["preview_plot_every"] = Int(round(parse_float_like(val_cell)))
    end
    return canonical
end

function parse_quantity_columns(data, header_row::Int, role_row::Int, time_col::Int)
    columns = Vector{Dict{String,Any}}()
    for col in time_col:lastindex(data, 2)
        header_cell = data[header_row, col]
        is_blank_cell(header_cell) && continue
        header = strip(string(header_cell))
        factor_kind = factor_header_kind(header)
        if factor_kind != ""
            push!(columns, Dict("kind" => factor_kind, "header" => header, "col" => col))
            continue
        end

        meta = canonical_quantity_name(header)
        isnothing(meta) && continue
        role = role_row > 0 ? role_value(data[role_row, col]) : ""
        push!(columns, Dict(
            "kind" => "quantity",
            "header" => header,
            "col" => col,
            "role" => role,
            "meta" => meta,
        ))
    end
    return columns
end

function assign_factor_columns!(columns, sheetname::String)
    warnings = String[]
    for (idx, colinfo) in enumerate(columns)
        if colinfo["kind"] == "quantity"
            colinfo["factor_col"] = nothing
            colinfo["slope_factor_col"] = nothing
            if idx > 1 && columns[idx-1]["kind"] == "factor"
                colinfo["factor_col"] = columns[idx-1]["col"]
            elseif get(colinfo, "role", "") == "target"
                push!(warnings, "WARNING sheet=$sheetname column=$(colinfo["col"]) header=`$(colinfo["header"])`: no factor column given; defaulting to factor 1.")
            end
            if idx > 1 && columns[idx-1]["kind"] == "slope_factor"
                colinfo["slope_factor_col"] = columns[idx-1]["col"]
            elseif idx > 2 && columns[idx-2]["kind"] == "slope_factor" && columns[idx-1]["kind"] == "factor"
                colinfo["slope_factor_col"] = columns[idx-2]["col"]
            end
        end
    end
    return warnings
end

function detect_time_column(data, header_row::Int)
    time_cols = Int[]
    for col in axes(data, 2)
        cell = data[header_row, col]
        is_blank_cell(cell) && continue
        meta = canonical_quantity_name(string(cell))
        !isnothing(meta) && meta["kind"] == "Time" && push!(time_cols, col)
    end
    length(time_cols) == 1 || error("Expected exactly one time column, found $(length(time_cols)).")
    return only(time_cols)
end

function build_series(values::Vector{Float64}, default_fill::Float64=NaN)
    return [isfinite(v) ? v : default_fill for v in values]
end

function parse_experiment_sheet(filepath::String, sheetname::String, global_config::Dict)
    xf = XLSX.readxlsx(filepath)
    data = xf[sheetname][:]
    header_row, role_row = detect_header_rows(data)
    data_start = role_row > 0 ? role_row + 1 : header_row + 1
    time_col = detect_time_column(data, header_row)
    columns = parse_quantity_columns(data, header_row, role_row, time_col)
    warnings = assign_factor_columns!(columns, sheetname)

    exp_conf = Dict{String,Any}(
        "_name" => sheetname,
        "_sheetname" => sheetname,
        "Geometry" => deepcopy(get(global_config["Model"], "Geometry", Dict{String,Any}())),
        "Runtime" => deepcopy(get(global_config, "Runtime", Dict{String,Any}())),
        "inputs" => String[],
        "outputs" => String[],
    )

    raw_times = Float64[]
    row_index = Int[]
    seen_settings_keys = Set{String}()
    dup_warnings = String[]
    for row in data_start:lastindex(data, 1)
        parse_sheet_settings!(exp_conf, data, row, seen_settings_keys, dup_warnings, sheetname)
        tval = parse_numeric_cell(data[row, time_col])
        if isfinite(tval)
            push!(raw_times, tval)
            push!(row_index, row)
        end
    end
    # Merge duplicate-key warnings into the main warnings list early so they're always visible
    prepend!(warnings, dup_warnings)
    isempty(raw_times) && error("No time data found in sheet `$sheetname`.")

    df = DataFrame(Time=raw_times)
    input_specs = Vector{Dict{String,Any}}()
    target_specs = Vector{Dict{String,Any}}()
    parsed_unknown_headers = String[]

    for colinfo in columns
        colinfo["kind"] == "quantity" || continue
        meta = colinfo["meta"]
        values = [parse_numeric_cell(data[row, colinfo["col"]]) for row in row_index]
        name = meta["name"]
        df[!, name] = values

        role = get(colinfo, "role", "")
        if meta["kind"] == "Time"
            exp_conf["_time_spec"] = meta
            continue
        elseif role == "input"
            push!(input_specs, Dict(
                "name" => name,
                "kind" => meta["kind"],
                "direction" => meta["direction"],
                "unit" => meta["unit"],
                "values" => Float64.(values),
                "header" => colinfo["header"],
            ))
            push!(exp_conf["inputs"], name)
        elseif role == "target"
            factors = if isnothing(colinfo["factor_col"])
                ones(length(row_index))
            else
                Float64[is_blank_cell(data[row, colinfo["factor_col"]]) ? 0.0 : parse_numeric_cell(data[row, colinfo["factor_col"]]; default=0.0) for row in row_index]
            end
            slope_factors = if isnothing(colinfo["slope_factor_col"])
                fill(NaN, length(row_index))
            else
                Float64[is_blank_cell(data[row, colinfo["slope_factor_col"]]) ? 0.0 : parse_numeric_cell(data[row, colinfo["slope_factor_col"]]; default=0.0) for row in row_index]
            end

            if !isnothing(colinfo["factor_col"]) && all(f -> !isfinite(f) || iszero(f), factors)
                push!(warnings, "CRITICAL WARNING sheet=$sheetname column=$(colinfo["col"]) header=`$(colinfo["header"])`: target column has a factor column but all factors are zero or empty; this target will be skipped.")
                continue
            end

            # Skip target columns where ALL values are NaN/missing
            if all(!isfinite, values)
                push!(warnings, "WARNING sheet=$sheetname column=$(colinfo["col"]) header=`$(colinfo["header"])`: target column has all missing/NaN values; skipping.")
                continue
            end

            push!(target_specs, Dict(
                "name" => name,
                "kind" => meta["kind"],
                "direction" => meta["direction"],
                "unit" => meta["unit"],
                "values" => Float64.(values),
                "factors" => Float64.(factors),
                "slope_factors" => Float64.(slope_factors),
            ))
            push!(exp_conf["outputs"], name)
        elseif meta["kind"] != "Time"
            push!(parsed_unknown_headers, "$(sheetname)!R$(header_row)C$(colinfo["col"])=`$(colinfo["header"])`")
        end
    end

    length(input_specs) == 1 || error("Sheet `$sheetname` must define exactly one input column, found $(length(input_specs)).")
    input_spec = only(input_specs)
    exp_conf["_loaded_data"] = df
    exp_conf["_input_spec"] = input_spec
    exp_conf["_target_specs"] = target_specs
    exp_conf["_warnings"] = warnings
    exp_conf["_ignored_headers"] = parsed_unknown_headers
    # Determine truncated total time based on active factors
    active_times = Float64[]
    for spec in target_specs
        f_idx = findlast(x -> isfinite(x) && !iszero(x), spec["factors"])
        s_idx = findlast(x -> isfinite(x) && !iszero(x), spec["slope_factors"])
        last_active = max(something(f_idx, 0), something(s_idx, 0))
        if last_active > 0
            push!(active_times, raw_times[last_active])
        end
    end

    full_total_time = maximum(raw_times)
    auto_total_time = isempty(active_times) ? full_total_time : maximum(active_times)

    if auto_total_time < full_total_time
        @info "Experiment `$sheetname`: Truncating simulation duration from $(full_total_time)s to $(auto_total_time)s (last active data point detected)."
    end

    exp_conf["total_time"] = auto_total_time
    exp_conf["raw_time_points"] = copy(raw_times)
    exp_conf["first_time_step"] = length(raw_times) > 1 ? raw_times[2] : raw_times[1]

    direction = input_spec["direction"]
    isempty(direction) && error("Input column in sheet `$sheetname` does not specify a direction.")
    header = string(input_spec["header"])
    is_simple = occursin(r"(?i)simple", input_spec["kind"]) || occursin(r"(?i)simple", header)
    is_explicit_free_shear = occursin(r"(?i)(free|end|cantilever|structural).*shear|shear.*(free|end|cantilever|structural)", header)
    if length(direction) == 1 || (length(direction) == 2 && direction[1] == direction[2])
        exp_conf["load_case"] = "normal"
        exp_conf["face_normal_axis"] = lowercase(string(direction[1]))
        exp_conf["load_component"] = lowercase(string(direction[1]))
    else
        # Off-diagonal strain inputs such as `Strain XY` represent a
        # macroscopic shear strain by default. The old end-displacement shear
        # mode remains available through explicit names like `free shear XY`.
        exp_conf["load_case"] = (is_simple || (input_spec["kind"] == "Strain" && !is_explicit_free_shear)) ? "simple_shear" : "shear"
        exp_conf["face_normal_axis"] = lowercase(string(direction[1]))
        exp_conf["load_component"] = lowercase(string(direction[2]))
    end
    exp_conf["control"] = input_spec["kind"]

    analyze_2d_geometry!(exp_conf["Geometry"], "Experiment Sheet '$sheetname'")
    return exp_conf
end

function load_experiment_data_xlsx(filepath::String, sheetname::String)
    global_config = endswith(lowercase(filepath), ".xlsx") ? load_config(filepath) : Dict{String,Any}()
    exp_conf = parse_experiment_sheet(filepath, sheetname, global_config)
    return exp_conf["_loaded_data"], exp_conf["inputs"], exp_conf["outputs"]
end

function load_experiment_data(filepath::String)
    # Legacy CSV loader
    df = CSV.read(filepath, DataFrame; delim='\t', footerskip=0, header=false)
    if ncol(df) == 3
        rename!(df, [:Time, :Input, :Output])
    else
        @warn "Experimental data in $filepath does not have 3 columns. Using default names."
    end
    return df
end

function apply_exclusion(df::DataFrame, exclusions::Vector)
    # exclusions: vector of [start_time, end_time]
    mask = trues(nrow(df))
    for range in exclusions
        t_start, t_end = range[1], range[2]
        mask .&= .!((df.Time .>= t_start) .& (df.Time .<= t_end))
    end
    return df[mask, :]
end

function interpolate_series(source_time::Vector{Float64}, source_values::Vector{Float64}, query_time::Vector{Float64})
    if isempty(source_time) || isempty(source_values) || length(source_time) != length(source_values)
        return fill(NaN, length(query_time))
    end
    # Ensure times are unique and monotonic for the interpolation
    perm = sortperm(source_time)
    t_sorted = source_time[perm]
    y_sorted = source_values[perm]

    unique_idx = [1; findall(diff(t_sorted) .> 1e-12) .+ 1]
    t_uniq = t_sorted[unique_idx]
    y_uniq = y_sorted[unique_idx]

    if length(t_uniq) < 2
        return fill(NaN, length(query_time))
    end

    # Create the interpolation object with Flat boundary conditions (extrapolate to nearest point)
    itp = LinearInterpolation(t_uniq, y_uniq, extrapolation_bc=Interpolations.Flat())

    return itp.(query_time)
end

function compute_error(sim_time::Vector{Float64}, sim_output::Vector{Float64}, exp_time::Vector{Float64}, exp_output::Vector{Float64}; relative=true, metric="L2")
    if isempty(exp_time) || isempty(sim_time)
        return NaN
    end

    # We only interpolate the simulation onto the experimental time points
    sim_interp = interpolate_series(sim_time, sim_output, exp_time)

    diff = sim_interp .- exp_output
    if relative
        ref_scale = max(maximum(abs.(exp_output)), eps())
        denom = max.(abs.(exp_output), 0.05 * ref_scale)
        diff ./= denom
    end

    if uppercase(metric) == "L1"
        return sum(abs.(diff)) / length(diff)
    elseif uppercase(metric) == "L_INF" || uppercase(metric) == "LMAX"
        return maximum(abs.(diff))
    else # Default to L2
        return sum(diff .^ 2) / length(diff)
    end
end

function compute_central_difference(time::Vector{Float64}, values::Vector{Float64})
    n = length(time)
    n == 0 && return Float64[]
    n == 1 && return [0.0]
    slopes = zeros(Float64, n)
    if n >= 2
        slopes[1] = (values[2] - values[1]) / max(time[2] - time[1], eps())
        slopes[end] = (values[end] - values[end-1]) / max(time[end] - time[end-1], eps())
    end
    for i in 2:(n-1)
        slopes[i] = (values[i+1] - values[i-1]) / max(time[i+1] - time[i-1], eps())
    end
    return slopes
end

function rms_scale(values::Vector{Float64})
    isempty(values) && return 1.0
    return max(sqrt(sum(abs2, values) / length(values)), eps())
end

function compute_target_error(sim_time::Vector{Float64}, sim_values::Vector{Float64}, target_spec::Dict, exp_conf::Dict)
    exp_time = Float64.(exp_conf["raw_time_points"])
    exp_values = Float64.(target_spec["values"])
    value_factor = interpolate_series(exp_time, Float64.(target_spec["factors"]), sim_time)

    valid = findall(i -> isfinite(sim_values[i]) && isfinite(value_factor[i]), eachindex(sim_values))
    isempty(valid) && return 0.0
    sim_vec = sim_values[valid]
    time_vec = sim_time[valid]
    factor_vec = value_factor[valid]
    exp_interp = interpolate_series(exp_time, exp_values, time_vec)

    value_scale = rms_scale(exp_values)
    value_residual = factor_vec .* ((sim_vec .- exp_interp) ./ value_scale)
    err = sum(abs2, value_residual) / length(value_residual)

    global_slope_factor = get(exp_conf["Runtime"], "slope_error_factor", 0.0)
    slope_series = target_spec["slope_factors"]
    has_slope_column = any(isfinite, slope_series)
    if global_slope_factor == 0 || !has_slope_column || length(time_vec) < 3
        return err
    end

    slope_factor = interpolate_series(exp_time, Float64.(replace(slope_series, NaN => 0.0)), time_vec)
    sim_slope = compute_central_difference(time_vec, sim_vec)
    exp_slope = compute_central_difference(time_vec, exp_interp)
    slope_scale = rms_scale(compute_central_difference(exp_time, exp_values))
    inner = 2:(length(time_vec)-1)
    isempty(inner) && return err
    slope_residual = slope_factor[inner] .* ((sim_slope[inner] .- exp_slope[inner]) ./ slope_scale)
    return err + global_slope_factor * (sum(abs2, slope_residual) / length(slope_residual))
end

function compute_experiment_error(sim_time::Vector{Float64}, sim_output::Dict{String,Vector{Float64}}, exp_conf::Dict)
    total = 0.0
    runtime = get(exp_conf, "Runtime", Dict{String,Any}())
    value_factor = get(runtime, "error_factor", 1.0)
    for spec in get(exp_conf, "_target_specs", Vector{Dict{String,Any}}())
        name = spec["name"]
        haskey(sim_output, name) || continue
        total += value_factor * compute_target_error(sim_time, sim_output[name], spec, exp_conf)
    end
    return total
end
