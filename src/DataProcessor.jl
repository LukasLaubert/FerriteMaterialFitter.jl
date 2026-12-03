const PRIMARY_QUANTITY_ALIASES = Dict(
    "time" => "Time",
    "disp" => "Disp",
    "displacement" => "Disp",
    "force" => "Force",
    "reaction" => "Force",
    "stress" => "Stress",
    "cauchy" => "Stress",
    "sigma" => "Stress",
    "pk1" => "NominalStress",
    "poisson" => "Poisson",
    "nu" => "Poisson",
    "strain" => "Strain",
    "epsilon" => "Strain",
    "eps" => "Strain",
    "gamma" => "Strain",
)

const SECONDARY_QUANTITY_ALIASES = Dict(
    "shear" => "Strain",
    "transverse" => "Poisson",
    "load" => "Force",
    "nominal" => "NominalStress",
    "t" => "Time",
    "u" => "Disp",
    "f" => "Force",
    "s" => "Stress",
    "e" => "Strain",
)

const QUANTITY_ALIASES = merge(SECONDARY_QUANTITY_ALIASES, PRIMARY_QUANTITY_ALIASES)

const ROLE_ALIASES = Dict(
    "input" => "input",
    "in" => "input",
    "target" => "target",
    "output" => "target",
    "out" => "target",
)

const FACTOR_HEADERS = Set(["factor", "active"])
const SLOPE_FACTOR_HEADERS = Set(["slopefactor", "activeslope", "slopeactive", "factorslope"])
const ENFORCE_HEADERS = Set(["enforce", "enforcestep", "enforcesteps", "forcestep", "forcesteps", "checkpoint", "checkpoints", "pin", "musthit"])

is_enforce_header(header::AbstractString) = normalize_text(header) in ENFORCE_HEADERS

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
    end

    text_no_brackets = replace(text, r"\[[^\]]+\]" => "")
    slash_idx = findfirst('/', text_no_brackets)
    if !isnothing(slash_idx)
        before_slash = text_no_brackets[1:prevind(text_no_brackets, slash_idx)]
        after_slash = text_no_brackets[nextind(text_no_brackets, slash_idx):end]
        if isempty(unit)
            unit = strip(after_slash)
        end
        clean = lowercase(before_slash)
    else
        clean = lowercase(text_no_brackets)
    end

    clean = replace(clean, "_" => " ")
    clean = replace(clean, "-" => " ")
    tokens = [strip(t) for t in split(clean) if !isempty(strip(t))]
    return tokens, unit
end

function canonical_quantity_name(header::AbstractString)
    tokens, unit = split_header_tokens(header)
    isempty(tokens) && return nothing

    primary_q = nothing
    secondary_q = nothing
    direction = nothing
    has_nominal = false

    for token in tokens
        nt = normalize_text(token)
        if nt in ("nominal", "engineering", "eng", "pk1")
            has_nominal = true
        end
        if isnothing(primary_q) && haskey(PRIMARY_QUANTITY_ALIASES, nt)
            primary_q = PRIMARY_QUANTITY_ALIASES[nt]
        elseif isnothing(secondary_q) && haskey(SECONDARY_QUANTITY_ALIASES, nt)
            secondary_q = SECONDARY_QUANTITY_ALIASES[nt]
        elseif nt in ("x", "y", "z", "xx", "yy", "zz", "xy", "yx", "xz", "zx", "yz", "zy")
            direction = uppercase(nt)
        end
    end

    quantity = isnothing(primary_q) ? secondary_q : primary_q
    isnothing(quantity) && return nothing
    if quantity == "Stress" && has_nominal
        quantity = "NominalStress"
    end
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

# Return applied canonical key or nothing; `seen_keys` tracks duplicates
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

    runtime = get!(exp_conf, "Runtime", Dict{String,Any}())
    geom = get!(exp_conf, "Geometry", Dict{String,Any}())
    output = get!(exp_conf, "Output", Dict{String,Any}())

    if !apply_shared_workbook_setting!(runtime, geom, output, canonical, val_cell)
        msg = "WARNING sheet=`$sheetname` row=$row: setting `$(string(key_cell))` (`$canonical`) is global-only and cannot be overridden per experiment; ignoring."
        @warn msg
        isnothing(dup_warnings) || push!(dup_warnings, msg)
        return nothing
    end

    # Duplicate-key detection
    if !isnothing(seen_keys) && canonical in seen_keys
        msg = "CRITICAL WARNING sheet=`$sheetname` row=$row: setting `$(string(key_cell))` (`$canonical`) is defined MORE THAN ONCE. The LATTER value (`$(string(val_cell))`) will be used and the earlier one is silently overwritten!"
        @warn msg
        isnothing(dup_warnings) || push!(dup_warnings, msg)
    end
    isnothing(seen_keys) || push!(seen_keys, canonical)
    return canonical
end

function parse_quantity_columns(data, header_row::Int, role_row::Int, time_col::Int)
    columns = Vector{Dict{String,Any}}()
    for col in time_col:lastindex(data, 2)
        header_cell = data[header_row, col]
        is_blank_cell(header_cell) && continue
        header = strip(string(header_cell))
        is_enforce_header(header) && continue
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
            for offset in 1:2
                idx - offset >= 1 || break
                prev = columns[idx-offset]
                prev["kind"] in ("factor", "slope_factor") || break
                if prev["kind"] == "factor" && isnothing(colinfo["factor_col"])
                    colinfo["factor_col"] = prev["col"]
                elseif prev["kind"] == "slope_factor" && isnothing(colinfo["slope_factor_col"])
                    colinfo["slope_factor_col"] = prev["col"]
                end
            end
            if isnothing(colinfo["factor_col"]) && get(colinfo, "role", "") == "target"
                push!(warnings, "WARNING sheet=$sheetname column=$(colinfo["col"]) header=`$(colinfo["header"])`: no factor column given; defaulting to factor 1.")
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

function detect_enforce_column(data, header_row::Int, sheetname::String)
    enforce_cols = Int[]
    for col in axes(data, 2)
        cell = data[header_row, col]
        is_blank_cell(cell) && continue
        is_enforce_header(string(cell)) && push!(enforce_cols, col)
    end
    length(enforce_cols) > 1 && error("Sheet `$sheetname` defines multiple `Enforce` columns ($(enforce_cols)); specify at most one.")
    return isempty(enforce_cols) ? nothing : only(enforce_cols)
end

function parse_experiment_sheet(filepath::String, sheetname::String, global_config::Dict)
    xf = XLSX.readxlsx(filepath)
    return parse_experiment_sheet(xf, sheetname, global_config)
end

function parse_experiment_sheet(xf::XLSX.XLSXFile, sheetname::String, global_config::Dict)
    data = xf[sheetname][:]
    header_row, role_row = detect_header_rows(data)
    data_start = role_row > 0 ? role_row + 1 : header_row + 1
    time_col = detect_time_column(data, header_row)
    enforce_col = detect_enforce_column(data, header_row, sheetname)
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
    geom_overridden = Set{String}()
    for row in axes(data, 1)
        if row != header_row && row != role_row
            applied = parse_sheet_settings!(exp_conf, data, row, seen_settings_keys, dup_warnings, sheetname)
            if applied in ("dimensions", "num_elements")
                push!(geom_overridden, applied)
            end
        end
        if row >= data_start
            tval = parse_numeric_cell(data[row, time_col])
            if isfinite(tval)
                push!(raw_times, tval)
                push!(row_index, row)
            end
        end
    end
    # Merge duplicate-key warnings into the main warnings list early so they are always visible
    prepend!(warnings, dup_warnings)
    isempty(raw_times) && error("No time data found in sheet `$sheetname`.")

    df = DataFrame(Time=raw_times)
    input_specs = Vector{Dict{String,Any}}()
    target_specs = Vector{Dict{String,Any}}()
    parsed_unknown_headers = String[]
    seen_target_names = Set{String}()

    for colinfo in columns
        colinfo["kind"] == "quantity" || continue
        meta = colinfo["meta"]
        values = [parse_numeric_cell(data[row, colinfo["col"]]) for row in row_index]
        name = meta["name"]

        role = get(colinfo, "role", "")
        if meta["kind"] == "Time"
            exp_conf["_time_spec"] = meta
            continue
        elseif role == "input"
            df[!, name] = values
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
            has_factor_col = !isnothing(colinfo["factor_col"])
            factors = if !has_factor_col
                ones(length(row_index))
            else
                Float64[is_blank_cell(data[row, colinfo["factor_col"]]) ? 0.0 : parse_numeric_cell(data[row, colinfo["factor_col"]]; default=0.0) for row in row_index]
            end
            slope_factors = if isnothing(colinfo["slope_factor_col"])
                fill(NaN, length(row_index))
            else
                Float64[is_blank_cell(data[row, colinfo["slope_factor_col"]]) ? 0.0 : parse_numeric_cell(data[row, colinfo["slope_factor_col"]]; default=0.0) for row in row_index]
            end

            all_val_zero = has_factor_col && all(f -> !isfinite(f) || iszero(f), factors)
            all_slope_zero = isnothing(colinfo["slope_factor_col"]) || all(f -> !isfinite(f) || iszero(f), slope_factors)
            if all_val_zero && all_slope_zero
                push!(warnings, "CRITICAL WARNING sheet=$sheetname column=$(colinfo["col"]) header=`$(colinfo["header"])`: target column has a factor column but all factors and slope factors are zero or empty; this target will be skipped.")
                continue
            end

            # Skip target columns where ALL values are NaN/missing
            if all(!isfinite, values)
                push!(warnings, "WARNING sheet=$sheetname column=$(colinfo["col"]) header=`$(colinfo["header"])`: target column has all missing/NaN values; skipping.")
                continue
            end

            bad_active_rows = findall(i -> !isfinite(values[i]) && ((isfinite(factors[i]) && !iszero(factors[i])) || (isfinite(slope_factors[i]) && !iszero(slope_factors[i]))), eachindex(values))
            if !isempty(bad_active_rows)
                push!(warnings, "WARNING sheet=$sheetname column=$(colinfo["col"]) header=`$(colinfo["header"])`: $(length(bad_active_rows)) active row(s) have missing/NaN values and will be skipped in error evaluation.")
            end

            unique_name = name
            if unique_name in seen_target_names
                suffix_idx = 2
                while "$(name)_$(suffix_idx)" in seen_target_names
                    suffix_idx += 1
                end
                unique_name = "$(name)_$(suffix_idx)"
                push!(warnings, "WARNING sheet=$sheetname column=$(colinfo["col"]) header=`$(colinfo["header"])`: duplicate target name `$name`; renamed to `$unique_name` to avoid overwriting.")
            end
            push!(seen_target_names, unique_name)

            df[!, unique_name] = values
            push!(target_specs, Dict(
                "name" => unique_name,
                "kind" => meta["kind"],
                "direction" => meta["direction"],
                "unit" => meta["unit"],
                "values" => Float64.(values),
                "factors" => Float64.(factors),
                "slope_factors" => Float64.(slope_factors),
                "has_factor_col" => has_factor_col,
            ))
            push!(exp_conf["outputs"], unique_name)
        elseif meta["kind"] != "Time"
            push!(parsed_unknown_headers, "$(sheetname)!R$(header_row)C$(colinfo["col"])=`$(colinfo["header"])`")
        end
    end

    length(input_specs) == 1 || error("Sheet `$sheetname` must define exactly one input column, found $(length(input_specs)).")
    input_spec = only(input_specs)
    lowercase(input_spec["kind"]) in ("disp", "strain", "force", "stress", "nominalstress") || error("Sheet `$sheetname`: input kind `$(input_spec["kind"])` cannot drive a simulation; use Disp/Strain/Force/Stress/NominalStress. Poisson is a TARGET-only kind.")
    # Poisson TARGET validation: axial+lateral pair (XY = -eps_yy/eps_xx) or single axial axis (X averages both transverse strains)
    for spec in target_specs
        lowercase(spec["kind"]) == "poisson" || continue
        dir = uppercase(spec["direction"])
        ((length(dir) == 1 && dir[1] in "XYZ") || (length(dir) == 2 && dir[1] != dir[2] && dir[1] in "XYZ" && dir[2] in "XYZ")) || error("Sheet `$sheetname`: Poisson target `$(spec["name"])` needs an axial axis or axial+lateral pair from X, Y, Z (e.g. poisson_x or poisson_xy); got `$dir`.")
    end
    # Masked-step INFO: factor 0 rows skip the error but still simulate; mask Poisson axial~=0 steps
    for spec in target_specs
        f = spec["factors"]
        n_masked = count(x -> !isfinite(x) || iszero(x), f)
        n_masked > 0 && push!(warnings, "INFO sheet=$sheetname target=`$(spec["name"])`: $(n_masked)/$(length(f)) steps masked by factor 0 (incl. blank cells); these steps are skipped in the error.")
        if lowercase(spec["kind"]) == "poisson"
            ax_1 = string(uppercase(spec["direction"])[1])
            axial_ref = if lowercase(input_spec["kind"]) in ("strain", "disp") && uppercase(input_spec["direction"]) in (ax_1, ax_1 * ax_1)
                Float64.(input_spec["values"])
            else
                Float64[]
            end
            isempty(axial_ref) && push!(warnings, "INFO sheet=$sheetname target=`$(spec["name"])`: Poisson axial axis does not match the `$(input_spec["name"])` input; ensure the input drives the axial direction.")
            oref = findall(i -> isfinite(axial_ref[i]) && abs(axial_ref[i]) <= 1e-12 && isfinite(f[i]) && !iszero(f[i]), eachindex(axial_ref))
            !isempty(oref) && push!(warnings, "INFO sheet=$sheetname target=`$(spec["name"])`: $(length(oref)) steps have ~zero axial input but nonzero factor (rows $(oref)); set factor 0 there to avoid ratio noise.")
        end
    end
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
    next_t_idx = findfirst(t -> t > raw_times[1] + 1e-12, raw_times)
    exp_conf["first_time_step"] = isnothing(next_t_idx) ? auto_total_time : raw_times[next_t_idx]

    enforced_times = Float64[]
    ignored_enforced_after_end = 0
    if !isnothing(enforce_col)
        for (i, row) in enumerate(row_index)
            cell = data[row, enforce_col]
            is_blank_cell(cell) && continue
            if parse_bool_like(cell)
                t = raw_times[i]
                if t > auto_total_time + 1e-12
                    ignored_enforced_after_end += 1
                elseif t > 1e-12
                    push!(enforced_times, t)
                end
            end
        end
        sort!(enforced_times)
        dedup_enforced = Float64[]
        for t in enforced_times
            if isempty(dedup_enforced) || t - dedup_enforced[end] > 1e-12
                push!(dedup_enforced, t)
            end
        end
        enforced_times = dedup_enforced
        if ignored_enforced_after_end > 0
            push!(warnings, "INFO sheet=$sheetname: ignored $ignored_enforced_after_end enforced row(s) after truncated total_time=$(auto_total_time).")
        end
    end
    exp_conf["enforced_times"] = enforced_times
    exp_conf["_input_itp"] = build_linear_itp(raw_times, Float64.(input_spec["values"]))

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
        # Off-diagonal Strain XY means macroscopic shear; `free shear XY` keeps the legacy mode
        exp_conf["load_case"] = (is_simple || (input_spec["kind"] == "Strain" && !is_explicit_free_shear)) ? "simple_shear" : "shear"
        exp_conf["face_normal_axis"] = lowercase(string(direction[1]))
        exp_conf["load_component"] = lowercase(string(direction[2]))
    end
    exp_conf["control"] = input_spec["kind"]

    analyze_2d_geometry!(exp_conf["Geometry"], "Experiment Sheet '$sheetname'"; overridden_keys=geom_overridden)
    return exp_conf
end

function build_linear_itp(source_time::AbstractVector{<:Real}, source_values::AbstractVector{<:Real}; skip_nonfinite::Bool=true)
    if isempty(source_time) || isempty(source_values) || length(source_time) != length(source_values)
        return nothing
    end
    if !skip_nonfinite && any(i -> !isfinite(source_time[i]) || !isfinite(source_values[i]), eachindex(source_time))
        return nothing
    end

    t_clean = Float64[]
    y_clean = Float64[]
    sizehint!(t_clean, length(source_time))
    sizehint!(y_clean, length(source_values))
    for i in eachindex(source_time)
        t = Float64(source_time[i])
        y = Float64(source_values[i])
        if isfinite(t) && isfinite(y)
            push!(t_clean, t)
            push!(y_clean, y)
        end
    end
    length(t_clean) < 2 && return nothing

    if !issorted(t_clean)
        perm = sortperm(t_clean)
        t_clean = t_clean[perm]
        y_clean = y_clean[perm]
    end

    t_uniq = Float64[t_clean[1]]
    y_uniq = Float64[y_clean[1]]
    for i in 2:length(t_clean)
        if t_clean[i] - t_uniq[end] > 1e-12
            push!(t_uniq, t_clean[i])
            push!(y_uniq, y_clean[i])
        end
    end
    length(t_uniq) < 2 && return nothing
    return LinearInterpolation(t_uniq, y_uniq, extrapolation_bc=Interpolations.Flat())
end

function interpolate_series(source_time::Vector{Float64}, source_values::Vector{Float64}, query_time::Vector{Float64})
    itp = build_linear_itp(source_time, source_values; skip_nonfinite=false)
    isnothing(itp) && return fill(NaN, length(query_time))
    return itp.(query_time)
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
    s = 0.0
    n = 0
    for v in values
        if isfinite(v)
            s += v * v
            n += 1
        end
    end
    n == 0 && return 1.0
    return max(sqrt(s / n), eps())
end

function compute_target_error(sim_time::Vector{Float64}, sim_values::Vector{Float64}, target_spec::Dict, exp_conf::Dict)
    (isempty(sim_time) || length(sim_time) != length(sim_values)) && return Inf

    exp_time = Float64.(exp_conf["raw_time_points"])
    exp_values = Float64.(target_spec["values"])
    factors = Float64.(target_spec["factors"])
    slope_series = Float64.(target_spec["slope_factors"])
    t_sim_end = sim_time[end] + 1e-12
    is_poisson = lowercase(string(get(target_spec, "kind", ""))) == "poisson"

    if is_poisson
        # Poisson is undefined at near-zero strain; keep only finite points and do not back-extrapolate before the first valid step
        fin_sim = findall(i -> isfinite(sim_time[i]) && isfinite(sim_values[i]), eachindex(sim_values))
        isempty(fin_sim) && return Inf
        t_src, y_src = sim_time[fin_sim], sim_values[fin_sim]
        t_min = t_src[1]
    else
        any(!isfinite, sim_values) && return Inf
        t_src, y_src = sim_time, sim_values
        t_min = -Inf
    end

    local sim_at
    if length(t_src) == 1
        t_only, v_only = t_src[1], y_src[1]
        sim_at = t -> abs(t - t_only) <= 1e-12 ? v_only : NaN
    else
        sim_itp = build_linear_itp(t_src, y_src; skip_nonfinite=false)
        isnothing(sim_itp) && return Inf
        sim_at = t -> (t < t_min - 1e-12 ? NaN : Float64(sim_itp(t)))
    end

    active_val_idx = findall(i -> exp_time[i] <= t_sim_end && isfinite(exp_values[i]) && isfinite(factors[i]) && !iszero(factors[i]), eachindex(exp_time))
    value_scale = rms_scale(exp_values)

    val_err = 0.0
    val_evaluated = false
    if !isempty(active_val_idx)
        sum_sq = 0.0
        n_val = 0
        for i in active_val_idx
            sv = sim_at(exp_time[i])
            if !isfinite(sv)
                is_poisson || return Inf
                continue
            end
            r = factors[i] * (sv - exp_values[i]) / value_scale
            sum_sq += r * r
            n_val += 1
        end
        n_val == 0 && return Inf
        val_err = sum_sq / n_val
        val_evaluated = true
    end

    global_slope_factor = get(exp_conf["Runtime"], "slope_error_factor", 0.0)
    has_slope_weights = any(f -> isfinite(f) && !iszero(f), slope_series)
    slope_err = 0.0
    slope_evaluated = false

    if global_slope_factor != 0 && has_slope_weights
        fin_exp = findall(i -> exp_time[i] <= t_sim_end && isfinite(exp_values[i]), eachindex(exp_time))
        all_fin = findall(isfinite, exp_values)
        if length(fin_exp) >= 3 && length(all_fin) >= 2
            t_grid = exp_time[fin_exp]
            e_grid = exp_values[fin_exp]
            s_grid = Float64[sim_at(t) for t in t_grid]
            exp_slope = compute_central_difference(t_grid, e_grid)
            sim_slope = compute_central_difference(t_grid, s_grid)
            slope_scale = rms_scale(compute_central_difference(exp_time[all_fin], exp_values[all_fin]))

            sum_sq_s = 0.0
            n_slope = 0
            for k in 2:(length(fin_exp)-1)
                orig_idx = fin_exp[k]
                sf = slope_series[orig_idx]
                (isfinite(sf) && !iszero(sf)) || continue
                if !isfinite(sim_slope[k]) || !isfinite(exp_slope[k])
                    is_poisson || return Inf
                    continue
                end
                rs = sf * (sim_slope[k] - exp_slope[k]) / slope_scale
                sum_sq_s += rs * rs
                n_slope += 1
            end
            if n_slope > 0
                slope_err = global_slope_factor * (sum_sq_s / n_slope)
                slope_evaluated = true
            elseif any(i -> exp_time[i] <= t_sim_end && isfinite(slope_series[i]) && !iszero(slope_series[i]), eachindex(exp_time)) && !val_evaluated
                return Inf
            end
        end
    end

    (val_evaluated || slope_evaluated) || return Inf
    return val_err + slope_err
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
