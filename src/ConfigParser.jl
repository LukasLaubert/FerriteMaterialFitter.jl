const DEFAULT_MIN_BOUND = 0.0
const DEFAULT_MAX_BOUND = 9_999_999.0

const CONFIG_KEY_ALIASES = Dict(
    "method" => ("method", "optimization_method", "optimizer", "optimization method"),
    "max_iterations" => ("max_iterations", "max_iter", "iterations", "max iterations"),
    "pop_size" => ("pop_size", "population_size", "swarm_size", "particles", "population", "swarm size", "pop size"),
    "force_sign" => ("force_sign", "force sign", "reaction_sign", "reaction sign"),
    "seed" => ("seed", "random_seed", "rng_seed", "random seed"),
    "poisson_eps" => ("poisson_eps", "poisson epsilon", "poisson_tol", "poisson tolerance"),
    "save_best_every" => ("save_best_every", "save best every", "snapshot_every"),
    "save_best_mode" => ("save_best_mode", "save best mode", "snapshot_mode"),
    "save_plots" => ("save_plots", "plots", "save plots"),
    "save_input_plots" => ("save_input_plots", "input_plots", "save input plots"),
    "save_csv" => ("save_csv", "csv", "save csv"),
    "save_vtk" => ("save_vtk", "vtk", "save vtk"),
    "include_targets_in_csv" => ("include_targets_in_csv", "csv_targets"),
    "include_inputs_in_csv" => ("include_inputs_in_csv", "csv_inputs"),
    "include_mismatch_in_csv" => ("include_mismatch_in_csv", "csv_mismatch"),
    "vtk_mode" => ("vtk_mode", "vtk mode"),
    "preview_plot_every" => ("preview_plot_every", "plot_preview_every", "preview every"),
    "num_simsteps" => ("num_simsteps", "num_steps", "simulation_steps", "number of simulation steps"),
    "start_timestep" => ("start_timestep", "initial_timestep", "initial_dt", "start timestep"),
    "max_timestep" => ("max_timestep", "maximum_timestep", "max_dt", "max timestep"),
    "min_timestep" => ("min_timestep", "minimum_timestep", "min_dt", "min timestep"),
    "max_halvings" => ("max_halvings", "max_substep_halvings", "max dt halvings"),
    "max_sim_steps" => ("max_sim_steps", "max_simsteps", "step_budget", "max sim steps", "max steps"),
    "solver" => ("solver", "solver_mode", "simulation_mode", "sim_mode", "driver", "solver mode"),
    "timestep_increase_factor" => ("timestep_increase_factor", "dt_increase_factor", "timestep growth factor"),
    "newton_max_iters" => ("newton_max_iters", "newton_iterations", "newton max iterations"),
    "newton_tol" => ("newton_tol", "newton_tolerance", "newton tolerance"),
    "error_factor" => ("error_factor", "value_error_factor", "global_error_factor"),
    "slope_error_factor" => ("slope_error_factor", "lambda", "global_slope_error_factor"),
    "dimensions" => ("dimensions", "size", "specimen_dimensions"),
    "num_elements" => ("num_elements", "nels", "elements", "mesh_elements"),
    "interpolation_order" => ("interpolation_order", "element_order", "order"),
    "element_type" => ("element_type", "element type", "cell_type", "cell type", "element_family", "element family", "mesh_type", "mesh type"),
    "penalty_value" => ("penalty_value", "penalty", "penalty_error"),
    "adaptive_timestep" => ("adaptive_timestep", "adaptive_stepping", "adaptive"),
    "allow_lateral_contraction" => ("allow_lateral_contraction", "lateral_contraction", "free_lateral", "allow lateral contraction"),
    "allow_lateral_contraction_x" => ("allow_lateral_contraction_x", "lateral_contraction_x", "free_lateral_x"),
    "allow_lateral_contraction_y" => ("allow_lateral_contraction_y", "lateral_contraction_y", "free_lateral_y"),
    "allow_lateral_contraction_z" => ("allow_lateral_contraction_z", "lateral_contraction_z", "free_lateral_z"),
    "boundary_handling" => ("boundary_handling", "boundary handling", "bc_mode", "boundary mode", "boundary_mode"),
    "plane_stress" => ("plane_stress", "plane stress"),
    "plane_strain" => ("plane_strain", "plane strain"),
)

const PARAMETER_HEADER_ALIASES = Dict(
    "id" => ("id",),
    "parameter" => ("parameters", "parameter", "params", "param"),
    "min" => ("lower bound", "min", "min bound", "lower val", "lower value"),
    "start" => ("initial value", "init", "initial", "start", "start val", "start value"),
    "max" => ("upper bound", "max", "max bound", "upper val", "upper value"),
    "type" => ("type", "mode"),
    "formula" => ("formula", "calculation", "calc"),
    "notes" => ("notes", "note"),
)

function _param(params::Dict, names::String...)
    for name in names
        haskey(params, name) && return params[name]
    end
    error("Missing required material parameter. Expected one of: $(join(names, ", ")).")
end

function _optional_param(params::Dict, default, names::String...)
    for name in names
        haskey(params, name) && return params[name]
    end
    return default
end

function _branch_vectors(params::Dict, modulus_prefix::String, time_prefix::String; max_branches::Int=20)
    moduli = Float64[]
    times = Float64[]
    for i in 1:max_branches
        modulus_key = "$(modulus_prefix)$(i)"
        time_key = "$(time_prefix)$(i)"
        if haskey(params, modulus_key) && haskey(params, time_key)
            push!(moduli, params[modulus_key])
            push!(times, params[time_key])
        end
    end
    return moduli, times
end

function _parameter_names(prefix::String, n::Int)
    return ["$(prefix)$(i)" for i in 1:n]
end

function _ogden_parameters(params::Dict; max_terms::Int=8)
    if haskey(params, "mu")
        return _param(params, "mu"), _param(params, "alpha"), _param(params, "kappa")
    end

    mu = Float64[]
    alpha = Float64[]
    for i in 1:max_terms
        mu_key = "mu$(i)"
        alpha_key = "alpha$(i)"
        if haskey(params, mu_key) && haskey(params, alpha_key)
            push!(mu, params[mu_key])
            push!(alpha, params[alpha_key])
        end
    end
    isempty(mu) && error("Ogden requires either scalar mu/alpha or term pairs mu1/alpha1, mu2/alpha2, ...")
    return mu, alpha, _param(params, "kappa")
end

const _DETREZ_BRANCH_PARAMS = vcat(_parameter_names("G", 20), _parameter_names("tau", 20))
const _MOAMMM_BRANCH_PARAMS = vcat(_parameter_names("KK", 8), _parameter_names("k", 8), _parameter_names("GG", 8), _parameter_names("g", 8))
const _OGDEN_TERM_PARAMS = vcat(_parameter_names("mu", 8), _parameter_names("alpha", 8))

const MATERIAL_MODEL_REGISTRY = Dict(
    "hooke" => Dict(
        "display_name" => "Hooke",
        "aliases" => String[],
        "known_parameters" => Set(["E", "nu"]),
        "builder" => params -> begin
            is_2d = get(params, "is_2d", 0.0) > 0.5
            is_ps = get(params, "is_plane_stress", 1.0) > 0.5
            if is_2d
                Hooke2D(params["E"], params["nu"]; plane_stress=is_ps)
            else
                Hooke(params["E"], params["nu"])
            end
        end,
    ),
    "neohooke" => Dict(
        "display_name" => "NeoHooke",
        "aliases" => String[],
        "known_parameters" => Set(["E", "nu"]),
        "builder" => params -> NeoHooke(params["E"], params["nu"]),
    ),
    "arrudaboyce" => Dict(
        "display_name" => "ArrudaBoyce",
        "aliases" => ["Arruda_Boyce"],
        "known_parameters" => Set(["mu", "kappa", "N"]),
        "builder" => params -> ArrudaBoyce(_param(params, "mu"), _param(params, "kappa"), params["N"]),
    ),
    "mooneyrivlin" => Dict(
        "display_name" => "MooneyRivlin",
        "aliases" => ["Mooney_Rivlin"],
        "known_parameters" => Set(["C10", "C01", "kappa"]),
        "builder" => params -> MooneyRivlin(params["C10"], params["C01"], _param(params, "kappa")),
    ),
    "ogden" => Dict(
        "display_name" => "Ogden",
        "aliases" => String[],
        "known_parameters" => Set(vcat(["mu", "alpha", "kappa"], _OGDEN_TERM_PARAMS)),
        "builder" => params -> begin
            mu, alpha, kappa = _ogden_parameters(params)
            Ogden(mu, alpha, kappa)
        end,
    ),
    "j2plasticity" => Dict(
        "display_name" => "J2Plasticity",
        "aliases" => ["J2_Plasticity"],
        "known_parameters" => Set(["E", "nu", "sigma0", "H"]),
        "builder" => params -> J2Plasticity(params["E"], params["nu"], params["sigma0"], params["H"]),
    ),
    "vepddetrez2010" => Dict(
        "display_name" => "VEPD_Detrez2010",
        "aliases" => ["VEPD_Detrez_AD", "VEPDDetrez"],
        "known_parameters" => Set(vcat([
            "E", "nu", "R0", "Q", "b", "alpha", "beta", "N_ab", "mu_ab",
        ], _DETREZ_BRANCH_PARAMS)),
        "builder" => params -> begin
            G_vec, tau_vec = _branch_vectors(params, "G", "tau"; max_branches=20)
            isempty(G_vec) && error("VEPD_Detrez2010 requires at least one complete Maxwell branch (e.g. G1 and tau1).")
            VEPD_Detrez2010(
                params["E"], params["nu"], params["R0"], params["Q"], params["b"],
                params["alpha"], params["beta"], params["N_ab"], params["mu_ab"],
                G_vec, tau_vec,
            )
        end,
    ),
    "vevpzhao2021ad" => Dict(
        "display_name" => "VEVP_Zhao2021_AD",
        "aliases" => ["VEVP_Zhao_AD", "VEVPZhaoAD"],
        "known_parameters" => Set([
            "muE", "kappa", "NV", "beta", "alpha", "muVe", "muVN", "tauHat1", "tauHatN",
            "m1", "mN", "taucut1", "taucutN", "muV", "dt_scale",
        ]),
        "builder" => params -> VEVP_Zhao2021_AD(
            params["muE"], params["kappa"], Int(round(_optional_param(params, 6.0, "NV"))),
            _optional_param(params, 0.0, "beta"), _optional_param(params, 0.0, "alpha"),
            params["muVe"], params["muVN"], params["tauHat1"], params["tauHatN"],
            params["m1"], params["mN"], params["taucut1"], params["taucutN"], params["muV"];
            dt_scale=_optional_param(params, 1.0, "dt_scale"),
        ),
    ),
    "vevpzhao2021at" => Dict(
        "display_name" => "VEVP_Zhao2021_AT",
        "aliases" => ["VEVP_Zhao_AT", "VEVPZhaoAT"],
        "known_parameters" => Set([
            "muE", "kappa", "NV", "beta", "alpha", "muVe", "muVN", "tauHat1", "tauHatN",
            "m1", "mN", "taucut1", "taucutN", "muV", "dt_scale",
        ]),
        "builder" => params -> VEVP_Zhao2021_AT(
            params["muE"], params["kappa"], Int(round(_optional_param(params, 6.0, "NV"))),
            _optional_param(params, 0.0, "beta"), _optional_param(params, 0.0, "alpha"),
            params["muVe"], params["muVN"], params["tauHat1"], params["tauHatN"],
            params["m1"], params["mN"], params["taucut1"], params["taucutN"], params["muV"];
            dt_scale=_optional_param(params, 1.0, "dt_scale"),
        ),
    ),
    "vevpmoammm" => Dict(
        "display_name" => "VEVP_MOAMMM",
        "aliases" => ["VEVP_Mustafa_AD", "VEVPMustafaAD"],
        "known_parameters" => Set(vcat([
            "order", "KK_inf", "GG_inf", "alpha", "nu_p", "eta", "p_exp",
            "sigmac0", "hc1", "hc2", "hcexp", "sigmat0", "ht1", "ht2", "htexp",
            "hb0", "hb1", "hb2",
        ], _MOAMMM_BRANCH_PARAMS)),
        "builder" => params -> VEVP_MOAMMM(
            Int(round(params["order"])),
            params["KK_inf"], params["GG_inf"], params["alpha"], params["nu_p"], params["eta"], params["p_exp"],
            params["sigmac0"], params["hc1"], params["hc2"], params["hcexp"],
            params["sigmat0"], params["ht1"], params["ht2"], params["htexp"],
            params["hb0"], params["hb1"], params["hb2"],
            [params["KK$(i)"] for i in 1:8],
            [params["k$(i)"] for i in 1:8],
            [params["GG$(i)"] for i in 1:8],
            [params["g$(i)"] for i in 1:8],
        ),
    ),
)


normalize_text(x) = replace(lowercase(strip(string(x))), r"[^a-z0-9]+" => "")
is_blank_cell(x) = ismissing(x) || (x isa AbstractString && isempty(strip(x)))

function parse_bool_like(x)
    x isa Bool && return x
    x isa Number && return x != 0
    s = normalize_text(x)
    s in ("1", "true", "yes", "y", "on") && return true
    s in ("0", "false", "no", "n", "off", "") && return false
    error("Cannot parse boolean value from `$x`.")
end

function parse_float_like(x)
    x isa Number && return Float64(x)
    s = strip(string(x))
    isempty(s) && error("Cannot parse empty numeric value.")
    s = replace(s, "," => ".")
    return parse(Float64, s)
end

function parse_optional_float(x, default=nothing)
    is_blank_cell(x) && return default
    return parse_float_like(x)
end

function parse_dimensions_value(x; integers::Bool=false)
    if x isa AbstractVector
        vals = integers ? Int.(round.(Int, x)) : Float64.(x)
        return length(vals) == 2 ? (integers ? [vals[1], vals[2], 0] : [vals[1], vals[2], 0.0]) : vals
    end
    str_val = replace(strip(string(x)), "," => ".")
    parts = split(str_val, "x")
    vals = [parse(Float64, strip(p)) for p in parts]
    if length(vals) == 2
        push!(vals, 0.0) # default to dropping Z
    elseif length(vals) != 3
        error("Expected dimensions/num_elements in `a x b x c` or `a x b` format, got `$x`.")
    end
    if integers
        if any(v -> !isapprox(v, round(v); atol=1e-9), vals)
            error("num_elements must contain integers, got `$x`.")
        end
        return Int.(round.(vals))
    end
    return vals
end

const HYPERCUBE_ELEMENT_ALIASES = Set((
    "hypercube", "box", "cartesian", "structured",
    "quadhex", "quadhexa", "quadhexahedral", "quadrilateralhexahedron",
    "quadrilateralhexahedral", "quadrilateralhex", "quadrilateralhexa",
    "quadrilateral", "quadrilateral4", "quad", "quad4", "q4",
    "hexahedron", "hexahedral", "hex", "hex8", "h8",
))

const SIMPLEX_ELEMENT_ALIASES = Set((
    "simplex", "simplicial",
    "tritet", "tritetra", "tritetrahedral", "triangletetrahedron",
    "triangletetrahedral", "triangulartetrahedral", "triangulartet",
    "triangle", "triangular", "riangular", "tri", "tri3", "t3",
    "tetrahedron", "tetrahedral", "tet", "tet4", "t4",
))

function parse_element_type_value(x)
    norm = normalize_text(x)
    norm in HYPERCUBE_ELEMENT_ALIASES && return "hypercube"
    norm in SIMPLEX_ELEMENT_ALIASES && return "simplex"
    error("element_type must indicate the Quad/Hex family (`hypercube`, `quad`, `hex`, `hexahedral`, ...) or the Tri/Tet family (`simplex`, `tri`, `triangle`, `tet`, `tetrahedral`, ...), got `$x`.")
end

function concrete_element_type_name(element_type, is_2d::Bool)
    family = parse_element_type_value(element_type)
    if family == "simplex"
        return is_2d ? "Triangle" : "Tetrahedron"
    end
    return is_2d ? "Quadrilateral" : "Hexahedron"
end

function lookup_alias(name::AbstractString, alias_map::Dict{String,<:Tuple})
    norm = normalize_text(name)
    for (canonical, aliases) in alias_map
        for alias in aliases
            if norm == normalize_text(alias)
                return canonical
            end
        end
    end
    return nothing
end

"""Shared 2D plane-stress resolution: explicit flags win, else the dropped axis
contraction flag decides (locked => plane strain). Used by Optimizer,
SimulationRunner and material preflight so the three stay consistent."""
function resolve_is_plane_stress(geom::Dict, runtime::Dict)::Bool
    get(geom, "is_2d", false) || return true
    haskey(runtime, "is_plane_stress") && return Bool(runtime["is_plane_stress"])
    haskey(runtime, "is_plane_strain") && return !Bool(runtime["is_plane_strain"])
    dropped_axis = get(geom, "dropped_axis", 3)
    dropped_axis == 1 && return Bool(get(runtime, "allow_lateral_contraction_x", true))
    dropped_axis == 2 && return Bool(get(runtime, "allow_lateral_contraction_y", true))
    return Bool(get(runtime, "allow_lateral_contraction_z", true))
end

function material_registry_key(sheetname::String)
    norm = normalize_text(replace(sheetname, ".jl" => ""))
    for key in keys(MATERIAL_MODEL_REGISTRY)
        entry = MATERIAL_MODEL_REGISTRY[key]
        if norm == key || norm == normalize_text(get(entry, "display_name", key))
            return key
        end
        aliases = get(entry, "aliases", String[])
        for alias in aliases
            norm == normalize_text(alias) && return key
        end
    end
    return nothing
end

function supported_material_sheets(sheetnames::Vector{String})
    matches = Tuple{String,String}[]
    for sheet in sheetnames
        startswith(sheet, "_") && continue
        key = material_registry_key(sheet)
        isnothing(key) || push!(matches, (sheet, key))
    end
    return matches
end

"""Shared Runtime/Geometry/Output setter for global (`config` sheet) and per-experiment
sheet settings. Returns `true` when `canonical` was handled. Global-only keys
(`method`, `seed`, …) live in `apply_workbook_setting!`; per-sheet callers
silently ignore those so unknown-to-them keys keep their previous behavior."""
function apply_shared_workbook_setting!(runtime::Dict, geom::Dict, output::Dict, canonical::String, value)::Bool
    if canonical == "num_simsteps"
        runtime["num_simsteps"] = Int(round(parse_float_like(value)))
    elseif canonical == "start_timestep"
        runtime["start_timestep"] = parse_optional_float(value)
    elseif canonical == "max_timestep"
        runtime["max_timestep"] = parse_optional_float(value)
    elseif canonical == "min_timestep"
        runtime["min_timestep"] = parse_float_like(value)
    elseif canonical == "max_halvings"
        runtime["max_halvings"] = Int(round(parse_float_like(value)))
    elseif canonical == "max_sim_steps"
        runtime["max_sim_steps"] = Int(round(parse_float_like(value)))
    elseif canonical == "solver"
        runtime["solver"] = lowercase(strip(string(value)))
    elseif canonical == "timestep_increase_factor"
        runtime["timestep_increase_factor"] = parse_float_like(value)
    elseif canonical == "newton_max_iters"
        runtime["newton_max_iters"] = Int(round(parse_float_like(value)))
    elseif canonical == "newton_tol"
        runtime["newton_tol"] = parse_float_like(value)
    elseif canonical == "error_factor"
        runtime["error_factor"] = parse_float_like(value)
    elseif canonical == "slope_error_factor"
        runtime["slope_error_factor"] = parse_float_like(value)
    elseif canonical == "penalty_value"
        runtime["penalty_value"] = parse_float_like(value)
    elseif canonical == "force_sign"
        runtime["force_sign"] = parse_float_like(value)
    elseif canonical == "poisson_eps"
        runtime["poisson_eps"] = parse_float_like(value)
    elseif canonical == "adaptive_timestep"
        runtime["adaptive_timestep"] = parse_bool_like(value)
    elseif canonical == "allow_lateral_contraction"
        val = parse_bool_like(value)
        runtime["allow_lateral_contraction_x"] = val
        runtime["allow_lateral_contraction_y"] = val
        runtime["allow_lateral_contraction_z"] = val
    elseif canonical == "plane_stress"
        val = parse_bool_like(value)
        runtime["is_plane_stress"] = val
        runtime["is_plane_strain"] = !val
    elseif canonical == "plane_strain"
        val = parse_bool_like(value)
        runtime["is_plane_stress"] = !val
        runtime["is_plane_strain"] = val
    elseif canonical == "allow_lateral_contraction_x"
        runtime["allow_lateral_contraction_x"] = parse_bool_like(value)
    elseif canonical == "allow_lateral_contraction_y"
        runtime["allow_lateral_contraction_y"] = parse_bool_like(value)
    elseif canonical == "allow_lateral_contraction_z"
        runtime["allow_lateral_contraction_z"] = parse_bool_like(value)
    elseif canonical == "boundary_handling"
        runtime["boundary_handling"] = parse_boundary_handling(value)
    elseif canonical == "dimensions"
        geom["dimensions"] = parse_dimensions_value(value)
    elseif canonical == "num_elements"
        geom["nels"] = parse_dimensions_value(value; integers=true)
    elseif canonical == "interpolation_order"
        geom["interpolation_order"] = Int(round(parse_float_like(value)))
    elseif canonical == "element_type"
        geom["element_type"] = parse_element_type_value(value)
    elseif canonical == "save_plots"
        output["save_plots"] = parse_bool_like(value)
    elseif canonical == "save_input_plots"
        output["save_input_plots"] = parse_bool_like(value)
    elseif canonical == "save_csv"
        output["save_csv"] = parse_bool_like(value)
    elseif canonical == "save_vtk"
        output["save_vtk"] = parse_bool_like(value)
    elseif canonical == "include_targets_in_csv"
        output["include_targets_in_csv"] = parse_bool_like(value)
    elseif canonical == "include_inputs_in_csv"
        output["include_inputs_in_csv"] = parse_bool_like(value)
    elseif canonical == "include_mismatch_in_csv"
        output["include_mismatch_in_csv"] = parse_bool_like(value)
    elseif canonical == "vtk_mode"
        output["vtk_mode"] = string(value)
    elseif canonical == "preview_plot_every"
        output["preview_plot_every"] = Int(round(parse_float_like(value)))
    else
        return false
    end
    return true
end

function apply_workbook_setting!(config::Dict{String,Any}, canonical::String, value)
    opt = config["Optimization"]
    out = config["Output"]
    model = config["Model"]
    geom = model["Geometry"]
    runtime = config["Runtime"]

    if canonical == "method"
        opt["method"] = string(value)
    elseif canonical == "max_iterations"
        opt["max_iter"] = Int(round(parse_float_like(value)))
    elseif canonical == "pop_size"
        opt["pop_size"] = Int(round(parse_float_like(value)))
    elseif canonical == "seed"
        opt["seed"] = Int(round(parse_float_like(value)))
    elseif canonical == "save_best_every"
        opt["save_best_every"] = Int(round(parse_float_like(value)))
    elseif canonical == "save_best_mode"
        opt["save_best_mode"] = string(value)
    elseif apply_shared_workbook_setting!(runtime, geom, out, canonical, value)
    else
        error("Unsupported workbook config key `$canonical`.")
    end
end

function parse_boundary_handling(value)
    norm = normalize_text(string(value))
    if norm in ("minimalanchor", "minimal", "anchor", "anchors", "minimalanchors", "pointwise", "point", "points", "pointanchor", "pointanchors", "nodal", "node", "nodes")
        return "minimal_anchor"
    elseif norm in ("fullclamp", "fullclump", "full", "legacy", "clamp", "clamped", "face", "faces", "fullface", "fullfaces", "faceclamp", "faceclamped", "fullside", "fullsides")
        return "full_clamp"
    end
    error("Unsupported boundary_handling `$(value)`. Use `minimal_anchor` or `full_clamp`.")
end

function analyze_2d_geometry!(geom::Dict{String,Any}, source_name::String)
    dims = get(geom, "dimensions", [1.0, 1.0, 1.0])
    nels = get(geom, "nels", [1, 1, 1])

    dim_zeros = findall(x -> isapprox(x, 0.0; atol=1e-12), dims)
    nel_zeros = findall(x -> x == 0, nels)

    if length(dim_zeros) > 1 || length(nel_zeros) > 1
        error("Geometry in `$source_name` specifies multiple missing axes. Only one axis can be dropped for 2D.")
    end

    dropped_axis = -1
    trigger_param = ""

    if length(dim_zeros) == 1
        dropped_axis = dim_zeros[1]
        trigger_param = "dimensions"
    elseif length(nel_zeros) == 1
        dropped_axis = nel_zeros[1]
        trigger_param = "num_elements"
    end

    if dropped_axis > 0
        axes_names = ["X", "Y", "Z"]
        kept = setdiff([1, 2, 3], [dropped_axis])
        geom["is_2d"] = true
        geom["dropped_axis"] = dropped_axis
        geom["kept_axes"] = kept

        # Promote 0 to 1 in nels/dims to keep 3D-style scaling defined; is_2d=true selects the 2D element
        dims[dropped_axis] = 1.0
        nels[dropped_axis] = 1

        @info "Real 2D Mode activated for `$source_name` (triggered by $trigger_param). Dropped axis: $(axes_names[dropped_axis]). Kept axes: $(axes_names[kept[1]]), $(axes_names[kept[2]])."
    elseif !get(geom, "is_2d", false)
        # Only reset to 3D if it wasn't already marked as 2D by a previous pass
        geom["is_2d"] = false
        geom["dropped_axis"] = -1
        geom["kept_axes"] = [1, 2, 3]
    end
end

function parse_config_sheet!(config::Dict{String,Any}, xf::XLSX.XLSXFile)
    if !XLSX.hassheet(xf, "config")
        return
    end
    data = xf["config"][:]
    size(data, 2) < 2 && return
    unknown = String[]
    seen_keys = Set{String}()
    overwritable = Set{String}()
    has_overwrite_col = size(data, 2) >= 4
    for row in axes(data, 1)
        key_cell = data[row, 1]
        val_cell = data[row, 2]
        if is_blank_cell(key_cell)
            continue
        end
        canonical = lookup_alias(string(key_cell), CONFIG_KEY_ALIASES)
        if isnothing(canonical)
            push!(unknown, "config!A$row=`$(key_cell)`")
            continue
        end
        if has_overwrite_col && !is_blank_cell(data[row, 4])
            try
                parse_bool_like(data[row, 4]) && push!(overwritable, canonical)
            catch
            end
        end
        if is_blank_cell(val_cell)
            continue
        end
        # Duplicate-key detection
        if canonical in seen_keys
            msg = "CRITICAL WARNING config sheet row=$row: setting `$(string(key_cell))` (`$canonical`) is defined MORE THAN ONCE. The LATTER value (`$(string(val_cell))`) will be used and the earlier one is silently overwritten!"
            @warn msg
            push!(unknown, msg)
        end
        push!(seen_keys, canonical)
        try
            apply_workbook_setting!(config, canonical, val_cell)
        catch err
            error("Failed to parse config parameter `$(key_cell)` in config row $row: $err")
        end
    end
    config["_unknown_config_keys"] = unknown
    config["_overwritable"] = overwritable
    analyze_2d_geometry!(config["Model"]["Geometry"], "Global Config")

    # Validate optimization method
    known_methods = Set(["ParticleSwarm", "NelderMead", "BlackBoxOptim", "Fminbox"])
    method = config["Optimization"]["method"]
    if !(method in known_methods)
        error("Unknown optimization method `$method`. Known methods: $(join(sort(collect(known_methods)), ", ")).")
    end

    # Info about potentially irrelevant method-specific parameters
    method_params = Dict(
        "ParticleSwarm" => Set(["pop_size"]),
        "BlackBoxOptim" => Set(["pop_size"]),
        "NelderMead" => Set([]),
        "Fminbox" => Set([]),
    )
    all_method_params = Set(["pop_size"])
    relevant_params = get(method_params, method, Set())
    for param in all_method_params
        if param ∉ relevant_params && haskey(config["Optimization"], param)
            @info "Parameter '$param' is not used by optimization method '$method' and will be ignored."
        end
    end
end

function parameter_header_map(data)
    mapping = Dict{String,Int}()
    named_sets = Dict{String,Int}()
    header_row = nothing
    has_formula_col = false
    for row in axes(data, 1)
        local_map = Dict{String,Int}()
        local_named = Dict{String,Int}()
        for col in axes(data, 2)
            cell_val = data[row, col]
            is_blank_cell(cell_val) && continue
            header_str = string(cell_val)
            canonical = lookup_alias(header_str, PARAMETER_HEADER_ALIASES)
            if !isnothing(canonical)
                local_map[canonical] = col
                if canonical == "formula"
                    has_formula_col = true
                end
            else
                # If it's not a standard alias, treat it as a potential named set
                local_named[header_str] = col
            end
        end
        if haskey(local_map, "parameter")
            header_row = row
            mapping = local_map
            named_sets = local_named
            break
        end
    end
    isnothing(header_row) && error("Could not find parameter header row in material sheet.")
    if !has_formula_col && !haskey(mapping, "formula")
        @info "Note: No 'formula' column found in material sheet. 'set by' parameters will require explicit formulas or will error."
    end
    return header_row, mapping, named_sets
end

function parse_material_sheet!(config::Dict{String,Any}, xf, sheetname::String, registry_key::String)
    data = xf[sheetname][:]
    header_row, header_map, named_set_cols = parameter_header_map(data)
    params = Dict{String,Any}()
    # To track all unique set names across the sheet
    available_named_sets = collect(keys(named_set_cols))
    config["_available_named_sets"] = available_named_sets
    unnecessary = String[]
    known_params = MATERIAL_MODEL_REGISTRY[registry_key]["known_parameters"]
    next_id = 1

    # Two-pass parsing: first collect all formulas, then determine unnecessary params
    # Pass 1: collect all row data and formulas
    all_rows = Vector{Dict{String,Any}}()
    all_formulas = Dict{String,String}()

    for row in (header_row+1):lastindex(data, 1)
        param_cell = get(header_map, "parameter", 0) == 0 ? missing : data[row, header_map["parameter"]]
        is_blank_cell(param_cell) && continue

        name = strip(string(param_cell))
        row_type = haskey(header_map, "type") && !is_blank_cell(data[row, header_map["type"]]) ? lowercase(strip(string(data[row, header_map["type"]]))) : "default"
        if !(row_type in ("default", "fixed", "set by"))
            row_type = "default"
        end

        lower = haskey(header_map, "min") ? parse_optional_float(data[row, header_map["min"]], DEFAULT_MIN_BOUND) : DEFAULT_MIN_BOUND
        upper = haskey(header_map, "max") ? parse_optional_float(data[row, header_map["max"]], DEFAULT_MAX_BOUND) : DEFAULT_MAX_BOUND
        used_default_lower = !haskey(header_map, "min") || is_blank_cell(data[row, header_map["min"]])
        used_default_upper = !haskey(header_map, "max") || is_blank_cell(data[row, header_map["max"]])
        start = if haskey(header_map, "start") && !is_blank_cell(data[row, header_map["start"]])
            parse_float_like(data[row, header_map["start"]])
        else
            (lower + upper) / 2
        end
        used_default_start = !haskey(header_map, "start") || is_blank_cell(data[row, header_map["start"]])
        formula = haskey(header_map, "formula") && !is_blank_cell(data[row, header_map["formula"]]) ? strip(string(data[row, header_map["formula"]])) : ""
        notes = haskey(header_map, "notes") && !is_blank_cell(data[row, header_map["notes"]]) ? string(data[row, header_map["notes"]]) : ""
        row_id = haskey(header_map, "id") && !is_blank_cell(data[row, header_map["id"]]) ? Int(round(parse_float_like(data[row, header_map["id"]]))) : next_id
        next_id = max(next_id + 1, row_id + 1)

        row_type == "set by" && isempty(formula) && error("Parameter `$name` is marked as `set by` but has no formula.")

        # Log when defaults are used (only for parameters being optimized)
        if row_type == "default"
            if used_default_lower
                @info "Parameter `$name`: no lower bound given, using default $DEFAULT_MIN_BOUND"
            end
            if used_default_upper
                @info "Parameter `$name`: no upper bound given, using default $DEFAULT_MAX_BOUND"
            end
            if used_default_start
                @info "Parameter `$name`: no initial value given, using average of bounds = $start"
            end
        end

        active = row_type == "default"
        
        # Pull values for all discovered named sets
        sets = Dict{String,Float64}()
        for (set_name, set_col) in named_set_cols
            val = parse_optional_float(data[row, set_col], NaN)
            if isfinite(val)
                sets[set_name] = val
            end
        end

        params[name] = Dict(
            "id" => row_id,
            "start" => Float64(start),
            "min" => Float64(lower),
            "max" => Float64(upper),
            "active" => active,
            "type" => row_type,
            "notes" => notes,
            "sets" => sets,
        )
        if row_type == "set by"
            all_formulas[name] = formula
        end
        push!(all_rows, Dict(
            "name" => name,
            "id" => row_id,
            "type" => row_type,
            "formula" => formula,
            "notes" => notes,
        ))
    end

    # Pass 2: determine unnecessary parameters
    # A parameter is unnecessary if:
    # 1. It is NOT in the material model's known_parameters, AND
    # 2. It is NOT used in ANY formula (as a referenced parameter), AND
    # 3. It is NOT itself a "set by" parameter (those are always intentional)
    unnecessary = String[]
    all_formula_text = join(values(all_formulas), " ")
    for row_data in all_rows
        name = row_data["name"]
        if !(name in known_params) && row_data["type"] != "set by"
            # Check if this parameter name appears in any formula
            used_in_formula = occursin(Regex("\\b" * name * "\\b"), all_formula_text)
            if !used_in_formula
                push!(unnecessary, name)
            end
        end
    end

    config["Parameters"] = params
    config["Formulas"] = all_formulas
    config["_parameter_rows"] = all_rows
    config["_unnecessary_parameter_names"] = unnecessary
    config["_material_model_name"] = sheetname
    config["_material_registry_key"] = registry_key
    config["_material_builder"] = MATERIAL_MODEL_REGISTRY[registry_key]["builder"]
    config["_material_known_parameters"] = known_params
end

function default_workbook_config(filepath::String)
    return Dict{String,Any}(
        "_config_path" => abspath(filepath),
        "_config_format" => "xlsx",
        "Optimization" => Dict{String,Any}(
            "method" => "ParticleSwarm",
            "max_iter" => 20,
            "pop_size" => 16,
            "seed" => 0,
        ),
        "Output" => Dict{String,Any}(
            "save_plots" => true,
            "save_input_plots" => true,
            "save_csv" => true,
            "save_vtk" => true,
            "include_targets_in_csv" => true,
            "include_inputs_in_csv" => true,
            "include_mismatch_in_csv" => true,
            "vtk_mode" => "final",
            "preview_plot_every" => 0,
        ),
        "Model" => Dict{String,Any}(
            "Geometry" => Dict{String,Any}(
                "type" => "Hexahedron",
                "nels" => [1, 1, 1],
                "dimensions" => [1.0, 1.0, 1.0],
                "interpolation_order" => 1,
                "element_type" => "hypercube",
            ),
        ),
        "Runtime" => Dict{String,Any}(
            "num_simsteps" => 12,
            "start_timestep" => nothing,
            "max_timestep" => nothing,
            "min_timestep" => 1e-6,
            "max_halvings" => 12,
            "timestep_increase_factor" => 1.1,
            "newton_max_iters" => 25,
            "newton_tol" => 1e-6,
            "error_factor" => 1.0,
            "slope_error_factor" => 0.0,
            "penalty_value" => 1e9,
            "adaptive_timestep" => true,
            "allow_lateral_contraction" => true,
            "boundary_handling" => "minimal_anchor",
            "force_sign" => -1.0,
            "poisson_eps" => 1e-12,
        ),
        "Experiments" => Dict{String,Any}(),
    )
end

function load_workbook_config(filepath::String)
    xf = XLSX.readxlsx(filepath)
    config = default_workbook_config(filepath)
    parse_config_sheet!(config, xf)

    material_matches = supported_material_sheets(collect(XLSX.sheetnames(xf)))
    isempty(material_matches) && error("No supported material-model sheet found in workbook `$filepath`.")
    length(material_matches) > 1 && error("Multiple material-model sheets found: $(first.(material_matches)). Prefix unused sheets with `_` so they are ignored.")
    parse_material_sheet!(config, xf, material_matches[1][1], material_matches[1][2])

    _compile_formulas!(config)
    return config
end

function load_config(filepath::String)
    if endswith(lowercase(filepath), ".xlsx")
        return load_workbook_config(filepath)
    end

    config = TOML.parsefile(filepath)
    config["_config_path"] = abspath(filepath)
    config["_config_format"] = "toml"
    analyze_2d_geometry!(get(get(config, "Model", Dict()), "Geometry", Dict{String,Any}()), "Global Config")
    if haskey(config, "Formulas")
        _compile_formulas!(config)
    end
    return config
end

# Set-by formulas: arithmetic over other parameters only, parsed and interpreted (no eval, no invokelatest)
const _FORMULA_ALLOWED_CALLS = Dict{Symbol,Function}(
    :+ => (+), :- => (-), :* => (*), :/ => (/), :^ => (^), :% => (%),
    :min => min, :max => max, :abs => abs, :sqrt => sqrt, :cbrt => cbrt,
    :exp => exp, :log => log, :log10 => log10, :log2 => log2,
    :sin => sin, :cos => cos, :tan => tan, :floor => floor, :ceil => ceil, :round => round,
)
const _FORMULA_CONSTANTS = Dict{Symbol,Float64}(:pi => Float64(pi), :π => Float64(pi))

_safe_eval_formula(x::Real, params) = Float64(x)
function _safe_eval_formula(sym::Symbol, params)
    haskey(params, String(sym)) && return Float64(params[String(sym)])
    haskey(_FORMULA_CONSTANTS, sym) && return _FORMULA_CONSTANTS[sym]
    error("Unknown parameter or constant `$sym` referenced in a formula.")
end
function _safe_eval_formula(ex::Expr, params)
    ex.head === :call || error("Unsupported expression `$ex` in a formula (only arithmetic over parameters is allowed).")
    op = ex.args[1]
    (op isa Symbol && haskey(_FORMULA_ALLOWED_CALLS, op)) || error("Operator/function `$op` is not permitted in formulas.")
    f = _FORMULA_ALLOWED_CALLS[op]
    return Float64(f((_safe_eval_formula(a, params) for a in @view ex.args[2:end])...))
end

function _compile_formulas!(config::Dict)
    parsed = Dict{String,Any}()
    formulas = get(config, "Formulas", Dict())
    for (target, formula_str) in formulas
        try
            parsed[target] = Meta.parse(string(formula_str))
        catch e
            @warn "Failed to parse formula for $target. Error: $e"
        end
    end
    config["_compiled_formulas"] = parsed
end

function get_optimization_bounds(config::Dict)
    params = config["Parameters"]
    names = String[]
    x0 = Float64[]
    lower = Float64[]
    upper = Float64[]

    param_rows = get(config, "_parameter_rows", Vector{Dict{String,Any}}())
    if !isempty(param_rows)
        for row in param_rows
            name = row["name"]
            props = get(params, name, Dict())
            if get(props, "active", false) == true
                push!(names, name)
                push!(x0, Float64(get(props, "start", 0.0)))
                push!(lower, Float64(get(props, "min", DEFAULT_MIN_BOUND)))
                push!(upper, Float64(get(props, "max", DEFAULT_MAX_BOUND)))
            end
        end
    else
        for (name, props) in params
            if get(props, "active", false) == true
                push!(names, name)
                push!(x0, Float64(props["start"]))
                push!(lower, Float64(get(props, "min", DEFAULT_MIN_BOUND)))
                push!(upper, Float64(get(props, "max", DEFAULT_MAX_BOUND)))
            end
        end
    end

    return names, x0, lower, upper
end

function apply_formulas!(full_params::Dict{String,Float64}, config::Dict)
    # Determine the strict order of formulas from top-down Excel rows
    param_rows = get(config, "_parameter_rows", Vector{Dict{String,Any}}())
    ordered_targets = [r["name"] for r in param_rows if r["type"] == "set by"]
    targets_to_evaluate = isempty(ordered_targets) ? collect(keys(get(config, "Formulas", Dict()))) : ordered_targets

    parsed = get(config, "_compiled_formulas", nothing)
    formulas = get(config, "Formulas", Dict())
    for target in targets_to_evaluate
        ex = if !isnothing(parsed) && haskey(parsed, target)
            parsed[target]
        elseif haskey(formulas, target)
            try
                Meta.parse(string(formulas[target]))
            catch e
                @warn "Failed to parse formula for $target. Error: $e"
                continue
            end
        else
            continue
        end
        try
            full_params[target] = _safe_eval_formula(ex, full_params)
        catch e
            @warn "Failed to evaluate formula for $target. Error: $e"
        end
    end
end
