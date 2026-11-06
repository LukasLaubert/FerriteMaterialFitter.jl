# SimulationRunner.jl
# Interface for running FE simulations with Ferrite.jl dynamically based on config

using Ferrite
using Tensors
using LinearAlgebra

function solve_newton_increment(K, r)
    try
        return Base.disable_sigint() do
            K \ r
        end
    catch err
        if err isa LinearAlgebra.SingularException
            K_reg = copy(K)
            # Relative regularization: 10 orders of magnitude smaller than max diagonal, with a floor
            reg = 1e-10 * max(1.0, maximum(abs, diag(K))) + 1e-10
            for i in axes(K_reg, 1)
                K_reg[i, i] += reg
            end
            return Base.disable_sigint() do
                K_reg \ r
            end
        end
        rethrow(err)
    end
end

function tensor_component_value(tensor, direction::String)
    dir = lowercase(direction)
    dir == "x" && return tensor[1]
    dir == "y" && return tensor[2]
    dir == "z" && return tensor[3]
    dir == "xx" && return tensor[1, 1]
    dir == "yy" && return tensor[2, 2]
    dir == "zz" && return tensor[3, 3]
    dir in ("xy", "yx") && return tensor[1, 2]
    dir in ("xz", "zx") && return tensor[1, 3]
    dir in ("yz", "zy") && return tensor[2, 3]
    error("Unsupported tensor direction `$direction`.")
end

function input_value_at(exp_conf::Dict, t::Float64)
    spec = exp_conf["_input_spec"]
    return only(interpolate_series(Float64.(exp_conf["raw_time_points"]), Float64.(spec["values"]), [t]))
end

function build_simulation_schedule(exp_conf::Dict)
    total_time = Float64(exp_conf["total_time"])
    first_step = Float64(exp_conf["first_time_step"])
    runtime = get(exp_conf, "Runtime", Dict{String,Any}())
    num_simsteps = max(1, Int(get(runtime, "num_simsteps", 10)))
    default_dt = total_time / num_simsteps
    start_dt = something(get(runtime, "start_timestep", nothing), default_dt)
    max_dt = something(get(runtime, "max_timestep", nothing), default_dt)
    min_dt = get(runtime, "min_timestep", min(default_dt, first_step) / 1024)
    growth = get(runtime, "timestep_increase_factor", 1.1)
    max_halvings = Int(get(runtime, "max_halvings", 12))
    # Step budget: fail fast with penalty instead of grinding millions of tiny steps
    step_budget = max(1, Int(get(runtime, "max_sim_steps", max(1000, 25 * num_simsteps))))
    return Dict(
        "first_step" => first_step,
        "total_time" => total_time,
        "start_dt" => start_dt,
        "max_dt" => max_dt,
        "min_dt" => min_dt,
        "growth" => growth,
        "max_halvings" => max_halvings,
        "step_budget" => step_budget,
    )
end

# Shared FE/QP step policy; keys map onto the Runtime timestep settings
function build_timestep_controller(schedule::Dict)
    return TimeStepController(;
        dt_min=schedule["min_dt"],
        dt_max=schedule["max_dt"],
        shrink=0.5,
        grow=max(1.0, Float64(schedule["growth"])),
        max_rejections=schedule["max_halvings"],
    )
end

# Function barriers specialize machine code to the exact state type (zero-cost reflection)
"""Poisson ratio for 2D out-of-plane post-processing. Prefers a stored `nu`/`ν`
field; recovers it exactly from the stiffness of linear-elastic materials;
returns `nothing` otherwise (callers with state-provided out-of-plane values
never need it, others error loudly via `require_poisson`)."""
function material_poisson_or_nothing(mat, is_plane_strain::Bool)
    hasproperty(mat, :nu) && return Float64(mat.nu)
    hasproperty(mat, :ν) && return Float64(mat.ν)
    if hasproperty(mat, :C)
        C = mat.C
        c11, c12 = C[1, 1, 1, 1], C[1, 1, 2, 2]
        # Plane strain: ν = λ/(2(λ+μ)) = c12/(c11+c12); plane stress: ν = c12/c11
        denom = is_plane_strain ? c11 + c12 : c11
        if isfinite(denom) && denom != 0.0
            nu = c12 / denom
            isfinite(nu) && return Float64(nu)
        end
    end
    return nothing
end

@inline function require_poisson(nu_val::Float64, mat)
    isnan(nu_val) && error("Material `$(typeof(mat))` provides no Poisson ratio (`nu`) and none can be recovered; 2D out-of-plane post-processing cannot use a silent 0.3 fallback. Add `nu` to the material model.")
    return nu_val
end

@inline function _get_out_stress(sigma, mat, state, is_plane_strain::Bool, nu_val::Float64)
    is_plane_strain || return zero(typeof(sigma[1, 1]))
    if hasproperty(state, :sigma_out)
        return typeof(sigma[1, 1])(state.sigma_out)
    elseif hasproperty(state, :sigma_zz)
        return typeof(sigma[1, 1])(state.sigma_zz)
    else
        nu = require_poisson(nu_val, mat)
        return nu * (sigma[1,1] + sigma[2,2])
    end
end

@inline function _get_out_strain(strain, mat, state, is_plane_strain::Bool, nu_val::Float64)
    is_plane_strain && return zero(typeof(strain[1, 1]))
    if hasproperty(state, :eps_out)
        return typeof(strain[1, 1])(state.eps_out)
    elseif hasproperty(state, :eps_zz)
        return typeof(strain[1, 1])(state.eps_zz)
    else
        nu = require_poisson(nu_val, mat)
        return -nu / (1 - nu) * (strain[1,1] + strain[2,2])
    end
end

function compute_volume_averages(grid, dh, cv, mat, states_old, u::AbstractVector, dt::Real, setup_meta::Dict)
    stress_sum = nothing
    strain_sum = nothing
    out_stress_sum = 0.0
    out_strain_sum = 0.0
    weight_sum = 0.0

    is_2d = get(setup_meta, "is_2d", false)
    is_plane_strain = is_2d && !get(setup_meta, "is_plane_stress", true)
    
    # NaN marks unavailable Poisson info; `require_poisson` errors loudly at point of use
    nu_val = is_2d ? something(material_poisson_or_nothing(mat, is_plane_strain), NaN) : NaN

    for cell_id in 1:getncells(grid)
        coords = getcoordinates(grid, cell_id)
        reinit!(cv, coords)
        c_dofs = celldofs(dh, cell_id)
        u_local = u[c_dofs]
        cell_states = states_old[cell_id]
        for qp in 1:getnquadpoints(cv)
            weight = getdetJdV(cv, qp)
            sigma = FerriteSolidMechanics.compute_qp_stress(mat, cv, qp, u_local, cell_states[qp]; dt=dt)
            strain = function_symmetric_gradient(cv, qp, u_local)

            if is_2d
                # Function barrier: specialize to the exact state type
                s_out = _get_out_stress(sigma, mat, cell_states[qp], is_plane_strain, nu_val)
                e_out = _get_out_strain(strain, mat, cell_states[qp], is_plane_strain, nu_val)
                out_stress_sum += s_out * weight
                out_strain_sum += e_out * weight
            end

            if stress_sum === nothing
                stress_sum = zero(sigma)
                strain_sum = zero(strain)
            end
            stress_sum += sigma * weight
            strain_sum += strain * weight
            weight_sum += weight
        end
    end

    weight_sum == 0 && error("Failed to compute volume average because quadrature weight sum is zero.")
    return stress_sum / weight_sum, strain_sum / weight_sum, out_stress_sum / weight_sum, out_strain_sum / weight_sum
end

function map_global_to_local_axis(axis_char::Char, setup_meta::Dict)
    is_2d = get(setup_meta, "is_2d", false)
    !is_2d && return lowercase(string(axis_char))

    kept_axes = setup_meta["kept_axes"]
    dropped_axis = setup_meta["dropped_axis"]

    ax_map = Dict('x' => 1, 'y' => 2, 'z' => 3)
    global_idx = ax_map[lowercase(axis_char)]

    if global_idx == dropped_axis
        return "dropped"
    end

    local_idx = findfirst(x -> x == global_idx, kept_axes)
    return ["x", "y"][local_idx]
end

function map_global_to_local_tensor_dir(direction::String, setup_meta::Dict)
    is_2d = get(setup_meta, "is_2d", false)
    !is_2d && return lowercase(direction)

    dir = lowercase(direction)
    if length(dir) == 1
        loc = map_global_to_local_axis(dir[1], setup_meta)
        return loc == "dropped" ? "dropped" : loc
    elseif length(dir) == 2
        loc1 = map_global_to_local_axis(dir[1], setup_meta)
        loc2 = map_global_to_local_axis(dir[2], setup_meta)
        if loc1 == "dropped" || loc2 == "dropped"
            return "dropped"
        end
        return loc1 * loc2
    end
    return dir
end

@inline function poisson_ratio_value(axial::Float64, lateral::Float64, eps::Float64)
    (isfinite(axial) && isfinite(lateral) && abs(axial) > eps) || return NaN
    return -lateral / axial
end

# One global axis of the volume-averaged strain, using the out-of-plane average when dropped in 2D
@inline function _poisson_axis_value(ax::Char, strain_avg, out_strain_avg, setup_meta)
    loc = map_global_to_local_axis(ax, setup_meta)
    return loc == "dropped" ? out_strain_avg : tensor_component_value(strain_avg, loc * loc)
end

function extract_outputs!(store::Dict{String,Vector{Float64}}, exp_config::Dict, setup_meta, u, r_measure, input_val::Float64, A0::Float64, stress_avg, strain_avg, out_stress_avg, out_strain_avg)
    force_sign = Float64(get(get(exp_config, "Runtime", Dict{String,Any}()), "force_sign", -1.0))
    is_2d = get(setup_meta, "is_2d", false)
    control = lowercase(string(get(exp_config, "control", "Disp")))
    input_axis = lowercase(string(get(exp_config, "load_component", "x")))

    for spec in get(exp_config, "_target_specs", Vector{Dict{String,Any}}())
        direction = spec["direction"]
        kind = lowercase(spec["kind"])
        name = spec["name"]

        if kind == "force" || kind == "disp"
            axis_char = direction[end]
            out_axis = lowercase(string(axis_char))
            local_axis = map_global_to_local_axis(axis_char, setup_meta)

            if local_axis == "dropped"
                push!(store[name], 0.0)
            else
                face_dofs = setup_meta["face_dofs"][local_axis]
                if kind == "force"
                    if control in ("force", "stress") && out_axis == input_axis
                        applied_force = control == "force" ? input_val : input_val * A0
                        push!(store[name], applied_force)
                    else
                        dropped = get(setup_meta, "dropped_axis", -1)
                        thickness = (is_2d && dropped in 1:3) ? setup_meta["dims"][dropped] : 1.0
                        push!(store[name], force_sign * sum(r_measure[face_dofs]) * thickness)
                    end
                else
                    push!(store[name], sum(u[face_dofs]) / max(length(face_dofs), 1))
                end
            end
        elseif kind == "stress" || kind == "strain"
            loc_dir = map_global_to_local_tensor_dir(direction, setup_meta)
            if loc_dir == "dropped"
                push!(store[name], kind == "stress" ? out_stress_avg : out_strain_avg)
            elseif contains(loc_dir, "dropped")
                push!(store[name], 0.0)
            else
                push!(store[name], tensor_component_value(kind == "stress" ? stress_avg : strain_avg, loc_dir))
            end
        elseif kind == "poisson"
            eps = Float64(get(get(exp_config, "Runtime", Dict{String,Any}()), "poisson_eps", 1e-12))
            dir = uppercase(direction)
            ax_val = _poisson_axis_value(dir[1], strain_avg, out_strain_avg, setup_meta)
            lat_val = length(dir) == 1 ? sum(_poisson_axis_value(c, strain_avg, out_strain_avg, setup_meta) for c in "XYZ" if c != dir[1]) / 2 : _poisson_axis_value(dir[2], strain_avg, out_strain_avg, setup_meta)
            push!(store[name], poisson_ratio_value(Float64(ax_val), Float64(lat_val), eps))
        else
            error("Unsupported output kind `$kind`.")
        end
    end
end

"""
    compute_L0_A0(dims, normal_idx)

Compute specimen length (L0) along the face-normal axis and cross-section area (A0) perpendicular to it,
given 3D dimensions and the normal axis index (1=x, 2=y, 3=z).
"""
function compute_L0_A0(dims, normal_idx::Int)
    L0 = dims[normal_idx]
    other_dims = [dims[i] for i in 1:length(dims) if i != normal_idx]
    A0 = prod(other_dims; init=1.0)
    return L0, A0
end

# Only `LocalAssemblyFailure` is a soft failure; unwrap other blowups so stepping can retry
_fe_recoverable_leaf(err) =
    err isa FerriteSolidMechanics.LocalAssemblyFailure || err isa DomainError ||
    err isa LinearAlgebra.SingularException || err isa AssertionError

function _fe_assembly_recoverable(err)
    if err isa TaskFailedException
        return isdefined(err, :task) && isdefined(err.task, :result) && _fe_assembly_recoverable(err.task.result)
    elseif err isa CompositeException
        return !isempty(err.exceptions) && all(_fe_assembly_recoverable, err.exceptions)
    end
    return _fe_recoverable_leaf(err)
end

function run_single_substep!(
    u::Vector{Float64},
    fem::FerriteSolidMechanics.GenericMaterialAssembler,
    dt::Float64,
    input_val::Float64,
    control::String,
    ch,
    right_dofs::Vector{Int},
    right_weights::Vector{Float64},
    L0::Float64,
    A0::Float64,
    newton_max_iters::Int,
    newton_tol::Float64,
    r_ext::Vector{Float64},
    r_newton::Vector{Float64},
    last_r_measure::Vector{Float64}
)
    trial_u = copy(u)
    ctl = lowercase(string(control))
    if ctl == "disp"
        Ferrite.update!(ch, input_val)
    elseif ctl == "strain"
        Ferrite.update!(ch, input_val * L0)
    end
    Ferrite.apply!(trial_u, ch)
    fill!(r_ext, 0.0)
    if ctl == "force"
        r_ext[right_dofs] .= input_val .* right_weights
    elseif ctl == "stress"
        r_ext[right_dofs] .= (input_val * A0) .* right_weights
    end
    fill!(last_r_measure, 0.0)

    for iter in 1:newton_max_iters
        res = try
            FerriteSolidMechanics.try_stiffness_matrix(fem, trial_u; dt=dt)
        catch err
            _fe_assembly_recoverable(err) || rethrow(err)
            (converged=false, K=nothing, r=nothing, error=err)
        end
        if !res.converged
            FerriteSolidMechanics.revert_states!(fem)
            return false, trial_u, last_r_measure
        end
        # Keep the pre-`apply_zero!` residual copy: loaded-face entries carry the reaction force
        @. r_newton = r_ext - res.r
        last_r_measure .= r_newton
        apply_zero!(res.K, r_newton, ch)
        norm(r_newton) < newton_tol && return true, trial_u, last_r_measure
        try
            trial_u .+= solve_newton_increment(res.K, r_newton)
        catch err
            if err isa DomainError || err isa LinearAlgebra.SingularException
                FerriteSolidMechanics.revert_states!(fem)
                return false, trial_u, last_r_measure
            else
                rethrow(err)
            end
        end
        Ferrite.apply!(trial_u, ch)
    end
    FerriteSolidMechanics.revert_states!(fem)
    return false, trial_u, last_r_measure
end

function run_simulation(
    params::Dict{String,Float64},
    exp_config::Dict,
    global_model_config::Dict,
    material_builder::Function,
    setup_builder::Function;
    return_diagnostics::Bool=false,
    penalty_mode::Bool=false,
    eval_id::Int=0
)
    name = exp_config["_name"]
    # Single-QP driver needs `solver = qp`, the built-in box setup and a supported load case, else FE
    if use_qp_solver(exp_config, setup_builder)
        return run_qp_simulation(params, exp_config, global_model_config, material_builder;
            return_diagnostics=return_diagnostics, penalty_mode=penalty_mode, eval_id=eval_id)
    end
    setup_res = setup_builder(name, exp_config, global_model_config)
    grid, dh, cv, ch = setup_res[1:4]
    setup_meta = if length(setup_res) >= 5 && setup_res[5] isa Dict
        setup_res[5]
    else
        Dict{String,Any}("face_dofs" => Dict("x" => setup_res[5], "y" => Int[], "z" => Int[]), "dims" => get(get(exp_config, "Geometry", Dict()), "dimensions", [1.0, 1.0, 1.0]))
    end

    # Inject variables into setup_meta for post-processing
    geom = haskey(exp_config, "Geometry") ? exp_config["Geometry"] : get(global_model_config, "Geometry", Dict())
    runtime = get(exp_config, "Runtime", Dict{String,Any}())
    setup_meta["is_2d"] = get(geom, "is_2d", false)
    setup_meta["allow_lateral_contraction_x"] = get(runtime, "allow_lateral_contraction_x", true)
    setup_meta["allow_lateral_contraction_y"] = get(runtime, "allow_lateral_contraction_y", true)
    setup_meta["allow_lateral_contraction_z"] = get(runtime, "allow_lateral_contraction_z", true)

    # Plane stress vs strain via the shared helper (explicit flags win, else the contraction flag decides)
    is_plane_stress = resolve_is_plane_stress(geom, runtime)
    setup_meta["is_plane_stress"] = is_plane_stress

    # Build material params: start from optimizer params, then inject 2D/plane-stress flags
    mat_params = copy(params)
    mat_params["is_2d"] = Float64(get(geom, "is_2d", false) ? 1.0 : 0.0)
    mat_params["is_plane_stress"] = Float64(is_plane_stress ? 1.0 : 0.0)

    mat = material_builder(mat_params)
    n_qp = getnquadpoints(cv)

    # --- Assembler-backed Newton loop (FerriteSolidMechanics owns K/r/states) ---
    # Match the setup CellValues quadrature (order + 1) so per-QP states align with post-processing
    quad_order = Int(get(geom, "interpolation_order", 1)) + 1
    fem = FerriteSolidMechanics.create_assembler(mat, dh, ch; quadrature_order=quad_order)
    fem_nqp = fem._sdh_nqp[fem._sdh_cell_to_sdh[1]]
    fem_nqp == n_qp || error("Assembler quadrature ($(fem_nqp) points) does not match the setup CellValues ($(n_qp) points); check interpolation_order/quadrature consistency.")
    # Linear materials carry no assembler state; post-processing still needs one per QP
    for cell_id in 1:getncells(grid)
        if !isassigned(fem.states, cell_id)
            fem.states[cell_id] = FerriteSolidMechanics.AbstractMaterialState[create_state(mat) for _ in 1:n_qp]
        end
    end
    states_old = fem.states   # alias kept for the diagnostics/postprocessing names below
    r_ext = zeros(ndofs(dh))
    r_newton = zeros(ndofs(dh))
    r_measure = zeros(ndofs(dh))
    # ----------------------------------------------------------------------

    u = zeros(ndofs(dh))
    control = lowercase(string(get(exp_config, "control", "Disp")))
    newton_max_iters = Int(get(runtime, "newton_max_iters", get(global_model_config, "newton_max_iters", 25)))
    newton_tol = Float64(get(runtime, "newton_tol", get(global_model_config, "newton_tol", 1e-6)))
    schedule = build_simulation_schedule(exp_config)

    # Direction-dependent L0/A0
    normal_idx = get(setup_meta, "global_normal_idx", get(setup_meta, "normal_idx", 1))
    dims = get(setup_meta, "dims", [1.0, 1.0, 1.0])
    L0, A0 = compute_L0_A0(dims, normal_idx)

    local_load_component = get(setup_meta, "load_component", lowercase(get(exp_config, "load_component", "x")))
    right_dofs = get(setup_meta["face_dofs"], local_load_component, Int[])
    # Traction weights from the setup; equal split as fallback for custom builders
    right_weights = get(get(setup_meta, "face_dof_weights", Dict{String,Vector{Float64}}()), local_load_component,
        fill(1.0 / max(length(right_dofs), 1), length(right_dofs)))
    times = Float64[0.0]
    inputs = Float64[input_value_at(exp_config, 0.0)]
    sim_outputs_dict = Dict{String,Vector{Float64}}(spec["name"] => Float64[0.0] for spec in get(exp_config, "_target_specs", Vector{Dict{String,Any}}()))
    last_force_vector = zeros(ndofs(dh))
    last_dt = 0.0
    history = Vector{Dict{String,Any}}()
    return_diagnostics && push!(history, Dict("time" => 0.0, "u" => copy(u), "force_vector" => copy(last_force_vector), "states_old" => deepcopy(states_old), "dt" => 0.0))

    build_diagnostics = function (; failed_at_time=nothing, failure_reason=nothing)
        diagnostics = Dict{String,Any}(
            "grid" => grid,
            "dh" => dh,
            "cv" => cv,
            "ch" => ch,
            "right_dofs" => right_dofs,
            "material" => mat,
            "u" => copy(u),
            "force_vector" => copy(last_force_vector),
            "states_old" => deepcopy(states_old),
            "dt_last" => last_dt,
            "history" => history,
            "setup_meta" => setup_meta,
        )
        if !isnothing(failed_at_time)
            diagnostics["failed_at_time"] = failed_at_time
            diagnostics["last_converged_time"] = current_time
            diagnostics["failure_reason"] = failure_reason
            diagnostics["partial"] = true
        end
        return diagnostics
    end

    controller = build_timestep_controller(schedule)
    current_time = 0.0
    accepted_steps = 0
    next_dt = min(schedule["start_dt"], schedule["first_step"])
    while current_time < schedule["total_time"] - 1e-12
        if accepted_steps >= schedule["step_budget"]
            reason = "Exceeded accepted-step budget ($(schedule["step_budget"])); the adaptive timestep collapsed for these parameters."
            if penalty_mode
                eval_str = eval_id > 0 ? " [Eval $eval_id]" : ""
                @warn "Time stepping exceeded step budget$eval_str for experiment `$name` at time $current_time. Returning penalty."
                if return_diagnostics
                    diagnostics = build_diagnostics(failed_at_time=current_time, failure_reason=reason)
                    return times, inputs, sim_outputs_dict, diagnostics, :penalty
                end
                return times, inputs, sim_outputs_dict, :penalty
            end
            error("Step budget exceeded for experiment `$name` at time $current_time. $reason")
        end
        target_end = current_time == 0.0 ? schedule["first_step"] : schedule["total_time"]
        dt = min(next_dt, target_end - current_time, schedule["max_dt"])
        dt = max(dt, 1e-15)  # prevent zero dt
        success = false
        committed_u = copy(u)
        committed_r = copy(last_force_vector)

        input_val = 0.0
        while !success
            end_time = current_time + dt
            input_val = input_value_at(exp_config, end_time)
            substep = run_single_substep!(u, fem, dt, input_val, control, ch, right_dofs, right_weights, L0, A0, newton_max_iters, newton_tol, r_ext, r_newton, r_measure)
            success = substep[1]
            if success
                committed_u = substep[2]
                committed_r = substep[3]
                next_dt = accept_step!(controller, dt)
            else
                adaptive = get(runtime, "adaptive_timestep", true)
                dt_next = nothing
                if adaptive
                    try
                        dt_next = reject_step!(controller, dt)
                    catch e
                        e isa TimeStepControllerExhausted || rethrow(e)
                    end
                end
                if isnothing(dt_next)
                    reason = adaptive ? "Adaptive time-step controller exhausted (reached min_dt or max_halvings)." : "Adaptive stepping disabled."
                    if penalty_mode
                        eval_str = eval_id > 0 ? " [Eval $eval_id]" : ""
                        @warn "Time stepping failed$eval_str for experiment `$name` at time $(current_time + dt). $reason Returning penalty."
                        if return_diagnostics
                            diagnostics = build_diagnostics(failed_at_time=current_time + dt, failure_reason=reason)
                            return times, inputs, sim_outputs_dict, diagnostics, :penalty
                        end
                        return times, inputs, sim_outputs_dict, :penalty
                    else
                        error("Newton convergence failed for experiment `$name` at time $(current_time + dt). $reason")
                    end
                end
                dt = dt_next
            end
        end

        # Commit the converged trial states (trial -> previous) via the assembler
        FerriteSolidMechanics.update_states!(fem)
        u .= committed_u
        last_force_vector .= committed_r
        current_time += dt
        accepted_steps += 1
        last_dt = dt
        push!(times, current_time)
        push!(inputs, input_value_at(exp_config, current_time))

        stress_avg, strain_avg, out_stress_avg, out_strain_avg = compute_volume_averages(grid, dh, cv, mat, states_old, u, dt, setup_meta)
        extract_outputs!(sim_outputs_dict, exp_config, setup_meta, u, last_force_vector, input_val, A0, stress_avg, strain_avg, out_stress_avg, out_strain_avg)

        return_diagnostics && push!(history, Dict("time" => current_time, "u" => copy(u), "force_vector" => copy(last_force_vector), "states_old" => deepcopy(states_old), "dt" => dt))
    end

    sim_output_final = sim_outputs_dict
    if !return_diagnostics
        return times, inputs, sim_output_final
    end

    diagnostics = build_diagnostics()
    return times, inputs, sim_output_final, diagnostics
end
