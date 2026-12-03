# QPSolver.jl: homogeneous single quadrature point solver; opt in via `solver = qp` when uniform fields permit replacing FE, else FE fallback

using Tensors
using LinearAlgebra

const _QP_SOLVER_ALIASES = Set((
    "qp", "pointwise", "point", "materialpoint", "material_point",
    "homogeneous", "homogeneous_qp", "0d", "zerod",
))

# `qp_checked`: QP cross-validated against FE at start parameters (fallback) and at the best fit (loud)
const _QP_CHECKED_ALIASES = Set((
    "qp_checked", "qpchecked", "qp_check", "qpcheck", "checked",
    "qp_validated", "qpvalidated", "validated", "qp_fe", "qpfe", "qp+check",
))

# Case-insensitive solver names; spaces/hyphens equal underscores
_solver_value(runtime::Dict) =
    replace(lowercase(strip(string(get(runtime, "solver", "fe")))), r"[\s\-]+" => "_")
_solver_is_qp_checked(runtime::Dict) = _solver_value(runtime) in _QP_CHECKED_ALIASES
_solver_is_qp(runtime::Dict) = _solver_value(runtime) in _QP_SOLVER_ALIASES || _solver_is_qp_checked(runtime)

"""
    use_qp_solver(exp_config, setup_builder) -> Bool

Decide whether the single QP solver can run this experiment. Requires `solver = qp`,
the built-in homogeneous box setup, and a 3D `normal` or `simple_shear` load case. Anything
else falls back to the full FE path (warned once). Even when this returns `true`, the optimizer's
[`calibrate_qp_solver!`](@ref) may still disable QP for an experiment whose QP output
does not match FE at the start parameters.
"""
function use_qp_solver(exp_config::Dict, setup_builder::Function)
    runtime = get(exp_config, "Runtime", Dict{String,Any}())
    _solver_is_qp(runtime) || return false
    if setup_builder !== default_build_fe_setup
        @warn "solver=qp requested but a custom setup_builder is in use; falling back to full FE." maxlog = 1
        return false
    end
    geom = get(exp_config, "Geometry", Dict{String,Any}())
    # Planned extension (skipped for now): 2D plane stress / plane strain single-QP support; keep FE fallback until 2D wrappers, thickness outputs, and model-specific plane stress rules are covered.
    if get(geom, "is_2d", false)
        @warn "solver=qp is not yet supported in 2D; falling back to full FE." maxlog = 1
        return false
    end
    load_case = lowercase(string(get(exp_config, "load_case", "normal")))
    if !(load_case in ("normal", "simple_shear"))
        @warn "solver=qp supports the 'normal' and 'simple_shear' load cases only (not '$load_case'); falling back to full FE." maxlog = 1
        return false
    end
    if load_case == "simple_shear"
        nels = get(geom, "nels", get(geom, "num_elements", [1, 1, 1]))
        if any(n -> n > 1, nels)
            name = get(exp_config, "_name", "experiment")
            @warn "Experiment `$name` uses `simple_shear` with a multi-element mesh (nels=$nels) and `solver=$(_solver_value(runtime))`: FE simple shear has traction-free side faces and a non-uniform stress field, so it is expected to differ from the homogeneous single quadrature point (QP) solver (use 1x1x1 for homogeneous simple shear, or `solver = fe` for multi-element shear)." _id = Symbol("qp_simple_shear_multiel_", name) maxlog = 1
        end
    end
    return true
end

_qp_recoverable(err) =
    err isa FerriteSolidMechanics.LocalAssemblyFailure || err isa DomainError ||
    err isa LinearAlgebra.SingularException || err isa AssertionError

# Handle the three FerriteSolidMechanics `material_response` state conventions: immutable value, mutable replacement, or `set_trial!`
function _qp_store_trial(working, new)
    new === working && return working
    if new isa FerriteSolidMechanics.AbstractMaterialState
        return new
    end
    FerriteSolidMechanics.set_trial!(working, new)
    return working
end

# Diagonal small strain/finite stretch; return (ok, tangent, working, σ_cauchy, σ_nominal)
function _qp_eval_diag(mat, committed, working, dt, smallstrain::Bool, d::Vector{Float64}, cache)
    cp = FerriteSolidMechanics.copy_state!(working, committed)
    cp isa FerriteSolidMechanics.AbstractMaterialState && (working = cp)
    if smallstrain
        ε = SymmetricTensor{2,3}((i, j) -> i == j ? d[i] : 0.0)
        try
            σ, C, new = FerriteSolidMechanics.material_response(mat, ε, working, dt, cache)
            working = _qp_store_trial(working, new)
            return true, C, working, σ, σ
        catch err
            _qp_recoverable(err) && return false, zero(SymmetricTensor{4,3}), working, zero(SymmetricTensor{2,3}), zero(SymmetricTensor{2,3})
            rethrow(err)
        end
    else
        if any(x -> !isfinite(x) || x <= 0.0, d)
            return false, zero(Tensor{4,3}), working, zero(Tensor{2,3}), zero(Tensor{2,3})
        end
        F = Tensor{2,3}((i, j) -> i == j ? d[i] : 0.0)
        try
            P, A, new = FerriteSolidMechanics.material_response(mat, F, working, dt, cache)
            working = _qp_store_trial(working, new)
            σc = (P ⋅ transpose(F)) / det(F)
            return true, A, working, σc, P
        catch err
            _qp_recoverable(err) && return false, zero(Tensor{4,3}), working, zero(Tensor{2,3}), zero(Tensor{2,3})
            rethrow(err)
        end
    end
end

# Solve one homogeneous uniaxial/plane strain step; warm-start the unknown transverse/axial component from the previous step just like FE
function _qp_solve_step(mat, committed, working, dt, smallstrain::Bool, force_control::Bool,
    cauchy_control::Bool, a::Int, laterals::Vector{Int}, lateral_free, driven_strain::Float64,
    target_stress::Float64, newton_max_iters::Int, newton_tol::Float64, cache;
    d_guess::Union{Nothing,Vector{Float64}}=nothing)

    d = smallstrain ? zeros(3) : ones(3)
    d_guess === nothing || copyto!(d, d_guess)
    if !force_control
        d[a] = smallstrain ? driven_strain : (1.0 + driven_strain)
    end
    unknown = Int[]
    force_control && push!(unknown, a)
    for L in laterals
        lateral_free[L] && push!(unknown, L)
    end

    residual(σc, Pn) = Float64[
        (ax == a && force_control) ? ((cauchy_control ? σc[ax, ax] : Pn[ax, ax]) - target_stress) : Pn[ax, ax]
        for ax in unknown
    ]
    grad_of(dvec) = Tensor{2,3}((i, j) -> i == j ? (smallstrain ? dvec[i] : dvec[i] - 1.0) : 0.0)

    ok, tang, working, σc, Pn = _qp_eval_diag(mat, committed, working, dt, smallstrain, d, cache)
    ok || return false, zero(Tensor{2,3}), σc, Pn, working

    tol = max(min(newton_tol, 1e-12), newton_tol * max(norm(Pn), abs(target_stress)))

    for _ in 1:newton_max_iters
        R = residual(σc, Pn)
        if isempty(unknown) || norm(R) <= tol
            return true, grad_of(d), σc, Pn, working
        end

        n = length(unknown)
        J = zeros(Float64, n, n)
        area_fac = smallstrain ? 1.0 : ((d[1] * d[2] * d[3]) / d[a])
        for (row, ak) in enumerate(unknown)
            if ak == a && cauchy_control
                for (col, al) in enumerate(unknown)
                    J[row, col] = tang[a, a, al, al] / area_fac - (al != a ? σc[a, a] / d[al] : 0.0)
                end
            else
                for (col, al) in enumerate(unknown)
                    J[row, col] = tang[ak, ak, al, al]
                end
            end
        end
        δ = try
            -(J \ R)
        catch
            return false, zero(Tensor{2,3}), σc, Pn, working
        end
        all(isfinite, δ) || return false, zero(Tensor{2,3}), σc, Pn, working

        # Damped Newton: keep stretches positive, accept only residual-decreasing updates
        λ = 1.0
        if !smallstrain
            for (k, ak) in enumerate(unknown)
                while λ > 1e-8 && d[ak] + λ * δ[k] < 0.05
                    λ /= 2
                end
            end
        end
        Rnorm = norm(R)
        accepted = false
        for _ in 0:8
            d_trial = copy(d)
            for (k, ak) in enumerate(unknown)
                d_trial[ak] += λ * δ[k]
            end
            ok, tang_t, working, σc_t, Pn_t = _qp_eval_diag(mat, committed, working, dt, smallstrain, d_trial, cache)
            if ok
                Rt = norm(residual(σc_t, Pn_t))
                tol_t = max(min(newton_tol, 1e-12), newton_tol * max(norm(Pn_t), abs(target_stress)))
                if Rt <= tol_t
                    return true, grad_of(d_trial), σc_t, Pn_t, working
                elseif Rt < Rnorm
                    d = d_trial
                    tang, σc, Pn = tang_t, σc_t, Pn_t
                    tol = tol_t
                    accepted = true
                    break
                end
            end
            λ /= 2
        end
        accepted || return false, zero(Tensor{2,3}), σc, Pn, working
    end
    return false, zero(Tensor{2,3}), σc, Pn, working
end

# Homogeneous simple shear: shear gamma along (c, n) and transverse stretch/strain d_t along axis t
function _qp_eval_simple_shear(mat, committed, working, dt, smallstrain::Bool, n::Int, c::Int, t::Int, gamma::Float64, d_t::Float64, cache)
    cp = FerriteSolidMechanics.copy_state!(working, committed)
    cp isa FerriteSolidMechanics.AbstractMaterialState && (working = cp)
    if smallstrain
        H = Tensor{2,3}((i, j) -> (i == c && j == n) ? gamma : (i == t && j == t ? d_t : 0.0))
        ε = symmetric(H)
        try
            σ, C, new = FerriteSolidMechanics.material_response(mat, ε, working, dt, cache)
            working = _qp_store_trial(working, new)
            return true, C, working, σ, σ
        catch err
            _qp_recoverable(err) && return false, zero(SymmetricTensor{4,3}), working, zero(SymmetricTensor{2,3}), zero(SymmetricTensor{2,3})
            rethrow(err)
        end
    else
        if !(isfinite(gamma) && isfinite(d_t) && d_t > 0.0)
            return false, zero(Tensor{4,3}), working, zero(Tensor{2,3}), zero(Tensor{2,3})
        end
        F = Tensor{2,3}((i, j) -> i == j ? (i == t ? d_t : 1.0) : ((i == c && j == n) ? gamma : 0.0))
        try
            P, A, new = FerriteSolidMechanics.material_response(mat, F, working, dt, cache)
            working = _qp_store_trial(working, new)
            σc = (P ⋅ transpose(F)) / d_t
            return true, A, working, σc, P
        catch err
            _qp_recoverable(err) && return false, zero(Tensor{4,3}), working, zero(Tensor{2,3}), zero(Tensor{2,3})
            rethrow(err)
        end
    end
end

function _qp_solve_simple_shear_step(mat, committed, working, dt, smallstrain::Bool, force_control::Bool,
    cauchy_control::Bool, n::Int, c::Int, t::Int, lateral_t_free::Bool, driven_gamma::Float64,
    target_stress::Float64, newton_max_iters::Int, newton_tol::Float64, cache;
    guess::Union{Nothing,Vector{Float64}}=nothing)

    gamma = force_control ? (guess === nothing ? 0.0 : guess[1]) : driven_gamma
    d_t = guess === nothing ? (smallstrain ? 0.0 : 1.0) : guess[2]

    unknown = Symbol[]
    force_control && push!(unknown, :gamma)
    lateral_t_free && push!(unknown, :dt)

    residual(σc, Pn) = Float64[
        uk == :gamma ? ((cauchy_control ? σc[c, n] : Pn[c, n]) - target_stress) : Pn[t, t]
        for uk in unknown
    ]
    grad_of(g, dt_val) = Tensor{2,3}((i, j) -> (i == c && j == n) ? g : (i == t && j == t ? (smallstrain ? dt_val : dt_val - 1.0) : 0.0))

    ok, tang, working, σc, Pn = _qp_eval_simple_shear(mat, committed, working, dt, smallstrain, n, c, t, gamma, d_t, cache)
    ok || return false, zero(Tensor{2,3}), σc, Pn, working, [gamma, d_t]

    tol = max(min(newton_tol, 1e-12), newton_tol * max(norm(Pn), abs(target_stress)))

    for _ in 1:newton_max_iters
        R = residual(σc, Pn)
        if isempty(unknown) || norm(R) <= tol
            return true, grad_of(gamma, d_t), σc, Pn, working, [gamma, d_t]
        end

        m = length(unknown)
        J = zeros(Float64, m, m)
        for (row, rsym) in enumerate(unknown), (col, csym) in enumerate(unknown)
            if rsym == :gamma && cauchy_control
                if csym == :gamma
                    J[row, col] = tang[c, n, c, n] / d_t
                else
                    J[row, col] = tang[c, n, t, t] / d_t - σc[c, n] / d_t
                end
            elseif rsym == :gamma
                J[row, col] = csym == :gamma ? tang[c, n, c, n] : tang[c, n, t, t]
            else
                J[row, col] = csym == :gamma ? tang[t, t, c, n] : tang[t, t, t, t]
            end
        end

        δ = try
            -(J \ R)
        catch
            return false, zero(Tensor{2,3}), σc, Pn, working, [gamma, d_t]
        end
        all(isfinite, δ) || return false, zero(Tensor{2,3}), σc, Pn, working, [gamma, d_t]

        λ = 1.0
        dt_idx = findfirst(==(:dt), unknown)
        g_idx = findfirst(==(:gamma), unknown)
        if !smallstrain && !isnothing(dt_idx)
            while λ > 1e-8 && d_t + λ * δ[dt_idx] < 0.05
                λ /= 2
            end
        end

        Rnorm = norm(R)
        accepted = false
        for _ in 0:8
            g_trial = isnothing(g_idx) ? gamma : (gamma + λ * δ[g_idx])
            dt_trial = isnothing(dt_idx) ? d_t : (d_t + λ * δ[dt_idx])
            ok, tang_t, working, σc_t, Pn_t = _qp_eval_simple_shear(mat, committed, working, dt, smallstrain, n, c, t, g_trial, dt_trial, cache)
            if ok
                Rt = norm(residual(σc_t, Pn_t))
                tol_t = max(min(newton_tol, 1e-12), newton_tol * max(norm(Pn_t), abs(target_stress)))
                if Rt <= tol_t
                    return true, grad_of(g_trial, dt_trial), σc_t, Pn_t, working, [g_trial, dt_trial]
                elseif Rt < Rnorm
                    gamma, d_t = g_trial, dt_trial
                    tang, σc, Pn = tang_t, σc_t, Pn_t
                    tol = tol_t
                    accepted = true
                    break
                end
            end
            λ /= 2
        end
        accepted || return false, zero(Tensor{2,3}), σc, Pn, working, [gamma, d_t]
    end
    return false, zero(Tensor{2,3}), σc, Pn, working, [gamma, d_t]
end

# Append one converged step with the FE measures (Cauchy stress, small strain, nominal force)
function _qp_extract_outputs!(store::Dict{String,Vector{Float64}}, exp_config::Dict,
    H, σ_cauchy, σ_nominal, input_val::Float64, A0::Float64, dims::Vector{Float64},
    normal_idx::Int, comp_input_idx::Int, control::String)
    strain = symmetric(H)
    ctl = lowercase(control)
    for spec in get(exp_config, "_target_specs", Vector{Dict{String,Any}}())
        name = spec["name"]
        kind = lowercase(spec["kind"])
        direction = spec["direction"]
        if kind == "stress"
            push!(store[name], tensor_component_value(σ_cauchy, direction))
        elseif kind == "nominalstress"
            push!(store[name], tensor_component_value(σ_nominal, direction))
        elseif kind == "strain"
            val = tensor_component_value(strain, direction)
            if length(direction) == 2 && uppercase(direction[1]) != uppercase(direction[2])
                val *= 2.0
            end
            push!(store[name], val)
        elseif kind == "poisson"
            eps = Float64(get(get(exp_config, "Runtime", Dict{String,Any}()), "poisson_eps", 1e-12))
            dir = uppercase(direction)
            ax_val = Float64(tensor_component_value(strain, lowercase(string(dir[1])) ^ 2))
            lat_val = length(dir) == 1 ? sum(Float64(tensor_component_value(strain, lowercase(string(c)) ^ 2)) for c in "XYZ" if c != dir[1]) / 2 : Float64(tensor_component_value(strain, lowercase(string(dir[2])) ^ 2))
            push!(store[name], poisson_ratio_value(ax_val, lat_val, eps))
        elseif kind == "force"
            dir_lc = lowercase(direction)
            if length(dir_lc) == 2
                face_idx = AXIS_TO_INDEX[string(dir_lc[1])]
                comp_idx = AXIS_TO_INDEX[string(dir_lc[2])]
            else
                comp_idx = AXIS_TO_INDEX[dir_lc]
                face_idx = comp_idx == comp_input_idx ? normal_idx : comp_idx
            end
            if ctl in ("force", "nominalstress") && face_idx == normal_idx && comp_idx == comp_input_idx
                push!(store[name], ctl == "force" ? input_val : input_val * A0)
            elseif ctl == "stress" && face_idx == normal_idx && comp_idx == comp_input_idx
                push!(store[name], σ_nominal[comp_idx, face_idx] * A0)
            else
                A_out = prod(dims) / dims[face_idx]
                push!(store[name], σ_nominal[comp_idx, face_idx] * A_out)
            end
        elseif kind == "disp"
            dir_lc = lowercase(direction)
            if length(dir_lc) == 2
                face_idx = AXIS_TO_INDEX[string(dir_lc[1])]
                comp_idx = AXIS_TO_INDEX[string(dir_lc[2])]
            else
                comp_idx = AXIS_TO_INDEX[dir_lc]
                face_idx = comp_idx == comp_input_idx ? normal_idx : comp_idx
            end
            push!(store[name], H[comp_idx, face_idx] * dims[face_idx])
        else
            error("Unsupported output kind `$kind`.")
        end
    end
end

"""
    run_qp_simulation(params, exp_config, global_model_config, material_builder; kwargs...)

Homogeneous single quadrature point counterpart to [`run_simulation`](@ref) for 3D `normal`
and `simple_shear` load cases. Returns the same `(times, inputs, sim_outputs)` tuple (or
`(..., :penalty)` when a step fails under `penalty_mode`). `return_diagnostics` is
accepted for signature parity; VTU export runs an FE pass when enabled.
"""
function run_qp_simulation(
    params::Dict{String,Float64},
    exp_config::Dict,
    global_model_config::Dict,
    material_builder::Function;
    return_diagnostics::Bool=false,
    penalty_mode::Bool=false,
    eval_id::Int=0,
)
    name = exp_config["_name"]
    if !haskey(exp_config, "_input_itp") && haskey(exp_config, "raw_time_points") && haskey(exp_config, "_input_spec")
        exp_config["_input_itp"] = build_linear_itp(Float64.(exp_config["raw_time_points"]), Float64.(exp_config["_input_spec"]["values"]))
    end
    geom = haskey(exp_config, "Geometry") ? exp_config["Geometry"] : get(global_model_config, "Geometry", Dict())
    runtime = get(exp_config, "Runtime", Dict{String,Any}())
    dims = Float64.(get(geom, "dimensions", [1.0, 1.0, 1.0]))

    load_case = lowercase(string(get(exp_config, "load_case", "normal")))
    is_shear = (load_case == "simple_shear")
    face_normal_axis = lowercase(string(get(exp_config, "face_normal_axis", "x")))
    load_component = lowercase(string(get(exp_config, "load_component", face_normal_axis)))
    control = lowercase(string(get(exp_config, "control", "Disp")))
    force_control = control in ("force", "stress", "nominalstress")

    a = AXIS_TO_INDEX[face_normal_axis]
    comp_idx = is_shear ? AXIS_TO_INDEX[load_component] : a
    transverse_idx = is_shear ? only([i for i in 1:3 if i != a && i != comp_idx]) : a
    laterals = [i for i in 1:3 if i != a]
    axis_names = ("x", "y", "z")
    lateral_free = ntuple(i -> get(runtime, "allow_lateral_contraction_$(axis_names[i])", true), 3)
    L0, A0 = compute_L0_A0(dims, a)

    # Build the 3D material once (QP is 3D only; no plane wrappers here)
    mat_params = copy(params)
    mat_params["is_2d"] = 0.0
    mat_params["is_plane_stress"] = 1.0
    mat = material_builder(mat_params)
    smallstrain = FerriteSolidMechanics.kinematics(mat) isa FerriteSolidMechanics.SmallStrain
    cauchy_control = (control == "stress" && !smallstrain)
    cache = FerriteSolidMechanics.allocate_material_cache(mat)

    committed = create_state(mat)
    working = create_state(mat)

    newton_max_iters = Int(get(runtime, "newton_max_iters", get(global_model_config, "newton_max_iters", 25)))
    newton_tol = Float64(get(runtime, "newton_tol", get(global_model_config, "newton_tol", 1e-6)))
    schedule = build_simulation_schedule(exp_config)

    times = Float64[0.0]
    inputs = Float64[input_value_at(exp_config, 0.0)]
    sim_outputs = Dict{String,Vector{Float64}}(
        spec["name"] => (lowercase(spec["kind"]) == "poisson" ? Float64[NaN] : Float64[0.0])
        for spec in get(exp_config, "_target_specs", Vector{Dict{String,Any}}())
    )

    penalty_return() = return_diagnostics ? (times, inputs, sim_outputs, Dict{String,Any}("qp" => true), :penalty) : (times, inputs, sim_outputs, :penalty)

    checkpoints = schedule["checkpoints"]
    cp_idx = 1
    controller = build_timestep_controller(schedule)
    current_time = 0.0
    accepted_steps = 0
    next_dt = min(schedule["start_dt"], schedule["first_step"])
    d_prev = nothing       # previous accepted diagonal/shear state; warm-starts local Newton
    shear_prev = nothing
    while current_time < schedule["total_time"] - 1e-12
        if accepted_steps >= schedule["step_budget"]
            reason = "Exceeded accepted-step budget ($(schedule["step_budget"])); the adaptive timestep collapsed for these parameters."
            if penalty_mode
                eval_str = eval_id > 0 ? " [Eval $eval_id]" : ""
                @warn "QP time stepping exceeded step budget$eval_str for experiment `$name` at time $current_time. Returning penalty."
                return penalty_return()
            end
            error("QP step budget exceeded for experiment `$name` at time $current_time. $reason")
        end

        while cp_idx < length(checkpoints) && checkpoints[cp_idx] <= current_time + 1e-12
            cp_idx += 1
        end
        target_end = checkpoints[cp_idx]
        dt_planned = min(next_dt, schedule["max_dt"])
        dt_to_target = target_end - current_time
        was_clipped = dt_to_target < dt_planned - 1e-12
        dt = max(min(dt_planned, dt_to_target), 1e-15)
        success = false
        had_rejection = false
        input_val = 0.0
        step_H = zero(Tensor{2,3})
        local step_sigma, step_nominal, step_shear_guess

        while !success
            end_time = current_time + dt
            input_val = input_value_at(exp_config, end_time)
            driven_strain = control == "disp" ? input_val / L0 : input_val   # Strain: axial or engineering shear
            target_stress = control == "force" ? input_val / A0 : (control in ("stress", "nominalstress") ? input_val : 0.0)

            if is_shear
                ok, H, σc, Pn, working, step_shear_guess = _qp_solve_simple_shear_step(
                    mat, committed, working, dt, smallstrain, force_control, cauchy_control,
                    a, comp_idx, transverse_idx, lateral_free[transverse_idx],
                    driven_strain, target_stress, newton_max_iters, newton_tol, cache;
                    guess=shear_prev)
            else
                ok, H, σc, Pn, working = _qp_solve_step(mat, committed, working, dt, smallstrain,
                    force_control, cauchy_control, a, laterals, lateral_free, driven_strain, target_stress,
                    newton_max_iters, newton_tol, cache; d_guess=d_prev)
            end

            if ok
                success = true
                step_H = H
                step_sigma = σc
                step_nominal = Pn
                if is_shear
                    shear_prev = step_shear_guess
                else
                    d_prev = Float64[H[i, i] + (smallstrain ? 0.0 : 1.0) for i in 1:3]
                end
                us = FerriteSolidMechanics.update_state!(working)
                committed = us isa FerriteSolidMechanics.AbstractMaterialState ? us : working
                working = create_state(mat)
                accepted_dt = accept_step!(controller, dt)
                next_dt = (was_clipped && !had_rejection) ? max(accepted_dt, next_dt) : accepted_dt
            else
                had_rejection = true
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
                    if penalty_mode
                        eval_str = eval_id > 0 ? " [Eval $eval_id]" : ""
                        reason = adaptive ? "Adaptive time-step controller exhausted." : "Adaptive stepping disabled."
                        @warn "QP local solve failed$eval_str for experiment `$name` at time $(current_time + dt). $reason Returning penalty."
                        return penalty_return()
                    end
                    error("QP local solve failed for experiment `$name` at time $(current_time + dt).")
                end
                dt = dt_next
            end
        end

        current_time += dt
        accepted_steps += 1
        push!(times, current_time)
        push!(inputs, input_value_at(exp_config, current_time))
        _qp_extract_outputs!(sim_outputs, exp_config, step_H, step_sigma, step_nominal, input_val, A0, dims, a, comp_idx, control)
    end

    return_diagnostics ? (times, inputs, sim_outputs, Dict{String,Any}("qp" => true)) : (times, inputs, sim_outputs)
end

# Compare series by interpolation since QP and FE take different steps
function _qp_series_match(tq, oq::Dict, tf, of::Dict; rtol::Float64=1e-3)
    (isempty(tq) || isempty(tf)) && return false
    abs(tq[end] - tf[end]) <= 1e-6 * max(1.0, tq[end], tf[end]) || return false
    tmax = min(tq[end], tf[end])
    tmax <= 0 && return false
    t_eps = 1e-12 * max(1.0, tmax)
    for k in keys(oq)
        haskey(of, k) || return false
        vq_vec, vf_vec = oq[k], of[k]
        # Skip leading NaN steps (e.g. Poisson ratio at zero strain); interior/trailing NaNs still fail
        q_start = findfirst(isfinite, vq_vec)
        f_start = findfirst(isfinite, vf_vec)
        (isnothing(q_start) || isnothing(f_start)) && return false
        tq_sub, vq_sub = tq[q_start:end], vq_vec[q_start:end]
        tf_sub, vf_sub = tf[f_start:end], vf_vec[f_start:end]
        (all(isfinite, vq_sub) && all(isfinite, vf_sub)) || return false
        itp_q = build_linear_itp(tq_sub, vq_sub; skip_nonfinite=false)
        itp_f = build_linear_itp(tf_sub, vf_sub; skip_nonfinite=false)
        (isnothing(itp_q) || isnothing(itp_f)) && return false
        compared = 0
        for frac in (0.25, 0.5, 0.75, 1.0)
            t = frac * tmax
            q_valid = t >= tq_sub[1] - t_eps
            f_valid = t >= tf_sub[1] - t_eps
            q_valid == f_valid || return false
            q_valid || continue
            vq = itp_q(t)
            vf = itp_f(t)
            (isfinite(vq) && isfinite(vf)) || return false
            scale = max(abs(vf), abs(vq), 1e-6)
            abs(vq - vf) / scale > rtol && return false
            compared += 1
        end
        compared > 0 || return false
    end
    return true
end

"""
    calibrate_qp_solver!(experiments, config, material_builder, setup_builder, state)

For every experiment requesting the **checked** QP mode (`solver = qp_checked`), run
one QP and one FE simulation at the start parameters (or `params` if supplied) and compare.
Keep QP only where the two agree within tolerance; otherwise disable QP for that experiment
(set `solver = fe`) so the run stays correct. This one-time startup cost buys an
experiment-level correctness guarantee for the rest of the optimization; the loop is
closed at the optimum by [`final_check_qp_solver`](@ref). Experiments requesting
plain `solver = qp` are trusted without validation.
"""
function calibrate_qp_solver!(experiments::Vector{Dict}, config::Dict, material_builder::Function,
    setup_builder::Function, state; params::Union{Nothing,Dict{String,Float64}}=nothing, rtol::Float64=1e-3)
    checked(e) = _solver_is_qp_checked(get(e, "Runtime", Dict{String,Any}()))
    any(e -> checked(e) && use_qp_solver(e, setup_builder), experiments) || return
    eval_params = isnothing(params) ? start_parameter_dict(config) : params
    model_config = get(config, "Model", Dict())
    for exp in experiments
        checked(exp) || continue
        use_qp_solver(exp, setup_builder) || continue
        name = exp["_name"]
        exp_fe = deepcopy(exp)
        delete!(exp_fe, "_cached_fe_setup")
        exp_fe["Runtime"]["solver"] = "fe"
        reason = ""
        matched = try
            qp_res = run_qp_simulation(eval_params, exp, model_config, material_builder; penalty_mode=true)
            fe_res = run_simulation(eval_params, exp_fe, model_config, material_builder, setup_builder; penalty_mode=true)
            qp_complete = !(length(qp_res) >= 4 && qp_res[end] === :penalty)
            fe_complete = !(length(fe_res) >= 4 && fe_res[end] === :penalty)
            tq, oq = qp_res[1], qp_res[3]
            tf, of = fe_res[1], fe_res[3]
            if !qp_complete
                reason = "QP did not complete the time march at validation parameters (local solve less robust than FE for this material)"
                false
            elseif !fe_complete
                reason = "FE reference run did not complete at validation parameters; cannot validate QP"
                false
            elseif !_qp_series_match(tq, oq, tf, of; rtol=rtol)
                geom_exp = get(exp, "Geometry", Dict{String,Any}())
                nels_exp = get(geom_exp, "nels", get(geom_exp, "num_elements", [1, 1, 1]))
                is_multi_shear = lowercase(string(get(exp, "load_case", "normal"))) == "simple_shear" && any(n -> n > 1, nels_exp)
                reason = is_multi_shear ?
                    "single point output differs from multi-element FE simple_shear (expected: FE has traction-free side faces, whereas QP assumes homogeneous deformation)" :
                    "single point output differs from FE beyond rtol=$rtol at validation parameters"
                false
            else
                true
            end
        catch err
            @warn "QP self-check could not run for experiment `$name`; using full FE." exception = (err, catch_backtrace())
            reason = "self-check raised an error"
            false
        end
        if matched
            msg = "QP solver validated against FE for experiment `$name` (rtol=$rtol); using fast single-point path."
            println(msg)
            append_progress_log(state, msg)
        else
            exp["Runtime"]["solver"] = "fe"
            msg = "QP solver disabled for experiment `$name`: $reason. Falling back to full FE."
            @warn msg
            append_progress_log(state, msg)
        end
    end
    return
end

"""
    final_check_qp_solver(experiments, config, material_builder, setup_builder, state, best_params)

For every experiment that ran on the checked QP mode (`solver = qp_checked`), rerun
QP and FE once at the final best-fit parameters and report whether the single point
result still matches the full FE solution there. [`calibrate_qp_solver!`](@ref)
validates at the start parameters; this closes the loop at the optimum, where it
matters. A mismatch does not alter the results; it is loudly reported so the fit
can be rerun with `solver = fe` if needed.
"""
function final_check_qp_solver(experiments::Vector{Dict}, config::Dict, material_builder::Function,
    setup_builder::Function, state, best_params::Dict{String,Float64}; rtol::Float64=1e-3)
    model_config = get(config, "Model", Dict())
    for exp in experiments
        _solver_is_qp_checked(get(exp, "Runtime", Dict{String,Any}())) || continue
        use_qp_solver(exp, setup_builder) || continue
        name = exp["_name"]
        try
            exp_fe = deepcopy(exp)
            delete!(exp_fe, "_cached_fe_setup")
            exp_fe["Runtime"]["solver"] = "fe"
            qp_res = run_qp_simulation(best_params, exp, model_config, material_builder; penalty_mode=true)
            fe_res = run_simulation(best_params, exp_fe, model_config, material_builder, setup_builder; penalty_mode=true)
            qp_ok = qp_res[end] !== :penalty
            fe_ok = fe_res[end] !== :penalty
            matched = qp_ok && fe_ok && _qp_series_match(qp_res[1], qp_res[3], fe_res[1], fe_res[3]; rtol=rtol)
            if matched
                msg = "QP final check passed for experiment `$name`: single-point result matches full FE at the best-fit parameters (rtol=$rtol)."
                println(msg)
                append_progress_log(state, msg)
            else
                msg = "QP final check FAILED for experiment `$name`: single-point result deviates from full FE at the best-fit parameters (rtol=$rtol). Treat the fitted parameters with care and consider re-running with solver=fe."
                @warn msg
                append_progress_log(state, msg)
            end
        catch err
            @warn "QP final check could not run for experiment `$name`." exception = (err, catch_backtrace())
            append_progress_log(state, "QP final check errored for experiment `$name`: $err")
        end
    end
    return
end
