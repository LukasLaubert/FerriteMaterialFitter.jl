# QPSolver.jl
# Homogeneous single-quadrature-point calibration driver.
#
# For a uniaxial ("normal") homogeneous load case, the FE solution on a uniform box
# mesh is a constant field, so the whole grid/assembly/solve can be replaced by
# driving the constitutive model at a single material point via
# `FerriteMaterials.material_response` and solving the lateral (and, under
# force/stress control, the axial) mixed stress/strain control locally. This avoids
# building a grid and assembling and solving a global system on every objective
# evaluation.
#
# It is opt-in per run via the `solver = qp` workbook setting (global or per data
# sheet) and only for the built-in homogeneous box setup. Because a single material
# point cannot reproduce every material's FE result exactly (history-dependent
# finite-strain models can follow a different path), the optimizer validates the QP
# path against one FE run at the start parameters per experiment and only keeps QP
# where they agree (see `calibrate_qp_solver!`); otherwise it silently falls back to
# the full FE path. Outputs use the same measures as the FE path: Cauchy stress,
# small symmetric-gradient strain, and nominal reaction force.

using Tensors
using LinearAlgebra

const _QP_SOLVER_ALIASES = Set((
    "qp", "pointwise", "point", "materialpoint", "material_point",
    "homogeneous", "homogeneous_qp", "0d", "zerod",
))

# Third solver mode: single-point fitting cross-validated against full FE — per
# experiment at the start parameters (with fallback to FE on mismatch, see
# `calibrate_qp_solver!`) and once more at the final best-fit parameters
# (`final_check_qp_solver`). Plain `qp` skips both checks and trusts the user.
const _QP_CHECKED_ALIASES = Set((
    "qp_checked", "qpchecked", "qp_check", "qpcheck", "checked",
    "qp_validated", "qpvalidated", "validated", "qp_fe", "qpfe", "qp+check",
))

# Normalize like the rest of the workbook parsing: case-insensitive and tolerant
# of space/hyphen vs underscore (`QP Checked` == `qp_checked`).
_solver_value(runtime::Dict) =
    replace(lowercase(strip(string(get(runtime, "solver", "fe")))), r"[\s\-]+" => "_")
_solver_is_qp_checked(runtime::Dict) = _solver_value(runtime) in _QP_CHECKED_ALIASES
_solver_is_qp(runtime::Dict) = _solver_value(runtime) in _QP_SOLVER_ALIASES || _solver_is_qp_checked(runtime)

"""
    use_qp_solver(exp_config, setup_builder) -> Bool

Decide whether the single-QP driver can run this experiment. Requires `solver = qp`,
the built-in homogeneous box setup, a 3D `normal` load case. Anything else falls back
to the full FE path (warned once). Even when this returns `true`, the optimizer's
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
    if get(geom, "is_2d", false)
        @warn "solver=qp is not yet supported in 2D; falling back to full FE." maxlog = 1
        return false
    end
    if get(exp_config, "load_case", "normal") != "normal"
        @warn "solver=qp supports the 'normal' (uniaxial) load case only; falling back to full FE for shear." maxlog = 1
        return false
    end
    return true
end

_qp_recoverable(err) =
    err isa FerriteMaterials.LocalAssemblyFailure || err isa DomainError ||
    err isa LinearAlgebra.SingularException || err isa AssertionError

# Store the trial result of material_response per its documented forms (see the
# FerriteMaterials interface): the passed state itself -> nothing to do; a
# replacement AbstractMaterialState -> use it; a snapshot -> set_trial!.
function _qp_store_trial(working, new)
    new === working && return working
    if new isa FerriteMaterials.AbstractMaterialState
        return new
    end
    FerriteMaterials.set_trial!(working, new)
    return working
end

# Evaluate the material at a diagonal strain/deformation state. `d` holds diagonal
# strains (small strain) or diagonal stretches (finite strain).
# Returns (ok, tangent, working, σ_cauchy, σ_nominal).
function _qp_eval_diag(mat, committed, working, dt, smallstrain::Bool, d::Vector{Float64}, cache)
    cp = FerriteMaterials.copy_state!(working, committed)
    cp isa FerriteMaterials.AbstractMaterialState && (working = cp)
    if smallstrain
        ε = SymmetricTensor{2,3}((i, j) -> i == j ? d[i] : 0.0)
        try
            σ, C, new = FerriteMaterials.material_response(mat, ε, working, dt, cache)
            working = _qp_store_trial(working, new)
            return true, C, working, σ, σ
        catch err
            _qp_recoverable(err) && return false, zero(SymmetricTensor{4,3}), working, zero(SymmetricTensor{2,3}), zero(SymmetricTensor{2,3})
            rethrow(err)
        end
    else
        F = Tensor{2,3}((i, j) -> i == j ? d[i] : 0.0)
        try
            P, A, new = FerriteMaterials.material_response(mat, F, working, dt, cache)
            working = _qp_store_trial(working, new)
            σc = (P ⋅ transpose(F)) / det(F)
            return true, A, working, σc, P
        catch err
            _qp_recoverable(err) && return false, zero(Tensor{4,3}), working, zero(Tensor{2,3}), zero(Tensor{2,3})
            rethrow(err)
        end
    end
end

# Solve one committed->trial uniaxial step. Returns (ok, H, σ_cauchy, σ_nominal,
# working), where H is the diagonal displacement gradient of the imposed homogeneous
# field. Isotropic response keeps the state diagonal, so only diagonal components are
# unknowns: the free-lateral axes (nominal stress = 0) and, under force/stress
# control, the axial component (nominal stress = target). `d_guess` warm-starts the
# Newton from the previous accepted step's solution (matching the FE global Newton,
# which continues from the previous converged field); without it the iteration
# restarts from the undeformed state every step and dies at large strain on
# softening materials.
function _qp_solve_step(mat, committed, working, dt, smallstrain::Bool, force_control::Bool,
    a::Int, laterals::Vector{Int}, lateral_free, driven_strain::Float64, Paa_target::Float64,
    newton_max_iters::Int, newton_tol::Float64, cache; d_guess::Union{Nothing,Vector{Float64}}=nothing)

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

    residual(P) = Float64[P[ax, ax] - (ax == a && force_control ? Paa_target : 0.0) for ax in unknown]
    grad_of(dvec) = Tensor{2,3}((i, j) -> i == j ? (smallstrain ? dvec[i] : dvec[i] - 1.0) : 0.0)

    ok, tang, working, σc, Pn = _qp_eval_diag(mat, committed, working, dt, smallstrain, d, cache)
    ok || return false, zero(Tensor{2,3}), σc, Pn, working

    for _ in 1:newton_max_iters
        R = residual(Pn)
        if isempty(unknown) || norm(R) < newton_tol
            return true, grad_of(d), σc, Pn, working
        end

        n = length(unknown)
        J = Float64[tang[ak, ak, al, al] for ak in unknown, al in unknown]
        δ = try
            -(reshape(J, n, n) \ R)
        catch
            return false, zero(Tensor{2,3}), σc, Pn, working
        end

        # Damped update with backtracking line search: keep finite-strain stretches
        # positive, and only accept an update that reduces the residual (or already
        # meets the tolerance) — plain full steps overshoot on softening branches.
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
                Rt = norm(residual(Pn_t))
                if Rt < Rnorm || Rt < newton_tol
                    d = d_trial
                    tang, σc, Pn = tang_t, σc_t, Pn_t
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

# Append the outputs for one converged step, matching the FE `extract_outputs!`
# measures: Cauchy stress components, small symmetric-gradient strain components,
# and nominal reaction force (or the applied load echoed back under force control).
function _qp_extract_outputs!(store::Dict{String,Vector{Float64}}, exp_config::Dict,
    H, σ_cauchy, σ_nominal, input_val::Float64, A0::Float64, L0::Float64,
    normal_idx::Int, control::String)
    strain = symmetric(H)
    force_control = lowercase(control) in ("force", "stress")
    input_axis = lowercase(string(get(exp_config, "load_component", "x")))
    for spec in get(exp_config, "_target_specs", Vector{Dict{String,Any}}())
        name = spec["name"]
        kind = lowercase(spec["kind"])
        direction = spec["direction"]
        if kind == "stress"
            push!(store[name], tensor_component_value(σ_cauchy, direction))
        elseif kind == "strain"
            push!(store[name], tensor_component_value(strain, direction))
        elseif kind == "force"
            out_axis = lowercase(string(direction[end]))
            out_idx = AXIS_TO_INDEX[out_axis]
            if force_control && out_axis == input_axis
                push!(store[name], lowercase(control) == "force" ? input_val : input_val * A0)
            else
                push!(store[name], σ_nominal[out_idx, normal_idx] * A0)
            end
        elseif kind == "disp"
            out_idx = AXIS_TO_INDEX[lowercase(string(direction[end]))]
            push!(store[name], H[out_idx, normal_idx] * L0)
        else
            error("Unsupported output kind `$kind`.")
        end
    end
end

"""
    run_qp_simulation(params, exp_config, global_model_config, material_builder; kwargs...)

Homogeneous single-material-point counterpart to [`run_simulation`](@ref) for the
uniaxial load case. Returns the same `(times, inputs, sim_outputs)` tuple (or
`(..., :penalty)` when a step fails under `penalty_mode`). `return_diagnostics` is
accepted for signature parity but produces no field diagnostics — a material point
has no mesh, so VTK export is skipped for QP experiments.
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
    geom = haskey(exp_config, "Geometry") ? exp_config["Geometry"] : get(global_model_config, "Geometry", Dict())
    runtime = get(exp_config, "Runtime", Dict{String,Any}())
    dims = Float64.(get(geom, "dimensions", [1.0, 1.0, 1.0]))

    face_normal_axis = lowercase(string(get(exp_config, "face_normal_axis", "x")))
    control = string(get(exp_config, "control", "Disp"))
    force_control = control in ("Force", "Stress")

    a = AXIS_TO_INDEX[face_normal_axis]
    laterals = [i for i in 1:3 if i != a]
    axis_names = ("x", "y", "z")
    lateral_free = ntuple(i -> get(runtime, "allow_lateral_contraction_$(axis_names[i])", true), 3)
    L0, A0 = compute_L0_A0(dims, a)

    # Build the 3D material once (QP is 3D-only; no plane wrappers here).
    mat_params = copy(params)
    mat_params["is_2d"] = 0.0
    mat_params["is_plane_stress"] = 1.0
    mat = material_builder(mat_params)
    smallstrain = FerriteMaterials.kinematics(mat) isa FerriteMaterials.SmallStrain
    cache = FerriteMaterials.allocate_material_cache(mat)

    committed = create_state(mat)
    working = create_state(mat)

    newton_max_iters = Int(get(runtime, "newton_max_iters", get(global_model_config, "newton_max_iters", 25)))
    newton_tol = Float64(get(runtime, "newton_tol", get(global_model_config, "newton_tol", 1e-6)))
    schedule = build_simulation_schedule(exp_config)

    times = Float64[0.0]
    inputs = Float64[input_value_at(exp_config, 0.0)]
    sim_outputs = Dict{String,Vector{Float64}}(spec["name"] => Float64[0.0] for spec in get(exp_config, "_target_specs", Vector{Dict{String,Any}}()))

    penalty_return() = return_diagnostics ? (times, inputs, sim_outputs, Dict{String,Any}("qp" => true), :penalty) : (times, inputs, sim_outputs, :penalty)

    controller = build_timestep_controller(schedule)
    current_time = 0.0
    accepted_steps = 0
    next_dt = min(schedule["start_dt"], schedule["first_step"])
    d_prev = nothing   # previous accepted diagonal solution; warm-starts the local Newton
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

        target_end = current_time == 0.0 ? schedule["first_step"] : schedule["total_time"]
        dt = min(next_dt, target_end - current_time, schedule["max_dt"])
        dt = max(dt, 1e-15)
        success = false
        input_val = 0.0
        step_H = zero(Tensor{2,3})
        local step_sigma, step_nominal

        while !success
            end_time = current_time + dt
            input_val = input_value_at(exp_config, end_time)
            driven_strain = control == "Disp" ? input_val / L0 : input_val   # Strain: engineering strain
            Paa_target = control == "Force" ? input_val / A0 : (control == "Stress" ? input_val : 0.0)

            ok, H, σc, Pn, working = _qp_solve_step(mat, committed, working, dt, smallstrain,
                force_control, a, laterals, lateral_free, driven_strain, Paa_target,
                newton_max_iters, newton_tol, cache; d_guess=d_prev)

            if ok
                success = true
                step_H = H
                step_sigma = σc
                step_nominal = Pn
                d_prev = Float64[H[i, i] + (smallstrain ? 0.0 : 1.0) for i in 1:3]
                us = FerriteMaterials.update_state!(working)
                committed = us isa FerriteMaterials.AbstractMaterialState ? us : working
                working = create_state(mat)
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
        _qp_extract_outputs!(sim_outputs, exp_config, step_H, step_sigma, step_nominal, input_val, A0, L0, a, control)
    end

    return_diagnostics ? (times, inputs, sim_outputs, Dict{String,Any}("qp" => true)) : (times, inputs, sim_outputs)
end

# Compare two output series at a few sampled times; QP and FE take different
# adaptive steps, so sample by interpolation rather than by index.
function _qp_series_match(tq, oq::Dict, tf, of::Dict; rtol::Float64=1e-3)
    (isempty(tq) || isempty(tf)) && return false
    tmax = min(tq[end], tf[end])
    tmax <= 0 && return false
    for k in keys(oq)
        haskey(of, k) || return false
        for frac in (0.25, 0.5, 0.75, 1.0)
            t = frac * tmax
            vq = only(interpolate_series(tq, oq[k], [t]))
            vf = only(interpolate_series(tf, of[k], [t]))
            (isfinite(vq) && isfinite(vf)) || return false
            scale = max(abs(vf), abs(vq), 1e-6)
            abs(vq - vf) / scale > rtol && return false
        end
    end
    return true
end

"""
    calibrate_qp_solver!(experiments, config, material_builder, setup_builder, state)

For every experiment requesting the **checked** QP mode (`solver = qp_checked`), run
one QP and one FE simulation at the start parameters and compare. Keep QP only where
the two agree within tolerance; otherwise disable QP for that experiment (set
`solver = fe`) so the run stays correct. This one-time startup cost buys a
per-experiment correctness guarantee for the rest of the optimization; the loop is
closed at the optimum by [`final_check_qp_solver`](@ref). Experiments requesting
plain `solver = qp` are trusted as-is and skip this validation.
"""
function calibrate_qp_solver!(experiments::Vector{Dict}, config::Dict, material_builder::Function,
    setup_builder::Function, state; rtol::Float64=1e-3)
    checked(e) = _solver_is_qp_checked(get(e, "Runtime", Dict{String,Any}()))
    any(e -> checked(e) && use_qp_solver(e, setup_builder), experiments) || return
    params = start_parameter_dict(config)
    model_config = get(config, "Model", Dict())
    for exp in experiments
        checked(exp) || continue
        use_qp_solver(exp, setup_builder) || continue
        name = exp["_name"]
        exp_fe = deepcopy(exp)
        exp_fe["Runtime"]["solver"] = "fe"
        reason = ""
        matched = try
            qp_res = run_qp_simulation(params, exp, model_config, material_builder; penalty_mode=true)
            fe_res = run_simulation(params, exp_fe, model_config, material_builder, setup_builder; penalty_mode=true)
            qp_complete = !(length(qp_res) >= 4 && qp_res[end] === :penalty)
            tq, oq = qp_res[1], qp_res[3]
            tf, of = fe_res[1], fe_res[3]
            if !qp_complete
                reason = "QP did not complete the time march at start parameters (local solve less robust than FE for this material)"
                false
            elseif !_qp_series_match(tq, oq, tf, of; rtol=rtol)
                reason = "single-point output differs from FE beyond rtol=$rtol at start parameters"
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
            msg = "QP solver validated against FE for experiment `$name` at start parameters (rtol=$rtol); using fast single-point path."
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

For every experiment that ran on the checked QP mode (`solver = qp_checked`), re-run
QP and FE once at the final best-fit parameters and report whether the single-point
result still matches the full FE solution there. [`calibrate_qp_solver!`](@ref)
validates at the start parameters; this closes the loop at the optimum, where it
matters. A mismatch does not alter the results — it is loudly reported so the fit
can be re-run with `solver = fe` if needed.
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
