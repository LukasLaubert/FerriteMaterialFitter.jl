# SimulationRunner.jl - run FE simulations with Ferrite.jl from config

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
            # Relative regularization: 10 orders of magnitude smaller than max diagonal, with a floor
            reg = 1e-10 * max(1.0, maximum(abs, diag(K))) + 1e-10
            K_reg = K + reg * I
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
    itp = get(exp_conf, "_input_itp", nothing)
    if !isnothing(itp)
        return Float64(itp(t))
    end
    spec = exp_conf["_input_spec"]
    itp_tmp = build_linear_itp(Float64.(exp_conf["raw_time_points"]), Float64.(spec["values"]))
    return isnothing(itp_tmp) ? NaN : Float64(itp_tmp(t))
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

    enforced_times = Float64[Float64(t) for t in get(exp_conf, "enforced_times", Float64[]) if 1e-12 < Float64(t) <= total_time + 1e-12]
    raw_checkpoints = Float64[]
    first_step > 1e-12 && first_step <= total_time + 1e-12 && push!(raw_checkpoints, first_step)
    append!(raw_checkpoints, enforced_times)
    push!(raw_checkpoints, total_time)
    sort!(raw_checkpoints)
    checkpoints = Float64[]
    for t in raw_checkpoints
        t_clamped = min(t, total_time)
        if isempty(checkpoints) || t_clamped - checkpoints[end] > 1e-12
            push!(checkpoints, t_clamped)
        end
    end
    if isempty(checkpoints) || abs(checkpoints[end] - total_time) > 1e-12
        push!(checkpoints, total_time)
    else
        checkpoints[end] = total_time
    end

    # Step budget: fail fast with penalty instead of grinding millions of tiny steps
    step_budget = max(1, Int(get(runtime, "max_sim_steps", max(1000, 25 * num_simsteps, 5 * length(enforced_times)))))
    return Dict(
        "first_step" => first_step,
        "total_time" => total_time,
        "start_dt" => start_dt,
        "max_dt" => max_dt,
        "min_dt" => min_dt,
        "growth" => growth,
        "max_halvings" => max_halvings,
        "step_budget" => step_budget,
        "enforced_times" => enforced_times,
        "checkpoints" => checkpoints,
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
"""Poisson ratio for 2D out-of-plane postprocessing. Prefers a stored `nu`/`ν`
field; recovers it exactly from the stiffness of linear elastic materials;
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

function _eval_3d_stress_plane_strain(model, cv, qp, u_local, strain_2d, state)
    if model isa FerriteSolidMechanics.VEVP_Zhao2021_AT
        F3D = FerriteSolidMechanics.embed_F_2D_to_3D(Tensors.value(deformation_gradient(cv, qp, u_local)), 1.0)
        _, Sk, _, _ = FerriteSolidMechanics.set_vevp_zhao_stress_S_C(F3D, inv(F3D), 0.0, model, state.current, 1)
        return (F3D ⋅ Sk ⋅ F3D') / det(F3D)
    elseif model isa FerriteSolidMechanics.AbstractHyperelastic
        F3D = FerriteSolidMechanics.embed_F_2D_to_3D(deformation_gradient(cv, qp, u_local), 1.0)
        P3D = FerriteSolidMechanics.compute_PK1_3D(model, F3D, 0.0, state)
        return (P3D ⋅ F3D') / det(F3D)
    elseif FerriteSolidMechanics.kinematics(model) isa FerriteSolidMechanics.FiniteStrain
        F3D = FerriteSolidMechanics.embed_F_2D_to_3D(deformation_gradient(cv, qp, u_local), 1.0)
        return FerriteSolidMechanics.material_stress(model, F3D, state, 0.0)
    else
        ε3D = FerriteSolidMechanics.embed_eps_2D_to_3D(strain_2d, 0.0)
        return FerriteSolidMechanics.material_stress(model, ε3D, state, 0.0)
    end
end

function _qp_stress_and_out(mat, cv, qp, u_local, state, strain, is_2d::Bool, is_plane_strain::Bool, nu_val::Float64)
    if !is_2d
        sigma = FerriteSolidMechanics.compute_qp_stress(mat, cv, qp, u_local, state; dt=0.0)
        return sigma, 0.0, 0.0
    end

    if mat isa FerriteSolidMechanics.PlaneStrain
        σ3D = _eval_3d_stress_plane_strain(mat.model, cv, qp, u_local, strain, state)
        sigma_2d = σ3D isa SymmetricTensor ? FerriteSolidMechanics.extract_sigma_2D(σ3D) : FerriteSolidMechanics.extract_P_2D(σ3D)
        return sigma_2d, Float64(σ3D[3, 3]), 0.0
    elseif mat isa FerriteSolidMechanics.PlaneStress
        if FerriteSolidMechanics.kinematics(mat.model) isa FerriteSolidMechanics.SmallStrain
            inner_state = state isa FerriteSolidMechanics.PlaneStressStateWrapper ? state.inner : state
            eps_init = state isa FerriteSolidMechanics.PlaneStressStateWrapper ? state.out33_current : 0.0
            σ3D, _, _, e_out = FerriteSolidMechanics._resolve_eps_3D(
                mat.closure, mat.model, strain, inner_state, 0.0,
                FerriteSolidMechanics.allocate_material_cache(mat.model), eps_init,
            )
            return FerriteSolidMechanics.extract_sigma_2D(σ3D), 0.0, Float64(e_out)
        else
            sigma_2d = FerriteSolidMechanics.compute_qp_stress(mat, cv, qp, u_local, state; dt=0.0)
            e_out = if state isa FerriteSolidMechanics.PlaneStressStateWrapper
                Float64(state.out33_current - 1.0)
            else
                Float64(_get_out_strain(strain, mat, state, false, nu_val))
            end
            return sigma_2d, 0.0, e_out
        end
    else
        sigma_2d = FerriteSolidMechanics.compute_qp_stress(mat, cv, qp, u_local, state; dt=0.0)
        s_out = Float64(_get_out_stress(sigma_2d, mat, state, is_plane_strain, nu_val))
        e_out = Float64(_get_out_strain(strain, mat, state, is_plane_strain, nu_val))
        return sigma_2d, s_out, e_out
    end
end

function compute_volume_averages(grid, dh, cv, mat, states_old, u::AbstractVector, setup_meta::Dict; need_nominal::Bool=false)
    stress_sum = nothing
    strain_sum = nothing
    pk1_sum = nothing
    out_stress_sum = 0.0
    out_strain_sum = 0.0
    stress_weight_sum = 0.0
    strain_weight_sum = 0.0

    is_2d = get(setup_meta, "is_2d", false)
    is_plane_strain = is_2d && !get(setup_meta, "is_plane_stress", true)
    is_finite_strain = FerriteSolidMechanics._declared_kinematics(mat) isa FerriteSolidMechanics.FiniteStrain

    # NaN marks unavailable Poisson info; `require_poisson` errors loudly at point of use
    nu_val = is_2d ? something(material_poisson_or_nothing(mat, is_plane_strain), NaN) : NaN

    for cell_id in 1:getncells(grid)
        coords = getcoordinates(grid, cell_id)
        reinit!(cv, coords)
        c_dofs = celldofs(dh, cell_id)
        u_local = u[c_dofs]
        cell_states = states_old[cell_id]
        for qp in 1:getnquadpoints(cv)
            dV0 = getdetJdV(cv, qp)
            qp_state = cell_states[qp]
            strain = function_symmetric_gradient(cv, qp, u_local)
            sigma, s_out, e_out = _qp_stress_and_out(mat, cv, qp, u_local, qp_state, strain, is_2d, is_plane_strain, nu_val)

            local dV, F_qp
            if is_finite_strain
                F_qp = deformation_gradient(cv, qp, u_local)
                F33_fac = (is_2d && qp_state isa FerriteSolidMechanics.PlaneStressStateWrapper) ? qp_state.out33_current : 1.0
                dV = dV0 * det(F_qp) * F33_fac
            else
                dV = dV0
            end

            if is_2d
                out_stress_sum += s_out * dV
                out_strain_sum += e_out * dV0
            end

            if stress_sum === nothing
                stress_sum = zero(sigma)
                strain_sum = zero(strain)
                need_nominal && (pk1_sum = zero(sigma))
            end
            stress_sum += sigma * dV
            strain_sum += strain * dV0
            if need_nominal
                pk1_qp = is_finite_strain ? (det(F_qp) * sigma ⋅ inv(F_qp)') : sigma
                pk1_sum += pk1_qp * dV0
            end
            stress_weight_sum += dV
            strain_weight_sum += dV0
        end
    end

    (strain_weight_sum == 0 || stress_weight_sum == 0) && error("Failed to compute volume average because quadrature weight sum is zero.")
    pk1_avg = need_nominal ? (pk1_sum / strain_weight_sum) : nothing
    return stress_sum / stress_weight_sum, strain_sum / strain_weight_sum, out_stress_sum / stress_weight_sum, out_strain_sum / strain_weight_sum, pk1_avg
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

function extract_outputs!(store::Dict{String,Vector{Float64}}, exp_config::Dict, setup_meta, u, r_measure, applied_force::Float64, stress_avg, strain_avg, out_stress_avg, out_strain_avg, pk1_avg=nothing)
    control = lowercase(string(get(exp_config, "control", "Disp")))
    local_normal = get(setup_meta, "face_normal_axis", "x")
    local_comp = get(setup_meta, "load_component", local_normal)
    all_max_face_dofs = get(setup_meta, "all_max_face_dofs", nothing)
    all_min_face_dofs = get(setup_meta, "all_min_face_dofs", nothing)

    for spec in get(exp_config, "_target_specs", Vector{Dict{String,Any}}())
        direction = spec["direction"]
        kind = lowercase(spec["kind"])
        name = spec["name"]

        if kind == "force" || kind == "disp"
            dir_lc = lowercase(direction)
            if length(dir_lc) == 2
                face_loc = map_global_to_local_axis(dir_lc[1], setup_meta)
                comp_loc = map_global_to_local_axis(dir_lc[2], setup_meta)
            else
                out_axis = string(dir_lc[end])
                comp_loc = map_global_to_local_axis(out_axis[1], setup_meta)
                face_loc = comp_loc == local_comp ? local_normal : comp_loc
            end

            if face_loc == "dropped" || comp_loc == "dropped"
                push!(store[name], 0.0)
            else
                max_dofs = !isnothing(all_max_face_dofs) ? get(all_max_face_dofs, (face_loc, comp_loc), Int[]) : setup_meta["face_dofs"][comp_loc]
                if kind == "force"
                    if control in ("force", "stress", "nominalstress") && face_loc == local_normal && comp_loc == local_comp
                        push!(store[name], applied_force)
                    else
                        push!(store[name], -sum(r_measure[max_dofs]))
                    end
                else
                    u_max = sum(u[max_dofs]) / max(length(max_dofs), 1)
                    if !isnothing(all_min_face_dofs)
                        min_dofs = get(all_min_face_dofs, (face_loc, comp_loc), Int[])
                        u_min = isempty(min_dofs) ? 0.0 : sum(u[min_dofs]) / length(min_dofs)
                        push!(store[name], u_max - u_min)
                    else
                        push!(store[name], u_max)
                    end
                end
            end
        elseif kind == "stress" || kind == "strain" || kind == "nominalstress"
            loc_dir = map_global_to_local_tensor_dir(direction, setup_meta)
            if loc_dir == "dropped"
                if kind == "strain"
                    push!(store[name], out_strain_avg)
                else
                    push!(store[name], out_stress_avg)
                end
            elseif contains(loc_dir, "dropped")
                push!(store[name], 0.0)
            else
                tensor_src = kind == "strain" ? strain_avg : (kind == "nominalstress" ? pk1_avg : stress_avg)
                val = tensor_component_value(tensor_src, loc_dir)
                if kind == "strain" && length(loc_dir) == 2 && loc_dir[1] != loc_dir[2]
                    val *= 2.0  # Engineering shear strain γ = 2 ε_ij
                end
                push!(store[name], val)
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
    err isa LinearAlgebra.SingularException || err isa LinearAlgebra.LAPACKException ||
    err isa AssertionError

function _fe_assembly_recoverable(err)
    if err isa TaskFailedException
        return isdefined(err, :task) && isdefined(err.task, :result) && _fe_assembly_recoverable(err.task.result)
    elseif err isa CompositeException
        return !isempty(err.exceptions) && all(_fe_assembly_recoverable, err.exceptions)
    end
    return _fe_recoverable_leaf(err)
end

function _assemble_cauchy_follower_load!(
    r_ext::Vector{Float64},
    K_tangent,
    grid,
    dh,
    fv,
    states,
    max_face::String,
    normal_idx::Int,
    component_idx::Int,
    load_case::String,
    sigma_target::Float64,
    is_2d::Bool,
    thickness::Float64,
    trial_u::Vector{Float64},
)::Bool
    fill!(r_ext, 0.0)
    isnothing(fv) && error("Cauchy stress follower load requires `fv` (FacetValues) in `setup_meta`.")
    sdim = is_2d ? 2 : 3
    N_vec = Vec{sdim}(i -> i == normal_idx ? 1.0 : 0.0)
    e_comp = Vec{sdim}(i -> i == component_idx ? 1.0 : 0.0)
    K_assembler = start_assemble(K_tangent; fillzero=false)
    n_bf = getnbasefunctions(fv)
    fe_ext = zeros(Float64, n_bf)
    ke_ext = zeros(Float64, n_bf, n_bf)

    for facet in FacetIterator(dh, getfacetset(grid, max_face))
        reinit!(fv, facet)
        dofs = celldofs(facet)
        u_local = trial_u[dofs]
        cid = cellid(facet)

        h_eff = 1.0
        if is_2d
            F33_fac = 1.0
            if isassigned(states, cid)
                cstates = states[cid]
                if !isempty(cstates) && cstates[1] isa FerriteSolidMechanics.PlaneStressStateWrapper
                    s_f33 = 0.0
                    for s in cstates
                        s_f33 += s.out33_current
                    end
                    F33_fac = s_f33 / length(cstates)
                end
            end
            h_eff = thickness * F33_fac
            (isfinite(h_eff) && h_eff > 0.0) || return false
        end

        fill!(fe_ext, 0.0)
        fill!(ke_ext, 0.0)

        is_normal = (load_case == "normal")
        # Nanson's formula maps deformed traction via cofactor vector v = J F^-T N;
        # assemble! receives -ke_ext because the Newton residual is r_newton = r_ext - r_int
        for qp in 1:getnquadpoints(fv)
            dΓ0 = getdetJdV(fv, qp) * h_eff
            F = one(Tensor{2,sdim}) + function_gradient(fv, qp, u_local)
            J = det(F)
            (isfinite(J) && J > 0.0) || return false
            FinvT = transpose(inv(F))
            w = FinvT ⋅ N_vec
            v = J * w
            if !is_normal
                vnorm = norm(v)
                (isfinite(vnorm) && vnorm > 0.0) || return false
            else
                vnorm = 0.0
            end

            t_vec = is_normal ? (sigma_target * v) : ((sigma_target * vnorm) * e_comp)
            @inbounds for i in 1:n_bf
                fe_ext[i] += (shape_value(fv, qp, i) ⋅ t_vec) * dΓ0
            end
            @inbounds for j in 1:n_bf
                Gj = shape_gradient(fv, qp, j)
                dv_j = (FinvT ⊡ Gj) * v - J * (FinvT ⋅ (transpose(Gj) ⋅ w))
                dt_j = is_normal ? (sigma_target * dv_j) : ((sigma_target * ((v ⋅ dv_j) / vnorm)) * e_comp)
                for i in 1:n_bf
                    ke_ext[i, j] += (shape_value(fv, qp, i) ⋅ dt_j) * dΓ0
                end
            end
        end

        @inbounds for i in 1:n_bf
            r_ext[dofs[i]] += fe_ext[i]
        end
        ke_ext .*= -1.0
        assemble!(K_assembler, dofs, ke_ext)
    end
    return true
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
    last_r_measure::Vector{Float64},
    grid,
    dh,
    fv,
    max_face::String,
    normal_idx::Int,
    component_idx::Int,
    load_case::String,
    is_2d::Bool,
    thickness::Float64,
    is_finite_strain::Bool,
)
    trial_u = copy(u)
    ctl = lowercase(string(control))
    if ctl == "disp"
        Ferrite.update!(ch, input_val)
    elseif ctl == "strain"
        Ferrite.update!(ch, input_val * L0)
    end
    Ferrite.apply!(trial_u, ch)
    cauchy_follower = (ctl == "stress" && is_finite_strain)
    fill!(r_ext, 0.0)
    applied_force = 0.0
    if ctl == "force"
        r_ext[right_dofs] .= input_val .* right_weights
        applied_force = input_val
    elseif ctl == "nominalstress" || (ctl == "stress" && !is_finite_strain)
        applied_force = input_val * A0
        r_ext[right_dofs] .= applied_force .* right_weights
    end
    fill!(last_r_measure, 0.0)
    fail() = (FerriteSolidMechanics.revert_states!(fem); (false, trial_u, last_r_measure, applied_force))

    for iter in 1:(newton_max_iters + 1)
        res = try
            FerriteSolidMechanics.try_stiffness_matrix(fem, trial_u; dt=dt)
        catch err
            _fe_assembly_recoverable(err) || rethrow(err)
            (converged=false, K=nothing, r=nothing, error=err)
        end
        res.converged || return fail()

        if cauchy_follower
            ok_load = _assemble_cauchy_follower_load!(
                r_ext, res.K, grid, dh, fv, fem.states,
                max_face, normal_idx, component_idx, load_case,
                input_val, is_2d, thickness, trial_u,
            )
            ok_load || return fail()
            applied_force = sum(r_ext[right_dofs])
        end

        # Keep the residual copy from before `apply_zero!`: loaded-face entries carry the reaction force
        @. r_newton = r_ext - res.r
        last_r_measure .= r_newton
        apply_zero!(res.K, r_newton, ch)

        tol_eff = max(min(newton_tol, 1e-12), newton_tol * max(norm(r_ext), norm(res.r)))
        if norm(r_newton) <= tol_eff
            return true, trial_u, last_r_measure, applied_force
        end
        iter > newton_max_iters && break

        Δu = try
            solve_newton_increment(res.K, r_newton)
        catch err
            if err isa DomainError || err isa LinearAlgebra.SingularException ||
               err isa LinearAlgebra.LAPACKException || err isa ArgumentError
                return fail()
            else
                rethrow(err)
            end
        end
        all(isfinite, Δu) || return fail()
        trial_u .+= Δu
        all(isfinite, trial_u) || return fail()
        Ferrite.apply!(trial_u, ch)
    end
    return fail()
end

function _fe_setup_cache_key(exp_config::Dict, global_model_config::Dict)
    geom = haskey(exp_config, "Geometry") ? exp_config["Geometry"] : get(global_model_config, "Geometry", Dict())
    rt = get(exp_config, "Runtime", Dict())
    return (
        Tuple(Float64.(get(geom, "dimensions", [1.0, 1.0, 1.0]))),
        Tuple(Int.(get(geom, "nels", [1, 1, 1]))),
        Int(get(geom, "interpolation_order", 1)),
        String(get(geom, "element_type", "hypercube")),
        Bool(get(geom, "is_2d", false)),
        Int(get(geom, "dropped_axis", -1)),
        Tuple(Int.(get(geom, "kept_axes", [1, 2, 3]))),
        String(get(exp_config, "face_normal_axis", "x")),
        String(get(exp_config, "load_component", "x")),
        String(get(exp_config, "load_case", "normal")),
        lowercase(string(get(exp_config, "control", "Disp"))),
        String(get(rt, "boundary_handling", "minimal_anchor")),
        Bool(get(rt, "allow_lateral_contraction_x", true)),
        Bool(get(rt, "allow_lateral_contraction_y", true)),
        Bool(get(rt, "allow_lateral_contraction_z", true)),
    )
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
    # Single QP solver needs `solver = qp`, the built-in box setup and a supported load case, else FE
    if use_qp_solver(exp_config, setup_builder)
        return run_qp_simulation(params, exp_config, global_model_config, material_builder;
            return_diagnostics=return_diagnostics, penalty_mode=penalty_mode, eval_id=eval_id)
    end
    if !haskey(exp_config, "_input_itp") && haskey(exp_config, "raw_time_points") && haskey(exp_config, "_input_spec")
        exp_config["_input_itp"] = build_linear_itp(Float64.(exp_config["raw_time_points"]), Float64.(exp_config["_input_spec"]["values"]))
    end

    local grid, dh, cv, ch, setup_meta
    if setup_builder === default_build_fe_setup
        cache_key = _fe_setup_cache_key(exp_config, global_model_config)
        cached = get(exp_config, "_cached_fe_setup", nothing)
        if !isnothing(cached) && cached[1] == cache_key
            grid, dh, cv, ch, cached_meta = cached[2]
            setup_meta = copy(cached_meta)
        else
            setup_res = setup_builder(name, exp_config, global_model_config)
            grid, dh, cv, ch, cached_meta = setup_res[1:5]
            exp_config["_cached_fe_setup"] = (cache_key, (grid, dh, cv, ch, cached_meta))
            setup_meta = copy(cached_meta)
        end
    else
        setup_res = setup_builder(name, exp_config, global_model_config)
        grid, dh, cv, ch = setup_res[1:4]
        setup_meta = if length(setup_res) >= 5 && setup_res[5] isa Dict
            copy(setup_res[5])
        else
            Dict{String,Any}("face_dofs" => Dict("x" => setup_res[5], "y" => Int[], "z" => Int[]), "dims" => get(get(exp_config, "Geometry", Dict()), "dimensions", [1.0, 1.0, 1.0]))
        end
    end

    # Inject variables into setup_meta for postprocessing
    geom = haskey(exp_config, "Geometry") ? exp_config["Geometry"] : get(global_model_config, "Geometry", Dict())
    runtime = get(exp_config, "Runtime", Dict{String,Any}())
    is_2d = get(geom, "is_2d", false)
    setup_meta["is_2d"] = is_2d
    setup_meta["allow_lateral_contraction_x"] = get(runtime, "allow_lateral_contraction_x", true)
    setup_meta["allow_lateral_contraction_y"] = get(runtime, "allow_lateral_contraction_y", true)
    setup_meta["allow_lateral_contraction_z"] = get(runtime, "allow_lateral_contraction_z", true)

    # Plane stress vs strain via the shared helper (explicit flags win, else the contraction flag decides)
    is_plane_stress = resolve_is_plane_stress(geom, runtime)
    setup_meta["is_plane_stress"] = is_plane_stress

    # Build material params: start from optimizer params, then inject 2D and plane stress flags
    mat_params = copy(params)
    mat_params["is_2d"] = Float64(is_2d ? 1.0 : 0.0)
    mat_params["is_plane_stress"] = Float64(is_plane_stress ? 1.0 : 0.0)

    mat = material_builder(mat_params)
    is_finite_strain = FerriteSolidMechanics._declared_kinematics(mat) isa FerriteSolidMechanics.FiniteStrain
    n_qp = getnquadpoints(cv)

    # Physical thickness scales 2D element stiffness/residual directly inside the assembler
    dropped = get(setup_meta, "dropped_axis", -1)
    thickness = (is_2d && dropped in 1:3) ? Float64(setup_meta["dims"][dropped]) : 1.0

    # Match CellValues quadrature (order + 1) so quadrature point states align with postprocessing
    quad_order = Int(get(geom, "interpolation_order", 1)) + 1
    fem = FerriteSolidMechanics.create_assembler(mat, dh, ch; quadrature_order=quad_order, thickness=thickness)
    fem_nqp = fem._sdh_nqp[fem._sdh_cell_to_sdh[1]]
    fem_nqp == n_qp || error("Assembler quadrature ($(fem_nqp) points) does not match the setup CellValues ($(n_qp) points); check interpolation_order/quadrature consistency.")
    # Linear materials carry no assembler state; postprocessing still needs one per QP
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
    local_normal_idx = get(setup_meta, "normal_idx", 1)
    local_component_idx = get(setup_meta, "component_idx", 1)
    dims = get(setup_meta, "dims", [1.0, 1.0, 1.0])
    L0, A0 = compute_L0_A0(dims, normal_idx)

    local_load_component = get(setup_meta, "load_component", lowercase(get(exp_config, "load_component", "x")))
    max_face = get(setup_meta, "loaded_face", "right")
    load_case = String(get(exp_config, "load_case", get(setup_meta, "load_case", "normal")))
    fv = get(setup_meta, "fv", nothing)
    right_dofs = get(setup_meta["face_dofs"], local_load_component, Int[])
    # Traction weights from the setup; equal split as fallback for custom builders
    right_weights = get(get(setup_meta, "face_dof_weights", Dict{String,Vector{Float64}}()), local_load_component,
        fill(1.0 / max(length(right_dofs), 1), length(right_dofs)))

    target_specs = get(exp_config, "_target_specs", Vector{Dict{String,Any}}())
    need_nominal = any(spec -> lowercase(spec["kind"]) == "nominalstress", target_specs)

    times = Float64[0.0]
    inputs = Float64[input_value_at(exp_config, 0.0)]
    sim_outputs_dict = Dict{String,Vector{Float64}}(
        spec["name"] => (lowercase(spec["kind"]) == "poisson" ? Float64[NaN] : Float64[0.0])
        for spec in target_specs
    )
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

    checkpoints = schedule["checkpoints"]
    cp_idx = 1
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
        while cp_idx < length(checkpoints) && checkpoints[cp_idx] <= current_time + 1e-12
            cp_idx += 1
        end
        target_end = checkpoints[cp_idx]
        dt_planned = min(next_dt, schedule["max_dt"])
        dt_to_target = target_end - current_time
        was_clipped = dt_to_target < dt_planned - 1e-12
        dt = max(min(dt_planned, dt_to_target), 1e-15)  # prevent zero dt
        success = false
        had_rejection = false
        committed_u = copy(u)
        committed_r = copy(last_force_vector)
        committed_applied_force = 0.0

        input_val = 0.0
        while !success
            end_time = current_time + dt
            input_val = input_value_at(exp_config, end_time)
            substep = run_single_substep!(
                u, fem, dt, input_val, control, ch, right_dofs, right_weights,
                L0, A0, newton_max_iters, newton_tol, r_ext, r_newton, r_measure,
                grid, dh, fv, max_face, local_normal_idx, local_component_idx,
                load_case, is_2d, thickness, is_finite_strain,
            )
            success = substep[1]
            if success
                committed_u = substep[2]
                committed_r = substep[3]
                committed_applied_force = substep[4]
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

        stress_avg, strain_avg, out_stress_avg, out_strain_avg, pk1_avg = compute_volume_averages(grid, dh, cv, mat, states_old, u, setup_meta; need_nominal=need_nominal)
        extract_outputs!(sim_outputs_dict, exp_config, setup_meta, u, last_force_vector, committed_applied_force, stress_avg, strain_avg, out_stress_avg, out_strain_avg, pk1_avg)

        return_diagnostics && push!(history, Dict("time" => current_time, "u" => copy(u), "force_vector" => copy(last_force_vector), "states_old" => deepcopy(states_old), "dt" => dt))
    end

    sim_output_final = sim_outputs_dict
    if !return_diagnostics
        return times, inputs, sim_output_final
    end

    diagnostics = build_diagnostics()
    return times, inputs, sim_output_final, diagnostics
end
