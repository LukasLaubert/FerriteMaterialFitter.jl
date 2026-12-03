function get_output_options(config::Dict)
    output_cfg = get(config, "Output", Dict{String,Any}())
    return Dict{String,Any}(
        "save_plots" => get(output_cfg, "save_plots", true),
        "save_csv" => get(output_cfg, "save_csv", true),
        "save_vtk" => get(output_cfg, "save_vtk", true),
        "save_input_plots" => get(output_cfg, "save_input_plots", true),
        "include_targets_in_csv" => get(output_cfg, "include_targets_in_csv", true),
        "include_inputs_in_csv" => get(output_cfg, "include_inputs_in_csv", true),
        "include_mismatch_in_csv" => get(output_cfg, "include_mismatch_in_csv", true),
        "vtk_mode" => get(output_cfg, "vtk_mode", "final"),
        "preview_plot_every" => get(output_cfg, "preview_plot_every", 0),
    )
end

# Write cell-averaged scalar fields for stress components, strain components, and invariants
function write_cell_component_fields!(vtk, stress_field, strain_field, n_qp, n_cells, setup_meta::Dict)
    is_2d = get(setup_meta, "is_2d", false)
    kept_axes = get(setup_meta, "kept_axes", [1, 2, 3])
    axes_str = ["x", "y", "z"]
    (n_cells == 0 || n_qp == 0) && return   # nothing to write

    sdim = size(stress_field[1, 1], 1)

    # 1. Coordinate components
    components = [("xx", 1, 1), ("yy", 2, 2), ("zz", 3, 3), ("yz", 2, 3), ("xz", 1, 3), ("xy", 1, 2)]
    for (suffix, i, j) in components
        (i > sdim || j > sdim) && continue   # skip out-of-plane components in 2D
        s_avg = zeros(Float64, n_cells)
        e_avg = zeros(Float64, n_cells)
        for cell_id in 1:n_cells
            sv = 0.0
            ev = 0.0
            for qp in 1:n_qp
                sv += stress_field[qp, cell_id][i, j]
                ev += strain_field[qp, cell_id][i, j]
            end
            s_avg[cell_id] = sv / n_qp
            e_avg[cell_id] = ev / n_qp
        end
        if is_2d
            dropped_axis = get(setup_meta, "dropped_axis", 3)
            # Local index 3 is our promoted out-of-plane axis
            global_i = i == 3 ? dropped_axis : kept_axes[i]
            global_j = j == 3 ? dropped_axis : kept_axes[j]

            # Sort indices to ensure standard VTK naming (e.g., "XZ" instead of "ZX")
            g1, g2 = minmax(global_i, global_j)
            global_suffix = axes_str[g1] * axes_str[g2]
        else
            global_suffix = suffix
        end
        Ferrite.write_cell_data(vtk, s_avg, "stress_$global_suffix")
        Ferrite.write_cell_data(vtk, e_avg, "strain_$global_suffix")
    end

    # 2. Stress Invariants: Von Mises and Volumetric (Mean) Stress
    von_mises = zeros(Float64, n_cells)
    volumetric_stress = zeros(Float64, n_cells)

    for cell_id in 1:n_cells
        von_mises_sum = 0.0
        volumetric_sum = 0.0
        for qp in 1:n_qp
            stress_tensor = stress_field[qp, cell_id]

            # Volumetric stress = trace(sigma) / 3
            volumetric_sum += Ferrite.Tensors.tr(stress_tensor) / 3.0

            # Von Mises = sqrt(3/2 * s:s) via the unified 3D formula (tensors are promoted early)
            deviatoric_stress = Ferrite.Tensors.dev(stress_tensor)
            von_mises_sum += sqrt(1.5 * (deviatoric_stress ⊡ deviatoric_stress))
        end
        von_mises[cell_id] = von_mises_sum / n_qp
        volumetric_stress[cell_id] = volumetric_sum / n_qp
    end
    Ferrite.write_cell_data(vtk, von_mises, "stress_von_mises")
    Ferrite.write_cell_data(vtk, volumetric_stress, "stress_volumetric")
end

function _write_vtk_fields!(vtk, dh, u, force_vector, stress_field, strain_field, n_qp, n_cells, setup_meta)
    # Standard solution vector
    Ferrite.write_solution(vtk, dh, u)

    # Signed nodal reaction force vector (positive tension convention, matching Force targets)
    signed_force = -force_vector
    nodal_force = Ferrite.evaluate_at_grid_nodes(dh, signed_force, :u)
    Ferrite.write_node_data(vtk, nodal_force, "nodal_force")

    # Displacement and force components mapped to physical axes (X, Y, Z)
    u_nodes = Ferrite.evaluate_at_grid_nodes(dh, u, :u)
    vdim = isempty(u_nodes) ? 0 : length(u_nodes[1])
    sdim = isempty(stress_field) ? 0 : size(stress_field[1, 1], 1)

    # Loop over available spatial components
    is_2d = get(setup_meta, "is_2d", false)
    kept_axes = get(setup_meta, "kept_axes", [1, 2, 3])
    axes_names = ["X", "Y", "Z"]

    limit = min(vdim, sdim)
    for dim in 1:limit
        global_dim = is_2d ? (dim <= length(kept_axes) ? kept_axes[dim] : dim) : dim
        dim_label = axes_names[global_dim]

        u_comp = [u_nodes[n][dim] for n in eachindex(u_nodes)]
        f_comp = [nodal_force[n][dim] for n in eachindex(nodal_force)]

        Ferrite.write_node_data(vtk, u_comp, "disp_$dim_label")
        Ferrite.write_node_data(vtk, f_comp, "force_$dim_label")
    end

    # Cell-averaged scalar components
    write_cell_component_fields!(vtk, stress_field, strain_field, n_qp, n_cells, setup_meta)
end

function _promote_stress_to_3d(sigma::AbstractTensor{2,2,T}, mat, state, is_plane_strain::Bool, s_out=nothing) where T
    z = zero(T) # Essential for matching the tuple type T
    sigma_zz = if !isnothing(s_out)
        T(s_out)
    elseif !is_plane_strain # Plane Stress -> sigma_zz = 0
        z
    elseif hasproperty(state, :sigma_out)
        T(state.sigma_out)
    elseif hasproperty(state, :sigma_zz)
        T(state.sigma_zz)
    else
        nu = something(material_poisson_or_nothing(mat, true), NaN)
        require_poisson(nu, mat)
        T(nu) * (sigma[1, 1] + sigma[2, 2])
    end

    if sigma isa SymmetricTensor{2,2}
        return SymmetricTensor{2,3,T}((sigma[1, 1], sigma[2, 1], z, sigma[2, 2], z, sigma_zz))
    end
    return Tensor{2,3,T}((
        sigma[1, 1], sigma[2, 1], z,
        sigma[1, 2], sigma[2, 2], z,
        z, z, sigma_zz,
    ))
end
_promote_stress_to_3d(sigma::AbstractTensor{2,3}, args...) = sigma

function _promote_strain_to_3d(eps::SymmetricTensor{2,2,T}, mat, state, is_plane_strain::Bool, e_out=nothing) where T
    z = zero(T) # Essential for matching the tuple type T
    eps_zz = if !isnothing(e_out)
        T(e_out)
    elseif is_plane_strain # Plane Strain -> eps_zz = 0
        z
    elseif hasproperty(state, :eps_out)
        T(state.eps_out)
    elseif hasproperty(state, :eps_zz)
        T(state.eps_zz)
    else
        nu = something(material_poisson_or_nothing(mat, false), NaN)
        require_poisson(nu, mat)
        -T(nu) / (1 - T(nu)) * (eps[1, 1] + eps[2, 2])
    end
    return SymmetricTensor{2,3,T}((eps[1, 1], eps[2, 1], z, eps[2, 2], z, eps_zz))
end
_promote_strain_to_3d(eps::SymmetricTensor{2,3}, args...) = eps

function compute_qp_tensor_fields(grid, dh, cv, mat, states_old, u::AbstractVector, dt::Real, setup_meta::Dict)
    n_qp = getnquadpoints(cv)
    n_cells = getncells(grid)
    stress_field = nothing
    strain_field = nothing

    is_2d = get(setup_meta, "is_2d", false)
    # is_plane_stress comes from the allow_lateral_contraction flags upstream
    is_plane_strain = is_2d && !get(setup_meta, "is_plane_stress", true)
    nu_val = is_2d ? something(material_poisson_or_nothing(mat, is_plane_strain), NaN) : NaN

    for cell_id in 1:n_cells
        coords = getcoordinates(grid, cell_id)
        reinit!(cv, coords)
        c_dofs = celldofs(dh, cell_id)
        u_local = u[c_dofs]
        cell_states = states_old[cell_id]

        for qp in 1:n_qp
            qp_state = cell_states[qp]
            strain_raw = function_symmetric_gradient(cv, qp, u_local)
            sigma_raw, s_out, e_out = _qp_stress_and_out(mat, cv, qp, u_local, qp_state, strain_raw, is_2d, is_plane_strain, nu_val)

            # Promote to 3D using exact nonlinear out-of-plane state values
            sigma = is_2d ? _promote_stress_to_3d(sigma_raw, mat, qp_state, is_plane_strain, s_out) : sigma_raw
            strain = is_2d ? _promote_strain_to_3d(strain_raw, mat, qp_state, is_plane_strain, e_out) : strain_raw

            if stress_field === nothing
                stress_field = Array{typeof(sigma)}(undef, n_qp, n_cells)
                strain_field = Array{typeof(strain)}(undef, n_qp, n_cells)
            end
            stress_field[qp, cell_id] = sigma
            strain_field[qp, cell_id] = strain
        end
    end
    return stress_field, strain_field
end

function write_vtk_snapshot(vtk_path::String, diagnostics::Dict)
    grid = diagnostics["grid"]
    dh = diagnostics["dh"]
    cv = diagnostics["cv"]
    mat = diagnostics["material"]
    u = diagnostics["u"]
    force_vector = diagnostics["force_vector"]
    states_old = diagnostics["states_old"]
    dt_last = diagnostics["dt_last"]
    meta = get(diagnostics, "setup_meta", Dict())

    stress_field, strain_field = compute_qp_tensor_fields(grid, dh, cv, mat, states_old, u, dt_last, meta)
    n_qp = getnquadpoints(cv)
    n_cells = getncells(grid)

    Ferrite.VTKGridFile(vtk_path, dh) do vtk
        _write_vtk_fields!(vtk, dh, u, force_vector, stress_field, strain_field, n_qp, n_cells, meta)
    end
end

function export_simulation_vtk(out_dir::String, exp_name::String, diagnostics::Dict; vtk_mode::String="final", partial::Bool=false)
    # Single point (QP) results carry no FE mesh; nothing to export
    if !haskey(diagnostics, "grid")
        @info "Skipping VTU export for `$exp_name`: the single-point (QP) solver has no FE mesh."
        return
    end
    mode = lowercase(vtk_mode)
    history = get(diagnostics, "history", Vector{Dict{String,Any}}())
    suffix = partial ? "_partial" : ""
    if mode == "final" || isempty(history)
        vtk_path = joinpath(out_dir, "BestFit_ParaView_$exp_name$suffix")
        write_vtk_snapshot(vtk_path, diagnostics)
        return
    end

    # Full-history PVD+VTU export: step files in a subdirectory
    vtu_subdir = joinpath(out_dir, "vtu_$exp_name$suffix")
    mkpath(vtu_subdir)

    try
        # Note: the .pvd file is placed in the main out_dir, while .vtu files go to the subdir
        pvd = Ferrite.WriteVTK.paraview_collection(joinpath(out_dir, "BestFit_ParaView_$exp_name$suffix"))
        for (idx, step_diag) in enumerate(history)
            u = step_diag["u"]
            force_vector = step_diag["force_vector"]
            states_old = step_diag["states_old"]
            dt_last = step_diag["dt"]
            grid = diagnostics["grid"]
            dh = diagnostics["dh"]
            cv = diagnostics["cv"]
            mat = diagnostics["material"]
            meta = get(diagnostics, "setup_meta", Dict())
            stress_field, strain_field = compute_qp_tensor_fields(grid, dh, cv, mat, states_old, u, dt_last, meta)
            n_qp = getnquadpoints(cv)
            n_cells = getncells(grid)
            step_path = joinpath(vtu_subdir, "step_$(lpad(idx - 1, 4, '0'))")
            vtk = Ferrite.VTKGridFile(step_path, dh)
            try
                _write_vtk_fields!(vtk, dh, u, force_vector, stress_field, strain_field, n_qp, n_cells, meta)
                pvd[step_diag["time"]] = vtk
            finally
                close(vtk)
            end
        end
        Ferrite.WriteVTK.vtk_save(pvd)
    catch e
        @warn "PVD collection export failed, falling back to final snapshot" exception = (e, catch_backtrace())
        vtk_path = joinpath(out_dir, "BestFit_ParaView_$exp_name$suffix")
        write_vtk_snapshot(vtk_path, diagnostics)
    end
end
