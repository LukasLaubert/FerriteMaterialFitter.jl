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
        "vtk_mode" => get(output_cfg, "vtk_mode", "full"),
        "preview_plot_every" => get(output_cfg, "preview_plot_every", 0),
    )
end

# Write per-component cell-averaged scalar fields for stress and strain, and invariants.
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

            # Von Mises = sqrt(3/2 * s:s)
            # Since tensors are promoted to 3D early, we use the unified 3D formula.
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

    # Raw nodal force vector
    nodal_force = Ferrite.evaluate_at_grid_nodes(dh, force_vector, :u)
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

function _promote_stress_to_3d(sigma::SymmetricTensor{2,2,T}, mat, state, is_plane_strain::Bool) where T
    z = zero(T) # Essential for matching the tuple type T
    if !is_plane_strain # Plane Stress -> sigma_zz = 0
        return SymmetricTensor{2,3,T}((sigma[1, 1], sigma[2, 1], z, sigma[2, 2], z, z))
    else # Plane Strain -> sigma_zz is non-zero
        sigma_zz = z
        # Attempt to find it in the current state if available (fallback)
        if hasproperty(state, :sigma_out)
            sigma_zz = T(state.sigma_out)
        elseif hasproperty(state, :sigma_zz)
            sigma_zz = T(state.sigma_zz)
        else
            # Best-effort fallback for simple linear elasticity (requires model to expose nu/v)
            nu = hasproperty(mat, :nu) ? mat.nu : (hasproperty(mat, :ν) ? mat.ν : 0.3)
            sigma_zz = T(nu) * (sigma[1, 1] + sigma[2, 2])
        end
        return SymmetricTensor{2,3,T}((sigma[1, 1], sigma[2, 1], z, sigma[2, 2], z, sigma_zz))
    end
end
_promote_stress_to_3d(sigma::SymmetricTensor{2,3}, args...) = sigma

function _promote_strain_to_3d(eps::SymmetricTensor{2,2,T}, mat, state, is_plane_strain::Bool) where T
    z = zero(T) # Essential for matching the tuple type T
    if is_plane_strain # Plane Strain -> eps_zz = 0
        return SymmetricTensor{2,3,T}((eps[1, 1], eps[2, 1], z, eps[2, 2], z, z))
    else # Plane Stress -> eps_zz is non-zero (Poisson Effect)
        eps_zz = z
        if hasproperty(state, :eps_out)
            eps_zz = T(state.eps_out)
        elseif hasproperty(state, :eps_zz)
            eps_zz = T(state.eps_zz)
        else
            nu = hasproperty(mat, :nu) ? mat.nu : (hasproperty(mat, :ν) ? mat.ν : 0.3)
            eps_zz = -T(nu) / (1 - T(nu)) * (eps[1, 1] + eps[2, 2])
        end
        return SymmetricTensor{2,3,T}((eps[1, 1], eps[2, 1], z, eps[2, 2], z, eps_zz))
    end
end
_promote_strain_to_3d(eps::SymmetricTensor{2,3}, args...) = eps

function compute_qp_tensor_fields(grid, dh, cv, mat, states_old, u::AbstractVector, dt::Real, setup_meta::Dict)
    n_qp = getnquadpoints(cv)
    n_cells = getncells(grid)
    stress_field = nothing
    strain_field = nothing

    is_2d = get(setup_meta, "is_2d", false)
    # allow_lateral_contraction flag(s) determine is_plane_stress upstream.
    is_plane_strain = is_2d && !get(setup_meta, "is_plane_stress", true)

    for cell_id in 1:n_cells
        coords = getcoordinates(grid, cell_id)
        reinit!(cv, coords)
        c_dofs = celldofs(dh, cell_id)
        u_local = u[c_dofs]
        cell_states = states_old[cell_id]

        for qp in 1:n_qp
            qp_state = cell_states[qp]
            sigma_raw = FerriteMaterials._compute_stress_qp(mat, cv, nothing, qp, u_local, qp_state, dt)
            strain_raw = function_symmetric_gradient(cv, qp, u_local)

            # Promote to 3D early while we have the material state
            sigma = is_2d ? _promote_stress_to_3d(sigma_raw, mat, qp_state, is_plane_strain) : sigma_raw
            strain = is_2d ? _promote_strain_to_3d(strain_raw, mat, qp_state, is_plane_strain) : strain_raw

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

function export_simulation_vtk(out_dir::String, exp_name::String, diagnostics::Dict; vtk_mode::String="full", partial::Bool=false)
    # Single-point (QP) results carry no FE mesh — nothing to export.
    if !haskey(diagnostics, "grid")
        @info "Skipping VTK export for `$exp_name`: the single-point (QP) solver has no FE mesh."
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

    # Full-history PVD+VTU export: per-step files in a subdirectory
    vtk_subdir = joinpath(out_dir, "vtk_$exp_name$suffix")
    mkpath(vtk_subdir)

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
            step_path = joinpath(vtk_subdir, "step_$(lpad(idx - 1, 4, '0'))")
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
