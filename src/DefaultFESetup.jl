using Ferrite
using Tensors

export default_build_fe_setup

"""
Default FE Setup for standard Quad/Hex or Tri/Tet meshes and basic Tension/Shear loading protocols.
Controlled entirely via parameters in the configuration xlsx workbook.
"""
const AXIS_TO_INDEX = Dict("x" => 1, "y" => 2, "z" => 3)
const AXIS_TO_MIN_FACE = Dict("x" => "left", "y" => "bottom", "z" => "back")
const AXIS_TO_MAX_FACE = Dict("x" => "right", "y" => "top", "z" => "front")

function anchor_vertex_predicate(dims, flags::NTuple{3,Int}, spatial_dim::Int=3)
    return x -> all(isapprox(x[i], flags[i] == 0 ? 0.0 : dims[i]; atol=1e-9 * max(1.0, Float64(dims[i]))) for i in 1:spatial_dim)
end

function add_anchor_vertex!(grid, name::String, dims, flags::NTuple{3,Int})
    Ferrite.addvertexset!(grid, name, anchor_vertex_predicate(dims, flags, length(dims)))
end

function rigid_mode_row(point::Vector{Float64}, component::Int, spatial_dim::Int)
    if spatial_dim == 2
        x, y = point
        component == 1 && return [1.0, 0.0, -y]
        component == 2 && return [0.0, 1.0, x]
    else
        x, y, z = point
        component == 1 && return [1.0, 0.0, 0.0, 0.0, z, -y]
        component == 2 && return [0.0, 1.0, 0.0, -z, 0.0, x]
        component == 3 && return [0.0, 0.0, 1.0, y, -x, 0.0]
    end
    error("Invalid component $component for spatial dimension $spatial_dim.")
end

function corner_flags(spatial_dim::Int)
    if spatial_dim == 2
        return [(i, j) for i in 0:1 for j in 0:1]
    end
    return [(i, j, k) for i in 0:1 for j in 0:1 for k in 0:1]
end

function corner_point(flags, local_dims::Vector{Float64})
    return [flags[i] == 0 ? 0.0 : local_dims[i] for i in eachindex(flags)]
end

function face_contains_corner(face::String, flags, spatial_dim::Int)
    face == "left" && return flags[1] == 0
    face == "right" && return flags[1] == 1
    face == "bottom" && return flags[2] == 0
    face == "top" && return flags[2] == 1
    face == "back" && return spatial_dim == 3 && flags[3] == 0
    face == "front" && return spatial_dim == 3 && flags[3] == 1
    return false
end

function add_minimal_rigid_anchors!(
    grid,
    ch,
    local_dims::Vector{Float64},
    spatial_dim::Int,
    support_face_components::Set{Tuple{String,Int}},
    occupied_face_components::Set{Tuple{String,Int}},
)
    rows = Vector{Vector{Float64}}()
    flags_list = corner_flags(spatial_dim)
    for (face, component) in support_face_components
        for flags in flags_list
            face_contains_corner(face, flags, spatial_dim) || continue
            push!(rows, rigid_mode_row(corner_point(flags, local_dims), component, spatial_dim))
        end
    end

    target_rank = spatial_dim == 2 ? 3 : 6
    current_rank = isempty(rows) ? 0 : rank(reduce(vcat, (reshape(r, 1, :) for r in rows)))
    anchor_id = 1
    for flags in flags_list
        point = corner_point(flags, local_dims)
        for component in 1:spatial_dim
            any(fc -> fc[2] == component && face_contains_corner(fc[1], flags, spatial_dim), occupied_face_components) && continue
            row = rigid_mode_row(point, component, spatial_dim)
            trial_rows = [rows; [row]]
            trial_rank = rank(reduce(vcat, (reshape(r, 1, :) for r in trial_rows)))
            if trial_rank > current_rank
                name = "anchor_$(anchor_id)"
                if spatial_dim == 2
                    add_anchor_vertex!(grid, name, local_dims, (flags[1], flags[2], 0))
                else
                    add_anchor_vertex!(grid, name, local_dims, flags)
                end
                add!(ch, Dirichlet(:u, getvertexset(grid, name), (x, t) -> [0.0], [component]))
                push!(rows, row)
                current_rank = trial_rank
                anchor_id += 1
                current_rank >= target_rank && return
            end
        end
    end

    current_rank >= target_rank || error("Failed to remove rigid body modes with minimal anchor boundary handling.")
end

function default_build_fe_setup(exp_name::String, exp_config::Dict, global_model_config::Dict)
    geom_config = haskey(exp_config, "Geometry") ? exp_config["Geometry"] : get(global_model_config, "Geometry", Dict())

    nels = get(geom_config, "nels", [1, 1, 1])
    dims = Float64.(get(geom_config, "dimensions", [1.0, 1.0, 1.0]))
    
    is_2d = get(geom_config, "is_2d", false)
    kept_axes = is_2d ? get(geom_config, "kept_axes", [1, 2]) : [1, 2, 3]
    spatial_dim = is_2d ? 2 : 3

    order = get(geom_config, "interpolation_order", 1)
    element_type = parse_element_type_value(get(geom_config, "element_type", "hypercube"))
    concrete_element_type = concrete_element_type_name(element_type, is_2d)

    local grid, dh, cv, fv
    if is_2d
        local_nels = (nels[kept_axes[1]], nels[kept_axes[2]])
        local_dims = (dims[kept_axes[1]], dims[kept_axes[2]])
        if element_type == "simplex"
            grid = generate_grid(Triangle, local_nels, Vec(0.0, 0.0), Vec(local_dims...))
            ip = Lagrange{RefTriangle,order}()
            ip_geo = Lagrange{RefTriangle,1}()
            qr = QuadratureRule{RefTriangle}(order + 1)
            fqr = FacetQuadratureRule{RefTriangle}(order + 1)
        else
            grid = generate_grid(Quadrilateral, local_nels, Vec(0.0, 0.0), Vec(local_dims...))
            ip = Lagrange{RefQuadrilateral,order}()
            ip_geo = Lagrange{RefQuadrilateral,1}()
            qr = QuadratureRule{RefQuadrilateral}(order + 1)
            fqr = FacetQuadratureRule{RefQuadrilateral}(order + 1)
        end
        dh = DofHandler(grid)
        add!(dh, :u, ip^2)
        close!(dh)
        cv = CellValues(qr, ip^2, ip_geo)
        fv = FacetValues(fqr, ip^2, ip_geo)
    else
        if element_type == "simplex"
            grid = generate_grid(Tetrahedron, Tuple(nels[1:3]), Vec(0.0, 0.0, 0.0), Vec(Tuple(dims[1:3])...))
            ip = Lagrange{RefTetrahedron,order}()
            ip_geo = Lagrange{RefTetrahedron,1}()
            qr = QuadratureRule{RefTetrahedron}(order + 1)
            fqr = FacetQuadratureRule{RefTetrahedron}(order + 1)
        else
            grid = generate_grid(Hexahedron, Tuple(nels[1:3]), Vec(0.0, 0.0, 0.0), Vec(Tuple(dims[1:3])...))
            ip = Lagrange{RefHexahedron,order}()
            ip_geo = Lagrange{RefHexahedron,1}()
            qr = QuadratureRule{RefHexahedron}(order + 1)
            fqr = FacetQuadratureRule{RefHexahedron}(order + 1)
        end
        dh = DofHandler(grid)
        add!(dh, :u, ip^3)
        close!(dh)
        cv = CellValues(qr, ip^3, ip_geo)
        fv = FacetValues(fqr, ip^3, ip_geo)
    end

    face_normal_axis_global = lowercase(get(exp_config, "face_normal_axis", "x"))
    load_component_global = lowercase(get(exp_config, "load_component", face_normal_axis_global))
    load_case = get(exp_config, "load_case", "normal")
    control = lowercase(string(get(exp_config, "control", "Disp")))

    global_normal_idx = AXIS_TO_INDEX[face_normal_axis_global]
    global_component_idx = AXIS_TO_INDEX[load_component_global]
    
    if is_2d
        local_normal_idx = findfirst(x -> x == global_normal_idx, kept_axes)
        local_component_idx = findfirst(x -> x == global_component_idx, kept_axes)
        if isnothing(local_normal_idx) || isnothing(local_component_idx)
            error("Load configuration targets a dropped axis in 2D mode.")
        end
        face_normal_axis = ["x", "y"][local_normal_idx]
        load_component = ["x", "y"][local_component_idx]
        normal_idx = local_normal_idx
        component_idx = local_component_idx
        axes_avail = ("x", "y")
    else
        face_normal_axis = face_normal_axis_global
        load_component = load_component_global
        normal_idx = global_normal_idx
        component_idx = global_component_idx
        axes_avail = ("x", "y", "z")
    end

    # Define boundary sets robustly using coordinate predicates
    for key in ["left", "right", "bottom", "top", "front", "back"]
        delete!(grid.facetsets, key)
    end
    local_dims = is_2d ? [dims[kept_axes[1]], dims[kept_axes[2]]] : Float64.(dims)
    atol_x = 1e-9 * max(1.0, local_dims[1])
    atol_y = 1e-9 * max(1.0, local_dims[2])
    Ferrite.addfacetset!(grid, "left", x -> isapprox(x[1], 0.0; atol=atol_x))
    Ferrite.addfacetset!(grid, "right", x -> isapprox(x[1], local_dims[1]; atol=atol_x))
    Ferrite.addfacetset!(grid, "bottom", x -> isapprox(x[2], 0.0; atol=atol_y))
    Ferrite.addfacetset!(grid, "top", x -> isapprox(x[2], local_dims[2]; atol=atol_y))
    if !is_2d
        atol_z = 1e-9 * max(1.0, local_dims[3])
        Ferrite.addfacetset!(grid, "back", x -> isapprox(x[3], 0.0; atol=atol_z))
        Ferrite.addfacetset!(grid, "front", x -> isapprox(x[3], local_dims[3]; atol=atol_z))
    end

    min_face = AXIS_TO_MIN_FACE[face_normal_axis]
    max_face = AXIS_TO_MAX_FACE[face_normal_axis]


    ch = ConstraintHandler(dh)
    
    runtime = get(exp_config, "Runtime", Dict())
    boundary_handling = parse_boundary_handling(get(runtime, "boundary_handling", "minimal_anchor"))
    
    # Map 2D local plane axes (1, 2) back to global x/y/z names so lateral contraction flags stay tied to global directions
    global_axis_names_list = ["x", "y", "z"]
    function get_global_axis_str(local_ax_str::String)
        is_2d ? global_axis_names_list[kept_axes[AXIS_TO_INDEX[local_ax_str]]] : local_ax_str
    end

    allow_contract = Dict(ax => get(runtime, "allow_lateral_contraction_$(get_global_axis_str(ax))", true) for ax in axes_avail)

    support_face_components = Set{Tuple{String,Int}}()
    occupied_face_components = Set{Tuple{String,Int}}()
    active_prescribed_face_components = Set{Tuple{String,Int}}()

    function add_face_zero!(face::String, component::Int)
        (face, component) in active_prescribed_face_components && return
        (face, component) in occupied_face_components && return
        add!(ch, Dirichlet(:u, getfacetset(grid, face), (x, t) -> [0.0], [component]))
        push!(support_face_components, (face, component))
        push!(occupied_face_components, (face, component))
    end

    function add_face_prescribed!(face::String, component::Int)
        (face, component) in occupied_face_components && return
        add!(ch, Dirichlet(:u, getfacetset(grid, face), (x, t) -> [t], [component]))
        push!(occupied_face_components, (face, component))
        push!(active_prescribed_face_components, (face, component))
    end

    involved_axes = Set([face_normal_axis, load_component])

    if boundary_handling == "full_clamp"
        if load_case == "simple_shear"
            # min_face is completely clamped in face_normal and load_component directions
            add_face_zero!(min_face, normal_idx)
            add_face_zero!(min_face, component_idx)
            
            # max_face is purely translating in load_component, so normal_idx is zero
            add_face_zero!(max_face, normal_idx)
            
            if control == "disp" || control == "strain"
                add_face_prescribed!(max_face, component_idx)
            end

        elseif load_case == "shear"
            # Legacy structural/end shear: clamp the full min_face base plate
            for idx in 1:spatial_dim
                add_face_zero!(min_face, idx)
            end
            
            if control == "disp" || control == "strain"
                add_face_prescribed!(max_face, component_idx)
            end

        else
            # Normal (Tension/Compression) legacy 1/8th symmetry style
            if "x" in axes_avail
                add_face_zero!("left", 1)
            end
            if "y" in axes_avail
                add_face_zero!("bottom", 2)
            end
            if "z" in axes_avail
                add_face_zero!("back", 3)
            end

            if control == "disp" || control == "strain"
                add_face_prescribed!(max_face, component_idx)
            end
        end

        # Legacy lateral contraction rules (only constrain axes strictly transverse to the loading)
        for axis in axes_avail
            idx = AXIS_TO_INDEX[axis]
            min_f = AXIS_TO_MIN_FACE[axis]
            max_f = AXIS_TO_MAX_FACE[axis]

            if !allow_contract[axis]
                if !(axis in involved_axes)
                    add_face_zero!(min_f, idx)
                    add_face_zero!(max_f, idx)
                end
            else
                if load_case == "simple_shear" && !(axis in involved_axes)
                    add_face_zero!(min_f, idx)
                end
            end
        end
    else
        if load_case == "simple_shear"
            # Bottom plate grip: fix the tangential min face component so shear enters as distributed traction
            add_face_zero!(min_face, normal_idx)
            add_face_zero!(min_face, component_idx)
            add_face_zero!(max_face, normal_idx)
            if control == "disp" || control == "strain"
                add_face_prescribed!(max_face, component_idx)
            end
        elseif load_case == "shear"
            # End shear: the clamped base plate is the physical grip of this load case
            for idx in 1:spatial_dim
                add_face_zero!(min_face, idx)
            end
            if control == "disp" || control == "strain"
                add_face_prescribed!(max_face, component_idx)
            end
        else
            # Roller support on the fixed face for every control keeps anchors load-free under Force/Stress loading
            add_face_zero!(min_face, normal_idx)
            if control == "disp" || control == "strain"
                add_face_prescribed!(max_face, component_idx)
            end
        end

        for axis in axes_avail
            allow_contract[axis] && continue
            axis in involved_axes && continue
            idx = AXIS_TO_INDEX[axis]
            add_face_zero!(AXIS_TO_MIN_FACE[axis], idx)
            add_face_zero!(AXIS_TO_MAX_FACE[axis], idx)
        end

        add_minimal_rigid_anchors!(grid, ch, Float64.(local_dims), spatial_dim, support_face_components, occupied_face_components)
    end

    close!(ch)

    all_max_face_dofs = Dict{Tuple{String,String},Vector{Int}}()
    all_min_face_dofs = Dict{Tuple{String,String},Vector{Int}}()
    for face_ax in axes_avail
        max_f = AXIS_TO_MAX_FACE[face_ax]
        min_f = AXIS_TO_MIN_FACE[face_ax]
        for comp_ax in axes_avail
            cidx = AXIS_TO_INDEX[comp_ax]
            tmp_max = ConstraintHandler(dh)
            add!(tmp_max, Dirichlet(:u, getfacetset(grid, max_f), (x, t) -> [0.0], [cidx]))
            close!(tmp_max)
            all_max_face_dofs[(face_ax, comp_ax)] = copy(tmp_max.prescribed_dofs)

            tmp_min = ConstraintHandler(dh)
            add!(tmp_min, Dirichlet(:u, getfacetset(grid, min_f), (x, t) -> [0.0], [cidx]))
            close!(tmp_min)
            all_min_face_dofs[(face_ax, comp_ax)] = copy(tmp_min.prescribed_dofs)
        end
    end
    face_dofs = Dict{String,Vector{Int}}(axis => all_max_face_dofs[(face_normal_axis, axis)] for axis in axes_avail)

    # Consistent nodal weights w_i = ∫ N_i dΓ distribute uniform traction without overloading corners/edges on quadratic elements
    w_face = zeros(ndofs(dh))
    for facet in FacetIterator(dh, getfacetset(grid, max_face))
        reinit!(fv, facet)
        dofs = celldofs(facet)
        for qp in 1:getnquadpoints(fv)
            dΓ = getdetJdV(fv, qp)
            for i in 1:getnbasefunctions(fv)
                # Vector-valued shape function: exactly one component is nonzero
                w_face[dofs[i]] += sum(shape_value(fv, qp, i)) * dΓ
            end
        end
    end
    face_dof_weights = Dict{String,Vector{Float64}}()
    for axis in axes_avail
        wa = w_face[face_dofs[axis]]
        s = sum(wa)
        face_dof_weights[axis] = s > 0 ? wa ./ s : fill(1.0 / max(length(wa), 1), length(wa))
    end

    setup_meta = Dict{String,Any}(
        "dims" => Float64.(dims),
        "local_dims" => Float64.(local_dims),
        "normal_idx" => normal_idx,
        "component_idx" => component_idx,
        "global_normal_idx" => global_normal_idx,
        "global_component_idx" => global_component_idx,
        "face_normal_axis" => face_normal_axis,
        "load_component" => load_component,
        "load_case" => load_case,
        "loaded_face" => max_face,
        "face_dofs" => face_dofs,
        "all_max_face_dofs" => all_max_face_dofs,
        "all_min_face_dofs" => all_min_face_dofs,
        "face_dof_weights" => face_dof_weights,
        "fv" => fv,
        "quadrature_order" => order + 1,
        "is_2d" => is_2d,
        "element_type" => element_type,
        "cell_type" => concrete_element_type,
        "boundary_handling" => boundary_handling,
        "kept_axes" => kept_axes,
        "dropped_axis" => get(geom_config, "dropped_axis", is_2d ? first(setdiff([1, 2, 3], kept_axes)) : -1)
    )

    return grid, dh, cv, ch, setup_meta
end
