import Jutul.CutCellMeshes: PlaneCut, PolygonalSurface, cut_mesh

"""
    egs_well_coordinates(; kwargs...)

Generate default EGS well trajectories with a smooth curved bend from the
vertical to the horizontal section. Returns `(injector_coords, producer_coords)`
as vectors of `n×3` trajectory matrices (each row is an `(x, y, z)` waypoint).

# Keyword arguments
- `well_depth = 2500.0`: Vertical depth of the injector horizontal section [m]
- `well_spacing_x = 100.0`: Horizontal separation between injector and
  producers in x [m]
- `well_lateral = 1000.0`: Length of horizontal well section [m]
- `bend_radius = 200.0`: Radius of curvature at the vertical-to-horizontal
  bend [m]
- `n_bend = 8`: Number of waypoints along the curved bend
- `producer_depth_offset = nothing`: Vertical offset of producer horizontal
  sections above the injector [m]. Defaults to the height of an equilateral
  triangle with side `well_spacing_x`.
"""
function egs_well_coordinates(;
        well_depth = 2500.0,
        well_spacing_x = 100.0,
        well_lateral = 1000.0,
        bend_radius = 200.0,
        n_bend = 8,
        producer_depth_offset = nothing,
    )
    if isnothing(producer_depth_offset)
        producer_depth_offset = sqrt(3.0 / 4.0) * well_spacing_x
    end
    r = bend_radius
    function make_trajectory(x, wd)
        # Quarter-arc bend in the y-z plane:
        #   θ = 0   → top of arc: position (x, 0,   wd),     going downward (+z)
        #   θ = π/2 → end of arc: position (x, r,   wd),     going horizontal (+y)
        # Arc center at (x, r, wd) so the well curves from vertical to horizontal
        θ_arr = range(0.0, π / 2, length = n_bend + 2)   # 0 → π/2
        y_bend = r .- r .* cos.(θ_arr)                  # 0 → r
        z_bend = wd .+ r .* (sin.(θ_arr) .- 1)                 # wd-r → wd
        traj = [
            x 0.0 0.0;
            x 0.0 (wd - r)
        ]                         # surface → start of bend
        for i in 2:(length(θ_arr) - 1)
            traj = vcat(traj, [x y_bend[i] z_bend[i]])  # interior bend waypoints
        end
        traj = vcat(traj, [x well_lateral + bend_radius wd])           # end of horizontal section
        return traj
    end
    injector_coords = [make_trajectory(0.0, well_depth)]
    producer_coords = [
        make_trajectory(-well_spacing_x / 2, well_depth - producer_depth_offset),
        make_trajectory(well_spacing_x / 2, well_depth - producer_depth_offset),
    ]
    return injector_coords, producer_coords
end

"""
    graded_coordinates(lo, hi, fine, centers; growth = 1.3, h_max = Inf, num_samples = 10_000)

Node coordinates of a graded one-dimensional tensor-mesh axis on `[lo, hi]`.
`centers` is a collection of `(x, h)` pairs: a cell of size `h` is placed
centered at `x`. `fine` is a collection of `(a, b, h)` intervals in which the
cells are at most of size `h`. Away from these, the cell size grows by at most
the factor `growth` from one cell to the next, up to `h_max`. Cells centered at
points closer than their sizes are merged into the first one.
"""
function graded_coordinates(lo, hi, fine, centers; growth = 1.3, h_max = Inf, num_samples = 10_000)
    lo < hi || error("lo must be smaller than hi")
    # Target cell size at x: grows linearly with the distance from the refined
    # regions, which corresponds to a geometric growth of the cell sizes
    function target_size(x)
        s = h_max
        for (a, b, h) in fine
            d = max(a - x, x - b, 0.0)
            s = min(s, h + (growth - 1) * d)
        end
        for (c, h) in centers
            d = max(abs(x - c) - h / 2, 0.0)
            s = min(s, h + (growth - 1) * d)
        end
        return s
    end
    # Forced nodes: the faces of the centered cells
    forced = Tuple{Float64, Float64}[]
    for (c, h) in sort(collect(centers), by = first)
        a, b = c - h / 2, c + h / 2
        (a > lo && b < hi) || continue
        (isempty(forced) || a >= last(forced)[2]) || continue
        push!(forced, (a, b))
    end
    breaks = vcat(lo, collect(Iterators.flatten(forced)), hi)
    nodes = [Float64(lo)]
    for i in 1:(length(breaks) - 1)
        a, b = breaks[i], breaks[i + 1]
        b - a > 1.0e-10 || continue
        if any(f -> f[1] ≈ a && f[2] ≈ b, forced)
            push!(nodes, b)
            continue
        end
        # Equidistribute the cells in the mapping x -> ∫ 1/target_size
        x = range(a, b, length = num_samples)
        w = 1 ./ target_size.(x)
        φ = vcat(0.0, cumsum((w[1:(end - 1)] .+ w[2:end]) ./ 2 .* step(x)))
        n = max(1, round(Int, φ[end]))
        for k in 1:(n - 1)
            φk = k * φ[end] / n
            j = clamp(searchsortedlast(φ, φk), 1, num_samples - 1)
            θ = (φk - φ[j]) / (φ[j + 1] - φ[j])
            push!(nodes, x[j] + θ * (x[j + 1] - x[j]))
        end
        push!(nodes, b)
    end
    return nodes
end

# Tensor (Cartesian) mesh for the EGS case, refined around the wells and the
# fractures: the lateral sections of the wells and the fracture planes (at zero
# rotation angle) are at cell centers.
function egs_tensor_mesh(
        all_coords, frac_positions, fracture_radius, z_bottom;
        hxy_min, h_fracture, h_max, growth
    )
    x_wells = [mean(traj[:, 1]) for traj in all_coords]
    z_laterals = [maximum(traj[:, 3]) for traj in all_coords]
    y_min = minimum(minimum(traj[:, 2]) for traj in all_coords)
    y_max = maximum(maximum(traj[:, 2]) for traj in all_coords)
    y_fracs = [p[2] for p in frac_positions]
    z_fracs = [p[3] for p in frac_positions]
    R = 1.1 * fracture_radius
    # x: refined across the fracture disks, with the wells at cell centers
    xf = (minimum(x_wells) - R, maximum(x_wells) + R)
    x = graded_coordinates(
        xf[1] - 2 * fracture_radius, xf[2] + 2 * fracture_radius,
        [(xf..., hxy_min)], [(xw, hxy_min) for xw in unique(x_wells)];
        growth = growth, h_max = h_max
    )
    # y: refined along the wells, with fine cells centered at the fracture
    # planes and at the vertical sections of the wells
    yf = (min(y_min, minimum(y_fracs) - R), max(y_max, maximum(y_fracs) + hxy_min))
    y = graded_coordinates(
        yf[1] - 2 * fracture_radius, yf[2] + 2 * fracture_radius,
        [(yf..., hxy_min)],
        vcat(
            [(yv, hxy_min) for yv in unique(round.([traj[1, 2] for traj in all_coords], digits = 6))],
            [(yv, h_fracture) for yv in y_fracs]
        );
        growth = growth, h_max = h_max
    )
    # z: refined across the fracture disks, with the lateral sections at cell
    # centers
    z_c = mean(z_fracs)
    z = graded_coordinates(
        0.0, z_bottom,
        [(z_c - R, z_c + R, hxy_min)], [(zl, hxy_min) for zl in unique(z_laterals)];
        growth = growth, h_max = h_max
    )
    sizes = (diff(x), diff(y), diff(z))
    dims = length.(sizes)
    msh = UnstructuredMesh(CartesianMesh(dims, sizes, origin = (x[1], y[1], z[1])))
    return msh, ones(Int, prod(dims))
end

"""
    egs(injector_coords, producer_coords, fracture_radius, fracture_spacing; kwargs...)

Set up an Enhanced Geothermal System (EGS) simulation case using a Discrete
Fracture Model (DFM) for the fracture network.

Each well group (injectors, producers) is represented as a single multi-segment
well with branches coupled at a shared top node.

# Arguments
- `injector_coords`: Vector of `n×3` trajectory matrices for injector legs.
- `producer_coords`: Vector of `n×3` trajectory matrices for producer legs.
- `fracture_radius`: Radius of the stimulated fracture disks [m]. Each disk is
  placed perpendicular to the injector well tangent at the fracture position.
- `fracture_spacing`: Spacing between fractures along the horizontal well [m].

# Keyword arguments
- `fracture_start = missing`: Starting meters-drilled position of the first
  fracture along the injector. When `missing`, defaults to 10 % into the
  identified lateral section.
- `fracture_end = missing`: Ending meters-drilled position of the last
  fracture along the injector. When `missing`, defaults to 90 % into the
  identified lateral section.
- `fracture_angle = 0.0`: Additional rotation angle(s) of each fracture disk
  around the z axis. At 0 the fracture plane is exactly perpendicular
  to the injector tangent. A scalar applies the same angle to all fractures; a
  vector of length `n_frac` sets one angle per fracture; a 2-tuple
  `(angle_mean, angle_std)` samples from `N(angle_mean, angle_std)` independently
  per fracture [rad]
- `fracture_aperture = 0.5e-3`: Physical fracture aperture [m]. A scalar applies
  the same aperture to all fractures; a vector of length `n_frac` sets one
  aperture per fracture; a 2-tuple `(aperture_mean, aperture_std)` samples from
  `N(aperture_mean, aperture_std)` independently per fracture
- `fracture_porosity = 0.5`: Fracture porosity [-]
- `fracture_permeability = missing`: Fracture permeability [m²]. Defaults to
  `aperture² / 12` (cubic law)
- `permeability = 1e-4*darcy`: Matrix permeability [m²]
- `porosity = 0.01`: Matrix porosity [-]
- `rock_thermal_conductivity = 2.5 W/(m·K)`: Rock thermal conductivity
- `rock_heat_capacity = 900 J/(kg·K)`: Rock heat capacity
- `temperature_inj = 25°C`: Injection temperature
- `rate = 0.1 m³/s`: Total volumetric injection rate (at reference density 1000 kg/m³)
- `num_years = 20`: Number of years to simulate
- `model_args = NamedTuple()`: Extra keyword arguments passed on to
  `JutulDarcy.setup_fractured_reservoir_model` (and from there to
  `setup_reservoir_model`), e.g. `(energy_formulation = :total,)` to conserve
  thermal and gravitational potential energy (see
  `JutulDarcy.add_thermal_to_model!`).
- `mesh_args = NamedTuple()`: Mesh options, see below.

# Mesh options
The entries of `mesh_args` (all optional):
- `type = :extruded`: `:extruded` for an unstructured mesh extruded from a 2D
  mesh conforming to the well footprints (see `extruded_mesh`), or `:tensor`
  for a Cartesian tensor mesh refined around the wells and fractures, with the
  well laterals and (unrotated) fracture planes at cell centers. The tensor
  mesh avoids the grid orientation effects of the extruded mesh.
- `hxy_min = missing`: Minimum cell size in the x-y plane [m]. Defaults to
  `min(well_spacing / 3, fracture_radius / 4)` when `missing`.
- `h_fracture = missing`: Cell size normal to the fracture planes for
  `type = :tensor` [m]. Defaults to `hxy_min / 3`.
- `h_max = missing`: Largest cell size for `type = :tensor` [m]. Defaults to
  `10 * hxy_min`.
- `growth = 1.3`: Largest ratio between the sizes of neighboring cells for
  `type = :tensor`.
- Any other entries are passed on to `extruded_mesh` for `type = :extruded`.

The keyword argument `hxy_min` is deprecated: use `mesh_args = (hxy_min = ...,)`.
- `schedule_args = NamedTuple()`: Extra keyword arguments forwarded to
  `make_schedule` (e.g. `report_interval`)
- `info_level = 0`: Verbosity level (0 = silent, 1 = progress messages)
"""
function egs(
        injector_coords::Vector{<:Matrix{Float64}},
        producer_coords::Vector{<:Matrix{Float64}},
        fracture_radius::Real,
        fracture_spacing::Real;
        fracture_angle = 0.0,
        fracture_start = missing,
        fracture_end = missing,
        fracture_aperture = 0.5e-3,
        fracture_porosity = 0.5,
        fracture_permeability = missing,
        permeability = 1.0e-4 * darcy,
        porosity = 0.01,
        rock_thermal_conductivity = 2.5 * watt / (meter * Kelvin),
        rock_heat_capacity = 900.0 * joule / (kilogram * Kelvin),
        temperature_inj = convert_to_si(25, :Celsius),
        rate = 100kilogram / second / (1000kilogram / meter^3),
        num_years = 20,
        hxy_min = missing,
        model_args = NamedTuple(),
        mesh_args = NamedTuple(),
        schedule_args = NamedTuple(),
        info_level::Int = 0
    )
    all_coords = vcat(injector_coords, producer_coords)

    # ── Meters-drilled parameterisation of the first injector leg ────────────
    # Use injector_coords[1] as the reference trajectory for fracture placement.
    inj_traj = injector_coords[1]   # n_pts × 3
    n_pts = size(inj_traj, 1)

    # Cumulative arc-length (meters drilled) along the reference trajectory
    seg_lengths = [norm(inj_traj[i + 1, :] .- inj_traj[i, :]) for i in 1:(n_pts - 1)]
    md_nodes = vcat(0.0, cumsum(seg_lengths))   # length n_pts

    # Per-segment unit tangent vectors (pointing in direction of increasing MD)
    tangents = [(inj_traj[i + 1, :] .- inj_traj[i, :]) ./ seg_lengths[i] for i in 1:(n_pts - 1)]

    # Identify the lateral section: segments whose tangent makes >45° with the
    # z-axis, i.e. |cos(angle)| = |t_z| < cos(45°) = 1/√2 ≈ 0.7071
    lateral_mask = [abs(t[3]) < (1.0 / sqrt(2.0)) for t in tangents]
    if !any(lateral_mask)
        # Fallback: treat deepest half of the well as "lateral"
        lateral_mask = md_nodes[1:(end - 1)] .>= md_nodes[end] / 2
    end

    # MD range of the lateral section (from start of first lateral segment to
    # end of last lateral segment)
    lat_seg_inds = findall(lateral_mask)
    md_lat_start = md_nodes[lat_seg_inds[1]]
    md_lat_end = md_nodes[lat_seg_inds[end] + 1]
    lat_length = md_lat_end - md_lat_start

    # fracture_start / fracture_end in absolute MD [m]
    md_frac_start = ismissing(fracture_start) ? md_lat_start + 0.1 * lat_length : Float64(fracture_start)
    md_frac_end = ismissing(fracture_end) ? md_lat_start + 0.9 * lat_length : Float64(fracture_end)

    n_frac = max(1, Int(round((md_frac_end - md_frac_start) / fracture_spacing)) + 1)
    md_fracs = collect(range(md_frac_start, md_frac_end, length = n_frac))

    # Interpolate 3-D position and tangent at each fracture MD
    function interp_at_md(md_val)
        # Clamp to valid range
        md_val = clamp(md_val, md_nodes[1], md_nodes[end])
        seg = searchsortedlast(md_nodes, md_val)
        seg = clamp(seg, 1, n_pts - 1)
        t_local = (md_val - md_nodes[seg]) / seg_lengths[seg]
        pos = inj_traj[seg, :] .+ t_local .* (inj_traj[seg + 1, :] .- inj_traj[seg, :])
        tan = tangents[seg]
        return pos, tan
    end

    frac_positions = Vector{Vector{Float64}}(undef, n_frac)
    frac_tangents = Vector{Vector{Float64}}(undef, n_frac)
    for (fno, md) in enumerate(md_fracs)
        pos, tan = interp_at_md(md)
        frac_positions[fno] = pos
        frac_tangents[fno] = tan
    end

    # ── Key depths (for mesh extents) ────────────────────────────────────────
    z_wells = [maximum(traj[:, 3]) for traj in all_coords]
    x_wells = [mean(traj[:, 1])    for traj in all_coords]

    # ── Mesh options ─────────────────────────────────────────────────────────
    if !ismissing(hxy_min)
        Base.depwarn("The keyword argument hxy_min of egs is deprecated, use mesh_args = (hxy_min = ...,)", :egs)
        mesh_args = merge((hxy_min = hxy_min,), mesh_args)
    end
    mesh_defaults = (type = :extruded, hxy_min = missing, h_fracture = missing, h_max = missing, growth = 1.3)
    mesh_args = merge(mesh_defaults, mesh_args)
    mesh_type, hxy_min, h_fracture, h_max, mesh_growth =
        mesh_args.type, mesh_args.hxy_min, mesh_args.h_fracture, mesh_args.h_max, mesh_args.growth
    extruded_args = Base.structdiff(mesh_args, mesh_defaults)

    Δx_min = length(x_wells) > 1 ? minimum(abs.(diff(sort(x_wells)))) : 2.0 * fracture_radius
    hxy_min = ismissing(hxy_min) ? min(Δx_min / 3.0, fracture_radius / 4.0) : Float64(hxy_min)

    x_c = mean(x_wells)
    z_c = mean([p[3] for p in frac_positions])

    depths = [
        0.0,
        z_c - fracture_radius * 1.1,
        z_c + fracture_radius * 1.1,
        z_c + fracture_radius * 2.0,
    ]
    hz = diff(depths) ./ 5.0
    hz[2] = min(hxy_min, hz[2])  # Refine around fractures

    # ── 2D cell constraints (well x-y footprints) ─────────────────────────────

    cell_constraints = Matrix{Float64}[]
    xf_all = []
    for (k, traj) in enumerate(all_coords)
        # Simplify trajectory
        x, _ = ramer_douglas_peucker(permutedims(traj[:, 1:2]), hxy_min)  # n_points × 2
        push!(cell_constraints, x)  # 2×n_points
        # Add fracture footprint lines to enforce mesh refinement across the full
        xf = offset_boundary(x, fracture_radius * 1.1)
        push!(xf_all, xf)  # 2×(n_points*2) --- all fracture footprints together
    end
    xf = get_convex_hull(hcat(xf_all...))
    push!(cell_constraints, hcat(xf, xf[:, 1]))

    # Shift cell constraints by hxy_min/2 so well coordinates don't land on cell boundaries
    cell_constraints = [c .+ hxy_min / 2 for c in cell_constraints]

    mesh_type in (:extruded, :tensor) || error("mesh_args.type must be :extruded or :tensor, was :$mesh_type")
    if mesh_type == :tensor
        info_level > 0 && @info "Building tensor mesh ($n_frac fractures, hxy_min = $hxy_min m)"
        msh, layers = egs_tensor_mesh(
            all_coords, frac_positions, fracture_radius, depths[end];
            hxy_min = hxy_min,
            h_fracture = ismissing(h_fracture) ? hxy_min / 3 : Float64(h_fracture),
            h_max = ismissing(h_max) ? 10 * hxy_min : Float64(h_max),
            growth = mesh_growth
        )
    else
        info_level > 0 && @info "Building extruded mesh ($n_frac fractures, hxy_min = $hxy_min m)"
        # ── Build extruded matrix mesh ─────────────────────────────────────────
        msh, layers, _ = extruded_mesh(
            cell_constraints, depths;
            hxy_min = hxy_min,
            hz = hz,
            offset_rel = 1.0,
            extruded_args...
        )
    end

    # ── Add DFM fractures ────────────────────────────────────────────────────
    info_level > 0 && @info "Generating fractures and cutting mesh"
    # Each fracture is a disk perpendicular to the injector well tangent at the
    # fracture position. fracture_angle optionally rotates the disk around the
    # tangent axis (0 = exactly perpendicular).
    # fracture_angle may be:
    #   - a scalar (same angle for all fractures)
    #   - a vector of length n_frac (one angle per fracture)
    #   - a 2-tuple (angle_mean, angle_std) → sample N(angle_mean, angle_std)
    n_poly = 16
    θ_poly = range(0.0, 2π, length = n_poly + 1)[1:n_poly]

    # Resolve per-fracture rotation angles
    _n_frac = length(frac_positions)
    if fracture_angle isa Tuple{<:Real, <:Real}
        a_mean, a_std = fracture_angle
        rotation_angles = a_mean .+ a_std .* randn(_n_frac)
    elseif fracture_angle isa AbstractVector
        length(fracture_angle) == _n_frac ||
            error("fracture_angle vector must have length n_frac = $_n_frac")
        rotation_angles = Float64.(fracture_angle)
    else
        rotation_angles = fill(Float64(fracture_angle), _n_frac)
    end

    # Resolve per-fracture apertures
    if fracture_aperture isa Tuple{<:Real, <:Real}
        a_mean, a_std = fracture_aperture
        aperture_per_frac = a_mean .+ a_std .* randn(_n_frac)
    elseif fracture_aperture isa AbstractVector
        length(fracture_aperture) == _n_frac ||
            error("fracture_aperture vector must have length n_frac = $_n_frac")
        aperture_per_frac = Float64.(fracture_aperture)
    else
        aperture_per_frac = fill(Float64(fracture_aperture), _n_frac)
    end

    # Helper: build an orthonormal basis for the plane perpendicular to `n_hat`.
    # Returns (u, v) unit vectors spanning the fracture plane.
    function fracture_plane_basis(n_hat)
        # Pick an arbitrary vector not parallel to n_hat
        ref = abs(n_hat[1]) < 0.9 ? [1.0, 0.0, 0.0] : [0.0, 1.0, 0.0]
        u = ref .- dot(ref, n_hat) .* n_hat
        u ./= norm(u)
        v = cross(n_hat, u)
        v ./= norm(v)
        return u, v
    end

    cuts = PolygonalSurface[]
    for (fno, pos) in enumerate(frac_positions)
        # Well tangent = fracture normal (exactly perpendicular to well)
        n_hat = frac_tangents[fno]

        # Build local fracture-plane axes
        u0, v0 = fracture_plane_basis(n_hat)

        # Apply additional rotation around the z axis by α.
        α = rotation_angles[fno]
        if α != 0.0
            ca, sa = cos(α), sin(α)
            M = [
                ca -sa 0.0;
                sa  ca 0.0;
                0.0 0.0 1.0
            ]
            u_vec = M * u0
            v_vec = M * v0
        else
            u_vec = u0
            v_vec = v0
        end

        polygon = [
            Jutul.SVector{3, Float64}(
                pos[1] + fracture_radius * (cos(θ) * u_vec[1] + sin(θ) * v_vec[1]),
                pos[2] + fracture_radius * (cos(θ) * u_vec[2] + sin(θ) * v_vec[2]),
                pos[3] + fracture_radius * (cos(θ) * u_vec[3] + sin(θ) * v_vec[3])
            ) for θ in θ_poly
        ]
        push!(cuts, PolygonalSurface([polygon]))
    end

    msh, info = cut_mesh(msh, cuts; extra_out = true, min_cut_fraction = 0.0)
    fracture_faces = findall(info[:face_index] .== 0)
    layers = layers[info[:cell_index]]

    info_level > 0 && @info "Generating embedded mesh"
    fracture_mesh = Jutul.EmbeddedMeshes.EmbeddedMesh(msh, fracture_faces)
    geo = tpfv_geometry(msh)

    # Map per-fracture apertures to per-cell values using cut_no from cut_mesh.
    # Intersection junction cells (beyond n_frac_regular) get the mean aperture.
    n_frac_regular = length(fracture_mesh.parent_faces)
    cut_no_regular = info[:cut_no][fracture_mesh.parent_faces]
    cell_aperture = fill(mean(aperture_per_frac), number_of_cells(fracture_mesh))
    cell_aperture[1:n_frac_regular] .= aperture_per_frac[cut_no_regular]

    # ── Matrix domain ──────────────────────────────────────────────────────────
    matrix_domain = layered_reservoir_domain(
        msh, layers,
        (
            permeability = [permeability],
            porosity = [porosity],
            rock_thermal_conductivity = [rock_thermal_conductivity],
            rock_heat_capacity = [rock_heat_capacity],
        )
    )
    # Enforce a minimum volume to prevent zero-volume cells after cutting.
    # TODO: This is a hack and should really be looked into in cut_mesh
    matrix_domain[:volumes] = max.(matrix_domain[:volumes], 1.0e-4)

    # ── Fracture domain ────────────────────────────────────────────────────────
    if ismissing(fracture_permeability)
        fracture_permeability = cell_aperture .^ 2 ./ 12
    end
    frac_domain = JutulDarcy.fracture_domain(
        fracture_mesh, matrix_domain;
        aperture = cell_aperture,
        porosity = fracture_porosity,
        permeability = fracture_permeability,
    )

    # ── Injector well (multi-branch MSW, all legs from a shared top node) ─────
    inj_connectivity = zeros(Int, length(injector_coords) + 1, 2)
    inj_connectivity[2:end, 1] .= 1
    inj_cells, inj_wcells, inj_N, _, inj_dir = Fimbul.get_well_neighborship(
        msh, injector_coords, inj_connectivity, geo; top_node = true, output_directions = true, n = 10_000
    )
    # Change to :x/:y/:z as vector directions are not supported for fractures yet
    inj_dir_sym = Vector{Symbol}(undef, length(inj_dir))
    for (i, d) in enumerate(inj_dir)
        inj_dir_sym[i] = [:x, :y, :z][last(findmax(abs.(d)))]
    end
    # TODO: This is a hack to cater for how fractures are added to wells, and
    # should be removed once this is fixed in setup_fractured_reservoir_model
    inj_dir_sym[1] = inj_dir_sym[end]
    inj_cell_centers = hcat(zeros(3), geo.cell_centroids[:, inj_cells])
    well_inj = setup_well(
        matrix_domain, inj_cells;
        name = :Injector,
        neighborship = inj_N,
        perforation_cells_well = inj_wcells[2:end],
        well_cell_centers = inj_cell_centers,
        dir = inj_dir_sym,
        use_top_node = true,
        simple_well = false,
    )

    # ── Producer well (multi-branch MSW, all legs from a shared top node) ─────
    prod_connectivity = zeros(Int, length(producer_coords) + 1, 2)
    prod_connectivity[2:end, 1] .= 1
    prod_cells, prod_wcells, prod_N, _, prod_dir = Fimbul.get_well_neighborship(
        msh, producer_coords, prod_connectivity, geo; top_node = true, output_directions = true, n = 10_000
    )
    prod_dir_sym = Vector{Symbol}(undef, length(prod_dir))
    for (i, d) in enumerate(prod_dir)
        prod_dir_sym[i] = [:x, :y, :z][last(findmax(abs.(d)))]
    end
    # TODO: This is a hack to cater for how fractures are added to wells, and
    # should be removed once this is fixed in setup_fractured_reservoir_model
    prod_dir_sym[1] = prod_dir_sym[end]
    prod_cell_centers = hcat(zeros(3), geo.cell_centroids[:, prod_cells])
    well_prod = setup_well(
        matrix_domain, prod_cells;
        name = :Producer,
        neighborship = prod_N,
        perforation_cells_well = prod_wcells[2:end],
        well_cell_centers = prod_cell_centers,
        dir = prod_dir_sym,
        use_top_node = true,
        simple_well = false,
    )

    wells = [well_inj, well_prod]

    # ── DFM model ─────────────────────────────────────────────────────────────
    info_level > 0 && @info "Setting up DFM model"
    model = JutulDarcy.setup_fractured_reservoir_model(
        matrix_domain, frac_domain, :geothermal;
        wells = wells, block_backend = true,
        model_args...
    )

    for (well_name, well_model) in get_model_wells(model; data_domain = true)
        adjust_well_indices!(well_model, well_name, true)
    end

    bc, p, T = set_dirichlet_bcs(model; pressure_surface = 10atm, output_state = false)
    z_res = geo.cell_centroids[3, :]
    z_min = minimum(z_res)
    state0 = setup_reservoir_state(model; Pressure = p(0.0), Temperature = T(0.0))
    state0[:Reservoir][:Pressure] .= p(z_res)
    state0[:Reservoir][:Temperature] .= T(z_res)

    geo_frac = tpfv_geometry(fracture_mesh)
    z_frac = geo_frac.cell_centroids[3, :]
    state0[:Fractures][:Pressure] .= p(z_frac)
    state0[:Fractures][:Temperature] .= T(z_frac)

    z_inj = model.models[:Injector].data_domain[:cell_centroids][3, :]
    state0[:Injector][:Pressure] .= p(z_inj)
    state0[:Injector][:Temperature] .= T(z_inj)

    z_prod = model.models[:Producer].data_domain[:cell_centroids][3, :]
    state0[:Producer][:Pressure] .= p(z_prod)
    state0[:Producer][:Temperature] .= T(z_prod)

    rho = reservoir_model(model).system.rho_ref[1]
    ctrl_inj = InjectorControl(
        TotalRateTarget(rate), [1.0];
        density = rho, temperature = temperature_inj, check = false
    )
    ctrl_prod = ProducerControl(BottomHolePressureTarget(5si"atm"))
    control = Dict(:Injector => ctrl_inj, :Producer => ctrl_prod)

    forces = setup_reservoir_forces(model, control = control, bc = bc)
    dt, forces = make_schedule(
        [forces], [(1, 1), (1, 1)];
        num_years = num_years, schedule_args...
    )

    input_data = Dict{Symbol, Any}(
        :injector_coords => injector_coords,
        :producer_coords => producer_coords,
        :fracture_radius => fracture_radius,
        :fracture_spacing => fracture_spacing,
        :fracture_start => md_frac_start,
        :fracture_end => md_frac_end,
        :md_fracs => md_fracs,
        :frac_positions => frac_positions,
        :frac_tangents => frac_tangents,
        :fracture_angle => fracture_angle,
        :rotation_angles => rotation_angles,
        :fracture_aperture => fracture_aperture,
        :aperture_per_frac => aperture_per_frac,
        :y_fracs => [p[2] for p in frac_positions],
        :cut_no => info[:cut_no],
    )

    info_level > 0 && @info "EGS case setup complete"

    return JutulCase(model, dt, forces; state0 = state0, input_data = input_data)
end

"""
    egs(well_coords, fracture_radius, fracture_spacing; kwargs...)

Backward-compatible dispatch: `well_coords[1]` is the injector trajectory,
`well_coords[2:end]` are the producer trajectories.
"""
function egs(well_coords::Vector{<:Matrix}, fracture_radius, fracture_spacing; kwargs...)
    return egs([well_coords[1]], well_coords[2:end], fracture_radius, fracture_spacing; kwargs...)
end

"""
    _well_fracture_energy_exchange(states, model, well_name, cut_no_frac, n_frac)

Compute the net wellbore-to-fracture thermal energy exchange for every fracture
and every timestep, using the MSW face-based energy balance.

For each fracture-connected well cell `wc`, the net wellbore energy entering
that cell equals the energy diverted to (or received from) the connected
fracture, under the quasi-steady assumption that the well-cell stored energy
changes negligibly over a timestep.

Energy flux at face `f`: `Φ(f) = TotalMassFlux(f) × H(upstream_cell)`.  
Convention: `TotalMassFlux > 0` means flow from `N[1,f]` to `N[2,f]`.

Returns an `(n_steps × n_frac)` matrix where:
- For the injector: positive entry = energy carried by cold fluid INTO the fracture.
- For the producer: negative entry = energy flowing OUT of the fracture into the
  well (negate to obtain `q_out`).
"""
function _well_fracture_energy_exchange(states, model, well_name, cut_no_frac, n_frac)
    well_domain = physical_representation(model.models[well_name].data_domain)
    haskey(well_domain.perforations, :fracture) || return zeros(length(states), n_frac)

    fc = vec(well_domain.perforations.fracture)       # fracture cell indices
    wc = vec(well_domain.perforations.self_fracture)  # well cell indices

    # Fracture number for each perforation (0 if cell is an intersection node)
    fno = [k <= length(cut_no_frac) ? cut_no_frac[k] : 0 for k in fc]

    N = well_domain.neighborship        # 2 × n_faces
    n_well_cells = well_domain.num_nodes
    n_faces = size(N, 2)

    # Pre-build cell → faces mapping with sign:
    #   sign = +1: face enters cell  (cell == N[2,f])
    #   sign = -1: face leaves cell  (cell == N[1,f])
    cell_faces = [Int[] for _ in 1:n_well_cells]
    cell_sign = [Int[] for _ in 1:n_well_cells]
    for f in 1:n_faces
        l, r = N[1, f], N[2, f]
        push!(cell_faces[l], f); push!(cell_sign[l], -1)
        push!(cell_faces[r], f); push!(cell_sign[r], +1)
    end

    n_step = length(states)
    q_mat = zeros(n_step, n_frac)

    for (sno, state) in enumerate(states)
        sw = state[well_name]
        tmf = sw[:TotalMassFlux]  # mass flux at each face [kg/s], positive = N[1]→N[2]
        H = sw[:FluidEnthalpy]  # specific enthalpy [J/kg], size (n_phases, n_cells)

        # Thermal energy flux at each face [W]: positive = from N[1] to N[2]
        Φ = Vector{Float64}(undef, n_faces)
        for f in 1:n_faces
            upstream = tmf[f] >= 0 ? N[1, f] : N[2, f]
            Φ[f] = tmf[f] * sum(H[:, upstream])
        end

        # Accumulate net wellbore energy entering each fracture-connected cell
        for (wc_i, k) in zip(wc, fno)
            k == 0 && continue
            q_net = zero(eltype(Φ))
            for (f, s) in zip(cell_faces[wc_i], cell_sign[wc_i])
                q_net += s * Φ[f]
            end
            q_mat[sno, k] += q_net
        end
    end

    return q_mat
end

"""
    get_egs_fracture_data(states, case::JutulCase)

Extract per-fracture temperature and thermal-energy data from EGS DFM
simulation results. Fracture cells are assigned to their originating fracture
plane using the `:cut_no` field stored in `case.input_data`, which is produced
by `cut_mesh` when given a vector of cuts. This is more robust than grouping by
rounded y-coordinate.

Well-fracture energy exchange is also computed from the MSW wellbore energy
balance. For each fracture, `q_in` is the thermal energy carried by the
injected fluid into the fracture and `q_out` is the thermal energy carried by
the produced fluid out of the fracture. The matrix-to-fracture heat extraction
rate (geothermal power) is then `power = dE/dt + q_out - q_in`.

Returns a `Dict` with:
- `:y`:                  y-coordinates of each fracture plane [m]
- `:Temperature`:        `(n_steps × n_frac)` matrix of mean fracture temperature [K]
- `:TotalThermalEnergy`: `(n_steps × n_frac)` matrix of total thermal energy [J]
- `:q_in`:               `(n_steps × n_frac)` matrix of injector→fracture energy flux [W]
- `:q_out`:              `(n_steps × n_frac)` matrix of fracture→producer energy flux [W]
"""
function get_egs_fracture_data(states, case::JutulCase)
    model = case.model
    cut_no_all = case.input_data[:cut_no]
    y_fracs = case.input_data[:y_fracs]

    frac_domain = model.models[:Fractures].data_domain
    frac_mesh = physical_representation(frac_domain)

    # Each regular fracture cell (1:n_regular) maps to a parent face in the cut
    # mesh. Look up which cut (fracture plane) produced that face.
    n_regular = length(frac_mesh.parent_faces)
    cut_no = cut_no_all[frac_mesh.parent_faces]

    # Full mapping from any fracture cell index → fracture plane number
    # (intersection junction cells, if any, get 0 and are ignored)
    n_total = number_of_cells(frac_mesh)
    cut_no_frac = zeros(Int, n_total)
    cut_no_frac[1:n_regular] .= cut_no

    n_frac = length(y_fracs)
    n_step = length(states)
    T_mat = zeros(n_step, n_frac)
    E_mat = zeros(n_step, n_frac)

    for (sno, state) in enumerate(states)
        # Index only regular cells; any intersection junction cells (numbered
        # after n_regular) are excluded as their volume is negligible.
        T_frac = state[:Fractures][:Temperature][1:n_regular]
        E_frac = state[:Fractures][:TotalThermalEnergy][1:n_regular]
        for fno in 1:n_frac
            ix = cut_no .== fno
            any(ix) || continue
            T_mat[sno, fno] = mean(T_frac[ix])
            E_mat[sno, fno] = sum(E_frac[ix])
        end
    end

    # q_in:  net wellbore energy entering fracture k from the injector [W]
    #        (positive = cold fluid injected into fracture)
    # q_out: net wellbore energy leaving fracture k to the producer [W]
    #        (positive = warm fluid extracted from fracture)
    #        = minus the "net entering" value for the producer cell, because
    #          the producer cell receives fluid from the fracture but sends
    #          more up the well than it receives from below.
    q_in_mat = _well_fracture_energy_exchange(states, model, :Injector, cut_no_frac, n_frac)
    q_out_mat = -_well_fracture_energy_exchange(states, model, :Producer, cut_no_frac, n_frac)

    return Dict{Symbol, Any}(
        :y => y_fracs,
        :Temperature => T_mat,
        :TotalThermalEnergy => E_mat,
        :q_in => q_in_mat,
        :q_out => q_out_mat,
    )
end

"""
    get_egs_fracture_data(states, model)

Fallback dispatch. Groups fracture cells by rounded y-coordinate.
Prefer passing the full `JutulCase` to use the exact `:cut_no` mapping.
"""
function get_egs_fracture_data(states, model)
    frac_domain = model.models[:Fractures].data_domain
    frac_mesh = physical_representation(frac_domain)
    frac_geo = tpfv_geometry(frac_mesh)
    y_all = frac_geo.cell_centroids[2, :]

    # Group fracture cells by y-position (round to nearest metre)
    y_rounded = round.(y_all; digits = 0)
    y_unique = sort(unique(y_rounded))
    n_frac = length(y_unique)
    n_step = length(states)

    T_mat = zeros(n_step, n_frac)
    E_mat = zeros(n_step, n_frac)

    for (sno, state) in enumerate(states)
        T_frac = state[:Fractures][:Temperature]
        E_frac = state[:Fractures][:TotalThermalEnergy]
        for (fno, y) in enumerate(y_unique)
            ix = y_rounded .== y
            T_mat[sno, fno] = mean(T_frac[ix])
            E_mat[sno, fno] = sum(E_frac[ix])
        end
    end

    return Dict{Symbol, Any}(
        :y => y_unique,
        :Temperature => T_mat,
        :TotalThermalEnergy => E_mat,
    )
end
