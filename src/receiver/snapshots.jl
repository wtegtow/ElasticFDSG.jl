#=

Snapshots store fields at given time steps on the nodes of the velocity model.

    VolumeSnapshot:  the whole physical domain (2D: area, 3D: volume)
    PlaneSnapshot:   one plane at a fixed coordinate (3D only), e.g. z = 1000

The fields live on the padded grid, and most of them are staggered:
along axis k, node i of a field sits at

    x = first(c) + (i - 1 + offset) * step(c),  c = domain.coordinates[k], offset = 0 or -0.5

so a coordinate x has the grid index  ξ = (x - first(c)) / step(c) - offset + 1.

Cubic Lagrange interpolation along one axis uses the 4 nodes i0, …, i0+3 around ξ:

    f(x) ≈ Σ_n w[n] * f[i0 + n - 1],    n = 1..4,    w = lagrange4(ξ - i0)

In 2D/3D the weights are products of the 1D weights of every axis:

    f(x_a, z_b) ≈ Σ_n Σ_m wx[n, a] * wz[m, b] * f[i0x[a] + n - 1, i0z[b] + m - 1]

The x-weights only depend on x_a, the z-weights only on z_b. The output nodes form a regular grid
(all x_a combined with all z_b), so per axis we store i0 and w once for every output coordinate.

Fields that are not staggered along an axis sit on the velocity model nodes: there w = (0, 1, 0, 0).

=#

abstract type Snapshot end

# Snapshot of the whole physical domain: the output nodes are all velocity model nodes.
mutable struct VolumeSnapshot{T<:AbstractFloat, N} <: Snapshot
    tids::Vector{Int}             # time step indices of the snapshots (stresses at t_full[tids], velocities at t_half[tids])
    coords::NTuple{N, Vector{T}}  # output coordinates per axis (= velocity model coordinates)
    i0::NamedTuple                # i0[f][k][j]:   first stencil node of field f for output coordinate j along axis k
    w::NamedTuple                 # w[f][k][n, j]: weight of stencil node i0 + n - 1
    data::NamedTuple              # data[f][..., n]: field f at time step tids[n], (nx, nz, nt) or (nx, ny, nz, nt)
end

# Snapshot of one plane: as VolumeSnapshot, but along the plane axis only the one output coordinate pos.
mutable struct PlaneSnapshot{T<:AbstractFloat, N} <: Snapshot
    axis::Symbol                  # plane normal axis: :x, :y or :z
    pos::T                        # plane coordinate along `axis`
    tids::Vector{Int}
    coords::NTuple{N, Vector{T}}  # output coordinates per axis, [pos] along `axis`
    i0::NamedTuple
    w::NamedTuple
    data::NamedTuple              # data[f][:, :, n]: field f at time step tids[n], without the plane axis, e.g. (nx, ny, nt) for :z
end

# 1D cubic Lagrange stencil along one axis, for every output coordinate xs[j]:
#   f(xs[j]) ≈ Σ_n w[n, j] * f[i0[j] + n - 1]
# c: grid coordinates of the axis, offset: stagger of the field along the axis,
# lo, hi: first and last grid index the solver updates (at the boundary the stencil is shifted inside)
function axis_stencil(xs, c, offset, lo, hi)
    T  = eltype(c)
    i0 = zeros(Int, length(xs))
    w  = zeros(T, 4, length(xs))
    for j in eachindex(xs)
        ξ        = (xs[j] - first(c)) / step(c) - T(offset) + 1  # fractional grid index of xs[j]
        i0[j]    = clamp(floor(Int, ξ) - 1, lo, hi - 3)          # stencil nodes i0, …, i0+3 around ξ
        w[:, j] .= lagrange4(ξ - i0[j])
    end
    return i0, w
end

# Stencils of every field along every axis at the output coordinates:
#   i0[f] = (i0x, i0z), w[f] = (wx, wz)   (3D: with y)
function snapshot_stencils(domain::Domain{N}, fields, coords, order) where {N}
    i0 = []
    w  = []
    for f in fields
        grid   = f in (:sxx, :syy, :szz) ? :normal : f  # the normal stresses share one grid
        offset = getproperty(stagger(domain), grid)
        lo, hi = grid_bounds(offset, domain, order)

        i0_f = []
        w_f  = []
        for k in 1:N
            i0_k, w_k = axis_stencil(coords[k], domain.coordinates[k], offset[k], lo[k], hi[k])
            push!(i0_f, i0_k)
            push!(w_f, w_k)
        end
        push!(i0, Tuple(i0_f))
        push!(w, Tuple(w_f))
    end
    return NamedTuple{fields}(Tuple(i0)), NamedTuple{fields}(Tuple(w))
end

function init_snapshots(config::Config, domain::Domain{N, T}, time::SimTime) where {N, T}
    order = config["settings"]["spatial_derivative_order"]
    axis  = _axis_names(N)
    if N == 2
        valid = fieldnames(Fields2D)
    else
        valid = fieldnames(Fields3D)
    end

    # coordinates of the velocity model nodes per axis (the padded grid without PML and ghost nodes)
    model_coords = [domain.coordinates[k][domain.inner_ids[k]] for k in 1:N]

    snapshots = Snapshot[]
    for s in get(config["receivers"], "snapshots", [])

        # fields to store, e.g. (:vx, :vz)
        fields = Tuple(Symbol.(s["fields"]))
        for f in fields
            if !(f in valid)
                error("Invalid snapshot field \"$f\", valid fields are $valid")
            end
        end
        if isempty(fields) || !allunique(fields)
            error("Snapshot fields must be unique and not empty, got $fields")
        end

        # time steps nearest to the requested times
        tids = Int[]
        for t in s["times"]
            if !(first(time.t_full) - time.dt/2 <= t <= last(time.t_full) + time.dt/2 )
                error("Snapshot time $t is outside the simulated time [$(first(time.t_full)), $(last(time.t_full))]")
            end
            push!(tids, argmin(abs.(time.t_full .- t)))
        end
        tids = sort(unique(tids))
        if isempty(tids)
            error("Snapshot needs at least one time, got empty \"times\"")
        end
        nt = length(tids)

        # whole physical domain: output on all velocity model nodes
        if s["region"] == "full"
            coords = model_coords
            i0, w  = snapshot_stencils(domain, fields, coords, order)

            dims = length.(coords)                          # (nx, nz) or (nx, ny, nz)
            data = map(f -> zeros(T, dims..., nt), fields)
            data = NamedTuple{fields}(data)

            push!(snapshots, VolumeSnapshot(tids, Tuple(coords), i0, w, data))
            continue
        end

        # planes: one PlaneSnapshot for every coordinate p in s["planes"][a], e.g. s["planes"]["z"] = [1000.0]
        for (k, a) in enumerate(axis)
            for p in get(s["planes"], a, [])

                lo  = first(model_coords[k])
                hi  = last(model_coords[k])
                tol = domain.spacings[k] / 100                   # rounding of the coordinates
                if !(lo - tol <= p <= hi + tol)
                    error("Snapshot plane $a = $p is outside the physical domain: $a must lie in [$lo, $hi]")
                end

                # output on the velocity model nodes along the other axes, along axis k only at p
                coords    = copy(model_coords)
                coords[k] = [p]
                i0, w     = snapshot_stencils(domain, fields, coords, order)

                dims = [length(coords[j]) for j in 1:N if j != k]  # e.g. (nx, ny) for a z-plane
                data = map(f -> zeros(T, dims..., nt), fields)
                data = NamedTuple{fields}(data)

                push!(snapshots, PlaneSnapshot(Symbol(a), p, tids, Tuple(coords), i0, w, data))
            end
        end
    end

    nbytes = 0
    for s in snapshots, A in s.data
        nbytes += sizeof(A)
    end
    @logger :debug "Initialized $(length(snapshots)) snapshots ($(round(nbytes / 1e6; digits=1)) MB on the host)"
    return snapshots
end

# out[a, b] = Σ_n Σ_m wx[n, a] * wz[m, b] * field[i0x[a] + n - 1, i0z[b] + m - 1]
@kernel inbounds=true function _snapshot_2d!(out, field, i0x, wx, i0z, wz)
    a, b = @index(Global, NTuple)
    acc = zero(eltype(out))
    for m in 1:4, n in 1:4
        acc += wx[n, a] * wz[m, b] * field[i0x[a] + n - 1, i0z[b] + m - 1]
    end
    out[a, b] = acc
end

# out[a, b, c] = Σ_n Σ_m Σ_l wx[n, a] * wy[m, b] * wz[l, c] * field[i0x[a] + n - 1, i0y[b] + m - 1, i0z[c] + l - 1]
@kernel inbounds=true function _snapshot_3d!(out, field, i0x, wx, i0y, wy, i0z, wz)
    a, b, c = @index(Global, NTuple)
    acc = zero(eltype(out))
    for l in 1:4, m in 1:4, n in 1:4
        acc += wx[n, a] * wy[m, b] * wz[l, c] * field[i0x[a] + n - 1, i0y[b] + m - 1, i0z[c] + l - 1]
    end
    out[a, b, c] = acc
end

function record!(s::Snapshot, fields::Fields, ti, backend)
    n = findfirst(==(ti), s.tids)  # snapshot number of time step ti, nothing if ti is no snapshot time step
    if n === nothing
        return
    end

    for f in keys(s.data)
        field = getproperty(fields, f)
        i0    = s.i0[f]
        w     = s.w[f]

        # interpolate onto the output nodes, on the device
        dims = length.(s.coords)  # (nx, nz), (nx, ny, nz), or e.g. (nx, ny, 1) for a z-plane
        out  = similar(field, dims)
        if ndims(out) == 2
            _snapshot_2d!(backend)(out, field, i0[1], w[1], i0[2], w[2]; ndrange=dims)
        else
            _snapshot_3d!(backend)(out, field, i0[1], w[1], i0[2], w[2], i0[3], w[3]; ndrange=dims)
        end
        KernelAbstractions.synchronize(backend)

        # copy to the host, a plane drops its axis: e.g. (nx, ny, 1) → (nx, ny)
        host = Array(out)
        if s isa PlaneSnapshot
            k    = findfirst(==(String(s.axis)), _axis_names(3))
            host = dropdims(host; dims=k)
        end

        # store as snapshot n
        if ndims(host) == 2
            s.data[f][:, :, n] .= host
        else
            s.data[f][:, :, :, n] .= host
        end
    end
end
