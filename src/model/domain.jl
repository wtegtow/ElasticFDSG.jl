function _axis_names(N::Int)
    return N == 2 ? ("x", "z") : ("x", "y", "z")
end

function _coord_vecs(vm::VelocityModel2D, fp)
    return (fp.(vm.X[:, 1]), fp.(vm.Z[1, :]))
end

function _coord_vecs(vm::VelocityModel3D, fp)
    return (fp.(vm.X[:, 1, 1]), fp.(vm.Y[1, :, 1]), fp.(vm.Z[1, 1, :]))
end

function _expand_coords(inner, pad_s, pad_e, d)
    return LinRange(
        inner[begin] - pad_s * d, 
        inner[end] + pad_e * d, 
        length(inner) + pad_s + pad_e
    )
end

function _inner_ids(inner, expanded)
    return [argmin(abs.(v .- expanded)) for v in inner]
end

# Indices of the PML nodes along one axis. Node i of a staggered field sits at x_i - h/2 (stagger.jl),
# so at the end the range is shifted by one index: it ends with the outermost staggered node n-N+1.
function _pml_ranges(abs_s, abs_e, N, nlayer, id_end)
    r = UnitRange{Int}[]
    abs_s && push!(r, (N+1):(N+nlayer))
    abs_e && push!(r, (id_end+2):(id_end+nlayer+1))
    return r
end

# pml_lookup[idx] = running index of the PML node idx, 0 means outside the PML.
function _pml_lookup(shape::NTuple{N, Int}, pml_ranges::NTuple{N, Vector{UnitRange{Int}}}) where {N}
    pml_lookup = zeros(UInt32, shape)
    pml_index  = 1
    for idx in CartesianIndices(shape)
        if any(k -> any(r -> idx[k] in r, pml_ranges[k]), 1:N)
            pml_lookup[idx] = pml_index
            pml_index += 1
        end
    end
    return pml_lookup
end

struct Domain{N, T1<:AbstractFloat, T2<:AbstractVector{T1}, T3<:AbstractArray{UInt32, N}}
    shape::NTuple{N, Int}
    spacings::NTuple{N, T1}
    coordinates::NTuple{N, T2}
    inner_ids::NTuple{N, Vector{Int}}
    pml_lookup::T3
end

function init_domain(config::Config, velmod::VelocityModel)::Domain

    N          = config["settings"]["dimension"]
    boundaries = config["boundaries"]
    nlayer_pml = boundaries["pml_layer"]
    order_N    = config["settings"]["spatial_derivative_order"]
    fp         = config["settings"]["precision"]

    inner_vecs = _coord_vecs(velmod, fp)
    axis = _axis_names(N)

    spacings = map(v -> abs(v[2] - v[1]), inner_vecs)
    abs_s    = map(k -> get(boundaries, k * "start", "none") == "absorbing", axis)
    abs_e    = map(k -> get(boundaries, k * "end",   "none") == "absorbing", axis)
    pad_s    = map(a -> a ? nlayer_pml + order_N : order_N, abs_s)
    pad_e    = map(a -> a ? nlayer_pml + order_N : order_N, abs_e)

    coords    = map(_expand_coords, inner_vecs, pad_s, pad_e, spacings)
    shape     = map(length, coords)
    inner_ids = map(_inner_ids, inner_vecs, coords)

    pml_ranges = map((as, ae, iid) -> _pml_ranges(as, ae, order_N, nlayer_pml, iid[end]),
                     abs_s, abs_e, inner_ids)

    pml_lookup = _pml_lookup(Tuple(shape), pml_ranges)

    domain = Domain(Tuple(shape), spacings, coords, inner_ids, pml_lookup)
    @logger :debug "Initialized domain"
    return domain
end;

# Throws an error if `loc` lies outside the physical domain
function check_in_domain(loc, domain::Domain{N}, kind::AbstractString) where {N}
    axis = _axis_names(N)
    for k in 1:N
        c   = domain.coordinates[k]
        lo  = c[first(domain.inner_ids[k])]
        hi  = c[last(domain.inner_ids[k])]
        tol = domain.spacings[k] / 100   # rounding guards
        if !(lo - tol <= loc[k] <= hi + tol)
            lo_r = round(lo; digits=3)
            hi_r = round(hi; digits=3)
            error("$kind at $loc is outside the physical domain: $(axis[k]) must lie in [$lo_r, $hi_r]")
        end
    end
    return nothing
end