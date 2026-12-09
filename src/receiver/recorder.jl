#=

FieldRecorder are used to sample a field at many locations.
Every measure is a weighted sum of grid values (see interpolate.jl).
Point sensors and DAS both record through FieldRecorders.

NOTE: During the time loop the fields live on the device (GPU).
Reading them from the host would need a host transfer or scalar indexing in every time step, which is very slow.
The `record_kernel!` is used to read all receivers of one field directly on the device.

=#

# data[r, ti] = Σ_n weights[n, r] * field[ids[n, r]]
struct FieldRecorder{T1, T2<:AbstractMatrix, T3<:AbstractMatrix, T4<:AbstractMatrix}
    field::Symbol           # :vx, :sxx, ...  (which array of `fields`)
    locs::Vector{T1}        # receiver positions (NTuple)
    ids::T2                 # (4^N, nrec)  CartesianIndex, column r = receiver r
    weights::T3             # (4^N, nrec)
    data::T4                # (nrec, nt)
end

function FieldRecorder(domain::Domain{N, T}, field, locs, order, nt) where {N, T}
    grid     = field in (:sxx, :syy, :szz) ? :normal : field
    stencils = [interp_stencil(domain, grid, loc, order) for loc in locs]
    ids      = reduce(hcat, first.(stencils))
    weights  = reduce(hcat, last.(stencils))
    return FieldRecorder(field, locs, ids, weights, zeros(T, length(locs), nt))
end

@kernel function record_kernel!(data, field, ids, weights, ti)
    r = @index(Global)  # receiver r
    acc = zero(eltype(data))
    for n in axes(ids, 1)
        acc += weights[n, r] * field[ids[n, r]]
    end
    data[r, ti] = acc
end

function record!(g::FieldRecorder, fields::Fields, ti, backend)
    field = getproperty(fields, g.field)
    record_kernel!(backend)(g.data, field, g.ids, g.weights, ti; ndrange=length(g.locs))
end