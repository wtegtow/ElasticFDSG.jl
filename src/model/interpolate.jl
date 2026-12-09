@inline function lagrange4(x::T) where {T}
    return (
        -(x-1)*(x-2)*(x-3)/6,  
        x*(x-2)*(x-3)/2,
        -x*(x-1)*(x-3)/2,
        x*(x-1)*(x-2)/6
    )
end

# Cubic Lagrange stencil of `field` at the physical location `loc`.
# Returns 4^N grid indices with corresponding weights:  value = Σ weights[n] * field[ids[n]]
# NOTE: stencil is shifted inside domain for a boundary node.
function interp_stencil(domain::Domain{N, T}, field::Symbol, loc, order::Int) where {N, T}
    offset = getproperty(stagger(domain), field)
    lo, hi = grid_bounds(offset, domain, order)

    # per axis: first stencil node i1 and 4 1D weights
    i1 = zeros(Int, N)
    w1 = Vector{NTuple{4, T}}(undef, N)
    for k in 1:N
        c = domain.coordinates[k]
        ξ = (T(loc[k]) - first(c)) / step(c) - T(offset[k]) + 1 # index on the staggered grid
        lo[k] - 0.01 <= ξ <= hi[k] + 0.01 || throw(DomainError(loc, "$field: location outside the updated grid along axis $k."))
        i1[k] = clamp(floor(Int, ξ) - 1, lo[k], hi[k] - 3)
        w1[k] = lagrange4(ξ - i1[k])
    end

    # tensor product over 4^N stencil nodes
    nodes   = CartesianIndices(ntuple(_ -> 0:3, N))
    ids     = [CartesianIndex(Tuple(i1) .+ Tuple(J)) for J in nodes]
    weights = [prod(w1[k][J[k] + 1] for k in 1:N) for J in nodes]
    return vec(ids), vec(weights)
end