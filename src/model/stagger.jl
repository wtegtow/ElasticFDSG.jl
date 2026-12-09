#=
Staggered grid after Virieux (1986).

The normal stresses sit on full-integer grid points, i.e., velocity model coordinates.
Every other field is shifted by -1/2 node along the axes it is staggered in, e.g. vx at (i-1/2, j, k) and sxz at (i-1/2, j, k-1/2).

Along axis k, node i of a field sits at position x:
    x = first(c) + (i - 1 + offset[k]) * step(c),   c = domain.coordinates[k]

=#

const STAGGER_2D = (
    vx     = (-0.5,  0.0),
    vz     = ( 0.0, -0.5),
    normal = ( 0.0,  0.0),   # sxx, szz
    sxz    = (-0.5, -0.5),
)

const STAGGER_3D = (
    vx     = (-0.5,  0.0,  0.0),
    vy     = ( 0.0, -0.5,  0.0),
    vz     = ( 0.0,  0.0, -0.5),
    normal = ( 0.0,  0.0,  0.0),   # sxx, syy, szz
    sxy    = (-0.5, -0.5,  0.0),
    sxz    = (-0.5,  0.0, -0.5),
    syz    = ( 0.0, -0.5, -0.5),
)

stagger(::Domain{2}) = STAGGER_2D
stagger(::Domain{3}) = STAGGER_3D

# the half-node offset along axis k
function half_offset(S::NamedTuple, k::Int)
    offs = unique(o[k] for o in S if o[k] != 0)
    return only(offs)
end

# Index range lo : hi of the grid
#   offset  0:     N+1 : n-N       all nodes with N ghost nodes on either side
#   offset -1/2:   N+1 : n-N+1     one node more on each side
function grid_bounds(offset, domain::Domain{D}, N) where {D}
    s  = map(o -> o == 0 ? 0 : 1, offset) # 1 along a staggered axes
    lo = ntuple(k -> N + 1, D)
    hi = ntuple(k -> domain.shape[k] - N + s[k], D)
    return lo, hi
end
