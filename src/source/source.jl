# NOTE: wavelets computed with dominant frequency != minimum wavelength of fmax. 
# So pts_per_lambda is a bit larger than the recommended value (10 in 3D).
_min_pts_per_lambda(::Domain{2}) = 8
_min_pts_per_lambda(::Domain{3}) = 12
function _check_dispersion(domain::Domain, elastic::Elastic, fdom)
    dh_safe = elastic.vmin / fdom / _min_pts_per_lambda(domain)
    dh_max  = maximum(domain.spacings)
    dh_max > dh_safe && @logger :warn "Grid may be too coarse and cause dispersion. Safe Δh ≤ $(round(dh_safe, digits=2)), current Δh = $dh_max."
end

# Source
#    ├── loc        requested position
#    ├── ids        stencil nodes per source field, e.g. (normal = ids, sxz = ids)
#    ├── weights    corresponding stencil weights,  e.g. (normal = weights, sxz = weights)
#    ├── Mechanism  (see mechanism.jl)
#    └── Wavelet    (see wavelet.jl)
# Amplitude and time dependence are factorized, e.g. m0 * Mij * stf_d1[ti]
struct Source{N, T1<:AbstractFloat, T2<:NamedTuple, T3<:NamedTuple, T4<:Mechanism}
    loc::NTuple{N, T1}
    ids::T2
    weights::T3
    mechanism::T4
    wavelet::Wavelet{T1}
end

function init_source(config::Config, domain::Domain{N}, elastic::Elastic, time::SimTime) where {N}
    order = config["settings"]["spatial_derivative_order"]
    loc   = map(a -> config["source"]["location"][a], _axis_names(N))
    check_in_domain(loc, domain, "Source")

    # select required fields for source type
    mechanism = init_mechanism(config, domain, elastic, loc)
    if mechanism isa Force2D
        grids = (:vx, :vz)
    elseif mechanism isa Force3D
        grids = (:vx, :vy, :vz)
    elseif mechanism isa MTensor2D
        grids = (:normal, :sxz)
    elseif mechanism isa MTensor3D
        grids = (:normal, :sxy, :sxz, :syz)
    end

    ids     = []
    weights = []
    for g in grids
        i, w = interp_stencil(domain, g, loc, order)
        push!(ids, i)
        push!(weights, w)
    end
    ids     = NamedTuple{grids}(Tuple(ids))
    weights = NamedTuple{grids}(Tuple(weights))

    wavelet = init_wavelet(config, time)
    _check_dispersion(domain, elastic, wavelet.fdom)

    source = Source(loc, ids, weights, mechanism, wavelet)

    @logger :debug "Initialized source at $loc"
    return source
end