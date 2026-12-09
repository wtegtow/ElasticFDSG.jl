abstract type Stiffness end

struct Stiffness2D{T<:AbstractFloat} <: Stiffness
    c11::T
    c13::T
    c33::T
    c44::T
    rho::T
    function Stiffness2D(vm::VelocityModel2D, I::CartesianIndex{2}, ::Type{T}) where {T<:AbstractFloat}
        vp, vs, rho = T(vm.vp[I]),  T(vm.vs[I]), T(vm.rho[I])
        eps, del    = T(vm.eps[I]), T(vm.del[I])

        c33 = rho * vp^2
        c44 = rho * vs^2
        c11 = c33 * (2*eps + 1)
        c13 = sqrt(2*c33*(c33-c44)*del + (c33-c44)^2) - c44
        new{T}(c11,c13,c33,c44,rho)
    end 
end

function _check_cpml_stability(c::Vector{<:Stiffness2D})
    # Bécache 2003 stability conditions for (X,Z)-plane
    @inbounds for s in c
        # f64 required here to prevent "catastrophic cancellation"
        # see https://en.wikipedia.org/wiki/Catastrophic_cancellation
        c11_ = Float64(s.c11) 
        c13_ = Float64(s.c13)
        c33_ = Float64(s.c33)
        c44_ = Float64(s.c44)

        s1 = ((c13_ + c44_)^2 - c11_ * (c33_ - c44_)) *
             ((c13_ + c44_)^2 + c44_ * (c33_ - c44_))
        s2 = (c13_ + 2*c44_)^2 - c11_ * c33_
        s3 = (c13_ + c44_)^2 - c11_ * c33_ - c44_^2

        # TODO: These checks can false trigger due to floating point arithmeic. This needs some tolerance.
        if s1 > 0 || s2 > 0 || s3 > 0
            @logger :warn "Stiffness tensor (may) violates C-PML stability at some grid points."
            return 
        end
    end
    @logger :debug "Stiffness tensor does not violates C-PML stability"
    return 
end

struct Stiffness3D{T<:AbstractFloat} <: Stiffness
    c11::T
    c12::T
    c13::T
    c22::T
    c23::T
    c33::T
    c44::T
    c55::T
    c66::T
    rho::T
    function Stiffness3D(vm::VelocityModel3D, I::CartesianIndex{3}, ::Type{T}) where {T<:AbstractFloat}
        vp, vs, rho = T(vm.vp[I]), T(vm.vs[I]), T(vm.rho[I])
        eps1, eps2  = T(vm.eps1[I]), T(vm.eps2[I])
        gam1, gam2  = T(vm.gam1[I]), T(vm.gam2[I])
        del1, del2, del3 = T(vm.del1[I]), T(vm.del2[I]), T(vm.del3[I])

        c33 = vp^2 * rho
        c55 = vs^2 * rho
        c11 = (2*eps2 + 1) * c33
        c22 = (2*eps1 + 1) * c33
        c66 = (2*gam1 + 1) * c55
        c44 = c66 / (1 + 2*gam2)
        c13 = sqrt(2*c33*(c33-c55)*del2 + (c33-c55)^2) - c55
        c23 = sqrt(2*c33*(c33-c44)*del1 + (c33-c44)^2) - c44
        c12 = sqrt(2*c11*(c11-c66)*del3 + (c11-c66)^2) - c66
        new{T}(c11, c12, c13, c22, c23, c33, c44, c55, c66, rho)
    end
end

function _check_cpml_stability(c::Vector{<:Stiffness3D})
    # Bécache 2003 stability conditions, all three propagation planes.
    @inbounds for s in c
        # f64 required here to prevent "catastrophic cancellation"
        # see https://en.wikipedia.org/wiki/Catastrophic_cancellation
        c11_ = Float64(s.c11)
        c12_ = Float64(s.c12)
        c13_ = Float64(s.c13)
        c22_ = Float64(s.c22)
        c23_ = Float64(s.c23)
        c33_ = Float64(s.c33)
        c44_ = Float64(s.c44)
        c55_ = Float64(s.c55)
        c66_ = Float64(s.c66)
        # XZ plane
        xz1 = ((c13_ + c55_)^2 - c11_ * (c33_ - c55_)) *
              ((c13_ + c55_)^2 + c55_ * (c33_ - c55_))
        xz2 = (c13_ + 2*c55_)^2 - c11_ * c33_
        xz3 = (c13_ + c55_)^2 - c11_ * c33_ - c55_^2
        # XY plane
        xy1 = ((c12_ + c66_)^2 - c11_ * (c22_ - c66_)) *
              ((c12_ + c66_)^2 + c66_ * (c22_ - c66_))
        xy2 = (c12_ + 2*c66_)^2 - c11_ * c22_
        xy3 = (c12_ + c66_)^2 - c11_ * c22_ - c66_^2
        # YZ plane
        yz1 = ((c23_ + c44_)^2 - c22_ * (c33_ - c44_)) *
              ((c23_ + c44_)^2 + c44_ * (c33_ - c44_))
        yz2 = (c23_ + 2*c44_)^2 - c22_ * c33_
        yz3 = (c23_ + c44_)^2 - c22_ * c33_ - c44_^2

        # TODO: These checks can false trigger due to floating point arithmeic. This needs some tolerance.
        if xz1 > 0 || xz2 > 0 || xz3 > 0 ||
           xy1 > 0 || xy2 > 0 || xy3 > 0 ||
           yz1 > 0 || yz2 > 0 || yz3 > 0

            @logger :warn "Stiffness tensor (may) violates C-PML stability at some grid points."
            return 
        end
    end
    @logger :debug "Stiffness tensor does not violates C-PML stability"
    return 
end

# qP and qSV phase velocity in a symmetry plane at angle θ:
# 2ρv² = (a + s) sin²θ + (b + s) cos²θ ± sqrt(((a - s) sin²θ - (b - s) cos²θ)² + 4 (d + s)² sin²θ cos²θ)
function _plane_velocities(a, b, s, d, rho, θ)
    s2 = sin(θ)^2
    c2 = cos(θ)^2
    p  = (a + s) * s2 + (b + s) * c2
    q  = sqrt(((a - s) * s2 - (b - s) * c2)^2 + 4 * (d + s)^2 * s2 * c2)
    vqp  = sqrt((p + q) / (2 * rho))
    vqsv = sqrt(max(p - q, 0) / (2 * rho))
    return vqp, vqsv
end

function _velocity_bounds(c::Vector{<:Stiffness2D})
    tol  = 1e-4 # ignore fluids (vs ≈ 0) for vmin
    vmax = 0.0
    vmin = Inf
    for s in c, θ in range(0, π/2; length=19)
        vqp, vqsv = _plane_velocities(Float64.((s.c11, s.c33, s.c44, s.c13, s.rho))..., θ)
        vmax = max(vmax, vqp)
        vmin = min(vmin, vqp)
        if vqsv > tol
            vmin = min(vmin, vqsv)
        end
    end
    isinf(vmin) && throw(ArgumentError("No valid wave velocities found."))
    @logger :debug "vmin: $(round(vmin, digits=2)), vmax:  $(round(vmax, digits=2))"
    return vmax, vmin
end

function _velocity_bounds(c::Vector{<:Stiffness3D})
    tol  = 1e-4 # ignore fluids (vs ≈ 0) for vmin
    vmax = 0.0
    vmin = Inf
    for s in c
        planes = ((s.c11, s.c33, s.c55, s.c13),   # xz
                  (s.c22, s.c33, s.c44, s.c23),   # yz
                  (s.c11, s.c22, s.c66, s.c12))   # xy
        for (a, b, sh, d) in planes, θ in range(0, π/2; length=19)
            vqp, vqsv = _plane_velocities(Float64.((a, b, sh, d, s.rho))..., θ)
            vmax = max(vmax, vqp)
            vmin = min(vmin, vqp)
            if vqsv > tol
                vmin = min(vmin, vqsv)
            end
        end
        for cs in (s.c44, s.c55, s.c66)  # SH: extremes along the axes
            vsh = sqrt(cs / s.rho)
            if vsh > tol
                vmin = min(vmin, vsh)
            end
        end
    end
    isinf(vmin) && throw(ArgumentError("No valid wave velocities found."))
    @logger :debug "vmin: $(round(vmin, digits=2)), vmax:  $(round(vmax, digits=2))"
    return vmax, vmin
end

# Ghost nodes to the nearest inner nodes.
function _model_index(inner_ids::Vector{Int}, n::Int)
    lo, hi = inner_ids[begin], inner_ids[end]
    @assert inner_ids == lo:hi "inner domain indices must be contiguous"
    return [clamp(i, lo, hi) - lo + 1 for i in 1:n]
end

function _init_stiffness(vm::VelocityModel2D, domain::Domain{2}, ::Type{T}) where {T}

    nx, nz = domain.shape
    ix = _model_index(domain.inner_ids[1], nx)
    iz = _model_index(domain.inner_ids[2], nz)

    unique_c = Stiffness2D{T}[]
    c_id     = Dict{Stiffness2D{T}, Int}()
    c_lookup = Array{UInt32}(undef, nx, nz)

    for j in 1:nz, i in 1:nx
        c = Stiffness2D(vm, CartesianIndex(ix[i], iz[j]), T)
        c_lookup[i, j] = get!(c_id, c) do
            push!(unique_c, c)
            length(unique_c)
        end
    end

    vmax, vmin = _velocity_bounds(unique_c)
    _check_cpml_stability(unique_c)
    return unique_c, c_lookup, vmax, vmin
end

function _init_stiffness(vm::VelocityModel3D, domain::Domain{3}, ::Type{T}) where {T}

    nx, ny, nz = domain.shape
    ix = _model_index(domain.inner_ids[1], nx)
    iy = _model_index(domain.inner_ids[2], ny)
    iz = _model_index(domain.inner_ids[3], nz)

    unique_c = Stiffness3D{T}[]
    c_id     = Dict{Stiffness3D{T}, Int}()
    c_lookup = Array{UInt32}(undef, nx, ny, nz)

    for k in 1:nz, j in 1:ny, i in 1:nx
        c = Stiffness3D(vm, CartesianIndex(ix[i], iy[j], iz[k]), T)
        c_lookup[i, j, k] = get!(c_id, c) do
            push!(unique_c, c)
            length(unique_c)
        end
    end

    vmax, vmin = _velocity_bounds(unique_c)
    _check_cpml_stability(unique_c)
    return unique_c, c_lookup, vmax, vmin
end

struct Elastic{N, T1<:AbstractFloat, T2<:AbstractVector{<:Stiffness}, T3<:AbstractArray{UInt32, N}}
    c_tensors::T2         # unique tensors
    c_lookup::T3          # maps each grid point to an index in c_tensors
    vmax::T1
    vmin::T1
end

function init_elastic(config::Config, velmod::VelocityModel, domain::Domain)
    fp = config["settings"]["precision"]
    c_tensors, c_lookup, vmax, vmin = _init_stiffness(velmod, domain, fp)
    elastic = Elastic(c_tensors, c_lookup, fp(vmax), fp(vmin))
    @logger :debug "Initialized elastic"
    return elastic
end