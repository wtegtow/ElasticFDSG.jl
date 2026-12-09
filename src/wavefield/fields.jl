abstract type Fields end

struct Fields2D{T<:AbstractArray} <: Fields
    vx::T;  vz::T
    sxx::T; sxz::T; szz::T
end

struct Fields3D{T<:AbstractArray} <: Fields
    vx::T;  vy::T;  vz::T
    sxx::T; sxy::T; sxz::T
    syy::T; syz::T; szz::T
end

function init_fields(config::Config, domain::Domain{2})
    fp = config["settings"]["precision"]
    z  = () -> zeros(fp, domain.shape)
    fields = Fields2D(z(), z(), z(), z(), z())
    @logger :debug "Initialized fields"
    return fields
end

function init_fields(config::Config, domain::Domain{3})
    fp = config["settings"]["precision"]
    z  = () -> zeros(fp, domain.shape)
    fields = Fields3D(z(), z(), z(), z(), z(), z(), z(), z(), z())
    @logger :debug "Initialized fields"
    return fields
end
