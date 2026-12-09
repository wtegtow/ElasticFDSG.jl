abstract type Mechanism end

struct Force2D{T<:AbstractFloat} <: Mechanism
    a0::T; fx::T; fz::T; rho::T
end

struct Force3D{T<:AbstractFloat} <: Mechanism
    a0::T; fx::T; fy::T; fz::T; rho::T
end

# TODO: interpolate effective rho at source loc, currently nearest neighbour
function _rho_at(elastic::Elastic, domain::Domain, loc)
    c = domain.coordinates
    I = CartesianIndex(ntuple(k -> round(Int, (loc[k] - first(c[k])) / step(c[k])) + 1, length(loc)))
    return elastic.c_tensors[elastic.c_lookup[I]].rho
end

struct MTensor2D{T<:AbstractFloat} <: Mechanism
    m0::T; xx::T; xz::T; zz::T
end

struct MTensor3D{T<:AbstractFloat} <: Mechanism
    m0::T; xx::T; xy::T; xz::T; yy::T; yz::T; zz::T
end

# x = north, y = east, z = positive down
function double_couple(m0::T, strike::T, dip::T, rake::T) where {T<:AbstractFloat}
    φ, δ, λ = strike, dip, rake
    xx = -(sind(δ)*cosd(λ)*sind(2φ) + sind(2δ)*sind(λ)*sind(φ)^2)
    xy =   sind(δ)*cosd(λ)*cosd(2φ) + sind(2δ)*sind(λ)*sind(2φ)/2
    xz = -(cosd(δ)*cosd(λ)*cosd(φ)  + cosd(2δ)*sind(λ)*sind(φ))
    yy =   sind(δ)*cosd(λ)*sind(2φ) - sind(2δ)*sind(λ)*cosd(φ)^2
    yz = -(cosd(δ)*cosd(λ)*sind(φ)  - cosd(2δ)*sind(λ)*cosd(φ))
    zz =   sind(2δ)*sind(λ)
    return MTensor3D(m0, xx, xy, xz, yy, yz, zz)
end

function init_mechanism(config::Config, domain::Domain{2}, elastic::Elastic, loc)
    mech = config["source"]["mechanism"]

    if haskey(mech, "force")
        f = mech["force"]
        n = sqrt(f["fx"]^2 + f["fz"]^2)
        n > 0 || error("Force direction (fx, fz) must not be zero")
        return Force2D(f["amplitude"], f["fx"]/n, f["fz"]/n, _rho_at(elastic, domain, loc))
    
    elseif haskey(mech, "explosion")
        A = mech["explosion"]["amplitude"]
        return MTensor2D(A, one(A), zero(A), one(A))
    
    elseif haskey(mech, "double_couple")
        error("Source mechanism \"double_couple\" (strike, dip, rake) is only supported in 3D.")

    elseif haskey(mech, "moment_tensor")
        mt = mech["moment_tensor"]
        return MTensor2D(mt["seismic_moment"], mt["Mxx"], mt["Mxz"], mt["Mzz"])

    else
        error("Source mechanism $(join(keys(mech), ", ")) not implemented.")
    end
end

function init_mechanism(config::Config, domain::Domain{3}, elastic::Elastic, loc)
    mech = config["source"]["mechanism"]

    if haskey(mech, "force")
        f = mech["force"]
        n = sqrt(f["fx"]^2 + f["fy"]^2 + f["fz"]^2)
        n > 0 || error("Force direction (fx, fy, fz) must not be zero")
        return Force3D(f["amplitude"], f["fx"]/n, f["fy"]/n, f["fz"]/n, _rho_at(elastic, domain, loc))

    elseif haskey(mech, "explosion")
        A = mech["explosion"]["amplitude"]
        return MTensor3D(A, one(A), zero(A), zero(A), one(A), zero(A), one(A))   

    elseif haskey(mech, "double_couple")
        dc = mech["double_couple"]
        return double_couple(dc["seismic_moment"], dc["strike"], dc["dip"], dc["rake"])

    elseif haskey(mech, "moment_tensor")
        mt = mech["moment_tensor"]
        return MTensor3D(mt["seismic_moment"],
                         mt["Mxx"], mt["Mxy"], mt["Mxz"],
                         mt["Myy"], mt["Myz"], mt["Mzz"])
    else
        error("Source mechanism $(join(keys(mech), ", ")) not implemented.")
    end
end