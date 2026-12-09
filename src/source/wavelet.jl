struct Wavelet{T<:AbstractFloat}
    fdom::T             # domiant frequency
    ts::T               # center time of wavelet 
    stf::Vector{T}      # source-time-function (nt)
    stf_d1::Vector{T}   # first time derivative of stf (nt)
end

function ricker(t::AbstractVector{T}, ts::T, fdom::T) where {T<:AbstractFloat}
    a = (π * fdom)^2
    wavelet = @. (1 - 2a * (t - ts)^2) * exp(-a * (t - ts)^2)
    return wavelet
end

function gauss1d(t::AbstractVector{T}, ts::T, fdom::T) where {T<:AbstractFloat}
    a = (π * fdom)^2
    wavelet = @. -2a * (t - ts) * exp(-a * (t - ts)^2)
    return wavelet
end

function init_wavelet(config::Config, simtime::SimTime)::Wavelet

    wavelet_type = config["source"]["wavelet_type"]
    fdom = config["source"]["dominant_frequency"]
    ts = config["source"]["wavelet_center"]

    if ts < (1.25 / fdom)
        @logger :warn "Wavelet is not fully included in the source-time function (ts < 1.25/fdom). This may cause numerical artefacts."
    end

    if lowercase(wavelet_type) == "ricker"
        wavelet = ricker
    elseif lowercase(wavelet_type) == "gauss1d"
        wavelet = gauss1d
    # register new wavelet types here

    else
        error("Unsupported wavelet type: $wavelet_type")
    end

    t, dt  = simtime.t_full, simtime.dt
    stf    = wavelet(t, ts, fdom)
    stf_d1 = (wavelet(t .+ dt, ts, fdom) .- stf) ./ dt   # centered at t_half

    amax = maximum(abs.(stf))
    stf    ./= amax
    stf_d1 ./= amax

    return Wavelet(fdom, ts, stf, stf_d1)
end
