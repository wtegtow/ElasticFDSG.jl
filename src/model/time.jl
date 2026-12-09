# safety buffer (theoretical value = 1.0)
const COURANT_MARGIN = 0.85

struct SimTime{T<:AbstractFloat}
    t_full::Vector{T}   # stresses
    t_half::Vector{T}   # velocities
    dt::T
    nt::Int
end

function init_time(config::Config, domain::Domain, elastic::Elastic)
    fp   = config["settings"]["precision"]
    tcfg = config["time"]

    t0   = tcfg["start"]
    tend = tcfg["end"]
    if t0 >= tend
        error("Time \"start\" ($t0) must be smaller than \"end\" ($tend)")
    end
    dt   = tcfg["timestep"]
    
    c_fd        = diff_coeff(config["settings"]["spatial_derivative_order"])
    courant_max = COURANT_MARGIN / sum(abs, c_fd)
    spacings    = domain.spacings
    dt_stable   = fp(courant_max / (elastic.vmax * sqrt(sum(1/d^2 for d in spacings))))

    if dt > dt_stable
        @logger :warn "Given Δt=$dt does not satisfy the CFL criterion. Δt changed to $dt_stable."
        dt = dt_stable
    end
    t_full = collect(fp, t0:dt:tend+(0.51*dt))
    return SimTime{fp}(t_full, t_full .+ dt/2, dt, length(t_full))
end