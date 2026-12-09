# One straight piece of a gauge window.
# Its strain rate contribution is: t_i / L * (v_i[end] - v_i[start])
struct GaugePiece{N, T}
    start::Int            # index of the start point in the recorded points
    stop::Int             # index of the end point in the recorded points
    t::NTuple{N, T}       # unit tangent of the piece
end

struct DASChannel{N, T}
    s::T                              # arc length of the channel
    loc::NTuple{N, T}                 # position of the channel
    pieces::Vector{GaugePiece{N, T}}  # straight pieces of the gauge window, empty → NaN
end

struct DAS{N, T, R<:NamedTuple}
    channels::Vector{DASChannel{N, T}}
    recorders::R          # (vx = FieldRecorder, vz = FieldRecorder)
    L::T                  # gauge length
    Δs::T                 # channel spacing
end

# Straight pieces of the gauge window [a, b].
# Every segment j (from channel j to channel j+1) that overlaps the window contributes its part
# inside the window. Neighbouring parts with the same direction are merged into one piece.
# The start and end point of every piece are added to `points` (arc lengths), if not there yet.
function gauge_pieces!(points::Vector{T}, S, tangents::Vector{NTuple{N, T}}, a, b, tol) where {N, T}

    # parts of the segments inside the window, from arc length starts[k] to stops[k] with direction ts[k]
    starts = T[]
    stops  = T[]
    ts     = NTuple{N, T}[]
    for j in eachindex(tangents)
        p = max(a, S[j])
        q = min(b, S[j+1])
        if q - p <= tol
            continue                                  # segment j does not overlap the window
        end
        if !isempty(ts) && maximum(abs.(tangents[j] .- ts[end])) <= sqrt(eps(T))
            stops[end] = q                            # same direction as the previous part: extend it
        else
            push!(starts, p)
            push!(stops, q)
            push!(ts, tangents[j])
        end
    end

    # pieces, pointing to their start and end point in `points`
    pieces = GaugePiece{N, T}[]
    for k in eachindex(ts)
        ids = Int[]
        for s in (starts[k], stops[k])
            i = findfirst(x -> abs(x - s) <= tol, points)
            if i === nothing # new point
                push!(points, s)
                i = length(points)
            end
            push!(ids, i)
        end
        push!(pieces, GaugePiece(ids[1], ids[2], ts[k]))
    end
    return pieces
end

function init_das(config::Config, domain::Domain{N, T}, time::SimTime) where {N, T}
    order = config["settings"]["spatial_derivative_order"]
    if N == 2
        axis   = ("x", "z")
        fields = (:vx, :vz)
    else
        axis   = ("x", "y", "z")
        fields = (:vx, :vy, :vz)
    end

    das = DAS[]
    for fiber in get(config["receivers"], "das", [])
        L = T(fiber["gauge_length"])

        # channel positions (number of channels and list lengths are checked in parse_config)
        locs = [ntuple(k -> T(fiber[axis[k]][r]), N) for r in eachindex(fiber["x"])]
        for loc in locs
            check_in_domain(loc, domain, "DAS fiber")
        end
        nch = length(locs)

        # S[c] = arc length of channel c (distance along the fiber from channel 1),
        # tangents[j] = unit vector from channel j to channel j+1
        S        = zeros(T, nch)
        tangents = Vector{NTuple{N, T}}(undef, nch - 1)
        for j in 1:nch-1
            d = locs[j+1] .- locs[j]
            ℓ = sqrt(sum(abs2, d))
            if ℓ == 0
                error("DAS fiber channels $j and $(j+1) are at the same location $(locs[j])")
            end
            tangents[j] = d ./ ℓ
            S[j+1]      = S[j] + ℓ
        end

        # channel spacing Δs = mean distance of neighbouring channels.
        # 10 % tolerance accepts measured (noisy) channel positions, but catches missing channels.
        Δs = S[end] / (nch - 1)
        for j in 1:nch-1
            ℓ = S[j+1] - S[j]
            if abs(ℓ - Δs) > Δs / 10
                error("DAS fiber channels must be equally spaced (up to 10 %): channels $j and $(j+1) are $ℓ apart, the mean channel spacing is $Δs")
            end
        end

        if !(0 < L <= S[end])
            error("DAS fiber gauge length must lie in (0, $(S[end])] (the fiber length), got $L")
        end
        tol = Δs / 1000

        # make DASChannel struct per channel
        points   = T[]
        channels = DASChannel{N, T}[]
        for c in 1:nch
            a = S[c] - L/2
            b = S[c] + L/2
            if a < -tol || b > S[end] + tol
                pieces = GaugePiece{N, T}[] # window leaves the fiber → NaN channel
            else
                pieces = gauge_pieces!(points, S, tangents, a, b, tol)
            end
            push!(channels, DASChannel(S[c], locs[c], pieces))
        end

        # physical positions
        point_locs = NTuple{N, T}[]
        for s in points
            j = clamp(searchsortedlast(S, s), 1, nch - 1)
            push!(point_locs, locs[j] .+ (s - S[j]) .* tangents[j])
        end

        # one FieldRecorder per velocity component
        recorders = map(f -> FieldRecorder(domain, f, point_locs, order, time.nt), fields)
        push!(das, DAS(channels, NamedTuple{fields}(recorders), L, Δs))
    end

    @logger :debug "Initialized $(length(das)) DAS fibers"
    return das
end

function record!(d::DAS, fields, ti, backend)
    for g in d.recorders
        record!(g, fields, ti, backend)
    end
end

# Convert the recorded velocity fields to strain-rate (for all time steps after simulation)
#   ε̇_c = Σ_pieces t_i / L * (v_i[stop] - v_i[start])
# NOTE: Channels whose gauge window leaves the fiber are NaN.
function strain_rate(d::DAS{N, T}) where {N, T}
    v  = map(g -> g.data, d.recorders)     # (vx = data, vz = data), each (npoints, nt)
    nt = size(v[1], 2)

    ε̇ = fill(T(NaN), length(d.channels), nt)
    for (c, channel) in enumerate(d.channels)
        if isempty(channel.pieces)
            continue # gauge window leaves the fiber → stays NaN
        end
        ε̇[c, :] .= 0
        for piece in channel.pieces, i in 1:N
            @views ε̇[c, :] .+= piece.t[i] / d.L .* (v[i][piece.stop, :] .- v[i][piece.start, :])
        end
    end
    return ε̇
end