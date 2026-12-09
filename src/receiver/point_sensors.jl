# One FieldRecorder per field, e.g. (vx = FieldRecorder, sxx = FieldRecorder)
struct PointSensor{T<:NamedTuple}
    recorders::T
end

function init_point_sensors(config::Config, domain::Domain{N, T}, time::SimTime) where {N, T}
    order = config["settings"]["spatial_derivative_order"]
    if N == 2
        axis  = ("x", "z")
        valid = fieldnames(Fields2D)
    else
        axis  = ("x", "y", "z")
        valid = fieldnames(Fields3D)
    end

    sensors = PointSensor[]
    for p in get(config["receivers"], "point_sensors", [])

        # fields to record, e.g. (:vx, :sxx)
        fields = Tuple(Symbol.(p["fields"]))
        for f in fields
            if !(f in valid)
                error("Invalid point sensor field \"$f\", valid fields are $valid")
            end
        end
        if !allunique(fields)
            error("Point sensor fields must be unique, got $fields")
        end

        # sensor positions, e.g. [(x1, z1), (x2, z2), ...]
        locs = [ntuple(k -> T(p[axis[k]][r]), N) for r in eachindex(p["x"])]
        for loc in locs
            check_in_domain(loc, domain, "Point sensor")
        end

        # one FieldRecorder per field, e.g. (vx = FieldRecorder, sxx = FieldRecorder)
        recorders = map(f -> FieldRecorder(domain, f, locs, order, time.nt), fields)
        push!(sensors, PointSensor(NamedTuple{fields}(recorders)))
    end

    @logger :debug "Initialized $(length(sensors)) point sensors"
    return sensors
end

function record!(p::PointSensor, fields, ti, backend)
    for g in p.recorders
        record!(g, fields, ti, backend)
    end
end