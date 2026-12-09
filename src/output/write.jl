function write_results(fdsg::FDSG)
    path = fdsg.config["settings"]["output_file"]
    if path == "none"
        @logger :debug "No output file written (output_file = \"none\")"
        return nothing
    end

    config = fdsg.config
    domain = fdsg.domain
    time   = fdsg.time
    src    = fdsg.source
    N      = length(domain.shape)
    axis   = _axis_names(N)

    h5open(path, "w") do file

        # settings
        file["settings/dimension"]                = N
        file["settings/precision"]                = string(config["settings"]["precision"])
        file["settings/spatial_derivative_order"] = config["settings"]["spatial_derivative_order"]

        # grid: velocity model coordinates (without PML and ghost nodes)
        for k in 1:N
            file["grid/$(axis[k])"] = collect(domain.coordinates[k][domain.inner_ids[k]])
        end

        # time
        file["time/t_full"] = time.t_full
        file["time/t_half"] = time.t_half
        file["time/dt"]     = time.dt

        # source
        file["source/location"]           = collect(src.loc)
        file["source/dominant_frequency"] = src.wavelet.fdom
        file["source/wavelet_center"]     = src.wavelet.ts
        file["source/stf"]                = src.wavelet.stf
        file["source/stf_d1"]             = src.wavelet.stf_d1
        file["source/mechanism/type"]     = string(nameof(typeof(src.mechanism)))
        for name in fieldnames(typeof(src.mechanism))
            file["source/mechanism/$name"] = getfield(src.mechanism, name)
        end

        # one group per point sensor group of the config
        for (i, sensor) in enumerate(fdsg.point_sensors)
            g    = "point_sensors/group_$i"
            locs = first(sensor.recorders).locs   # all recorders of a group share the locations
            file["$g/location"] = [loc[k] for k in 1:N, loc in locs]
            for (field, recorder) in pairs(sensor.recorders)
                file["$g/$field"] = recorder.data
            end
        end

        # one group per fiber, strain rate of all channels
        for (i, fiber) in enumerate(fdsg.das)
            g = "das/fiber_$i"
            file["$g/strain_rate"]     = strain_rate(fiber)
            file["$g/location"]        = [channel.loc[k] for k in 1:N, channel in fiber.channels]
            file["$g/arc_length"]      = [channel.s for channel in fiber.channels]
            file["$g/gauge_length"]    = fiber.L
            file["$g/channel_spacing"] = fiber.Δs
        end

        # snapshots: already on the velocity model nodes
        for (i, s) in enumerate(fdsg.snapshots)
            g = "snapshots/snapshot_$i"
            if s isa PlaneSnapshot
                file["$g/region"]     = "plane"
                file["$g/plane_axis"] = String(s.axis)
                file["$g/plane_pos"]  = s.pos
            else
                file["$g/region"] = "full"
            end
            file["$g/t_full"] = time.t_full[s.tids]
            file["$g/t_half"] = time.t_half[s.tids]
            for k in 1:N
                file["$g/coords/$(axis[k])"] = s.coords[k]
            end
            for (field, A) in pairs(s.data)
                file["$g/fields/$field"] = A
            end
        end
    end

    @logger :info "Results written to $path"
    return path
end
