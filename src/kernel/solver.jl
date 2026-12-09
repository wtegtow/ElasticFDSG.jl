# rebuild struct with every field converted by AT (device array constructor).
function _convert_fields(AT, s)
    T = typeof(s).name.wrapper
    return T((AT(getfield(s, fn)) for fn in fieldnames(typeof(s)))...)
end

# Move all kernel-relevant arrays to the device by the array constructor AT.
function _move!(fdsg::FDSG, AT)
    d = fdsg.domain
    fdsg.domain = Domain(d.shape, d.spacings, d.coordinates, d.inner_ids, AT(d.pml_lookup))

    e = fdsg.elastic
    fdsg.elastic = Elastic(AT(e.c_tensors), AT(e.c_lookup), e.vmax, e.vmin)

    fdsg.fields = _convert_fields(AT, fdsg.fields)
    fdsg.pml    = _convert_fields(AT, fdsg.pml)

    s = fdsg.source
    fdsg.source = Source(s.loc, map(AT, s.ids), map(AT, s.weights), s.mechanism, s.wavelet)

    # point sensors: only the arrays of the FieldRecorders move
    for (k, p) in enumerate(fdsg.point_sensors)
        recorders = map(g -> FieldRecorder(g.field, g.locs, AT(g.ids), AT(g.weights), AT(g.data)), p.recorders)
        fdsg.point_sensors[k] = PointSensor(recorders)
    end

    # DAS fibers: only the arrays of the FieldRecorders move
    for (k, d) in enumerate(fdsg.das)
        recorders = map(g -> FieldRecorder(g.field, g.locs, AT(g.ids), AT(g.weights), AT(g.data)), d.recorders)
        fdsg.das[k] = DAS(d.channels, recorders, d.L, d.Δs)
    end

    # snapshots: only the stencils move
    for s in fdsg.snapshots
        s.i0 = map(t -> map(AT, t), s.i0)
        s.w  = map(t -> map(AT, t), s.w)
    end

    return fdsg
end

function to_device!(fdsg::FDSG)
    if fdsg.device.array == Array
        @logger :debug "Arrays already on device $(fdsg.device.name)"
    else
        _move!(fdsg, fdsg.device.array)
        @logger :debug "Moved arrays to device $(fdsg.device.name)"
    end
    return fdsg
end

function to_host!(fdsg::FDSG)
    if fdsg.device.array == Array
        @logger :debug "Arrays already on host"
    else
        _move!(fdsg, Array)
        @logger :debug "Moved arrays to host"
    end
    return fdsg
end

function solve!(fdsg::FDSG; block_size=nothing)

    fdsg = to_device!(fdsg)
    backend = fdsg.device.backend

    fp   = fdsg.config["settings"]["precision"]
    N    = fdsg.config["settings"]["spatial_derivative_order"]
    dim =  fdsg.config["settings"]["dimension"]

    # These defaults may result in errors, but this depends on the specific user hardware...
    if isnothing(block_size)
        if dim == 2
            block_size = (16, 16)
        elseif backend isa KernelAbstractions.CPU
            block_size = (128, 8, 8)
        else
            block_size = (8, 8, 8)
        end
    end

    # unpack fields
    fields    = fdsg.fields
    pml       = fdsg.pml
    elastic   = fdsg.elastic
    domain    = fdsg.domain
    time      = fdsg.time
    source    = fdsg.source
    sensors   = fdsg.point_sensors
    das       = fdsg.das
    snapshots = fdsg.snapshots

    # normalized fd-coefficients
    c    = Tuple(fp.(diff_coeff(N)))
    c_fd = map(h -> c ./ h, domain.spacings)

    # progress bar
    showinfo  = get(fdsg.config["settings"], "verbose", true)
    if showinfo
        prog = Progress(time.nt; showspeed=true, desc="Solve FDSG...")
    end

    # time loop
    for ti in 1:time.nt

        # ti - Δt/2 -> ti + Δt/2
        update_velocities!(fields, pml, elastic, domain, time, c_fd, backend, block_size)
        KernelAbstractions.synchronize(backend)

        if source.mechanism isa Union{Force2D, Force3D}
            inject_source!(fields, source, domain, time, ti, backend)
            KernelAbstractions.synchronize(backend)
        end

        # record receiver (velocities at t_half[ti], stresses at t_full[ti])
        for sensor in sensors
            record!(sensor, fields, ti, backend)
        end
        for fiber in das
            record!(fiber, fields, ti, backend)
        end
        for snap in snapshots
            record!(snap, fields, ti, backend)
        end
        KernelAbstractions.synchronize(backend)

        # ti -> ti + Δt
        update_stresses!(fields, pml, elastic, domain, time, c_fd, backend, block_size)
        KernelAbstractions.synchronize(backend)

        if source.mechanism isa Union{MTensor2D, MTensor3D}
            inject_source!(fields, source, domain, time, ti, backend)
            KernelAbstractions.synchronize(backend)
        end

        showinfo && next!(prog)
    end

    fdsg = to_host!(fdsg)
    return fdsg
end
