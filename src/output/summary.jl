function _nbytes(s)
    n = 0
    for f in fieldnames(typeof(s))
        x = getfield(s, f)
        if x isa AbstractArray
            n += sizeof(x)
        end
    end
    return n
end

function _format_bytes(n)
    if n < 1024^3
        return @sprintf("%.1f MB", n / 1024^2)
    else
        return @sprintf("%.2f GB", n / 1024^3)
    end
end

function _print_summary(fdsg::FDSG)
    config = fdsg.config
    domain = fdsg.domain
    el     = fdsg.elastic
    time   = fdsg.time
    src    = fdsg.source
    N      = length(domain.shape)
    axis   = _axis_names(N)

    # device
    dvc_display = if fdsg.device.name == "cpu"
        join(("CPU | Threads:", Base.Threads.nthreads()), " ")
    else
        fdsg.device.name
    end

    # memory on the device: fields, C-PML, stiffness tensors, lookups and receiver recorders
    mem_device = _nbytes(fdsg.fields) + _nbytes(fdsg.pml) + _nbytes(el) + sizeof(domain.pml_lookup)
    for p in fdsg.point_sensors, g in p.recorders
        mem_device += _nbytes(g)
    end
    for fiber in fdsg.das, g in fiber.recorders
        mem_device += _nbytes(g)
    end

    # stability (CFL) and dispersion, as checked in init_time and init_source
    c_fd        = diff_coeff(config["settings"]["spatial_derivative_order"])
    courant     = time.dt * el.vmax * sqrt(sum(1 / h^2 for h in domain.spacings))
    courant_max = COURANT_MARGIN / sum(abs, c_fd)                # as in init_time
    ppw         = el.vmin / src.wavelet.fdom / maximum(domain.spacings)  # grid points per wavelength (vmin, fdom)
    ppw_min     = _min_pts_per_lambda(domain)

    if courant <= courant_max + 1e-6 # rounding of dt
        cfl_status = "✓"
    else
        cfl_status = "⚠ unstable"
    end
    if ppw >= ppw_min
        ppw_status = "✓"
    else
        ppw_status = "⚠ dispersion (min $ppw_min)"
    end

    # absorbing boundaries
    pml_sides = String[]
    for a in axis, side in ("start", "end")
        if get(config["boundaries"], a * side, "none") == "absorbing"
            push!(pml_sides, a * side)
        end
    end
    if isempty(pml_sides)
        push!(pml_sides, "none")
    end
    n_pml = count(>(0), domain.pml_lookup)

    # receivers
    n_locations = sum(p -> length(first(p.recorders).locs), fdsg.point_sensors; init=0)
    n_channels  = sum(fiber -> length(fiber.channels), fdsg.das; init=0)
    n_full      = count(s -> s isa VolumeSnapshot, fdsg.snapshots)
    n_planes    = count(s -> s isa PlaneSnapshot, fdsg.snapshots)

    # print
    line = "─"^80
    head(title)     = println("├── ", title)
    row(key, value) = @printf("│    %-26s %s\n", key, value)

    println("┌", line)
    println("│  ElasticFDSG — $(N)D Summary")
    println("├", line)

    head("System")
    row("Device",          dvc_display)
    row("Precision",       config["settings"]["precision"])
    row("Memory (device)", _format_bytes(mem_device))
    println("├", line)

    head("Grid")
    for k in 1:N
        c   = domain.coordinates[k]
        ids = domain.inner_ids[k]
        model_lo  = round(c[first(ids)]; digits=3) + 0
        model_hi  = round(c[last(ids)];  digits=3) + 0
        padded_lo = round(first(c);      digits=3) + 0
        padded_hi = round(last(c);       digits=3) + 0
        row("$(axis[k]) (model)",  @sprintf("%.1f : %.2f : %.1f  (n = %d)", model_lo,  step(c), model_hi,  length(ids)))
        row("$(axis[k]) (padded)", @sprintf("%.1f : %.2f : %.1f  (n = %d)", padded_lo, step(c), padded_hi, length(c)))
    end
    row("Spatial order",         config["settings"]["spatial_derivative_order"])
    row("Grid nodes",            prod(domain.shape))
    row("Points per wavelength", @sprintf("%.1f  %s", ppw, ppw_status))
    row("PML nodes",             n_pml)
    row("Absorbing sides",       join(pml_sides, ", "))
    println("├", line)

    head("Model")
    row("Stiffness tensors", "$(length(el.c_tensors)) unique")
    row("vmin / vmax",       @sprintf("%.1f / %.1f", el.vmin, el.vmax))
    println("├", line)

    head("Time")
    row("Interval",              @sprintf("%.4f : %.3e : %.4f", first(time.t_full), time.dt, last(time.t_full)))
    row("Time steps",            time.nt)
    row("CFL number (max)",      @sprintf("%.3f (%.3f)  %s", courant, courant_max, cfl_status))
    println("├", line)

    head("Source")
    row("Position ($(join(axis, ", ")))", join(round.(src.loc; digits=1), ", "))
    row("Mechanism",                       join(keys(config["source"]["mechanism"]), ", "))
    row("Wavelet",                         config["source"]["wavelet_type"])
    row("fdom / center",                   @sprintf("%.1f Hz / %.4f s", src.wavelet.fdom, src.wavelet.ts))
    println("├", line)

    head("Receivers")
    row("Point sensors", "$(length(fdsg.point_sensors)) groups, $n_locations locations")
    row("DAS",           "$(length(fdsg.das)) fibers, $n_channels channels")
    row("Snapshots",     "$n_full full, $n_planes planes")
    println("└", line)
end
