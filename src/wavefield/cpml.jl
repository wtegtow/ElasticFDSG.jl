#=

Memory variables and damping tables of the absorbing layers
See 'Convolutional PML, after Martin, Komatitsch & Gedney (2008)' https://github.com/geodynamics/seismic_cpml

Per axis two coefficient tables (3 × n, n = grid points along that axis):
    row 1: a,  row 2: b,  row 3: K
    full: profile evaluated at the grid node  x_i        (offset 0)
    half: profile evaluated at the half node  x_i + o*h  (o = half_offset = -1/2)

Memory variables are stored only for PML points, indexed by domain.pml_lookup.

=#

const RCOEF = 1e-8 # adjust reflection coefficient here
const KMAX  = 1    # adjust CPML-K (if needed) here, 1 = classic PML
const NPOW  = 3

abstract type PML end

struct CPML2D{T1<:AbstractVector, T2<:AbstractMatrix} <: PML
    # memory variables (npml)
    vx_x::T1;   vz_z::T1
    vz_x::T1;   vx_z::T1
    sxx_x::T1;  sxz_z::T1
    sxz_x::T1;  szz_z::T1
    # damping tables [a; b; K] per axis, full/half nodes
    x_full::T2;  x_half::T2
    z_full::T2;  z_half::T2
end

struct CPML3D{T1<:AbstractVector, T2<:AbstractMatrix} <: PML
    # memory variables (npml)
    vx_x::T1;   vy_y::T1;   vz_z::T1
    vy_x::T1;   vx_y::T1
    vz_x::T1;   vx_z::T1
    vz_y::T1;   vy_z::T1
    sxx_x::T1;  sxy_y::T1;  sxz_z::T1
    sxy_x::T1;  syy_y::T1;  syz_z::T1
    sxz_x::T1;  syz_y::T1;  szz_z::T1
    # damping tables [a; b; K] per axis, full/half nodes
    x_full::T2;  x_half::T2
    y_full::T2;  y_half::T2
    z_full::T2;  z_half::T2
end

# Coefficient tables (full, half) for one axis. Computed in f64, stored in fp.
function _cpml_tables(fp, coords, inner_ids, h, half_off, nlayer, use_s, use_e, vmax, fdom, dt)
    n     = length(coords)
    h     = Float64(h)
    dt    = Float64(dt)
    width = nlayer * h
    d0    = -(NPOW + 1) * Float64(vmax) * log(RCOEF) / (2 * width)
    α_max = π * Float64(fdom)

    i_s, i_e = first(inner_ids), last(inner_ids)
    x_s = Float64(coords[i_s - 1])   # inner edge of start PML
    x_e = Float64(coords[i_e + 1])   # inner edge of end PML

    full = zeros(fp, 3, n)
    half = zeros(fp, 3, n)
    for (tab, off) in ((full, 0.0), (half, Float64(half_off)))
        for i in 1:n
            x = Float64(coords[i]) + off * h
            if use_s && x < x_s
                r = (x_s - x) / width
            elseif use_e && x > x_e
                r = (x - x_e) / width
            else
                tab[1, i], tab[2, i], tab[3, i] = 0, 1, 1   # no damping
                continue
            end
            r = min(r, 1.0)   # ghost nodes lie beyond the outer edge

            d = d0 * r^NPOW
            K = 1 + (KMAX - 1) * r^NPOW
            α = max(α_max * (1 - r), 0.0)
            b = exp(-(d / K + α) * dt)
            a = d == 0 ? 0.0 : d * (b - 1) / (K * (d + K * α))

            tab[1, i], tab[2, i], tab[3, i] = a, b, K
        end
    end
    return full, half
end

# tables for all axes: ((x_full, x_half), (z_full, z_half)) and y in 3D
function _cpml_axes(config::Config, domain::Domain{N}, elastic::Elastic, time::SimTime, source::Source) where {N}
    fp     = config["settings"]["precision"]
    bounds = config["boundaries"]
    nlayer = bounds["pml_layer"]
    fdom   = source.wavelet.fdom
    S      = stagger(domain)

    return ntuple(N) do k
        ax    = _axis_names(N)[k]
        use_s = get(bounds, ax * "start", "none") == "absorbing"
        use_e = get(bounds, ax * "end",   "none") == "absorbing"
        _cpml_tables(fp, domain.coordinates[k], domain.inner_ids[k], domain.spacings[k],
                     half_offset(S, k), nlayer, use_s, use_e, elastic.vmax, fdom, time.dt)
    end
end

function init_cpml(config::Config, domain::Domain{2}, elastic::Elastic, time::SimTime, source::Source)
    fp   = config["settings"]["precision"]
    npml = count(>(0), domain.pml_lookup)
    z    = () -> zeros(fp, npml)

    (x_full, x_half), (z_full, z_half) = _cpml_axes(config, domain, elastic, time, source)

    pml = CPML2D(z(),z(), z(),z(), z(),z(), z(),z(), 
                x_full, x_half, z_full, z_half)
    @logger :debug "Initialized C-PML ($npml points)"
    return pml
end

function init_cpml(config::Config, domain::Domain{3}, elastic::Elastic, time::SimTime, source::Source)
    fp   = config["settings"]["precision"]
    npml = count(>(0), domain.pml_lookup)
    z    = () -> zeros(fp, npml)

    (x_full, x_half), (y_full, y_half), (z_full, z_half) = _cpml_axes(config, domain, elastic, time, source)

    pml = CPML3D(z(),z(),z(), z(),z(), z(),z(), z(),z(),
                 z(),z(),z(), z(),z(),z(), z(),z(),z(),
                 x_full, x_half, y_full, y_half, z_full, z_half)
    @logger :debug "Initialized C-PML ($npml points)"
    return pml
end
