# wavelets
RICKER_I2(t, t0, f0) = @. -exp(-(π*f0)^2*(t-t0)^2) / (2*(π*f0)^2)
RICKER_I1(t, t0, f0) = @. (t-t0) * exp(-(π*f0)^2*(t-t0)^2)
RICKER(t, t0, f0)    = @. (1 - 2*(π*f0)^2*(t-t0)^2) * exp(-(π*f0)^2*(t-t0)^2)
RICKER_D1(t, t0, f0) = @. -2*(π*f0)^2*(t-t0)*(3 - 2*(π*f0*(t-t0))^2) * exp(-(π*f0*(t-t0))^2)
RICKER_D2(t, t0, f0) = @. -2*(π*f0)^2*(3 - 12*(π*f0*(t-t0))^2 + 4*(π*f0*(t-t0))^4) * exp(-(π*f0*(t-t0))^2)

GAUSS1D_I2(t, t0, f0) = @. sqrt(π) / (2π*f0) * (1 + erf(π*f0*(t-t0)))
GAUSS1D_I1(t, t0, f0) = @. exp(-(π*f0)^2*(t-t0)^2)
GAUSS1D(t, t0, f0)    = @. -2*(π*f0)^2*(t-t0) * exp(-(π*f0)^2*(t-t0)^2)
GAUSS1D_D1(t, t0, f0) = @. -2*(π*f0)^2*(1 - 2*(π*f0)^2*(t-t0)^2) * exp(-(π*f0)^2*(t-t0)^2)
GAUSS1D_D2(t, t0, f0) = @. 4*(π*f0)^4*(t-t0)*(3 - 2*(π*f0*(t-t0))^2) * exp(-(π*f0*(t-t0))^2)

const WAVELETS = Dict(
    "ricker"  => (I2 = RICKER_I2,  I1 = RICKER_I1,  X = RICKER,  D1 = RICKER_D1,  D2 = RICKER_D2),
    "gauss1d" => (I2 = GAUSS1D_I2, I1 = GAUSS1D_I1, X = GAUSS1D, D1 = GAUSS1D_D1, D2 = GAUSS1D_D2),
)

# templates
const SETUP_2D = (vp = 3000.0, vs = 1700.0, rho = 2400.0, h = 5.0, L = 1500.0, pml = 20,
                  fdom = 15.0, ts = 0.1, tend = 0.7,
                  src  = [752.3, 747.9],
                  recs = [[1003.3, 812.7], [612.4, 1121.9], [790.8, 771.1], [1250.5, 400.2]])

const SETUP_3D = (vp = 3000.0, vs = 1700.0, rho = 2400.0, h = 10.0, L = 500.0, pml = 12,
                  fdom = 10.0, ts = 0.13, tend = 0.45,
                  src  = [252.3, 247.1, 249.4],
                  recs = [[402.7, 301.3, 198.6], [150.4, 380.9, 330.2], [270.3, 260.6, 280.1], [90.5, 120.2, 400.7]])

const MECHANISMS_2D = Dict(
    "force"         => Dict("force"         => Dict("amplitude" => 1e9, "fx" => 0.6, "fz" => 0.8)),
    "explosion"     => Dict("explosion"     => Dict("amplitude" => 1e9)),
    "moment_tensor" => Dict("moment_tensor" => Dict("seismic_moment" => 1e9, "Mxx" => 1.0, "Mxz" => 0.5, "Mzz" => -0.3)),
)

const MECHANISMS_3D = Dict(
    "force"         => Dict("force"         => Dict("amplitude" => 1e9, "fx" => 0.3, "fy" => -0.5, "fz" => 1.0)),
    "explosion"     => Dict("explosion"     => Dict("amplitude" => 1e9)),
    "double_couple" => Dict("double_couple" => Dict("seismic_moment" => 1e9, "strike" => 30.0, "dip" => 60.0, "rake" => 45.0)),
    "moment_tensor" => Dict("moment_tensor" => Dict("seismic_moment" => 1e9, "Mxx" => 1.0, "Mxy" => 0.3, "Mxz" => -0.4, "Myy" => -0.5, "Myz" => 0.2, "Mzz" => 0.7)),
)

# homogeneous velocity model
function hom_velmod(s)
    c = 0:s.h:s.L
    nx = ny = nz = length(c)
    if length(s.src) == 2
        X, Z = zeros(nx, nz), zeros(nx, nz)
        for i in 1:nx, k in 1:nz
            X[i,k] = c[i]
            Z[i,k] = c[k]
        end
        coords = (X, Z)
    else
        X, Y, Z = zeros(nx, ny, nz), zeros(nx, ny, nz), zeros(nx, ny, nz)
        for i in 1:nx, j in 1:ny, k in 1:nz
            X[i,j,k] = c[i]
            Y[i,j,k] = c[j]
            Z[i,j,k] = c[k]
        end
        coords = (X, Y, Z)
    end
    vp  = fill(s.vp,  size(X))
    vs  = fill(s.vs,  size(X))
    rho = fill(s.rho, size(X))
    return stack((coords..., vp, vs, rho); dims = 1)
end

# config builder
function hom_config(s, mechanism; wavelet = "ricker", order = 4)
    axis = length(s.src) == 2 ? ("x", "z") : ("x", "y", "z")
    dt   = 0.5 * s.h / (s.vp * sqrt(length(axis)))   # below the CFL limit for every order

    settings = Dict(
        "dimension"                => length(axis),
        "device"                   => "cpu",
        "precision"                => "Float64",
        "spatial_derivative_order" => order,
        "verbose"                  => false,
        "output_file"              => "none",
    )

    source = Dict(
        "dominant_frequency" => s.fdom,
        "wavelet_type"       => wavelet,
        "wavelet_center"     => s.ts,
        "location"           => Dict(a => s.src[k] for (k, a) in enumerate(axis)),
        "mechanism"          => mechanism,
    )

    boundaries = Dict{String, Any}("pml_layer" => s.pml)
    for a in axis
        boundaries[a * "start"] = "absorbing"
        boundaries[a * "end"]   = "absorbing"
    end

    sensors = Dict{String, Any}("fields" => ["v" * a for a in axis])
    for (k, a) in enumerate(axis)
        sensors[a] = [r[k] for r in s.recs]
    end

    return Dict(
        "settings"   => settings,
        "time"       => Dict("start" => 0.0, "end" => s.tend, "timestep" => dt),
        "source"     => source,
        "boundaries" => boundaries,
        "receivers"  => Dict("point_sensors" => [sensors]),
    )
end

misfit(num, ana) = norm(num .- ana) / norm(ana)

"""
Analytic solution for a homogeneous isotropic 2D medium (line force, plane strain), Kausel (2006):
    Force2D    Green's function in the time domain, convolved with the stf
"""
function analytic_2d(vm, fdsg, loc; field = :velocity)
    (; vp, vs, rho) = vm
    src = fdsg.source
    (; fdom, ts) = src.wavelet
    t = fdsg.time.t_half

    w  = WAVELETS[lowercase(fdsg.config["source"]["wavelet_type"])]
    Xd = field == :displacement ? w.D1 : w.D2
    amax = maximum(abs, w.X(fdsg.time.t_full, ts, fdom))   # the solver normalizes the sampled stf

    rv = collect(loc .- src.loc)
    r  = norm(rv)
    γ  = rv ./ r

    # time integral of G on a grid finer than dt (the kernel has a kink at τ = r/c)
    dτ = fdsg.time.dt / 4
    τ  = 0:dτ:t[end]
    q(c) = sqrt.(max.(τ .^ 2 .- (r / c)^2, 0))      # H q
    A(c) = acosh.(max.(c .* τ ./ r, 1))            # ∫ H / q dτ
    B(c) = (τ .* q(c) .- (r / c)^2 .* A(c)) ./ 2   # ∫ H q dτ

    m = src.mechanism
    if m isa ElasticFDSG.Force2D
        F  = m.a0 .* [m.fx, m.fz]
        γF = dot(γ, F)
        K  = ((F .- γF .* γ) * A(vs)' ./ vs^2 .+
              γF .* γ * A(vp)' ./ vp^2 .+
              (2γF .* γ .- F) * (B(vp) .- B(vs))' ./ r^2) ./ (2π * rho)   # (2 × nτ): ∫G F
    else
        error("No analytic solution for $(typeof(m))")
    end
    # convolution  u(t) = ∫ ∫G(τ) F Ẋ(t - τ) dτ
    Xτ = Xd(t .- τ', ts, fdom)    # (nt × nτ)
    return Xτ * K' .* dτ ./ amax
end

"""
Analytic solution for a homogeneous isotropic 3D medium, Aki & Richards (2002):
    Force3D    eq. 4.23
    MTensor3D  eq. 4.29
"""
function analytic_3d(vm, fdsg, loc; field = :velocity)
    (; vp, vs, rho) = vm
    src = fdsg.source
    (; fdom, ts) = src.wavelet
    t = fdsg.time.t_half

    w = WAVELETS[lowercase(fdsg.config["source"]["wavelet_type"])]
    I2, I1, X, D1 = field == :displacement ? (w.I2, w.I1, w.X, w.D1) : (w.I1, w.X, w.D1, w.D2)
    amax = maximum(abs, w.X(fdsg.time.t_full, ts, fdom))   # the solver normalizes the sampled stf

    rv = collect(loc .- src.loc)
    r  = norm(rv)
    γ  = rv ./ r
    tP, tS = r / vp, r / vs

    # near field ∫_{tP}^{tS} τ X(t - τ) dτ, integrated by parts
    ne = tP .* I1(t .- tP, ts, fdom) .- tS .* I1(t .- tS, ts, fdom) .+ I2(t .- tP, ts, fdom) .- I2(t .- tS, ts, fdom)
    ip, is = X(t .- tP, ts, fdom),  X(t .- tS, ts, fdom)
    fp, fs = D1(t .- tP, ts, fdom), D1(t .- tS, ts, fdom)

    m = src.mechanism
    if m isa ElasticFDSG.Force3D
        F  = m.a0 .* [m.fx, m.fy, m.fz]
        γF = dot(γ, F)
        RNE =   3γF .* γ .- F
        RP  =    γF .* γ
        RS  = -(γF .* γ .- F)
        u = (ne * RNE' ./ r^3 .+ ip * RP' ./ (vp^2 * r) .+ is * RS' ./ (vs^2 * r)) ./ (4π * rho)

    elseif m isa ElasticFDSG.MTensor3D
        M = m.m0 .* [m.xx m.xy m.xz; m.xy m.yy m.yz; m.xz m.yz m.zz]
        Mγ, γMγ, trM = M * γ, dot(γ, M * γ), tr(M)
        RNE =  15γMγ .* γ .- 3trM .* γ .- 6 .* Mγ
        RIP =   6γMγ .* γ .-  trM .* γ .- 2 .* Mγ
        RIS = -(6γMγ .* γ .-  trM .* γ .- 3 .* Mγ)
        RFP =    γMγ .* γ
        RFS =  -(γMγ .* γ .- Mγ)
        u =(ne * RNE' ./ r^4  .+
            ip * RIP' ./ (vp^2 * r^2) .+ is * RIS' ./ (vs^2 * r^2) .+
            fp * RFP' ./ (vp^3 * r)   .+ fs * RFS' ./ (vs^3 * r)) ./ (4π * rho)
    else
        error("No analytic solution for $(typeof(m))")
    end
    return u ./ amax 
end