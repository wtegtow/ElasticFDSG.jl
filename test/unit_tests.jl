using ElasticFDSG: diff_coeff, lagrange4, interp_stencil, axis_stencil, grid_bounds, stagger, _model_index,
                   VelocityModel2D, VelocityModel3D, Stiffness2D, Stiffness3D, _velocity_bounds, _plane_velocities,
                   double_couple, init_wavelet, SimTime, Config, parse_config, parse_velmod, init_domain


function small_domain(setup)
    s  = merge(setup, (L = 100.0, pml = 4))
    cf = parse_config(hom_config(s, Dict("explosion" => Dict("amplitude" => 1.0)); order = 4))
    return init_domain(cf, parse_velmod(hom_velmod(s)))
end

@testset "diff_coeff: consistency" begin
    for M in 1:10
        c = diff_coeff(M)
        @test sum(c[k] * (2k - 1) for k in 1:M) ≈ 1 atol = 1e-5
    end
end

@testset "lagrange4: partition of unity" begin
    for x in 0:0.1:3
        @test sum(lagrange4(x)) ≈ 1
    end
end

@testset "lagrange4: unit vectors at the nodes" begin
    @test collect(lagrange4(0.0)) ≈ [1, 0, 0, 0]
    @test collect(lagrange4(1.0)) ≈ [0, 1, 0, 0]
    @test collect(lagrange4(2.0)) ≈ [0, 0, 1, 0]
    @test collect(lagrange4(3.0)) ≈ [0, 0, 0, 1]
end

@testset "_model_index: ghost nodes clamp to the boundary" begin
    @test _model_index([5, 6, 7, 8], 12) == [1, 1, 1, 1, 1, 2, 3, 4, 4, 4, 4, 4]
end

@testset "Stiffness2D: isotropic" begin
    vp, vs, rho = 3000.0, 1700.0, 2400.0
    μ = rho * vs^2
    λ = rho * vp^2 - 2μ

    # X, Z, vp, vs, rho, eps, del
    vm = VelocityModel2D(fill.([0.0, 0.0, vp, vs, rho, 0.0, 0.0], 1, 1)...)
    c  = Stiffness2D(vm, CartesianIndex(1, 1), Float64)

    @test c.c11 ≈ λ + 2μ
    @test c.c33 ≈ λ + 2μ
    @test c.c13 ≈ λ
    @test c.c44 ≈ μ
end

@testset "Stiffness3D: isotropic" begin
    vp, vs, rho = 3000.0, 1700.0, 2400.0
    μ = rho * vs^2
    λ = rho * vp^2 - 2μ

    # X, Y, Z, vp, vs, rho, eps1, eps2, gam1, gam2, del1, del2, del3
    vm = VelocityModel3D(fill.([0.0, 0.0, 0.0, vp, vs, rho, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0], 1, 1, 1)...)
    c  = Stiffness3D(vm, CartesianIndex(1, 1, 1), Float64)

    @test c.c11 ≈ λ + 2μ
    @test c.c22 ≈ λ + 2μ
    @test c.c33 ≈ λ + 2μ
    @test c.c12 ≈ λ
    @test c.c13 ≈ λ
    @test c.c23 ≈ λ
    @test c.c44 ≈ μ
    @test c.c55 ≈ μ
    @test c.c66 ≈ μ
end

@testset "Stiffness2D: Thomsen parameters (VTI)" begin
    vp, vs, rho, eps, del = 3000.0, 1700.0, 2400.0, 0.2, 0.1

    vm = VelocityModel2D(fill.([0.0, 0.0, vp, vs, rho, eps, del], 1, 1)...)
    c  = Stiffness2D(vm, CartesianIndex(1, 1), Float64)

    @test sqrt(c.c33 / c.rho) ≈ vp
    @test sqrt(c.c44 / c.rho) ≈ vs
    @test (c.c11 - c.c33) / (2c.c33) ≈ eps
    @test ((c.c13 + c.c44)^2 - (c.c33 - c.c44)^2) / (2c.c33 * (c.c33 - c.c44)) ≈ del
end

@testset "Stiffness3D: Tsvankin parameters (orthorhombic)" begin
    vp, vs, rho = 3000.0, 1700.0, 2400.0
    eps1, eps2, gam1, gam2, del1, del2, del3 = 0.1, 0.2, 0.15, 0.05, 0.08, -0.04, 0.03

    vm = VelocityModel3D(fill.([0.0, 0.0, 0.0, vp, vs, rho, eps1, eps2, gam1, gam2, del1, del2, del3], 1, 1, 1)...)
    c  = Stiffness3D(vm, CartesianIndex(1, 1, 1), Float64)

    @test sqrt(c.c33 / c.rho) ≈ vp
    @test sqrt(c.c55 / c.rho) ≈ vs
    @test (c.c22 - c.c33) / (2c.c33) ≈ eps1
    @test (c.c11 - c.c33) / (2c.c33) ≈ eps2
    @test (c.c66 - c.c55) / (2c.c55) ≈ gam1
    @test (c.c66 - c.c44) / (2c.c44) ≈ gam2
    @test ((c.c23 + c.c44)^2 - (c.c33 - c.c44)^2) / (2c.c33 * (c.c33 - c.c44)) ≈ del1
    @test ((c.c13 + c.c55)^2 - (c.c33 - c.c55)^2) / (2c.c33 * (c.c33 - c.c55)) ≈ del2
    @test ((c.c12 + c.c66)^2 - (c.c11 - c.c66)^2) / (2c.c11 * (c.c11 - c.c66)) ≈ del3
end

@testset "velocities: isotropic" begin
    vp, vs, rho = 3000.0, 1700.0, 2400.0

    vm2 = VelocityModel2D(fill.([0.0, 0.0, vp, vs, rho, 0.0, 0.0], 1, 1)...)
    vm3 = VelocityModel3D(fill.([0.0, 0.0, 0.0, vp, vs, rho, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0], 1, 1, 1)...)
    c2  = Stiffness2D(vm2, CartesianIndex(1, 1), Float64)
    c3  = Stiffness3D(vm3, CartesianIndex(1, 1, 1), Float64)

    for θ in range(0, π/2; length = 7)
        vqp, vqsv = _plane_velocities(c2.c11, c2.c33, c2.c44, c2.c13, c2.rho, θ)
        @test vqp  ≈ vp
        @test vqsv ≈ vs
    end

    @test all(collect(_velocity_bounds([c2])) .≈ (vp, vs))
    @test all(collect(_velocity_bounds([c3])) .≈ (vp, vs))
end

@testset "velocities: qP along the axes (VTI)" begin
    vm = VelocityModel2D(fill.([0.0, 0.0, 3000.0, 1700.0, 2400.0, 0.2, 0.1], 1, 1)...)
    c  = Stiffness2D(vm, CartesianIndex(1, 1), Float64)

    vqp_0, _  = _plane_velocities(c.c11, c.c33, c.c44, c.c13, c.rho, 0.0)
    vqp_90, _ = _plane_velocities(c.c11, c.c33, c.c44, c.c13, c.rho, π/2)
    @test vqp_0  ≈ sqrt(c.c33 / c.rho)
    @test vqp_90 ≈ sqrt(c.c11 / c.rho)
end

@testset "double_couple: trace and eigenvalues" begin
    for (strike, dip, rake) in [(0.0, 90.0, 0.0), (30.0, 60.0, 45.0), (215.0, 20.0, -110.0), (120.0, 75.0, 170.0)]
        m = double_couple(1.0, strike, dip, rake)
        M = [m.xx m.xy m.xz; m.xy m.yy m.yz; m.xz m.yz m.zz]
        @test tr(M) ≈ 0 atol = 1e-12
        @test eigvals(Symmetric(M)) ≈ [-1, 0, 1] atol = 1e-12
    end
end

@testset "double_couple: vertical strike-slip" begin
    m = double_couple(1.0, 0.0, 90.0, 0.0)
    @test m.xy ≈ 1
    @test all(abs.((m.xx, m.xz, m.yy, m.yz, m.zz)) .< 1e-12)
end

@testset "double_couple: 45° thrust" begin
    m = double_couple(1.0, 0.0, 45.0, 90.0)
    @test m.yy ≈ -1
    @test m.zz ≈ 1
    @test all(abs.((m.xx, m.xy, m.xz, m.yz)) .< 1e-12)
end

@testset "ricker: peak at ts" begin
    dt     = 1e-3
    t_full = collect(0:dt:0.3)
    simtime = SimTime(t_full, t_full .+ dt/2, dt, length(t_full))
    cf = Config("source" => Dict{String, Any}("wavelet_type" => "ricker", "dominant_frequency" => 15.0, "wavelet_center" => 0.1))

    w = init_wavelet(cf, simtime)
    @test t_full[argmax(w.stf)] ≈ 0.1
    @test maximum(w.stf) ≈ 1
end

@testset "source stencil: weights sum to 1" begin
    for setup in (SETUP_2D, SETUP_3D)
        domain = small_domain(setup)
        N   = length(domain.shape)
        loc = ntuple(k -> 41.3 + 7.1k, N)
        for grid in keys(stagger(domain))
            _, w = interp_stencil(domain, grid, loc, 4)
            @test sum(w) ≈ 1
        end
    end
end

@testset "source stencil: on a node" begin
    for setup in (SETUP_2D, SETUP_3D)
        domain = small_domain(setup)
        N    = length(domain.shape)
        node = CartesianIndex(ntuple(_ -> 10, N))
        for (grid, offset) in pairs(stagger(domain))
            loc   = ntuple(k -> first(domain.coordinates[k]) + (10 - 1 + offset[k]) * domain.spacings[k], N)
            ids, w = interp_stencil(domain, grid, loc, 4)
            @test ids[argmax(w)] == node
            @test maximum(w) ≈ 1
            @test sum(abs, w) ≈ 1
        end
    end
end
