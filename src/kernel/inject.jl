function inject_source!(fields::Fields, source::Source, domain::Domain, time::SimTime, ti::Int, backend)
    return _inject!(fields, source.mechanism, source.ids, source.weights, domain, time.dt, source.wavelet, ti, backend)
end

@kernel function inject_kernel!(field, ids, weights, val)
    n = @index(Global)
    field[ids[n]] += weights[n] * val
end

function _add!(field, ids, weights, val, backend)
    inject_kernel!(backend)(field, ids, weights, val; ndrange=length(ids))
    return nothing
end

# Point force as body force: vi += dt/(rho * dx * dz) * a0 * fi * stf
function _inject!(fields::Fields2D, f::Force2D, ids, weights, domain::Domain{2}, dt, wavelet, ti, backend)
    A = dt / (f.rho * prod(domain.spacings)) * f.a0 * wavelet.stf[ti]
    _add!(fields.vx, ids.vx, weights.vx, A * f.fx, backend)
    _add!(fields.vz, ids.vz, weights.vz, A * f.fz, backend)
end

function _inject!(fields::Fields3D, f::Force3D, ids, weights, domain::Domain{3}, dt, wavelet, ti, backend)
    A = dt / (f.rho * prod(domain.spacings)) * f.a0 * wavelet.stf[ti]
    _add!(fields.vx, ids.vx, weights.vx, A * f.fx, backend)
    _add!(fields.vy, ids.vy, weights.vy, A * f.fy, backend)
    _add!(fields.vz, ids.vz, weights.vz, A * f.fz, backend)
end

# Moment tensor as stress glut: σij -= dt/(dx * dy * dz) * m0 * Mij * stf_d1
function _inject!(fields::Fields2D, m::MTensor2D, ids, weights, domain::Domain{2}, dt, wavelet, ti, backend)
    A = -dt / prod(domain.spacings) * m.m0 * wavelet.stf_d1[ti]
    _add!(fields.sxx, ids.normal, weights.normal, A * m.xx, backend)
    _add!(fields.szz, ids.normal, weights.normal, A * m.zz, backend)
    _add!(fields.sxz, ids.sxz,    weights.sxz,    A * m.xz, backend)
end

function _inject!(fields::Fields3D, m::MTensor3D, ids, weights, domain::Domain{3}, dt, wavelet, ti, backend)
    A = -dt / prod(domain.spacings) * m.m0 * wavelet.stf_d1[ti]
    _add!(fields.sxx, ids.normal, weights.normal, A * m.xx, backend)
    _add!(fields.syy, ids.normal, weights.normal, A * m.yy, backend)
    _add!(fields.szz, ids.normal, weights.normal, A * m.zz, backend)
    _add!(fields.sxy, ids.sxy,    weights.sxy,    A * m.xy, backend)
    _add!(fields.sxz, ids.sxz,    weights.sxz,    A * m.xz, backend)
    _add!(fields.syz, ids.syz,    weights.syz,    A * m.yz, backend)
end