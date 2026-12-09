# Staggered-grid finite-difference update kernel in KernelAbstractions.jl format.
# The index ranges in which the kernels update (lo <= x <= hi) follow from the offsets in STAGGER_2D / STAGGER_3D.
# C-PML: a derivative along axis k uses the damping table that matches the offset of the updated field along k.
# Material parameters are defined on the normal-stress nodes. 
# Material parameters at staggered positions are averaged using their neighbours.

# Values from "Optimal staggered-grid finite-difference schemes based on least-squares for wave equation modelling, Yang Liu, 2021"
function diff_coeff(M::Int)
    coeffs = 
    if M == 1
        [1.0]
    elseif M == 2
        [0.1129136e+1, -0.4304542e-1]
    elseif M == 3
        [0.1186247e+1, -0.7266808e-1, 0.6351497e-2]
    elseif M == 4
        [0.1218159e+1, -0.9397218e-1, 0.1519043e-1, -0.1742128e-2]
    elseif M == 5
        [0.1236425e+1, -0.1081130e+0, 0.2339911e-1, -0.5061550e-2, 0.7054313e-3]
    elseif M == 6
        [0.1247576e+1, -0.1174969e+0, 0.2997288e-1, -0.8741572e-2, 0.2262285e-2, -0.3745306e-3]
    elseif M == 7
        [0.1254380e+1, -0.1235307e+0, 0.3467231e-1, -0.1192915e-1, 0.4057090e-2, -0.1191005e-2, 0.2263204e-3]
    elseif M == 8
        [0.1259012e+1, -0.1277647e+0, 0.3820715e-1, -0.1458251e-1, 0.5845385e-2, -0.2213861e-2, 0.7243880e-3, -0.1566173e-3]
    elseif M == 9
        [0.1262147e+1, -0.1306967e+0, 0.4075792e-1, -0.1665221e-1, 0.7377057e-2, -0.3258150e-2, 0.1336259e-2, -0.4775830e-3, 0.1151664e-3]
    elseif M == 10
        [0.1264362e+1, -0.1327958e+0, 0.4264687e-1, -0.1824918e-1, 0.8656223e-2, -0.4200034e-2, 0.1989180e-2, -0.8686637e-3, 0.3342741e-3, -0.8854090e-4]
    else
        error("diff_coeff: M must be between 1 and 10, got $M")
    end
    return coeffs
end

# 2D KERNELS  
@kernel inbounds=true function _sxx_szz_2d!(
        sxx, szz, vx, vz,
        c_tensors, c_lookup, pml_lookup,
        vx_x_pml, vz_z_pml,
        x_full, z_full,
        cx::NTuple{N, T}, cz::NTuple{N, T}, dt::T,
        lo::NTuple{2, Int}, hi::NTuple{2, Int}) where {N, T}

    x, z = @index(Global, NTuple)

    if lo[1] <= x <= hi[1] && lo[2] <= z <= hi[2]

        # normal stresses sit on the model node (x, z): no averaging
        c      = c_tensors[c_lookup[x, z]]
        c11eff = c.c11
        c13eff = c.c13
        c33eff = c.c33

        # spatial derivatives
        vx_x = zero(T)
        vz_z = zero(T)
        for i in 1:N
            vx_x += cx[i] * (vx[x+i, z] - vx[x-(i-1), z])
            vz_z += cz[i] * (vz[x, z+i] - vz[x, z-(i-1)])
        end

        # update cpml variables
        if pml_lookup[x, z] > 0
            pml_idx = pml_lookup[x, z]
            vx_x_pml[pml_idx] = x_full[2, x] * vx_x_pml[pml_idx] + x_full[1, x] * vx_x
            vz_z_pml[pml_idx] = z_full[2, z] * vz_z_pml[pml_idx] + z_full[1, z] * vz_z
            vx_x = vx_x / x_full[3, x] + vx_x_pml[pml_idx]
            vz_z = vz_z / z_full[3, z] + vz_z_pml[pml_idx]
        end

        # update fields
        sxx[x, z] += dt * (c11eff * vx_x + c13eff * vz_z)
        szz[x, z] += dt * (c13eff * vx_x + c33eff * vz_z)
    end
end

@kernel inbounds=true function _sxz_2d!(
        sxz, vx, vz,
        c_tensors, c_lookup, pml_lookup,
        vz_x_pml, vx_z_pml,
        x_half, z_half,
        cx::NTuple{N, T}, cz::NTuple{N, T}, dt::T,
        lo::NTuple{2, Int}, hi::NTuple{2, Int}) where {N, T}

    x, z = @index(Global, NTuple)

    if lo[1] <= x <= hi[1] && lo[2] <= z <= hi[2]

        # σxz sits at (x-1/2, z-1/2): average over the 4 surrounding model nodes
        c44eff = 4 / (1/c_tensors[c_lookup[x-1, z-1]].c44 + 1/c_tensors[c_lookup[x, z-1]].c44 +
                      1/c_tensors[c_lookup[x-1, z  ]].c44 + 1/c_tensors[c_lookup[x, z  ]].c44)

        # spatial derivatives
        vz_x = zero(T)
        vx_z = zero(T)
        for i in 1:N
            vz_x += cx[i] * (vz[x+(i-1), z] - vz[x-i, z])
            vx_z += cz[i] * (vx[x, z+(i-1)] - vx[x, z-i])
        end

        # update cpml variables
        if pml_lookup[x, z] > 0
            pml_idx = pml_lookup[x, z]
            vz_x_pml[pml_idx] = x_half[2, x] * vz_x_pml[pml_idx] + x_half[1, x] * vz_x
            vx_z_pml[pml_idx] = z_half[2, z] * vx_z_pml[pml_idx] + z_half[1, z] * vx_z
            vz_x = vz_x / x_half[3, x] + vz_x_pml[pml_idx]
            vx_z = vx_z / z_half[3, z] + vx_z_pml[pml_idx]
        end

        # update fields
        sxz[x, z] += dt * c44eff * (vz_x + vx_z)
    end
end

@kernel inbounds=true function _vx_2d!(
        vx, sxx, sxz,
        c_tensors, c_lookup, pml_lookup,
        sxx_x_pml, sxz_z_pml,
        x_half, z_full,
        cx::NTuple{N, T}, cz::NTuple{N, T}, dt::T,
        lo::NTuple{2, Int}, hi::NTuple{2, Int}) where {N, T}

    x, z = @index(Global, NTuple)

    if lo[1] <= x <= hi[1] && lo[2] <= z <= hi[2]

        # vx sits at (x-1/2, z): average over the 2 neighbouring model nodes
        rho = T(0.5) * (c_tensors[c_lookup[x-1, z]].rho + c_tensors[c_lookup[x, z]].rho)

        # spatial derivatives
        sxx_x = zero(T)
        sxz_z = zero(T)
        for i in 1:N
            sxx_x += cx[i] * (sxx[x+(i-1), z] - sxx[x-i, z])
            sxz_z += cz[i] * (sxz[x, z+i] - sxz[x, z-(i-1)])
        end

        # update cpml variables
        if pml_lookup[x, z] > 0
            pml_idx = pml_lookup[x, z]
            sxx_x_pml[pml_idx] = x_half[2, x] * sxx_x_pml[pml_idx] + x_half[1, x] * sxx_x
            sxz_z_pml[pml_idx] = z_full[2, z] * sxz_z_pml[pml_idx] + z_full[1, z] * sxz_z
            sxx_x = sxx_x / x_half[3, x] + sxx_x_pml[pml_idx]
            sxz_z = sxz_z / z_full[3, z] + sxz_z_pml[pml_idx]
        end

        # update fields
        vx[x, z] += dt/rho * (sxx_x + sxz_z)
    end
end

@kernel inbounds=true function _vz_2d!(
        vz, sxz, szz,
        c_tensors, c_lookup, pml_lookup,
        sxz_x_pml, szz_z_pml,
        x_full, z_half,
        cx::NTuple{N, T}, cz::NTuple{N, T}, dt::T,
        lo::NTuple{2, Int}, hi::NTuple{2, Int}) where {N, T}

    x, z = @index(Global, NTuple)

    if lo[1] <= x <= hi[1] && lo[2] <= z <= hi[2]

        # vz sits at (x, z-1/2): average over the 2 neighbouring model nodes
        rhoeff = T(0.5) * (c_tensors[c_lookup[x, z-1]].rho + c_tensors[c_lookup[x, z]].rho)

        # spatial derivatives
        sxz_x = zero(T)
        szz_z = zero(T)
        for i in 1:N
            sxz_x += cx[i] * (sxz[x+i, z] - sxz[x-(i-1), z])
            szz_z += cz[i] * (szz[x, z+(i-1)] - szz[x, z-i])
        end

        # update cpml variables
        if pml_lookup[x, z] > 0
            pml_idx = pml_lookup[x, z]
            sxz_x_pml[pml_idx] = x_full[2, x] * sxz_x_pml[pml_idx] + x_full[1, x] * sxz_x
            szz_z_pml[pml_idx] = z_half[2, z] * szz_z_pml[pml_idx] + z_half[1, z] * szz_z
            sxz_x = sxz_x / x_full[3, x] + sxz_x_pml[pml_idx]
            szz_z = szz_z / z_half[3, z] + szz_z_pml[pml_idx]
        end

        # update fields
        vz[x, z] += dt/rhoeff * (sxz_x + szz_z)
    end
end

# 3D KERNELS  
@kernel inbounds=true function _sxx_syy_szz_3d!(
        sxx, syy, szz, vx, vy, vz,
        c_tensors, c_lookup, pml_lookup,
        vx_x_pml, vy_y_pml, vz_z_pml,
        x_full, y_full, z_full,
        cx::NTuple{N, T}, cy::NTuple{N, T}, cz::NTuple{N, T}, dt::T,
        lo::NTuple{3, Int}, hi::NTuple{3, Int}) where {N, T}

    x, y, z = @index(Global, NTuple)

    if lo[1] <= x <= hi[1] && lo[2] <= y <= hi[2] && lo[3] <= z <= hi[3]

        # normal stresses sit on the model node (x, y, z): no averaging
        c      = c_tensors[c_lookup[x, y, z]]
        c11eff = c.c11
        c12eff = c.c12
        c13eff = c.c13
        c22eff = c.c22
        c23eff = c.c23
        c33eff = c.c33

        # spatial derivatives
        vx_x = zero(T);  vy_y = zero(T);  vz_z = zero(T)
        for i in 1:N
            vx_x += cx[i] * (vx[x+i, y, z] - vx[x-(i-1), y, z])
            vy_y += cy[i] * (vy[x, y+i, z] - vy[x, y-(i-1), z])
            vz_z += cz[i] * (vz[x, y, z+i] - vz[x, y, z-(i-1)])
        end

        # update cpml variables
        if pml_lookup[x, y, z] > 0
            pml_idx = pml_lookup[x, y, z]
            vx_x_pml[pml_idx] = x_full[2, x] * vx_x_pml[pml_idx] + x_full[1, x] * vx_x
            vy_y_pml[pml_idx] = y_full[2, y] * vy_y_pml[pml_idx] + y_full[1, y] * vy_y
            vz_z_pml[pml_idx] = z_full[2, z] * vz_z_pml[pml_idx] + z_full[1, z] * vz_z
            vx_x = vx_x / x_full[3, x] + vx_x_pml[pml_idx]
            vy_y = vy_y / y_full[3, y] + vy_y_pml[pml_idx]
            vz_z = vz_z / z_full[3, z] + vz_z_pml[pml_idx]
        end

        # update fields
        sxx[x, y, z] += dt * (c11eff * vx_x + c12eff * vy_y + c13eff * vz_z)
        syy[x, y, z] += dt * (c12eff * vx_x + c22eff * vy_y + c23eff * vz_z)
        szz[x, y, z] += dt * (c13eff * vx_x + c23eff * vy_y + c33eff * vz_z)
    end
end

@kernel inbounds=true function _sxy_3d!(
        sxy, vx, vy,
        c_tensors, c_lookup, pml_lookup,
        vy_x_pml, vx_y_pml,
        x_half, y_half,
        cx::NTuple{N, T}, cy::NTuple{N, T}, dt::T,
        lo::NTuple{3, Int}, hi::NTuple{3, Int}) where {N, T}

    x, y, z = @index(Global, NTuple)

    if lo[1] <= x <= hi[1] && lo[2] <= y <= hi[2] && lo[3] <= z <= hi[3]

        # σxy sits at (x-1/2, y-1/2, z): average over the 4 surrounding model nodes
        c66eff = 4 / (1/c_tensors[c_lookup[x-1, y-1, z]].c66 + 1/c_tensors[c_lookup[x, y-1, z]].c66 +
                      1/c_tensors[c_lookup[x-1, y,   z]].c66 + 1/c_tensors[c_lookup[x, y,   z]].c66)

        # spatial derivatives
        vy_x = zero(T);  vx_y = zero(T)
        for i in 1:N
            vy_x += cx[i] * (vy[x+(i-1), y, z] - vy[x-i, y, z])
            vx_y += cy[i] * (vx[x, y+(i-1), z] - vx[x, y-i, z])
        end

        # update cpml variables
        if pml_lookup[x, y, z] > 0
            pml_idx = pml_lookup[x, y, z]
            vy_x_pml[pml_idx] = x_half[2, x] * vy_x_pml[pml_idx] + x_half[1, x] * vy_x
            vx_y_pml[pml_idx] = y_half[2, y] * vx_y_pml[pml_idx] + y_half[1, y] * vx_y
            vy_x = vy_x / x_half[3, x] + vy_x_pml[pml_idx]
            vx_y = vx_y / y_half[3, y] + vx_y_pml[pml_idx]
        end

        # update fields
        sxy[x, y, z] += dt * c66eff * (vy_x + vx_y)
    end
end

@kernel inbounds=true function _sxz_3d!(
        sxz, vx, vz,
        c_tensors, c_lookup, pml_lookup,
        vz_x_pml, vx_z_pml,
        x_half, z_half,
        cx::NTuple{N, T}, cz::NTuple{N, T}, dt::T,
        lo::NTuple{3, Int}, hi::NTuple{3, Int}) where {N, T}

    x, y, z = @index(Global, NTuple)

    if lo[1] <= x <= hi[1] && lo[2] <= y <= hi[2] && lo[3] <= z <= hi[3]

        # σxz sits at (x-1/2, y, z-1/2): average over the 4 surrounding model nodes
        c55eff = 4 / (1/c_tensors[c_lookup[x-1, y, z-1]].c55 + 1/c_tensors[c_lookup[x, y, z-1]].c55 +
                      1/c_tensors[c_lookup[x-1, y, z  ]].c55 + 1/c_tensors[c_lookup[x, y, z  ]].c55)

        # spatial derivatives
        vz_x = zero(T);  vx_z = zero(T)
        for i in 1:N
            vz_x += cx[i] * (vz[x+(i-1), y, z] - vz[x-i, y, z])
            vx_z += cz[i] * (vx[x, y, z+(i-1)] - vx[x, y, z-i])
        end

        # update cpml variables
        if pml_lookup[x, y, z] > 0
            pml_idx = pml_lookup[x, y, z]
            vz_x_pml[pml_idx] = x_half[2, x] * vz_x_pml[pml_idx] + x_half[1, x] * vz_x
            vx_z_pml[pml_idx] = z_half[2, z] * vx_z_pml[pml_idx] + z_half[1, z] * vx_z
            vz_x = vz_x / x_half[3, x] + vz_x_pml[pml_idx]
            vx_z = vx_z / z_half[3, z] + vx_z_pml[pml_idx]
        end

        # update fields
        sxz[x, y, z] += dt * c55eff * (vz_x + vx_z)
    end
end

@kernel inbounds=true function _syz_3d!(
        syz, vy, vz,
        c_tensors, c_lookup, pml_lookup,
        vz_y_pml, vy_z_pml,
        y_half, z_half,
        cy::NTuple{N, T}, cz::NTuple{N, T}, dt::T,
        lo::NTuple{3, Int}, hi::NTuple{3, Int}) where {N, T}

    x, y, z = @index(Global, NTuple)

    if lo[1] <= x <= hi[1] && lo[2] <= y <= hi[2] && lo[3] <= z <= hi[3]

        # σyz sits at (x, y-1/2, z-1/2): average over the 4 surrounding model nodes
        c44eff = 4 / (1/c_tensors[c_lookup[x, y-1, z-1]].c44 + 1/c_tensors[c_lookup[x, y, z-1]].c44 +
                      1/c_tensors[c_lookup[x, y-1, z  ]].c44 + 1/c_tensors[c_lookup[x, y, z  ]].c44)

        # spatial derivatives
        vz_y = zero(T);  vy_z = zero(T)
        for i in 1:N
            vz_y += cy[i] * (vz[x, y+(i-1), z] - vz[x, y-i, z])
            vy_z += cz[i] * (vy[x, y, z+(i-1)] - vy[x, y, z-i])
        end

        # update cpml variables
        if pml_lookup[x, y, z] > 0
            pml_idx = pml_lookup[x, y, z]
            vz_y_pml[pml_idx] = y_half[2, y] * vz_y_pml[pml_idx] + y_half[1, y] * vz_y
            vy_z_pml[pml_idx] = z_half[2, z] * vy_z_pml[pml_idx] + z_half[1, z] * vy_z
            vz_y = vz_y / y_half[3, y] + vz_y_pml[pml_idx]
            vy_z = vy_z / z_half[3, z] + vy_z_pml[pml_idx]
        end

        # update fields
        syz[x, y, z] += dt * c44eff * (vz_y + vy_z)
    end
end

@kernel inbounds=true function _vx_3d!(
        vx, sxx, sxy, sxz,
        c_tensors, c_lookup, pml_lookup,
        sxx_x_pml, sxy_y_pml, sxz_z_pml,
        x_half, y_full, z_full,
        cx::NTuple{N, T}, cy::NTuple{N, T}, cz::NTuple{N, T}, dt::T,
        lo::NTuple{3, Int}, hi::NTuple{3, Int}) where {N, T}

    x, y, z = @index(Global, NTuple)

    if lo[1] <= x <= hi[1] && lo[2] <= y <= hi[2] && lo[3] <= z <= hi[3]

        # vx sits at (x-1/2, y, z): average over the 2 neighbouring model nodes
        rho = T(0.5) * (c_tensors[c_lookup[x-1, y, z]].rho + c_tensors[c_lookup[x, y, z]].rho)

        # spatial derivatives
        sxx_x = zero(T);  sxy_y = zero(T);  sxz_z = zero(T)
        for i in 1:N
            sxx_x += cx[i] * (sxx[x+(i-1), y, z] - sxx[x-i, y, z])
            sxy_y += cy[i] * (sxy[x, y+i, z] - sxy[x, y-(i-1), z])
            sxz_z += cz[i] * (sxz[x, y, z+i] - sxz[x, y, z-(i-1)])
        end

        # update cpml variables
        if pml_lookup[x, y, z] > 0
            pml_idx = pml_lookup[x, y, z]
            sxx_x_pml[pml_idx] = x_half[2, x] * sxx_x_pml[pml_idx] + x_half[1, x] * sxx_x
            sxy_y_pml[pml_idx] = y_full[2, y] * sxy_y_pml[pml_idx] + y_full[1, y] * sxy_y
            sxz_z_pml[pml_idx] = z_full[2, z] * sxz_z_pml[pml_idx] + z_full[1, z] * sxz_z
            sxx_x = sxx_x / x_half[3, x] + sxx_x_pml[pml_idx]
            sxy_y = sxy_y / y_full[3, y] + sxy_y_pml[pml_idx]
            sxz_z = sxz_z / z_full[3, z] + sxz_z_pml[pml_idx]
        end

        # update fields
        vx[x, y, z] += dt/rho * (sxx_x + sxy_y + sxz_z)
    end
end

@kernel inbounds=true function _vy_3d!(
        vy, sxy, syy, syz,
        c_tensors, c_lookup, pml_lookup,
        sxy_x_pml, syy_y_pml, syz_z_pml,
        x_full, y_half, z_full,
        cx::NTuple{N, T}, cy::NTuple{N, T}, cz::NTuple{N, T}, dt::T,
        lo::NTuple{3, Int}, hi::NTuple{3, Int}) where {N, T}

    x, y, z = @index(Global, NTuple)

    if lo[1] <= x <= hi[1] && lo[2] <= y <= hi[2] && lo[3] <= z <= hi[3]

        # vy sits at (x, y-1/2, z): average over the 2 neighbouring model nodes
        rhoeff = T(0.5) * (c_tensors[c_lookup[x, y-1, z]].rho + c_tensors[c_lookup[x, y, z]].rho)

        # spatial derivatives
        sxy_x = zero(T);  syy_y = zero(T);  syz_z = zero(T)
        for i in 1:N
            sxy_x += cx[i] * (sxy[x+i, y, z] - sxy[x-(i-1), y, z])
            syy_y += cy[i] * (syy[x, y+(i-1), z] - syy[x, y-i, z])
            syz_z += cz[i] * (syz[x, y, z+i] - syz[x, y, z-(i-1)])
        end

        # update cpml variables
        if pml_lookup[x, y, z] > 0
            pml_idx = pml_lookup[x, y, z]
            sxy_x_pml[pml_idx] = x_full[2, x] * sxy_x_pml[pml_idx] + x_full[1, x] * sxy_x
            syy_y_pml[pml_idx] = y_half[2, y] * syy_y_pml[pml_idx] + y_half[1, y] * syy_y
            syz_z_pml[pml_idx] = z_full[2, z] * syz_z_pml[pml_idx] + z_full[1, z] * syz_z
            sxy_x = sxy_x / x_full[3, x] + sxy_x_pml[pml_idx]
            syy_y = syy_y / y_half[3, y] + syy_y_pml[pml_idx]
            syz_z = syz_z / z_full[3, z] + syz_z_pml[pml_idx]
        end

        # update fields
        vy[x, y, z] += dt/rhoeff * (sxy_x + syy_y + syz_z)
    end
end

@kernel inbounds=true function _vz_3d!(
        vz, sxz, syz, szz,
        c_tensors, c_lookup, pml_lookup,
        sxz_x_pml, syz_y_pml, szz_z_pml,
        x_full, y_full, z_half,
        cx::NTuple{N, T}, cy::NTuple{N, T}, cz::NTuple{N, T}, dt::T,
        lo::NTuple{3, Int}, hi::NTuple{3, Int}) where {N, T}

    x, y, z = @index(Global, NTuple)

    if lo[1] <= x <= hi[1] && lo[2] <= y <= hi[2] && lo[3] <= z <= hi[3]

        # vz sits at (x, y, z-1/2): average over the 2 neighbouring model nodes
        rhoeff = T(0.5) * (c_tensors[c_lookup[x, y, z-1]].rho + c_tensors[c_lookup[x, y, z]].rho)

        # spatial derivatives
        sxz_x = zero(T);  syz_y = zero(T);  szz_z = zero(T)
        for i in 1:N
            sxz_x += cx[i] * (sxz[x+i, y, z] - sxz[x-(i-1), y, z])
            syz_y += cy[i] * (syz[x, y+i, z] - syz[x, y-(i-1), z])
            szz_z += cz[i] * (szz[x, y, z+(i-1)] - szz[x, y, z-i])
        end

        # update cpml variables
        if pml_lookup[x, y, z] > 0
            pml_idx = pml_lookup[x, y, z]
            sxz_x_pml[pml_idx] = x_full[2, x] * sxz_x_pml[pml_idx] + x_full[1, x] * sxz_x
            syz_y_pml[pml_idx] = y_full[2, y] * syz_y_pml[pml_idx] + y_full[1, y] * syz_y
            szz_z_pml[pml_idx] = z_half[2, z] * szz_z_pml[pml_idx] + z_half[1, z] * szz_z
            sxz_x = sxz_x / x_full[3, x] + sxz_x_pml[pml_idx]
            syz_y = syz_y / y_full[3, y] + syz_y_pml[pml_idx]
            szz_z = szz_z / z_half[3, z] + szz_z_pml[pml_idx]
        end

        # update fields
        vz[x, y, z] += dt/rhoeff * (sxz_x + syz_y + szz_z)
    end
end

# KERNEL DISPATCHER
function _launch(kernel_fn, backend, block_size, ndrange, args...)
    k = kernel_fn(backend, block_size)
    k(args...; ndrange=ndrange)
end

function update_velocities!(fields::Fields2D, pml::CPML2D,
                             elastic::Elastic, domain::Domain{2},
                             time::SimTime, c_fd,
                             backend, block_size)
    nx, nz = domain.shape
    cx, cz = c_fd
    dt  = time.dt
    N   = length(cx)
    ctens = elastic.c_tensors
    clu   = elastic.c_lookup
    plu   = domain.pml_lookup
    nr    = (nx, nz)

    lo, hi = grid_bounds(stagger(domain).vx, domain, N)
    _launch(_vx_2d!, backend, block_size, nr,
            fields.vx, fields.sxx, fields.sxz,
            ctens, clu, plu,
            pml.sxx_x, pml.sxz_z,
            pml.x_half, pml.z_full,
            cx, cz, dt, lo, hi)

    lo, hi = grid_bounds(stagger(domain).vz, domain, N)
    _launch(_vz_2d!, backend, block_size, nr,
            fields.vz, fields.sxz, fields.szz,
            ctens, clu, plu,
            pml.sxz_x, pml.szz_z,
            pml.x_full, pml.z_half,
            cx, cz, dt, lo, hi)
end


function update_stresses!(fields::Fields2D, pml::CPML2D,
                           elastic::Elastic, domain::Domain{2},
                           time::SimTime, c_fd,
                           backend, block_size)
    nx, nz = domain.shape
    cx, cz = c_fd
    dt  = time.dt
    N   = length(cx)
    ctens = elastic.c_tensors
    clu   = elastic.c_lookup
    plu   = domain.pml_lookup
    nr    = (nx, nz)

    lo, hi = grid_bounds(stagger(domain).normal, domain, N)
    _launch(_sxx_szz_2d!, backend, block_size, nr,
            fields.sxx, fields.szz, fields.vx, fields.vz,
            ctens, clu, plu,
            pml.vx_x, pml.vz_z,
            pml.x_full, pml.z_full,
            cx, cz, dt, lo, hi)

    lo, hi = grid_bounds(stagger(domain).sxz, domain, N)
    _launch(_sxz_2d!, backend, block_size, nr,
            fields.sxz, fields.vx, fields.vz,
            ctens, clu, plu,
            pml.vz_x, pml.vx_z,
            pml.x_half, pml.z_half,
            cx, cz, dt, lo, hi)
end


function update_velocities!(fields::Fields3D, pml::CPML3D,
                             elastic::Elastic, domain::Domain{3},
                             time::SimTime, c_fd,
                             backend, block_size)
    nx, ny, nz = domain.shape
    cx, cy, cz = c_fd
    dt  = time.dt
    N   = length(cx)
    ctens = elastic.c_tensors
    clu   = elastic.c_lookup
    plu   = domain.pml_lookup
    nr    = (nx, ny, nz)

    lo, hi = grid_bounds(stagger(domain).vx, domain, N)
    _launch(_vx_3d!, backend, block_size, nr,
            fields.vx, fields.sxx, fields.sxy, fields.sxz,
            ctens, clu, plu,
            pml.sxx_x, pml.sxy_y, pml.sxz_z,
            pml.x_half, pml.y_full, pml.z_full,
            cx, cy, cz, dt, lo, hi)

    lo, hi = grid_bounds(stagger(domain).vy, domain, N)
    _launch(_vy_3d!, backend, block_size, nr,
            fields.vy, fields.sxy, fields.syy, fields.syz,
            ctens, clu, plu,
            pml.sxy_x, pml.syy_y, pml.syz_z,
            pml.x_full, pml.y_half, pml.z_full,
            cx, cy, cz, dt, lo, hi)

    lo, hi = grid_bounds(stagger(domain).vz, domain, N)
    _launch(_vz_3d!, backend, block_size, nr,
            fields.vz, fields.sxz, fields.syz, fields.szz,
            ctens, clu, plu,
            pml.sxz_x, pml.syz_y, pml.szz_z,
            pml.x_full, pml.y_full, pml.z_half,
            cx, cy, cz, dt, lo, hi)
end


function update_stresses!(fields::Fields3D, pml::CPML3D,
                           elastic::Elastic, domain::Domain{3},
                           time::SimTime, c_fd,
                           backend, block_size)
    nx, ny, nz = domain.shape
    cx, cy, cz = c_fd
    dt  = time.dt
    N   = length(cx)
    ctens = elastic.c_tensors
    clu   = elastic.c_lookup
    plu   = domain.pml_lookup
    nr    = (nx, ny, nz)

    lo, hi = grid_bounds(stagger(domain).normal, domain, N)
    _launch(_sxx_syy_szz_3d!, backend, block_size, nr,
            fields.sxx, fields.syy, fields.szz,
            fields.vx, fields.vy, fields.vz,
            ctens, clu, plu,
            pml.vx_x, pml.vy_y, pml.vz_z,
            pml.x_full, pml.y_full, pml.z_full,
            cx, cy, cz, dt, lo, hi)

    lo, hi = grid_bounds(stagger(domain).sxy, domain, N)
    _launch(_sxy_3d!, backend, block_size, nr,
            fields.sxy, fields.vx, fields.vy,
            ctens, clu, plu,
            pml.vy_x, pml.vx_y,
            pml.x_half, pml.y_half,
            cx, cy, dt, lo, hi)

    lo, hi = grid_bounds(stagger(domain).sxz, domain, N)
    _launch(_sxz_3d!, backend, block_size, nr,
            fields.sxz, fields.vx, fields.vz,
            ctens, clu, plu,
            pml.vz_x, pml.vx_z,
            pml.x_half, pml.z_half,
            cx, cz, dt, lo, hi)

    lo, hi = grid_bounds(stagger(domain).syz, domain, N)
    _launch(_syz_3d!, backend, block_size, nr,
            fields.syz, fields.vy, fields.vz,
            ctens, clu, plu,
            pml.vz_y, pml.vy_z,
            pml.y_half, pml.z_half,
            cy, cz, dt, lo, hi)
end
