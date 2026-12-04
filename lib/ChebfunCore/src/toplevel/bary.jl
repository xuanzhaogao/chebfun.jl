"""
    bary(x, fvals, xk=chebpts2(n), vk=barywts2(n))

Port of bary.m: barycentric interpolation of the values `fvals` (n x m) at
nodes `xk` with weights `vk`, evaluated at `x`.  Returns a Vector for m == 1 and
vector `x`, else a length(x) x m Matrix (scalar x and m == 1 gives a scalar).
"""
function bary(x, fvals::AbstractVecOrMat, xk = nothing, vk = nothing)
    F = fvals isa AbstractVector ? reshape(fvals, :, 1) : fvals
    n, m = size(F)
    if xk === nothing
        xk = chebpts(ChebTech2, n)
    end
    if vk === nothing
        vk = barywts(ChebTech2, n)
    end
    scalarx = x isa Number
    xv = scalarx ? [x] : vec(x)
    sizex = scalarx ? () : size(x)
    if isempty(xv)
        return scalarx ? x : copy(x)
    end
    T = promote_type(eltype(F), eltype(xv), eltype(vk), Float64)
    if n == 1
        fx = repeat(Matrix{T}(F), length(xv), 1)
    elseif any(isnan, F)
        fx = fill(T(NaN), length(xv), m)
    elseif length(xv) < 4 * length(xk)
        fx = zeros(T, length(xv), m)
        for j in eachindex(xv)
            xx = vk ./ (xv[j] .- xk)
            fx[j, :] = (transpose(xx) * F) ./ sum(xx)
        end
    else
        num = zeros(T, length(xv), m)
        denom = zeros(T, length(xv))
        for j in eachindex(xk)
            tmp = vk[j] ./ (xv .- xk[j])
            num .+= tmp .* transpose(F[j, :])
            denom .+= tmp
        end
        fx = num ./ denom
    end
    for k in findall(isnan, fx[:, 1])
        index = findfirst(==(xv[k]), xk)
        if index !== nothing
            fx[k, :] = F[index, :]
        end
    end
    if m == 1
        scalarx && return fx[1, 1]
        return length(sizex) == 1 ? vec(fx) : reshape(fx, sizex)
    end
    return fx
end
