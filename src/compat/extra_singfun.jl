# Helpers added by the singfun component (see DESIGN.md, section 1).

"""
    fdpow(x, y)

MATLAB-exact real power `x.^y`.  MATLAB evaluates real powers with fdlibm's
`pow`, which is also what openlibm's `pow` (`Base.Math.libm`) implements;
Julia's native `^` for `Float64` differs from it in the last bit for some
arguments (e.g. `10.0^-2`, `x^0.337`).  This matters for algorithms that
compare sampled values closely (singularity detection in `singfun`).

As MATLAB, a negative real base with a non-integer exponent returns a complex
result.  Complex arguments use Julia's complex power.  Arrays are handled
elementwise (MATLAB `x.^y` with scalar `y`).
"""
fdpow(x::Float64, y::Float64) =
    (x < 0 && !isinteger(y)) ? complex(x)^y :
    ccall((:pow, Base.Math.libm), Float64, (Float64, Float64), x, y)
fdpow(x::Real, y::Real) = fdpow(Float64(x), Float64(y))
fdpow(x::Number, y::Number) = x^y
function fdpow(x::AbstractArray{<:Real}, y::Real)
    if !isinteger(y) && any(<(0), x)
        return complex.(float.(x)) .^ y
    end
    return [fdpow(v, y) for v in x]
end
fdpow(x::AbstractArray, y::Number) = x .^ y
