# Port of @mapping/mapping.m.
#
# A Mapping holds three callables:  For (forward map [-1,1] -> domain), Der
# (its derivative) and Inv (the inverse map).  All three work on scalars and,
# through broadcasting, on arrays; Inv/For also work on ONEFUN objects (as in
# MATLAB, where `g.mapping.Inv(f.onefun)` is used by compose), because every
# dotted operation on a Chebfun object is evaluated eagerly (see
# src/compat/broadcast.jl).  Scalar sub-expressions are therefore written with
# undotted operators so that only Chebfun objects take part in broadcasting.

"""
    mapping(For, Der, Inv)
    mapping(m::Mapping)
    mapping()

MATLAB `mapping` constructor.
"""
mapping() = Mapping(nothing, nothing, nothing)
mapping(m::Mapping) = m
mapping(For, Der, Inv) = Mapping(For, Der, Inv)

"""Port of mapping/feval: evaluate the forward map."""
feval(m::Mapping, x) = m.For(x)
(m::Mapping)(x) = m.For(x)

"""
    inv(m::Mapping)

Port of mapping/inv: the inverse map (For and Inv swapped, Der inverted).
"""
function Base.inv(m::Mapping)
    D = m.Der
    return Mapping(m.Inv, x -> 1 ./ D(x), m.For)
end

"""
    mapping_linear(ends)

Port of `mapping.linear`: the affine map from [-1,1] to [a,b].
"""
function mapping_linear(ends)
    a = float(ends[1])
    b = float(ends[2])
    ba = b - a
    For = y -> b .* (y .+ 1) ./ 2 .+ a .* (1 .- y) ./ 2
    Der = y -> ba / 2 .+ 0 .* y
    Inv = x -> (x .- a) ./ ba .- (b .- x) ./ ba
    return Mapping(For, Der, Inv)
end

"""
    mapping_unbounded(ends)

Port of `mapping.unbounded`: maps from [-1,1] to [-Inf,Inf], [-Inf,b] or
[a,Inf].
"""
function mapping_unbounded(ends)
    a = float(ends[1])
    b = float(ends[2])
    # Default map parameters:
    s = 1.0
    c = 0.0
    if a == -Inf && b == Inf
        s5 = 5 * s
        s25 = 25 * s^2
        For = y -> s5 .* y ./ (1 .- min.(y .^ 2, 1)) .+ c
        Inv = x -> 2 .* x ./ (s5 .+ sqrt.(s25 .+ 4 .* x .^ 2))
        Der = y -> s5 .* (1 .+ y .^ 2) ./ (1 .- y .^ 2) .^ 2
    elseif a == -Inf
        s15 = 15 * s
        s30 = 15 * s * 2
        For = y -> s15 .* (y .- 1) ./ (y .+ 1) .+ b
        Inv = x -> (s15 .+ x .- b) ./ (s15 .- x .+ b)
        Der = y -> s30 ./ (y .+ 1) .^ 2
    elseif b == Inf
        s15 = 15 * s
        m15 = -15 * s
        s30 = 15 * s * 2
        For = y -> s15 .* (y .+ 1) ./ (1 .- y) .+ a
        Inv = x -> (m15 .+ x .- a) ./ (s15 .+ x .- a)
        Der = y -> s30 ./ (y .- 1) .^ 2
    else
        cheb_error("CHEBFUN:UNBNDFUN:createMap:input", "Error: Check input.")
    end
    return Mapping(For, Der, Inv)
end
