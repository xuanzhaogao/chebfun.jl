"""
Spatial part of a time-dependent PDE `u_t = L(u) + N(u)`.

The concrete operators are `SpinOp` (1D), `SpinOp2` (2D), `SpinOp3` (3D),
and `SpinOpSphere` (unit sphere). Their public fields are `domain`, `tspan`,
`init`, `lin` and `nonlin`. The `numVars` property gives the number of
unknown functions.
"""
abstract type SpinOperator end

mutable struct SpinOp <: SpinOperator
    domain::Vector{Float64}
    init::Any
    lin::Any
    nonlin::Any
    tspan::Vector{Float64}
end

mutable struct SpinOp2 <: SpinOperator
    domain::Vector{Float64}
    init::Any
    lin::Any
    nonlin::Any
    tspan::Vector{Float64}
end

mutable struct SpinOp3 <: SpinOperator
    domain::Vector{Float64}
    init::Any
    lin::Any
    nonlin::Any
    tspan::Vector{Float64}
end

mutable struct SpinOpSphere <: SpinOperator
    domain::Vector{Float64}
    init::Any
    lin::Any
    nonlin::Any
    tspan::Vector{Float64}
end

# Used to extract the constant coefficients of Laplacian powers.
struct _SpinOpHarmonicProbe{T<:Number}
    active::NTuple{5,Bool}
    used::BitSet
    value::T
end

"""Abstract type for the preferences of time-dependent PDE solvers."""
abstract type SpinPreference end

"""Preferences for `spin`. Construct with `spinpref()`."""
mutable struct SpinPref <: SpinPreference
    dataplot::Any
    dealias::Any
    iterplot::Any
    Nplot::Any
    plot::Any
    scheme::Any
    M::Any
    Ylim::Any
end

"""Preferences for `spin2`. Construct with `spinpref2()`."""
mutable struct SpinPref2 <: SpinPreference
    dataplot::Any
    dealias::Any
    iterplot::Any
    Nplot::Any
    plot::Any
    scheme::Any
    Clim::Any
    colormap::Any
    M::Any
    view::Any
end

"""Preferences for `spin3`. Construct with `spinpref3()`."""
mutable struct SpinPref3 <: SpinPreference
    dataplot::Any
    dealias::Any
    iterplot::Any
    Nplot::Any
    plot::Any
    scheme::Any
    Clim::Any
    colormap::Any
    M::Any
    slices::Any
end

"""Preferences for `spinsphere`. Construct with `spinprefsphere()`."""
mutable struct SpinPrefSphere <: SpinPreference
    dataplot::Any
    dealias::Any
    iterplot::Any
    Nplot::Any
    plot::Any
    scheme::Any
    Clim::Any
    colormap::Any
    grid::Any
    view::Any
end

"""
    SpinScheme

Abstract time-stepping scheme. Its implementations are exponential integrators
([`ExpInteg`](@ref)) and implicit-explicit schemes ([`Imex`](@ref)).
"""
abstract type SpinScheme end

"""An exponential integrator for `spin`, `spin2`, and `spin3`. See [`expinteg`](@ref)."""
mutable struct ExpInteg <: SpinScheme
    stages::Int
    order::Int
    scheme::String
    steps::Int
end

"""An implicit-explicit integrator for `spinsphere`. See [`imex`](@ref)."""
mutable struct Imex <: SpinScheme
    stages::Int
    order::Int
    scheme::String
    steps::Int
end

Base.copy(K::SpinScheme) = shallowcopy(K)
