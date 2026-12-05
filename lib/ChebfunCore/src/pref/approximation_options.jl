@enum _ApproximationMode::UInt8 begin
    _NestedRefinement
    _ResamplingRefinement
    _StandardConvergence
    _ClassicConvergence
    _StrictConvergence
    _LooseConvergence
    _PlateauConvergence
end

_chebtech_refinement(mode) = mode
function _chebtech_refinement(mode::Union{AbstractString,Symbol})
    name = lowercase(String(mode))
    name == "nested" && return _NestedRefinement
    name == "resampling" && return _ResamplingRefinement
    throw(ArgumentError("unknown refinement strategy '$mode'"))
end

_chebtech_convergence(mode) = mode
function _chebtech_convergence(mode::Union{AbstractString,Symbol})
    name = lowercase(String(mode))
    name == "standard" && return _StandardConvergence
    name == "classic" && return _ClassicConvergence
    name == "strict" && return _StrictConvergence
    name == "loose" && return _LooseConvergence
    name == "plateau" && return _PlateauConvergence
    throw(ArgumentError("unknown convergence strategy '$mode'"))
end

"""
    ApproximationOptions([R=Float64]; rtol=eps(R), min_samples=17,
                         max_length=65537, fixed_length=nothing,
                         extrapolate=false, sample_test=true, turbo=false,
                         refinement=:nested, convergence=:standard)

Options for a local approximation. The tolerance is a real scalar or a
copied vector of component tolerances. Built-in strategies accept names.
Custom strategies are stored with their callable type.
"""
struct ApproximationOptions{R,E<:Union{R,Vector{R}},F,H}
    rtol::E
    min_samples::Int
    max_length::Int
    fixed_length::Union{Nothing,Int}
    extrapolate::Bool
    sample_test::Bool
    turbo::Bool
    refinement::F
    convergence::H

    function ApproximationOptions(::Type{R}=Float64; rtol=eps(R), min_samples=17,
                                  max_length=65537, fixed_length=nothing, extrapolate=false,
                                  sample_test=true, turbo=false, refinement=_NestedRefinement,
                                  convergence=_StandardConvergence) where {R<:AbstractFloat}
        tol = _chebtech_option_tol(R, rtol)
        f, h = _chebtech_refinement(refinement), _chebtech_convergence(convergence)
        return new{R,typeof(tol),typeof(f),typeof(h)}(tol, Int(min_samples), Int(max_length),
               fixed_length === nothing ? nothing : Int(fixed_length),
               Bool(extrapolate), Bool(sample_test), Bool(turbo), f, h)
    end
end

ApproximationOptions{R}(; kwargs...) where {R<:AbstractFloat} = ApproximationOptions(R; kwargs...)

_chebtech_option_tol(::Type{R}, tol::Real) where {R} = R(tol)
_chebtech_option_tol(::Type{R}, tol::AbstractVector{<:Real}) where {R} = Vector{R}(tol)

_chebtech_legacy_family(::Type{Chebyshev1}) = ChebTech1
_chebtech_legacy_family(::Type{Chebyshev2}) = ChebTech2
_chebtech_legacy_family(::Type{FourierSeries}) = TrigTech
_chebtech_legacy_family(T::Type{<:Union{ChebTech,TrigTech}}) = T

ApproximationOptions(::Type{<:Union{_ChebyshevSeries,ChebTech}}, R::Type{<:AbstractFloat}=Float64; kwargs...) =
    ApproximationOptions(R; kwargs...)
ApproximationOptions(::Union{Type{TrigTech},Type{FourierSeries}}, R::Type{<:AbstractFloat}=Float64; max_length=65536, kwargs...) =
    ApproximationOptions(R; max_length, kwargs...)

"""
    ApproximationOptions(family, legacy[, overrides]; precision=Float64)

Normalize legacy technology preferences once. The requested technology
supplies base defaults. A preference tree adds its selected technology
defaults and stored overrides. Per-call overrides take precedence.
"""
function ApproximationOptions(family, legacy::Union{ChebfunPref,TechPrefsProxy,MStruct},
                              overrides::Union{Nothing,MStruct}=nothing;
                              precision::Type{<:AbstractFloat}=Float64)
    T = _chebtech_legacy_family(family)
    p = if overrides === nothing
        techPref(T, legacy)
    else
        selected = legacy isa TechPrefsProxy ? getfield(legacy, :pref) : legacy
        P = selected isa ChebfunPref ? _prefList(selected).tech : T
        stored = _chebtech_stored_prefs(selected)
        if P === T
            techPref(T, chebpref_mergePrefStructs(stored, overrides))
        else
            # Validate each layer against the technology that owns it.
            inherited = techPref(P, stored)
            merged = techPref(T, overrides)
            for name in fieldnames_m(inherited)
                isfield(overrides, name) || setproperty!(merged, name, getproperty(inherited, name))
            end
            merged
        end
    end
    fixed = _isemptyval(p.fixedLength) || isnan(p.fixedLength) ? nothing : Int(p.fixedLength)
    tol = p.chebfuneps
    tol = tol isa AbstractMatrix ? vec(tol) : tol
    return ApproximationOptions(precision; rtol=tol, min_samples=p.minSamples, max_length=p.maxLength,
        fixed_length=fixed, extrapolate=_prefbool(:extrapolate, p.extrapolate),
        sample_test=_prefbool(:sampleTest, p.sampleTest),
        turbo=T <: ChebTech && _prefbool(:useTurbo, p.useTurbo),
        refinement=p.refinementFunction, convergence=_chebtech_legacy_convergence(T, p.happinessCheck))
end

_chebtech_stored_prefs(p::ChebfunPref) = _prefList(p).techPrefs
_chebtech_stored_prefs(p::MStruct) = p

_chebtech_legacy_convergence(T, mode) = mode
function _chebtech_legacy_convergence(::Type{<:ChebTech}, mode::Union{AbstractString,Symbol})
    name = Symbol(mode)
    return isdefined(@__MODULE__, name) && !(name in (:standard, :classic, :strict, :loose, :plateau)) ?
           getfield(@__MODULE__, name) : mode
end
