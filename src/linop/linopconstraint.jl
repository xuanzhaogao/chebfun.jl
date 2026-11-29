# Port of @linopConstraint.

"""
    linopConstraint()
    linopConstraint(op, vals)

Port of the LINOPCONSTRAINT constructor: an empty constraint, or the
constraint `op * u = vals` (`op` a CHEBMATRIX of vertically concatenated
functional rows, `vals` a vector of the same length).  The preferred way to
add constraints to a linop is through `addbc` / `addConstraint`.
"""
linopConstraint() = LinopConstraint()
linopConstraint(op, vals) = LinopConstraint(op, _linopConstraint_values(vals))

_linopConstraint_values(v::Number) = [v]
_linopConstraint_values(v::AbstractArray) = vec(collect(v))
_linopConstraint_values(::Nothing) = Float64[]

# Normalise what is assigned to the `constraint`/`continuity` property of a
# LINOP (MATLAB allows `[]` or a struct with fields functional and values).
_linopConstraint_convert(v::LinopConstraint) = v
_linopConstraint_convert(::Nothing) = LinopConstraint()
_linopConstraint_convert(v::AbstractArray) =
    isempty(v) ? LinopConstraint() : error("Cannot convert $(typeof(v)) to a linopConstraint.")
_linopConstraint_convert(v::MStruct) =
    LinopConstraint(isfield(v, :functional) && v.functional !== nothing ? v.functional : ChebMatrix(),
                    isfield(v, :values) ? _linopConstraint_values(v.values) : Float64[])

Base.copy(C::LinopConstraint) = LinopConstraint(C.functional, copy(C.values))

"""`length(C)`: number of constraints in the object."""
Base.length(C::LinopConstraint) = _lc_isemptyfunc(C.functional) ? 0 : size(C.functional, 1)

"""`isempty(C)`: TRUE if no constraints in the object."""
Base.isempty(C::LinopConstraint) = _lc_isemptyfunc(C.functional)

_lc_isemptyfunc(f::Nothing) = true
_lc_isemptyfunc(f::AbstractChebMatrix) = isempty(f)
_lc_isemptyfunc(f::AbstractArray) = isempty(f)
_lc_isemptyfunc(f) = false

"""
    append(C, func[, value])

Port of linopConstraint/append: append the constraint `func*u = value`
(default value 0).  Appending an empty `func` does nothing.
"""
function append(C::LinopConstraint, func, value = 0)
    # Appending empty does nothing:
    if _cm_isempty(func)
        return C
    end
    # Check if func is of an allowed class.
    if !(func isa LinBlock || func isa AbstractChebMatrix)
        cheb_error("MATLAB:invalidType",
                   "Expected input to be one of these types:\n\nlinBlock, chebmatrix")
    end
    # Check the value.
    if !(value isa Number || value isa AbstractArray{<:Number})
        cheb_error("MATLAB:invalidType", "Expected input to be one of these types:\n\ndouble")
    end
    C = copy(C)
    C.functional = _chebmatrix_vertcat(C.functional, func)
    C.values = [C.values; _linopConstraint_values(value)]
    return C
end

"""
    uminus(C::LinopConstraint)

Negate the VALUES property of a LINOPCONSTRAINT (used at the CHEBOP level).
"""
function uminus(C::LinopConstraint)
    C = copy(C)
    C.values = -C.values
    return C
end
Base.:-(C::LinopConstraint) = uminus(C)

function Base.show(io::IO, C::LinopConstraint)
    print(io, "linopConstraint with $(length(C)) constraint(s)")
end
