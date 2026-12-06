# Port of @treeVar/treeVar.m (class definition and its methods),
# @treeVar/univariate.m and @treeVar/bivariate.m.
#
# The TREEVAR class is used by the CHEBOP class to convert higher order ODEs
# to coupled systems of first order ODEs, which can then be solved using one
# of the time-stepping solvers.  This is done by evaluating the functions in
# the .OP field of the CHEBOP with TREEVAR arguments, which constructs a
# syntax tree of the mathematical expression describing the operator.
#
# A syntax tree is an MStruct with fields METHOD (the MATLAB name of the
# method that constructed the variable, a String), NUMARGS, DIFFORDER (a
# Vector{Int}, one entry per base variable), HEIGHT, ID (a Vector{Bool}),
# HASTERMS, and CENTER (unary methods) or LEFT/RIGHT (binary methods).  The
# children are trees, numbers or CHEBFUNs.  MATLAB's empty tree `[]` is
# `nothing`.

# MATLAB isstruct / isempty for syntax trees.
_treeVar_isstruct(x) = x isa MStruct
_treeVar_isempty(x) = x === nothing || (x isa AbstractArray && isempty(x))

"""
    t = treeVar(IDvec, domain)
    t = treeVar()

Port of the TREEVAR constructor: `IDvec` is a Boolean vector corresponding to
the order of variables in the problem (`[1 0]` is the first of two
variables) and `domain` the interval the problem is specified on.  Without
arguments, `IDvec = 1` and `domain = [-1, 1]`.

Example (coupled IVP u'' + v = 1, u + v' = x on [0, 5]):
    u = treeVar([1, 0], [0, 5]); v = treeVar([0, 1], [0, 5])
"""
function treeVar(IDvec, domain)
    obj = TreeVar(nothing, _adchebfun_dom(domain))
    ID = Bool[x != 0 for x in vec(collect(IDvec))]
    # Initialise a syntax tree for a base variable:
    obj.tree = MStruct(:method => "constr", :numArgs => 0,
                       :diffOrder => zeros(Int, length(ID)), :height => 0, :ID => ID,
                       :hasTerms => 0)
    return obj
end
treeVar() = treeVar(1, [-1, 1])

Base.copy(t::TreeVar) = TreeVar(t.tree, t.domain)
Base.isempty(::TreeVar) = false
numel(::TreeVar) = 1

function Base.setproperty!(t::TreeVar, k::Symbol, v)
    if k === :domain
        return setfield!(t, k, Float64.(vec(collect(v))))
    end
    return setfield!(t, k, v)
end

# Broadcasting (MATLAB elementwise operators on TREEVARs): eager.
chebbroadcastable(::Type{TreeVar}) = true
Base.BroadcastStyle(::Type{TreeVar}) = ChebStyle()
Base.broadcastable(t::TreeVar) = t

"""
    treeOut = _treeVar_univariate(treeIn, method)

Port of the private static method treeVar.univariate: the syntax tree of the
univariate METHOD applied to TREEIN (the tree up to that point becomes the
center node).
"""
function _treeVar_univariate(treeIn, method)
    return MStruct(:method => method, :numArgs => 1, :center => treeIn,
                   :diffOrder => treeIn.diffOrder, :height => treeIn.height + 1,
                   :ID => treeIn.ID, :hasTerms => treeIn.hasTerms)
end

"""
    treeOut = _treeVar_bivariate(leftTree, rightTree, method, type)

Port of the private static method treeVar.bivariate: the syntax tree of the
bivariate METHOD; TYPE is 0 (only the left argument is a TREEVAR), 1 (only
the right one) or 2 (both).
"""
function _treeVar_bivariate(leftTree, rightTree, method, type)
    isPM = method in ("plus", "minus")
    if type == 2
        # Both LEFTTREE and RIGHTTREE were TREEVAR objects.
        return MStruct(:method => method, :numArgs => 2,
                       :left => leftTree, :right => rightTree,
                       :diffOrder => max.(leftTree.diffOrder, rightTree.diffOrder),
                       :ID => leftTree.ID .| rightTree.ID,
                       :height => max(leftTree.height, rightTree.height) + 1,
                       :hasTerms => isPM || _treeVar_true(leftTree.hasTerms) ||
                                    _treeVar_true(rightTree.hasTerms))
    elseif type == 1
        # Only RIGHTTREE was a TREEVAR.
        return MStruct(:method => method, :numArgs => 2,
                       :left => leftTree, :right => rightTree,
                       :diffOrder => rightTree.diffOrder,
                       :height => rightTree.height + 1,
                       :ID => rightTree.ID,
                       :hasTerms => isPM || _treeVar_true(rightTree.hasTerms))
    else
        # Only LEFTTREE was a TREEVAR.
        return MStruct(:method => method, :numArgs => 2,
                       :left => leftTree, :right => rightTree,
                       :diffOrder => leftTree.diffOrder,
                       :height => leftTree.height + 1,
                       :ID => leftTree.ID,
                       :hasTerms => isPM || _treeVar_true(leftTree.hasTerms))
    end
end
_treeVar_true(x) = x != 0

# ----------------------------------------------------- univariate methods --
# (MATLAB treeVar methods that build a univariate tree; acosh, erf, ... are
# not treeVar methods in MATLAB.)
for fn in (:abs, :acos, :acosd, :acot, :acoth, :acsc, :acscd, :acsch, :airy, :asec,
           :asecd, :asech, :asin, :asind, :asinh, :atan, :atand, :atanh, :conj, :cos,
           :cosd, :cosh, :cot, :cotd, :coth, :csc, :cscd, :csch, :exp, :expm1, :imag,
           :log, :log10, :log2, :log1p, :pow2, :real, :sec, :secd, :sech, :sin, :sind,
           :sinh, :sqrt, :tan, :tand, :tanh, :uminus, :uplus)
    name = String(fn)
    @eval begin
        @doc $("""
            $(name)(f::TreeVar)

        Port of treeVar/$(name): a TREEVAR whose syntax tree has the univariate
        method `$(name)` at the top.
        """)
        function $fn(f::TreeVar)
            f = copy(f)
            f.tree = _treeVar_univariate(f.tree, $name)
            return f
        end
    end
end
Base.:-(f::TreeVar) = uminus(f)
Base.:+(f::TreeVar) = uplus(f)

"""
    diff(f::TreeVar, k=1)

Port of treeVar/diff: derivative of a TREEVAR.  Only the unknown functions
themselves may be differentiated (not e.g. `diff(-u)`, `diff(sin(u))` or
`diff(x.*u)`).
"""
function Base.diff(f::TreeVar, k::Integer = 1)
    # We don't support any arguments inside diff except purely the unknown
    # functions.
    if !(f.tree.method == "constr" && f.tree.height == 0)
        cheb_error("CHEBFUN:TREEVAR:diff:diffArguments",
                   "For first order formulation, the diff method does currently not " *
                   "support arguments other than simply the unknown functions. For " *
                   "example, diff(-u), diff(sin(u)) and diff(x*u) are unsupported. " *
                   "Please reformulate problem or see \"help cheboppref\" for how to " *
                   "switch to global methods")
    end
    f = copy(f)
    # The derivative syntax tree.
    f.tree = MStruct(:method => "diff", :numArgs => 2,
                     :left => f.tree, :right => Int(k),
                     :diffOrder => f.tree.diffOrder .+ Int(k) .* f.tree.ID,
                     :height => f.tree.height + 1,
                     :ID => f.tree.ID,
                     :hasTerms => f.tree.hasTerms)
    return f
end

# ------------------------------------------------------ bivariate methods --
const _TVOther = Union{Number,AbstractArray{<:Number},ChebFun,Quasimatrix}

for (fn, name) in ((:plus, "plus"), (:minus, "minus"), (:power, "power"),
                   (:rdivide, "rdivide"), (:times, "times"))
    @eval begin
        @doc $("""
            $(name)(f, g)

        Port of treeVar/$(name): a TREEVAR whose syntax tree has the bivariate
        method `$(name)` at the top (arguments TREEVARs, CHEBFUNs or scalars).
        """)
        function $fn(f::TreeVar, g::TreeVar)
            h = treeVar()
            # TREEVAR op TREEVAR
            h.tree = _treeVar_bivariate(f.tree, g.tree, $name, 2)
            h.domain = _treeVar_updateDomain(f, g)
            return h
        end
        function $fn(f::_TVOther, g::TreeVar)
            h = treeVar()
            # (CHEBFUN/SCALAR) op TREEVAR
            h.tree = _treeVar_bivariate(f, g.tree, $name, 1)
            h.domain = _treeVar_updateDomain(f, g)
            return h
        end
        function $fn(f::TreeVar, g::_TVOther)
            h = treeVar()
            # TREEVAR op (CHEBFUN/SCALAR)
            h.tree = _treeVar_bivariate(f.tree, g, $name, 0)
            h.domain = _treeVar_updateDomain(f, g)
            return h
        end
    end
end

"""
    mtimes(f, g)  /  f * g

Port of treeVar/mtimes: only SCALAR*TREEVAR and TREEVAR*SCALAR are
supported (not CHEBFUN*TREEVAR).
"""
function _treeVar_mtimes(f, g)
    if _adchebfun_isnumeric(f) || _adchebfun_isnumeric(g)
        h = times(f, g)
        h.domain = _treeVar_updateDomain(f, g)
        return h
    else
        cheb_error("Dimension mismatch")
    end
end
mtimes(f::TreeVar, g::TreeVar) = _treeVar_mtimes(f, g)
mtimes(f::TreeVar, g::_TVOther) = _treeVar_mtimes(f, g)
mtimes(f::_TVOther, g::TreeVar) = _treeVar_mtimes(f, g)

"""
    mrdivide(f, g)  /  f / g

Port of treeVar/mrdivide: only (SCALAR/TREEVAR)/(SCALAR/TREEVAR) is
supported.
"""
function _treeVar_mrdivide(f, g)
    if _adchebfun_isnumeric(f) || _adchebfun_isnumeric(g)
        h = rdivide(f, g)
        h.domain = _treeVar_updateDomain(f, g)
        return h
    else
        cheb_error("Dimension mismatch")
    end
end
mrdivide(f::TreeVar, g::TreeVar) = _treeVar_mrdivide(f, g)
mrdivide(f::TreeVar, g::_TVOther) = _treeVar_mrdivide(f, g)
mrdivide(f::_TVOther, g::TreeVar) = _treeVar_mrdivide(f, g)

# Julia operators with MATLAB meaning.
for (jop, mop) in ((:+, :plus), (:-, :minus), (:*, :mtimes), (:/, :mrdivide))
    @eval begin
        Base.$jop(f::TreeVar, g::TreeVar) = $mop(f, g)
        Base.$jop(f::TreeVar, g::_TVOther) = $mop(f, g)
        Base.$jop(f::_TVOther, g::TreeVar) = $mop(f, g)
    end
end

"""
    _treeVar_updateDomain(f, g)

Port of the private method treeVar/updateDomain: update the domain in case
we encounter new breakpoints.
"""
function _treeVar_updateDomain(f, g)
    if _adchebfun_isnumeric(f)
        return _adchebfun_dom(g.domain)
    elseif _adchebfun_isnumeric(g)
        return _adchebfun_dom(f.domain)
    else
        return _adchebfun_union(_adchebfun_dom(f.domain), _adchebfun_dom(g.domain))
    end
end
_adchebfun_dom(d::TreeVar) = d.domain

# ------------------------------------------------ unsupported operations --
"""Port of treeVar/compose: not supported (an error is thrown)."""
compose(f::TreeVar, varargin...) =
    cheb_error("CHEBFUN:TREEVAR:COMPOSE:notSupported",
               "Compose is not supported in treeVar. Please specify conditions via N.BC rather than N.LBC/RBC.")

"""Port of treeVar/cumsum: not supported (an error is thrown)."""
Base.cumsum(f::TreeVar, varargin...) =
    cheb_error("CHEBFUN:TREEVAR:cumsum:notSupported",
               "First order reformulation does not support integral equations.\nPlease specify conditions via N.BC rather than N.LBC/RBC.")

"""Port of treeVar/sum: not supported (an error is thrown)."""
Base.sum(f::TreeVar, varargin...) =
    cheb_error("CHEBFUN:TREEVAR:cumsum:notSupported",
               "First order reformulation does not support integral equations.\nPlease specify conditions via N.BC rather than N.LBC/RBC.")

"""Port of treeVar/feval: not supported (an error is thrown)."""
feval(f::TreeVar, varargin...) =
    cheb_error("CHEBFUN:TREEVAR:FEVAL:notSupported",
               "Feval is not supported in treeVar. Please specify conditions via N.BC rather than N.LBC/RBC.")

"""Port of treeVar/fred: not supported (an error is thrown)."""
fred(K, f::TreeVar, varargin...) =
    cheb_error("CHEBFUN:TREEVAR:FRED:notSupported",
               "Fred is not supported in treeVar. Please specify conditions via N.BC rather than N.LBC/RBC.")

"""Port of treeVar/volt: not supported (an error is thrown)."""
volt(K, f::TreeVar, varargin...) =
    cheb_error("CHEBFUN:TREEVAR:VOLT:notSupported",
               "Volt is not supported in treeVar. Please specify conditions via N.BC rather than N.LBC/RBC.")

# Port of treeVar/subsref: t(...) is not supported (this forces CHEBOP to use
# solvebvp rather than solveivp for operators involving compositions).
(t::TreeVar)(varargin...) =
    cheb_error("CHEBFUN:TREEVAR:SUBSREF:notSupported", "t() is not supported in treeVar.")

# -------------------------------------------------------- display / plot --
"""
    s = print(t::TreeVar[, varNames[, indentStr]])

Port of treeVar/print: text rendering of the syntax tree of `t` (returns the
string, see `treeVar_printTree`).
"""
Base.print(t::TreeVar, varNames::Union{Nothing,AbstractArray,Tuple,NamedTuple} = nothing,
           indentStr::Union{Nothing,AbstractString} = nothing) =
    treeVar_printTree(t.tree, varNames, indentStr)

# Port of treeVar/disp.
function Base.show(io::IO, ::MIME"text/plain", u::TreeVar)
    println(io, "treeVar with tree:")
    print(io, treeVar_printTree(u.tree))
    println(io, "and the domain:")
    print(io, u.domain)
end
function Base.show(io::IO, ::MIME"text/plain", u::AbstractVector{TreeVar})
    println(io, "Array-valued treeVar, with trees:")
    for treeCounter in eachindex(u)
        println(io, "tree ", treeCounter)
        print(io, treeVar_printTree(u[treeCounter].tree))
    end
    println(io, "and the domain:")
    print(io, u[1].domain)
end
Base.show(io::IO, u::TreeVar) = print(io, "treeVar(", u.tree.method, ", domain ", u.domain, ")")
