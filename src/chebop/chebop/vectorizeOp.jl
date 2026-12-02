# Port of @chebop/vectorizeOp.m.

struct _ChebopVectorized{F,G} <: Function
    original::F
    vectorized::G
end

(f::_ChebopVectorized)(args...) = f.vectorized(args...)

# Keep arity and indexing information from the original anonymous function.
_chebop_nargin(f::_ChebopVectorized) = _chebop_nargin(f.original)
_treeVar_nargin(f::_ChebopVectorized) = _treeVar_nargin(f.original)
_chebop_argnames(f::_ChebopVectorized) = _chebop_argnames(f.original)
_chebop_maxIndexUsed(f::_ChebopVectorized, argpos::Integer) =
    _chebop_maxIndexUsed(f.original, argpos)

# Julia can lower a*b*c to one call. Apply each MATLAB .* in order so
# a numeric prefix is evaluated before dispatching on a Chebfun operand.
_chebop_vectorizedMultiply(a, b, rest...) =
    foldl((x, y) -> x .* y, rest; init = a .* b)
_chebop_vectorizedDivide(a, b) = a ./ b
_chebop_vectorizedPower(a, b) = a .^ b
_chebop_vectorizedLiteralPower(op, a, p) = broadcast(Base.literal_pow, Ref(op), a, Ref(p))

"""
    funOut = chebop_vectorizeOp(funIn)

Vectorize the `*`, `/` and `^` operations in an anonymous CHEBOP function,
preserving its captured parameters. Named function handles and anonymous
functions with no operations to vectorize are returned unchanged.
"""
function chebop_vectorizeOp(funIn)
    funIn isa Function || return funIn
    startswith(String(nameof(funIn)), "#") || return funIn
    ms = methods(funIn)
    length(ms) == 1 || return funIn
    m = only(ms)
    ci = Base.uncompressed_ast(m)
    ci isa Core.CodeInfo || return funIn
    body = [_chebop_vectorizeCalls(stmt, ci.code) for stmt in ci.code]
    all(i -> body[i] === ci.code[i], eachindex(body)) && return funIn

    # Julia stores the captures on #self#. An opaque closure stores the
    # same fields in a tuple, addressed by field number.
    F = typeof(funIn)
    ci.code = [_chebop_vectorizeCaptures(stmt, F) for stmt in body]
    captures = ntuple(i -> getfield(funIn, i), fieldcount(F))
    sig = Base.tuple_type_tail(m.sig)
    nargs = m.nargs - 1
    if VERSION < v"1.12"
        # Julia 1.11's CodeInfo constructor requires inferred code. Use
        # the lowered form of @opaque to compile the rewritten body.
        loc = LineNumberNode(Int(m.line), m.file)
        method = Expr(:opaque_closure_method, nothing, nargs, m.isva, loc, ci)
        funOut = Core.eval(m.module,
            Expr(:new_opaque_closure, sig, Union{}, Any, method, map(QuoteNode, captures)...))
    else
        funOut = Core.OpaqueClosure(ci, captures...; sig, rettype = Any,
            nargs, isva = m.isva, mod = m.module, file = m.file,
            lineno = Int(m.line), isinferred = false)
    end
    return _ChebopVectorized(funIn, funOut)
end

function _chebop_vectorizeCalls(stmt, code)
    stmt isa Expr || return stmt
    if stmt.head === :call
        target = stmt.args[1]
        # Newer Julia versions lower the operator reference to its own SSA
        # statement. Rewrite the call site so dotted calls stay untouched.
        target isa Core.SSAValue && (target = code[target.id])
        if target isa GlobalRef && isdefined(target.mod, target.name)
            op = getglobal(target.mod, target.name)
            name = target.name
            newOp = name === :* && op === (*) && length(stmt.args) >= 3 ? :_chebop_vectorizedMultiply :
                    name === :/ && op === (/) ? :_chebop_vectorizedDivide :
                    name === :^ && op === (^) ? :_chebop_vectorizedPower :
                    name === :literal_pow && op === Base.literal_pow ? :_chebop_vectorizedLiteralPower :
                    nothing
            if newOp !== nothing
                args = [_chebop_vectorizeCalls(arg, code) for arg in stmt.args[2:end]]
                return Expr(:call, GlobalRef(@__MODULE__, newOp), args...)
            end
        end
    end
    args = [_chebop_vectorizeCalls(arg, code) for arg in stmt.args]
    all(i -> args[i] === stmt.args[i], eachindex(args)) && return stmt
    return Expr(stmt.head, args...)
end

function _chebop_vectorizeCaptures(stmt, F)
    stmt isa Expr || return stmt
    if stmt.head === :call && length(stmt.args) == 3 &&
            stmt.args[1] == GlobalRef(Core, :getfield) &&
            stmt.args[2] == Core.SlotNumber(1) && stmt.args[3] isa QuoteNode
        field = Base.fieldindex(F, stmt.args[3].value)
        return Expr(:call, stmt.args[1], stmt.args[2], field)
    end
    return Expr(stmt.head, map(arg -> _chebop_vectorizeCaptures(arg, F), stmt.args)...)
end
