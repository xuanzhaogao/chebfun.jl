# Port of @chebop/vectorizeOp.m.

mutable struct _ChebopVectorizedBody
    method::Method
    code::Core.CodeInfo
    lock::ReentrantLock
    compiled::Union{Nothing,Tuple{UInt,Function,Union{Nothing,Type},Core.OpaqueClosure}}
end

struct _ChebopVectorized <: Function
    original::Function
    body::_ChebopVectorizedBody
end

function (f::_ChebopVectorized)(args...)
    # An opaque closure captures the method world when it is compiled.
    # Reuse it only in that world so user calls see the caller's methods.
    world = Base.tls_world_age()
    body = f.body
    m = body.method
    callTypes = m.sig isa UnionAll ? Base.typesof(f.original, args...) : nothing
    op = lock(body.lock) do
        cached = body.compiled
        # Closures created at the same nested site may have different captures.
        if cached === nothing || cached[1] != world || cached[2] !== f.original ||
                cached[3] !== callTypes
            if callTypes === nothing
                sig = Base.tuple_type_tail(m.sig)
                sparams = Core.svec()
            else
                # Resolve where-parameters using both the closure type and its
                # arguments. OpaqueClosure requires a tuple without free type
                # variables and has no method static-parameter environment.
                match = Base._which(callTypes; world, raise = false)
                (match === nothing || match.method !== m) && return f.original
                sig = Base.tuple_type_tail(callTypes)
                sparams = match.sparams
            end
            cached = (world, f.original, callTypes, _chebop_compileVectorized(f, sig, sparams))
            body.compiled = cached
        end
        return cached[4]
    end
    return op(args...)
end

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

const _ChebopNumericPowerOperand = Union{Number,AbstractArray{<:Number}}
_chebop_vectorizedPower(a, b) = a .^ b
_chebop_vectorizedPower(a::_ChebopNumericPowerOperand, b::_ChebopNumericPowerOperand) =
    mpower(a, b)
_chebop_vectorizedLiteralPower(op, a, p) = broadcast(Base.literal_pow, Ref(op), a, Ref(p))
_chebop_vectorizedLiteralPower(::typeof(^), a::_ChebopNumericPowerOperand, ::Val{p}) where {p} =
    _chebop_vectorizedPower(a, p)

# Evaluate numeric powers on the complete operands so mpower can choose the
# result's real or complex storage for the whole array.
function _chebop_vectorizedBroadcastPower(op, a, b)
    x, p = _cb_materialize(a), _cb_materialize(b)
    if op === (^) && x isa _ChebopNumericPowerOperand && p isa _ChebopNumericPowerOperand
        return _chebop_vectorizedPower(x, p)
    end
    return Base.broadcasted(op, x, p)
end

function _chebop_vectorizedBroadcastPower(literalOp, op, a, p)
    x = _cb_materialize(a)
    if literalOp === Base.literal_pow && op === (^) && x isa _ChebopNumericPowerOperand && p isa Val
        return _chebop_vectorizedLiteralPower(op, x, p)
    end
    return Base.broadcasted(literalOp, op, x, p)
end

"""
    funOut = chebop_vectorizeOp(funIn)

Vectorize the `*`, `/` and `^` operations in an anonymous CHEBOP function
and in anonymous functions defined inside it, preserving captured parameters.
Numeric powers, including `.^`, use MATLAB-compatible values.
Named function handles and anonymous functions with no operations to vectorize
are returned unchanged.
"""
Base.@nospecializeinfer function chebop_vectorizeOp(@nospecialize(funIn))
    funIn isa Function || return funIn
    startswith(String(nameof(funIn)), "#") || return funIn
    ms = methods(funIn)
    length(ms) == 1 || return funIn
    m = only(ms)
    body = _chebop_vectorizeBody(m)
    body === nothing && return funIn
    return _ChebopVectorized(funIn, body)
end

function _chebop_vectorizeBody(m::Method)
    ci = Base.uncompressed_ast(m)
    ci isa Core.CodeInfo || return nothing
    original = ci.code
    body = copy(original)
    changed = false
    for i in eachindex(original)
        body[i] = _chebop_vectorizeCalls(original[i], original)
        changed |= body[i] !== original[i]
    end
    changed || return nothing
    ci.code = body
    return _ChebopVectorizedBody(m, ci, ReentrantLock(), nothing)
end

function _chebop_compileVectorized(f::_ChebopVectorized, sig, sparams)
    # Julia stores the captures on #self#. An opaque closure stores the
    # same fields in a tuple, addressed by field number.
    F = typeof(f.original)
    ci = copy(f.body.code)
    bindings = map(sparams) do param
        if param isa TypeVar
            # A signature such as Union{Nothing,T} may match without T.
            # An unassigned slot preserves the behavior of an unbound T.
            push!(ci.slotnames, param.name)
            push!(ci.slotflags, 0x00)
            return Core.SlotNumber(length(ci.slotnames))
        end
        return QuoteNode(param)
    end
    # The rewrite shares code across operators. A comprehension here would
    # capture the user's concrete closure type in a new generator type.
    code = copy(ci.code)
    for k in eachindex(code)
        code[k] = _chebop_vectorizeOperands(code[k], F, bindings)
    end
    ci.code = code
    captures = ntuple(i -> getfield(f.original, i), fieldcount(F))
    m = f.body.method
    nargs = m.nargs - 1
    if VERSION < v"1.12"
        # Julia 1.11's CodeInfo constructor requires inferred code. Use
        # the lowered form of @opaque to compile the rewritten body.
        loc = LineNumberNode(Int(m.line), m.file)
        method = Expr(:opaque_closure_method, nothing, nargs, m.isva, loc, ci)
        prototype = Core.eval(m.module,
            Expr(:new_opaque_closure, sig, Union{}, Any, method, map(QuoteNode, captures)...))
        prototype.world == Base.tls_world_age() && return prototype

        # Core.eval builds the method in the latest world. Instantiate it
        # again in the caller's world when that world is older.
        args = Any[sig, Union{}, Any, prototype.source, captures...]
        return ccall(:jl_new_opaque_closure_jlcall, Any,
            (Any, Ptr{Any}, UInt32), nothing, args, length(args))
    else
        return Core.OpaqueClosure(ci, captures...; sig, rettype = Any,
            nargs, isva = m.isva, mod = m.module, file = m.file,
            lineno = Int(m.line), isinferred = false)
    end
end

Base.@nospecializeinfer function _chebop_vectorizeCalls(@nospecialize(stmt), code::Vector{Any})
    stmt isa Expr || return stmt
    if stmt.head === :new
        # A nested anonymous body has its own method. At the construction
        # site, pass its rewritten code along with the original captures.
        F = _chebop_vectorizeClosureType(stmt.args[1], code)
        if F isa Type && F <: Function && startswith(String(nameof(F)), "#")
            matches = Base._methods_by_ftype(Tuple{F,Vararg{Any}}, 1, Base.tls_world_age())
            if matches !== nothing && length(matches) == 1
                m = only(matches).method
                if startswith(String(m.name), "#")
                    body = _chebop_vectorizeBody(m)
                    if body !== nothing
                        return Expr(:call, GlobalRef(@__MODULE__, :_chebop_vectorizeNested),
                            stmt.args[1], QuoteNode(body), stmt.args[2:end]...)
                    end
                end
            end
        end
    elseif stmt.head === :call
        target = stmt.args[1]
        # Newer Julia versions lower the operator reference to its own SSA
        # statement. Resolve it at the call site, including for dotted powers.
        target isa Core.SSAValue && (target = code[target.id])
        if target isa GlobalRef && isdefined(target.mod, target.name)
            op = getglobal(target.mod, target.name)
            name = target.name
            newOp = name === :* && op === (*) && length(stmt.args) >= 3 ? :_chebop_vectorizedMultiply :
                    name === :/ && op === (/) ? :_chebop_vectorizedDivide :
                    name === :^ && op === (^) ? :_chebop_vectorizedPower :
                    name === :literal_pow && op === Base.literal_pow ? :_chebop_vectorizedLiteralPower :
                    nothing
            if op === Base.broadcasted && length(stmt.args) in (4, 5)
                broadcastTarget = stmt.args[2]
                broadcastTarget isa Core.SSAValue && (broadcastTarget = code[broadcastTarget.id])
                if broadcastTarget isa GlobalRef && isdefined(broadcastTarget.mod, broadcastTarget.name)
                    broadcastOp = getglobal(broadcastTarget.mod, broadcastTarget.name)
                    if (broadcastOp === (^) && length(stmt.args) == 4) ||
                            (broadcastOp === Base.literal_pow && length(stmt.args) == 5)
                        newOp = :_chebop_vectorizedBroadcastPower
                    end
                end
            end
            if newOp !== nothing
                args = Vector{Any}(undef, length(stmt.args) - 1)
                for i in eachindex(args)
                    args[i] = _chebop_vectorizeCalls(stmt.args[i + 1], code)
                end
                return Expr(:call, GlobalRef(@__MODULE__, newOp), args...)
            end
        end
    end
    args = copy(stmt.args)
    changed = false
    for i in eachindex(args)
        args[i] = _chebop_vectorizeCalls(args[i], code)
        changed |= args[i] !== stmt.args[i]
    end
    return changed ? Expr(stmt.head, args...) : stmt
end

function _chebop_vectorizeClosureType(operand, code)
    operand isa Core.SSAValue && return _chebop_vectorizeClosureType(code[operand.id], code)
    if operand isa GlobalRef && isdefined(operand.mod, operand.name)
        return getglobal(operand.mod, operand.name)
    end
    if operand isa Expr && operand.head === :call && operand.args[1] == GlobalRef(Core, :apply_type)
        return _chebop_vectorizeClosureType(operand.args[2], code)
    end
    return operand
end

# Reconstruct the anonymous function as Julia's lowered :new would. Its
# concrete type includes the runtime types of captured values.
@generated function _chebop_vectorizeNested(::Type{F}, body, captures...) where {F}
    original = Expr(:new, F, [:(captures[$i]) for i in 1:length(captures)]...)
    return :(_ChebopVectorized($original, body))
end

Base.@nospecializeinfer function _chebop_vectorizeOperands(stmt, @nospecialize(F::DataType), bindings)
    if stmt isa Core.ReturnNode && isdefined(stmt, :val)
        return Core.ReturnNode(_chebop_vectorizeOperands(stmt.val, F, bindings))
    elseif stmt isa Core.GotoIfNot
        return Core.GotoIfNot(_chebop_vectorizeOperands(stmt.cond, F, bindings), stmt.dest)
    end
    stmt isa Expr || return stmt
    if stmt.head === :static_parameter
        return bindings[only(stmt.args)]
    elseif stmt.head === :isdefined && Meta.isexpr(only(stmt.args), :static_parameter)
        return bindings[only(only(stmt.args).args)] isa QuoteNode
    end
    if stmt.head === :call && length(stmt.args) == 3 &&
            stmt.args[1] == GlobalRef(Core, :getfield) &&
            stmt.args[2] == Core.SlotNumber(1) && stmt.args[3] isa QuoteNode
        field = Base.fieldindex(F, stmt.args[3].value)
        return Expr(:call, stmt.args[1], stmt.args[2], field)
    end
    args = copy(stmt.args)
    for k in eachindex(args)
        args[k] = _chebop_vectorizeOperands(args[k], F, bindings)
    end
    return Expr(stmt.head, args...)
end
