# Ports of @linBlock, @operatorBlock and @functionalBlock.
#
# A LINBLOCK is an abstract representation of a linear operator on a single
# function defined on a fixed domain.  Its main purpose is to maintain an
# unevaluated stack of algebraic steps operating on predefined building
# blocks; it also keeps track of the differential order.  The stack is a
# function `z -> ...` that is evaluated with
#   (1) a discretization object (chebcolloc2, ultraS, ...): gives a matrix,
#   (2) a BLOCKCOEFF: gives the coefficients of the powers of the derivative,
#   (3) a BLOCKFUNCTION: gives a callable function applied to a CHEBFUN.

_linblock_domain(d) = d === nothing ? Float64[] : Float64.(vec(collect(d)))

# ------------------------------------------------------------- constructors --
"""
    operatorBlock(domain)

Port of the OPERATORBLOCK constructor: a null operator block on `domain`
(stack empty, diffOrder 0).  Use the static constructors
`operatorBlock_diff`, `operatorBlock_mult`, `operatorBlock_eye`,
`operatorBlock_zeros`, `operatorBlock_cumsum`, `operatorBlock_fred`,
`operatorBlock_volt`, `operatorBlock_compose`, `operatorBlock_outer` to build
operators.
"""
operatorBlock(domain) = OperatorBlock(_linblock_domain(domain), nothing, 0, false, false)
operatorBlock(A::OperatorBlock) = A
operatorBlock() = operatorBlock(cheboppref().domain)

"""
    functionalBlock(domain)

Port of the FUNCTIONALBLOCK constructor: a null functional block on
`domain`.  See `functionalBlock_feval`, `functionalBlock_eval`,
`functionalBlock_sum`, `functionalBlock_inner`, `functionalBlock_dot`,
`functionalBlock_zero`, `functionalBlock_jump`, `functionalBlock_jumpAt`.
"""
functionalBlock(domain) = FunctionalBlock(_linblock_domain(domain), nothing, 0, false, false)
functionalBlock(A::FunctionalBlock) = A
functionalBlock() = functionalBlock(cheboppref().domain)

"""
    linBlock()          # default domain of cheboppref
    linBlock(B)         # self-return
    linBlock(domain)

Port of the abstract LINBLOCK constructor (returns an OPERATORBLOCK, since
LINBLOCK itself is abstract).
"""
linBlock() = operatorBlock(cheboppref().domain)
linBlock(B::LinBlock) = B
linBlock(domain) = operatorBlock(domain)

Base.copy(A::OperatorBlock) =
    OperatorBlock(A.domain, A.stack, A.diffOrder, A.iszero, A.isNotDiffOrInt)
Base.copy(A::FunctionalBlock) =
    FunctionalBlock(A.domain, A.stack, A.diffOrder, A.iszero, A.isNotDiffOrInt)

Base.isempty(::LinBlock) = false

function Base.show(io::IO, A::OperatorBlock)
    print(io, "operatorBlock on [", A.domain[1], ", ", A.domain[end], "] (diffOrder ",
          A.diffOrder, ")")
end
function Base.show(io::IO, A::FunctionalBlock)
    print(io, "functionalBlock on [", A.domain[1], ", ", A.domain[end], "] (diffOrder ",
          A.diffOrder, ")")
end

# --------------------------------------------------------- linBlock methods --
"""
    toFunction(A::LinBlock)

Convert the LINBLOCK to a callable function that can be applied to a CHEBFUN
(port of linBlock/toFunction).
"""
function toFunction(A::LinBlock)
    B = blockFunction(A)
    return B.func
end

"""
    toCoeff(A::LinBlock[, pref])

Convert the LINBLOCK to a CHEBMATRIX of the coefficient CHEBFUNs multiplying
the (descending) powers of the derivative (port of linBlock/toCoeff).
"""
function toCoeff(A::LinBlock, varargin...)
    B = blockCoeff(A, varargin...)
    return chebmatrix(reshape(Any[B.coeffs...], 1, :))
end

"""Port of linBlock/spy (via CHEBMATRIX/SPY)."""
spy(A::LinBlock, varargin...) = spy(chebmatrix(Any[A]), varargin...)

"""`iszero(A::LinBlock)`: TRUE for a zero operator/functional block."""
Base.iszero(A::LinBlock) = A.iszero

# Size of a block (MATLAB size): an OPERATORBLOCK is Inf x Inf, a
# FUNCTIONALBLOCK 1 x Inf.
Base.size(::OperatorBlock) = (Inf, Inf)
Base.size(::FunctionalBlock) = (1.0, Inf)
Base.size(A::LinBlock, dim::Integer) = size(A)[dim]

# ------------------------------------------------------ operatorBlock arith --
_isnum(x) = x isa Number

"""
    minus(A, B)      /  A - B

Port of operatorBlock/minus (and linBlock/minus): `A + (-B)`.  A scalar
operand is interpreted as a multiple of the identity.
"""
minus(A::OperatorBlock, B::Union{Number,LinBlock}) = plus(A, _linop_uminus(B))
minus(A::Number, B::OperatorBlock) = plus(A, uminus(B))
minus(A::FunctionalBlock, B::LinBlock) = plus(A, uminus(B))
_linop_uminus(B::Number) = -B
_linop_uminus(B) = uminus(B)

"""
    mpower(A::OperatorBlock, pow)    /  A^pow

Port of operatorBlock/mpower: `pow`-fold application of `A` (`pow` a
nonnegative integer).
"""
function mpower(A::OperatorBlock, pow::Number)
    # Check second argument is accepted.
    if pow != mround(pow) || pow < 0
        cheb_error("CHEBFUN:OPERATORBLOCK:mpower:badPower", "Power must be a positive integer.")
    end
    # Construct OPERATORBLOCK for repeated application.
    B = operatorBlock_eye(A.domain)
    for i in 1:Int(pow)
        B = mtimes(B, A)
    end
    # Were we repeatedly applying the zero operator?
    B.iszero = A.iszero
    # Were we repeatedly applying a multiplication operator?
    B.isNotDiffOrInt = A.isNotDiffOrInt
    return B
end

"""
    mrdivide(A::OperatorBlock, B::Number)   /  A / B

Port of operatorBlock/mrdivide: division by a scalar.
"""
function mrdivide(A::OperatorBlock, B)
    if B isa Number
        # Simply reciprocate and call MTIMES():
        return mtimes(A, 1 ./ B)
    else
        cheb_error("CHEBFUN:OPERATORBLOCK:mrdivide:unknown",
                   "$(typeof(A))-$(typeof(B)) division is not supported.")
    end
end

"""
    mtimes(A, B)    /  A * B

Port of operatorBlock/mtimes: composition of OPERATORBLOCKs, multiplication
by a scalar, or application to a CHEBFUN (`A*f` is `toFunction(A)(f)`).
"""
mtimes(A::OperatorBlock, B::Union{Number,LinBlock,ChebFun,Quasimatrix}) = _operatorBlock_mtimes(A, B)
mtimes(A::FunctionalBlock, B::Union{Number,LinBlock,ChebFun,Quasimatrix}) = _functionalBlock_mtimes(A, B)
mtimes(A::Number, B::OperatorBlock) = _operatorBlock_mtimes(A, B)
mtimes(A::Number, B::FunctionalBlock) = _functionalBlock_mtimes(A, B)

function _operatorBlock_mtimes(A, B)
    # Which case?
    if B isa ChebFun || B isa Quasimatrix
        # Convert to a callable anonymous function and apply it to the CHEBFUN:
        C = toFunction(A)
        return C(B)

    elseif A isa Number     # SCALAR * OPERATORBLOCK
        # Need to store whether we got passed in a zero scalar.
        isz = (A == 0)
        # Create an OPERATOR block to be returned.
        C = operatorBlock(B.domain)
        # Update the stack.
        Bstack = B.stack
        C.stack = z -> A * Bstack(z)
        # Output is a zero operator if either A or B were zero.
        C.iszero = isz || B.iszero
        # Output is a multiplication operator if B was.
        C.isNotDiffOrInt = B.isNotDiffOrInt
        # Difforder of the returned OPERATORBLOCK.
        C.diffOrder = C.iszero ? 0 : B.diffOrder
        return C

    elseif B isa Number
        # Swap arguments.
        return _operatorBlock_mtimes(B, A)

    elseif A isa FunctionalBlock
        return mtimes(_functionalBlock_promote(A), B)

    elseif B isa FunctionalBlock
        return mtimes(A, _functionalBlock_promote(B))

    else
        # Here, we are dealing with an OPERATORBLOCK * OPERATORBLOCK.
        C = operatorBlock(A.domain)
        # The instantiation class must recognize mtimes as a functional
        # composition.
        Astack = A.stack
        Bstack = B.stack
        C.stack = z -> Astack(z) * Bstack(z)
        # Output is a zero operator if either operator was a zero operator
        C.iszero = A.iszero || B.iszero
        # Output is a multiplication operator if both operators were, or if
        # it's actually a zero operator.
        C.isNotDiffOrInt = (A.isNotDiffOrInt && B.isNotDiffOrInt) || C.iszero
        # Difforder of returned OPERATORBLOCK.
        C.diffOrder = C.iszero ? 0 : A.diffOrder + B.diffOrder
        return C
    end
end

"""
    plus(A, B)    /  A + B

Port of operatorBlock/plus: operator addition; a scalar `B` is interpreted as
`B*I`.  A FUNCTIONALBLOCK operand is promoted to an OPERATORBLOCK.
"""
plus(A::OperatorBlock, B::Union{Number,LinBlock}) = _operatorBlock_plus(A, B)
plus(A::Number, B::OperatorBlock) = _operatorBlock_plus(A, B)
plus(A::FunctionalBlock, B::LinBlock) = _functionalBlock_plus(A, B)

function _operatorBlock_plus(A, B)
    # Did we get passed a scalar?
    if A isa Number
        A = mtimes(A, operatorBlock_eye(B.domain))
    elseif B isa Number
        B = mtimes(B, operatorBlock_eye(A.domain))
    end
    # Did we get passed an functionalBlock?
    if A isa FunctionalBlock
        A = _functionalBlock_promote(A)
    elseif B isa FunctionalBlock
        B = _functionalBlock_promote(B)
    end
    # Operator addition.
    dom = domain_merge(A.domain, B.domain)
    C = operatorBlock(dom)
    Astack = A.stack
    Bstack = B.stack
    C.stack = z -> Astack(z) + Bstack(z)
    C.diffOrder = max(A.diffOrder, B.diffOrder)
    C.iszero = A.iszero && B.iszero
    C.isNotDiffOrInt = A.isNotDiffOrInt && B.isNotDiffOrInt
    return C
end

"""Port of operatorBlock/uminus and functionalBlock/uminus."""
function uminus(A::LinBlock)
    A = copy(A)
    Astack = A.stack
    A.stack = z -> -Astack(z)
    return A
end
uplus(A::LinBlock) = A

# Julia operators.
Base.:*(A::LinBlock, B::Union{Number,LinBlock,ChebFun,Quasimatrix}) = mtimes(A, B)
Base.:*(A::Number, B::LinBlock) = mtimes(A, B)
Base.:+(A::OperatorBlock, B::Union{Number,LinBlock}) = plus(A, B)
Base.:+(A::FunctionalBlock, B::LinBlock) = plus(A, B)
Base.:+(A::Number, B::OperatorBlock) = plus(A, B)
Base.:-(A::OperatorBlock, B::Union{Number,LinBlock}) = minus(A, B)
Base.:-(A::FunctionalBlock, B::LinBlock) = minus(A, B)
Base.:-(A::Number, B::OperatorBlock) = minus(A, B)
Base.:-(A::LinBlock) = uminus(A)
Base.:+(A::LinBlock) = A
Base.:^(A::OperatorBlock, pow::Integer) = mpower(A, pow)
Base.:^(A::OperatorBlock, pow::Number) = mpower(A, pow)
Base.:/(A::OperatorBlock, B::Number) = mrdivide(A, B)
Base.:/(A::FunctionalBlock, B::Number) = mtimes(A, 1 / B)
# A scalar functional applied to a chebfun gives a scalar; MATLAB's adjoint of
# a 1x1 object array (A') is the object itself.
Base.adjoint(A::LinBlock) = A
Base.transpose(A::LinBlock) = A

# ---------------------------------------------------- operatorBlock statics --
# Parse the optional (domain, m) arguments of operatorBlock.diff/cumsum.
function _operatorBlock_parseDomM(varargin...)
    dom = cheboppref().domain
    m = 1
    if length(varargin) >= 1 && varargin[1] !== nothing
        dom = varargin[1]
    end
    if length(varargin) >= 2
        m = varargin[2]
        if !(m isa Number && isreal(m) && m >= 0 && m == mround(m))
            cheb_error("MATLAB:InputParser:ArgumentFailedValidation",
                       "The value of 'm' is invalid. Expected input to be a nonnegative integer.")
        end
    end
    length(varargin) > 2 && cheb_error("MATLAB:TooManyInputs", "Too many input arguments.")
    return _linblock_domain(dom), Int(m)
end

"""
    C = operatorBlock_compose(g, domain)

Port of `operatorBlock.compose`: the composition operator `C*u = u(g(x))`
for a chebfun `u` on `domain`.
"""
function operatorBlock_compose(g, domain)
    C = operatorBlock(domain)
    C.stack = z -> compose(z, g)
    C.isNotDiffOrInt = true
    return C
end

"""
    C = operatorBlock_cumsum([domain[, m]])

Port of `operatorBlock.cumsum`: the (m-fold) antiderivative operator on
`domain` (default `cheboppref().domain`), with value zero at the left
endpoint.
"""
function operatorBlock_cumsum(varargin...)
    dom, m = _operatorBlock_parseDomM(varargin...)
    C = operatorBlock(dom)
    C.stack = z -> cumsum(z, m)
    C.diffOrder = -m
    return C
end

"""
    D = operatorBlock_diff([domain[, m]])

Port of `operatorBlock.diff`: the m-th order differentiation operator on
`domain` (default `cheboppref().domain`; may include breakpoints).
"""
function operatorBlock_diff(varargin...)
    dom, m = _operatorBlock_parseDomM(varargin...)
    D = operatorBlock(dom)
    D.stack = z -> diff(z, m)
    D.diffOrder = m
    return D
end

"""
    I = operatorBlock_eye([domain])

Port of `operatorBlock.eye`: the identity operator on `domain`.
"""
function operatorBlock_eye(domain = nothing)
    if domain === nothing
        domain = cheboppref().domain
    end
    I = operatorBlock(domain)
    I.stack = z -> eye(z)
    I.diffOrder = 0
    I.isNotDiffOrInt = true
    return I
end

"""
    F = operatorBlock_fred(kernel, domain[, "onevar"])

Port of `operatorBlock.fred`: the Fredholm integral operator
`(F*v)(x) = int(K(x,y) v(y), y = a..b)` with kernel `K(x, y)` (evaluated
pointwise, or vectorised if a `VecOp`).  With "onevar", `K(x)` is called
with the vector of points and must return the tensor-product matrix.
"""
function operatorBlock_fred(kernel, domain, varargin...)
    F = operatorBlock(domain)
    F.stack = z -> fred(kernel, z, varargin...)
    F.diffOrder = -100
    return F
end

"""
    M = operatorBlock_mult(u[, dom])

Port of `operatorBlock.mult`: the multiplication operator `f -> u .* f` for a
CHEBFUN `u` (on `dom`, default `u.domain`).  For numeric `u` returns
`diag(u)`.
"""
function operatorBlock_mult(u, dom = nothing)
    if u isa Number || u isa AbstractArray{<:Number}
        # MATLAB diag(u): a scalar stays a scalar, a vector gives the
        # diagonal matrix, a matrix gives its diagonal (a column).
        if u isa Number
            return u
        elseif u isa AbstractVector || size(u, 1) == 1 || size(u, 2) == 1
            return diagm(0 => vec(u))
        else
            return reshape(diag(u), :, 1)
        end
    end
    # Check whether domain information was passed
    if dom === nothing
        dom = u.domain
    end
    M = operatorBlock(dom)
    M.stack = z -> mult(z, u)
    M.diffOrder = 0
    M.isNotDiffOrInt = true
    return M
end

"""
    M = operatorBlock_outer(f, g[, dom])

Port of `operatorBlock.outer`: the outer product operator
`h -> f * (g*h)` from the column CHEBFUN `f` and the row CHEBFUN `g`.
"""
function operatorBlock_outer(f, g, dom = nothing)
    if dom === nothing
        # Ensure that F and G have the same domains, without any breakpoints
        fDom = f.domain
        gDom = g.domain
        if !((length(fDom) <= 2) && (length(gDom) <= 2) && all(fDom .== gDom))
            cheb_error("CHEBFUN:OPERATORBLOCK:outer:domain",
                       "The domains of the inputs must be the same, and not contain any breakpoints.")
        end
        dom = f.domain[1:2]
    end
    M = operatorBlock(dom)
    M.stack = z -> outer(z, f, g)
    M.diffOrder = 0
    M.isNotDiffOrInt = true
    return M
end

"""
    V = operatorBlock_volt(kernel, domain[, "onevar"])

Port of `operatorBlock.volt`: the Volterra integral operator
`(V*u)(x) = int(K(x,y) u(y), y = a..x)`.
"""
function operatorBlock_volt(kernel, domain, varargin...)
    V = operatorBlock(domain)
    V.stack = z -> volt(kernel, z, varargin...)
    V.diffOrder = -1
    return V
end

"""
    Z = operatorBlock_zeros([domain])

Port of `operatorBlock.zeros`: the zero operator on `domain`.
"""
function operatorBlock_zeros(domain = nothing)
    if domain === nothing
        domain = cheboppref().domain
    end
    Z = operatorBlock(domain)
    Z.stack = z -> zeros(z)
    Z.diffOrder = 0
    # This is actually a zero operator
    Z.iszero = true
    # It's also a multiplication operator
    Z.isNotDiffOrInt = true
    return Z
end

# --------------------------------------------------- functionalBlock arith --
function _functionalBlock_mtimes(A, B)
    # Allow functional * scalar, but put the scalar first.
    if B isa Number
        A, B = B, A
    end
    if B isa ChebFun || B isa Quasimatrix
        # Apply functional to chebfun.
        C = toFunction(A)
        return C(B)
    elseif A isa Number
        # Multiply functional by scalar.
        C = functionalBlock(B.domain)
        Bstack = B.stack
        C.stack = z -> A * Bstack(z)
        C.diffOrder = B.diffOrder
        C.iszero = (A == 0) || B.iszero
        C.isNotDiffOrInt = B.isNotDiffOrInt
        return C
    elseif B isa OperatorBlock
        # Compose functional with operator.
        C = functionalBlock(A.domain)
        Astack = A.stack
        Bstack = B.stack
        C.stack = z -> Astack(z) * Bstack(z)
        C.diffOrder = A.diffOrder + B.diffOrder
        C.iszero = A.iszero || B.iszero
        C.isNotDiffOrInt = (A.isNotDiffOrInt && B.isNotDiffOrInt) || C.iszero
        return C
    else
        cheb_error("CHEBFUN:FUNCTIONALBLOCK:mtimes:badType", "Unrecognized operand types.")
    end
end

function _functionalBlock_plus(A, B)
    if A isa OperatorBlock
        return plus(A, _functionalBlock_promote(B))
    elseif B isa OperatorBlock
        return plus(_functionalBlock_promote(A), B)
    else
        C = functionalBlock(A.domain)
        Astack = A.stack
        Bstack = B.stack
        C.stack = z -> Astack(z) + Bstack(z)
        C.diffOrder = max(A.diffOrder, B.diffOrder)
        C.iszero = A.iszero && B.iszero
        C.isNotDiffOrInt = A.isNotDiffOrInt && B.isNotDiffOrInt
        return C
    end
end

"""
    B = _functionalBlock_promote(A::FunctionalBlock)

Port of functionalBlock/promote: promote a FUNCTIONALBLOCK to an
OPERATORBLOCK (the discretized rows are repeated).
"""
function _functionalBlock_promote(A::FunctionalBlock)
    B = operatorBlock(A.domain)
    S = A.stack
    # Promote the stack (repmat the rows):
    function promoteStack(z)
        Sz = S(z)
        if Sz isa AbstractArray{<:Number} || Sz isa Number
            Sz = Sz isa Number ? fill(Sz, 1, 1) : Sz
            Sz = repeat(Sz, size(Sz, 2), 1)
        end
        return Sz
    end
    B.stack = promoteStack
    B.iszero = A.iszero
    B.diffOrder = 0
    B.isNotDiffOrInt = true
    return B
end

# -------------------------------------------------- functionalBlock statics --
"""
    F = functionalBlock_dot(f)

Port of `functionalBlock.dot` (synonym for `functionalBlock_inner`).
"""
functionalBlock_dot(f) = functionalBlock_inner(f)

"""
    E = functionalBlock_eval([domain[, direction]])

Port of `functionalBlock.eval`: an evaluation functional generator;
`E(x)` is the functional evaluating at `x`.
"""
functionalBlock_eval(varargin...) = x -> functionalBlock_feval(x, varargin...)

"""
    J = functionalBlock_jump(location, dom, order)

Port of `functionalBlock.jump`: the functional evaluating the jump (limit
from the right minus limit from the left) of the derivative of order `order`
at `location`.
"""
function functionalBlock_jump(location, dom, order)
    # Introduce the jump location as a breakpoint.
    withBreak = sort([_linblock_domain(dom); location])
    dom = domain_merge(_linblock_domain(dom), withBreak)
    Er = functionalBlock_feval(location, dom, 1)
    El = functionalBlock_feval(location, dom, -1)
    J = mtimes(minus(Er, El), operatorBlock_diff(dom, order))
    J.isNotDiffOrInt = (order == 0)
    return J
end

"""
    J = functionalBlock_jumpAt(domain)

Port of `functionalBlock.jumpAt`: returns `(loc, order) ->
functionalBlock_jump(loc, domain, order)`.
"""
functionalBlock_jumpAt(domain) = (loc, order) -> functionalBlock_jump(loc, domain, order)

"""
    E = functionalBlock_feval(location[, domain[, direction]])

Port of `functionalBlock.feval`: the point evaluation functional `E*u =
u(location)` for chebfuns on `domain`.  `direction` may be "left", "-" or -1
(limit from the left) or "right", "+" or +1 (limit from the right).
"""
function functionalBlock_feval(location, varargin...)
    # (MATLAB numbers are doubles: e.g. Julia's pi must compare as a double.)
    location = location isa Number ? float(location) :
               (location isa AbstractArray{<:Number} ? float.(collect(location)) : location)
    domain = cheboppref().domain
    direction = 0
    if length(varargin) >= 1 && varargin[1] !== nothing
        domain = varargin[1]
    end
    if length(varargin) >= 2
        direction = varargin[2]
    end
    domain = _linblock_domain(domain)
    # Sanity check.  (MATLAB: if ( location < domain(1) ) | ( location >
    # domain(end) ), elementwise for a vector of locations.)
    if mtrue((location .< domain[1]) .| (location .> domain[end]))
        cheb_error("CHEBFUN:FUNCTIONALBLOCK:feval:badLocation",
                   "Evaluation location is not in the domain.")
    end
    # Convert direction argument into a number.
    if direction isa AbstractString || direction isa Symbol
        d = lowercase(String(direction))
        if !isempty(d) && (startswith("left", d[1:1]) || d[1] == '-')
            direction = -1
        elseif !isempty(d) && (startswith("right", d[1:1]) || d[1] == '+')
            direction = +1
        else
            cheb_error("CHEBFUN:FUNCTIONALBLOCK:feval:badDirection",
                       "Direction must be 'left', 'right', '+', or '-'.")
        end
    end
    E = functionalBlock(domain)
    E.stack = z -> feval(z, location, direction)
    E.isNotDiffOrInt = true
    return E
end

"""
    F = functionalBlock_inner(f[, domain])

Port of `functionalBlock.inner`: the functional mapping a function to its
inner product with the chebfun `f` (on `domain`, default `f.domain`).
"""
function functionalBlock_inner(f, domain = nothing)
    F = domain === nothing ? functionalBlock(f.domain) : functionalBlock(domain)
    F.stack = z -> inner(z, f)
    F.diffOrder = 0
    F.isNotDiffOrInt = true
    return F
end

"""
    S = functionalBlock_sum([domain])

Port of `functionalBlock.sum`: the definite integration functional.
"""
function functionalBlock_sum(domain = nothing)
    if domain === nothing
        domain = cheboppref().domain
    end
    S = functionalBlock(domain)
    S.stack = z -> sum(z)
    S.diffOrder = -1
    return S
end

"""
    Z = functionalBlock_zero([domain])

Port of `functionalBlock.zero`: the zero functional.
"""
function functionalBlock_zero(domain = nothing)
    if domain === nothing
        domain = cheboppref().domain
    end
    Z = functionalBlock(domain)
    Z.stack = z -> zero(z)
    Z.diffOrder = 0
    # This is the zero functional:
    Z.iszero = true
    # It doesn't involve any integration/differentiation
    Z.isNotDiffOrInt = true
    return Z
end

"""
    E = linBlock_feval(location, domain, varargin...)

`linBlock.feval` as called by CHEBMATRIX/ATPOINT (the static method of the
FUNCTIONALBLOCK class).
"""
linBlock_feval(location, domain, varargin...) = functionalBlock_feval(location, domain, varargin...)
