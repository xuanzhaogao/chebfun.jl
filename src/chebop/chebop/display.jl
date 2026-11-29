# Port of @chebop/disp.m, display.m, spy.m and quiver.m.

"""
    disp(N::ChebOp)  /  show(io, N)

Port of CHEBOP/DISP: print a description of the CHEBOP (linearity, domain,
boundary conditions).  Julia closures have no source text, so the operator
and function boundary conditions are described by their arguments only.
"""
function Base.show(io::IO, A::ChebOp)
    if isempty(A)
        print(io, "   (empty chebop)")
        return
    end
    if _isemptyval(A.op)
        print(io, "   Empty operator")
    else
        lin = try
            all(islinear(A))
        catch
            nothing
        end
        if lin === true
            print(io, "   Linear operator")
        elseif lin === false
            print(io, "   Nonlinear operator")
        else
            print(io, "   Operator")
        end
    end
    args = ""
    if !_isemptyval(A.op)
        print(io, ":\n")
        args = _chebop_getFunArgs(A)
        str = A.opShow isa AbstractString ? A.opShow : "($args) -> ..."
        print(io, "      ", str, "\n")
        print(io, "  ")
    end
    print(io, " operating on chebfun objects defined on:\n")
    Adom = A.domain
    if all(floor.(Adom) .== ceil.(Adom))
        dom = join([@sprintf("%g", d) for d in Adom], ",")
    else
        dom = join([@sprintf("%g", d) for d in Adom], ", ")
    end
    print(io, "      [", dom, "]")
    if !_isemptyval(A.lbc) || !_isemptyval(A.rbc) || !_isemptyval(A.bc)
        print(io, "\n   with")
    end
    if !_isemptyval(A.lbc)
        print(io, "\n    left boundary condition(s):\n")
        _chebop_printLRbc(io, A.lbc, A.lbcShow)
    end
    if !_isemptyval(A.rbc)
        print(io, "\n    right boundary condition(s):\n")
        _chebop_printLRbc(io, A.rbc, A.rbcShow)
    end
    if !_isemptyval(A.bc)
        if _chebop_isperiodici(A.bc)
            print(io, "\n    periodic boundary conditions.")
        else
            print(io, "\n    constraints:\n")
            print(io, "      (", _chebop_argnames(A.bc), ") -> ... = 0")
        end
    end
    if !_isemptyval(A.maxnorm)
        mn = vec(collect(A.maxnorm))
        s = length(mn) > 1 ? "[" * join(string.(mn), " ") * "]" : string(mn[1])
        print(io, "\n   enforcing a maximum norm of solution: ", s)
    end
end

function _chebop_printLRbc(io, bc, bcShow)
    if bcShow isa AbstractString
        print(io, "      ", bcShow)
    elseif isnumeric_op(bcShow)
        v = vec(collect(bcShow))
        names = ["u", "u'", "u''"]
        for k in 1:length(v)
            nm = k <= 3 ? names[k] : "u^($(k-1))"
            print(io, "      ", nm, " = ", v[k], k < length(v) ? "\n" : "")
        end
    else
        print(io, "      (", _chebop_argnames(bc), ") -> ... = 0")
    end
end

"""Port of CHEBOP/DISP."""
disp(N::ChebOp) = (show(stdout, N); println())

Base.show(io::IO, ::MIME"text/plain", N::ChebOp) = show(io, N)

"""
    spy(N::ChebOp)

Port of CHEBOP/SPY: plotting is not supported in the Julia port (see the
plotting component).
"""
spy(N::ChebOp, varargin...) =
    cheb_error("CHEBFUN:CHEBOP:spy:notSupported",
               "SPY is not supported in the Julia port (plotting).")

"""
    x, y, u, v = quiver(N, [xmin xmax ymin ymax], options...)

Port of CHEBOP/QUIVER: the data of the phase plane (for a scalar second
order ODE or a system of two first-order ODEs) or slope field (scalar first
order ODE) of the autonomous CHEBOP `N` on the given axis limits.  Options:
"normalize" (false), "xpts" (20), "ypts" (20), "scale" (1); other options
(line specifications) are ignored.  The Julia port returns the arrays of the
arrow positions `x, y` and directions `u, v` (plotting itself belongs to the
plotting component), plus the axis limits and the scale.
"""
function quiver(N::ChebOp, varargin...)
    # Default values:
    scale = 1
    normalize = false
    u0 = nothing
    xpts = 20
    ypts = 20
    axisLims = [-1, 1, -1, 1]

    args = collect(Any, varargin)
    if !isempty(args) && isnumeric_op(args[1]) && length(args[1]) == 4
        axisLims = vec(collect(args[1]))
        deleteat!(args, 1)
    end

    # Parse the options:
    linespec = Any[]
    while !isempty(args)
        if !(args[1] isa AbstractString || args[1] isa Symbol) &&
                !(length(args) > 1 && isnumeric_op(args[2]))
            cheb_error("followpath:inputArgument", "Incorrect options input arguments")
        end
        throwAwayLength = 2
        name = args[1] isa AbstractString || args[1] isa Symbol ? lowercase(String(args[1])) : ""
        if name == "normalize"
            normalize = mtrue(args[2])
        elseif name == "xpts"
            xpts = Int(args[2][1])
        elseif name == "ypts"
            ypts = Int(args[2][1])
        elseif name == "scale"
            scale = args[2]
        else
            isopt(v) = (v isa AbstractString || v isa Symbol) &&
                       lowercase(String(v)) in ("normalize", "xpts", "ypts", "scale")
            nextOption = findfirst(isopt, args)
            nextOption === nothing && (nextOption = length(args) + 1)
            append!(linespec, args[1:nextOption-1])
            throwAwayLength = nextOption - 1
        end
        deleteat!(args, 1:throwAwayLength)
    end

    xl = Float64.(axisLims[1:2])
    yl = Float64.(axisLims[3:4])

    # Convert the ODE to a first order system:
    firstOrderFun, _, _, _, diffOrd = treeVar_toFirstOrder(N.op, 0, N.domain; nargout = 5)
    diffOrd = vec(collect(diffOrd))
    # (MATLAB counts the ';' in the string of the first order system.)
    if sum(diffOrd) - 1 > 2
        cheb_error("CHEBFUN:CHEBOP:quiver:tooHighOrder",
                   "The ODE passed to chebop/quiver must either be a scalar, second " *
                   "order ODE or a system of two first order equations.")
    end

    # Grid:
    y1 = linspace(xl[1], xl[end], xpts)
    y2 = linspace(yl[1], yl[end], ypts)
    x = [a for b in y2, a in y1]   # meshgrid
    y = [b for b in y2, a in y1]
    u = zeros(size(x))
    v = zeros(size(x))
    t = 0.0

    if length(diffOrd) == 1 && diffOrd[1] == 1   # Slope field
        for i in eachindex(x)
            res = firstOrderFun(x[i], [y[i]])
            u[i] = 1
            v[i] = real(res[1])
        end
    else                                         # Phase plane
        for i in eachindex(x)
            res = firstOrderFun(t, [x[i]; y[i]])
            u[i] = real(res[1])
            v[i] = real(res[2])
        end
    end

    if normalize
        nrm = sqrt.(u .^ 2 + v .^ 2)
        u = u ./ nrm
        v = v ./ nrm
    end

    return x, y, u, v
end
