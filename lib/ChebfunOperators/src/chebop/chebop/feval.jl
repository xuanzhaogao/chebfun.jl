# Port of @chebop/feval.m and subsref.m (call syntax N(u)).

"""
    out = feval(N, u)            # N.op(u) or N.op(x, u)
    out = feval(N, x, u)
    out = feval(N, x, u1, u2, ...)
    out = feval(N, u1, u2, ...)
    A = feval(N, n)              # n x n collocation matrix (deprecated)

Port of CHEBOP/FEVAL: apply the operator of the CHEBOP `N` (without the
boundary conditions) to the function(s) `u`.  CHEBMATRIX inputs are expanded
into their blocks.  `N(u, ...)` is the same.

`feval(N, n)` with an integer `n` returns the `n x n` CHEBCOLLOC2
discretization of a linear operator (deprecated; use `matrix(N, n)`).
"""
function feval(N::ChebOp, varargin...)
    nargs = length(varargin)

    if nargs == 1 && isnumeric_op(varargin[1])
        # Deprecated: FEVAL(N, DIM) for the matrix of the operator.
        cheb_warn("CHEBFUN:CHEBOP:feval:deprecated",
                  "FEVAL(N, DIM) or N(DIM) exists only to provide backwards\n" *
                  "compatibility with ATAP. The preferred method for visualizing a\n" *
                  "discretization of a linear CHEBOP is MATRIX(N, DIM). Note, however,\n" *
                  "that these may not give the same result due to changes in how\n" *
                  "CHEBOP discretizes differential operators.")
        warning_off("CHEBFUN:CHEBOP:feval:deprecated")

        # Remove BCs:
        throwBCwarning = false
        N = copy(N)
        if !_isemptyval(N.lbc)
            N.lbc = nothing
            throwBCwarning = true
        end
        if !_isemptyval(N.rbc)
            N.rbc = nothing
            throwBCwarning = true
        end
        if !_isemptyval(N.bc)
            N.bc = nothing
            throwBCwarning = true
        end
        if throwBCwarning
            cheb_warn("CHEBFUN:CHEBOP:feval:BCs",
                      "Boundary conditions are not supported in FEVAL(N, DIM).")
        end

        n = Int(varargin[1][1])
        L = linop(N)
        pref = copy(cheboppref())
        disc = pref.discretization
        if (disc isa AbstractString || disc isa Symbol) && lowercase(String(disc)) == "values"
            pref.discretization = chebcolloc2
        elseif disc isa Function && disc !== chebcolloc2
            cheb_error("CHEBFUN:CHEBOP:feval:notColloc2",
                       "FEVAL(N, DIM) only supports CHEBCOLLOC2 discretizations.\n" *
                       "Use MATRIX(N, DIM) or change the discretization in CHEBOPPREF.")
        end

        A = matrix(L, n, pref) # has n rows but maybe more columns
        d = maximum(L.diffOrder)
        x1, _, w1 = chebpts(ChebTech1, n; nargout = 3)
        x2 = chebpts(ChebTech2, n)
        x3 = chebpts(ChebTech2, n + d)
        return barymat(x2, x1, w1) * A * barymat(x3, x2)
    elseif nargs == 2 && (varargin[2] isa AbstractString || varargin[2] isa Symbol) &&
            lowercase(String(varargin[2])) == "oldschool"
        return matrix(N, varargin...)
    end

    return _chebop_evalOp(getfield(N, :op), N.domain, varargin...)
end

# Shared by FEVAL and callback properties when a ChebMatrix is supplied.
# Dispatch on the callback at its evaluation sites.
Base.@nospecializeinfer function _chebop_evalOp(@nospecialize(op), dom, varargin...)
    nargs = length(varargin)
    numberOfInputs = _chebop_nargin(op)

    if numberOfInputs == 0
        return nothing
    end

    if numberOfInputs == 1
        u = varargin[1]
        if u isa AbstractChebMatrix && maximum(size(u)) == 1
            u = u.blocks[1]
        end
        out = op(u)

    elseif numberOfInputs == 2
        if nargs == 1
            u = varargin[1]
            x = chebfun(t -> t, dom)
            nc = _chebop_numcols(u)
            if nc > 1
                x = repmat(x, 1, nc)
            end
        elseif nargs == numberOfInputs
            x = varargin[1]
            u = varargin[2]
        else
            cheb_error("CHEBFUN:CHEBOP:feval:numInputs",
                       "Unexpected number of input arguments.")
        end
        if u isa AbstractChebMatrix && maximum(size(u)) == 1
            u = u.blocks[1]
        end
        out = op(x, u)

    else
        # Evaluate the operator on each column of the inputs.
        numCols = maximum(_chebop_numcols(v) for v in varargin)
        # Expand CHEBMATRIX arguments into their blocks (MATLAB: args = [args,
        # varargin{k}.blocks.'] ... args = args.'):
        argsM = Matrix{Any}(undef, 0, 0)
        for v in varargin
            piece = v isa AbstractChebMatrix ? permutedims(v.blocks) : reshape(Any[v], 1, 1)
            argsM = isempty(argsM) ? Matrix{Any}(piece) : hcat(argsM, piece)
        end
        argsM = permutedims(argsM)

        if numCols > 1
            outs = Any[]
            for k in 1:numCols
                if size(argsM, 2) >= k
                    argsk = Any[argsM[:, k]...]
                else
                    # Array-valued CHEBFUN inputs: use their k-th columns.
                    argsk = Any[_chebop_numcols(a) > 1 ? extractColumns(a, k) : a
                                for a in argsM[:, 1]]
                end
                push!(outs, _chebop_doEval(op, dom, numberOfInputs, argsk))
            end
            out = horzcat(outs...)
        else
            out = _chebop_doEval(op, dom, numberOfInputs, Any[vec(argsM)...])
        end
    end

    if out isa AbstractVector && !(out isa AbstractVector{<:Number}) &&
            any(v -> v isa ChebFun || v isa Quasimatrix, out)
        out = vcat(out...)
    end
    return out
end

# Number of columns (MATLAB size(v, 2)) of an argument of FEVAL.
_chebop_numcols(v::Union{ChebFun,Quasimatrix}) = numColumns(v)
_chebop_numcols(v::AbstractChebMatrix) = size(v, 2)
_chebop_numcols(v::AbstractMatrix) = size(v, 2)
_chebop_numcols(v) = 1

Base.@nospecializeinfer function _chebop_doEval(@nospecialize(op), dom, numberOfInputs, args)
    if length(args) == numberOfInputs - 1
        x = chebfun(t -> t, dom)
        args = Any[x; args]
    end
    return op(args...)
end

# Port of CHEBOP/SUBSREF '()': N(u) is FEVAL(N, u).
(N::ChebOp)(args...) = feval(N, args...)
