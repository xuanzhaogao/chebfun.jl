# The CHEBFUN2 / CHEBFUN2V branches of @chebfun/compose.m (methods involving
# a CHEBFUN2 belong to the chebfun2 component).

"""
    compose(f::ChebFun, op::ChebFun2)
    compose(f::ChebFun, op::ChebFun2v)

(`f` may also be a quasimatrix, e.g. with columns of different techs.)

`op(f)` for a CHEBFUN `f` with one column (interpreted as op(real(f),
imag(f)), regardless whether f is real or complex) or with two real columns
(op(f(:,1), f(:,2))).  With a CHEBFUN2V `op` the result has one column per
component (port of the CHEBFUN2/CHEBFUN2V branches of @chebfun/compose.m).
"""
function compose(f::Union{ChebFun,Quasimatrix}, op::ChebFun2)
    if size(f, 2) == 1
        # Interpret as OP(real(f), imag(f)), regardless whether f is real- or
        # complex-valued.
        return compose(horzcat(real(f), imag(f)), op)
    elseif size(f, 2) == 2
        # Extract the two columns of f:
        x = extractColumns(f, 1)
        y = extractColumns(f, 2)
        # Make sure each column is real-valued:
        if !isreal(x) || !isreal(y)
            cheb_error("CHEBFUN:CHEBFUN:compose:complex2",
                       "CHEBFUN2(f) is defined for a chebfun f with one complex or two real columns.")
        end
        # Compose:
        opv = VecOp(t -> _sa_tocol(feval(op, _sa_tocol(feval(x, t)), _sa_tocol(feval(y, t)))))
        if isPeriodicTech(x) && isPeriodicTech(y)
            # OP(f) should be periodic if f is:
            return chebfun(opv, x.domain, "trig")
        else
            return chebfun(opv, x.domain)
        end
    else
        cheb_error("CHEBFUN:CHEBFUN:compose:Cheb2ofCheb",
                   "CHEBFUN2(f) is defined for a chebfun f with one complex or two real columns.")
    end
end

function compose(f::Union{ChebFun,Quasimatrix}, op::ChebFun2v)
    if size(f, 2) == 1
        # Interpret as OP(real(f), imag(f)), regardless whether f is real- or
        # complex-valued.
        return compose(horzcat(real(f), imag(f)), op)
    elseif size(f, 2) == 2
        # Call compose for each component of OP.
        F = compose(f, op.components[1])
        for jj in 2:op.nComponents
            F = horzcat(F, compose(f, op.components[jj]))
        end
        return F
    else
        cheb_error("CHEBFUN:CHEBFUN:compose:Cheb2VofCheb",
                   "CHEBFUN2V(f) is defined for a chebfun f with one complex or two real columns.")
    end
end

# A chebfun can be composed with CHEBFUN2 and CHEBFUN2V objects: f(G).
_subsref_iscomposable(::SeparableApprox) = true
_subsref_iscomposable(::ChebFun2v) = true

# A SEPARABLEAPPROX can be composed with CHEBFUN3 and CHEBFUN3V objects:
# f(G) and f(G1, G2) (the compositions themselves are CHEBFUN3 methods).
_sa_iscomposable(::Union{ChebFun3,ChebFun3v}) = true
