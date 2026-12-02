# Port of +cheb/normal2.m.

"""
    p = cheb.normal2(mu, Sigma[, dom])

Return a ChebFun2 for the joint normal density of two variables with means
`mu` and symmetric positive definite covariance matrix `Sigma`. If the
finite domain `dom` is omitted, choose it so the density is essentially
zero at the boundary.
"""
function normal2(mu, Sigma, dom = nothing)
    Sigma = float.(Sigma)
    if !ishermitian(Sigma) || any(<(0), eigvals(Sigma))
        cheb_error("CHEB:NORMAL2:covariance:nonSymPosDef",
                   "Covariance matrix must be symmetric positive definite.")
    end
    if dom === nothing
        sig = svdvals(Sigma)
        dom = [mu[1]-4*sig[1], mu[1]+4*sig[1], mu[2]-4*sig[1], mu[2]+4*sig[1]]
    end

    x = chebfun2((x, y) -> x, dom)
    y = chebfun2((x, y) -> y, dom)
    invSig = inv(Sigma)
    x = x - mu[1]
    y = y - mu[2]
    z = invSig[1,1]*x.^2 + (invSig[1,2]+invSig[2,1])*x.*y + invSig[2,2]*y.^2
    normalization = 2*pi*msqrt(det(Sigma))

    return exp(-z/2)/normalization
end
