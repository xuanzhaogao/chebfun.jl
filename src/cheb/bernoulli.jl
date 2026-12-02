# Port of +cheb/bernoulli.m.

"""
    B = cheb.bernoulli(N)

Return the first `N+1` Bernoulli polynomials as columns on `[0, 1]`.
For example, `B(0, :)` gives the corresponding Bernoulli numbers.
"""
function bernoulli(N::Real)
    x = chebfun(x -> x, [0, 1])

    # Initialize the constant 1 as the first Bernoulli polynomial.
    B = 0*x + 1
    # Compute the requested polynomials.
    for j in 1:floor(Int, N)
        B = assignColumns(B, j+1, j*cumsum(B[:, j]))
        B = assignColumns(B, j+1, B[:, j+1] - sum(B[:, j+1]))
    end
    return B
end
