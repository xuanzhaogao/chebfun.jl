# MATLAB built-ins needed by the chebop2 component (implemented from their
# documented definitions; included from src/chebop2/include.jl).

"""
    r = mrank(A)

MATLAB `rank(A)` of a matrix: the number of singular values of `A` larger
than `max(size(A)) * eps(norm(A))` (Julia's `rank` uses a different default
tolerance).
"""
function mrank(A::AbstractMatrix)
    isempty(A) && return 0
    s = svdvals(Matrix(A))
    tol = maximum(size(A)) * eps(maximum(s))
    return count(>(tol), s)
end
mrank(a::Number) = a == 0 ? 0 : 1

"""
    AA, BB, Q, Z = mqz(A, B)

MATLAB `[AA, BB, Q, Z] = qz(A, B)` (default 'complex' mode): the complex
generalized Schur (QZ) decomposition `Q*A*Z = AA`, `Q*B*Z = BB` with `AA`,
`BB` upper triangular and `Q`, `Z` unitary (LAPACK zgges).
"""
function mqz(A::AbstractMatrix, B::AbstractMatrix)
    F = schur(Matrix{ComplexF64}(A), Matrix{ComplexF64}(B))
    return F.S, F.T, Matrix(F.Q'), F.Z
end

"""
    X = lyap(A, B, C)

MATLAB `lyap(A, B, C)` (Control System Toolbox): the solution `X` of the
Sylvester equation `A*X + X*B + C = 0`, computed by the Bartels-Stewart
algorithm (Schur decompositions of A and B, LAPACK trsyl).  Throws an error
if the equation is singular (A and -B have a common eigenvalue).
"""
function lyap(A::AbstractMatrix, B::AbstractMatrix, C::AbstractMatrix)
    T = promote_type(eltype(A), eltype(B), eltype(C), Float64)
    X = sylvester(Matrix{T}(A), Matrix{T}(B), Matrix{T}(C))
    if !all(isfinite, X)
        cheb_error("Controllib:general:Unique", "The solution of this Sylvester equation does not exist or is not unique.")
    end
    return X
end
