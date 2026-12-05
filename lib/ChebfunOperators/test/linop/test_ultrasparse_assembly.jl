using ChebfunOperators, LinearAlgebra, Test
using SparseArrays: sparse, rowvals, nonzeros

@testset "Ultraspherical CSC assembly" begin
    for n in (0, 1, 2, 9, 128)
        first_derivative = sparse(1:n-1, 2:n, Float64.(1:n-1), n, n)
        for order in (0, 1, 2, 4, 9)
            reference = sparse(1.0I, n, n)
            for s in 1:order
                stage = s == 1 ? first_derivative :
                        sparse(1:n-1, 2:n, fill(2.0 * (s - 1), max(0, n - 1)), n, n)
                reference = stage * reference
            end
            actual = @inferred ChebfunOperators._ultraS_diffmat(n, max(1,order))
            if order == 0
                actual = ultraS_diffmat(n, order)
            end
            @test actual.colptr == reference.colptr
            @test rowvals(actual) == rowvals(reference)
            @test isequal(nonzeros(actual), nonzeros(reference))
        end
        for (k1, k2) in ((0, -1), (0, 0), (0, 4), (1, 2), (0.5, 2.5))
            reference = sparse(1.0I, n, n)
            for lam in k1:k2
                d = [i == 1 ? 1.0 : (iszero(lam) ? 0.5 : lam / (lam + i - 1)) for i in 1:n]
                e = [iszero(lam) ? -0.5 : -(lam / (lam + i + 1)) for i in 1:n-2]
                reference = sparse([1:n; 1:n-2], [1:n; 3:n], [d; e], n, n) * reference
            end
            actual = @inferred ChebfunOperators._ultraS_conversion_matrix(n, k1:k2)
            @test actual.colptr == reference.colptr
            @test rowvals(actual) == rowvals(reference)
            @test isequal(nonzeros(actual), nonzeros(reference))
        end
    end
    n = 65_536
    coefficients = cos.(1.0:n)
    expected = coefficients
    for lam in 0:4
        diagonal = [i == 1 ? 1.0 : (lam == 0 ? 0.5 : lam / (lam + i - 1)) for i in 1:n]
        y = diagonal .* expected
        y[1:n-2] .-= diagonal[3:n] .* expected[3:n]
        expected = y
    end
    @test isapprox(ultraS_convertmat(n, 0, 4) * coefficients, expected; rtol=8eps())
    order = 4
    d = ultraS_diffmat(n, order)
    @test d * coefficients == [Float64.(order:n-1) .* 48 .* coefficients[order+1:end]; zeros(order)]
end
