# Julia-specific: treeVar.toFirstOrder compared with MATLAB R2025a (values of
# the first order system at t = 0.7, u = (1:n)/7; coefficient at 0.7).
using ChebfunCore, Chebfun1D, ChebfunOperators, Test

function _test_tfo_matlab_errid(f)
    try
        f()
    catch e
        return e isa ChebfunError ? e.identifier : string(typeof(e))
    end
    return ""
end

@testset "treeVar/toFirstOrder_matlab" begin
    dom = [0, 2]
    x = chebfun(x -> x, dom)
    cases = [
        ((x, u) -> 5 * (diff(u, 2) + sin(x) .* u) + u .^ 2,
         [0.285714285714286, 0.103887269170126], [2], 5.0),
        ((x, u) -> exp(x) .* (2 * diff(u, 3) - diff(u)) + u .* diff(u),
         [0.285714285714286, 0.428571428571429, 0.0953011150836352], [3], 4.02750541494095),
        (u -> (diff(u, 2) + u) .* 3 - 1,
         [0.285714285714286, 0.523809523809524], [2], 3.0)]
    for (f, r, o, c1) in cases
        a, idx, d, c, orders = treeVar_toFirstOrder(f, 1, dom)
        n = sum(orders)
        @test orders == o
        @test maximum(abs.(a(0.7, collect(1:n) ./ 7) - r)) < 1e-14
        cv = c[1] isa Number ? c[1] : feval(c[1], 0.7)
        @test abs(cv - c1) < 1e-14
    end
    # A unary operator around a sum containing the highest derivative: MATLAB
    # fails (expandTree is called unqualified in a static method).
    @test _test_tfo_matlab_errid(() -> treeVar_toFirstOrder(u -> -(diff(u, 2) + u), 1, dom)) ==
          "MATLAB:UndefinedFunction"
    @test _test_tfo_matlab_errid(() -> treeVar_toFirstOrder(
              (x, u, v) -> [diff(u) + v .^ 2; -(diff(v, 2) - u)], 1, dom)) == "MATLAB:UndefinedFunction"
end
