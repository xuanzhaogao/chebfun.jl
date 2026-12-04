# Port of tests/chebop/test_multipleOutputs.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra
using ChebfunCore: MStruct

@testset "chebop/multipleOutputs" begin
    # Check that syntax [u,v,w] = N\0 works.
    # (MATLAB isstruct(info) -> info isa MStruct.)

    ## BVP scalar case
    dom = [0, 2]
    N = chebop((x, u) -> diff(u, 2) + 0.01 * sin(u), dom)
    N.lbc = 0
    N.rbc = 2
    u = N \ 0
    @test u isa ChebFun

    ## BVP scalar case with info
    dom = [0, 2]
    N = chebop((x, u) -> diff(u, 2) + 0.01 * sin(u), dom)
    N.lbc = 0
    N.rbc = 2
    u, info = mldivide(N, 0; nargout = 2)
    @test u isa ChebFun && info isa MStruct

    ## IVP scalar case
    dom = [0, 2]
    N = chebop((x, u) -> diff(u, 2) + sin(u), dom)
    N.lbc = u -> [u; diff(u) - 1]
    u = N \ 0
    @test u isa ChebFun

    ## IVP scalar case with info
    dom = [0, 2]
    N = chebop((x, u) -> diff(u, 2) + sin(u), dom)
    N.lbc = u -> [u; diff(u) - 1]
    u, info = mldivide(N, 0; nargout = 2)
    @test u isa ChebFun && info isa MStruct

    ## BVP two var case, one output
    dom = [0, 2]
    N = chebop((x, u, v) -> [diff(u, 2) + 0.1 * sin(u) + v; diff(v, 2) + 0.1 * cos(v) + u], dom)
    N.lbc = (u, v) -> [u - 1; diff(v)]
    N.rbc = (u, v) -> [diff(v); v + 1]
    u = N \ 0
    @test u isa ChebMatrix

    ## BVP two var case, two outputs
    dom = [0, 2]
    N = chebop((x, u, v) -> [diff(u, 2) + 0.1 * sin(u) + v; diff(v, 2) + 0.1 * cos(v) + u], dom)
    N.lbc = (u, v) -> [u - 1; diff(v)]
    N.rbc = (u, v) -> [diff(v); v + 1]
    u, v = mldivide(N, 0; nargout = 2)
    @test u isa ChebFun && v isa ChebFun

    ## BVP two var case with info
    dom = [0, 2]
    N = chebop((x, u, v) -> [diff(u, 2) + 0.1 * sin(u) + v; diff(v, 2) + 0.1 * cos(v) + u], dom)
    N.lbc = (u, v) -> [u - 1; diff(v)]
    N.rbc = (u, v) -> [diff(v); v + 1]
    u, v, info = mldivide(N, 0; nargout = 3)
    @test u isa ChebFun && v isa ChebFun && info isa MStruct

    ## IVP two var case
    dom = [0, 2]
    N = chebop((x, u, v) -> [diff(u, 2) + 0.1 * sin(u) - v; diff(v, 2) + 0.1 * cos(v) - u], dom)
    N.lbc = (u, v) -> [u - 1; v + 1; diff(u); diff(v)]
    u = N \ 0
    @test u isa ChebMatrix

    ## IVP two var case, two outputs
    dom = [0, 2]
    N = chebop((x, u, v) -> [diff(u, 2) + 0.1 * sin(u) - v; diff(v, 2) + 0.1 * cos(v) - u], dom)
    N.lbc = (u, v) -> [u - 1; v + 1; diff(u); diff(v)]
    u, v = mldivide(N, 0; nargout = 2)
    @test u isa ChebFun && v isa ChebFun

    ## IVP two var case with info
    dom = [0, 2]
    N = chebop((x, u, v) -> [diff(u, 2) + 0.1 * sin(u) - v; diff(v, 2) + 0.1 * cos(v) - u], dom)
    N.lbc = (u, v) -> [u - 1; v + 1; diff(u); diff(v)]
    u, v, info = mldivide(N, 0; nargout = 3)
    @test u isa ChebFun && v isa ChebFun && info isa MStruct

    ## BVP four var case
    dom = [0, 2]
    N = chebop((x, u, v, w, y) -> [
            diff(u) + 0.1 * sin(u) + w;
            diff(v) + 0.1 * sin(w) + y;
            diff(w) + 0.1 * sin(y) - u;
            diff(y) + 0.1 * sin(u) - v], dom)
    N.lbc = (u, v, w, y) -> [u - 1; v + 1]
    N.rbc = (u, v, w, y) -> [w + 0.5; y - 0.5]
    u = N \ 0
    @test u isa ChebMatrix

    ## BVP four var case, multiple outputs
    dom = [0, 2]
    N = chebop((x, u, v, w, y) -> [
            diff(u) + 0.1 * sin(u) + w;
            diff(v) + 0.1 * sin(w) + y;
            diff(w) + 0.1 * sin(y) - u;
            diff(y) + 0.1 * sin(u) - v], dom)
    N.lbc = (u, v, w, y) -> [u - 1; v + 1]
    N.rbc = (u, v, w, y) -> [w + 0.5; y - 0.5]
    u, v, w, y = mldivide(N, 0; nargout = 4)
    @test u isa ChebFun && v isa ChebFun &&
          w isa ChebFun && y isa ChebFun

    ## BVP four var case with info
    dom = [0, 2]
    N = chebop((x, u, v, w, y) -> [
            diff(u) + 0.1 * sin(u) + w;
            diff(v) + 0.1 * sin(w) + y;
            diff(w) + 0.1 * sin(y) - u;
            diff(y) + 0.1 * sin(u) - v], dom)
    N.lbc = (u, v, w, y) -> [u - 1; v + 1]
    N.rbc = (u, v, w, y) -> [w + 0.5; y - 0.5]
    u, v, w, y, info = mldivide(N, 0; nargout = 5)
    @test u isa ChebFun && v isa ChebFun &&
          w isa ChebFun && y isa ChebFun && info isa MStruct

    ## IVP four var case
    dom = [0, 2]
    N = chebop((x, u, v, w, y) -> [
            diff(u) + 0.1 * sin(u) + w;
            diff(v) + 0.1 * sin(w) + y;
            diff(w) + 0.1 * sin(y) - u;
            diff(y) + 0.1 * sin(u) - v], dom)
    N.lbc = (u, v, w, y) -> [u - 1; v + 1; w - 0.5; y + 0.5]
    u = N \ 0
    @test u isa ChebMatrix

    ## IVP four var case, multiple outputs
    dom = [0, 2]
    N = chebop((x, u, v, w, y) -> [
            diff(u) + 0.1 * sin(u) + w;
            diff(v) + 0.1 * sin(w) + y;
            diff(w) + 0.1 * sin(y) - u;
            diff(y) + 0.1 * sin(u) - v], dom)
    N.lbc = (u, v, w, y) -> [u - 1; v + 1; w - 0.5; y + 0.5]
    u, v, w, y = mldivide(N, 0; nargout = 4)
    @test u isa ChebFun && v isa ChebFun &&
          w isa ChebFun && y isa ChebFun

    ## IVP four var case with info
    # (As in MATLAB, info here is the one from the BVP four var case above.)
    dom = [0, 2]
    N = chebop((x, u, v, w, y) -> [
            diff(u) + 0.1 * sin(u) + w;
            diff(v) + 0.1 * sin(w) + y;
            diff(w) + 0.1 * sin(y) - u;
            diff(y) + 0.1 * sin(u) - v], dom)
    N.lbc = (u, v, w, y) -> [u - 1; v + 1; w - 0.5; y + 0.5]
    u, v, w, y = mldivide(N, 0; nargout = 4)
    @test u isa ChebFun && v isa ChebFun &&
          w isa ChebFun && y isa ChebFun && info isa MStruct
end
