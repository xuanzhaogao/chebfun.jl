# Port of lobpts.m and radaupts.m.

# The second-kind compatibility case receives nodes from the preferred domain.
function _quadmisc_preferred_points(n::Int, alp::Real, bet::Real)
    a, b = promote(float(alp), float(bet))
    return a == b == 0.5 ? chebpts(n + 2, 2) : nothing
end

function _quadmisc_jacpts_rule(n::Int, alp::Real, bet::Real, execution::ExecutionOptions,
                              points::Union{Nothing,Vector})
    a, b = promote(float(alp), float(bet))
    if n > 1 && a == b == 0.5
        x = points === nothing ? _chebpts_nodes(ChebTech2, n + 2) : points
        return _jacpts_second_kind(x, n, _POINTS_INTERVAL, a, b)
    end
    rule = jacpts(n, alp, bet; nargout = 3, execution)
    if a isa Float64 && b isa Float64
        return rule::NTuple{3,Vector{Float64}}
    end
    return rule
end

"""
    x = lobpts(n)
    x = lobpts(n, alpha, beta)
    x, w, v = lobpts(n, alpha=0, beta=0; nargout=3)

Port of lobpts.m: Gauss-Jacobi-Lobatto nodes (including -1 and 1), weights
and barycentric weights (via `jacpts(n-2, alpha+1, beta+1)`). Pass
`execution=ExecutionOptions(threading=:serial)` to force serial execution.
"""
function lobpts(n::Integer, alp::Real = 0, bet::Real = 0; nargout::Int = 1,
                execution::ExecutionOptions = ExecutionOptions())
    n = Int(n)
    points = n > 3 ? _quadmisc_preferred_points(n - 2, alp + 1, bet + 1) : nothing
    return _point_grids_legacy_output(nargout, _lobpts_rule(n, alp, bet, execution, points)...)
end

function _lobpts_rule(n::Int, alp::Real, bet::Real, execution::ExecutionOptions,
                     points::Union{Nothing,Vector} = nothing)
    if n == 1
        cheb_error("CHEBFUN:lobpts:notSupported", "N = 1 is not supported.")
    elseif n == 2
        x = [-1.0, 1.0]
        w = 2^(1 + alp + bet) .* [beta(bet + 1, alp + 2), beta(alp + 1, bet + 2)]
        v = [-1.0, 1.0]
        return x, w, v
    end
    # Call JACPTS():
    xi, w, v = _quadmisc_jacpts_rule(n - 2, alp + 1, bet + 1, execution, points)
    # Nodes:
    x = [-1.0; xi; 1.0]
    # Quadrature weights:
    w = [-1.0; w; 1.0]
    w = w ./ (1 .- x .^ 2)
    if alp == 0 && bet == 0
        w[1] = 2 / (n * (n - 1))
        w[n] = 2 / (n * (n - 1))
    else
        w[1] = 2^(1 + alp + bet) * beta(bet + 1, alp + n) * beta(bet + 2, n - 2) * (n - 2)
        w[n] = 2^(1 + alp + bet) * beta(alp + 1, bet + n) * beta(alp + 2, n - 2) * (n - 2)
    end
    # Barycentric weights:
    v = v ./ (1 .- xi .^ 2)
    v = v ./ maximum(abs.(v))
    rhs = -[sum(v); sum(v .* xi)]
    vend = [1.0 1.0; -1.0 1.0] \ rhs
    v = [vend[1]; v; vend[2]]
    return x, w, v
end

"""
    x = radaupts(n)
    x = radaupts(n, alpha, beta)
    x, w, v = radaupts(n, alpha=0, beta=0; nargout=3)

Port of radaupts.m: Gauss-Jacobi-Radau nodes (including -1), weights and
barycentric weights (via `jacpts(n-1, alpha, beta+1)`). Pass
`execution=ExecutionOptions(threading=:serial)` to force serial execution.
"""
function radaupts(n::Integer, alp::Real = 0, bet::Real = 0; nargout::Int = 1,
                  execution::ExecutionOptions = ExecutionOptions())
    n = Int(n)
    points = n > 2 ? _quadmisc_preferred_points(n - 1, alp, bet + 1) : nothing
    return _point_grids_legacy_output(nargout, _radaupts_rule(n, alp, bet, execution, points)...)
end

function _radaupts_rule(n::Int, alp::Real, bet::Real, execution::ExecutionOptions,
                       points::Union{Nothing,Vector} = nothing)
    if n == 1
        x = [-1.0]
        w = [2^(1 + alp + bet) * beta(1 + alp, 1 + bet)]
        v = [1.0]
        return x, w, v
    end
    # Call JACPTS():
    xi, w, v = _quadmisc_jacpts_rule(n - 1, alp, bet + 1, execution, points)
    # Nodes:
    x = [-1.0; xi]
    # Quadrature weights:
    wi = w ./ (1 .+ xi)
    if alp == 0 && bet == 0
        w = [2 / n^2; wi]
    else
        w = [2^(alp + bet + 1) * beta(bet + 1, n) * beta(alp + n, bet + 1) * (bet + 1); wi]
    end
    # Barycentric weights:
    v = v ./ (1 .+ xi)
    v = v ./ maximum(abs.(v))
    v1 = -sum(v)
    v = [v1; v]
    return x, w, v
end
