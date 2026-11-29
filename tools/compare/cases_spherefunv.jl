# SPHEREFUNV cases (MATLAB code, Julia code): values, norms, lengths and
# ranks of the components after the vector calculus operations, arithmetic,
# helmholtzdecomp, compose with CHEBFUN3, and the icosahedral quiver nodes.
# (MATLAB's `F.components{j}` subsref fails for j > 1: the cell is
# extracted first.)
#
# Known difference: in "sphv cross lens" the row length of the second
# component is 73 in Julia and 71 in MATLAB.  It comes from the SPHEREFUN
# product Fc{1}.*Gc{3} (noise-level chopping in the SPHEREFUN constructor;
# with MATLAB's FFTW library another product gets 73 instead).  The ranks of
# dot/vorticity results (sums of products) differ by one for the same
# reason, so those cases compare values only; the values agree to 1e-15.
const _SPHV_F = "f = spherefun(@(x,y,z) cos((x+.1).*y.*z)); F = grad(f); "
const _SPHV_FJ = "f = spherefun((x, y, z) -> cos((x + 0.1) * y * z)); F = grad(f); "
const _SPHV_G = "g = spherefun(@(x,y,z) sin(y.*z)); G = grad(g); "
const _SPHV_GJ = "g = spherefun((x, y, z) -> sin(y * z)); G = grad(g); "
_sphv_lens(m) = "Hc = H.components; out = []; for j = 1:3, [a,b] = length(Hc{j}); out = [out length(Hc{j}) a b]; end"
const _SPHV_LENSJ = "out = reduce(vcat, [[length(c), length(c; nargout = 2)...] for c in H.components])"
CASES = [
    ("sphv grad vals", _SPHV_F * "out = F([0.3 -1 2], [0.7 0.2 2.5]);",
                       _SPHV_FJ * "out = F([0.3, -1, 2], [0.7, 0.2, 2.5])"),
    ("sphv grad lens", _SPHV_F * "H = F; " * _sphv_lens(0),
                       _SPHV_FJ * "H = F; " * _SPHV_LENSJ),
    ("sphv norm", _SPHV_F * "out = norm(F);", _SPHV_FJ * "out = norm(F)"),
    ("sphv feval xyz", _SPHV_F * "out = F([0.6 0 -0.48], [0.8 0.6 0.6], [0 0.8 0.64]);",
                       _SPHV_FJ * "out = F([0.6, 0, -0.48], [0.8, 0.6, 0.6], [0, 0.8, 0.64])"),
    ("sphv curl", _SPHV_F * "H = curl(F); out = [norm(H) H(0.3, 0.7).'];",
                  _SPHV_FJ * "H = curl(F); out = [norm(H); vec(H(0.3, 0.7))]"),
    ("sphv curl lens", _SPHV_F * "H = curl(F); " * _sphv_lens(0),
                       _SPHV_FJ * "H = curl(F); " * _SPHV_LENSJ),
    ("sphv div", _SPHV_F * "d = div(F); [m,n] = length(d); out = [norm(d) length(d) m n d(0.3, 0.7)];",
                 _SPHV_FJ * "d = div(F); out = [norm(d), length(d), length(d; nargout = 2)..., d(0.3, 0.7)]"),
    ("sphv vort", _SPHV_F * _SPHV_G * "d = vort(F + 3.*curl(g)); out = [norm(d) d(0.3, 0.7)];",
                  _SPHV_FJ * _SPHV_GJ * "d = vort(F + 3 .* curl(g)); out = [norm(d), d(0.3, 0.7)]"),
    ("sphv cross", _SPHV_F * _SPHV_G * "H = cross(F, G); out = [norm(H) H(0.3, 0.7).'];",
                   _SPHV_FJ * _SPHV_GJ * "H = cross(F, G); out = [norm(H); vec(H(0.3, 0.7))]"),
    ("sphv cross lens", _SPHV_F * _SPHV_G * "H = cross(F, G); " * _sphv_lens(0),
                        _SPHV_FJ * _SPHV_GJ * "H = cross(F, G); " * _SPHV_LENSJ),
    ("sphv dot", _SPHV_F * _SPHV_G * "d = dot(F, G + F); out = [norm(d) d(0.3, 0.7)];",
                 _SPHV_FJ * _SPHV_GJ * "d = dot(F, G + F); out = [norm(d), d(0.3, 0.7)]"),
    ("sphv normal/tangent", "F = spherefunv(@(x,y,z) cos(x.*y), @(x,y,z) z + x, @(x,y,z) exp(y)); N = normal(F); T = tangent(F); out = [norm(N) norm(T) N(0.3,0.7).' T(0.3,0.7).'];",
                            "F = spherefunv((x, y, z) -> cos(x * y), (x, y, z) -> z + x, (x, y, z) -> Chebfun.mexp(y)); N = normal(F); T = tangent(F); out = [norm(N); norm(T); vec(N(0.3, 0.7)); vec(T(0.3, 0.7))]"),
    ("sphv arith", _SPHV_F * _SPHV_G * "H = (2*F - G).*f + [1;2;3]; out = [norm(H) H(0.3, 0.7).'];",
                   _SPHV_FJ * _SPHV_GJ * "H = (2 * F - G) .* f + [1, 2, 3]; out = [norm(H); vec(H(0.3, 0.7))]"),
    ("sphv mtimes", _SPHV_F * _SPHV_G * "h = [1 2 3]*F; d = F'*G; out = [norm(h) norm(d) h(0.3, 0.7) d(0.3, 0.7)];",
                    _SPHV_FJ * _SPHV_GJ * "h = [1 2 3] * F; d = F' * G; out = [norm(h), norm(d), h(0.3, 0.7), d(0.3, 0.7)]"),
    ("sphv minandmax2est", _SPHV_F * "out = minandmax2est(F);", _SPHV_FJ * "out = minandmax2est(F)"),
    ("sphv coeffs2", _SPHV_F * "[X, Y, Z] = coeffs2(F, 8, 6); out = [X; Y; Z];",
                     _SPHV_FJ * "X, Y, Z = coeffs2(F, 8, 6); out = [X; Y; Z]"),
    ("sphv helmholtzdecomp", "f = tangent(spherefunv(@(x,y,z) cos(x.*y.*z), @(x,y,z) sin(x+.1*y+5*z.^2), @(x,y,z) x.*y.*z)); [u, v] = helmholtzdecomp(f); [m1,n1] = length(u); [m2,n2] = length(v); out = [norm(u) norm(v) length(u) m1 n1 length(v) m2 n2 u(0.3,0.7) v(0.3,0.7)];",
                             "f = tangent(spherefunv((x, y, z) -> cos(x * y * z), (x, y, z) -> sin(x + 0.1 * y + 5 * z^2), (x, y, z) -> x * y * z)); u, v = helmholtzdecomp(f); out = [norm(u), norm(v), length(u), length(u; nargout = 2)..., length(v), length(v; nargout = 2)..., u(0.3, 0.7), v(0.3, 0.7)]"),
    ("sphv compose chebfun3v", "F = spherefunv(@(x,y,z) x, @(x,y,z) y, @(x,y,z) z); G = chebfun3v(@(x,y,z) x.*y, @(x,y,z) cos(y), @(x,y,z) z + x); H = G(F); out = [norm(H) H(0.3, 0.7).'];",
                               "F = spherefunv((x, y, z) -> x, (x, y, z) -> y, (x, y, z) -> z); G = chebfun3v((x, y, z) -> x * y, (x, y, z) -> cos(y), (x, y, z) -> z + x); H = G(F); out = [norm(H); vec(H(0.3, 0.7))]"),
]
