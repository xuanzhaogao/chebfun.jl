# chebfun3 cases (MATLAB code, Julia code): Tucker ranks, lengths, values,
# integrals, derivatives, arithmetic, chebfun3t and chebfun3v.
const _C3F = [
    ("cosxz_sinxyz", "@(x,y,z) cos(x+z) + sin(x.*y.*z)", "(x,y,z) -> cos(x+z) + sin(x*y*z)", "[-1 1 -1 1 -1 1]", "[-1,1,-1,1,-1,1]"),
    ("xyz_y2z", "@(x,y,z) x.*y.*z + y.^2.*z", "(x,y,z) -> x*y*z + y^2*z", "[-1 1 -1 1 -1 1]", "[-1,1,-1,1,-1,1]"),
    ("runge3", "@(x,y,z) 1./(1+x.^2+y.^2+z.^2)", "(x,y,z) -> 1/(1+x^2+y^2+z^2)", "[-1 1 -1 1 -1 1]", "[-1,1,-1,1,-1,1]"),
    ("inv1px2y2z2_dom2", "@(x,y,z) 1./(1+x.^2.*y.^2.*z.^2)", "(x,y,z) -> 1/(1+x^2*y^2*z^2)", "[-2 2 -2 2 -2 2]", "[-2,2,-2,2,-2,2]"),
    ("sin80x", "@(x,y,z) sin(80*x+y+z)", "(x,y,z) -> sin(80x+y+z)", "[-1 1 -1 1 -1 1]", "[-1,1,-1,1,-1,1]"),
    ("cospixyz_01", "@(x,y,z) cos(pi*x.*y.*z)", "(x,y,z) -> cos(pi*x*y*z)", "[0 1 0 1 0 1]", "[0,1,0,1,0,1]"),
    ("exp_sin_box", "@(x,y,z) exp(x/2+y) + cos(x+z.^2)", "(x,y,z) -> exp(x/2+y) + cos(x+z^2)", "[-3 -2 -1 1 2 3]", "[-3,-2,-1,1,2,3]"),
    ("cos100", "@(x,y,z) cos(100*x)-cos(100*y)-cos(100*z)", "(x,y,z) -> cos(100x)-cos(100y)-cos(100z)", "[0 1 0 1 0 1]", "[0,1,0,1,0,1]"),
    ("tanh3", "@(x,y,z) tanh(3*(x+y+z))", "(x,y,z) -> tanh(3*(x+y+z))", "[-1 1 -1 1 -1 1]", "[-1,1,-1,1,-1,1]"),
]

CASES = Tuple{String,String,String}[]
for (nm, mf, jf, md, jd) in _C3F
    push!(CASES, ("c3 ranks+lengths $nm",
        "f = chebfun3($mf, $md); [r1,r2,r3] = rank(f); [m,n,p] = length(f); out = [r1 r2 r3 m n p];",
        "f = chebfun3($jf, $jd); out = [rank(f; nargout=3)..., length(f; nargout=3)...]"))
    push!(CASES, ("c3 sum3 $nm",
        "f = chebfun3($mf, $md); out = sum3(f);",
        "f = chebfun3($jf, $jd); out = sum3(f)"))
    push!(CASES, ("c3 classic ranks+lengths $nm",
        "f = chebfun3($mf, $md, 'classic'); [r1,r2,r3] = rank(f); [m,n,p] = length(f); out = [r1 r2 r3 m n p];",
        "f = chebfun3($jf, $jd, \"classic\"); out = [rank(f; nargout=3)..., length(f; nargout=3)...]"))
    push!(CASES, ("c3 classic sum3 $nm",
        "f = chebfun3($mf, $md, 'classic'); out = sum3(f);",
        "f = chebfun3($jf, $jd, \"classic\"); out = sum3(f)"))
end
append!(CASES, [
    ("c3 feval pts", "f = chebfun3(@(x,y,z) cos(x+z) + sin(x.*y.*z)); x = [0.1; -0.7; 0.33]; out = f(x, flipud(x), x.^2);",
                     "f = chebfun3((x,y,z) -> cos(x+z) + sin(x*y*z)); x = [0.1, -0.7, 0.33]; out = f(x, reverse(x), x.^2)"),
    ("c3 vscale", "f = chebfun3(@(x,y,z) cos(x+z) + sin(x.*y.*z)); out = vscale(f);",
                  "f = chebfun3((x,y,z) -> cos(x+z) + sin(x*y*z)); out = vscale(f)"),
    ("c3 norm fro", "f = chebfun3(@(x,y,z) cos(x+z) + sin(x.*y.*z)); out = norm(f);",
                    "f = chebfun3((x,y,z) -> cos(x+z) + sin(x*y*z)); out = norm(f)"),
    ("c3 plus ranks", "f = chebfun3(@(x,y,z) cos(x+z) + sin(x.*y.*z)); g = chebfun3(@(x,y,z) x.*y+z); h = f+g; [r1,r2,r3] = rank(h); [m,n,p] = length(h); out = [r1 r2 r3 m n p];",
                      "f = chebfun3((x,y,z) -> cos(x+z) + sin(x*y*z)); g = chebfun3((x,y,z) -> x*y+z); h = f+g; out = [rank(h; nargout=3)..., length(h; nargout=3)...]"),
    ("c3 times ranks", "f = chebfun3(@(x,y,z) cos(x+z) + sin(x.*y.*z)); g = chebfun3(@(x,y,z) x.*y+z); h = f.*g; [r1,r2,r3] = rank(h); [m,n,p] = length(h); out = [r1 r2 r3 m n p];",
                       "f = chebfun3((x,y,z) -> cos(x+z) + sin(x*y*z)); g = chebfun3((x,y,z) -> x*y+z); h = f.*g; out = [rank(h; nargout=3)..., length(h; nargout=3)...]"),
    ("c3 exp ranks", "f = chebfun3(@(x,y,z) cos(x+z) + sin(x.*y.*z)); h = exp(f); [r1,r2,r3] = rank(h); [m,n,p] = length(h); out = [r1 r2 r3 m n p sum3(h)];",
                     "f = chebfun3((x,y,z) -> cos(x+z) + sin(x*y*z)); h = exp(f); out = [rank(h; nargout=3)..., length(h; nargout=3)..., sum3(h)]"),
    ("c3 diffy value", "f = chebfun3(@(x,y,z) cos(x+z) + sin(x.*y.*z)); d = diff(f,1,2); out = d(0.1, 0.2, 0.3);",
                       "f = chebfun3((x,y,z) -> cos(x+z) + sin(x*y*z)); d = diff(f,1,2); out = d(0.1, 0.2, 0.3)"),
    ("c3 cumsum3 value", "f = chebfun3(@(x,y,z) cos(x+z) + sin(x.*y.*z)); d = cumsum3(f); out = d(0.1, 0.2, 0.3);",
                         "f = chebfun3((x,y,z) -> cos(x+z) + sin(x*y*z)); d = cumsum3(f); out = d(0.1, 0.2, 0.3)"),
    ("c3 sum2 coeffs", "f = chebfun3(@(x,y,z) cos(x+z) + sin(x.*y.*z)); g = sum2(f); out = chebcoeffs(g);",
                       "f = chebfun3((x,y,z) -> cos(x+z) + sin(x*y*z)); g = sum2(f); out = chebcoeffs(g)"),
    ("c3 hosvd sv1", "f = chebfun3(@(x,y,z) cos(x+z) + sin(x.*y.*z)); sv = hosvd(f); out = sv{1};",
                     "f = chebfun3((x,y,z) -> cos(x+z) + sin(x*y*z)); sv = hosvd(f); out = sv[1]"),
    ("c3 minandmax3 vals", "f = chebfun3(@(x,y,z) cos(x+z) + sin(x.*y.*z)); out = minandmax3(f);",
                           "f = chebfun3((x,y,z) -> cos(x+z) + sin(x*y*z)); out = minandmax3(f)"),
    ("c3 double 4x5x6", "A = reshape(cos((1:120)/7), 4, 5, 6); f = chebfun3(A); [r1,r2,r3] = rank(f); [m,n,p] = length(f); out = [r1 r2 r3 m n p sum3(f)];",
                        "A = reshape(cos.((1:120)/7), 4, 5, 6); f = chebfun3(A); out = [rank(f; nargout=3)..., length(f; nargout=3)..., sum3(f)]"),
    ("c3 trig ranks", "f = chebfun3(@(x,y,z) cos(pi*cos(pi*x) + pi*sin(pi*y) + pi*cos(pi*z)), 'trig'); [r1,r2,r3] = rank(f); [m,n,p] = length(f); out = [r1 r2 r3 m n p];",
                      "f = chebfun3((x,y,z) -> cos(pi*cos(pi*x) + pi*sin(pi*y) + pi*cos(pi*z)), \"trig\"); out = [rank(f; nargout=3)..., length(f; nargout=3)...]"),
    ("c3 chebtech1 lengths", "pref = chebfunpref; pref.tech = @chebtech1; f = chebfun3(@(x,y,z) cos(x.*y.*z), [-1 1 -1 1 -1 1], pref); [r1,r2,r3] = rank(f); [m,n,p] = length(f); out = [r1 r2 r3 m n p];",
                             "pref = chebfunpref(); pref.tech = ChebTech1; f = chebfun3((x,y,z) -> cos(x*y*z), [-1,1,-1,1,-1,1], pref); out = [rank(f; nargout=3)..., length(f; nargout=3)...]"),
    ("c3t size+sum3", "f = chebfun3t(@(x,y,z) cos(x+z) + sin(x.*y.*z)); out = [size(f.coeffs) sum3(f)];",
                      "f = chebfun3t((x,y,z) -> cos(x+z) + sin(x*y*z)); out = [size(f.coeffs)..., sum3(f)]"),
    ("c3t exp size", "f = chebfun3t(@(x,y,z) exp(x.*y.*z)); out = [size(f.coeffs) sum3(f)];",
                     "f = chebfun3t((x,y,z) -> exp(x*y*z)); out = [size(f.coeffs)..., sum3(f)]"),
    ("c3v div value", "F = chebfun3v(@(x,y,z) x.*y, @(x,y,z) cos(y.*z), @(x,y,z) z.^3); d = div(F); out = d(0.2, -0.3, 0.5);",
                      "F = chebfun3v((x,y,z) -> x*y, (x,y,z) -> cos(y*z), (x,y,z) -> z^3); d = divergence(F); out = d(0.2, -0.3, 0.5)"),
])
