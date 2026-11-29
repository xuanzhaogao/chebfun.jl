# Basic 1D chebfun cases (MATLAB code, Julia code).
CASES = [
    ("len exp*sin5x", "f = chebfun(@(x) exp(x).*sin(5*x)); out = length(f);",
                      "f = chebfun(x -> exp(x)*sin(5x)); out = length(f)"),
    ("sum exp*sin5x", "f = chebfun(@(x) exp(x).*sin(5*x)); out = sum(f);",
                      "f = chebfun(x -> exp(x)*sin(5x)); out = sum(f)"),
    ("coeffs runge",  "f = chebfun(@(x) 1./(1+25*x.^2)); out = chebcoeffs(f);",
                      "f = chebfun(x -> 1/(1+25x^2)); out = f.funs[1].onefun.coeffs"),
    ("len sin [0,10]", "f = chebfun(@sin, [0 10]); out = length(f);",
                       "f = chebfun(sin, [0, 10]); out = length(f)"),
    ("feval sin [0,10]", "f = chebfun(@sin, [0 10]); out = f(linspace(0,10,7)');",
                         "f = chebfun(sin, [0, 10]); out = f(collect(range(0, 10, length=7)))"),
    ("cumsum cos", "f = cumsum(chebfun(@cos, [-2 3])); out = f([-1; 0; 2.5]);",
                   "f = cumsum(chebfun(cos, [-2, 3])); out = f([-1.0, 0.0, 2.5])"),
    ("diff tanh", "f = diff(chebfun(@(x) tanh(3*x))); out = f([-0.5; 0.1; 0.9]);",
                  "f = diff(chebfun(x -> tanh(3x))); out = f([-0.5, 0.1, 0.9])"),
]
