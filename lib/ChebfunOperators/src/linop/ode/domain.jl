# ODE solvers via a DOMAIN (deprecated syntax): forward to chebfun.odeXXX
# (ported by the ode group as `chebfun_ode113`, `chebfun_ode15s`,
# `chebfun_ode45`).

"""Port of DOMAIN/ODE113 (deprecated): use `chebfun_ode113`."""
function ode113(odefun, dom::Domain, y0, varargin...; kw...)
    cheb_warn("CHEBFUN:DOMAIN:ode113:deprecated",
              "Usage of ODE113 via the @DOMAIN class is deprecated and may be " *
              "removed from future releases. Please use chebfun.ode113(...) instead.")
    return chebfun_ode113(domain_toDouble(odefun, dom, y0, varargin...)...; kw...)
end

"""Port of DOMAIN/ODE15S (deprecated): use `chebfun_ode15s`."""
function ode15s(odefun, dom::Domain, y0, varargin...; kw...)
    cheb_warn("CHEBFUN:DOMAIN:ode15s:deprecated",
              "Usage of ODE15S via the @DOMAIN class is deprecated and may be " *
              "removed from future releases. Please use chebfun.ode15s(...) instead.")
    return chebfun_ode15s(domain_toDouble(odefun, dom, y0, varargin...)...; kw...)
end

"""Port of DOMAIN/ODE45 (deprecated): use `chebfun_ode45`."""
function ode45(odefun, dom::Domain, y0, varargin...; kw...)
    cheb_warn("CHEBFUN:DOMAIN:ode45:deprecated",
              "Usage of ODE45 via the @DOMAIN class is deprecated and may be " *
              "removed from future releases. Please use chebfun.ode45(...) instead.")
    return chebfun_ode45(domain_toDouble(odefun, dom, y0, varargin...)...; kw...)
end
