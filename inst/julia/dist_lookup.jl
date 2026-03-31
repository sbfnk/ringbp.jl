function _make_dist(type::String, params::AbstractDict)
  s = Dict(Symbol(k) => v for (k, v) in params)
  if type == "nbinom"
    s[:mu] > 0 ? NegBin(s[:mu], s[:size]) : Poisson(0.0)
  elseif type == "pois"
    Poisson(s[:lambda])
  elseif type == "weibull"
    Weibull(s[:shape], s[:scale])
  elseif type == "lnorm"
    LogNormal(s[:meanlog], s[:sdlog])
  elseif type == "gamma"
    Gamma(s[:shape], s[:scale])
  elseif type == "exp"
    Exponential(1.0 / s[:rate])
  else
    error("Unknown distribution type: $type")
  end
end
