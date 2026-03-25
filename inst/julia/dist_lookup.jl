const _DIST = Dict(
  "nbinom" => (ml,sl,sh,sc) -> ml > 0 ? NegBin(ml, sl) : Poisson(0.0),
  "pois" => (ml,sl,sh,sc) -> Poisson(ml),
  "weibull" => (ml,sl,sh,sc) -> Weibull(sh, sc),
  "lnorm" => (ml,sl,sh,sc) -> LogNormal(ml, sl),
  "gamma" => (ml,sl,sh,sc) -> Gamma(sh, sc),
  "exp" => (ml,sl,sh,sc) -> Exponential(sh),
)
