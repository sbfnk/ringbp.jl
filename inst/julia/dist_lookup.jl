const _DIST_BUILDERS = Dict(
  "nbinom"  => (params) -> params[:mu] > 0 ? NegBin(params[:mu], params[:size]) : Poisson(0.0),
  "pois"    => (params) -> Poisson(params[:lambda]),
  "weibull" => (params) -> Weibull(params[:shape], params[:scale]),
  "lnorm"   => (params) -> LogNormal(params[:meanlog], params[:sdlog]),
  "gamma"   => (params) -> Gamma(params[:shape], params[:scale]),
  "exp"     => (params) -> Exponential(1.0 / params[:rate]),
)

function _make_dist(type::String; meanlog=0.0, sdlog=0.0, shape=0.0, scale=0.0,
                    mu=0.0, size=0.0, lambda=0.0, rate=0.0)
  params = Dict(:meanlog=>meanlog, :sdlog=>sdlog, :shape=>shape, :scale=>scale,
                :mu=>mu, :size=>size, :lambda=>lambda, :rate=>rate)
  _DIST_BUILDERS[type](params)
end
