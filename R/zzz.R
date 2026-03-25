.ringbp_env <- new.env(parent = emptyenv())
.ringbp_env$julia_initialised <- FALSE

#' Set up Julia and load EpiBranch.jl
#' @param install If TRUE, install EpiBranch.jl if not found
#' @export
setup_ringbp <- function(install = TRUE) {
  if (.ringbp_env$julia_initialised) return(invisible(NULL))
  suppressWarnings(JuliaCall::julia_setup())

  if (install) {
    tryCatch(JuliaCall::julia_eval("using EpiBranch"), error = function(e) {
      message("Installing EpiBranch.jl...")
      JuliaCall::julia_eval('import Pkg; Pkg.add(url="https://github.com/epiforecasts/EpiBranch.jl")')
      JuliaCall::julia_eval("using EpiBranch")
    })
  } else {
    JuliaCall::julia_eval("using EpiBranch")
  }
  JuliaCall::julia_eval("using Distributions, Random, DataFrames")

  # Distribution constructor lookup
  JuliaCall::julia_eval('const _DIST = Dict("nbinom"=>(ml,sl,sh,sc) -> ml>0 ? NegBin(ml,sl) : Poisson(0.0), "pois"=>(ml,sl,sh,sc) -> Poisson(ml), "weibull"=>(ml,sl,sh,sc) -> Weibull(sh,sc), "lnorm"=>(ml,sl,sh,sc) -> LogNormal(ml,sl), "gamma"=>(ml,sl,sh,sc) -> Gamma(sh,sc))')

  # Core sim function: returns per-simulation results as NamedTuple vectors
  JuliaCall::julia_eval('
function _ringbp_sim(n, ic, mu, k, asymp_mu, inc_t, inc_ml, inc_sl, inc_sh, inc_sc, iso_t, iso_ml, iso_sl, iso_sh, iso_sc, alpha, prob_asymp, traced, quarantine, test_sens, cap_cases, cap_days, latent, seed)
  offspring = mu > 0 ? NegBin(mu, k) : Poisson(0.0)
  gt = mu > 0 && isfinite(alpha) ? (ip::Float64 -> EpiBranch._TruncatedSkewNormal(ip, 2.0, alpha)) : nothing
  model = gt === nothing ? BranchingProcess(offspring) : BranchingProcess(offspring, gt; latent_period=latent)
  iso = Isolation(delay=_DIST[iso_t](iso_ml,iso_sl,iso_sh,iso_sc), test_sensitivity=test_sens)
  intv = AbstractIntervention[iso]
  traced > 0 && push!(intv, ContactTracing(probability=traced, delay=Exponential(1.0), quarantine_on_trace=quarantine))
  inc_dist = _DIST[inc_t](inc_ml, inc_sl, inc_sh, inc_sc)
  ascale = mu > 0 ? asymp_mu / mu : 1.0
  cbase = Disease(incubation_period=inc_dist, prob_asymptomatic=prob_asymp)
  attr = ascale == 1.0 ? cbase : (rng,ind) -> begin; cbase(rng,ind); is_asymptomatic(ind) && (ind.infectiousness *= ascale); end
  ext = Bool[]; tot = Int[]; times = Vector{Float64}[]
  for i in 1:n
    st = simulate(model; interventions=intv, attributes=attr, sim_opts=SimOpts(max_cases=cap_cases, max_time=cap_days, n_initial=ic), rng=Random.Xoshiro(seed+i))
    push!(ext, st.extinct); push!(tot, st.cumulative_cases)
    push!(times, [ind.infection_time for ind in st.individuals if is_infected(ind)])
  end
  (extinct=ext, total_cases=tot, infection_times=times)
end')

  # Generation time helper
  JuliaCall::julia_eval('
function _incub_to_gt(sot, et, alpha, lp)
  n = length(sot); gt = Vector{Float64}(undef, n)
  for i in 1:n
    d = EpiBranch._TruncatedSkewNormal(sot[i]-et[i], 2.0, alpha)
    for _ in 1:1000; x=rand(d); x>=lp && (gt[i]=x; @goto next); end
    gt[i] = lp; @label next
  end; gt
end')

  .ringbp_env$julia_initialised <- TRUE
  message("ringbp.jl ready")
  invisible(NULL)
}

.ensure_julia <- function() {
  if (!.ringbp_env$julia_initialised) setup_ringbp()
}
