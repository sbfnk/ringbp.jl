function _ringbp_sim(
    n, ic, mu, k, asymp_mu, resid_trans,
    inc_t, inc_ml, inc_sl, inc_sh, inc_sc,
    iso_t, iso_ml, iso_sl, iso_sh, iso_sc,
    alpha, prob_asymp, traced, quarantine, test_sens,
    cap_cases, cap_days, latent, seed)

  offspring = mu > 0 ? NegBin(mu, k) : Poisson(0.0)

  # Generation time: skew-normal centred on incubation period (omega=2, matching ringbp)
  gt = if mu > 0 && isfinite(alpha)
    (ip::Float64) -> EpiBranch._TruncatedSkewNormal(ip, 2.0, alpha)
  else
    nothing
  end

  model = gt === nothing ?
    BranchingProcess(offspring) :
    BranchingProcess(offspring, gt; latent_period=latent)

  iso_delay = _DIST[iso_t](iso_ml, iso_sl, iso_sh, iso_sc)
  iso = Isolation(delay=iso_delay, test_sensitivity=test_sens,
                  post_isolation_transmission=resid_trans)
  intv = AbstractIntervention[iso]
  if traced > 0
    push!(intv, ContactTracing(
      probability=traced, delay=Exponential(1.0),
      quarantine_on_trace=quarantine))
  end

  inc_dist = _DIST[inc_t](inc_ml, inc_sl, inc_sh, inc_sc)
  ascale = mu > 0 ? asymp_mu / mu : 1.0
  cbase = Disease(incubation_period=inc_dist, prob_asymptomatic=prob_asymp)
  # Asymptomatic cases transmit at reduced rate via infectiousness scaling
  case_attributes = if ascale == 1.0
    cbase
  else
    (rng, ind) -> begin
      cbase(rng, ind)
      is_asymptomatic(ind) && (ind.infectiousness *= ascale)
    end
  end

  ext = Bool[]
  tot = Int[]
  itimes = Vector{Float64}[]
  gens = Vector{Int}[]

  for i in 1:n
    st = simulate(model;
      interventions=intv, attributes=case_attributes,
      sim_opts=SimOpts(max_cases=cap_cases, max_time=cap_days, n_initial=ic),
      rng=Random.Xoshiro(seed + i))
    push!(ext, st.extinct)
    push!(tot, st.cumulative_cases)
    t = Float64[]
    g = Int[]
    for ind in st.individuals
      if is_infected(ind)
        push!(t, ind.infection_time)
        push!(g, ind.generation)
      end
    end
    push!(itimes, t)
    push!(gens, g)
  end

  (extinct=ext, total_cases=tot, infection_times=itimes, generations=gens)
end
