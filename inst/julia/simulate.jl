function _ringbp_sim(n, ic, off_type, off_params, asymp_type, asymp_params, resid_trans,
    inc_type, inc_params, iso_type, iso_params,
    alpha, prob_asymp, traced, quarantine, test_sens,
    cap_cases, cap_days, latent, seed)

  comm_dist = _make_dist(off_type, off_params)
  asymp_dist = _make_dist(asymp_type, asymp_params)

  # Use function-based offspring if asymptomatic distribution differs
  offspring = if comm_dist == asymp_dist
    comm_dist
  else
    (rng, ind) -> is_asymptomatic(ind) ? rand(rng, asymp_dist) : rand(rng, comm_dist)
  end

  off_mean = Distributions.mean(comm_dist)

  # Generation time: skew-normal centred on incubation period (omega=2, matching ringbp)
  gt = if off_mean > 0 && isfinite(alpha)
    (ip::Float64) -> EpiBranch._TruncatedSkewNormal(ip, 2.0, alpha)
  else
    nothing
  end

  model = if offspring isa Distribution && gt === nothing
    BranchingProcess(offspring)
  elseif offspring isa Distribution
    BranchingProcess(offspring, gt; latent_period=latent)
  else
    # Function-based offspring requires gt and n_types
    gt_fn = gt === nothing ? (ip::Float64) -> ip : gt
    BranchingProcess(offspring, gt_fn; n_types=1, latent_period=latent)
  end

  iso_delay = _make_dist(iso_type, iso_params)
  iso = Isolation(delay=iso_delay, test_sensitivity=test_sens,
                  post_isolation_transmission=resid_trans)
  intv = AbstractIntervention[iso]
  if traced > 0
    push!(intv, ContactTracing(
      probability=traced, delay=Exponential(1.0),
      quarantine_on_trace=quarantine))
  end

  inc_dist = _make_dist(inc_type, inc_params)
  cbase = Disease(incubation_period=inc_dist, prob_asymptomatic=prob_asymp)

  ext = Bool[]
  tot = Int[]
  itimes = Vector{Float64}[]
  gens = Vector{Int}[]

  for i in 1:n
    st = simulate(model;
      interventions=intv, attributes=cbase,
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
