# Julia bridge functions for ringbp.jl R package
# These convert R-style parameters to EpiBranch.jl types and run simulations

using EpiBranch
using Distributions
using Random
using DataFrames

"""
Convert R distribution spec to Julia Distribution.
dist_type: "nbinom", "pois", "weibull", "lnorm", "gamma", "exp"
"""
function r_to_dist(dist_type::String, params::Dict)
    if dist_type == "nbinom"
        return NegBin(Float64(params["mu"]), Float64(params["size"]))
    elseif dist_type == "pois"
        return Poisson(Float64(params["lambda"]))
    elseif dist_type == "weibull"
        return Weibull(Float64(params["shape"]), Float64(params["scale"]))
    elseif dist_type == "lnorm"
        return LogNormal(Float64(params["meanlog"]), Float64(params["sdlog"]))
    elseif dist_type == "gamma"
        return Gamma(Float64(params["shape"]), Float64(params["scale"]))
    elseif dist_type == "exp"
        return Exponential(Float64(params["rate"]))
    else
        error("Unknown distribution type: $dist_type")
    end
end

"""
Run a single outbreak simulation with ringbp-style parameters.
Returns a Dict with results.
"""
function ringbp_outbreak(;
    initial_cases::Int,
    offspring_mu::Float64,
    offspring_k::Float64,
    incubation_dist_type::String,
    incubation_params::Dict,
    isolation_dist_type::String,
    isolation_params::Dict,
    presymptomatic_fraction::Float64,
    prob_asymptomatic::Float64,
    symptomatic_traced::Float64,
    quarantine_on_trace::Bool,
    test_sensitivity::Float64,
    cap_cases::Int,
    cap_max_days::Float64,
    latent_period::Float64,
    seed::Int
)
    rng = Random.Xoshiro(seed)

    # Build model
    offspring = NegBin(offspring_mu, offspring_k)
    gt = ringbp_generation_time(presymptomatic_fraction=presymptomatic_fraction)

    model = BranchingProcess(offspring, gt; latent_period=latent_period)

    # Build interventions
    iso_dist = r_to_dist(isolation_dist_type, isolation_params)
    iso = Isolation(delay=iso_dist, test_sensitivity=test_sensitivity)

    interventions = AbstractIntervention[iso]
    if symptomatic_traced > 0
        ct = ContactTracing(
            probability=symptomatic_traced,
            delay=Exponential(1.0),
            quarantine_on_trace=quarantine_on_trace,
        )
        push!(interventions, ct)
    end

    # Build clinical attributes
    inc_dist = r_to_dist(incubation_dist_type, incubation_params)
    clinical = Disease(incubation_period=inc_dist, prob_asymptomatic=prob_asymptomatic)

    # Simulate
    state = simulate(model;
        interventions=interventions,
        attributes=clinical,
        sim_opts=SimOpts(
            max_cases=cap_cases,
            max_time=cap_max_days,
            n_initial=initial_cases,
        ),
        rng=rng,
    )

    # Extract weekly incidence
    wi = weekly_incidence(state)

    return Dict(
        "cumulative_cases" => state.cumulative_cases,
        "extinct" => state.extinct,
        "n_generations" => state.current_generation,
        "weekly_cases" => wi.cases,
        "weeks" => collect(1:nrow(wi)),
    )
end

"""
Run n replicate outbreak simulations.
Returns a vector of result Dicts.
"""
function ringbp_scenario_sim(n::Int; kwargs...)
    base_seed = get(kwargs, :seed, 2020)
    results = Vector{Dict}(undef, n)
    for i in 1:n
        kw = Dict(kwargs)
        kw[:seed] = base_seed + i
        results[i] = ringbp_outbreak(; kw...)
    end
    return results
end

"""
Compute containment probability from scenario results.
"""
function ringbp_extinct_prob(results::Vector{Dict})
    n_extinct = count(r -> r["extinct"], results)
    return n_extinct / length(results)
end
