# Julia bridge functions for ringbp.jl R package

using EpiBranch
using Distributions
using Random
using DataFrames

"""Convert R distribution spec to Julia Distribution."""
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

"""Run a single outbreak and return rich output matching ringbp format."""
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

    offspring = offspring_mu > 0.0 ? NegBin(offspring_mu, offspring_k) : Poisson(0.0)
    gt = offspring_mu == 0.0 ? nothing :
        ringbp_generation_time(presymptomatic_fraction=presymptomatic_fraction)

    model = if gt === nothing
        BranchingProcess(offspring)
    else
        BranchingProcess(offspring, gt; latent_period=latent_period)
    end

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

    inc_dist = r_to_dist(incubation_dist_type, incubation_params)
    clinical = Disease(incubation_period=inc_dist, prob_asymptomatic=prob_asymptomatic)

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

    # Compute weekly cases
    max_day = cap_max_days
    n_weeks = Int(ceil(max_day / 7))
    weekly_cases = zeros(Int, n_weeks + 1)
    for ind in state.individuals
        is_infected(ind) || continue
        week = Int(floor(ind.infection_time / 7))
        if 0 <= week <= n_weeks
            weekly_cases[week + 1] += 1
        end
    end

    # Compute effective R0 per generation
    gen_R = generation_R(state)
    eff_r0 = nrow(gen_R) > 0 ? mean(gen_R.R_eff) : 0.0

    # Cases per generation
    gen_counts = Dict{Int, Int}()
    for ind in state.individuals
        is_infected(ind) || continue
        g = ind.generation
        gen_counts[g] = get(gen_counts, g, 0) + 1
    end
    max_gen = isempty(gen_counts) ? 0 : maximum(keys(gen_counts))
    cases_per_gen = [get(gen_counts, g, 0) for g in 0:max_gen]

    cumulative = cumsum(weekly_cases)

    return Dict(
        "weekly_cases" => weekly_cases,
        "cumulative" => cumulative,
        "weeks" => collect(0:n_weeks),
        "effective_r0" => eff_r0,
        "cases_per_gen" => cases_per_gen,
        "extinct" => state.extinct,
        "total_cases" => state.cumulative_cases,
    )
end

"""Run n replicate simulations."""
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

"""Run batch and return a flat Dict for efficient R transfer."""
function ringbp_batch_flat(n::Int; kwargs...)
    results = ringbp_scenario_sim(n; kwargs...)

    # Flatten: one row per (sim, week)
    sim_ids = Int[]
    weeks = Int[]
    weekly_cases = Int[]
    cumulative = Int[]
    eff_r0 = Float64[]

    extinct = [r["extinct"] for r in results]
    total_cases = [r["total_cases"] for r in results]
    r0_per_sim = [r["effective_r0"] for r in results]
    cpg_per_sim = [r["cases_per_gen"] for r in results]

    for (i, r) in enumerate(results)
        n_weeks = length(r["weeks"])
        append!(sim_ids, fill(i, n_weeks))
        append!(weeks, r["weeks"])
        append!(weekly_cases, r["weekly_cases"])
        append!(cumulative, r["cumulative"])
        append!(eff_r0, fill(r["effective_r0"], n_weeks))
    end

    return Dict(
        "sim" => sim_ids,
        "week" => weeks,
        "weekly_cases" => weekly_cases,
        "cumulative" => cumulative,
        "effective_r0" => eff_r0,
        "extinct" => extinct,
        "total_cases" => total_cases,
        "r0_per_sim" => r0_per_sim,
        "cpg_per_sim" => cpg_per_sim,
    )
end

"""Extract extinction probability."""
function ringbp_extinct_prob(results::Vector{Dict}; cap_cases::Int=5000)
    n_extinct = count(results) do r
        r["extinct"] && r["total_cases"] < cap_cases
    end
    return n_extinct / length(results)
end

"""Extract weekly extinction detection."""
function ringbp_detect_extinct(results::Vector{Dict};
                                cap_cases::Int=5000,
                                extinction_week::Union{Nothing, Int, UnitRange{Int}}=nothing)
    n = length(results)
    extinct = Vector{Bool}(undef, n)
    for (i, r) in enumerate(results)
        if r["total_cases"] >= cap_cases
            extinct[i] = false
        elseif extinction_week === nothing
            extinct[i] = r["extinct"]
        else
            weeks = extinction_week isa Int ? (extinction_week:extinction_week) : extinction_week
            wc = r["weekly_cases"]
            has_cases_in_window = any(w -> 0 <= w <= length(wc) - 1 && wc[w + 1] > 0,
                                      weeks)
            extinct[i] = !has_cases_in_window
        end
    end
    return extinct
end

"""Compute generation time from incubation period (exported for R access)."""
function ringbp_incubation_to_gt(symptom_onset_times, exposure_times, alpha, latent_period)
    n = length(symptom_onset_times)
    gt = Vector{Float64}(undef, n)
    for i in 1:n
        inc = symptom_onset_times[i] - exposure_times[i]
        d = EpiBranch._TruncatedSkewNormal(inc, 2.0, alpha)
        for _ in 1:1000
            x = rand(d)
            if x >= latent_period
                gt[i] = x
                @goto next
            end
        end
        gt[i] = latent_period
        @label next
    end
    return gt
end
