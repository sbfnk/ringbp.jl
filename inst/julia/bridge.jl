# Julia bridge for ringbp.jl — minimal glue between R opts and EpiBranch.jl

using EpiBranch
using Distributions
using Random
using DataFrames

# ── Distribution conversion ──────────────────────────────────────────

const DIST_MAP = Dict(
    "nbinom" => (p) -> p["mu"] > 0 ? NegBin(p["mu"], p["size"]) : Poisson(0.0),
    "pois"   => (p) -> Poisson(p["lambda"]),
    "weibull" => (p) -> Weibull(p["shape"], p["scale"]),
    "lnorm"  => (p) -> LogNormal(p["meanlog"], p["sdlog"]),
    "gamma"  => (p) -> Gamma(p["shape"], p["scale"]),
    "exp"    => (p) -> Exponential(p["rate"]),
)

to_dist(type::String, params::Dict) = DIST_MAP[type](params)

# ── Single entry point ───────────────────────────────────────────────

function run_scenarios(config::AbstractDict)
    n = config["n"]
    base_seed = get(config, "seed", 2020)

    # Offspring
    mu = Float64(config["offspring_mu"])
    k = Float64(config["offspring_k"])
    offspring = mu > 0 ? NegBin(mu, k) : Poisson(0.0)

    # Asymptomatic offspring scaling
    asymp_mu = Float64(get(config, "asymptomatic_mu", mu))

    # Generation time
    alpha = Float64(config["alpha"])
    latent = Float64(get(config, "latent_period", 0.0))

    gt = if mu > 0 && isfinite(alpha)
        function(inc_period::Float64)
            EpiBranch._TruncatedSkewNormal(inc_period, 2.0, alpha)
        end
    elseif mu > 0
        function(inc_period::Float64)
            Dirac(inc_period)
        end
    else
        nothing
    end
    model = gt === nothing ?
        BranchingProcess(offspring) :
        BranchingProcess(offspring, gt; latent_period=latent)

    # Interventions
    iso = Isolation(
        delay=to_dist(config["iso_type"], config["iso_params"]),
        test_sensitivity=Float64(config["test_sensitivity"]))

    interventions = AbstractIntervention[iso]
    traced = Float64(config["symptomatic_traced"])
    if traced > 0
        push!(interventions, ContactTracing(
            probability=traced, delay=Exponential(1.0),
            quarantine_on_trace=Bool(config["quarantine"])))
    end

    # Clinical attributes with asymptomatic R scaling
    inc_dist = to_dist(config["inc_type"], config["inc_params"])
    prob_asymp = Float64(config["prob_asymptomatic"])
    asymp_infectiousness = mu > 0 ? asymp_mu / mu : 1.0

    # Custom attributes function that sets infectiousness for asymptomatic
    clinical_base = Disease(incubation_period=inc_dist, prob_asymptomatic=prob_asymp)
    attributes = if asymp_infectiousness ≈ 1.0
        clinical_base
    else
        function(rng, ind)
            clinical_base(rng, ind)
            if is_asymptomatic(ind)
                ind.infectiousness *= asymp_infectiousness
            end
        end
    end

    cap_cases = Int(config["cap_cases"])
    cap_days = Float64(config["cap_max_days"])
    initial = Int(config["initial_cases"])

    # Run simulations
    sim_ids = Int[]; weeks = Int[]; weekly_cases = Int[]
    cumulative = Int[]; eff_r0 = Float64[]
    extinct = Bool[]; total_cases = Int[]
    cases_per_gen_all = Vector{Vector{Int}}()

    for i in 1:n
        rng = Random.Xoshiro(base_seed + i)
        state = simulate(model;
            interventions=interventions, attributes=attributes,
            sim_opts=SimOpts(max_cases=cap_cases, max_time=cap_days,
                             n_initial=initial),
            rng=rng)

        # Weekly aggregation
        n_weeks = Int(ceil(cap_days / 7))
        wc = zeros(Int, n_weeks + 1)
        for ind in state.individuals
            is_infected(ind) || continue
            w = Int(floor(ind.infection_time / 7))
            0 <= w <= n_weeks && (wc[w + 1] += 1)
        end
        cum = cumsum(wc)

        gen_R_df = generation_R(state)
        r0 = nrow(gen_R_df) > 0 ? mean(gen_R_df.R_eff) : 0.0

        # Cases per generation
        gen_counts = Dict{Int,Int}()
        for ind in state.individuals
            is_infected(ind) || continue
            g = ind.generation
            gen_counts[g] = get(gen_counts, g, 0) + 1
        end
        max_gen = isempty(gen_counts) ? 0 : maximum(keys(gen_counts))
        push!(cases_per_gen_all, [get(gen_counts, g, 0) for g in 0:max_gen])

        for w in 0:n_weeks
            push!(sim_ids, i)
            push!(weeks, w)
            push!(weekly_cases, wc[w + 1])
            push!(cumulative, cum[w + 1])
            push!(eff_r0, r0)
        end
        push!(extinct, state.extinct)
        push!(total_cases, state.cumulative_cases)
    end

    return Dict(
        "sim" => sim_ids, "week" => weeks,
        "weekly_cases" => weekly_cases, "cumulative" => cumulative,
        "effective_r0" => eff_r0, "extinct" => extinct,
        "total_cases" => total_cases, "cases_per_gen" => cases_per_gen_all,
    )
end

# ── Generation time helper ───────────────────────────────────────────

function incub_to_gt(onset_times, exposure_times, alpha, latent_period)
    n = length(onset_times)
    gt = Vector{Float64}(undef, n)
    for i in 1:n
        inc = onset_times[i] - exposure_times[i]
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
