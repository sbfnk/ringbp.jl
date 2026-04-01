function _jl_dist(type::String, args)
  mod = isdefined(EpiBranch, Symbol(type)) ? EpiBranch : Distributions
  T = getfield(mod, Symbol(type))
  T(args...)
end

function _jl_dist_mean(type::String, args)
  Distributions.mean(_jl_dist(type, args))
end
