function _jl_dist(type::String, args)
  mod = isdefined(EpiBranch, Symbol(type)) ? EpiBranch : Distributions
  T = getfield(mod, Symbol(type))
  T(args...)
end
