function _incub_to_gt(sot, et, alpha, lp, seed::Int)
  n = length(sot)
  gt = Vector{Float64}(undef, n)
  rng = Random.Xoshiro(seed)
  n_fallbacks = 0
  for i in 1:n
    d = EpiBranch._TruncatedSkewNormal(sot[i] - et[i], 2.0, alpha)
    for _ in 1:1000
      x = rand(rng, d)
      if x >= lp
        gt[i] = x
        @goto next
      end
    end
    gt[i] = lp
    n_fallbacks += 1
    @label next
  end
  if n_fallbacks > 0
    @warn "Rejection sampling exhausted for $n_fallbacks / $n cases; fell back to latent_period ($lp)"
  end
  gt
end
