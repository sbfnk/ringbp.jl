function _incub_to_gt(sot, et, alpha, lp)
  n = length(sot)
  gt = Vector{Float64}(undef, n)
  for i in 1:n
    d = EpiBranch._TruncatedSkewNormal(sot[i] - et[i], 2.0, alpha)
    for _ in 1:1000
      x = rand(d)
      if x >= lp
        gt[i] = x
        @goto next
      end
    end
    gt[i] = lp
    @label next
  end
  gt
end
