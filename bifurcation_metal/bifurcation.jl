# Bifurcation diagram of the logistic map: computes the binned data.
#
# logistic() and compute_data() are from ../bifurcation_binned.jl.
#
# Usage: julia bifurcation.jl    (writes bifurcation.csv next to this file)

function logistic(a_val, x_val)
    return a_val * x_val * (1 - x_val)
end

function compute_data(data, as, x0, ithide, itmax, nbins)
    for a_idx in eachindex(as)
        x = x0
        for i = 1:ithide
            x = logistic(as[a_idx], x)
        end
        for i = 1:itmax
            x = logistic(as[a_idx], x)
            index = ceil(Int, nbins * x)
            data[index, a_idx] += 1
        end
    end
    return data
end

amin, amax, a_N = 2.8, 4.0, 1600
nbins = 1000
counts = zeros(Int, nbins, a_N)
compute_data(counts, range(amin, amax, a_N), 1e-10, 20_000, 100_000, nbins)

# One row per value of a: the visits to each x bin, from x = 0 to x = 1.
# Counts are per 1000 of the busiest bin in that row.
open(joinpath(@__DIR__, "bifurcation.csv"), "w") do io
    for j in 1:a_N
        m = maximum(view(counts, :, j))
        println(io, join((c == 0 ? "" : string(max(1, round(Int, 1000c / m))) for c in view(counts, :, j)), ","))
    end
end
@info "wrote bifurcation.csv"
