# Bifurcation diagram of the logistic map on the GPU, with Metal.jl.
#
# The same histogram as bifurcation.jl. Apple GPUs have no Float64, and in Float32 a single
# orbit soon repeats itself. So each value of a gets many short orbits instead of a long one.
#
# Usage: julia -t auto --project=. bifurcation_metal.jl        writes bifurcation_metal.csv
#        julia -t auto --project=. bifurcation_metal.jl 30     then loads CPU and GPU for 30 s

using Metal

logistic(a, x) = a * x * (1 - x)

# --- CPU: bifurcation.jl with the columns shared among the threads, in Float64 ---

function cpu_counts(as, ithide, itmax, nbins)
    counts = zeros(Int32, nbins, length(as))
    Threads.@threads :greedy for j in eachindex(as)  # the next free thread takes the next column
        x = 1e-10
        for _ in 1:ithide
            x = logistic(as[j], x)
        end
        for _ in 1:itmax
            x = logistic(as[j], x)
            counts[clamp(ceil(Int, nbins * x), 1, nbins), j] += Int32(1)
        end
    end
    return counts
end

# --- GPU: one thread per orbit ---

# A number is the unevaluated sum hi + lo of two Float32, which carries about 48 bits.
# The error terms are those of Dekker (1971) and Knuth; fma gives the error of a product exactly.
quick(s, e) = (t = s + e; (t, e - (t - s)))

function times((ah, al), (bh, bl))
    p = ah * bh
    return quick(p, fma(ah, bh, -p) + (ah * bl + al * bh))
end

function one_minus((xh, xl))
    s = 1f0 - xh
    v = s - 1f0
    e = (1f0 - (s - v)) - (xh + v)       # the rounding error of 1 - xh
    return quick(s, e - xl)
end

logistic2(a, x) = times(a, times(x, one_minus(x)))

function orbit!(counts, xs, as, ithide, itmax)
    p = thread_position_in_grid()
    k, j = p.x, p.y                      # orbit k at the j-th value of a
    nbins = size(counts, 1) % Int32
    a, x = as[j], (xs[k], 0f0)
    for _ in Int32(1):ithide
        x = logistic2(a, x)
    end
    for _ in Int32(1):itmax
        x = logistic2(a, x)
        bin = clamp(unsafe_trunc(Int32, ceil(nbins * x[1])), Int32(1), nbins)
        Metal.@atomic counts[bin, j] += Int32(1)
    end
    return
end

function gpu_counts(as, ithide, itmax, nbins; orbits = 256)
    counts = Metal.zeros(Int32, nbins, length(as))
    xs = MtlArray([Float32((k - 0.5) / orbits) for k in 1:orbits])  # spread evenly over (0, 1)
    pairs = MtlArray([(Float32(a), Float32(a - Float32(a))) for a in as])
    Metal.@sync @metal threads=(32, 1) groups=(orbits ÷ 32, length(as)) orbit!(
        counts, xs, pairs, Int32(ithide), Int32(itmax))
    return Array(counts)
end

# --- Run ---

const as, nbins = range(2.8, 4.0, 1600), 1000
const hidden = 20_000
cpu() = cpu_counts(as, hidden, 100_000, nbins)              # 1 orbit per value of a
gpu() = gpu_counts(as, hidden, 1_000, nbins; orbits = 1024)
const cpu_steps = length(as) * (hidden + 100_000)           # iterations of the map per call
const gpu_steps = length(as) * (hidden + 1_000) * 1024

# Same format as bifurcation.csv: one row per value of a, per 1000 of its busiest bin.
function save(file, counts)
    open(file, "w") do io
        for column in eachcol(counts)
            m = maximum(column)
            println(io, join((c == 0 ? "" : string(max(1, round(Int, 1000c / m))) for c in column), ","))
        end
    end
end

# Repeat f until the time is up, and return the iterations per second.
function rate(f, steps, stop)
    n, start = 0, time()
    while time() < stop
        f()
        n += 1
    end
    return n * steps / (time() - start)
end

giga(r) = lpad(round(r / 1e9, digits = 1), 6)

function main(seconds)
    cpu_counts(as[1:2], 1, 1, nbins); gpu_counts(as[1:2], 1, 1, nbins)   # compile first
    a, b = @timed(cpu()), @timed(gpu())
    @info "CPU, $(Threads.nthreads()) threads: $cpu_steps iterations in $(round(a.time, digits = 3)) s"
    @info "GPU, $(Metal.device().name): $gpu_steps iterations in $(round(b.time, digits = 3)) s"
    # half the summed difference of the two normalized histograms, for the worst value of a
    worst = maximum(sum(abs, u / sum(u) - v / sum(v)) / 2 for (u, v) in zip(eachcol(a.value), eachcol(b.value)))
    @info "Largest difference between the histograms: $(round(100worst, digits = 1))%"
    save(joinpath(@__DIR__, "bifurcation_metal.csv"), b.value)

    seconds > 0 && @info "Both at once, in 10^9 iterations per second"
    start = time()
    while time() < start + seconds
        stop = min(time() + 2, start + seconds)
        c = Threads.@spawn rate(cpu, cpu_steps, stop)
        g = rate(gpu, gpu_steps, stop)
        @info "$(lpad(round(Int, time() - start), 3)) s: CPU $(giga(fetch(c))), GPU $(giga(g))"
    end
end

main(isempty(ARGS) ? 0.0 : parse(Float64, ARGS[1]))
