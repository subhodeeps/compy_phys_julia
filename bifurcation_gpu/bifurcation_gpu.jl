# Bifurcation diagram of the logistic map on any GPU, with KernelAbstractions.jl.
#
# The kernel `orbit!` is written once. It runs with Metal.jl on a Mac and with CUDA.jl on an NVIDIA card.
# ../bifurcation_metal has the same calculation written for Metal.jl alone. The counterparts are:
#
#   Metal.jl                                  KernelAbstractions.jl
#   function orbit!(...)                      @kernel function orbit!(...)
#   thread_position_in_grid()                 @index(Global, NTuple)
#   Metal.@atomic                             @atomic
#   Metal.zeros(T, n, m)                      KernelAbstractions.zeros(backend, T, n, m)
#   @metal threads=(32, 1) groups=...         orbit!(backend, (32, 1))(...; ndrange = ...)
#   Metal.@sync                               KernelAbstractions.synchronize(backend)
#
# `ndrange` counts all threads, whereas `groups` counts the groups of 32.
#
# Usage: julia -t auto --project=. bifurcation_gpu.jl        writes bifurcation_gpu.csv
#        julia -t auto --project=. bifurcation_gpu.jl 30     then loads CPU and GPU for 30 s

using KernelAbstractions
using KernelAbstractions: @atomic

@static if Sys.isapple()
    using Metal
else
    using CUDA
end

# The backend is the only object that depends on the computer.
const backend = Sys.isapple() ? MetalBackend() : CUDABackend()
const gpu_name = Sys.isapple() ? Metal.device().name : CUDA.name(CUDA.device())

# --- The map, for two kinds of numbers ---

logistic(a, x) = a * x * (1 - x)

# Apple GPUs have no Float64. There a number is the unevaluated sum hi + lo of two Float32, which
# carries about 48 bits. The error terms are those of Dekker (1971) and Knuth; fma gives the error
# of a product exactly.
const Pair32 = NTuple{2,Float32}
pair32(a) = (Float32(a), Float32(a - Float32(a)))

quick(s, e) = (t = s + e; (t, e - (t - s)))

function times((ah, al)::Pair32, (bh, bl)::Pair32)
    p = ah * bh
    return quick(p, fma(ah, bh, -p) + (ah * bl + al * bh))
end

function one_minus((xh, xl)::Pair32)
    s = 1f0 - xh
    v = s - 1f0
    e = (1f0 - (s - v)) - (xh + v)       # the rounding error of 1 - xh
    return quick(s, e - xl)
end

logistic(a::Pair32, x::Pair32) = times(a, times(x, one_minus(x)))

# --- GPU: one thread per orbit ---

# The types of `xs` and `as` select the method of `logistic`, so this kernel serves Float64 and Pair32.
@kernel function orbit!(counts, @Const(xs), @Const(as), ithide, itmax)
    k, j = @index(Global, NTuple)        # orbit k at the j-th value of a
    nbins = size(counts, 1) % Int32
    a, x = as[j], xs[k]
    for _ in Int32(1):ithide
        x = logistic(a, x)
    end
    for _ in Int32(1):itmax
        x = logistic(a, x)
        bin = clamp(unsafe_trunc(Int32, ceil(nbins * first(x))), Int32(1), nbins)  # first(x) is hi, or x itself
        @atomic counts[bin, j] += Int32(1)
    end
end

to_gpu(v) = copyto!(KernelAbstractions.allocate(backend, eltype(v), size(v)), v)

function gpu_counts(as, ithide, itmax, nbins; orbits = 256, number = pair32)
    counts = KernelAbstractions.zeros(backend, Int32, nbins, length(as))
    xs = to_gpu([number((k - 0.5) / orbits) for k in 1:orbits])     # spread evenly over (0, 1)
    kernel! = orbit!(backend, (32, 1))                              # 32 orbits of one a form a group
    kernel!(counts, xs, to_gpu(number.(as)), Int32(ithide), Int32(itmax); ndrange = (orbits, length(as)))
    KernelAbstractions.synchronize(backend)                         # the launch does not wait for the GPU
    return Array(counts)
end

# --- CPU: one long orbit per value of a, in Float64, with the columns shared among the threads ---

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

# --- Run ---

const as, nbins = range(2.8, 4.0, 1600), 1000
const hidden = 20_000
cpu() = cpu_counts(as, hidden, 100_000, nbins)              # 1 orbit per value of a
gpu(number = pair32) = gpu_counts(as, hidden, 1_000, nbins; orbits = 1024, number)
const cpu_steps = length(as) * (hidden + 100_000)           # iterations of the map per call
const gpu_steps = length(as) * (hidden + 1_000) * 1024

# One row per value of a, per 1000 of its busiest bin.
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

# Half the summed difference of the two normalized histograms, for the worst value of a.
difference(p, q) = maximum(sum(abs, u / sum(u) - v / sum(v)) / 2 for (u, v) in zip(eachcol(p), eachcol(q)))

function main(seconds)
    cpu_counts(as[1:2], 1, 1, nbins)                         # compile first
    c = @timed cpu()
    @info "CPU, $(Threads.nthreads()) threads: $cpu_steps iterations in $(round(c.time, digits = 3)) s"
    kinds = KernelAbstractions.supports_float64(backend) ? [pair32, Float64] : [pair32]
    for number in kinds
        gpu_counts(as[1:2], 1, 1, nbins; number)
        g = @timed gpu(number)
        @info "$gpu_name, $number: $gpu_steps iterations in $(round(g.time, digits = 3)) s, " *
              "histograms within $(round(100difference(c.value, g.value), digits = 1))% of the CPU"
        number == pair32 && save(joinpath(@__DIR__, "bifurcation_gpu.csv"), g.value)
    end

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
