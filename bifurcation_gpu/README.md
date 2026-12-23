# One kernel for every GPU

This folder contains the calculation of [bifurcation_metal](../bifurcation_metal/README.md), written with [KernelAbstractions.jl](https://juliagpu.github.io/KernelAbstractions.jl/stable/). The same kernel runs with Metal.jl on a Mac and with CUDA.jl on an NVIDIA card.

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'   # once
julia -t auto --project=. bifurcation_gpu.jl          # times the CPU and the GPU, writes bifurcation_gpu.csv
julia -t auto --project=. bifurcation_gpu.jl 30       # then loads both for 30 s
python plot.py bifurcation_gpu.csv                    # draws bifurcation_gpu.png
```

The header of `bifurcation_gpu.jl` lists each Metal.jl call next to its counterpart in KernelAbstractions.jl.

| GPU | Number | Time for $3.4 \times 10^{10}$ iterations | Largest difference from the CPU histogram |
|---|---|---|---|
| Apple M5 | two Float32 | 0.63 s | 4.5% |
| Quadro RTX 3000 | two Float32 | 1.02 s | 4.5% |
| Quadro RTX 3000 | Float64 | 1.13 s | 4.4% |

Since Apple GPUs have no Float64, the program asks the backend with `supports_float64` and runs the Float64 case only where it exists. The type of the arrays selects the method of `logistic`, so both cases use the same kernel.
