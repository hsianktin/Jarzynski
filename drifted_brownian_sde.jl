using Distributed
using Random, Distributions, Parameters, DataFrames

if nprocs() == 1
    addprocs()
end

@everywhere begin
    using Random, Distributions, Parameters

    # Define parameter struct
    @with_kw struct SDEParams
        γ::Float64
        F::Float64
        β::Float64
        x₀::Float64
        t₁::Float64
    end

    # Generate random τ₋ and compute τ
    function compute_τ(t₁, λ)
        τ₋ = rand(Exponential(λ))
        τ = min(τ₋, t₁)
        return τ, τ₋
    end

    # Direct computation of xτ
    function compute_xτ(params, τ)
        γ, F, β, x₀ = params.γ, params.F, params.β, params.x₀
        drift = F / γ * τ
        diffusion = sqrt(2 / (β * γ)) * sqrt(τ) * randn()
        return x₀ + drift + diffusion
    end

    # Compute ψ(x, t) for the time-reversed solution
    function ψ(x, t, x₀, t₂, F, β, γ)
        D = 1 / (β * γ)
        v = F / γ
        Δt = t₂ - t
        return (1 / sqrt(4π * D * Δt)) * exp(-((x - x₀ - v * Δt)^2) / (4 * D * Δt))
    end

    # Compute PDF p(x, t) at time t
    function p(x, t, params)
        γ, F, β, x₀ = params.γ, params.F, params.β, params.x₀
        D = 1 / (β * γ)
        v = F / γ
        return (1 / sqrt(4π * D * t)) * exp(-((x - x₀ - v * t)^2) / (4 * D * t))
    end

    # Compute all quantities of interest
    function compute_all(params, t₂, λ)
        τ, τ₋ = compute_τ(params.t₁, λ)
        xτ = compute_xτ(params, τ)
        x₀ = params.x₀

        # Compute components
        W = params.F * (xτ - x₀) * params.β
        ψ_xτ = ψ(xτ, τ, x₀, t₂, params.F, params.β, params.γ)
        ψ_x₀ = ψ(x₀, 0, x₀, t₂, params.F, params.β, params.γ)
        ΔΞ = -log(ψ_xτ) + log(ψ_x₀)
        ΔG = -W - ΔΞ
        Sτ = -log(p(xτ, τ, params))  # Entropy at time τ

        return (params.γ, params.F, params.β, params.x₀, params.t₁, t₂, λ, W, ΔG, ΔΞ, Sτ, exp(ΔG))
    end
end

# Parameters and configuration
params = SDEParams(γ=1.0, F=0.5, β=1.0, x₀=0.0, t₁=1.0)
λ = 1.0  # Rate parameter for exponential distribution
N_samples = 100000  # Number of samples
t₂_values = 1.1:0.1:2.5  # Varying t₂

# Prepare input parameters for pmap
all_results = []
for t₂ in t₂_values
    Pars = [(params, t₂, λ) for _ in 1:N_samples]

    # Parallel computation
    results = pmap(par -> compute_all(par[1], par[2], par[3]), Pars)
    push!(all_results, results)
end

# Flatten results and convert to DataFrame
flat_results = reduce(vcat, all_results)
df = DataFrame(
    γ = [r[1] for r in flat_results],
    F = [r[2] for r in flat_results],
    β = [r[3] for r in flat_results],
    x₀ = [r[4] for r in flat_results],
    t₁ = [r[5] for r in flat_results],
    t₂ = [r[6] for r in flat_results],
    λ = [r[7] for r in flat_results],
    W = [r[8] for r in flat_results],
    ΔG = [r[9] for r in flat_results],
    ΔΞ = [r[10] for r in flat_results],
    Sτ = [r[11] for r in flat_results],
    expΔG = [r[12] for r in flat_results]
)

# Compute statistics grouped by t₂
grouped_stats = combine(groupby(df, :t₂), 
    :W => mean => :mean_W,
    :W => std => :std_W,
    :ΔG => mean => :mean_ΔG,
    :ΔG => std => :std_ΔG,
    :ΔΞ => mean => :mean_ΔΞ,
    :ΔΞ => std => :std_ΔΞ,
    :Sτ => mean => :mean_Sτ,
    :Sτ => std => :std_Sτ,
    :expΔG => mean => :mean_expΔG,
    :expΔG => std => :std_expΔG
)

# Output results
println(grouped_stats)

using CSV
CSV.write("data/drifted_brownian_sde.csv", grouped_stats)