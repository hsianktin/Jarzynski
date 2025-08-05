#!/usr/bin/env julia
using DifferentialEquations, Random, Distributions, DataFrames, CSV, Parameters, Statistics

# Define a parameter struct using Unicode symbols:
#   γ   : friction coefficient,
#   k   : spring constant (with U(x)=½ k x²),
#   β   : inverse temperature,
#   σ²  : variance of the initial Gaussian,
#   D   : diffusion coefficient.
@with_kw struct SDEParams
    γ::Float64
    k::Float64
    β::Float64
    σ²::Float64
    D::Float64
end

# Drift function: f(x) = - (k/γ)x.
function f(u, p, t)
    return - (p.k / p.γ) * u
end

# Diffusion function: g(x) = √(2D).
function g(u, p, t)
    return sqrt(2 * p.D)
end

# Define the analytic density of the OU process.
# Here v(t)= e^(−2ωt)σ² + (D/ω)(1−e^(−2ωt)), with ω = k/γ.
function ρ(x, t, p::SDEParams)
    ω = p.k / p.γ
    v = exp(-2ω*t)*p.σ² + (1 - exp(-2ω*t))*(p.D/ω)
    return 1 / sqrt(2π * v) * exp(-x^2/(2*v))
end

# Stationary distribution (Boltzmann/OU):
# ρₛ(x)= √(ω/(2πD)) exp(−ωx²/(2D)).
function ψ(x, p::SDEParams)
    ω = p.k / p.γ
    return sqrt(ω/(2π * p.D)) * exp(-0.5 * ω * x^2 / p.D)
end

# Potential: U(x)=½ k x².
U(x, p::SDEParams) = 0.5 * p.k * x^2

# Fixed simulation time.
t_fixed = 2.0

# Number of trajectories per simulation.
N_samples = 10000000

# We'll run the simulation for several values of D.
D_values = 1.0:0.05:2.0

# Prepare a container for summary statistics.
summary_stats = DataFrame(D = Float64[],
    mean_ΔU = Float64[], std_ΔU = Float64[],
    mean_ΔS = Float64[], std_ΔS = Float64[],
    mean_βΔF = Float64[], std_βΔF = Float64[],
    mean_expβΔF = Float64[], std_expβΔF = Float64[],
    mean_ΔΣ = Float64[], std_ΔΣ = Float64[],
    mean_θ = Float64[], std_θ = Float64[],
    mean_expθ = Float64[], std_expθ = Float64[]
)

# Loop over D values.
for D_val in D_values
    # Update parameters: here we use fixed γ, k, β, σ² and vary D.
    p_params = SDEParams(γ=1.0, k=0.5, β=1.0, σ²=10.0, D=D_val)
    tspan = (0.0, t_fixed)
    u0_dummy = 0.0  # dummy; actual u0 will be sampled
    
    # Define the SDE problem.
    prob = SDEProblem(f, g, u0_dummy, tspan, p_params)
    
    # Ensemble function: for each trajectory, set u₀ ~ 𝒩(0, σ²).
    function prob_func(prob, i, repeat)
        new_u0 = rand(Normal(0, sqrt(p_params.σ²)))
        remake(prob; u0=new_u0)
    end
    
    ensemble_prob = EnsembleProblem(prob, prob_func=prob_func)
    
    # Solve the ensemble using the Euler–Maruyama method.
    sol = solve(ensemble_prob, LambaEM(), EnsembleSerial(), trajectories=N_samples)
    
    # Prepare arrays to store the observables.
    ΔU_arr    = zeros(N_samples)
    ΔS_arr    = zeros(N_samples)
    βΔF_arr   = zeros(N_samples)
    expβΔF_arr= zeros(N_samples)
    ΔΣ_arr    = zeros(N_samples)
    θ_arr     = zeros(N_samples)
    expθ_arr  = zeros(N_samples)
    
    for i in 1:N_samples
        sol_i = sol[i]
        x₀ = sol_i(0.0)         # initial condition used in this trajectory
        xₜ = sol_i(t_fixed)     # state at t = t_fixed
        ΔU = U(xₜ, p_params) - U(x₀, p_params)
        
        # Transient entropy: S = -ln ρ(x,t).
        S₀ = -log(ρ(x₀, 0.0, p_params))
        Sₜ = -log(ρ(xₜ, t_fixed, p_params))
        ΔS = Sₜ - S₀
        βΔF = p_params.β * ΔU - ΔS
        expβΔF = exp(βΔF)
        
        # Stationary "entropy": Σ = -ln ψ(x).
        Σ₀ = -log(ψ(x₀, p_params))
        Σₜ = -log(ψ(xₜ, p_params))
        ΔΣ = Σₜ - Σ₀
        θ = p_params.β * ΔU - ΔΣ
        expθ = exp(θ)
        
        ΔU_arr[i]     = ΔU
        ΔS_arr[i]     = ΔS
        βΔF_arr[i]    = βΔF
        expβΔF_arr[i] = expβΔF
        ΔΣ_arr[i]     = ΔΣ
        θ_arr[i]      = θ
        expθ_arr[i]   = expθ
    end
    
    # Compute mean and standard deviation for the observables.
    row = (
        D = D_val,
        mean_ΔU     = mean(ΔU_arr),     std_ΔU     = std(ΔU_arr),
        mean_ΔS     = mean(ΔS_arr),     std_ΔS     = std(ΔS_arr),
        mean_βΔF    = mean(βΔF_arr),    std_βΔF    = std(βΔF_arr),
        mean_expβΔF = mean(expβΔF_arr), std_expβΔF = std(expβΔF_arr),
        mean_ΔΣ     = mean(ΔΣ_arr),     std_ΔΣ     = std(ΔΣ_arr),
        mean_θ      = mean(θ_arr),      std_θ      = std(θ_arr),
        mean_expθ   = mean(expθ_arr),   std_expθ   = std(expθ_arr)
    )
    push!(summary_stats, row)
end

# Show summary statistics as a function of D.
println(summary_stats)

# Optionally, save the data.
CSV.write("data/quad_potential_D_varying.csv", summary_stats)
