## Setup environment
using Pkg
Pkg.activate(".")
Pkg.instantiate()

using JuMP
using Ipopt
using DataFrames
using LinearAlgebra



include("model_functions.jl")

Chebyshev_Terms = 1:10

data = RamseyMacroData(;
    lower_bound_capital = 0.0,
    upper_bound_capital = 100.0,
    utility_eis = 0.5,
    depreciation_rate = 0.1,
    interest_rate = 0.02,
    production_scale = 1.5,
    production_curvature = 0.4
)



M_A = RamseyMacroGrowthModel(
    data;
    I = Chebyshev_Terms,
    initial_A = zeros(length(Chebyshev_Terms))
)
set_silent(M_A)

ch_data = ChebyshevData(Chebyshev_Terms, data)
A, _ = compute_A_coefficients!(M_A, ch_data)


df_A = forward_simulation(M_A, data)

value.(M_A[:A_coeff])

df_A










M_0 = RamseyMacroGrowthModel(
    data;
    I = Chebyshev_Terms,
    initial_A = zeros(length(Chebyshev_Terms))
)
set_silent(M_0)


df_0 = forward_simulation(M_0, data)
value.(M_0[:A_coeff])



leftjoin(
    df_0,
    df_A,
    on = :time,
    renamecols = "_0"=>"_A"
)
