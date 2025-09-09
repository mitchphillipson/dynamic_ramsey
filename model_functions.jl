"""
    RamseyMacroData

Holds the data for the Ramsey macroeconomic growth model.

## Input Values

- `lower_bound_capital::Float64`: Lower bound on capital (L1)
- `upper_bound_capital::Float64`: Upper bound on capital (U1)
- `utility_eis::Float64`: Elasticity of intertemporal substitution (CEIS)
- `depreciation_rate::Float64`: Depreciation rate of capital (deprc)
- `interest_rate::Float64`: Interest rate (IntRate)
- `production_scale::Float64`: Scale parameter for production function (AP)
- `production_curvature::Float64`: Curvature parameter for production function (alpha)

## Derived Values

- `discount_factor::Float64`: Discount factor (BETADisc), computed as `1/(1 + interest_rate)`
"""
struct RamseyMacroData
    lower_bound_capital::Float64 # L1
    upper_bound_capital::Float64 # U1
    utility_eis::Float64 # CEIS
    depreciation_rate::Float64 # deprc
    interest_rate::Float64 # IntRate
    production_scale::Float64 # AP
    production_curvature::Float64 # alpha
    discount_factor::Float64 # BETADisc
    function RamseyMacroData(;
        lower_bound_capital::Float64 = 0.0,
        upper_bound_capital::Float64 = 100.0,
        utility_eis::Float64 = 0.2,
        depreciation_rate::Float64 = 0.07,
        interest_rate::Float64 = 0.05,
        production_scale::Float64 = 1.0,
        production_curvature::Float64 = 0.2
    )
        discount_factor = 1/(1 + interest_rate)
        return new(
            lower_bound_capital,
            upper_bound_capital,
            utility_eis,
            depreciation_rate,
            interest_rate,
            production_scale,
            production_curvature,
            discount_factor
        )
    end
end


"""
    ChebyshevData

Holds the Chebyshev polynomial data for approximating the value function.

## Fields

- `stock_levels::Vector{Float64}`: Discretized stock levels (ST1)
- `PHIBAR1::Matrix{Float64}`: Matrix of Chebyshev polynomials (TPHIBAR1)

## Constructor

    ChebyshevData(I::AbstractArray, data::RamseyMacroData)
    
Constructs ChebyshevData given an index set `I` and `RamseyMacroData`.
"""
struct ChebyshevData
    stock_levels::Vector{Float64} # ST1
    PHIBAR1::Matrix{Float64} # TPHIBAR1
    Chebyshev_Terms::Int

    function ChebyshevData(I::AbstractArray, data::RamseyMacroData)
        L1 = data.lower_bound_capital
        U1 = data.upper_bound_capital


        ARG =  (2 .*I .- 1) * pi ./(2*maximum(I)) # Vectorized calculation
        X1 = cos.(ARG)


        # Julia has column based arrays, so this directly builds the transpose
        TPHIBAR1 = [
            ones(eachindex(I));;
            X1;;
        ]

        for i in [i for i in I if i>=3]
            TPHIBAR1 = hcat(TPHIBAR1, @. 2*X1*TPHIBAR1[:,i-1] - TPHIBAR1[:,i-2])
        end

        #PHIBAR1 = TPHIBAR1' # Transpose to get rows as in GAMS

        ST1 = @. (L1+U1 + (U1-L1)*X1)/2

        return new(ST1, TPHIBAR1, maximum(I))
    end
end





"""
    RamseyMacroGrowthModel(
        data::RamseyMacroData;
        I = 1:4,
        initial_A = zeros(eachindex(I))
    )

Creates a JuMP model for the Ramsey macroeconomic growth problem.
"""
function RamseyMacroGrowthModel(
    data::RamseyMacroData;
    I = 1:4,
    initial_A = zeros(eachindex(I))
)

    L1 = data.lower_bound_capital
    U1 = data.upper_bound_capital
    CEIS = data.utility_eis
    deprc = data.depreciation_rate
    IntRate = data.interest_rate
    AP = data.production_scale
    alpha = data.production_curvature
    BETADisc = data.discount_factor


    VFESTIMATE = Model(Ipopt.Optimizer)

    

    @variables(VFESTIMATE, begin

        CAPITAL in Parameter(0)
        A_coeff[i=I] in Parameter(initial_A[i])

        CAPITAL1 >= 0, (start = 0)
        INVST >= 0
        Cons >= 0, (start = 50)
        CVB, (start = 0)
        PHI1[i=I]
        VALUEFCN, (start = 1)
    end)


    set_start_value(PHI1[1], 1)
    set_start_value(PHI1[2], (start_value(CAPITAL1) - (L1+U1)/2)/((U1-L1)/2)  )
    for i in [i for i in I if i>=3]
        set_start_value(PHI1[i], 
            2*(start_value(CAPITAL1) - (L1+U1)/2)/(U1-L1)/2*start_value(PHI1[i-1]) - start_value(PHI1[i-2])
        )
        
    end

    @objective(VFESTIMATE, Max, CVB)

    @constraints(VFESTIMATE, begin
        # Bellman Equation
        CVBFCN, CVB == (Cons^(1-CEIS) - 1)/(1-CEIS) + BETADisc*VALUEFCN
        VFN, VALUEFCN == sum(A_coeff[i]*PHI1[i] for i∈I)

        # Polynomial Terms

        PHIONE1, PHI1[1] == 1
        PHIONE2, PHI1[2] == (CAPITAL1 - (L1+U1)/2)/((U1-L1)/2)
        PHIONE3[i=I;i>=3], PHI1[i] == 2*(CAPITAL1-(L1+U1)/2)/((U1-L1)/2)*PHI1[i-1] - PHI1[i-2]

        # EQN of Motion for Capital

        CAPEQM, CAPITAL1 == (1-deprc)*CAPITAL + INVST

        # Constraints

        ConsEqn, Cons == AP*(CAPITAL^alpha) - INVST

    end)

    return VFESTIMATE
end


"""
    compute_A_coefficients!(
        M::Model,
        ch_data::ChebyshevData;
        delta = 1e-6,
        max_iter = 300
    )

Computes the coefficients for the Chebyshev polynomial approximation of the value function.

Sets the value of the `A_coeff` parameters in the model `M`.
"""
function compute_A_coefficients!(
    M::Model,
    ch_data::ChebyshevData;
    delta = 1e-6,
    max_iter = 300
)
    ST1 = ch_data.stock_levels
    #TPHIBAR1 = ch_data.TPHIBAR1
    PHIBAR1 = ch_data.PHIBAR1

    A = zeros(length(ST1))

    I = 1:ch_data.Chebyshev_Terms

    error = []
    for ITER = 1:max_iter

        VAL = []
        for i in 1:ch_data.Chebyshev_Terms
            set_parameter_value(M[:CAPITAL], ST1[i])

            optimize!(M)

            push!(VAL, value(M[:CVB]))
        end

        A = value.(M[:A_coeff])


        A_new = vec(sum(VAL'.*PHIBAR1, dims=2)./diag(PHIBAR1 * PHIBAR1'))

        set_parameter_value.(M[:A_coeff], A_new)

        push!(error, sum((A_new .- A).^2))

        if sum((A_new .- A).^2) < delta
            println("Converged in iteration $ITER")
            A = deepcopy(A_new)
            break
        end

        
    end

    return A, error
end


"""
    forward_simulation(
        M::Model,
        data::RamseyMacroData;
        max_iter = 100
    )

Performs a forward simulation of the Ramsey macroeconomic growth model using the 
provided JuMP model `M` and `RamseyMacroData`.

Return a DataFrame with the simulation results.
"""
function forward_simulation(
    M::Model,
    data::RamseyMacroData;
    max_iter = 100
)
    report = DataFrame()

    set_parameter_value(M[:CAPITAL], data.upper_bound_capital/2)
    set_start_value(M[:CAPITAL1], 0)

    for t in 1:max_iter
        optimize!(M)

        push!(report, (
            time = t,
            capital = value(M[:CAPITAL]),
            investment = value(M[:INVST]),
            consumption = value(M[:Cons]),
            #value_function = value(M[:CVB])
        ))

        if t < max_iter
            set_parameter_value(M[:CAPITAL], value(M[:CAPITAL1]))
            set_start_value(M[:CAPITAL1], 0)
        end
    end

    return report
end

