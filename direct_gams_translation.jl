# This is a direct translation of the GAMS code RamseyModelDP_CEISexample.gms 
# into Julia using JuMP. It attempts to keep the structure and variable names
# as close to the original as possible for clarity.

## Setup environment
using Pkg
Pkg.activate(".")
Pkg.instantiate()

## Load packages
using JuMP
using Ipopt
using DataFrames

I = 1:4 # Nodes at which value function is evaluated

delta = 1e-6 # A small number for convergence criterion
CEIS = .2 # Scale EIS parameter on utility function
AP = 1 # Production Scale Parameter
alpha = .2 # Curvature Parameter for Production function
deprc = .07 # Depreciation Rate
IntRate = .05 # Interest Rate


U1 = 100 # Upper limit on capital stock
L1 = 0 # Lower limit on capital stock

BETADisc = 1/(1+IntRate) # Discount Factor


################################
## Chebyshev Polynomial Setup ##
################################

IN = [i for i in I] 
IMAX = maximum(IN)



ARG = @. (2*IN - 1) * pi /(2*IMAX) # Vectorized calculation
X1 = cos.(ARG)

# Julia has column based arrays, so this directly builds the transpose
TPHIBAR1 = [
    ones(eachindex(I));;
    X1;;
]

for i in [i for i in I if i>=3]
    TPHIBAR1 = hcat(TPHIBAR1, @. 2*X1*TPHIBAR1[:,i-1] - TPHIBAR1[:,i-2])
end

PHIBAR1 = TPHIBAR1' # Transpose to get rows as in GAMS

ST1 = @. (L1+U1 + (U1-L1)*X1)/2

############################################################
## Initialize model. This is the basic economic model.... ##
############################################################

begin

    A = zeros(length(I))

    VFESTIMATE = Model(Ipopt.Optimizer)

    

    @variables(VFESTIMATE, begin

        CAPITAL in Parameter(0)
        A_coeff[i=I] in Parameter(A[i])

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
end


set_silent(VFESTIMATE)

###################################
## Find values of A coefficients ##
###################################
error = []
begin

    #A = zeros(length(I))


    for ITER = 1:300

        VAL = []
        for i in I
            set_parameter_value(CAPITAL, ST1[i])

            optimize!(VFESTIMATE)

            push!(VAL, value(CVB))
        end

        A = value.(A_coeff)

        A_new = [sum(VAL[i]*TPHIBAR1[j,i] for i∈I)/sum(TPHIBAR1[j,i]*PHIBAR1[i,j] for i∈I) for j in I]

        set_parameter_value.(A_coeff, A_new)

        push!(error, sum((A_new .- A).^2))

        if sum((A_new .- A).^2) < delta
            println("Converged in iteration $ITER")
            A = deepcopy(A_new)
            break
        end

        
    end

end


########################################################
## Forward simulation of the problem under simulation ##
########################################################
report = DataFrame()

set_parameter_value(CAPITAL, U1/2)
set_start_value(CAPITAL1, 0)

for t in 1:100
    optimize!(VFESTIMATE)

    push!(report, (
        period = t,
        invest = value(INVST),
        stock = value(CAPITAL),
        consumption = value(Cons),
        #capital1 = value(CAPITAL1),
        #valuefn = value(CVB)
    ))

    set_parameter_value(CAPITAL, value(CAPITAL1))
end



