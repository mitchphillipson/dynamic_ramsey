***********************************************************************
$ontext


Ramsey Macro growth model solved within a DP framework
taking example with CEIS function illustrated by Tom Rutherford

The parameters for the EIS and the prodn function were not given
in the Rutherford write-up. Therefore, placeholder values have been inserted below.

Aug 2025
Siwa Msangi

$offtext
***********************************************************************
* THIS USES A CHEBYCHEV POLYNOMIAL APPROXIMATION TO THE VALUE FUNCTION
***********************************************************************

$OFFSYMLIST OFFSYMXREF
OPTION SOLPRINT = off ;
OPTION RESLIM =3600;
OPTION SYSOUT =  OFF;
 OPTION LIMROW = 0;
 OPTION LIMCOL = 0;

 OPTION NLP = IPOPT;

* this will help things to solve much faster....
 option solvelink = 2;

$INLINECOM{ }
$eolcom //

SETS

     ITER  iterations /1 * 300 /
      I      NODES AT WHICH VALUE FUNCTION IS EVALUATED  /1*4/

ALIAS (I,II,III,I4)
ALIAS (I,J,JJ,JJJ,J4)

SCALARS
PI        3.14 AND SO ON                                        / 3.141593/
TEST      TEST PARAMETER FOR VALUE FUNCTION CONVERGENCE
IMAX      LARGEST INTEGER IN SET I
DELTA     A SMALL NUMBER                                         /0.000001/

CEIS  scale EIS parameter on utility of consumption        /0.5/

{ Economic &  Financial PARAMETERS }
* note the Rutherford write-up did not give the functional form of the production
* function - therefore, I am assuming the following

     AP        PRODUCTION SCALE PARAMETER              /1.5/
     ALPHA    CURVATURE PARAMETER FOR PRODUCTION FCN  /0.4/


deprc        depreciation rate                 /0.1/

BETAdisc      Discount factor
IntRate       interest rate on capital             /0.02/


** THESE LIMITS MAP THE STATE VARIABLE FROM THE [-1,1] INTERVAL TO R
* the upper-bound can be adjusted as needed
U1      upper limit on CAPITAL STOCK  /100/
L1      lower limit on CAPITAL STOCK  /0/


;

* calculated the discount factor using the stated interest rate

BETAdisc = 1/(1 + IntRate); display BETAdisc ;



PARAMETERS
ARG(J)      ARGUMENT OF THE COSINE WEIGHTING FUNCTION
X1(I)        NODE VALUE FOR THE STATE VARIABLE ON THE UNIT INTERVAL
IN(I)        INDICES TO CALCULATE THE ARGUMENT OF THE COSINE WEIGHTING FUNCTION
AOLD(I)     PREVIOUS POLYNOMIAL COEFFICIENT VALUE FOR LOOP CONVERGENCE CHECK
ST1(J)       STOCK LEVEL VALUE AT NODE J FOR GRID POINT CALCULATION
VAL(I)      STORES THE VALUE OF THE VALUE FUNCTION FOR LOOP CALCULATION
PHIBAR1(I,J) POLYNOMIAL TERMS USED IN THE LOOP CONVERGENCE CALCULATION


TPhibar the transpose of PhiBar

;

**********************************************
*   CHEBYSHEV POLYNOMIALS                 *
**********************************************

IN(I) = ORD(I);
IMAX = SMAX(I, IN(I));

PARAMETER  A(I)        INITIAL POLYNOMIAL COEFFICIENT VALUES

A_init(i)  starting set of values for Chebychev coefficients

** use these to initialize the polynomial approximation if
** they have already been derived - to save time
$ontext
/
1  6.816,    2 -5.604,    3  4.544,    4  1.081
/
$offtext


;


** otherwise, initialize them from zero and let the value iteration run until convergence
A_init(i) = 0;
A(I) = A_init(i);


** DEFINING THE STATE VARIABLE ON THE [-1,1] INTERVAL *
*******************************************************

* STATE VARIABLE #1
ARG(J) = ((2*IN(J)-1)*PI)/(2*IMAX);
X1(J) = COS(ARG(J));
PHIBAR1("1",j) = 1;
PHIBAR1("2",j) = X1(J);


LOOP(I$(ORD(I) GE 3),  PHIBAR1(I,J) = 2*X1(J)*PHIBAR1(I-1,J)-PHIBAR1(I-2,J) );

** assign the transpose of PhiBar
TPhibar(j,i) = PhiBar1(i,j) ;

display Phibar1, TPhibar
;



** MAPPING OF THE STATE VARIABLE FROM [-1,1] INTERVAL TO R *
************************************************************

ST1(j) = (L1+U1+(U1-L1)*X1(J))/2;


display ST1, ARG, X1;

**********************************************************************
// This is the basic economic model....
**********************************************************************



   PARAMETER   CAPITAL     BEGINNING LEVEL OF CAPITAL STOCK
      ;

VARIABLES

    CAPITAL1      CAPITAL STOCK LEVEL IN THE NEXT PERIOD

    Invst         Investment Amount
    Cons          consumption

    CVB           CURRENT VALUE BENEFIT
    PHI1(I)       NODAL APPROXIMATIONS OF VALUE FUNCTION
    VALUEFCN      VALUE FUNCTION ;

POSITIVE VARIABLE CAPITAL1, Invst, Cons ;

 EQUATIONS
               CVBFCN    CURRENT VALUE  BENEFIT FUNCTION

               PHIONE1      POLYNOMIAL RECURSION EQUATION 1
               PHIONE2      POLYNOMIAL RECURSION EQUATION 2
               PHIONE3(J)   POLYNOMIAL RECURSION EQUATION 3
               CAPEQM        EQUATION OF MOTION FOR CAPITAL
               ConsEqn      Consumption balance

               VFN       VALUE FUNCTION FOR SIMULATION STAGE ;

** BELLMAN EQUATION **

     CVBFCN ..  CVB =E=  [ cons**(1-CEIS) - 1 ]/(1 - CEIS)  + BETADISC*VALUEFCN ;

     VFN..       VALUEFCN =E=  SUM(II, A(II) * PHI1(II) );

** POLYNOMIAL TERMS ***

    PHIONE1.. PHI1("1") =E= 1;
    PHIONE2.. PHI1("2") =E= ((CAPITAL1-(L1+U1)/2)/((U1-L1)/2));
    PHIONE3(II)$(ORD(II) GE 3)..
           PHI1(II) =E= 2*((CAPITAL1-(l1+u1)/2)/((u1-l1)/2))*PHI1(II-1)-PHI1(II-2);


** EQN OF MOTION FOR CAPITAL

    CAPEQM..   CAPITAL1  =E= (1 - deprc)*CAPITAL + Invst ;


** CONSTRAINTS


    ConsEqn..  cons =E=  AP*( CAPITAL**ALPHA ) - Invst ;


  MODEL VFESTIMATE  /CVBFCN, VFN, CAPEQM,  ConsEqn
                    PHIONE1, PHIONE2, PHIONE3/;

*  VFESTIMATE.OPTFILE = 1;

** BOUNDS

Invst.LO = 0.00;  Cons.lo = 0;  CAPITAL1.LO = 0;

   CVB.L = 0.0 ;


*************************************
*  RUNNING VALUE ITERATION PROG  *
*************************************


* INITIALIZATION *
*********************

TEST = 5;  Cons.l = 50;
CAPITAL1.L = 0.0;
PHI1.l("1") = 1;
PHI1.l("2") = (CAPITAL1.l-(L1+U1)/2)/((U1-L1)/2);
PHI1.l(I)$(ORD(I) GE 3) = 2*(CAPITAL1.l-(L1+U1)/2)/((U1-L1)/2)*PHI1.l(I-1)-PHI1.l(I-2);

VALUEFCN.L=1;

PARAMETERS
ERROR(ITER)        DEVIATION OF CHEBYCHEV COEFFICIENTS FOR EACH VALUE ITERATION
AA(ITER,I)         CHEBYCHEV POLYNOMIAL COEFFICIENTS AT EACH ITERATION
;


* ITERATION PROCESS *
************************

LOOP (ITER$(TEST GT DELTA),

LOOP(I,

CAPITAL = ST1(I);

* NO OUTPUT IN .LST FILE *
VFESTIMATE.SOLPRINT=2;

SOLVE VFESTIMATE USING NLP MAXIMIZING CVB;
VAL(I) = CVB.l;

);

AOLD(I) = A(I);

** NOW UPDATE THE COEFFICIENT VALUES BY REGRESSION**
****************************************************

A(J)$SUM(I, TPhiBar(J,I)*PHIBAR1(I,J) ) = SUM(I, VAL(I)*TPHIBAR(J,I))/SUM(I, TPhiBar(J,I)*PHIBAR1(I,J) );


** TEST FOR CONVERGENCE**
**************************
TEST = SUM(I, SQR(A(I)-AOLD(I)) );

ERROR(ITER) = TEST;


* SAVE POLYNOMIAL COEFFICIENTS FROM EACH ITERATION *
***************************************************

AA(ITER,I)= A(I);

);

DISPLAY ERROR, A;


************************************************************************
* NOW FOR FORWARD SOLUTION OF THE PROBLEM UNDER  SIMULATION
*************************************************************************

   SETS        T  TIME PERIODS / 1 * 100/;


   PARAMETER
               Invest(T) Total investment LEVEL AT TIME T
               STOCK(T)   capital stock STOCK LEVEL AT TIME T
               Consume(T)  consumption at time T


               ModelSolnValues(T,*)  Compilation of model results for each time step
               ErrorValues(Iter,*)  chebychev approximation error convergence during value iteration
;


MODEL SIMULATION  /CVBFCN, VFN, CAPEQM,  ConsEqn
                    PHIONE1, PHIONE2, PHIONE3/;



* INITIAL VALUES
           CAPITAL = U1/2; // allow half the maxiumum, as a starting point.....
           CAPITAL1.L = 0;

    LOOP(T,
SIMULATION.SOLPRINT=2;
                SOLVE SIMULATION USING NLP MAXIMIZING CVB;

                 Invest(T) = Invst.L;
                 STOCK(T) = CAPITAL;
                 Consume(T) = Cons.l;
                 CAPITAL    = CAPITAL1.L ;

                              );

// now save model results in a separate parameter
               ModelSolnValues(T,'CapitalStock') = Stock(t);
               ModelSolnValues(T,'Investment') = Invest(t);
               ModelSolnValues(T,'Consumption') = Consume(t);
               ErrorValues(Iter,'ConvError') = Error(iter);

display ModelSolnValues, A;



*******************************************************************
* OUTPUT SOLUTION INTO EXCEL FILE  - using GDX utility
*******************************************************************

** this makes sure that the sub-folders used in the GDX commands below exist

$if not dexist GDXs             $call mkdir GDXs
$if not dexist ModelResults     $call mkdir ModelResults
$if not dexist ECHOfiles       $call mkdir ECHOfiles



*********************************************************************

execute_unload 'GDXs/CEISRamseyModelDP_Results1.gdx'
         ERRORvalues, AA, ModelSolnValues

        ;

$onecho  > EchoFiles/CEISRamseyModelDPOutput_Param1.inc
trace 2

* parameters used to output results

O=ModelResults/CEISRamseyModelDP_Results_1.xlsx

PAR=ERRORvalues    RNG=ValueIterationError!
PAR=AA             RNG=ChebychevCoeffs!
PAR=ModelSolnValues   RNG=ModelSoln!

$offecho >


execute 'gdxxrw GDXs/CEISRamseyModelDP_Results1.gdx @EchoFiles/CEISRamseyModelDPOutput_Param1.inc';
