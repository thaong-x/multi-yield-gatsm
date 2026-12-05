function [YieldCurve, DiscountCurve, ForwardCurve] = Bootstrap( Bond, Schedule, Solver, Graph )
%Bootstrap the yield curve, discount curve and the forward curve from
%market data
%
%   [YieldCurve, DiscountCurve, ForwardCurve] = Bootstrap( Bond, Schedule, Solver )
%
%==========================================================================
% INPUTS:
%
%   Bond
%
%   	Bond.CashFlows - Matrix of all cash-flows of all bonds
%     	one column represents one bond. one row represents one cash-flow date
%
%   	Bond.BondMarketPrices - Vector of bond market prices
%
%   Schedule
%
%   	Schedule.CashFlowSchedule - Times where future cash flows are paid. 
%       This is common to all bonds. This needs inputing in years from today 
%       and accounting for the right day count convention.
%
%   Solver
%
%   	Solver.InterpolationMethod - Interpolation method to bootstrap the
%       forward curve (the curve that is solved for). The valid inputs are:
%           'nearest'		Nearest neighbor interpolation
%           'linear'		Linear interpolation (default)
%           'spline'		Cubic spline interpolation
%           'pchip'         Piecewise cubic Hermite interpolation
%
%   Graph
%
%   	Graph - If graph = 'on', the bootstrapping automatically generates
%       a graph that consists in four subplots: the yield curve (yield to
%       maturity), the discount to par value curve, the discount curve and 
%       the forward curve.
%
%==========================================================================
% OUTPUTS: 
%
%   ForwardCurve - Vector of forward rates.
%   There are as many forward rates output as cash flow dates input. For a
%   given date t, the forward rate at this date represents the rate
%   starting from the previous date t-1 and maturing at the given date t.
%
%   DiscountCurve - Vector of discount factors.
%   There are as many discount factors output as cash flow dates input.
%
%   YieldCurve - Vector of bond yields to maturity.
%   There are as many bond yields output as cash flow dates input.
%
%==========================================================================
% EXAMPLE: 
%
%       Bond.CashFlows =  
%     [ 0	0.75	2	2.25	1.25	3	0
%       101	0.75	0	0	1.25	0	3.75
%       0	100.75	2	2.25	1.25	3	0
%       0	0	0	0	1.25	0	3.75
%       0	0	102	2.25	1.25	3	0
%       0	0	0	0	1.25	0	3.75
%       0	0	0	2.25	1.25	3	0
%       0	0	0	0	1.25	0	3.75
%       0	0	0	102.25	1.25	3	0
%       0	0	0	0	1.25	0	3.75
%       0	0	0	0	1.25	3	0
%       0	0	0	0	1.25	0	3.75
%       0	0	0	0	101.25	3	0
%       0	0	0	0	0	0	3.75
%       0	0	0	0	0	3	0
%       0	0	0	0	0	0	3.75
%       0	0	0	0	0	103	0
%       0	0	0	0	0	0	3.75
%       0	0	0	0	0	0	0
%       0	0	0	0	0	0	103.75 ] ;
% 
%       Bond.BondMarketPrices = [99.8 100.1 100.3 96.1 91.3 92.2 95.2 ] ; 
% 
%       Schedule.CashFlowSchedule = [ 0.211	0.722	1.228	1.739	2.242	2.753...
%       3.256	3.767	4.269	4.781	5.286	5.797	6.300	6.811	7.314...
%       7.825	8.328	8.839	9.344	9.856 ] ; 
%
%       Solver.InterpolationMethod = 'spline' ;  
%       Graph = 'on' ;
%         
%       %RUN BOOTSTRAP :  
% [ ForwardCurve , DiscountCurve, YieldCurve ] = Bootstrap( Bond, Schedule, Solver, Graph ) ;
%
%**************************************************************************
% Rodolphe Sitter 
% MSc Financial Mathematics - University of Chicago 2009 Graduate
% December 05, 2010
%**************************************************************************


CashFlows = Bond.CashFlows ; 


BondMarketPrices = Bond.BondMarketPrices ;

[n, m] = size(BondMarketPrices) ;

BondMarketPrices = reshape(BondMarketPrices, n*m, 1) ;  % set as a column vector

if length(BondMarketPrices) ~= size(CashFlows,2)
	  error('There must be as many bond market prices as time series of cash-flows') 
end


CashFlowSchedule = Schedule.CashFlowSchedule ;

[n, m] = size(CashFlowSchedule) ;

CashFlowSchedule = reshape(CashFlowSchedule, n*m, 1) ;  % set as a column vector

if length(CashFlowSchedule) ~= size(CashFlows,1)
	  error('The length of the cash-flow schedule must be equal to the number of cash-flow dates in the cash-flow matrix') 
end

if min(CashFlowSchedule) < 0
	  error('The cash-flow schedule cannot have negative inputs') 
end

tmp = sort(CashFlowSchedule) ;
if min(tmp(2:end)-tmp(1:end-1))< 1e-6
	  error('The cash-flow schedule dates must all be distinct') 
end

[ BondMaturity CashFlows ]= GetBondMaturity( CashFlows, CashFlowSchedule ) ;

StartingForwardRates = 0.02 * ones(length(BondMarketPrices),1) ; 
% starting vector for ForwardCurveSolver

InterpolationMethod = Solver.InterpolationMethod ;

ForwardCurve = ForwardCurveSolver( CashFlowSchedule, CashFlows, ...
    BondMaturity, BondMarketPrices, StartingForwardRates , InterpolationMethod ) ;

DiscountCurve = BuildDiscountCurve(CashFlowSchedule, ForwardCurve ) ;

if max(isnan(DiscountCurve))==1
    error('Failed Bootstrapping...') 
end

YieldCurve = BuildYieldCurve( CashFlowSchedule, DiscountCurve ) ;


%%%%%%%    PRINT OUT RESULTS    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%PrintOutResults(CashFlowSchedule, YieldCurve, DiscountCurve, ForwardCurve)


%%%%%%%%%    GRAPH     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if strcmp(Graph, 'on')
    
    PlotCurves(CashFlowSchedule, YieldCurve, DiscountCurve, ForwardCurve)
   
end

