function ForwardCurve = ForwardCurveSolver(CashFlowSchedule, CashFlows, BondMaturity, BondMarketPrices, StartingForwardRates , InterpolationMethod )

options = optimset('fminsearch') ;
options = optimset(options, 'TolX', 1e-6, 'Display', 'off') ;

ForwardRates = fminsearch(@ObjectiveFunction, StartingForwardRates, options) ;

ForwardCurve = interp1(BondMaturity, ForwardRates, CashFlowSchedule, InterpolationMethod) ;

[n, m] = size(ForwardCurve) ;
ForwardCurve = reshape( ForwardCurve, n*m, 1) ;

function SumSquare = ObjectiveFunction(ForwardRates)

    ForwardCurve = interp1(BondMaturity, ForwardRates, CashFlowSchedule, InterpolationMethod ) ;
    
    BondPrice = GetBondPrice(ForwardCurve, CashFlowSchedule , CashFlows ) ;
    
    SumSquare = 0.0 ;

    for i = 1 : length(BondMarketPrices) ;
        SumSquare = SumSquare + (BondPrice(i) - BondMarketPrices(i)) ^ 2 ;
    end

end


end
