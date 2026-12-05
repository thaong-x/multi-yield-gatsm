function YieldCurve = BuildYieldCurve(CashFlowSchedule, DiscountCurve)

[n, m] = size(CashFlowSchedule) ;

CashFlowSchedule = reshape(CashFlowSchedule, n*m, 1) ;

YieldCurve = (1./DiscountCurve).^(1./ CashFlowSchedule) - 1 ;


end

   