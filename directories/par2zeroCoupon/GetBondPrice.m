function BondPrice = GetBondPrice(ForwardCurve, CashFlowSchedule, CashFlows)


BondNumber = size(CashFlows, 2) ;
BondPrice = zeros(BondNumber, 1) ;

DiscountCurve = BuildDiscountCurve(CashFlowSchedule, ForwardCurve) ;


for i = 1 : BondNumber

  BondPrice(i) = CashFlows(:, i)' * DiscountCurve ;

end

end
