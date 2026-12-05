function DiscountCurve = BuildDiscountCurve(CashFlowSchedule, ForwardCurve )

NCashFlows = length(CashFlowSchedule) ;

DiscountCurve = zeros(NCashFlows ,1) ;

Tau = CashFlowSchedule(1) ;
DiscountCurve(1) = 1 / (1 + Tau * ForwardCurve(1))  ;

for i = 2 : NCashFlows 

    Tau = CashFlowSchedule(i) - CashFlowSchedule(i-1) ;
    
    DiscountCurve(i) = DiscountCurve(i-1) / (1 + Tau * ForwardCurve(i)) ;
end

end