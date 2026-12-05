function [ BondMaturity CashFlows ] = GetBondMaturity( CashFlows, CashFlowSchedule )


NBonds = size(CashFlows, 2) ;
NCashFlowDates = size(CashFlows, 1) ;

tmp = zeros(NBonds, 1) ; 

for col = 1 : NBonds 

    for row = 1 : NCashFlowDates

      cashflow = CashFlows(row , col ) ;

      if cashflow > 1e-6
            tmp(col) = CashFlowSchedule(row) ;
      end

    end

end

BondMaturity = sort(tmp) ;

if min(BondMaturity(2:end)-BondMaturity(1:end-1))< 1e-6
	  error('At least two bonds have the same maturity, please select only one bond for a given maturity.') 
end

CashFlows_tmp = sortrows([tmp CashFlows'],1)' ;

CashFlows = CashFlows_tmp(2:end,:) ;

end
