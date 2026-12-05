function m3D_ZCYields = Main_par2zeroCoupon(m3D_ParYields, Maturities_ParYields)
% This function transforms par yield curves into zero-coupon yield curves.
% The coupons associated with par yield curves are assumed to be compounded
% biannually.
%
% Inputs: 
%     - m3D_ParYields = 3D matrix containing par sovereign yield
%       curves per "country" (time is the first subscript, maturity is
%       the second, country is the third).
%     - Maturities_ParYields = a vector containing the maturities of
%       the par bonds in years. The greatest maturity must be >1.
%
% Output: 
%     - m3D_ZCYields = 3D matrix containing the zero-coupon yields
%       curves per country (time is the first subscript, maturity is
%       the second, country is the third).

N_6month_mat = sum(Maturities_ParYields<=0.5); % number of maturities below or equal to 6 months
m3D_ZCYields = -999*ones(size(m3D_ParYields,1),N_6month_mat+Maturities_ParYields(end),size(m3D_ParYields,3));
Bond.BondMarketPrices = 100*ones(1,length(Maturities_ParYields)-N_6month_mat);
Schedule.CashFlowSchedule = 0.5:0.5:Maturities_ParYields(end);
Solver.InterpolationMethod = 'spline'; % 'spline' for cubic spline interpolation
Graph = 'off';
m3D_ZCYields(:,1:N_6month_mat,:) = m3D_ParYields(:,1:N_6month_mat,:); % par yields are zero-coupon yields for maturities less than or equal to 6 months
for n = 1:size(m3D_ParYields,3) % loop on "countries"
    Bond.CashFlows = zeros(Maturities_ParYields(end)*2,length(Maturities_ParYields)-N_6month_mat);
    for t = 1:size(m3D_ParYields,1) % loop on times t
        for m = 1:length(Maturities_ParYields)-N_6month_mat
            Bond.CashFlows(Maturities_ParYields(m+N_6month_mat)*2,m) = 100+m3D_ParYields(t,m+N_6month_mat,n)/2;
            Bond.CashFlows(1:Maturities_ParYields(m+N_6month_mat)*2-1,m) = m3D_ParYields(t,m+N_6month_mat,n)/2;
        end
        [YieldCurve, ~, ~] = Bootstrap(Bond, Schedule, Solver, Graph);
        m3D_ZCYields(t,N_6month_mat+1:end,n) = YieldCurve(2:2:end)'*100; % retain only yearly maturities (=drop maturities smaller than or equal to 6 months)
    end
    n
end

% Retain only maturities in "Maturities_ParYields"
positions = [1:N_6month_mat, N_6month_mat+Maturities_ParYields(N_6month_mat+1:end)];
m3D_ZCYields = m3D_ZCYields(:,positions,:); 
