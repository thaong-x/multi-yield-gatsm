function [ZeroRates]=WL_pyld2zeros(ParRates,Mats,ParCoupFreq,OutputCompounding);

% Wolfgang Lemke 15 June 2010
% convert par curve into zero curve
% I do not use the matlab function 
% [ZeroRatesZP, CurveDates] = pyld2zero(ParRates, CurveDates, Settle,
% varargin);
% because there must at least be a bug in the documentation regarding
% OutputCompounding vs Compounding
% this is why I base directly on zbtprice
%   [ZeroRates, CurveDates] = zbtprice(Bonds, Prices, Settle,
%         OutputCompounding)
%
% INPUT:
% ParRates: Coupon rates for the par bonds in percent, such as 4.36. The
% corresponding maturities have to be sorted, i.e. the ParRates constitute
% a yield curve
% Mats: Maturities of the par bonds in years
% ParCoupFreq: Number of coupons per year of the par bonds
% OutputCompounding: Compounding frequency of the output zero rates, set -1
% for continuous compounding

N=length(ParRates);
% Bring into format of zbtprice (i.e. create artificial dates)

Settle= 727318 %730851;% an arbitrary date, here 31 Dez 2000
% Convert the mats into absolute dates 
Maturity=Settle*ones(N,1)+round(365*(Mats));
CouponRate=ParRates/100;
Face=100*ones(N,1); 
Period=ParCoupFreq*ones(N,1);
Basis=0*ones(N,1);

Bonds=[Maturity, CouponRate, Face, Period,Basis];

Prices=100*ones(N,1);

[ZeroRates,CurveDates]=zbtprice(Bonds, Prices, Settle,OutputCompounding);
ZeroRates=ZeroRates*100;