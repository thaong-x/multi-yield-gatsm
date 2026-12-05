function [out] = ex21(x,y)
%UNTITLED3 Summary of this function goes here
%   Detailed explanation goes here
out = (x.^2 + 3*y.^2)*exp(1-x.^2-y.^2);
end