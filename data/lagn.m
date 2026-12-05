function data = lagn(data, m)
%   Compute the m-th lag difference of a data matrix.
%   Inputs:
%       data - Input matrix (T x N), where T is the number of observations
%              and N is the number of variables.
%       m    - Lag order (positive integer).
%
%   Output:
%       data - Matrix of lag differences:
%              data(t,:) = original_data(t+m,:) - original_data(t,:)
%
%   Example:
%       x = [1; 3; 6; 10];
%       y = lagn(x,1)
%       % returns [2; 3; 4]

% Check inputs
if nargin < 2
    error('Two inputs required: data matrix and lag m.');
end

if m <= 0 || m ~= floor(m)
    error('Lag m must be a positive integer.');
end

if size(data,1) <= m
    error('Lag m must be smaller than the number of rows in data.');
end

% Compute lag difference
data = data(m+1:end,:) - data(1:end-m,:);
end


