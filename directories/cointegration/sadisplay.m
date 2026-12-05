function sadisplay(it,fVal,xVal,jT, T, nNewOpt,nDownMov)
% ------- Display  Progress --------------------------------------%
% it        : iteration
% fVal      : energy value
% xVal      : point
% jTemp     : temperature stage
% temp      : temperature value
% nNew      : number of down movements
% nDw       : number of down movements
% xRatio    : accaptance ratio

if nargin < 3, xVal = []; end
if nargin < 4, jT   = []; end
if nargin < 5, T    = []; end
if nargin < 6, nNewOpt  = []; end
if nargin < 7, nDownMov = []; end
lastParam = [] ;
if ~isempty(xVal)
    lastParam = str2mat(lastParam, ...
        sprintf(' Best Point = %g',xVal'));
end
if ~isempty(jT)
    lastParam = str2mat(lastParam, ...
        sprintf(' Temperature iteration = %g',jT'));
end
if ~isempty(T)
    lastParam = str2mat(lastParam, ...
        sprintf(' Actual Temperature = %g',T));
end
if ~isempty(nNewOpt)
    lastParam = str2mat(lastParam, ...
        sprintf('no of improvements = %g',nNewOpt));
end
if ~isempty(nDownMov)
    lastParam = str2mat(lastParam, ...
        sprintf('tot. no. of down mov. = %g',nDownMov));
end
if ~isempty(lastParam)
    lastParam(1,:) = [] ;
end
ParamTitl = str2mat('', ...
    sprintf(' Iteration                        =     %-4.0f',it), ...
    sprintf(' Objective function value  =     %-12.10e',fVal), ...
    lastParam) ;
disp(ParamTitl)
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
