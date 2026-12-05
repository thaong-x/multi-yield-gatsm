
function [outCointlongrun, outCoint] =  parcoint(y_coint_parallel_1,y_coint_parallel_2,optionsMdl)
% warning('off')
outCointlongrun    = cointegrationvarlongrun(y_coint_parallel_1,optionsMdl);
outCoint           = cointegrationvar(y_coint_parallel_2,outCointlongrun,optionsMdl);
end