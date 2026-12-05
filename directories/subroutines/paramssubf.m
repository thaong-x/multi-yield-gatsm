function [fullPrms, estPrms, estNameBars, full2est, vecPrms, dim] = paramssubf(parInfo,index,full,estVect,lwBd,upBd,fullName,estName,bayes,trsf,name)
% Description of the function
%
% Authors: Hans Dewachter and Leonardo Iania.

vecPrms.full2est= index;
vecPrms.bayes   = bayes;
fullPrms        = find(parInfo.full==1); % This identifies the position of all the parameters
estPrms         = find(parInfo.est==1);  % This identifies the position of the parameters estimated
vecPrms.bayes   = [bayes; 
    parInfo.distr(estPrms) parInfo.alpha(estPrms) parInfo.beta(estPrms)];
vecPrms.trsf   = [trsf; parInfo.trsf(fullPrms)];
full2est   = full2estindex(fullPrms,estPrms);
dim.est    = numel(estPrms);
dim.full   = numel(fullPrms);
if ~isempty(full2est)
    vecPrms.full2est    = [index; (full2est + numel(full))];
end
vecPrms.full    = [full; parInfo.init(fullPrms)];
vecPrms.est     = [estVect; parInfo.init(estPrms)];
vecPrms.lwBd    = [lwBd; parInfo.lwBd(estPrms)];
vecPrms.upBd    = [upBd; parInfo.upBd(estPrms)];
vecPrms.fullName= [fullName; findindex(parInfo.full,fullPrms,name)];
if ~isempty(estPrms)
    vecPrms.estName = [estName; findindex(parInfo.est,estPrms,name)];
    estNameBars     = findindex(parInfo.est,estPrms,{''});
else
    estNameBars     = [];
    vecPrms.estName = estName;
end

    % Subfunction 1
    function outSubf1 = full2estindex(inFull,inEst)
        % Out: rows of inFull that are different of inEst
        nInFull = numel(inFull);
        nInEst  = numel(inEst);
        outSubf1 = (1:nInFull)';
        if (nInEst==0)
            outSubf1 = (1:nInFull)';
        else
            for j = 1:numel(inEst)
                ind(j) = find(inFull==inEst(j));
            end
            outSubf1(ind) = [];
        end
    end

    % Subfunction 2
    function outSubf2 = findindex(inSubf2,indexSubf2,nameSubf2)
        if isempty(indexSubf2)
            outSubf2 = [];
        else
            if size(nameSubf2) == 1
                [rIn cIn] = size(inSubf2);
                MatInd = zeros(rIn, cIn);
                for j = 1:rIn
                    for jj = 1:cIn
                        jMatInd =[num2str(j),num2str(jj)];
                        MatInd(j,jj) = str2double(jMatInd);
                    end
                end
                for j = 1:numel(indexSubf2)
                    outSubf2{j,1} =  [nameSubf2{1}, num2str(MatInd(indexSubf2(j)))];
                end
            else
                for j = 1:numel(indexSubf2)
                    outSubf2{j,1} =  [nameSubf2{j}];
                end
            end
        end
    end
end
