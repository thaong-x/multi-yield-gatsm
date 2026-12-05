function W = PCs_porfolio_weights(yields,nmat,nsrf_bestRating,nsrf_otherRatings,names,fig)
% This function returns portfolio weights W based on principal component
% analysis.
%
% In the simplest case of a single term structure whose yields at time t
% are gathered in Y_t, we have:
%
% P_t = W*Y_t,
%
% where P_t contains the principal components and W collects the
% eigenvectors of Cov[Y_t] in lines.
%
% This function is slightly more general. The first "nsrf_bestRating"
% line(s) of W are the eigenvectors associated with the
% "nsrf_bestRating" greatest eigenvalue(s) of the variance-covariance
% matrix of "nmat" yields on the bonds that have the best rating. The other
% line(s), if any, are the eigenvector(s) associated with the
% "nsrf_otherRatings" greatest eigenvalue(s) of the
% variance-covariance matrix of spreads on EACH of the bonds that have
% lower ratings. Spreads are iteratively computed with respect to the set
% of yields on bonds that have the rating just superior.
%
% Inputs
%     - yields: 
%           a matrix containing the time series of yields for each maturity
%           and term structure in columns. The "nmat" first columns must
%           correspond to the first term structure that has to have the
%           best rating, the next nmat columns must correspond to the
%           second term structure with the second best rating, etc;
%     - nts:
%           number of term structures;
%     - nmat:
%           number of maturities;
%     - nsrf_bestRating:
%           number of spanned risk factors (here, principal components) to
%           be extracted from the term structure with the best rating;
%     - nsrf_otherRatings:
%           number of spanned risk factors (here, principal components) to
%           be extracted from EACH additional term structure of bonds that
%           have inferior ratings.
%
% Output
%    - W: a matrix containing "nsrf_bestRating +
%         nsrf_otherRatings * (nts-1)" lines of eigenvectors. The
%         "nsrf_bestRating" first ones are extracted from the
%         variance-covariance matrix of yields on bonds that have the best
%         rating. The next "nsrf_otherRatings" ones are extracted
%         from the spreads on the set of "nmat" yields associated with
%         bonds that have a rating just inferior.
%         (yields_default1 - yields_noDefault). The next
%         "nsrf_otherRatings" ones are extracted from the spreads on
%         the next set of "nmat" yields associated with bonds that
%         have the third best rating BUT the spreads are taken with respect
%         to set of yields on bonds that have the second best rating. etc.

% Compute the number of term strutures
nts = size(yields,2)/nmat;
if nts~=round(nts) % check whether the number of term structures is natural
    display(' ')
    display('ATTENTION: IN THE FUNCTION "PCs_porfolio_weights.M", THE NUMBER OF COLUMNS IN THE INPUT MATRIX OF YIELDS IS NOT CONSISTENT WITH THE NUMBER OF MATURITIES: WHEN DIVIDING THE FIRST BY THE SECOND, IT GIVES A NUMBER OF TERM STRUCTURES THAT IS NOT NATURAL.')
    return % quit if the number of term structures is not natural
end

% Pre-specify dimension of matrix W
W = zeros(nsrf_bestRating+nsrf_otherRatings*(nts-1),size(yields,2));

% Extract the "nsrf_bestRating" first eigenvectors from the
% variance-covariance matrix of yields on bonds with the best rating
[eig_vectors, ~, eig_values] = princomp(yields(:,1:nmat));       % get eigenvectors from variance-covariance matrix on yields of bonds with best rating
W(1:nsrf_bestRating,1:nmat)  = eig_vectors(:,1:nsrf_bestRating)'; % put the eigenvectors in first lines of matrix W. Columns associated with bonds of other ratings do not receive any weight
if nsrf_bestRating>=2 % if at least two PCs are demanded
    if W(2,1)>0 && W(2,nmat)<0 % if the slope is inverted
        W(2,:) = -W(2,:); % then, invert the slope youself
    end
end

% Display fraction of total variance explained
percentages_explained = cumsum(eig_values)/sum(eig_values);
display(' ')
fprintf('Percentages of total variance in best-rated term structure (#1) accounted for by the first %g PC(s) (respectively): \n',nsrf_bestRating)
disp(percentages_explained(1:nsrf_bestRating))

% Plot and save loadings
txt = cell(nsrf_bestRating,1);
for i = 1:nsrf_bestRating
    txt{i} = ['PC #', sprintf('%g',i)];
end
if fig.wantFigures
    figureName  = ['Eigenvectors_PCs_yields_',names.ts{1}];
    figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
    plot(W(1:nsrf_bestRating,1:nmat)')
    legend(txt)
    if fig.wantFiguresSaved
        saveas(figure2save,[fig.figureDirectory,'/',figureName,'.fig'])
    end
    pause(0.1)
    close all
    pause(0.1)
end

% Extract the "nsrf_otherRatings" first eigenvectors from EACH of the
% variance-covariance matrix of spreads on bonds with inferior ratings.
% Spreads are computed with respect to the bonds with the rating just
% superior
txt = cell(nsrf_otherRatings,1);
for i = 1:nsrf_otherRatings
    txt{i} = ['PC #', sprintf('%g',i)];
end
for i=2:nts % loop over all term structures of yields on bonds that have lower ratings. MATLAB does not enter the loop if 2>nts
    [eig_vectors, ~, eig_values] = princomp(yields(:,nmat*(i-1)+1:nmat*i)-yields(:,nmat*(i-2)+1:nmat*(i-1))); % get eigenvectors from variance-covariance matrix of spreads on bonds with rating just superior
    W(nsrf_bestRating+1+(i-2)*nsrf_otherRatings:nsrf_bestRating+1+(i-2)*nsrf_otherRatings+nsrf_otherRatings-1,nmat*(i-1)+1:nmat*i)     = eig_vectors(:,1:nsrf_otherRatings)';                                             % put the eigenvectors in lines of matrix W
    W(nsrf_bestRating+1+(i-2)*nsrf_otherRatings:nsrf_bestRating+1+(i-2)*nsrf_otherRatings+nsrf_otherRatings-1,nmat*(i-2)+1:nmat*(i-1)) = -eig_vectors(:,1:nsrf_otherRatings)';                                            % columns associated with bonds with the rating just superior receive the opposite weights since we work with spreads
    if nsrf_otherRatings>=2 % if at least two PCs are demanded
        if W(nsrf_bestRating+1+(i-2)*nsrf_otherRatings+1,nmat*(i-1)+1)>0 && W(nsrf_bestRating+1+(i-2)*nsrf_otherRatings+1,nmat*i)<0 % if the slope is inverted
            W(nsrf_bestRating+1+(i-2)*nsrf_otherRatings+1,:) = -W(nsrf_bestRating+1+(i-2)*nsrf_otherRatings+1,:); % then, invert the slope youself
        end
    end    
    % Display fraction of total variance explained
    percentages_explained = cumsum(eig_values)/sum(eig_values);
    display(' ')
    fprintf('Percentages of total variance in term structure #%g accounted for by the first %g PC(s) (respectively): \n',i,nsrf_otherRatings)
    disp(percentages_explained(1:nsrf_otherRatings))
    % Plot and save loadings
    if fig.wantFigures
        figureName  = ['Eigenvectors_PCs_spreads_',names.ts{i}];
        figure2save = figure('Name',figureName,'Color',[1 1 1],'Position',get(0,'ScreenSize'));
        plot(W(nsrf_bestRating+1+(i-2)*nsrf_otherRatings:nsrf_bestRating+1+(i-2)*nsrf_otherRatings+nsrf_otherRatings-1,nmat*(i-1)+1:nmat*i)')
        legend(txt)
        if fig.wantFiguresSaved
            saveas(figure2save,[fig.figureDirectory,'/',figureName,'.fig'])
        end
        pause(0.1)
        close all
        pause(0.1)
    end
end
