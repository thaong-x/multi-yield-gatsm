function val = iterplots(fval, iteration ,XLabel,YLabel,Title,Flag,NoPlots,TitleFigure)
% PSPLOTCHANGE Plots the change in the best objective function
% value from the previous iteration.

% Best objective function value in the previous iteration
persistent hpop Axes
switch Flag
    case 'Iter'
        if (NoPlots == 1)
                plot(Axes{1},iteration, fval, '.b');
                title(Axes{1},[Title{1},'=',num2str(fval(1))],'FontSize',14);
        else
            for j =1:NoPlots
                plot(Axes{j},iteration(1), fval(j), '.b');
                title(Axes{j},[Title{j},'=',num2str(fval(j))],'FontSize',10);
            end
        end
        val = get(hpop,'Value');
    case 'Initial'
        close all
        if (nargin<8)
            TitleFigure = 'Figure1';
        end
        Figure{1} = figure('Position',[3 150 1200 400],'Name',TitleFigure,'Color',[1,1,1]);
        if (NoPlots==1)
                Axes{1}   = axes('Parent',Figure{1},'YGrid','on','XGrid','on',...
                    'GridLineStyle','-.','FontSize',10);
                xlabel(Axes{1},XLabel);
                ylabel(Axes{1},YLabel);
                title(Axes{1},Title);
                hold on;
        else
            for j =1:NoPlots
                Axes{j}   = axes('Parent',Figure{1},'YGrid','on','XGrid','on',...
                    'GridLineStyle','-.','FontSize',10,'position',[.05  (.05 + ((j-1)*1/NoPlots))  .90 (1/NoPlots-.1)]);
%                   legend(...,'Location',location)
                xlabel(Axes{j},XLabel{j});
                ylabel(Axes{j},YLabel{j});
                title(Axes{j},Title{j});
%                 h = legend('parameter_name','parameter_name',1);
%                 set(h,'Interpreter','none')
              hold on;
            end
        end
        hpop = uicontrol('Style', 'popup',...
            'String', 'continue|pause|stop|restart',...
            'Position', [3,10,120,30]...
            );
        val = get(hpop,'Value');
end
% end
%
% axes('position',[.1  .1  .8  .6])
% mesh(peaks(20));
% axes('position',[.1  .7  .8  .2])
% pcolor([1:10;1:10]);