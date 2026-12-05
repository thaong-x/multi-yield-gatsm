% Wolfgang Lemke, Aug 2010
% Modified Leonardo Iania, Aug 2010
% Contribution chart (e.g. for hist decomps)
function ContribChartFull(w,xFull,x,chartType,faceColor)
%INPUT:
%w: T x n, n series with pos and negative elements, elements in each row are
%interpreted as contributions to the sum of the respective row
% xaxis: for the plot
% chartType: 'bars','area'
%OUTPUT:
%wneg, the negative part of w, same dimension as w, pos. elements are replaced by na
%wpos, the pos part of w, neg elements are replaced by NA
% EXAMPLE
% w=randn(100,5);
% x=1:100;
% ContribChart(w,x);

[T,n]=size(w);
wpos=zeros(T,n);
wneg=zeros(T,n);
% now fill wpos and wneg,
% surely this can be done smarter later
% for ii=1:T
%     for jj=1:n
%         if w(ii,jj)>0
%             wpos(ii,jj)=w(ii,jj);
%         else
%             wneg(ii,jj)=w(ii,jj);
%         end
%     end
% end
wpos = w>0;
wneg = 1-wpos;

switch chartType 
    case 'bars'
        bar1 = bar(x,wpos.*w,'stacked'); hold on;
        for j = 1:size(w,2)
            try
                set(bar1(j),'FaceColor',faceColor{j},'EdgeColor','k')
            catch
                set(bar1(j),'FaceColor',faceColor(j,:),'EdgeColor','k')
            end
        end
        bar2 = bar(x,wneg.*w,'stacked'); hold on;
        for j = 1:size(w,2)
            try
                set(bar2(j),'FaceColor',faceColor{j},'EdgeColor','k')
            catch
                set(bar2(j),'FaceColor',faceColor(j,:),'EdgeColor','k')
            end
        end
    case 'area'
        area(x,wneg); hold on;
        area(x,wpos); hold on;
    otherwise
end

plot(x,sum(w,2),'MarkerFaceColor',[0 0 0],'MarkerEdgeColor',[1 1 1],...
    'MarkerSize',4,...
    'Marker','o',...
    'LineStyle','--',...
    'Color',[0 0 0]); hold on;
plot(x,sum(xFull,2),'MarkerFaceColor',[1 0 0],'MarkerEdgeColor',[1 1 1],...
    'MarkerSize',4,...
    'Marker','x',...
    'LineStyle','-',...
    'Color',[0 0 0]); hold on;

axis tight
grid on

  



