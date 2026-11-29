function plot_revision_comparison(runs,methods,outputFolder,showFigures,saveFigures,rankA,kappa,fontSize,lineWidth)
%PLOT_REVISION_COMPARISON Plot RSE against epochs and elapsed time.
if nargin<4, showFigures=false; end
if nargin<5, saveFigures=true; end
if nargin<6, rankA=[]; kappa=[]; end
if nargin<8, fontSize=15; end
if nargin<9, lineWidth=2.4; end
colors=[0.0000 0.4470 0.7410; 0.8500 0.3250 0.0980; 0.4660 0.6740 0.1880];
light=0.78+0.22*colors; dark=0.48+0.52*colors;
f=figure('Color','w','Visible','off');
ax=axes('Parent',f);
hold(ax,'on'); set(ax,'YScale','log');
handles=plot_multi_epoch_quantiles(ax,runs,colors,light,dark,lineWidth);
styleAxes(ax,handles,methods,'Epochs',rankA,kappa,fontSize);
finishFigure(f,'comparison_epochs',outputFolder,showFigures,saveFigures);

f=figure('Color','w','Visible','off');
ax=axes('Parent',f);
handles=plot_multi_time_quantiles(ax,runs,colors,light,dark,lineWidth);
styleAxes(ax,handles,methods,'Elapsed time (seconds)',rankA,kappa,fontSize);
finishFigure(f,'comparison_time',outputFolder,showFigures,saveFigures);
end

function styleAxes(ax,handles,methods,xLabel,rankA,kappa,fontSize)
set(ax,'YScale','log','FontSize',fontSize);
grid(ax,'on');
box(ax,'on');
xlabel(ax,xLabel,'Interpreter','latex');
ylabel(ax,'RSE','Interpreter','latex');
if ~isempty(rankA)
    title(ax,sprintf('$r=%d,\\ \\kappa=%g$',rankA,kappa),'Interpreter','latex');
end
legend(ax,handles,methods,'Location','best','Interpreter','latex');
end

function finishFigure(f,name,outputFolder,showFigures,saveFigures)
if showFigures
    set(f,'Visible','on'); drawnow;
end
if saveFigures
    savefig(f,fullfile(outputFolder,[name '.fig']));
    set(f,'PaperPositionMode','auto');
    print(f,fullfile(outputFolder,[name '.png']),'-dpng','-r0');
end
if ~showFigures, close(f); end
end
