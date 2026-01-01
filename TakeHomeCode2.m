T = readtable("takehomeData.txt");

%What are we looking at...?
f = figure(); tl = tiledlayout(2,2); 
nexttile; 
data = line(T.Biomarker, T.GeneExpression);
set(data, 'LineStyle', 'none', 'Marker', '.');
set(data, 'Marker', 'o', 'MarkerSize', 5, ...
    'MarkerEdgeColor', 'none', 'MarkerFaceColor', [.75 .75 1]);
title = 'Data Visualization';
XLabel = 'Biomarker (b)';
YLabel = 'Gene expression (g)';
prettify(f, gca, title, XLabel, YLabel);

%Hmm. There is at least one outlier to the right; homoscedasticity is
%wildly violated; we obviously expect the data to follow a power law rather
%than an ordinary linear relationship. This suggests we'll ultimately
%use Box-Cox or WLS, of the model 

nexttile; qqplot(T.GeneExpression);
%We notice a convex curvature of the QQ plot, characteristic of right skew.
%We expect now a lambda < 1 in a Box-Cox transformation.

%TODO: Remove outliers (but, uh, how? Which axis do we pick them on, how
%do we assess outlier-ness before correcting for heteroscedasticity? Since
%we'd have to re-fit the Box-Cox afterwards if we removed them then since
%the distribution would change)

%Model 1: Box-Cox transformation 

% A researcher would like to know the relationship between the biomarker value of
% colorectal cancer and a specific gene expression value. For this study, a researcher
% experiments. First, a researcher randomly chooses 189 patients. In data, the first
% column represents a biomarker value, and the second column represents a gene ex-
% pression. A researcher measures biomarker value and a particular gene expression
% value in each patient. Research also would like to predict the biomarker value when
% gene expression is 100 and the gene expression value when the biomarker value is 10.
% As a statistician, you propose two best models in terms of prediction and describe
% why these two models are the best to explain the relationship between two variables.
% You also make an inference in your proposed models and interpret them. Discuss how
% precisely your models can predict future outcome

% So we need a model and a prediction with a confidence interval.


    

function [hTitle, hXLabel, hYLabel] = prettify(f, ax, hTitle, hXLabel, hYLabel)
    set(f, 'CurrentAxes', ax)
    hTitle = title(hTitle);
    hXLabel = xlabel(hXLabel);
    hYLabel = ylabel(hYLabel);

    % Adjust font
    set(ax, 'FontName', 'Helvetica')
    set([hTitle, hXLabel, hYLabel], 'FontName', 'AvantGarde')
%     set([hLegend, gca], 'FontSize', 8)
    set([hXLabel, hYLabel], 'FontSize', 10)
    set(hTitle, 'FontSize', 12, 'FontWeight' , 'bold')
    % Adjust axes properties
    set(gca, 'Box', 'off', 'TickDir', 'out', 'TickLength', [.02 .02], ...
        'XMinorTick', 'on', 'YMinorTick', 'on', 'YGrid', 'on', ...
        'XColor', [.3 .3 .3], 'YColor', [.3 .3 .3], 'YTick', 0:500:2500, ...
        'LineWidth', 1)
end

% % Load data
% load data xfit yfit xdata_m ydata_m ydata_s xVdata yVdata xmodel ymodel ...
%     ymodelL ymodelU c cint
% Create basic plot
% figure
% hold on
%hFit = line(xfit  , yfit);
%hE = errorbar(xdata_m, ydata_m, ydata_s);

%hModel = line(xmodel, ymodel);
%hCI(1) = line(xmodel, ymodelL);
%hCI(2) = line(xmodel, ymodelU);
% Adjust line properties (functional)
% set(hFit, 'Color', [0 0 .5])
% set(hE, 'LineStyle', 'none', 'Marker', '.', 'Color', [.3 .3 .3])
% set(hData, 'LineStyle', 'none', 'Marker', '.')
% set(hModel, 'LineStyle', '--', 'Color', 'r')
% set(hCI(1), 'LineStyle', '-.', 'Color', [0 .5 0])
% set(hCI(2), 'LineStyle', '-.', 'Color', [0 .5 0])
% % Adjust line properties (aesthetics)
% set(hFit, 'LineWidth', 2)
% set(hE, 'LineWidth', 1, 'Marker', 'o', 'MarkerSize', 6, ...
%     'MarkerEdgeColor', [.2 .2 .2], 'MarkerFaceColor' , [.7 .7 .7])
% set(hData, 'Marker', 'o', 'MarkerSize', 5, ...
%     'MarkerEdgeColor', 'none', 'MarkerFaceColor', [.75 .75 1])
% set(hModel, 'LineWidth', 1.5)
% set(hCI(1), 'LineWidth', 1.5)
% set(hCI(2), 'LineWidth', 1.5)
% % Add labels
% hTitle = title('My Publication-Quality Graphics');
% hXLabel = xlabel('Length (m)');
% hYLabel = ylabel('Mass (kg)');
% % Add text
% hText = text(10, 800, ...
%     sprintf('{\\itC = %0.1g \\pm %0.1g (CI)}', c, cint(2)-c));
% % Add legend
% hLegend = legend([hE, hFit, hData, hModel, hCI(1)], ...
%     'Data ({\it\mu} \pm {\it\sigma})', 'Fit (C{\itx}^3)', ...
%     'Validation Data', 'Model (C{\itx}^3)', '95% CI', ...
%     'Location', 'NorthWest');
% % Adjust font
% set(gca, 'FontName', 'Helvetica')
% set([hTitle, hXLabel, hYLabel, hText], 'FontName', 'AvantGarde')
% set([hLegend, gca], 'FontSize', 8)
% set([hXLabel, hYLabel, hText], 'FontSize', 10)
% set(hTitle, 'FontSize', 12, 'FontWeight' , 'bold')
% % Adjust axes properties
% set(gca, 'Box', 'off', 'TickDir', 'out', 'TickLength', [.02 .02], ...
%     'XMinorTick', 'on', 'YMinorTick', 'on', 'YGrid', 'on', ...
%     'XColor', [.3 .3 .3], 'YColor', [.3 .3 .3], 'YTick', 0:500:2500, ...
%     'LineWidth', 1)