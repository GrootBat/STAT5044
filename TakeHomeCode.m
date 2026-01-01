%% EDA

T = readtable("takehomeData.txt");

%What are we looking at...?
f = figure(); tl = tiledlayout(2,1); 
nexttile; data = line(T.Biomarker, T.GeneExpression);
set(data, 'LineStyle', 'none', 'Marker', '.');
set(data, 'Marker', 'o', 'MarkerSize', 5, ...
    'MarkerEdgeColor', 'none', 'MarkerFaceColor', [.75 .75 1]);
title("Data Visualization",'Interpreter','Latex');
xlabel("Biomarker (b)",'Interpreter','Latex');
ylabel("Gene expression (g)",'Interpreter','Latex');

%There is at least one outlier to the right; homoscedasticity is
%wildly violated; we expect the data to follow a power law rather
%than an ordinary linear relationship. This suggests we'll ultimately
%use Box-Cox 

lm = fitlm(T.Biomarker,T.GeneExpression);
nexttile; qqplot(lm.Residuals.Studentized);
title("QQ Plot of Sample Data versus Standard Normal", 'Interpreter','Latex');
xlabel("Standard Normal Quantiles", 'Interpreter','Latex');
ylabel("Quantiles of Input Sample", 'Interpreter','Latex');
exportgraphics(gcf, 'THf1.png', 'Resolution', 400)

%We notice a convex curvature of the QQ plot, characteristic of right skew.
%We expect now a lambda < 1 in a Box-Cox transformation.

[T,P,df] = BreuschPagan(lm, true);
disp(P);

f = figure(); tl = tiledlayout(1,2); 
nexttile; plotResiduals(lm, 'fitted');
title("Residuals $$g - \hat{g}$$",'Interpreter','Latex');
xlabel("Fitted values", 'Interpreter','Latex');
ylabel("Residuals", 'Interpreter', 'Latex');
nexttile; histogram(lm.Residuals.Studentized)
title("Residuals $$g - \hat{g}$$",'Interpreter','Latex');
xlabel("Biomarker (b)", 'Interpreter','Latex');
exportgraphics(gcf, 'THf2.png', 'Resolution', 400)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Model 1: Box-Cox transformation of SLR
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%Remove the pesky outlier
figure()
plotDiagnostics(lm, 'cookd');
title("Case order plot of Cook's distance",'Interpreter','Latex');
xlabel("Row number", 'Interpreter','Latex');
ylabel("Cook's distance", 'Interpreter', 'Latex');
exportgraphics(gcf, 'THf3.png', 'Resolution', 400)

bs = T.Biomarker; gs = T.GeneExpression;
bs(32) = []; gs(32) = [];
lmo = fitlm(bs, gs);

[gs_bc, lambda] = boxcox(gs);
disp(lambda);

f = figure(); tl = tiledlayout(2,1); 
nexttile; data = line(bs, gs_bc);
set(data, 'LineStyle', 'none', 'Marker', '.');
set(data, 'Marker', 'o', 'MarkerSize', 5, ...
    'MarkerEdgeColor', 'none', 'MarkerFaceColor', [.75 .75 1]);
title("Data Visualization",'Interpreter','Latex');
xlabel("Biomarker (b)",'Interpreter','Latex');
ylabel("Gene expression (g)",'Interpreter','Latex');

lmbc = fitlm(bs, gs_bc);
nexttile; qqplot(lmbc.Residuals.Studentized);
title("QQ Plot of Sample Data versus Standard Normal", 'Interpreter','Latex');
xlabel("Standard Normal Quantiles", 'Interpreter','Latex');
ylabel("Quantiles of Input Sample", 'Interpreter','Latex');
exportgraphics(gcf, 'THf4.png', 'Resolution', 400)

%From [1]
[T,P,df] = BreuschPagan(lmbc, true);
disp(P);

figure(); 
data = line(bs, gs_bc);
set(data, 'LineStyle', 'none', 'Marker', '.');
set(data, 'Marker', 'o', 'MarkerSize', 5, ...
    'MarkerEdgeColor', 'none', 'MarkerFaceColor', [.75 .75 1]);
title("Data Visualization",'Interpreter','Latex');
xlabel("Biomarker (b)",'Interpreter','Latex');
ylabel("Gene expression (g)",'Interpreter','Latex');
hold on;
plot(lmbc);
exportgraphics(gcf, 'THf7.png', 'Resolution', 400)

dwtest(lmbc);

invBoxCox = @(y) ((y * lambda + 1) .^ (1 / lambda));
%Predict value at 10
[y10,c10] = predict(lmbc, 10, 'Prediction', 'observation', 'Simultaneous', false);
y10 = invBoxCox(y10)
c10 = invBoxCox(c10)
%Predict value at 100
[y100, c100] = predict(lmbc, 100, 'Prediction', 'observation', 'Simultaneous', false);
y100 = invBoxCox(y100)
c100 = invBoxCox(c100)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Model 2: Box-Cox on a polynomial
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%Is it significant to use a quadratic polynomial?

% Prepare the predictors: include b and b^2
X = [bs, bs.^2];

[gs_bc, lambda] = boxcox(gs);

% Fit the linear model
model = fitlm(X, gs_bc, 'VarNames', {'b', 'b_squared', 'g'});

% Display model summary
disp(model);

% Get p-values for each predictor
p_values = model.Coefficients.pValue;

%No, in fact it *isn't* - so Box-Cox shouldn't provide any added benefit
%here.

%Now try WLS....

%(Following class notes)
% Fit initial OLS model
initialModel = fitlm(bs, gs_bc);
residuals = initialModel.Residuals.Raw;

% Estimate variance as function of predictors
varianceModel = fitlm(bs, abs(residuals));

% Calculate weights as the inverse of the estimated variance
% Predict variance for each observation based on the fitted variance model
estimated_variance = predict(varianceModel, bs);
weights = 1 ./ (estimated_variance .^ 2); % Inverse variance weights

% Fit WLS model using the calculated weights
wlsModel = fitlm(bs, gs_bc, 'Weights', weights);

figure(); 
data = line(bs, gs_bc);
set(data, 'LineStyle', 'none', 'Marker', '.');
set(data, 'Marker', 'o', 'MarkerSize', 5, ...
    'MarkerEdgeColor', 'none', 'MarkerFaceColor', [.75 .75 1]);
title("Data Visualization",'Interpreter','Latex');
xlabel("Biomarker (b)",'Interpreter','Latex');
ylabel("Gene expression (g)",'Interpreter','Latex');
hold on;
plot(wlsModel)

% Display WLS model summary
disp(wlsModel);

exportgraphics(gcf, 'THf8.png', 'Resolution', 400)

figure();
tl = tiledlayout(1,2); 
nexttile; plotResiduals(wlsModel, 'fitted');
title("Residuals $$g - \hat{g}$$",'Interpreter','Latex');
xlabel("Fitted values", 'Interpreter','Latex');
ylabel("Residuals", 'Interpreter', 'Latex');
nexttile; histogram(wlsModel.Residuals.Studentized)
title("Residuals $$g - \hat{g}$$",'Interpreter','Latex');
xlabel("Biomarker (b)", 'Interpreter','Latex');
exportgraphics(gcf, 'THf2.png', 'Resolution', 400)
nexttile; qqplot(wlsModel.Residuals.Studentized);
title("QQ Plot of Residuals versus Standard Normal", 'Interpreter','Latex');
xlabel("Standard Normal Quantiles", 'Interpreter','Latex');
ylabel("Quantiles of Input Sample", 'Interpreter','Latex');
exportgraphics(gcf, 'THf9.png', 'Resolution', 400)



%Martin Magris (2024). Breusch-Pagan test (https://www.mathworks.com/matlabcentral/fileexchange/75340-breusch-pagan-test), MATLAB Central File Exchange. Retrieved November 2, 2024. 

function[T,P,df] = BreuschPagan(z,studentize)
% INPUTS:
% z:            an object of class 'LinearModel' or a (n x p) matrix with the last
%               column corresponding to the dependent (response) variable and the first p-1 columns
%               corresponding to the regressors. Do not include a column of ones for the
%               intercept, this is automatically accounted for.
% studentize:   optional flag (logical). if True the studentized Koenker's statistic is
%               used. If false the statistics from the original Breusch-Pagan test is
%               used.
% OUTPUTS: 
% BP:    test statistics.
% P:     P-value. 
% df:    degrees of freedom of the asymptotic Chi-squared distribution of BP
if nargin == 1
    studentize = true;
end
if isa(z, 'LinearModel')
    
    n  = height(z.Variables);
    df = z.NumPredictors;    
    x = z.Variables{:,z.PredictorNames};
    r = z.Residuals.Raw;
    
else   
    
    x = z(:,1:end-1);
    y = z(:,end);    
    n = numel(y);
    df = size(x,2);    
    lm = fitlm(x,y);
    r = lm.Residuals.Raw;    
    
end
aux = fitlm(x,r.^2);
T = aux.Rsquared.Ordinary*n;
if ~studentize
    lam = (n-1)/n*var(r.^2)/(2*((n-1)/n*var(r)).^2);
    T  = T*lam;
end
P = 1-chi2cdf(abs(T),df);
end