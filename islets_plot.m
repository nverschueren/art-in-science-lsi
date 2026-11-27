close all
clear
%Load data
opts = detectImportOptions("islets.csv", "VariableNamingRule", "preserve");
T = readtable("islets.csv", opts);
T = T(T.("Num Detections") > 0, :);                  % drop islets with 0 detections
betaFrac = T.("Num beta_cell") ./ T.("Num Detections");
area     = T.("Area µm^2");
ncells   = T.("Num Detections");
isT1D    = strcmp(T.Condition, "T1D");

blue   = [31 119 180] / 255;     % Control
orange = [255 127 14] / 255;     % T1D

% marker size (points^2) scaled from number of detections
sz = rescale(sqrt(ncells), 8, 150);

fig = figure("Units", "inches", "Position", [1 1 8 5]);   % figure size (width, height)
ax  = axes(fig); hold(ax, "on");

scatter(ax, area(~isT1D), betaFrac(~isT1D), sz(~isT1D), blue, "filled", ...
        "MarkerFaceAlpha", 0.4, "DisplayName", "Control");
scatter(ax, area(isT1D),  betaFrac(isT1D),  sz(isT1D),  orange, "filled", ...
        "MarkerFaceAlpha", 0.4, "DisplayName", "T1D");

set(ax, "XScale", "log", "Box", "off", "FontSize", 16);   % FontSize controls all text
xlabel(ax, "Area (µm²)");
ylabel(ax, "β-cell fraction");
title(ax, "β-cell fraction vs islet size", "FontWeight", "normal");
legend(ax, "Location", "eastoutside", "Box", "off");

exportgraphics(fig, "islets_matlab.png", "Resolution", 300);
print(fig, "islets_matlab.svg", "-dsvg");               % vector version



%% violin plot (mirrors ggplot2: geom_violin(trim = TRUE, draw_quantiles = c(.25,.5,.75)))
close all

groups = ["Control", "T1D"];
colors = [blue; orange];

fig = figure("Units", "inches", "Position", [1 1 6 5]);
ax  = axes(fig); hold(ax, "on");

% 1) density of each group, evaluated on its own data range (trim = TRUE)
n  = numel(groups);
% This is much easier if you have the statistical toolbox 
q7  = @(x, p) interp1(linspace(0, 1, numel(x)), sort(x(:))', p);        % R's default quantile
kde = @(x, g, bw) mean(exp(-0.5 * ((g - x(:)) / bw).^2), 1) / (bw * sqrt(2*pi));  % Gaussian KDE
yi = cell(1, n);  f = cell(1, n);  y = cell(1, n);
for i = 1:n
    y{i} = betaFrac(string(T.Condition) == groups(i));
    y{i} = y{i}(~isnan(y{i}));
    % R's default bandwidth (bw.nrd0), so the shape matches the ggplot version
    bw = 0.9 * min(std(y{i}), (q7(y{i}, 0.75) - q7(y{i}, 0.25)) / 1.34) * numel(y{i})^(-1/5);
    yi{i} = linspace(min(y{i}), max(y{i}), 200);
    f{i}  = kde(y{i}, yi{i}, bw);
end

% 2) common scale across groups (ggplot's scale = "area"): widest violin = 0.9 wide
halfWidth = 0.45 / max(cellfun(@max, f));

% 3) draw the violins and their quartile lines
for i = 1:n
    w = f{i} * halfWidth;
    fill(ax, [i - w, fliplr(i + w)], [yi{i}, fliplr(yi{i})], colors(i,:), ...
         "EdgeColor", "k", "LineWidth", 0.75);

    q = q7(y{i}, [0.25 0.5 0.75]);
    for k = 1:3
        wq = interp1(yi{i}, w, q(k));              % violin half-width at that height
        plot(ax, [i - wq, i + wq], [q(k) q(k)], "k", "LineWidth", 1);
    end
end

set(ax, "XTick", 1:n, "XTickLabel", groups, "XLim", [0.4 n + 0.6], ...
        "Box", "off", "FontSize", 16);
ylabel(ax, "\beta-cell fraction");

exportgraphics(fig, "islets_violin_matlab.png", "Resolution", 300);
print(fig, "islets_violin_matlab.svg", "-dsvg");        % vector version
