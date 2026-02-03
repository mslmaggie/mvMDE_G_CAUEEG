%% ---------------- Group mean plots (mvMDE) ----------------
close all;

% Create main figure
figure('Name','Group means ± error', ...
       'Color','w', ...
       'Position',[150 150 1400 600]);

% Store inset axes handles (returned by plotstats)
allInsetHandles = [];

%% ---------------- Subplots: 4 window lengths ----------------

% ---- Window = 10 s, Step = 5 s ----
subplot(2,2,1);
[h1, allHandles] = plotstats( ...
    'mvMDE/entropy_win10_step5');
allInsetHandles(end+1) = h1;

% ---- Window = 40 s, Step = 20 s ----
subplot(2,2,2);
[h2, allHandles] = plotstats( ...
    'mvMDE/entropy_win40_step20');
allInsetHandles(end+1) = h2;

% ---- Window = 90 s, Step = 45 s ----
subplot(2,2,3);
[h3, allHandles] = plotstats( ...
    'mvMDE/entropy_win90_step45');
allInsetHandles(end+1) = h3;

% ---- Window = 240 s, Step = 120 s ----
subplot(2,2,4);
[h4, allHandles] = plotstats( ...
    'mvMDE/entropy_win240_step120');
allInsetHandles(end+1) = h4;

%% ---------------- Ensure inset axes stay on top ----------------
for k = 1:numel(allInsetHandles)
    uistack(allInsetHandles(k), 'top');
end

%% ---------------- Adjust subplot layout ----------------
% Get subplot axes handles
ax1 = subplot(2,2,1);
ax2 = subplot(2,2,2);
ax3 = subplot(2,2,3);
ax4 = subplot(2,2,4);

% Move top row slightly upward for legend space
ax1.Position(2) = 0.63;   % top-left
ax2.Position(2) = 0.63;   % top-right

%% ---------------- Legend ----------------
% Legend entries (groups + significance markers)
groupNames = {'HC','Dementia','MCI', ...
              'ANOVA p_{bonf} < 0.01', ...
              'ANOVA p_{bonf} < 0.001'};

% Keep only valid graphics handles
validIdx   = isgraphics(allHandles);
allHandles = allHandles(validIdx);
groupNames = groupNames(validIdx);

% Create legend
lg = legend(allHandles, groupNames, ...
            'FontSize', 14, ...
            'Box', 'off');

% Manual legend placement
lg.Position = [0.49 0.45 0.08 0.2];

%% ---------------- Save figure ----------------
saveas(gcf, 'mvMDEplot.eps', 'epsc');
