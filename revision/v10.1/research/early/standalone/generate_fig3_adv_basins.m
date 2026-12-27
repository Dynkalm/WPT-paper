% =========================================================================
% generate_fig_sqp_basins.m
%
% Single-panel figure for the paper:
%   Relative objective gap below MRT for the 28 SQP feasible non-MRT
%   basins, by channel index and initialization family.
%
% INPUT:  sqp_basin_crosssolver_test.csv  (must be in working directory)
% OUTPUT: fig_sqp_basins.pdf / .png
% =========================================================================
clear; clc;
%% -- Load data
T = readtable('sqp_basin_crosssolver_test.csv', 'TextType', 'string');
%% -- Family display config
fam_keys    = ["sobol", "basin_hop", "grad_oppose", ...
               "anti_mrt_perturbed", "anti_mrt"];
fam_labels  = {"Sobol",  "Basin-hop", "Grad-oppose", ...
               "Anti-MRT pert.", "Anti-MRT"};
fam_colors  = [ 0.11  0.62  0.46;
                0.22  0.48  0.85;
                0.72  0.46  0.09;
                0.89  0.29  0.29;
                0.75  0.28  0.16];
fam_markers = {'o', 'd', '^', 's', 's'};
%% -- Figure
fig = figure('Units','centimeters','Position',[2 2 9 7], 'Color','white');
set(fig, 'DefaultAxesFontName',  'Arial', ...
         'DefaultTextFontName',  'Arial', ...
         'DefaultAxesFontSize',  18, ...
         'DefaultTextColor',     'black');
ax = axes(fig);
hold(ax, 'on');
legend_h = gobjects(numel(fam_keys), 1);
for fi = 1:numel(fam_keys)
    mask = T.family == fam_keys(fi);
    rows = T(mask, :);
    if isempty(rows); continue; end
    legend_h(fi) = scatter(ax, rows.channel, rows.rel_gap_from_best * 100, ...
        60, ...
        'Marker',          fam_markers{fi}, ...
        'MarkerFaceColor', fam_colors(fi,:), ...
        'MarkerEdgeColor', 'white', ...
        'LineWidth',       0.7, ...
        'DisplayName',     fam_labels{fi});
end
% MRT reference line
yline(ax, 0, '--', 'Color', 'black', 'LineWidth', 0.8, ...
      'HandleVisibility', 'off');
text(ax, 20.6, 1.8, 'MRT', 'FontSize', 15, ...
     'FontName', 'Arial', 'Color', 'black');
%% -- Axes formatting
xlim(ax, [0.5  21.5]);
ylim(ax, [-4   72]);
xticks(ax, [1 5 10 15 20]);
ax.YAxis.TickLabelFormat = '%g%%';
ax.Color    = 'white';
ax.TickDir  = 'out';
ax.XColor   = 'black';
ax.YColor   = 'black';
ax.FontSize = 18;
box(ax, 'off');
xlabel(ax, 'Channel index',              'FontSize', 20, 'Color', 'black');
ylabel(ax, 'Relative gap below MRT (%)', 'FontSize', 20, 'Color', 'black');
title(ax,  'SQP feasible non-MRT basins', ...
      'FontSize', 20, 'FontWeight', 'bold', 'Color', 'black');
%% -- Legend
valid = isvalid(legend_h) & arrayfun(@(h) ~isempty(h.DisplayName), legend_h);
leg = legend(ax, legend_h(valid), ...
             'Location',  'northwest', ...
             'FontSize',  15, ...
             'Box',       'on', ...
             'Color',     'white', ...
             'EdgeColor', 'black', ...
             'TextColor', 'black');
%% -- Position and export
ax.Position = [0.15  0.14  0.81  0.74];
fig.PaperPositionMode = 'auto';
exportgraphics(fig, 'fig_sqp_basins.pdf', 'ContentType','vector', ...
               'BackgroundColor','white', 'Resolution', 600);
exportgraphics(fig, 'fig_sqp_basins.png', 'BackgroundColor','white', ...
               'Resolution', 300);
fprintf('Saved fig_sqp_basins.pdf and fig_sqp_basins.png\n');