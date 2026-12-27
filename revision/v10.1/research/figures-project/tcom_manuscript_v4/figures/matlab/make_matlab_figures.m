function make_matlab_figures()
% MAKE_MATLAB_FIGURES  Generates Figs. 2-7 for the IEEE TCOM manuscript using
% authentic MATLAB R2025b Light Print Theme (Times New Roman, classic MATLAB
% color order, crisp black boxed axes, subtle dotted grids, white legends,
% zero pastel callout cards) directly from verified CSV/JSON files in figures/data/.

    thisFile = mfilename('fullpath');
    matlabDir = fileparts(thisFile);
    figDir = fileparts(matlabDir);
    dataDir = fullfile(figDir, 'data');

    % Classic MATLAB R2014b+ default scientific color order
    C.blue   = [0.0000, 0.4470, 0.7410];
    C.orange = [0.8500, 0.3250, 0.0980];
    C.gold   = [0.9290, 0.6940, 0.1250];
    C.purple = [0.4940, 0.1840, 0.5560];
    C.green  = [0.4660, 0.6740, 0.1880];
    C.maroon = [0.6350, 0.0780, 0.1840];
    C.gray   = [0.45, 0.45, 0.45];
    C.lgray  = [0.86, 0.86, 0.86];

    set(0, 'DefaultFigureColor', 'w');
    set(0, 'DefaultAxesFontName', 'Times New Roman');
    set(0, 'DefaultTextFontName', 'Times New Roman');
    set(0, 'DefaultAxesFontSize', 8);
    set(0, 'DefaultTextFontSize', 8);

    make_fig2(dataDir, figDir, C);
    make_fig3(dataDir, figDir, C);
    make_fig4(dataDir, figDir, C);
    make_fig5(dataDir, figDir, C);
    make_fig6(dataDir, figDir, C);
    make_fig7(dataDir, figDir, C);

    fprintf('ALL 6 MATLAB FIGURES (Figs. 2-7) GENERATED SUCCESSFULLY.\n');
end

function fig = new_ieee_fig(W, H)
    fig = figure('Units', 'inches', 'Position', [1, 1, W, H], 'Visible', 'off', 'Color', 'w');
    % Force MATLAB R2025b light print theme (prevents dark-mode gray axes & black legends!)
    try
        theme(fig, 'light');
    catch
    end
end

function style_ax(ax)
    set(ax, ...
        'FontName', 'Times New Roman', ...
        'FontSize', 8, ...
        'LineWidth', 0.75, ...
        'Box', 'on', ...
        'TickDir', 'in', ...
        'XColor', 'k', ...
        'YColor', 'k', ...
        'XGrid', 'on', 'YGrid', 'on', ...
        'GridLineStyle', ':', ...
        'GridColor', [0.35, 0.35, 0.35], ...
        'GridAlpha', 0.25, ...
        'Color', 'w');
end

function style_leg(lg)
    set(lg, 'Color', 'w', 'TextColor', 'k', 'EdgeColor', [0.25, 0.25, 0.25], 'LineWidth', 0.55);
end

function save_ieee_fig(fig, figDir, baseName)
    pdfPath = fullfile(figDir, [baseName '.pdf']);
    pngPath = fullfile(figDir, [baseName '.png']);
    exportgraphics(fig, pdfPath, 'ContentType', 'vector', 'BackgroundColor', 'white');
    exportgraphics(fig, pngPath, 'Resolution', 300, 'BackgroundColor', 'white');
    close(fig);
    fprintf('Exported %s (.pdf vector + .png 300 DPI)\n', baseName);
end

% =========================================================================
% FIG. 2: Profile B Physical Peak-vs.-Energy Trade-Off (7.16 x 3.25 in)
% =========================================================================
function make_fig2(dataDir, figDir, C)
    spec = readtable(fullfile(dataDir, 'fig2_spectra.csv'));
    env  = readtable(fullfile(dataDir, 'fig2_envelopes.csv'));
    meta = jsondecode(fileread(fullfile(dataDir, 'fig2_meta.json')));

    fig = new_ieee_fig(7.16, 3.25);
    tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

    colTitles = { ...
        sprintf('(a) Strongest tone ($e_0$): $P_{\\mathrm{dc}} = %.2f\\ \\mathrm{nW}$', meta.x1tone.Pdc_nW), ...
        sprintf('(b) MRT-started: $P_{\\mathrm{dc}} = %.2f\\ \\mathrm{nW}$', meta.MRT.Pdc_nW), ...
        sprintf('(c) Pair-started (4-tone): $P_{\\mathrm{dc}} = %.2f\\ \\mathrm{nW}$', meta.Pair.Pdc_nW)};

    specCols   = {spec.p_1tone_pct, spec.p_mrt_pct, spec.p_pair_pct};
    envCols    = {env.env_1tone_mV, env.env_mrt_mV, env.env_pair_mV};
    barColors  = {C.gray, C.blue, C.orange};
    lineColors = {C.gray, C.blue, C.orange};

    envNotes = { ...
        sprintf('$P_{\\mathrm{in}} = %.2f\\ \\mathrm{dBm}$ (100\\%%)\n$V_{\\mathrm{pk}} = %.1f\\ \\mathrm{mV}$', meta.x1tone.Pin_dBm, meta.x1tone.Vpk_mV), ...
        sprintf('$P_{\\mathrm{in}} = %.2f\\ \\mathrm{dBm}$ (%.1f\\%%)\n$V_{\\mathrm{pk}} = %.1f\\ \\mathrm{mV}$', meta.MRT.Pin_dBm, meta.MRT.Pin_pct, meta.MRT.Vpk_mV), ...
        sprintf('$P_{\\mathrm{in}} = %.2f\\ \\mathrm{dBm}$ (100\\%%)\n$V_{\\mathrm{pk}} = %.1f\\ \\mathrm{mV}$', meta.Pair.Pin_dBm, meta.Pair.Vpk_mV)};

    % Top row: Tone power spectra
    for k = 1:3
        ax = nexttile(tl, k);
        bar(ax, spec.j, specCols{k}, 0.58, 'FaceColor', barColors{k}, 'EdgeColor', 'k', 'LineWidth', 0.45);
        style_ax(ax);
        xlim(ax, [-0.8, 15.8]);
        ylim(ax, [0, 108]);
        xticks(ax, [0, 5, 10, 15]);
        yticks(ax, [0, 50, 100]);
        xlabel(ax, 'Tone offset $j$', 'Interpreter', 'latex', 'FontSize', 8.5, 'Color', 'k');
        if k == 1
            ylabel(ax, 'Tone power $u_j^2$ (\%)', 'Interpreter', 'latex', 'FontSize', 8.5, 'Color', 'k');
        else
            yticklabels(ax, {});
        end
        title(ax, colTitles{k}, 'Interpreter', 'latex', 'FontSize', 8.2, 'FontWeight', 'normal', 'Color', 'k');
    end

    % Bottom row: RF input voltage envelopes
    for k = 1:3
        ax = nexttile(tl, 3 + k);
        plot(ax, env.t_us, envCols{k}, '-', 'Color', lineColors{k}, 'LineWidth', 1.25);
        hold(ax, 'on');
        [vpk, idxPk] = max(envCols{k});
        if k == 2
            plot(ax, env.t_us(idxPk), vpk, 'o', 'Color', lineColors{k}, ...
                'MarkerFaceColor', lineColors{k}, 'MarkerSize', 3.6);
        elseif k == 3
            % Mark all 5 equal periodic peaks of the 4-tone waveform
            yEnv = envCols{k};
            isLocMax = [false; (yEnv(2:end-1) >= yEnv(1:end-2)) & (yEnv(2:end-1) > yEnv(3:end)); false];
            idxAllPk = find(isLocMax & (yEnv >= vpk - 0.5));
            plot(ax, env.t_us(idxAllPk), yEnv(idxAllPk), 'o', 'Color', lineColors{k}, ...
                'MarkerFaceColor', lineColors{k}, 'MarkerSize', 3.4);
        end
        style_ax(ax);
        xlim(ax, [0, 1.6]);
        ylim(ax, [0, 182]);
        xticks(ax, [0, 0.4, 0.8, 1.2, 1.6]);
        yticks(ax, [0, 50, 100, 150]);
        xlabel(ax, 'Time within period ($\mu$s)', 'Interpreter', 'latex', 'FontSize', 8.5, 'Color', 'k');
        if k == 1
            ylabel(ax, 'RF envelope $|v_{\mathrm{in}}(\tau)|$ (mV)', 'Interpreter', 'latex', 'FontSize', 8.5, 'Color', 'k');
        else
            yticklabels(ax, {});
        end
        % Transparent label cleanly above the envelope in top-left open space (zero peak occlusion!)
        text(ax, 0.04, 175, envNotes{k}, 'Interpreter', 'latex', 'FontSize', 7.3, 'Color', 'k', ...
            'VerticalAlignment', 'top', 'HorizontalAlignment', 'left');
    end

    save_ieee_fig(fig, figDir, 'fig2_peak_energy_tradeoff');
end

% =========================================================================
% FIG. 3: Operating-Regime Map Across 7 Analytical Channels (7.16 x 2.75 in)
% =========================================================================
function make_fig3(dataDir, figDir, C)
    reg = jsondecode(fileread(fullfile(dataDir, 'fig3_regimes.json')));
    n = numel(reg);

    fig = new_ieee_fig(7.16, 2.75);
    ax = axes(fig, 'Position', [0.175, 0.165, 0.800, 0.680]);
    hold(ax, 'on');

    h1 = patch(ax, NaN, NaN, C.blue,   'EdgeColor', 'none');
    h2 = patch(ax, NaN, NaN, C.maroon, 'EdgeColor', 'none');
    h3 = plot(ax,  NaN, NaN, '|', 'Color', C.orange, 'LineWidth', 1.8, 'MarkerSize', 7);
    h4 = patch(ax, NaN, NaN, C.green,  'EdgeColor', 'none');
    h5 = patch(ax, NaN, NaN, C.lgray,  'EdgeColor', 'none');

    yLabels = cell(n, 1);
    stripH = 0.24;
    gapH   = 0.035;

    for i = 1:n
        r = reg(i);
        y0 = n - i + 1;
        yLabels{y0} = strrep(r.name, '<->', '$\leftrightarrow$');

        pHi = r.p_hi_dBm;
        yUpBot = y0 + gapH;
        yUpTop = y0 + gapH + stripH;
        yLoBot = y0 - gapH - stripH;
        yLoTop = y0 - gapH;

        patch(ax, [-20, pHi, pHi, -20], [yUpBot, yUpBot, yUpTop, yUpTop], C.lgray, 'EdgeColor', 'none');
        patch(ax, [-20, pHi, pHi, -20], [yLoBot, yLoBot, yLoTop, yLoTop], C.lgray, 'EdgeColor', 'none');

        if ~isempty(r.p_series_dBm) && ~isnan(r.p_series_dBm)
            xEnd = min(r.p_series_dBm, pHi);
            if xEnd > -20
                patch(ax, [-20, xEnd, xEnd, -20], [yUpBot, yUpBot, yUpTop, yUpTop], C.blue, 'EdgeColor', 'none');
            end
        end

        hasPg  = ~isempty(r.p_g_dBm)   && ~isnan(r.p_g_dBm);
        hasLoc = ~isempty(r.p_loc_dBm) && ~isnan(r.p_loc_dBm) && r.p_loc_dBm <= pHi;
        if hasPg && hasLoc
            if (r.p_loc_dBm - r.p_g_dBm) > 0.05
                patch(ax, [r.p_g_dBm, r.p_loc_dBm, r.p_loc_dBm, r.p_g_dBm], ...
                    [yUpBot, yUpBot, yUpTop, yUpTop], C.maroon, 'EdgeColor', 'none');
                text(ax, r.p_loc_dBm + 0.25, (yUpBot + yUpTop)/2, ...
                    sprintf('%.2f dB', r.p_loc_dBm - r.p_g_dBm), ...
                    'FontSize', 7.1, 'Color', C.maroon, 'VerticalAlignment', 'middle');
            else
                plot(ax, [r.p_loc_dBm, r.p_loc_dBm], [yUpBot - 0.03, yUpTop + 0.03], ...
                    '-', 'Color', C.orange, 'LineWidth', 1.6);
                text(ax, r.p_loc_dBm + 0.25, (yUpBot + yUpTop)/2, ...
                    sprintf('$p_{\\mathrm{loc}} = %.2f$', r.p_loc_dBm), ...
                    'Interpreter', 'latex', 'FontSize', 7.1, 'Color', C.orange, 'VerticalAlignment', 'middle');
            end
        end

        if ~isempty(r.p_prop2_appB_dBm) && ~isnan(r.p_prop2_appB_dBm)
            xStart = max(r.p_prop2_appB_dBm, -20);
            if xStart < pHi
                patch(ax, [xStart, pHi, pHi, xStart], [yLoBot, yLoBot, yLoTop, yLoTop], C.green, 'EdgeColor', 'none');
            end
        end

        if pHi < 0
            plot(ax, [pHi, pHi], [yLoBot - 0.04, yUpTop + 0.04], '-k', 'LineWidth', 1.0);
            text(ax, pHi + 0.18, y0, sprintf('1 V\n(%.2f)', pHi), ...
                'FontSize', 6.8, 'Color', 'k', 'VerticalAlignment', 'middle');
        end

        if i < n
            plot(ax, [-20, 0], [y0 - 0.5, y0 - 0.5], '-', 'Color', [0.88, 0.88, 0.88], 'LineWidth', 0.45);
        end
    end

    style_ax(ax);
    set(ax, 'YGrid', 'off');
    xlim(ax, [-20, 0]);
    ylim(ax, [0.45, n + 0.55]);
    xticks(ax, [-20, -15, -10, -5, 0]);
    yticks(ax, 1:n);
    set(ax, 'YTickLabel', yLabels, 'TickLabelInterpreter', 'latex');
    xlabel(ax, 'Maximum attainable average RF input $p_{\max}$ (dBm)', 'Interpreter', 'latex', 'FontSize', 8.5, 'Color', 'k');

    lg = legend(ax, [h1, h2, h3, h4, h5], ...
        {'Single-tone optimal', 'Stable inferior $e_i$', 'Local exit $p_{\mathrm{loc}}$', ...
         'Both starts global (Prop. 2)', 'Unresolved'}, ...
        'Interpreter', 'latex', 'Orientation', 'horizontal', 'Location', 'northoutside', ...
        'FontSize', 7.3, 'Box', 'on');
    style_leg(lg);
    lg.Position(2) = 0.880;

    save_ieee_fig(fig, figDir, 'fig3_operating_regimes');
end

% =========================================================================
% FIG. 4: Triplet Subcritical Bifurcation & 1D Barriers (7.16 x 2.95 in)
% =========================================================================
function make_fig4(dataDir, figDir, C)
    bif  = readtable(fullfile(dataDir, 'fig4a_triplet_bifurcation.csv'));
    b15  = readtable(fullfile(dataDir, 'fig4b_triplet_barrier_1595.csv'));
    b17  = readtable(fullfile(dataDir, 'fig4b_triplet_barrier_1700.csv'));
    meta = jsondecode(fileread(fullfile(dataDir, 'fig4_meta.json')));

    fig = new_ieee_fig(7.16, 2.95);

    % Left panel (a): Subcritical bifurcation with top p_max axis
    axA = axes(fig, 'Position', [0.080, 0.165, 0.415, 0.665]);
    hold(axA, 'on');

    xline(axA, meta.x_SN,  ':',  'Color', C.gray,   'LineWidth', 0.85);
    xline(axA, meta.x_g,   '--', 'Color', C.blue,   'LineWidth', 0.85);
    xline(axA, meta.x_loc, '--', 'Color', C.maroon, 'LineWidth', 0.85);

    hGlob = plot(axA, bif.x, bif.pct_global_1t, '-', 'Color', C.blue, 'LineWidth', 1.45);
    plot(axA, bif.x, bif.pct_global_mt, '-', 'Color', C.blue, 'LineWidth', 1.45, 'HandleVisibility', 'off');
    hLoc  = plot(axA, bif.x, bif.pct_local_1t, '-', 'Color', C.maroon, 'LineWidth', 1.45);
    hInf  = plot(axA, bif.x, bif.pct_inf_mt, '-', 'Color', C.orange, 'LineWidth', 1.35);
    hSad  = plot(axA, bif.x, bif.pct_saddle, '--', 'Color', [0.35, 0.35, 0.35], 'LineWidth', 1.05);
    plot(axA, bif.x, bif.pct_unstab_1t, ':', 'Color', [0.45, 0.45, 0.45], 'LineWidth', 1.0, 'HandleVisibility', 'off');

    % Key bifurcation markers
    plot(axA, meta.x_SN, meta.pct_SN, 'o', 'Color', C.orange, 'MarkerFaceColor', C.orange, 'MarkerSize', 3.8, 'HandleVisibility', 'off');
    plot(axA, meta.x_g, meta.pct_g, 's', 'Color', C.blue, 'MarkerFaceColor', C.blue, 'MarkerSize', 3.8, 'HandleVisibility', 'off');
    plot(axA, meta.x_loc, 0, 'o', 'Color', C.maroon, 'MarkerFaceColor', 'w', 'MarkerSize', 4.2, 'LineWidth', 1.0, 'HandleVisibility', 'off');

    % Crisp vertical jump indicator (no quiver aspect-ratio distortion!)
    plot(axA, [meta.x_g, meta.x_g], [0.5, meta.pct_g - 0.8], '-', 'Color', C.blue, 'LineWidth', 1.0, 'HandleVisibility', 'off');
    plot(axA, meta.x_g, meta.pct_g - 1.1, '^', 'Color', C.blue, 'MarkerFaceColor', C.blue, 'MarkerSize', 4.0, 'HandleVisibility', 'off');
    text(axA, meta.x_g + 0.004, 7.6, '13.02\%', 'Interpreter', 'latex', 'FontSize', 7.3, 'Color', C.blue);

    % Unobstructed labels for x_SN, x_g, x_loc cleanly near top
    text(axA, meta.x_SN - 0.003, 29.8, '$x_{\mathrm{SN}}$', 'Interpreter', 'latex', 'FontSize', 7.3, ...
        'HorizontalAlignment', 'right', 'Color', C.gray);
    text(axA, meta.x_g + 0.003, 29.8, '$x_g$', 'Interpreter', 'latex', 'FontSize', 7.3, ...
        'HorizontalAlignment', 'left', 'Color', C.blue);
    text(axA, meta.x_loc + 0.003, 29.8, '$x_{\mathrm{loc}}$', 'Interpreter', 'latex', 'FontSize', 7.3, ...
        'HorizontalAlignment', 'left', 'Color', C.maroon);
    text(axA, 0.5*(meta.x_g + meta.x_loc), 2.3, '0.644 dB', 'FontSize', 7.1, ...
        'HorizontalAlignment', 'center', 'Color', C.maroon);

    style_ax(axA);
    xlim(axA, [1.56, 1.76]);
    ylim(axA, [-1.2, 32.5]);
    xticks(axA, [1.56, 1.60, 1.64, 1.68, 1.72, 1.76]);
    yticks(axA, [0, 10, 20, 30]);
    xlabel(axA, 'Strongest-tone drive $x$', 'Interpreter', 'latex', 'FontSize', 8.5, 'Color', 'k');
    ylabel(axA, 'Power off strongest tone (\%)', 'Interpreter', 'latex', 'FontSize', 8.5, 'Color', 'k');

    % Clean white boxed legend in the wide-open middle-right space (zero overlaps!)
    lg4 = legend(axA, [hGlob, hLoc, hInf, hSad], ...
        {'Global max', 'Local max ($e_1$)', 'Local max (MT)', 'Saddle'}, ...
        'Interpreter', 'latex', 'FontSize', 6.9, 'Box', 'on');
    style_leg(lg4);
    set(lg4, 'Position', [0.278, 0.295, 0.140, 0.195]);

    % Linked top secondary axis for p_max (dBm)
    axTop = axes(fig, 'Position', axA.Position, 'XAxisLocation', 'top', 'YAxisLocation', 'right', ...
        'Color', 'none', 'XColor', 'k', 'YColor', 'k', 'YTick', [], 'Box', 'off', ...
        'FontName', 'Times New Roman', 'FontSize', 7.8, 'LineWidth', 0.75);
    xlim(axTop, [1.56, 1.76]);
    xTicksTop = [1.56, 1.60, 1.64, 1.68, 1.72, 1.76];
    [ux4, ia4] = unique(bif.x);
    pTicksTop = interp1(ux4, bif.p_max_dBm(ia4), xTicksTop, 'linear', 'extrap');
    xticks(axTop, xTicksTop);
    xticklabels(axTop, arrayfun(@(v) sprintf('%.2f', v), pTicksTop, 'UniformOutput', false));
    xlabel(axTop, '(a) Subcritical bifurcation on Triplet --- $p_{\max}$ (dBm)', 'Interpreter', 'latex', 'FontSize', 8.2, 'Color', 'k');

    % Right top (b1): 1D barrier at x = 1.595 (-17.27 dBm)
    axB1 = axes(fig, 'Position', [0.605, 0.545, 0.370, 0.315]);
    hold(axB1, 'on');
    plot(axB1, b15.t, b15.Pdc_nW, '-', 'Color', C.blue, 'LineWidth', 1.3);
    plot(axB1, 0, meta.barriers.x1595.e1_nW, 'o', 'Color', C.blue, 'MarkerFaceColor', C.blue, 'MarkerSize', 3.8);
    plot(axB1, 1, meta.barriers.x1595.mt_nW, 's', 'Color', C.orange, 'MarkerFaceColor', C.orange, 'MarkerSize', 3.8);
    plot(axB1, meta.barriers.x1595.min_t, meta.barriers.x1595.min_nW, 'v', 'Color', C.maroon, 'MarkerFaceColor', 'w', 'MarkerSize', 3.8);
    style_ax(axB1);
    xlim(axB1, [-0.03, 1.03]);
    ylim(axB1, [10.1475, 10.1578]);
    xticks(axB1, [0, 0.25, 0.5, 0.75, 1]);
    xticklabels(axB1, {});
    yticks(axB1, [10.148, 10.152, 10.156]);
    ylabel(axB1, 'DC (nW)', 'FontSize', 8.2, 'Color', 'k');
    title(axB1, '(b) 1D barriers: $x = 1.595$ ($-17.27$ dBm)', 'Interpreter', 'latex', 'FontSize', 8.2, 'FontWeight', 'normal', 'Color', 'k');
    text(axB1, 0.14, 10.1560, '$e_1$: 10.156 nW', 'Interpreter', 'latex', 'FontSize', 7.1, 'Color', C.blue);
    text(axB1, 0.96, 10.1520, 'MT: 10.150 ($-0.055\%$)', 'Interpreter', 'latex', 'FontSize', 7.0, ...
        'HorizontalAlignment', 'right', 'Color', C.orange);

    % Right bottom (b2): 1D barrier at x = 1.700 (-16.71 dBm)
    axB2 = axes(fig, 'Position', [0.605, 0.165, 0.370, 0.315]);
    hold(axB2, 'on');
    plot(axB2, b17.t, b17.Pdc_nW, '-', 'Color', C.blue, 'LineWidth', 1.3);
    yline(axB2, meta.barriers.x1700.e1_nW, '--', 'Color', C.maroon, 'LineWidth', 0.75);
    plot(axB2, 0, meta.barriers.x1700.e1_nW, 'o', 'Color', C.maroon, 'MarkerFaceColor', C.maroon, 'MarkerSize', 3.8);
    plot(axB2, 1, meta.barriers.x1700.mt_nW, 's', 'Color', C.blue, 'MarkerFaceColor', C.blue, 'MarkerSize', 3.8);
    style_ax(axB2);
    xlim(axB2, [-0.03, 1.03]);
    ylim(axB2, [13.162, 13.352]);
    xticks(axB2, [0, 0.25, 0.5, 0.75, 1]);
    xticklabels(axB2, {'0 ($e_1$)', '0.25', '0.50', '0.75', '1 (MT)'});
    set(axB2, 'TickLabelInterpreter', 'latex');
    yticks(axB2, [13.18, 13.25, 13.33]);
    xlabel(axB2, 'Fraction along spherical path $t$', 'Interpreter', 'latex', 'FontSize', 8.3, 'Color', 'k');
    ylabel(axB2, 'DC (nW)', 'FontSize', 8.2, 'Color', 'k');
    title(axB2, '$x = 1.700$ ($-16.71$ dBm)', 'Interpreter', 'latex', 'FontSize', 8.0, 'FontWeight', 'normal', 'Color', 'k');
    text(axB2, 0.04, 13.320, 'Global MT: 13.330 nW', 'Interpreter', 'latex', 'FontSize', 7.0, 'Color', C.blue);
    text(axB2, 0.96, 13.200, 'Local $e_1$: 13.178 nW ($-1.143\%$)', 'Interpreter', 'latex', 'FontSize', 7.0, ...
        'HorizontalAlignment', 'right', 'Color', C.maroon);

    save_ieee_fig(fig, figDir, 'fig4_triplet_bifurcation');
end

% =========================================================================
% FIG. 5: Profile B Power-Driven Ranking Reversal & Barriers (7.16 x 2.95 in)
% =========================================================================
function make_fig5(dataDir, figDir, C)
    rev  = readtable(fullfile(dataDir, 'fig5a_profileB_reversal.csv'));
    b20  = readtable(fullfile(dataDir, 'fig5b_profileB_barrier_20.csv'));
    b21  = readtable(fullfile(dataDir, 'fig5b_profileB_barrier_21.csv'));
    meta = jsondecode(fileread(fullfile(dataDir, 'fig5_meta.json')));

    fig = new_ieee_fig(7.16, 2.95);

    % Left panel (a): Ranking reversal curve
    axA = axes(fig, 'Position', [0.085, 0.165, 0.410, 0.665]);
    hold(axA, 'on');
    yline(axA, 0, '--', 'Color', C.gray, 'LineWidth', 0.85);
    plot(axA, rev.x, rev.pair_adv_pct, '-', 'Color', C.blue, 'LineWidth', 1.45);

    plot(axA, 2.0, meta.x20_adv_pct, 'o', 'Color', C.orange, 'MarkerFaceColor', C.orange, 'MarkerSize', 4.2);
    plot(axA, meta.x_cross, 0, 'kd', 'MarkerFaceColor', 'k', 'MarkerSize', 3.8);
    plot(axA, 2.1, meta.x21_adv_pct, 's', 'Color', C.blue, 'MarkerFaceColor', C.blue, 'MarkerSize', 4.2);

    text(axA, 2.005, 1.50, 'Pair wins: $+1.22\%$', 'Interpreter', 'latex', 'FontSize', 7.3, 'Color', C.orange);
    text(axA, meta.x_cross + 0.006, 0.26, sprintf('$x = %.3f$', meta.x_cross), 'Interpreter', 'latex', 'FontSize', 7.3, 'Color', 'k');
    text(axA, 2.094, -2.35, 'MRT wins: $-2.28\%$', 'Interpreter', 'latex', 'FontSize', 7.3, ...
        'HorizontalAlignment', 'right', 'Color', C.blue);

    style_ax(axA);
    xlim(axA, [1.96, 2.106]);
    ylim(axA, [-2.75, 2.05]);
    xticks(axA, [1.96, 1.98, 2.00, 2.02, 2.04, 2.06, 2.08, 2.10]);
    yticks(axA, [-2, -1, 0, 1, 2]);
    xlabel(axA, 'Strongest-tone drive $x$', 'Interpreter', 'latex', 'FontSize', 8.5, 'Color', 'k');
    ylabel(axA, 'Pair advantage $100(1 - P_{\mathrm{M}}/P_{\mathrm{pair}})$ (\%)', 'Interpreter', 'latex', 'FontSize', 8.1, 'Color', 'k');

    axTop = axes(fig, 'Position', axA.Position, 'XAxisLocation', 'top', 'YAxisLocation', 'right', ...
        'Color', 'none', 'XColor', 'k', 'YColor', 'k', 'YTick', [], 'Box', 'off', ...
        'FontName', 'Times New Roman', 'FontSize', 7.8, 'LineWidth', 0.75);
    xlim(axTop, [1.96, 2.106]);
    xTicksTop = [1.96, 2.00, 2.04, 2.08];
    [ux5, ia5] = unique(rev.x);
    pTicksTop = interp1(ux5, rev.p_max_dBm(ia5), xTicksTop, 'linear', 'extrap');
    xticks(axTop, xTicksTop);
    xticklabels(axTop, arrayfun(@(v) sprintf('%.2f', v), pTicksTop, 'UniformOutput', false));
    xlabel(axTop, '(a) Profile B reversal (0.424 dB) --- $p_{\max}$ (dBm)', 'Interpreter', 'latex', 'FontSize', 8.2, 'Color', 'k');

    % Right top (b1): x = 2.0 (-15.303 dBm)
    axB1 = axes(fig, 'Position', [0.605, 0.545, 0.370, 0.315]);
    hold(axB1, 'on');
    plot(axB1, b20.t, b20.Pdc_nW, '-', 'Color', C.blue, 'LineWidth', 1.3);
    plot(axB1, 0, meta.barriers.x20.mrt_nW, 's', 'Color', C.blue, 'MarkerFaceColor', C.blue, 'MarkerSize', 3.8);
    plot(axB1, 1, meta.barriers.x20.pair_nW, 'o', 'Color', C.orange, 'MarkerFaceColor', C.orange, 'MarkerSize', 3.8);
    plot(axB1, meta.barriers.x20.min_t, meta.barriers.x20.min_nW, 'v', 'Color', C.maroon, 'MarkerFaceColor', 'w', 'MarkerSize', 3.8);
    style_ax(axB1);
    xlim(axB1, [-0.03, 1.03]);
    ylim(axB1, [52.30, 53.20]);
    xticks(axB1, [0, 0.25, 0.5, 0.75, 1]);
    xticklabels(axB1, {});
    yticks(axB1, [52.4, 52.7, 53.0]);
    ylabel(axB1, 'DC (nW)', 'FontSize', 8.2, 'Color', 'k');
    title(axB1, '(b) 1D barriers: $x = 2.0$ ($-15.303$ dBm)', 'Interpreter', 'latex', 'FontSize', 8.2, 'FontWeight', 'normal', 'Color', 'k');
    text(axB1, 0.04, 52.95, 'MRT: 52.41 nW', 'FontSize', 7.1, 'Color', C.blue);
    text(axB1, 0.96, 52.52, 'Pair: 53.06 nW (wins)', 'FontSize', 7.1, 'HorizontalAlignment', 'right', 'Color', C.orange);
    text(axB1, 0.20, 52.62, 'dip: 52.39', 'FontSize', 6.9, 'HorizontalAlignment', 'center', 'Color', C.maroon);

    % Right bottom (b2): x = 2.1 (-14.879 dBm)
    axB2 = axes(fig, 'Position', [0.605, 0.165, 0.370, 0.315]);
    hold(axB2, 'on');
    plot(axB2, b21.t, b21.Pdc_nW, '-', 'Color', C.blue, 'LineWidth', 1.3);
    plot(axB2, 0, meta.barriers.x21.mrt_nW, 's', 'Color', C.blue, 'MarkerFaceColor', C.blue, 'MarkerSize', 3.8);
    plot(axB2, 1, meta.barriers.x21.pair_nW, 'o', 'Color', C.orange, 'MarkerFaceColor', C.orange, 'MarkerSize', 3.8);
    plot(axB2, meta.barriers.x21.min_t, meta.barriers.x21.min_nW, 'v', 'Color', C.maroon, 'MarkerFaceColor', 'w', 'MarkerSize', 3.8);
    style_ax(axB2);
    xlim(axB2, [-0.03, 1.03]);
    ylim(axB2, [67.85, 70.38]);
    xticks(axB2, [0, 0.25, 0.5, 0.75, 1]);
    xticklabels(axB2, {'0 (MRT)', '0.25', '0.50', '0.75', '1 (Pair)'});
    yticks(axB2, [68, 69, 70]);
    xlabel(axB2, 'Fraction along spherical path $t$', 'Interpreter', 'latex', 'FontSize', 8.3, 'Color', 'k');
    ylabel(axB2, 'DC (nW)', 'FontSize', 8.2, 'Color', 'k');
    title(axB2, '$x = 2.1$ ($-14.879$ dBm)', 'Interpreter', 'latex', 'FontSize', 8.0, 'FontWeight', 'normal', 'Color', 'k');
    text(axB2, 0.26, 69.92, 'MRT: 70.01 nW (wins)', 'FontSize', 7.1, 'Color', C.blue);
    text(axB2, 0.96, 69.18, 'Pair: 68.45 nW', 'FontSize', 7.1, 'HorizontalAlignment', 'right', 'Color', C.orange);
    text(axB2, 0.66, 68.58, 'dip: 68.16', 'FontSize', 6.9, 'HorizontalAlignment', 'center', 'Color', C.maroon);

    save_ieee_fig(fig, figDir, 'fig5_profileB_reversal');
end

% =========================================================================
% FIG. 6: Escalated Recovery Cascade & 7-Path Limit (7.16 x 2.75 in)
% =========================================================================
function make_fig6(dataDir, figDir, C)
    g7   = readtable(fullfile(dataDir, 'fig6b_7path_gains.csv'));
    meta = jsondecode(fileread(fullfile(dataDir, 'fig6_meta.json')));

    fig = new_ieee_fig(7.16, 2.75);

    % Panel (a): Horizontal bar chart of worst shortfall across 9,696-pt sweep
    axA = axes(fig, 'Position', [0.165, 0.225, 0.340, 0.675]);
    hold(axA, 'on');

    vals   = [0.02, 0.352, 1.635, 3.067, 5.642];
    yNames = {'+ Full pair restart', '+ Up to 8 steps', '+ Best 2-tone split', '+ Strongest tone', 'MRT start'};
    bCols  = {C.blue, C.blue, C.gold, C.orange, C.maroon};
    badges = { ...
        '$<10^{-8}\%$ (0 misses; 295 $\mu$s$^\dagger$)', ...
        '0.35\% (0 misses; 170 $\mu$s$^\dagger$)', ...
        '1.64\% (2 misses)', ...
        '3.07\% (8 misses)', ...
        '5.64\% (39 misses; 95 $\mu$s$^\dagger$)'};

    for k = 1:5
        barh(axA, k, vals(k), 0.58, 'FaceColor', bCols{k}, 'EdgeColor', 'k', 'LineWidth', 0.45);
        xTxt = max(vals(k), 1.02) + 0.18;
        if k == 1 || k == 2
            xTxt = 1.20;
        end
        text(axA, xTxt, k, badges{k}, 'Interpreter', 'latex', 'FontSize', 6.7, ...
            'VerticalAlignment', 'middle', 'Color', 'k');
    end

    xline(axA, 1.0, '--', 'Color', C.maroon, 'LineWidth', 0.9);
    text(axA, 1.15, 5.45, '1\% tolerance', 'Interpreter', 'latex', 'FontSize', 7.0, 'Color', C.maroon);

    style_ax(axA);
    set(axA, 'YGrid', 'off');
    xlim(axA, [0, 11.6]);
    ylim(axA, [0.35, 5.75]);
    xticks(axA, [0, 2, 4, 6, 8, 10]);
    yticks(axA, 1:5);
    yticklabels(axA, yNames);
    xlabel(axA, 'Worst observed DC shortfall (\%)', 'Interpreter', 'latex', 'FontSize', 8.3, 'Color', 'k');
    title(axA, '(a) Recovery on 9,696-point sweep', 'FontSize', 8.3, 'FontWeight', 'normal', 'Color', 'k');

    annotation(fig, 'textbox', [0.02, 0.005, 0.52, 0.08], ...
        'String', '$^\dagger$C++ median kernel latency on separate 384-point benchmark (Table III).', ...
        'Interpreter', 'latex', 'EdgeColor', 'none', 'FontName', 'Times New Roman', ...
        'FontSize', 6.8, 'Color', [0.25, 0.25, 0.25]);

    % Panel (b): Exact 7-path normalized gains (all 16 x-slots passed so every bar has uniform 0.62 width!)
    axB = axes(fig, 'Position', [0.585, 0.225, 0.390, 0.675]);
    hold(axB, 'on');

    yO = g7.r_other;    yO(yO == 0) = NaN;
    yT = g7.r_triple;   yT(yT == 0) = NaN;
    yR = g7.r_runner10; yR(yR == 0) = NaN;

    hO = bar(axB, g7.j, yO, 0.62, 'FaceColor', C.lgray,  'EdgeColor', [0.30, 0.30, 0.30], 'LineWidth', 0.45);
    hT = bar(axB, g7.j, yT, 0.62, 'FaceColor', C.blue,   'EdgeColor', 'k', 'LineWidth', 0.5);
    hR = bar(axB, g7.j, yR, 0.62, 'FaceColor', C.orange, 'EdgeColor', 'k', 'LineWidth', 0.5);

    % Equal-spacing resonance dimension brackets d = 6 cleanly below top legend
    yBr = 1.09;
    plot(axB, [0, 0],   [1.00, yBr + 0.03], ':', 'Color', C.blue, 'LineWidth', 0.75);
    plot(axB, [6, 6],   [0.744, yBr + 0.03], ':', 'Color', C.blue, 'LineWidth', 0.75);
    plot(axB, [12, 12], [0.745, yBr + 0.03], ':', 'Color', C.blue, 'LineWidth', 0.75);
    plot(axB, [0.15, 5.85],  [yBr, yBr], '-', 'Color', C.blue, 'LineWidth', 0.85);
    plot(axB, [6.15, 11.85], [yBr, yBr], '-', 'Color', C.blue, 'LineWidth', 0.85);
    text(axB, 3, yBr + 0.07, '$d = 6$', 'Interpreter', 'latex', 'FontSize', 7.1, 'HorizontalAlignment', 'center', 'Color', C.blue);
    text(axB, 9, yBr + 0.07, '$d = 6\ (2k_6 = k_0 + k_{12})$', 'Interpreter', 'latex', 'FontSize', 7.0, 'HorizontalAlignment', 'center', 'Color', C.blue);

    style_ax(axB);
    xlim(axB, [-0.8, 15.8]);
    ylim(axB, [0, 1.88]);
    xticks(axB, 0:2:14);
    yticks(axB, [0, 0.5, 1.0, 1.5]);
    xlabel(axB, 'Tone offset $j$', 'Interpreter', 'latex', 'FontSize', 8.3, 'Color', 'k');
    ylabel(axB, 'Relative gain $r_j$', 'Interpreter', 'latex', 'FontSize', 8.3, 'Color', 'k');
    title(axB, sprintf('(b) Seven-path limit (%.3f dBm)', meta.pmax_dBm), 'FontSize', 8.3, 'FontWeight', 'normal', 'Color', 'k');

    lg6 = legend(axB, [hT, hR, hO], ...
        {sprintf('Resonant (0,6,12): %.2f nW', meta.Pdc_pair06), ...
         sprintf('2nd tone (0,10): %.2f nW ($\\ge$ %.4f\\%% loss)', meta.Pdc_pair010, meta.loss_pct), ...
         'Other tones'}, ...
        'Interpreter', 'latex', 'Location', 'northeast', 'FontSize', 6.8, 'Box', 'on');
    style_leg(lg6);

    save_ieee_fig(fig, figDir, 'fig6_recovery_and_7path');
end

% =========================================================================
% FIG. 7: 384-Case 1%-Certification & Search-vs.-Certification (7.16 x 2.65 in)
% =========================================================================
function make_fig7(dataDir, figDir, C) %#ok<INUSD>
    fig = new_ieee_fig(7.16, 2.65);

    % Panel (a): 384-case 1%-certified bar chart
    axA = axes(fig, 'Position', [0.080, 0.195, 0.415, 0.695]);
    hold(axA, 'on');

    counts = [16, 6, 4, 21, 46, 48, 48, 48];
    xLabs  = {'$-20$', '$-17.5$', '$-15$', '$-12.5$', '$-10$', '$-5$', '$-3$', '$0$'};

    yPart = [16, NaN, NaN, 21, 46, NaN, NaN, NaN];
    yHard = [NaN, 6, 4, NaN, NaN, NaN, NaN, NaN];
    yFull = [NaN, NaN, NaN, NaN, NaN, 48, 48, 48];

    hP = bar(axA, 1:8, yPart, 0.62, 'FaceColor', C.blue,   'EdgeColor', 'k', 'LineWidth', 0.45);
    hH = bar(axA, 1:8, yHard, 0.62, 'FaceColor', C.orange, 'EdgeColor', 'k', 'LineWidth', 0.45);
    hF = bar(axA, 1:8, yFull, 0.62, 'FaceColor', C.green,  'EdgeColor', 'k', 'LineWidth', 0.45);

    yline(axA, 48, '--', 'Color', C.gray, 'LineWidth', 0.8);

    for k = 1:8
        text(axA, k, counts(k) + 1.5, sprintf('%d', counts(k)), ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 7.4, 'Color', 'k');
    end

    text(axA, 0.65, 34.5, sprintf('Total: 237/384\n(228/375 under 1 V)'), ...
        'FontSize', 7.0, 'Color', [0.20, 0.20, 0.20]);

    style_ax(axA);
    set(axA, 'XGrid', 'off');
    xlim(axA, [0.35, 8.65]);
    ylim(axA, [0, 67]);
    xticks(axA, 1:8);
    xticklabels(axA, xLabs);
    set(axA, 'TickLabelInterpreter', 'latex');
    yticks(axA, [0, 12, 24, 36, 48]);
    xlabel(axA, 'RF input ceiling $p_{\max}$ (dBm)', 'Interpreter', 'latex', 'FontSize', 8.4, 'Color', 'k');
    ylabel(axA, 'Certified within 1\% (out of 48)', 'Interpreter', 'latex', 'FontSize', 8.3, 'Color', 'k');
    title(axA, '(a) Finite-waveform 1\% certification (384 cases)', 'Interpreter', 'latex', 'FontSize', 8.2, 'FontWeight', 'normal', 'Color', 'k');

    lg7 = legend(axA, [hP, hH, hF], {'Partial', 'Hardest to bound', '48/48 certified'}, ...
        'Location', 'northwest', 'FontSize', 6.9, 'Box', 'on');
    style_leg(lg7);

    % Panel (b): Minimalist MATLAB 1D schematic of search vs. certification
    axB = axes(fig, 'Position', [0.555, 0.195, 0.420, 0.695]);
    hold(axB, 'on');

    yAx = 0.58;
    xP = 0.20; xB = 0.39; xS = 0.61; xU = 0.84;

    plot(axB, [0.06, 0.93], [yAx, yAx], '-k', 'LineWidth', 1.0);
    patch(axB, [0.95, 0.92, 0.92], [yAx, yAx + 0.022, yAx - 0.022], 'k', 'EdgeColor', 'none');
    text(axB, 0.95, yAx - 0.055, 'Modeled DC power', 'FontSize', 7.2, ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'Color', [0.25, 0.25, 0.25]);

    plot(axB, xP, yAx, 'o', 'Color', C.blue,   'MarkerFaceColor', C.blue,   'MarkerSize', 5.2);
    plot(axB, xB, yAx, 's', 'Color', C.orange, 'MarkerFaceColor', C.orange, 'MarkerSize', 5.0);
    plot(axB, [xS, xS], [yAx - 0.05, yAx + 0.05], '-k', 'LineWidth', 1.4);
    plot(axB, xU, yAx, 'd', 'Color', C.green,  'MarkerFaceColor', C.green,  'MarkerSize', 5.2);

    text(axB, xP, yAx + 0.065, {'$P$', 'candidate'},      'Interpreter', 'latex', 'FontSize', 7.5, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Color', C.blue);
    text(axB, xB, yAx + 0.065, {'$B$', 'best rival'},     'Interpreter', 'latex', 'FontSize', 7.5, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Color', C.orange);
    text(axB, xS, yAx + 0.065, {'$P^\star$', 'global max'}, 'Interpreter', 'latex', 'FontSize', 7.5, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Color', 'k');
    text(axB, xU, yAx + 0.065, {'$U$', 'upper bound'},    'Interpreter', 'latex', 'FontSize', 7.5, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Color', C.green);

    % Crisp directional arrows (pure line + filled triangle, zero quiver distortion)
    plot(axB, [0.11, 0.28], [0.87, 0.87], '-', 'Color', C.blue, 'LineWidth', 1.0);
    patch(axB, [0.30, 0.275, 0.275], [0.87, 0.888, 0.852], C.blue, 'EdgeColor', 'none');
    text(axB, 0.20, 0.91, 'Search raises $P$', 'Interpreter', 'latex', 'FontSize', 7.4, ...
        'HorizontalAlignment', 'center', 'Color', C.blue);

    plot(axB, [0.92, 0.75], [0.87, 0.87], '-', 'Color', C.green, 'LineWidth', 1.0);
    patch(axB, [0.73, 0.755, 0.755], [0.87, 0.888, 0.852], C.green, 'EdgeColor', 'none');
    text(axB, 0.83, 0.91, 'Bound lowers $U$', 'Interpreter', 'latex', 'FontSize', 7.4, ...
        'HorizontalAlignment', 'center', 'Color', C.green);

    % Bracket 1: Proven shortfall [P, B]
    yBr1 = 0.44;
    plot(axB, [xP, xB], [yBr1, yBr1], '-', 'Color', C.maroon, 'LineWidth', 0.95);
    plot(axB, [xP, xP], [yBr1 - 0.02, yBr1 + 0.02], '-', 'Color', C.maroon, 'LineWidth', 0.95);
    plot(axB, [xB, xB], [yBr1 - 0.02, yBr1 + 0.02], '-', 'Color', C.maroon, 'LineWidth', 0.95);
    text(axB, 0.5*(xP + xB), yBr1 - 0.03, 'proven loss $\ge 1 - P/B$', 'Interpreter', 'latex', ...
        'FontSize', 7.3, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'Color', C.maroon);

    % Bracket 2: Unresolved ceiling [P, U]
    yBr2 = 0.28;
    plot(axB, [xP, xU], [yBr2, yBr2], '-', 'Color', C.green, 'LineWidth', 0.95);
    plot(axB, [xP, xP], [yBr2 - 0.02, yBr2 + 0.02], '-', 'Color', C.green, 'LineWidth', 0.95);
    plot(axB, [xU, xU], [yBr2 - 0.02, yBr2 + 0.02], '-', 'Color', C.green, 'LineWidth', 0.95);
    text(axB, 0.5*(xP + xU), yBr2 - 0.03, 'unresolved loss $\le 1 - P/U$ (accept if $P \ge 0.99\,U$)', ...
        'Interpreter', 'latex', 'FontSize', 7.2, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'Color', C.green);

    % Key two-sided inequality cleanly at bottom
    text(axB, 0.50, 0.085, '$1 - \frac{P}{B} \;\le\; 1 - \frac{P}{P^\star} \;\le\; 1 - \frac{P}{U}$', ...
        'Interpreter', 'latex', 'FontSize', 8.4, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'Color', 'k');

    set(axB, 'XLim', [0, 1], 'YLim', [0, 1], 'XTick', [], 'YTick', [], ...
        'XColor', 'k', 'YColor', 'k', 'Box', 'on', 'LineWidth', 0.75, 'Color', 'w', 'FontName', 'Times New Roman');
    title(axB, '(b) Bounding remaining DC loss: search vs. certification', 'FontSize', 8.2, 'FontWeight', 'normal', 'Color', 'k');

    save_ieee_fig(fig, figDir, 'fig7_global_certification');
end
