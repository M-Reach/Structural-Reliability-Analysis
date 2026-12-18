function generate_figures()
% generate_figures Generates publication-quality figures for the
% Structural Reliability Analysis repository and saves them to docs/figures/.
%
% Developed by: Rithi Reach, Mean
% Engineering Risk Analysis Group, Technical University of Munich

src_dir  = fileparts(mfilename('fullpath'));
root_dir = fileparts(src_dir);
addpath(fullfile(src_dir, 'lib'));
addpath(fullfile(src_dir, 'tasks'));

fig_dir = fullfile(root_dir, 'docs', 'figures');
if ~exist(fig_dir, 'dir')
    mkdir(fig_dir);
end

% Run analyses to obtain exact data
res1 = task1_gaussian_exact();
res2 = task2_form_single_mode();
res3 = task3_series_system_mc();
res4 = task4_series_system_form();

params = get_frame_parameters();
lsf    = get_lsf_definitions(params);

% Shared styling
c_blue   = [0.12 0.37 0.67];
c_red    = [0.80 0.22 0.20];
c_teal   = [0.10 0.56 0.52];
c_amber  = [0.85 0.53 0.10];
c_slate  = [0.22 0.26 0.32];
c_gray   = [0.65 0.68 0.72];

%% ========================================================================
%  Figure 1: Elastoplastic Portal Frame & Four Collapse Mechanisms
%  ========================================================================
fig1 = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1150 520]);

% Left half: Undeformed portal frame schematic
ax0 = axes(fig1, 'Position', [0.04 0.12 0.38 0.76]);
hold(ax0, 'on'); axis(ax0, 'equal'); axis(ax0, 'off');

% Frame members (l = 6, h = 4.5)
plot(ax0, [0 0 6 6], [0 4.5 4.5 0], '-', 'Color', c_slate, 'LineWidth', 3.2);

% Fixed supports
for sx = [0, 6]
    plot(ax0, [sx-0.65, sx+0.65], [0, 0], '-', 'Color', c_slate, 'LineWidth', 2.2);
    for hx = linspace(sx-0.55, sx+0.45, 6)
        plot(ax0, [hx, hx+0.18], [-0.32, 0], '-', 'Color', c_slate, 'LineWidth', 1.1);
    end
end

% Horizontal load S
quiver(ax0, -1.85, 4.5, 1.72, 0, 0, 'Color', c_red, 'LineWidth', 2.4, 'MaxHeadSize', 0.45);
text(ax0, -1.0, 4.92, '$S$', 'Interpreter', 'latex', 'FontSize', 15, ...
    'Color', c_red, 'HorizontalAlignment', 'center', 'FontWeight', 'bold');

% Dimension annotations
plot(ax0, [0 6], [5.25 5.25], '-', 'Color', c_gray, 'LineWidth', 1.1);
plot(ax0, [0 0], [5.08 5.42], '-', 'Color', c_gray, 'LineWidth', 1.1);
plot(ax0, [6 6], [5.08 5.42], '-', 'Color', c_gray, 'LineWidth', 1.1);
text(ax0, 3.0, 5.62, '$l = 6\ \mathrm{m}$', 'Interpreter', 'latex', ...
    'FontSize', 12, 'Color', c_slate, 'HorizontalAlignment', 'center');

plot(ax0, [6.9 6.9], [0 4.5], '-', 'Color', c_gray, 'LineWidth', 1.1);
plot(ax0, [6.73 7.07], [0 0], '-', 'Color', c_gray, 'LineWidth', 1.1);
plot(ax0, [6.73 7.07], [4.5 4.5], '-', 'Color', c_gray, 'LineWidth', 1.1);
text(ax0, 7.25, 2.25, '$h = 4.5\ \mathrm{m}$', 'Interpreter', 'latex', ...
    'FontSize', 12, 'Color', c_slate, 'HorizontalAlignment', 'left');

% Plastic moment labels
text(ax0, 0.35, 2.25, '$M_1$', 'Interpreter', 'latex', 'FontSize', 14, 'Color', c_blue);
text(ax0, 3.0,  4.02, '$M_2$', 'Interpreter', 'latex', 'FontSize', 14, 'Color', c_blue, 'HorizontalAlignment', 'center');
text(ax0, 5.65, 2.25, '$M_3$', 'Interpreter', 'latex', 'FontSize', 14, 'Color', c_blue, 'HorizontalAlignment', 'right');

xlim(ax0, [-2.2 8.9]); ylim(ax0, [-0.8 6.1]);
title(ax0, 'Elastoplastic Portal Frame', 'FontSize', 13, 'FontWeight', 'bold', 'Color', c_slate);

% Right half: 2x2 grid of the 4 sway collapse mechanisms
mech_titles = {
    'Mode g_1 = 2M_1 + 2M_3 - 4.5S',
    'Mode g_2 = 2M_1 + M_2 + M_3 - 4.5S',
    'Mode g_3 = M_1 + M_2 + 2M_3 - 4.5S',
    'Mode g_4 = M_1 + 2M_2 + M_3 - 4.5S'
};
% Hinge positions: [BL, TL_col_or_beam, TR_col_or_beam, BR]
% Sway offset delta = 0.85
d = 0.85;
hinge_sets = {
    [0 0; d-0.06 4.18; 6+d-0.06 4.18; 6 0],   % g1: col-col-col-col (2M1 + 2M3)
    [0 0; d-0.06 4.18; 6+d-0.42 4.50; 6 0],   % g2: col-col-beam-col (2M1 + M2 + M3)
    [0 0; d+0.42 4.50; 6+d-0.06 4.18; 6 0],   % g3: col-beam-col-col (M1 + M2 + 2M3)
    [0 0; d+0.42 4.50; 6+d-0.42 4.50; 6 0]    % g4: col-beam-beam-col (M1 + 2M2 + M3)
};
hinge_labels = {
    {'M_1','M_1','M_3','M_3'},
    {'M_1','M_1','M_2','M_3'},
    {'M_1','M_2','M_3','M_3'},
    {'M_1','M_2','M_2','M_3'}
};

sub_pos = [
    0.46 0.54 0.24 0.34;
    0.73 0.54 0.24 0.34;
    0.46 0.08 0.24 0.34;
    0.73 0.08 0.24 0.34
];

for m = 1:4
    axm = axes(fig1, 'Position', sub_pos(m, :));
    hold(axm, 'on'); axis(axm, 'equal'); axis(axm, 'off');

    % Undeformed ghost frame
    plot(axm, [0 0 6 6], [0 4.5 4.5 0], '--', 'Color', [0.78 0.80 0.84], 'LineWidth', 1.3);
    % Deformed sway mechanism
    plot(axm, [0 d 6+d 6], [0 4.5 4.5 0], '-', 'Color', c_blue, 'LineWidth', 2.4);
    % Compact horizontal load arrow S
    quiver(axm, -0.75, 4.5, 1.35, 0, 0, 'Color', c_red, 'LineWidth', 1.7, 'MaxHeadSize', 0.55);
    % Supports
    plot(axm, [-0.45 0.45], [0 0], '-', 'Color', c_slate, 'LineWidth', 1.8);
    plot(axm, [5.55 6.45], [0 0], '-', 'Color', c_slate, 'LineWidth', 1.8);

    % Plastic hinges
    H = hinge_sets{m};
    plot(axm, H(:,1), H(:,2), 'o', 'MarkerSize', 7.5, ...
        'MarkerFaceColor', c_red, 'MarkerEdgeColor', 'w', 'LineWidth', 1.2);

    % Clean non-overlapping hinge capacity labels
    lbls = hinge_labels{m};
    % Bottom-left & bottom-right outside support bars
    text(axm, H(1,1) - 0.58, H(1,2), lbls{1}, 'HorizontalAlignment', 'right', ...
        'FontSize', 9, 'Color', c_red, 'FontWeight', 'bold');
    text(axm, H(4,1) + 0.58, H(4,2), lbls{4}, 'HorizontalAlignment', 'left', ...
        'FontSize', 9, 'Color', c_red, 'FontWeight', 'bold');

    % Top hinges: above beam if on beam (y == 4.5), inside column if on column
    if H(2,2) > 4.4
        text(axm, H(2,1), H(2,2) + 0.45, lbls{2}, 'HorizontalAlignment', 'center', ...
            'FontSize', 9, 'Color', c_red, 'FontWeight', 'bold');
    else
        text(axm, H(2,1) + 0.32, H(2,2) - 0.12, lbls{2}, 'HorizontalAlignment', 'left', ...
            'FontSize', 9, 'Color', c_red, 'FontWeight', 'bold');
    end

    if H(3,2) > 4.4
        text(axm, H(3,1), H(3,2) + 0.45, lbls{3}, 'HorizontalAlignment', 'center', ...
            'FontSize', 9, 'Color', c_red, 'FontWeight', 'bold');
    else
        text(axm, H(3,1) + 0.28, H(3,2) + 0.35, lbls{3}, 'HorizontalAlignment', 'left', ...
            'FontSize', 9, 'Color', c_red, 'FontWeight', 'bold');
    end

    xlim(axm, [-1.5 8.1]); ylim(axm, [-0.6 5.8]);
    title(axm, mech_titles{m}, 'FontSize', 10.5, 'FontWeight', 'bold', 'Color', c_slate);
end

exportgraphics(fig1, fullfile(fig_dir, 'portal_frame.png'), 'Resolution', 300);
close(fig1);

%% ========================================================================
%  Figure 2: FORM (Task 2, g2) HLRF Convergence & Importance Factors
%  ========================================================================
fig2 = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1020 400]);
t2 = tiledlayout(fig2, 1, 2, 'TileSpacing', 'loose', 'Padding', 'compact');

% Panel A: 2D HLRF design-point trajectory in (u_1, u_4)-plane
ax2a = nexttile(t2, 1);
hold(ax2a, 'on'); axis(ax2a, 'equal');

u1_line = linspace(-4.6, 2.6, 300);
M1_line = exp(params.lambda_M + params.zeta_M * u1_line);
M2s     = exp(params.lambda_M + params.zeta_M * res2.u_star(2));
M3s     = exp(params.lambda_M + params.zeta_M * res2.u_star(3));
S_lim   = (2*M1_line + M2s + M3s) / 4.5;
u4_lim  = (log(S_lim) - params.lambda_S) / params.zeta_S;

% Lightly shade ONLY the failure region (g2 <= 0, above the boundary); safe region stays white
fill(ax2a, [u1_line, fliplr(u1_line)], [u4_lim, repmat(5.5, size(u1_line))], ...
    c_red, 'FaceAlpha', 0.12, 'EdgeColor', 'none');
plot(ax2a, u1_line, u4_lim, '-', 'Color', c_red, 'LineWidth', 2.2);

% Distance circle in (u1, u4)-slice
th  = linspace(0, 2*pi, 300);
r2d = hypot(res2.u_star(1), res2.u_star(4));
plot(ax2a, r2d*cos(th), r2d*sin(th), '--', 'Color', c_gray, 'LineWidth', 1.4);

% HLRF trajectory from origin u^(0) to design point u*
U_path = [[0; 0; 0; 0], res2.info.u_history];
plot(ax2a, U_path(1, :), U_path(4, :), '-o', 'Color', c_blue, ...
    'LineWidth', 2.0, 'MarkerFaceColor', c_blue, 'MarkerSize', 5.5);
plot(ax2a, 0, 0, 'ks', 'MarkerFaceColor', 'k', 'MarkerSize', 7);
plot(ax2a, res2.u_star(1), res2.u_star(4), 'p', 'MarkerSize', 14, ...
    'MarkerFaceColor', c_teal, 'MarkerEdgeColor', 'w', 'LineWidth', 1.0);

text(ax2a, 0.18, -0.25, 'u^{(0)} = (0, 0)', 'FontSize', 9.5, 'FontWeight', 'bold', 'Color', c_slate);
text(ax2a, U_path(1, 2) + 0.15, U_path(4, 2) + 0.28, 'u^{(1)}', 'FontSize', 9.5, 'FontWeight', 'bold', 'Color', c_blue);
text(ax2a, res2.u_star(1) + 0.15, res2.u_star(4) - 0.45, sprintf('u^* (\\beta = %.4f)', res2.beta), ...
    'FontSize', 9.5, 'FontWeight', 'bold', 'Color', c_teal);
text(ax2a, 1.35, 4.55, 'Failure: g_2 \leq 0', 'HorizontalAlignment', 'center', ...
    'Color', c_red, 'FontSize', 9.5, 'FontWeight', 'bold');

xlabel(ax2a, 'Standard Normal Capacity u_1 (M_1)', 'FontWeight', 'bold');
ylabel(ax2a, 'Standard Normal Load u_4 (S)', 'FontWeight', 'bold');
xlim(ax2a, [-4.3 2.3]);
ylim(ax2a, [-0.8 5.1]);
grid(ax2a, 'on'); box(ax2a, 'on');
title(ax2a, 'HLRF Trajectory in (u_1, u_4)-Plane (Mode g_2)', 'FontSize', 12, 'FontWeight', 'bold');

% Panel B: Clean importance factors alpha_i^2
ax2b = nexttile(t2, 2);
imp = (res2.alpha .^ 2) * 100;
var_names = {'M_1', 'M_2', 'M_3', 'S (Load)'};
b2 = bar(ax2b, imp, 0.52, 'FaceColor', 'flat');
b2.CData = [c_blue; c_blue; c_blue; c_red];
b2.EdgeColor = 'none';

xticklabels(ax2b, var_names);
ylabel(ax2b, 'Importance Factor \alpha_i^2 (%)', 'FontWeight', 'bold');
ylim(ax2b, [0 110]);
grid(ax2b, 'on'); ax2b.XGrid = 'off'; box(ax2b, 'on');
title(ax2b, 'Variable Importance (Mode g_2)', 'FontSize', 12, 'FontWeight', 'bold');

for i = 1:numel(imp)
    text(ax2b, i, imp(i) + 2.5, sprintf('%.1f%%', imp(i)), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
        'FontSize', 10.5, 'FontWeight', 'bold', 'Color', c_slate);
end

exportgraphics(fig2, fullfile(fig_dir, 'form_g2_analysis.png'), 'Resolution', 300);
close(fig2);

%% ========================================================================
%  Figure 3: Monte Carlo Convergence & System LSF Distribution (Task 3)
%  ========================================================================
rng('default');
N_mc = 1e6;
M1 = lognrnd(params.lambda_M, params.zeta_M, N_mc, 1);
M2 = lognrnd(params.lambda_M, params.zeta_M, N_mc, 1);
M3 = lognrnd(params.lambda_M, params.zeta_M, N_mc, 1);
S  = lognrnd(params.lambda_S, params.zeta_S, N_mc, 1);
[g1, g2, g3, g4] = lsf.eval_physical(M1, M2, M3, S);
g_sys = min(min(g1, g2), min(g3, g4));
fail_vec = double(g_sys <= 0);

% Evaluate running Pf on a log-spaced grid from 5e3 to 1e6
n_grid = round(logspace(log10(5e3), log10(N_mc), 250))';
cum_fail = cumsum(fail_vec);
pf_run   = cum_fail(n_grid) ./ n_grid;
se_run   = sqrt(pf_run .* (1 - pf_run) ./ n_grid);
ci_hi    = pf_run + 1.96 * se_run;
ci_lo    = max(pf_run - 1.96 * se_run, 0);

fig3 = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1080 430]);
t3 = tiledlayout(fig3, 1, 2, 'TileSpacing', 'loose', 'Padding', 'compact');

% Panel A: Running Pf convergence
ax3a = nexttile(t3, 1);
hold(ax3a, 'on');
fill(ax3a, [n_grid; flipud(n_grid)], [ci_hi; flipud(ci_lo)] * 1e4, c_blue, ...
    'FaceAlpha', 0.14, 'EdgeColor', 'none');
plot(ax3a, n_grid, pf_run * 1e4, '-', 'Color', c_blue, 'LineWidth', 2.0);
yline(ax3a, res4.Pf_sys * 1e4, '--', 'Color', c_red, 'LineWidth', 1.8);
plot(ax3a, N_mc, res3.Pf_est * 1e4, 'o', 'Color', c_blue, ...
    'MarkerFaceColor', c_blue, 'MarkerSize', 6, 'HandleVisibility', 'off');

set(ax3a, 'XScale', 'log');
xlabel(ax3a, 'Number of Monte Carlo Samples N', 'FontWeight', 'bold');
ylabel(ax3a, 'Failure Probability P_f  (\times 10^{-4})', 'FontWeight', 'bold');
xlim(ax3a, [5e3, N_mc * 1.15]);
ylim(ax3a, [0, 13.5]);
xticks(ax3a, [1e4 1e5 1e6]);
grid(ax3a, 'on'); box(ax3a, 'on');
title(ax3a, 'Monte Carlo Convergence (Series System)', 'FontSize', 12, 'FontWeight', 'bold');
text(ax3a, 9.2e5, 1.3, sprintf('Final MC: %.2f \\times 10^{-4} (CV = %.2f%%)', ...
    res3.Pf_est*1e4, res3.CV_Pf_est*100), ...
    'HorizontalAlignment', 'right', 'FontSize', 9.2, 'FontWeight', 'bold', 'Color', c_slate, ...
    'BackgroundColor', [0.97 0.98 1.0], 'EdgeColor', [0.85 0.88 0.92], 'Margin', 5);
legend(ax3a, {'95% Confidence Band', 'MC Estimate P_f(N)', ...
    sprintf('Series FORM (%.2f \\times 10^{-4})', res4.Pf_sys*1e4)}, ...
    'Location', 'northeast', 'Box', 'off');

% Panel B: Distribution of g_sys with true unified PDF on log scale
ax3b = nexttile(t3, 2);
hold(ax3b, 'on');

% Subtle failure-domain background tint (consistent with Task 2)
fill(ax3b, [-260, 0, 0, -260], [5e-8, 5e-8, 4e-2, 4e-2], ...
    c_red, 'FaceAlpha', 0.06, 'EdgeColor', 'none', 'HandleVisibility', 'off');

% Bin edges aligned exactly at 0 so safe and failure bars meet cleanly
edges = [linspace(-260, 0, 19), linspace(0, 1080, 74)];
edges = unique(edges);
[counts, ~] = histcounts(g_sys, edges);
bin_w   = diff(edges);
centers = 0.5 * (edges(1:end-1) + edges(2:end));
pdf_all = counts ./ (N_mc * bin_w);

is_fail = centers <= 0;
bar(ax3b, centers(~is_fail), pdf_all(~is_fail), 1.0, ...
    'FaceColor', c_teal, 'FaceAlpha', 0.45, 'EdgeColor', 'none');
bar(ax3b, centers(is_fail),  pdf_all(is_fail),  1.0, ...
    'FaceColor', c_red,  'FaceAlpha', 0.72, 'EdgeColor', 'none');

% Crisp step outline along the top of the PDF
stairs(ax3b, edges, [pdf_all, pdf_all(end)], 'Color', c_slate, ...
    'LineWidth', 1.1, 'HandleVisibility', 'off');

xline(ax3b, 0, '--', 'Color', c_red, 'LineWidth', 1.8, 'HandleVisibility', 'off');
set(ax3b, 'YScale', 'log');

xlabel(ax3b, 'System Limit State g_{sys} = min(g_1, g_2, g_3, g_4)  [tm]', 'FontWeight', 'bold');
ylabel(ax3b, 'Probability Density  (log scale)', 'FontWeight', 'bold');
xlim(ax3b, [-260 1080]);
ylim(ax3b, [5e-8 4e-2]);
grid(ax3b, 'on'); box(ax3b, 'on');
title(ax3b, 'Distribution of g_{sys} (N = 10^6 Samples)', 'FontSize', 12, 'FontWeight', 'bold');
text(ax3b, -130, 8e-4, sprintf('Failure Tail\ng_{sys} \\leq 0\n(N_f = %d)', res3.Nf), ...
    'HorizontalAlignment', 'center', 'FontSize', 9.5, 'FontWeight', 'bold', 'Color', c_red);
legend(ax3b, {'Safe (g_{sys} > 0)', 'Failure (g_{sys} \leq 0)'}, 'Location', 'northeast', 'Box', 'off');

exportgraphics(fig3, fullfile(fig_dir, 'mc_convergence.png'), 'Resolution', 300);
close(fig3);

%% ========================================================================
%  Figure 4: Cross-Method Failure Probability Comparison (Task 4)
%  ========================================================================
fig4 = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 800 430]);
ax4 = axes(fig4);
hold(ax4, 'on');

pf_vals = [
    res1.uncorrelated.Pf;
    res1.correlated.Pf;
    res2.Pf;
    res3.Pf_est;
    res4.Pf_sys
];
labels_bar = {
    '1a: Gaussian\newline(\rho = 0)',
    '1b: Gaussian\newline(\rho = 0.25)',
    '2: FORM\newline(Mode g_2)',
    '3: Series MC\newline(N = 10^6)',
    '4: Series FORM\newline(g_1 - g_4)'
};

b4 = bar(ax4, pf_vals, 0.50, 'FaceColor', 'flat');
b4.CData = [c_gray; c_amber; c_blue; c_teal; c_red];
b4.EdgeColor = 'none';
set(ax4, 'YScale', 'log');

xticks(ax4, 1:5);
xticklabels(ax4, labels_bar);
ylabel(ax4, 'Failure Probability P_f  (log scale)', 'FontWeight', 'bold');
xlim(ax4, [0.4, 5.6]);
ylim(ax4, [1e-7, 3e-3]);
grid(ax4, 'on'); ax4.XGrid = 'off'; box(ax4, 'on');
title(ax4, 'Failure Probability Comparison Across Methods', 'FontSize', 12.5, 'FontWeight', 'bold');

for i = 1:numel(pf_vals)
    text(ax4, i, pf_vals(i) * 1.42, sprintf('%.2e', pf_vals(i)), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
        'FontSize', 9.8, 'FontWeight', 'bold', 'Color', c_slate);
end

exportgraphics(fig4, fullfile(fig_dir, 'series_system_summary.png'), 'Resolution', 300);
close(fig4);

fprintf('\nAll 4 figures saved successfully to:\n  %s\n', fig_dir);
end
