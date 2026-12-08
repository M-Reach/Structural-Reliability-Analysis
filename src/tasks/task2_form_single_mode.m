function results = task2_form_single_mode()
% task2_form_single_mode Computes the reliability index (beta), failure
% probability (Pf), design point, and direction cosines (alpha) for LSF g2
% using FORM (HLRF algorithm) with uncorrelated lognormal variables.
%
% Developed by: Rithi Reach, Mean
% Engineering Risk Analysis Group, Technical University of Munich

lib_dir = fullfile(fileparts(mfilename('fullpath')), '..', 'lib');
if exist(lib_dir, 'dir'), addpath(lib_dir); end

fprintf('==================================================\n');
fprintf('Task 2: FORM Analysis for Single Mode (LSF g2)\n');
fprintf('==================================================\n\n');

%% Step 1: Load Physical & Lognormal Parameters
params = get_frame_parameters();
lsf    = get_lsf_definitions(params);

fprintf('--- Physical Variable Parameters ---\n');
fprintf('Capacities M_i: Mean=%.2f, CV=%.2f\n', params.mu_M, params.cv_M);
fprintf('Load S:         Mean=%.2f, CV=%.2f\n', params.mu_S, params.cv_S);

fprintf('\n--- Lognormal (Underlying Normal) Parameters ---\n');
fprintf('Capacities M_i: lambda_M=%.5f, zeta_M=%.5f\n', params.lambda_M, params.zeta_M);
fprintf('Load S:         lambda_S=%.5f, zeta_S=%.5f\n', params.lambda_S, params.zeta_S);

%% Step 2: Run HLRF Algorithm for LSF g2
fprintf('\n--- HLRF Iteration Started ---\n');
hlrf_opts = struct('tolerance', 1e-6, 'max_iterations', 100, 'verbose', true);
[beta, u_star, info] = runHLRF(lsf.g2, lsf.grad_g2, hlrf_opts);

%% Step 3: Compute Final Results (x*, beta, Pf, alpha)
x_star = lsf.u_to_x(u_star);
Pf     = normcdf(-beta);
alpha  = u_star / beta;

fprintf('\n--- FORM Results ---\n');
fprintf('Design Point u* = [%.4f, %.4f, %.4f, %.4f]\n', ...
    u_star(1), u_star(2), u_star(3), u_star(4));
fprintf('Design Point x* = [M1:%.2f, M2:%.2f, M3:%.2f, S:%.2f]\n\n', ...
    x_star(1), x_star(2), x_star(3), x_star(4));
fprintf('Reliability Index (beta): %.4f\n', beta);
fprintf('Failure Probability (Pf): %.4e\n', Pf);
fprintf('Direction Cosines (alpha):\n');
fprintf('  alpha_M1: % .4f (%.2f %%)\n', alpha(1), alpha(1)^2 * 100);
fprintf('  alpha_M2: % .4f (%.2f %%)\n', alpha(2), alpha(2)^2 * 100);
fprintf('  alpha_M3: % .4f (%.2f %%)\n', alpha(3), alpha(3)^2 * 100);
fprintf('  alpha_S:  % .4f (%.2f %%)\n', alpha(4), alpha(4)^2 * 100);
fprintf('----------------------------------\n\n');

results = struct( ...
    'u_star', u_star, ...
    'x_star', x_star, ...
    'beta', beta, ...
    'Pf', Pf, ...
    'alpha', alpha, ...
    'info', info ...
);

end
