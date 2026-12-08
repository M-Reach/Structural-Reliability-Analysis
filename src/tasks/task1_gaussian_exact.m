function results = task1_gaussian_exact()
% task1_gaussian_exact Computes the exact reliability index and failure
% probability for LSF g3 assuming Gaussian basic variables (both
% uncorrelated and correlated capacities).
%
% Developed by: Rithi Reach, Mean
% Engineering Risk Analysis Group, Technical University of Munich

lib_dir = fullfile(fileparts(mfilename('fullpath')), '..', 'lib');
if exist(lib_dir, 'dir'), addpath(lib_dir); end

fprintf('==================================================\n');
fprintf('Task 1: Exact Gaussian Reliability Analysis (LSF g3)\n');
fprintf('==================================================\n\n');

%% Step 1: Load Basic Variable Parameters
params = get_frame_parameters();

fprintf('--- Basic Variable Parameters ---\n');
fprintf('Mean_M:          %.2f tm\n', params.mu_M);
fprintf('Std_M (sigma_M): %.2f tm\n', params.sigma_M);
fprintf('Var_M:           %.2f tm^2\n\n', params.var_M);
fprintf('Mean_S:          %.2f tm\n', params.mu_S);
fprintf('Std_S (sigma_S): %.2f tm\n', params.sigma_S);
fprintf('Var_S:           %.2f tm^2\n', params.var_S);
fprintf('----------------------------------\n\n');

%% Step 2: Mean of the LSF (mu_G)
% LSF: g3 = M1 + M2 + 2*M3 - 4.5*S
mu_G = params.mu_M + params.mu_M + 2*params.mu_M - 4.5*params.mu_S;

fprintf('--- LSF Mean Calculation ---\n');
fprintf('mu_G = E[M1 + M2 + 2*M3 - 4.5*S] = %.2f tm\n', mu_G);
fprintf('----------------------------------\n\n');

%% Step 3a: Uncorrelated Capacities (rho_M = 0)
fprintf('--- Case (a): Uncorrelated Capacities (rho = 0) ---\n');
var_G_a   = 6 * params.var_M + (-4.5)^2 * params.var_S;
sigma_G_a = sqrt(var_G_a);
beta_a    = mu_G / sigma_G_a;
Pf_a      = normcdf(-beta_a);

fprintf('Var(G_a):   %.2f tm^2\n', var_G_a);
fprintf('Sigma(G_a): %.2f tm\n', sigma_G_a);
fprintf('Beta_a:     %.4f\n', beta_a);
fprintf('Pf_a:       %.3e\n', Pf_a);
fprintf('----------------------------------\n\n');

%% Step 3b: Correlated Capacities (rho_M = 0.25)
fprintf('--- Case (b): Correlated Capacities (rho = 0.25) ---\n');
rho_M     = 0.25;
% Var(M1 + M2 + 2*M3) = 6*Var_M + (2 + 4 + 4)*rho_M*Var_M = (6 + 10*rho_M)*Var_M
var_G_b   = (6 + 10 * rho_M) * params.var_M + (-4.5)^2 * params.var_S;
sigma_G_b = sqrt(var_G_b);
beta_b    = mu_G / sigma_G_b;
Pf_b      = normcdf(-beta_b);

fprintf('Var(G_b):   %.2f tm^2\n', var_G_b);
fprintf('Sigma(G_b): %.2f tm\n', sigma_G_b);
fprintf('Beta_b:     %.4f\n', beta_b);
fprintf('Pf_b:       %.3e\n', Pf_b);
fprintf('----------------------------------\n\n');

results = struct( ...
    'mu_G', mu_G, ...
    'uncorrelated', struct('var_G', var_G_a, 'sigma_G', sigma_G_a, 'beta', beta_a, 'Pf', Pf_a), ...
    'correlated',   struct('rho_M', rho_M, 'var_G', var_G_b, 'sigma_G', sigma_G_b, 'beta', beta_b, 'Pf', Pf_b) ...
);

end
