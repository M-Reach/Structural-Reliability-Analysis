function results = task3_series_system_mc(N, seed)
% task3_series_system_mc Estimates the probability of failure for the
% 4-mode series system g_sys = min(g1, g2, g3, g4) using Monte Carlo
% simulation with uncorrelated lognormal variables.
%
% Developed by: Rithi Reach, Mean
% Engineering Risk Analysis Group, Technical University of Munich
%
% INPUTS (optional):
%   N    - Number of Monte Carlo samples (default: 1e6)
%   seed - RNG seed passed to rng() (default: 'default')

if nargin < 1 || isempty(N),    N = 1e6;          end
if nargin < 2 || isempty(seed), seed = 'default'; end

lib_dir = fullfile(fileparts(mfilename('fullpath')), '..', 'lib');
if exist(lib_dir, 'dir'), addpath(lib_dir); end

rng(seed);

fprintf('==================================================\n');
fprintf('Task 3: Series System - Monte Carlo Simulation\n');
fprintf('==================================================\n\n');

%% Step 1: Load Lognormal Parameters and LSF Definitions
params = get_frame_parameters();
lsf    = get_lsf_definitions(params);

fprintf('--- Lognormal (Underlying Normal) Parameters ---\n');
fprintf('Capacities M_i: lambda_M=%.5f, zeta_M=%.5f\n', params.lambda_M, params.zeta_M);
fprintf('Load S:         lambda_S=%.5f, zeta_S=%.5f\n', params.lambda_S, params.zeta_S);

%% Step 2: Generate Random Samples and Evaluate System Failure
fprintf('\n--- Running Monte Carlo Simulation ---\n');
fprintf('Number of samples (N): %.0e\n', N);

M1 = lognrnd(params.lambda_M, params.zeta_M, N, 1);
M2 = lognrnd(params.lambda_M, params.zeta_M, N, 1);
M3 = lognrnd(params.lambda_M, params.zeta_M, N, 1);
S  = lognrnd(params.lambda_S, params.zeta_S, N, 1);

[g1, g2, g3, g4] = lsf.eval_physical(M1, M2, M3, S);

failures = (g1 <= 0) | (g2 <= 0) | (g3 <= 0) | (g4 <= 0);
Nf = sum(failures);

fprintf('Total failures found (Nf): %d\n', Nf);

%% Step 3: Compute Failure Probability and Estimator CV
if Nf == 0
    Pf_est = 0;
    R_est = 1;
    CV_Pf_est = NaN;

    fprintf('\n--- Results ---\n');
    fprintf('No failures were found in %.0e samples.\n', N);
    fprintf('The probability of failure is too small to estimate with this N.\n');
    fprintf('CV of estimate is not applicable.\n\n');
else
    Pf_est       = Nf / N;
    R_est        = 1 - Pf_est;
    sigma_Pf_est = sqrt(Pf_est * (1 - Pf_est) / N);
    CV_Pf_est    = sigma_Pf_est / Pf_est;

    fprintf('\n--- Results ---\n');
    fprintf('Estimated Probability of Failure (Pf): %.4e\n', Pf_est);
    fprintf('Reliability (R = 1 - Pf):              %.8f\n', R_est);
    fprintf('CV of the Pf Estimate:                 %.4f (or %.2f%%)\n', CV_Pf_est, CV_Pf_est * 100);
    fprintf('----------------------------------\n\n');
end

results = struct( ...
    'N', N, ...
    'Nf', Nf, ...
    'Pf_est', Pf_est, ...
    'R_est', R_est, ...
    'CV_Pf_est', CV_Pf_est ...
);

end
