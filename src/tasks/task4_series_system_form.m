function results = task4_series_system_form()
% task4_series_system_form Computes the reliability of the 4-mode series
% system (g1, g2, g3, g4) using FORM and the multivariate normal CDF.
%
% Developed by: Rithi Reach, Mean
% Engineering Risk Analysis Group, Technical University of Munich

lib_dir = fullfile(fileparts(mfilename('fullpath')), '..', 'lib');
if exist(lib_dir, 'dir'), addpath(lib_dir); end

fprintf('==================================================\n');
fprintf('Task 4: Series System - FORM Analysis\n');
fprintf('==================================================\n\n');

%% Step 1: Load Parameters and LSF Definitions
params = get_frame_parameters();
lsf    = get_lsf_definitions(params);

fprintf('--- Lognormal (Underlying Normal) Parameters ---\n');
fprintf('Capacities M_i: lambda_M=%.5f, zeta_M=%.5f\n', params.lambda_M, params.zeta_M);
fprintf('Load S:         lambda_S=%.5f, zeta_S=%.5f\n', params.lambda_S, params.zeta_S);
fprintf('--------------------------------------------------\n\n');

%% Step 2: Run FORM (HLRF) for All 4 Collapse Mechanisms
fprintf('Running FORM for each failure mode...\n');

num_modes     = numel(lsf.g);
beta_vector   = zeros(num_modes, 1);
u_star_matrix = zeros(4, num_modes);
alpha_matrix  = zeros(4, num_modes);

for i = 1:num_modes
    [beta_vector(i), u_star_matrix(:, i)] = runHLRF(lsf.g{i}, lsf.grad_g{i});
    alpha_matrix(:, i) = u_star_matrix(:, i) / beta_vector(i);
end

fprintf('...FORM runs complete.\n\n');
fprintf('--- Individual Component Results ---\n');
for i = 1:num_modes
    fprintf('Beta %d: %.4f\n', i, beta_vector(i));
end

%% Step 3: Compute Modal Correlation Matrix (R = alpha' * alpha)
R = alpha_matrix' * alpha_matrix;

fprintf('\n--- Correlation Matrix (R) ---\n');
disp(R);

%% Step 4: Compute System Reliability via Multivariate Normal CDF
R_sys  = NaN;
Pf_sys = NaN;

if license('test', 'statistics_toolbox')
    % Ensure symmetry and positive definiteness for mvncdf (R can be
    % rank-deficient up to machine precision when failure modes are linearly dependent)
    R_pd = 0.5 * (R + R');
    min_eig = min(eig(R_pd));
    if min_eig <= 0
        jitter = abs(min_eig) + 1e-12;
        R_pd = R_pd + jitter * eye(num_modes);
        d = sqrt(diag(R_pd));
        R_pd = R_pd ./ (d * d');
        R_pd = 0.5 * (R_pd + R_pd');
    end

    options = statset('TolFun', 1e-10, 'MaxFunEvals', 1e6);
    R_sys   = mvncdf(beta_vector, zeros(num_modes, 1), R_pd, options);
    Pf_sys  = 1 - R_sys;

    fprintf('\n--- System Reliability Results ---\n');
    fprintf('System Reliability (R_sys):          %.8f\n', R_sys);
    fprintf('System Failure Probability (Pf_sys): %.4e\n', Pf_sys);
else
    fprintf('\n--- System Reliability Results ---\n');
    fprintf('Error: "mvncdf" requires the Statistics and Machine Learning Toolbox.\n');
end

fprintf('--------------------------------------------------\n\n');

results = struct( ...
    'beta_vector', beta_vector, ...
    'u_star_matrix', u_star_matrix, ...
    'alpha_matrix', alpha_matrix, ...
    'R', R, ...
    'R_sys', R_sys, ...
    'Pf_sys', Pf_sys ...
);

end
