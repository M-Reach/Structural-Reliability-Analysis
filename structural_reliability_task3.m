%% Structural Reliability

% Developed by: Rithi Reach, Mean
% Engineering Risk Analysis Group
% Technical University of Munich

%% 3. Series System - Monte Carlo (1.5 Points)
% Structural Reliability - Monte Carlo Simulation for Series System (g_sys)
% This script estimates the probability of failure for the series system
% defined by g_sys = min(g1, g2, g3, g4) using the Monte Carlo method.

% All variables are uncorrelated and lognormally distributed.

clc;
clear;
close all;
rng('default'); % for reproducible results

%% Step 1 & 2: Define Parameters and Lognormal Conversion

% --- Physical Variable Parameters (from Table 1) ---
mu_M = 200;  % Mean of M_i
cv_M = 0.15; % CV of M_i
mu_S = 50;   % Mean of S
cv_S = 0.40; % CV of S

% --- Lognormal Distribution Parameters (lambda, zeta) ---
% Find parameters of the underlying normal distribution Y = ln(X)
% Y ~ N(lambda, zeta^2)

% For M_i
zeta_M_sq = log(cv_M^2 + 1);
zeta_M = sqrt(zeta_M_sq);
lambda_M = log(mu_M) - 0.5 * zeta_M_sq;

% For S
zeta_S_sq = log(cv_S^2 + 1);
zeta_S = sqrt(zeta_S_sq);
lambda_S = log(mu_S) - 0.5 * zeta_S_sq;

fprintf('--- Lognormal (Underlying Normal) Parameters ---\n');
fprintf('Capacities M_i: lambda_M=%.5f, zeta_M=%.5f\n', lambda_M, zeta_M);
fprintf('Load S:         lambda_S=%.5f, zeta_S=%.5f\n', lambda_S, zeta_S);

%% Step 3: Run the Monte Carlo Simulation

% Set the number of samples (simulations)
N = 1e6; % 1 million samples
fprintf('\n--- Running Monte Carlo Simulation ---\n');
fprintf('Number of samples (N): %.0e\n', N);

% --- a. Generate Random Samples (all at once) ---
% Create N-by-1 vectors for each random variable
M1 = lognrnd(lambda_M, zeta_M, N, 1);
M2 = lognrnd(lambda_M, zeta_M, N, 1);
M3 = lognrnd(lambda_M, zeta_M, N, 1);
S  = lognrnd(lambda_S, zeta_S, N, 1);

% --- b. Evaluate LSFs for all samples ---
% The results will be N-by-1 vectors
g1 = 2*M1 + 2*M3 - 4.5*S;
g2 = 2*M1 + M2 + M3 - 4.5*S;
g3 = M1 + M2 + 2*M3 - 4.5*S;
g4 = M1 + 2*M2 + M3 - 4.5*S;

% --- c. Check for System Failure ---
% A failure occurs if *any* LSF is <= 0.
% We use the logical OR operator '|'
failures = (g1 <= 0) | (g2 <= 0) | (g3 <= 0) | (g4 <= 0);

% Count the total number of failures
Nf = sum(failures);

fprintf('Total failures found (Nf): %d\n', Nf);

%% Step 4: Compute the Probability of Failure (Pf_est)

if Nf == 0
    fprintf('\n--- Results ---\n');
    fprintf('No failures were found in %.0e samples.\n', N);
    fprintf('The probability of failure is too small to estimate with this N.\n');
    fprintf('CV of estimate is not applicable.\n');
else
    % Estimate the probability of failure
    Pf_est = Nf / N;

    %% Step 5: Compute the Coefficient of Variation (CV) of the Estimate
    
    % Standard deviation of the Pf estimate
    sigma_Pf_est = sqrt(Pf_est * (1 - Pf_est) / N);
    
    % CV of the Pf estimate
    CV_Pf_est = sigma_Pf_est / Pf_est;
    
    % Alternative (and simpler) formula for CV:
    % CV_Pf_est = sqrt((1 - Pf_est) / (N * Pf_est));
    % CV_Pf_est = sqrt((1 - Pf_est) / Nf);

    %% Display Final Results
    fprintf('\n--- Results ---\n');
    fprintf('Estimated Probability of Failure (Pf): %.4e\n', Pf_est);
    fprintf('Reliability (R = 1 - Pf): %.8f\n', 1 - Pf_est);
    fprintf('CV of the Pf Estimate: %.4f (or %.2f%%)\n', CV_Pf_est, CV_Pf_est * 100);
end