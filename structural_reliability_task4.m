%% Structural Reliability

% Developed by: Rithi Reach, Mean
% Engineering Risk Analysis Group
% Technical University of Munich

%% 3. Series System - FORM (2 Points)
% This script computes the reliability of the series system (g1, g2, g3, g4)
% using the First-Order Reliability Method (FORM).

clc;
clear;
close all;

%% Step 1: Lognormal Distribution Parameters (lambda, zeta)
% (These are the same as in the previous FORM and MC tasks)

% Capacities (M_i)
mu_M = 200; cv_M = 0.15;
zeta_M_sq = log(cv_M^2 + 1);
zeta_M = sqrt(zeta_M_sq);
lambda_M = log(mu_M) - 0.5 * zeta_M_sq;

% Load (S)
mu_S = 50; cv_S = 0.40;
zeta_S_sq = log(cv_S^2 + 1);
zeta_S = sqrt(zeta_S_sq);
lambda_S = log(mu_S) - 0.5 * zeta_S_sq;

fprintf('--- Lognormal (Underlying Normal) Parameters ---\n');
fprintf('Capacities M_i: lambda_M=%.5f, zeta_M=%.5f\n', lambda_M, zeta_M);
fprintf('Load S:         lambda_S=%.5f, zeta_S=%.5f\n', lambda_S, zeta_S);
fprintf('--------------------------------------------------\n\n');

%% Step 2: Define LSFs and Gradients in U-space

% We define anonymous functions for each LSF and its gradient.
% Each function takes a 4x1 vector 'u' as input.

% --- LSF g1 ---
% g1 = 2*M1 + 2*M3 - 4.5*S
g1_func = @(u) 2*exp(lambda_M + zeta_M*u(1)) + ...
               2*exp(lambda_M + zeta_M*u(3)) - ...
               4.5*exp(lambda_S + zeta_S*u(4));

grad_g1_func = @(u) [
    2 * exp(lambda_M + zeta_M*u(1)) * zeta_M;
    0;
    2 * exp(lambda_M + zeta_M*u(3)) * zeta_M;
    -4.5 * exp(lambda_S + zeta_S*u(4)) * zeta_S
];

% --- LSF g2 ---
% g2 = 2*M1 + M2 + M3 - 4.5*S
g2_func = @(u) 2*exp(lambda_M + zeta_M*u(1)) + ...
               exp(lambda_M + zeta_M*u(2)) + ...
               exp(lambda_M + zeta_M*u(3)) - ...
               4.5*exp(lambda_S + zeta_S*u(4));

grad_g2_func = @(u) [
    2 * exp(lambda_M + zeta_M*u(1)) * zeta_M;
    exp(lambda_M + zeta_M*u(2)) * zeta_M;
    exp(lambda_M + zeta_M*u(3)) * zeta_M;
    -4.5 * exp(lambda_S + zeta_S*u(4)) * zeta_S
];

% --- LSF g3 ---
% g3 = M1 + M2 + 2*M3 - 4.5*S
g3_func = @(u) exp(lambda_M + zeta_M*u(1)) + ...
               exp(lambda_M + zeta_M*u(2)) + ...
               2*exp(lambda_M + zeta_M*u(3)) - ...
               4.5*exp(lambda_S + zeta_S*u(4));

grad_g3_func = @(u) [
    exp(lambda_M + zeta_M*u(1)) * zeta_M;
    exp(lambda_M + zeta_M*u(2)) * zeta_M;
    2 * exp(lambda_M + zeta_M*u(3)) * zeta_M;
    -4.5 * exp(lambda_S + zeta_S*u(4)) * zeta_S
];

% --- LSF g4 ---
% g4 = M1 + 2*M2 + M3 - 4.5*S
g4_func = @(u) exp(lambda_M + zeta_M*u(1)) + ...
               2*exp(lambda_M + zeta_M*u(2)) + ...
               exp(lambda_M + zeta_M*u(3)) - ...
               4.5*exp(lambda_S + zeta_S*u(4));

grad_g4_func = @(u) [
    exp(lambda_M + zeta_M*u(1)) * zeta_M;
    2 * exp(lambda_M + zeta_M*u(2)) * zeta_M;
    exp(lambda_M + zeta_M*u(3)) * zeta_M;
    -4.5 * exp(lambda_S + zeta_S*u(4)) * zeta_S
];

%% Step 3: Run FORM for all mechanisms
% We call our helper function for each of the four LSFs

fprintf('Running FORM for each failure mode...\n');
[beta1, u_star1] = runHLRF(g1_func, grad_g1_func);
[beta2, u_star2] = runHLRF(g2_func, grad_g2_func);
[beta3, u_star3] = runHLRF(g3_func, grad_g3_func);
[beta4, u_star4] = runHLRF(g4_func, grad_g4_func);

% Store individual reliability indices in a vector
beta_vector = [beta1; beta2; beta3; beta4];

fprintf('...FORM runs complete.\n\n');
fprintf('--- Individual Component Results ---\n');
fprintf('Beta 1: %.4f\n', beta1);
fprintf('Beta 2: %.4f\n', beta2);
fprintf('Beta 3: %.4f\n', beta3);
fprintf('Beta 4: %.4f\n', beta4);

%% Step 4: Calculate Direction Cosine Vectors (alpha)

alpha1 = u_star1 / beta1;
alpha2 = u_star2 / beta2;
alpha3 = u_star3 / beta3;
alpha4 = u_star4 / beta4;

% Combine alpha vectors into a matrix for easier computation
alpha_matrix = [alpha1, alpha2, alpha3, alpha4];

%% Step 5: Calculate the Correlation Matrix (R)
% R_ij = alpha_i' * alpha_j (dot product)
R = alpha_matrix' * alpha_matrix;

fprintf('\n--- Correlation Matrix (R) ---\n');
disp(R);

%% Step 6: Compute System Reliability
% R_sys = Phi_4(beta_vector; R)
% We need the Statistics and Machine Learning Toolbox for mvncdf

% Note: mvncdf(X, mu, Sigma)
% X = [beta1, beta2, beta3, beta4]
% mu = [0, 0, 0, 0] (for reliability)
% Sigma = R (our correlation matrix)

% Check if the toolbox is available
if license('test', 'statistics_toolbox')
    % Set options for mvncdf to get a more accurate result
    options = statset('TolFun', 1e-10, 'MaxFunEvals', 1e6);
    
    R_sys = mvncdf(beta_vector, zeros(4,1), R, options);
    
    % The probability of failure for the series system is P(F) = 1 - R
    Pf_sys = 1 - R_sys;
    
    fprintf('\n--- System Reliability Results ---\n');
    fprintf('System Reliability (R_sys): %.8f\n', R_sys);
    fprintf('System Failure Probability (Pf_sys): %.4e\n', Pf_sys);
else
    fprintf('\n--- System Reliability Results ---\n');
    fprintf('Error: "mvncdf" function not found.\n');
    fprintf('Please ensure the "Statistics and Machine Learning Toolbox" is installed.\n');
end

fprintf('--------------------------------------------------\n');
