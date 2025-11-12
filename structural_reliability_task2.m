%% Structural Reliability

% Developed by: Rithi Reach, Mean
% Engineering Risk Analysis Group
% Technical University of Munich

%% 2. FORM (2 Points)
% Structural Reliability - FORM Analysis for LSF g2
% This script computes the reliability index (beta), failure probability (Pf),
% and direction cosines (alpha) for LSF g2 using FORM.

% LSF: g2(M1, M2, M3, S) = 2*M1 + M2 + M3 - 4.5*S
% Variables are uncorrelated and lognormally distributed.

clc;
clear;
close all;

%% Step 1: Define Physical Variable Parameters (from Table 1)

% Capacities (M_i)
mu_M = 200;  % Mean of M_i
cv_M = 0.15; % CV of M_i

% Load (S)
mu_S = 50;   % Mean of S
cv_S = 0.40; % CV of S

fprintf('--- Physical Variable Parameters ---\n');
fprintf('Capacities M_i: Mean=%.2f, CV=%.2f\n', mu_M, cv_M);
fprintf('Load S:         Mean=%.2f, CV=%.2f\n', mu_S, cv_S);

%% Step 2: Find Lognormal Distribution Parameters (lambda, zeta)
% We find the parameters of the underlying normal distribution Y = ln(X)
% Y ~ N(lambda, zeta^2)

% For M_i
zeta_M_sq = log(cv_M^2 + 1);
zeta_M = sqrt(zeta_M_sq);
lambda_M = log(mu_M) - 0.5 * zeta_M_sq;

% For S
zeta_S_sq = log(cv_S^2 + 1);
zeta_S = sqrt(zeta_S_sq);
lambda_S = log(mu_S) - 0.5 * zeta_S_sq;

fprintf('\n--- Lognormal (Underlying Normal) Parameters ---\n');
fprintf('Capacities M_i: lambda_M=%.5f, zeta_M=%.5f\n', lambda_M, zeta_M);
fprintf('Load S:         lambda_S=%.5f, zeta_S=%.5f\n', lambda_S, zeta_S);


%% Step 3 & 4: HLRF Algorithm to Find Design Point u*
fprintf('\n--- HLRF Iteration Started ---\n');

% Iteration parameters
tolerance = 1e-6;
max_iterations = 100;
u = [0; 0; 0; 0]; % Initial guess for u* (U1, U2, U3, U4) at the origin

for k = 1:max_iterations
    
    % Store old u for convergence check
    u_old = u;
    
    % --- Step 4a: Transform U-space to X-space ---
    M1 = exp(lambda_M + zeta_M * u(1));
    M2 = exp(lambda_M + zeta_M * u(2));
    M3 = exp(lambda_M + zeta_M * u(3));
    S  = exp(lambda_S + zeta_S * u(4));
    
    % --- Step 4b: Calculate LSF g_k ---
    g_k = 2*M1 + M2 + M3 - 4.5*S;
    
    % --- Step 4c: Calculate Gradient in U-space (grad_g_u) ---
    % Using chain rule: d(g)/d(Ui) = d(g)/d(Xi) * d(Xi)/d(Ui)
    % d(Xi)/d(Ui) = exp(lambda_i + zeta_i * Ui) * zeta_i = Xi * zeta_i
    
    grad_g_u = zeros(4, 1); % Column vector
    grad_g_u(1) = (2)   * (M1 * zeta_M); % d(g)/d(U1)
    grad_g_u(2) = (1)   * (M2 * zeta_M); % d(g)/d(U2)
    grad_g_u(3) = (1)   * (M3 * zeta_M); % d(g)/d(U3)
    grad_g_u(4) = (-4.5) * (S * zeta_S); % d(g)/d(U4)
    
    % Calculate norm of the gradient
    norm_grad = norm(grad_g_u);
    
    % --- Step 4d: Calculate New Point u(k+1) ---
    % HLRF update formula
    u = (grad_g_u' * u - g_k) / (norm_grad^2) * grad_g_u;
    
    % Display iteration status
    fprintf('Iter %2d: g(u)=%.4e, beta=%.4f\n', k, g_k, norm(u));
    
    % --- Step 4e: Check Convergence ---
    if norm(u - u_old) < tolerance
        fprintf('Convergence achieved after %d iterations.\n', k);
        break;
    end
end

if k == max_iterations
    fprintf('Warning: Maximum iterations reached without convergence.\n');
end

% The converged point is the design point u*
u_star = u;


%% Step 5: Calculate Final Results (beta, Pf, alpha)

fprintf('\n--- FORM Results ---\n');

% 1. Design Point (u*)
fprintf('Design Point u* = [%.4f, %.4f, %.4f, %.4f]\n', ...
    u_star(1), u_star(2), u_star(3), u_star(4));

% Design Point in Physical Space (x*)
x_star = [
    exp(lambda_M + zeta_M * u_star(1)); % M1*
    exp(lambda_M + zeta_M * u_star(2)); % M2*
    exp(lambda_M + zeta_M * u_star(3)); % M3*
    exp(lambda_S + zeta_S * u_star(4))  % S*
];
fprintf('Design Point x* = [M1:%.2f, M2:%.2f, M3:%.2f, S:%.2f]\n\n', ...
    x_star(1), x_star(2), x_star(3), x_star(4));


% 2. Reliability Index (beta)
% beta is the distance from the origin to the design point
beta = norm(u_star);
fprintf('Reliability Index (beta): %.4f\n', beta);

% 3. Failure Probability (Pf)
% Pf = Phi(-beta)
Pf = normcdf(-beta);
fprintf('Failure Probability (Pf): %.4e\n', Pf);

% 4. Direction Cosines / Sensitivities (alpha)
% alpha = u* / ||u*|| = u* / beta
alpha = u_star / beta;
fprintf('Direction Cosines (alpha):\n');
fprintf('  alpha_M1: % .4f (%.2f %%)\n', alpha(1), alpha(1)^2 * 100);
fprintf('  alpha_M2: % .4f (%.2f %%)\n', alpha(2), alpha(2)^2 * 100);
fprintf('  alpha_M3: % .4f (%.2f %%)\n', alpha(3), alpha(3)^2 * 100);
fprintf('  alpha_S:  % .4f (%.2f %%)\n', alpha(4), alpha(4)^2 * 100);
fprintf('----------------------------------\n');