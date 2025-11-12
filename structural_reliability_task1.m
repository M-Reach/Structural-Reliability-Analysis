%% Structural Reliability

% Developed by: Rithi Reach, Mean
% Engineering Risk Analysis Group
% Technical University of Munich

%% 1. Gaussian Case (1 Point)
% This script computes the exact probability of failure for the LSF g3
% assuming all variables are Gaussian.

clc;
clear;
close all;

%% Step 1: Calculate Parameters for Basic Variables

% Given parameters from Table 1
mu_M = 200;  % Mean of M_i [tm]
cv_M = 0.15; % CV of M_i
mu_S = 50;   % Mean of S [tm]
cv_S = 0.40; % CV of S

% Calculate standard deviations and variances
sigma_M = mu_M * cv_M;
var_M = sigma_M^2;

sigma_S = mu_S * cv_S;
var_S = sigma_S^2;

fprintf('--- Basic Variable Parameters ---\n');
fprintf('Mean_M:     %.2f tm\n', mu_M);
fprintf('Std_M (sigma_M): %.2f tm\n', sigma_M);
fprintf('Var_M:      %.2f tm^2\n\n', var_M);
fprintf('Mean_S:     %.2f tm\n', mu_S);
fprintf('Std_S (sigma_S): %.2f tm\n', sigma_S);
fprintf('Var_S:      %.2f tm^2\n', var_S);
fprintf('----------------------------------\n\n');


%% Step 2: Calculate the Mean of the LSF (mu_G)

% LSF: G = M1 + M2 + 2*M3 - 4.5*S
% E[G] = E[M1] + E[M2] + 2*E[M3] - 4.5*E[S]
mu_G = mu_M + mu_M + 2*mu_M - 4.5*mu_S;

fprintf('--- LSF Mean Calculation ---\n');
fprintf('mu_G = E[M1+M2+2M3-4.5S]\n');
fprintf('mu_G = (%.0f) + (%.0f) + 2*(%.0f) - 4.5*(%.0f)\n', mu_M, mu_M, mu_M, mu_S);
fprintf('mu_G = %.2f tm\n', mu_G);
fprintf('----------------------------------\n\n');


%% Step 3: Calculate Variance, Beta, and Pf for Both Cases

% --- a. The capacities are uncorrelated ---

fprintf('--- Case (a): Uncorrelated Capacities (rho = 0) ---\n');

% Var[G] = (1)^2*Var[M1] + (1)^2*Var[M2] + (2)^2*Var[M3] + (-4.5)^2*Var[S]
var_G_a = (1)^2*var_M + (1)^2*var_M + (2)^2*var_M + (-4.5)^2*var_S;
% var_G_a = 6*var_M + 20.25*var_S; % Simplified form

sigma_G_a = sqrt(var_G_a);
beta_a = mu_G / sigma_G_a;

% Pf = Phi(-beta), where Phi is the standard normal CDF
Pf_a = normcdf(-beta_a);

fprintf('Var(G_a):   %.2f tm^2\n', var_G_a);
fprintf('Sigma(G_a): %.2f tm\n', sigma_G_a);
fprintf('Beta_a:     %.4f\n', beta_a);
fprintf('Pf_a:       %.3e\n', Pf_a);
fprintf('----------------------------------\n\n');


%% 
% --- b. The capacities have correlation rho_M = 0.25 ---

fprintf('--- Case (b): Correlated Capacities (rho = 0.25) ---\n');

rho_M = 0.25;

% Var[G] = Var(M1+M2+2M3) + Var(-4.5S)
% Var(M1+M2+2M3) = 6*Var_M + 2*Cov(M1,M2) + 2*Cov(M1,2M3) + 2*Cov(M2,2M3)
% = 6*Var_M + 2*rho*Var_M + 4*rho*Var_M + 4*rho*Var_M
% = 6*Var_M + 10*rho*Var_M
var_M_term_b = 6*var_M + 10*rho_M*var_M;
var_S_term_b = (-4.5)^2*var_S;

var_G_b = var_M_term_b + var_S_term_b;
sigma_G_b = sqrt(var_G_b);
beta_b = mu_G / sigma_G_b;

% Pf = Phi(-beta)
Pf_b = normcdf(-beta_b);

fprintf('Var(G_b):   %.2f tm^2\n', var_G_b);
fprintf('Sigma(G_b): %.2f tm\n', sigma_G_b);
fprintf('Beta_b:     %.4f\n', beta_b);
fprintf('Pf_b:       %.3e\n', Pf_b);
fprintf('----------------------------------\n\n');


