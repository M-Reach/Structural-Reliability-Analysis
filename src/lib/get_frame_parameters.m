function params = get_frame_parameters()
% get_frame_parameters Returns the probabilistic parameters for the
% elastoplastic frame structure (capacities M_i and load S).
%
% Developed by: Rithi Reach, Mean
% Engineering Risk Analysis Group, Technical University of Munich
%
% OUTPUT:
%   params - Struct containing physical moments (mean, CV, std, var) and
%            underlying normal parameters (lambda, zeta) for lognormal models.

% Physical variable parameters (Table 1)
params.mu_M = 200;  % Mean of plastic moment capacities M_i [tm]
params.cv_M = 0.15; % Coefficient of variation of M_i
params.mu_S = 50;   % Mean of load S [tm]
params.cv_S = 0.40; % Coefficient of variation of S

% Standard deviations and variances
params.sigma_M = params.mu_M * params.cv_M;
params.var_M   = params.sigma_M^2;

params.sigma_S = params.mu_S * params.cv_S;
params.var_S   = params.sigma_S^2;

% Lognormal distribution parameters: Y = ln(X) ~ N(lambda, zeta^2)
zeta_M_sq = log(params.cv_M^2 + 1);
params.zeta_M   = sqrt(zeta_M_sq);
params.lambda_M = log(params.mu_M) - 0.5 * zeta_M_sq;

zeta_S_sq = log(params.cv_S^2 + 1);
params.zeta_S   = sqrt(zeta_S_sq);
params.lambda_S = log(params.mu_S) - 0.5 * zeta_S_sq;

end
