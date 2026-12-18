function [beta, u_star, info] = runHLRF(g_func, grad_g_func, options)
% runHLRF Performs the Hasofer-Lind-Rackwitz-Fiessler (HLRF) algorithm
% to find the FORM design point in standard normal space (U-space).
%
% Developed by: Rithi Reach, Mean
% Engineering Risk Analysis Group, Technical University of Munich
%
% SYNTAX:
%   [beta, u_star] = runHLRF(g_func, grad_g_func)
%   [beta, u_star, info] = runHLRF(g_func, grad_g_func, options)
%
% INPUTS:
%   g_func      - Function handle for the limit state function g(u)
%   grad_g_func - Function handle for the U-space gradient grad_g(u)
%   options     - (Optional) Struct with fields:
%                   u0             Initial guess vector (default: zeros(4, 1))
%                   tolerance      Convergence tolerance (default: 1e-6)
%                   max_iterations Maximum iterations (default: 100)
%                   verbose        Print per-iteration log (default: false)
%
% OUTPUTS:
%   beta        - Reliability index (Euclidean norm of u_star)
%   u_star      - Design point in standard normal space
%   info        - Struct with convergence metadata (iterations, converged, g_final)

if nargin < 3 || isempty(options)
    options = struct();
end

if isfield(options, 'u0'),             u = options.u0(:);                      else, u = zeros(4, 1); end
if isfield(options, 'tolerance'),      tolerance = options.tolerance;          else, tolerance = 1e-6; end
if isfield(options, 'max_iterations'), max_iterations = options.max_iterations; else, max_iterations = 100; end
if isfield(options, 'verbose'),        verbose = options.verbose;              else, verbose = false; end

converged = false;
g_k = NaN;
beta_history = zeros(max_iterations, 1);
g_history    = zeros(max_iterations, 1);
step_history = zeros(max_iterations, 1);
u_history    = zeros(numel(u), max_iterations);

for k = 1:max_iterations
    u_old = u;

    g_k = g_func(u);
    grad_g_u = grad_g_func(u);
    norm_grad = norm(grad_g_u);

    if norm_grad < eps
        warning('runHLRF:NearZeroGradient', 'Gradient norm is near zero; stopping HLRF iteration.');
        break;
    end

    % HLRF update step
    u = (grad_g_u' * u - g_k) / (norm_grad^2) * grad_g_u;
    step_norm = norm(u - u_old);

    beta_history(k) = norm(u);
    g_history(k)    = g_k;
    step_history(k) = step_norm;
    u_history(:, k) = u;

    if verbose
        fprintf('Iter %2d: g(u)=%.4e, beta=%.4f\n', k, g_k, norm(u));
    end

    if step_norm < tolerance
        converged = true;
        if verbose
            fprintf('Convergence achieved after %d iterations.\n', k);
        end
        break;
    end
end

if ~converged
    fprintf('Warning: Max iterations (%d) reached without convergence for LSF: %s\n', ...
        max_iterations, func2str(g_func));
end

u_star = u;
beta = norm(u_star);

info = struct( ...
    'iterations', k, ...
    'converged', converged, ...
    'g_final', g_func(u_star), ...
    'beta_history', beta_history(1:k), ...
    'g_history', g_history(1:k), ...
    'step_history', step_history(1:k), ...
    'u_history', u_history(:, 1:k) ...
);

end
