%% Structural Reliability

% Developed by: Rithi Reach, Mean
% Engineering Risk Analysis Group
% Technical University of Munich

%% 

function [beta, u_star] = runHLRF(g_func, grad_g_func)
% runHLRF: Performs the HLRF algorithm to find the design point.
%
% INPUTS:
%   g_func:      Function handle for the LSF g(u). E.g., @(u) ...
%   grad_g_func: Function handle for the gradient of g(u). E.g., @(u) ...
%
% OUTPUTS:
%   beta:    The calculated reliability index (norm of u*)
%   u_star:  The design point vector [u1*; u2*; u3*; u4*]

% Iteration parameters
tolerance = 1e-6;
max_iterations = 100;
u = [0; 0; 0; 0]; % Initial guess for u* (U1, U2, U3, U4) at the origin

for k = 1:max_iterations
    
    % Store old u for convergence check
    u_old = u;
    
    % Calculate LSF value at current point
    g_k = g_func(u);
    
    % Calculate gradient vector at current point
    grad_g_u = grad_g_func(u);
    
    % Calculate norm of the gradient
    norm_grad = norm(grad_g_u);
    
    if norm_grad < eps % Avoid division by zero if gradient is tiny
        warning('Gradient is near zero, HLRF may fail.');
        break;
    end
    
    % HLRF update formula
    u = (grad_g_u' * u - g_k) / (norm_grad^2) * grad_g_u;
    
    % Check Convergence
    if norm(u - u_old) < tolerance
        break;
    end
end

if k == max_iterations
    fprintf('Warning: Max iterations reached for LSF: %s\n', func2str(g_func));
end

% The converged point is the design point
u_star = u;
beta = norm(u_star);

end