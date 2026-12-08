function lsf = get_lsf_definitions(params)
% get_lsf_definitions Returns the four collapse mechanism limit state
% functions (g1-g4) and their U-space gradients for lognormal uncorrelated
% basic variables [M1, M2, M3, S].
%
% Developed by: Rithi Reach, Mean
% Engineering Risk Analysis Group, Technical University of Munich
%
% Limit state functions (physical space):
%   g1 = 2*M1 + 2*M3 - 4.5*S
%   g2 = 2*M1 + M2 + M3 - 4.5*S
%   g3 = M1 + M2 + 2*M3 - 4.5*S
%   g4 = M1 + 2*M2 + M3 - 4.5*S
%
% INPUT:
%   params - (Optional) Parameter struct from get_frame_parameters()
%
% OUTPUT:
%   lsf    - Struct with U-space LSF handles (g1..g4, g), gradient handles
%            (grad_g1..grad_g4, grad_g), U-to-X transform (u_to_x), and
%            vectorized physical-space evaluator (eval_physical).

if nargin < 1 || isempty(params)
    params = get_frame_parameters();
end

lM = params.lambda_M;
zM = params.zeta_M;
lS = params.lambda_S;
zS = params.zeta_S;

% Linear coefficients [c_M1, c_M2, c_M3, c_S] for each failure mode
coeffs = [
    2, 0, 2, -4.5;  % g1
    2, 1, 1, -4.5;  % g2
    1, 1, 2, -4.5;  % g3
    1, 2, 1, -4.5   % g4
];

lsf.coeffs = coeffs;

% Transformation from standard normal space U to physical space X
lsf.u_to_x = @(u) [
    exp(lM + zM * u(1));
    exp(lM + zM * u(2));
    exp(lM + zM * u(3));
    exp(lS + zS * u(4))
];

% Build U-space LSF and gradient function handles for each mode
zeta_vec = [zM; zM; zM; zS];
lsf.g      = cell(4, 1);
lsf.grad_g = cell(4, 1);

for i = 1:4
    c = coeffs(i, :)';
    lsf.g{i}      = @(u) c' * lsf.u_to_x(u);
    lsf.grad_g{i} = @(u) (c .* zeta_vec) .* lsf.u_to_x(u);
end

lsf.g1 = lsf.g{1};  lsf.grad_g1 = lsf.grad_g{1};
lsf.g2 = lsf.g{2};  lsf.grad_g2 = lsf.grad_g{2};
lsf.g3 = lsf.g{3};  lsf.grad_g3 = lsf.grad_g{3};
lsf.g4 = lsf.g{4};  lsf.grad_g4 = lsf.grad_g{4};

% Vectorized physical-space evaluator for Monte Carlo simulation
lsf.eval_physical = @(M1, M2, M3, S) deal( ...
    coeffs(1,1)*M1 + coeffs(1,2)*M2 + coeffs(1,3)*M3 + coeffs(1,4)*S, ...
    coeffs(2,1)*M1 + coeffs(2,2)*M2 + coeffs(2,3)*M3 + coeffs(2,4)*S, ...
    coeffs(3,1)*M1 + coeffs(3,2)*M2 + coeffs(3,3)*M3 + coeffs(3,4)*S, ...
    coeffs(4,1)*M1 + coeffs(4,2)*M2 + coeffs(4,3)*M3 + coeffs(4,4)*S ...
);

end
