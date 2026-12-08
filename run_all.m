%% Structural Reliability Analysis - Master Runner
% Runs all four reliability analysis tasks for the elastoplastic frame
% structure and prints a consolidated summary of results.
%
% Developed by: Rithi Reach, Mean
% Engineering Risk Analysis Group, Technical University of Munich

clc;
close all;

root_dir = fileparts(mfilename('fullpath'));
addpath(fullfile(root_dir, 'src', 'lib'));
addpath(fullfile(root_dir, 'src', 'tasks'));

res1 = task1_gaussian_exact();
res2 = task2_form_single_mode();
res3 = task3_series_system_mc();
res4 = task4_series_system_form();

fprintf('==================================================\n');
fprintf('Consolidated Summary\n');
fprintf('==================================================\n');
fprintf('Task 1a (Gaussian g3, rho=0.00): beta = %.4f, Pf = %.4e\n', ...
    res1.uncorrelated.beta, res1.uncorrelated.Pf);
fprintf('Task 1b (Gaussian g3, rho=0.25): beta = %.4f, Pf = %.4e\n', ...
    res1.correlated.beta, res1.correlated.Pf);
fprintf('Task 2  (FORM g2, Lognormal):    beta = %.4f, Pf = %.4e\n', ...
    res2.beta, res2.Pf);
fprintf('Task 3  (Series System MC):      Pf   = %.4e (CV = %.2f%%)\n', ...
    res3.Pf_est, res3.CV_Pf_est * 100);
fprintf('Task 4  (Series System FORM):    Pf   = %.4e\n', res4.Pf_sys);
fprintf('==================================================\n');
