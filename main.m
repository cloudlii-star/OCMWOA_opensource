% =========================================================================
% main.m  -- Convergence comparison: standard WOA vs. proposed OCMWOA
%   Orthogonal Learning and Collaborative Subspace Mutation Enhanced
%   Whale Optimization Algorithm
% =========================================================================
% Runs both algorithms on the same benchmark under the same iteration budget
% and the same random seed, then plots their convergence curves together.
% The search loop is governed by the iteration counter t (Max_iter), exactly
% as in the paper. A running FEs counter is also reported, to show the number
% of objective evaluations each algorithm consumes.
% =========================================================================

clear; clc; close all;

%% ---------- Algorithm Settings ----------
SearchAgents_no = 30;   % Population size
Max_iter        = 500;  % Maximum number of iterations
dim             = 30;   % Problem dimension

%% ---------- Benchmark Function ----------
% Pick a test function via f_idx.
%   1 = Rotated Rastrigin (multimodal + non-separable; CEC2017-style. Hardest
%                         of the set -- the WOA-vs-OCMWOA gap is largest here,
%                         which is exactly what the CSM rotational mutation is
%                         designed for)
%   2 = Rosenbrock        (curved valley, non-convex)
%   3 = Rastrigin         (multimodal, separable)
%   4 = Shifted Sphere    (unimodal)
f_idx = 1;

% Fixed orthogonal rotation for the rotated test function. Generated once with
% a fixed seed so the landscape is reproducible; the search seed is reset
% separately before each run for a fair comparison.
rng(1);
[Rot, ~] = qr(randn(dim));
shift_r  = 20 * ones(1, dim);

switch f_idx
    case 1   % Rotated Rastrigin
        lb    = -100  * ones(1, dim);
        ub    =  100  * ones(1, dim);
        yrot  = @(x) Rot * (x.' - shift_r.');
        fobj  = @(x) 10*dim + sum( yrot(x).^2 - 10*cos(2*pi*yrot(x)) );
        func_name = 'Rotated Rastrigin';
    case 2   % Rosenbrock
        lb    = -30   * ones(1, dim);
        ub    =  30   * ones(1, dim);
        fobj  = @(x) sum(100*(x(2:end) - x(1:end-1).^2).^2 + (1 - x(1:end-1)).^2);
        func_name = 'Rosenbrock';
    case 3   % Rastrigin
        lb    = -5.12 * ones(1, dim);
        ub    =  5.12 * ones(1, dim);
        fobj  = @(x) 10*dim + sum(x.^2 - 10*cos(2*pi*x));
        func_name = 'Rastrigin';
    case 4   % Shifted Sphere
        sh    = -100  * ones(1, dim);
        lb    = -100  * ones(1, dim);
        ub    =  100  * ones(1, dim);
        fobj  = @(x) sum((x - sh).^2);
        func_name = 'Shifted Sphere';
    otherwise
        error('Unknown f_idx. Use 1 (Rotated Rastrigin), 2 (Rosenbrock), 3 (Rastrigin), or 4 (Sphere).');
end

%% ---------- Run WOA (baseline) ----------
fprintf('==========================================\n');
fprintf('  WOA  vs  OCMWOA  -- Convergence Demo\n');
fprintf('==========================================\n');
fprintf('Test function : %s\n', func_name);
fprintf('Dimension     : %d\n', dim);
fprintf('Pop size      : %d\n', SearchAgents_no);
fprintf('Max iterations: %d\n', Max_iter);
fprintf('------------------------------------------\n');

rng(42);  % same seed for a fair, reproducible comparison
[~, curve_woa, fes_woa] = WOA(SearchAgents_no, Max_iter, lb, ub, dim, fobj);
fprintf('WOA    best fitness : %.6e   (FEs = %d)\n', curve_woa(end), fes_woa);

%% ---------- Run OCMWOA ----------
rng(42);
[~, curve_ocm, fes_ocm] = OCMWOA(SearchAgents_no, Max_iter, lb, ub, dim, fobj);
fprintf('OCMWOA best fitness : %.6e   (FEs = %d)\n', curve_ocm(end), fes_ocm);
fprintf('------------------------------------------\n');

%% ---------- Plot Convergence Curves ----------
% Both curves are recorded once per iteration, over the same Max_iter budget,
% so they are directly comparable on the iteration axis. Use max(curve, eps)
% so that a fitness of exactly 0 still renders on the log scale.
figure('Color', 'w', 'Position', [200 200 780 540]);
semilogy(1:numel(curve_woa), max(curve_woa, eps), '-o', ...
         'LineWidth', 1.7, 'Color', [0.20 0.45 0.75], ...
         'MarkerSize', 4.5, 'MarkerIndices', 1:ceil(numel(curve_woa)/15):numel(curve_woa));
hold on;
semilogy(1:numel(curve_ocm), max(curve_ocm, eps), '-s', ...
         'LineWidth', 1.7, 'Color', [0.85 0.25 0.25], ...
         'MarkerSize', 4.5, 'MarkerIndices', 1:ceil(numel(curve_ocm)/15):numel(curve_ocm));
hold off;
grid on; box on;
xlabel('Iteration');
ylabel('Best Fitness (log scale)');
title(sprintf('WOA vs OCMWOA on %s (D = %d)', func_name, dim));
legend({'WOA', 'OCMWOA'}, 'Location', 'northeast', 'NumColumns', 1);

fprintf('==========================================\n');
fprintf('  Done!\n');
fprintf('==========================================\n');
