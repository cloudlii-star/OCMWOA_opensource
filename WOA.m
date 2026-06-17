% =========================================================================
% WOA  --  Standard Whale Optimization Algorithm (baseline for comparison)
%   S. Mirjalili and A. Lewis, "The Whale Optimization Algorithm,"
%   Advances in Engineering Software, vol. 95, pp. 51-67, 2016.
%   doi: 10.1016/j.advengsoft.2016.01.008
% =========================================================================
% Comments are tagged with the equation numbers of the WOA section of the
% OCMWOA paper (Eqs. (1)-(10)), to be consistent with OCMWOA.m. The main loop
% is governed by the iteration counter t, consistent with the paper.
% =========================================================================
function [Leader_pos, Convergence_curve, FEs] = WOA(SearchAgents_no, Max_iter, lb, ub, dim, fobj)

% initialize position vector and score for the leader
Leader_pos = zeros(1, dim);
Leader_score = inf; % change this to -inf for maximization problems

% Initialize the positions of search agents
Positions = initialization(SearchAgents_no, dim, ub, lb);

Convergence_curve = [];
FEs = 0;  % informational only: total objective evaluations consumed

% Main loop -- governed by the iteration counter t
for t = 1:Max_iter
    for i = 1:size(Positions,1)

        % Return back the search agents that go beyond the boundaries of the search space
        Flag4ub = Positions(i,:) > ub;
        Flag4lb = Positions(i,:) < lb;
        Positions(i,:) = (Positions(i,:).*(~(Flag4ub+Flag4lb))) + ub.*Flag4ub + lb.*Flag4lb;

        % Calculate objective function for each search agent
        fitness = fobj(Positions(i,:));
        FEs = FEs + 1;
        % Update the leader
        if fitness < Leader_score % change this to > for maximization problem
            Leader_score = fitness;
            Leader_pos = Positions(i,:);
        end

    end

    a = 2 - t*((2)/Max_iter); % Eq.(5): a decreases linearly from 2 to 0

    % Eq.(7): a2 controls the spiral parameter l (a2 in [-1,-2]); mirrors the official WOA reference code
    a2 = -1 + t*((-1)/Max_iter);

    % Update the position of search agents
    for i = 1:size(Positions,1)
        r1 = rand(); % r1 is a random number in [0,1]
        r2 = rand(); % r2 is a random number in [0,1]

        A = 2*a*r1 - a;  % Eq.(3)
        C = 2*r2;        % Eq.(4)

        b = 1;                % Eq.(7): spiral shape constant
        l = (a2-1)*rand + 1;  % Eq.(7): spiral parameter l

        p = rand();           % Eq.(8)

        for j = 1:size(Positions,2)

            if p < 0.5
                if abs(A) >= 1
                    rand_leader_index = floor(SearchAgents_no*rand() + 1);
                    X_rand = Positions(rand_leader_index, :);
                    D_X_rand = abs(C*X_rand(j) - Positions(i,j));          % Eq.(9)
                    Positions(i,j) = X_rand(j) - A*D_X_rand;                % Eq.(10)
                elseif abs(A) < 1
                    D_Leader = abs(C*Leader_pos(j) - Positions(i,j));      % Eq.(1)
                    Positions(i,j) = Leader_pos(j) - A*D_Leader;           % Eq.(2)
                end
            elseif p >= 0.5
                distance2Leader = abs(Leader_pos(j) - Positions(i,j));
                Positions(i,j) = distance2Leader*exp(b.*l).*cos(l.*2*pi) + Leader_pos(j);  % Eq.(7)
            end

        end
    end
    Convergence_curve(t) = Leader_score;
end
end
