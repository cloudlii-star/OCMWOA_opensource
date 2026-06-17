function [Leader_pos, Convergence_curve, FEs] = OCMWOA(SearchAgents_no, Max_iter, lb, ub, dim, fobj)
%OCMWOA  Orthogonal Learning and Collaborative Subspace Mutation Enhanced
%        Whale Optimization Algorithm
%
%   [Leader_pos, Convergence_curve] = OCMWOA(SearchAgents_no, Max_iter, lb, ub, dim, fobj)
%
%   Inputs:
%       SearchAgents_no - Population size (number of whales)
%       Max_iter        - Maximum number of iterations (the main loop is governed
%                         by the iteration counter t, consistent with the paper)
%       lb              - Lower bound (scalar or 1-by-dim vector)
%       ub              - Upper bound (scalar or 1-by-dim vector)
%       dim             - Problem dimensionality
%       fobj            - Handle to the objective/fitness function
%
%   Outputs:
%       Leader_pos        - Best solution found
%       Convergence_curve - Best fitness recorded at each iteration
%       FEs               - (optional) total number of objective evaluations

disp('OCMWOA')
% initialize position vector and score for the leader
Leader_pos=zeros(1,dim);
Leader_score=inf; %change this to -inf for maximization problems


%Initialize the positions of search agents
Positions=initialization(SearchAgents_no,dim,ub,lb);
all_fitness=inf*ones(SearchAgents_no,1);
pb = Positions;
pb_fitness = all_fitness;
N = SearchAgents_no;

Convergence_curve=[];
thr = 0;
Q1=3;
F1=5;

FEs=0;  % informational only: total objective evaluations consumed
tps = ThompsonSampling(2); 
mu_CR = 0.5;
S_CR = [];

state=zeros(1,N);

% Main loop -- governed by the iteration counter t (Algorithm 3: while t <= MaxIter)
for t=1:Max_iter

    for i=1:size(Positions,1)
        % Return back the search agents that go beyond the boundaries of the search space
        Flag4ub=Positions(i,:)>ub;
        Flag4lb=Positions(i,:)<lb;
        Positions(i,:)=(Positions(i,:).*(~(Flag4ub+Flag4lb)))+ub.*Flag4ub+lb.*Flag4lb;
        % Calculate objective function for each search agent
        fitness = fobj(Positions(i,:));
        all_fitness(i) = fitness;
        FEs = FEs + 1;

        % Update the leader
        if fitness<Leader_score % Change this to > for maximization problem
            Leader_score=fitness; % Update alpha
            Leader_pos=Positions(i,:);
        else
            thr = thr + 1;
        end
        if all_fitness(i)<pb_fitness(i)
            pb(i,:)=Positions(i,:);
            pb_fitness(i)=all_fitness(i);
            state(i) = 0;
        else
            state(i) = state(i)+1;
        end
    end

    X = pb;

     %============== CSM: Collaborative Subspace Mutation (Eq.(19)-(31)) =============
     %== Attention-Guided Subspace Selection (Eq.(21)-(22)) ==
    interaction_weights = zeros(dim, 1);  % Eq.(21): cosine-similarity-based interaction strength
    for k = 1:dim
        for j = 1:dim
            if k ~= j
                cos_sim = dot(X(:, k), X(:, j)) / (norm(X(:, k)) * norm(X(:, j)) + eps);
                interaction_weights(k) = interaction_weights(k) + abs(cos_sim);
            end
        end
    end
    interaction_weights = (interaction_weights - min(interaction_weights)) / (max(interaction_weights) - min(interaction_weights) + eps);  % Eq.(22): min-max normalization
    %===========================================================
    %=== Collaborative Mutation (Eq.(24)-(29)) ===
    for i = 1:N
        if state(i)>=1
            selected = tps.select();
            rd = dynamic_parameters(t, Max_iter, dim);
            lambda = 0.1 + 0.2 * (1 - t / Max_iter); % Eq.(27): adaptive lambda (additive form; lambda in [0.1, 0.3])
            delta = rand()*pi;
            [CR] = adapt_parameters(mu_CR);
            x = X(i,:);

            attn_weights = interaction_weights';

            num_positive = sum(attn_weights >0);
            if num_positive < rd
                dims = randperm(dim, rd);
            else
                positive_indices = find(attn_weights > 0);
                positive_weights = attn_weights(positive_indices); 
                dims = datasample(positive_indices, rd, 'Replace', false, 'Weights', positive_weights);
            end

            A=randperm(N);
            A(A==i)=[];
            a=A(1);b=A(2);c=A(3);

            attn_weights1 = softmax(attn_weights(dims)); 
            lambda = lambda * (1 + var(attn_weights1));

            if selected == 1  % Rotational Mutation: Eq.(24)-(27)
                A = diag(sqrt(attn_weights1)) * randn(rd); % Eq.(24): attention-weighted random matrix
                [Q, ~] = qr(A); % Eq.(25): QR decomposition for rotation matrix
                R = Q * diag(cos(delta));  % Eq.(25): rotation matrix
                % Eq.(26): rotational mutation update

                y = X(i,:);
                y(dims) = (1 - lambda)*X(i,dims) * R + lambda*(Leader_pos(dims))*R; % Eq.(26)
                y=max(y,lb);y=min(y,ub);
            else  % Linear Mutation: Eq.(28)
                y = X(i,:);
                F = 0.5*(1+rand); % scaling factor
                y(dims) = X(a,dims) + F*(X(b,dims) - X(c,dims)) + lambda*(Leader_pos(dims) - X(a,dims)); % Eq.(28): linear (DE) mutation
                y=max(y,lb);y=min(y,ub);
            end

             % Crossover: Eq.(29)
            z = X(i,:);
            j0=randi([1,rd]);
            for k=1:rd 
                j = dims(k);
                if k==j0 || rand<=CR 
                    if (Leader_pos(j)-X(i,j))*(y(j)-X(i,j)) > 0  % Eq.(29): advantageous direction
                        z(j) = y(j) + 0.1*(Leader_pos(j)-X(i,j));
                    else
                        z(j) = y(j);
                    end
                else
                    z(j)=x(j);
                end
            end
            M = z;

            Fitnessm = fobj(M);
            FEs = FEs + 1;
            if Fitnessm < pb_fitness(i)
                improvement = (pb_fitness(i) - Fitnessm) / (abs(pb_fitness(i)) + eps); % Eq.(23): relative improvement
                reward = 1 + 10 * improvement; % Eq.(23): reward for Thompson selector
                pb_fitness(i) = Fitnessm;
                pb(i, :) = M;
            else
                reward = -0.5; % Eq.(23): penalty for Thompson selector
            end
            if Fitnessm < Leader_score
                S_CR = [S_CR CR];
                if ~isempty(S_CR)
                    mu_CR = (1-0.1)*mu_CR + 0.1*mean(S_CR); % Eq.(30): update CR mean
                end
                Leader_score = Fitnessm;
                Leader_pos = M;
            end

            tps.update(selected, reward);
            state(i)=0;
        end
    end
    %============== CSM: Collaborative Subspace Mutation (Eq.(19)-(31)) =============


    nl = thr / (size(Positions, 1));
    p_min = 0.7;
    p_max = 0.9;
    pp = p_min+(t/Max_iter)*(p_max-p_min); % Eq.(17): OL triggering probability p_OL


    a=2-t*((2)/Max_iter); % Eq.(5): a decreases linearly from 2 to 0

    % Eq.(7): a2 controls the spiral parameter l (a2 in [-1,-2]); mirrors the official WOA reference code
    a2=-1+t*((-1)/Max_iter);

    % Update the Position of search agents
    for i=1:size(Positions,1)
        r1=rand(); % r1 is a random number in [0,1]
        r2=rand(); % r2 is a random number in [0,1]

        A=2*a*r1-a;  % Eq.(3)
        C=2*r2;      % Eq.(4)

        b=1;               % Eq.(7)
        l=(a2-1)*rand+1;   % Eq.(7)

        p = rand();        % Eq.(8)

        for j=1:size(Positions,2)
            if p<0.5
                if abs(A)>=1
                    rand_leader_index = floor(SearchAgents_no*rand()+1);
                    X_rand = Positions(rand_leader_index, :);
                    D_X_rand=abs(C*X_rand(j)-Positions(i,j)); % Eq.(9)
                    temp=X_rand(j)-A*D_X_rand;      % Eq.(10)
                elseif abs(A)<1
                    D_Leader=abs(C*Leader_pos(j)-Positions(i,j)); % Eq.(1)
                    temp=Leader_pos(j)-A*D_Leader;      % Eq.(2)
                end
            elseif p>=0.5
                distance2Leader=abs(Leader_pos(j)-Positions(i,j));
                temp=distance2Leader*exp(b.*l).*cos(l.*2*pi)+Leader_pos(j); % Eq.(7)
            end

            Positions(i,j)=temp;
        end
        %============== OL: Orthogonal Learning (Eq.(11)-(18)) ==============
        if nl * rand() > pp
            [ k1,k2,k3 ] = GetRan3( i,N );
            k4 = randi(N);
            r1 = 0.2 * (1 - t/Max_iter) + 0.2;
            r2 = 0.5 + 0.5 * rand;
            T = Leader_pos + r1*(pb(k1,:)-pb(k2,:)) + r2*(pb(k3,:)-pb(k4,:)); % Eq.(18): OL reference individual X_t
            [OLPosition,OLFitness] = Con_OEDCanSolution2_woa(pb(i,:),T,dim,Q1,F1,fobj); % Eq.(11)-(16): Orthogonal Experimental Design

            if OLFitness<pb_fitness(i)
                pb_fitness(i) = OLFitness;
                pb(i,:) = OLPosition;
            end
            if OLFitness<Leader_score
                Leader_score = OLFitness;
                Leader_pos = OLPosition;
            end
        end
        %============== OL: Orthogonal Learning (Eq.(11)-(18)) ==============
    end


    Convergence_curve(t)=Leader_score;
    thr = 0;
end
end

function rd = dynamic_parameters(t, Max_iter, dim)  % Eq.(19)-(20): dynamic subspace size
    progress = t / Max_iter;
    rd_max = 0.5;
    rd_min = 0.05;

    rd = dim*(rd_min + (rd_max-rd_min) * ((1 - progress)));
    rd = ceil(rd*(1+0.1*tan(pi*(rand()-0.5))));
    rd = max(2, min(rd, dim));rd = min(rd, 5000);
end


function s = softmax(x)
    e_x = exp(x - max(x));
    s = e_x / sum(e_x);
end

function [CR] = adapt_parameters(mu_CR)  % Eq.(31): adaptive CR sampling
    CR = mu_CR + 0.1*tan(pi*(rand()-0.5)); % Eq.(31)
    CR = min(max(CR, 0.2), 1);
end
