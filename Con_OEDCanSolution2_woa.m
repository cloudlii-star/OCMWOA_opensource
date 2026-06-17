function [ BestPosition,BestFitness,FEs ] = Con_OEDCanSolution2_woa( Xi,gBest,dim,Q,F,fobj)  % Eq.(11)-(16): Orthogonal Experimental Design
% ( Positions(i,:),T,dim,Q,F, AA,trn,vald,classifierFhd);
%UNTITLED3 此处显示有关此函数的摘要
%   此处显示详细说明
FEs = 0;
[ L,M ] = Get_QDOA(Q,F);  % Eq.(14): generate orthogonal array OA = L_M(Q^F)
BestPosition=zeros(1,dim);
BestFitness=inf;
UB=max(Xi,gBest);  % Eq.(12): upper bound
LB=min(Xi,gBest);  % Eq.(13): lower bound
Position = zeros(M,F);
if dim>F
    a=2:dim-1;
    b=randperm(length(a));
    K=a(b(1:F-1));
    K=sort(K);
    for i=1:M
        for j=1:F
            if j==1
                Position(i,1:K(j))=LB(1:K(j))+(L(i,j)-1)*(UB(1:K(j))-LB(1:K(j)))./(Q-1);  % Eq.(11): level generation
            elseif j==F
                Position(i,K(j-1)+1:dim)=LB(K(j-1)+1:dim)+(L(i,j)-1)*(UB(K(j-1)+1:dim)-LB(K(j-1)+1:dim))./(Q-1);
            else
                Position(i,K(j-1)+1:K(j))=LB(K(j-1)+1:K(j))+(L(i,j)-1)*(UB(K(j-1)+1:K(j))-LB(K(j-1)+1:K(j)))./(Q-1);
            end
        end
       FEs = FEs + 1;
       Fitness(1,i)=fobj( Position(i,:));
%          for c = 1:dim
%             xx=sigmf(Position(i,c),[10 0.5]);
%             if xx<rand
%                 xx=0;
%             else
%                 xx=1;
%             end
%             Position(i,c)=xx;% Equation (3.7)
%         end
%         % 计算新解适应度
%         Fitness(1,i)=AccSz2(Position(i,:), AA,trn,vald,classifierFhd);
        
% 		Fitness(1,i)=AccSz2(Position(i,:), A,trn,vald);
    end
    for q=1:Q
        for i=1:M
            for j=1:F
                if L(i,j)==q
                    Z(i,j)=1;
                else
                    Z(i,j)=0;
                end
            end
        end
        S(q,:)=(Fitness*Z)./sum(Z);
    end
    [~,Index]=min(S);  % Eq.(15): factor analysis for optimal level
    for j=1:F
        if j==1
            Position(M+1,1:K(j))=LB(1:K(j))+(Index(j)-1)*(UB(1:K(j))-LB(1:K(j)))./(Q-1);
        elseif j==F
            Position(M+1,K(j-1)+1:dim)=LB(K(j-1)+1:dim)+(Index(j)-1)*(UB(K(j-1)+1:dim)-LB(K(j-1)+1:dim))./(Q-1);
        else
            Position(M+1,K(j-1)+1:K(j))=LB(K(j-1)+1:K(j))+(Index(j)-1)*(UB(K(j-1)+1:K(j))-LB(K(j-1)+1:K(j)))./(Q-1);
        end
    end
    for i=1:M+1
% 		 for j=1:dim
%             if Position(i,j) > 0.5
%                 Position(i,j) = 1;
%             else
%                 Position(i,j) = 0;
%             end
%         end
%          for c = 1:dim
%             xx=sigmf(Position(i,c),[10 0.5]);
%             if xx<rand
%                 xx=0;
%             else
%                 xx=1;
%             end
%             Position(i,c)=xx;% Equation (3.7)
%         end
        % 计算新解适应度
%         Fitness(1,i)=AccSz2(Position(i,:), AA,trn,vald,classifierFhd);
        
% 		Fitness(1,i)=AccSz2(Position(i,:), A,trn,vald);
        Fitness(1,i)=fobj(Position(i,:));
        FEs = FEs + 1;
        if Fitness(1,i)<BestFitness
            BestFitness=Fitness(1,i);
            BestPosition=Position(i,:);
        end
    end
else
    for i=1:M
        for j=1:dim
            Position(i,j)=LB(j)+(L(i,j)-1)*(UB(j)-LB(j))./(Q-1);
        end
%         for j=1:dim
%             if Position(i,j) > 0.5
%                 Position(i,j) = 1;
%             else
%                 Position(i,j) = 0;
%             end
%         end
%         Fitness(1,i)=AccSz2(Position(i,:), A,trn,vald);
%         for c = 1:dim
%             xx=sigmf(Position(i,c),[10 0.5]);
%             if xx<rand
%                 xx=0;
%             else
%                 xx=1;
%             end
%             Position(i,c)=xx;% Equation (3.7)
%         end
%         % 计算新解适应度
%         Fitness(1,i)=AccSz2(Position(i,:), AA,trn,vald,classifierFhd);
        Fitness(1,i)=fobj( Position(i,:));
        FEs = FEs + 1;
    end
    for q=1:Q
        for i=1:M
            for j=1:dim
                if L(i,j)==q
                    Z(i,j)=1;
                else
                    Z(i,j)=0;
                end
            end
        end
        S(q,:)=(Fitness*Z)./sum(Z);
    end
    [~,Index]=min(S);  % Eq.(15): factor analysis for optimal level
    for j=1:dim
        Position(M+1,j)=LB(j)+(Index(j)-1)*(UB(j)-LB(j))./(Q-1);
    end
    for i=1:M+1
% 		 for j=1:dim
%             if Position(i,j) > 0.5
%                 Position(i,j) = 1;
%             else
%                 Position(i,j) = 0;
%             end
%          end
%         Fitness(1,i)=AccSz2(Position(i,:), A,trn,vald);
%         for c = 1:dim
%             xx=sigmf(Position(i,c),[10 0.5]);
%             if xx<rand
%                 xx=0;
%             else
%                 xx=1;
%             end
%             Position(i,c)=xx;% Equation (3.7)
%         end
        % 计算新解适应度
%         Fitness(1,i)=AccSz2(Position(i,:), AA,trn,vald,classifierFhd);
		Fitness(1,i)=fobj( Position(i,:));
        FEs = FEs + 1;
        if Fitness(1,i)<BestFitness
            BestFitness=Fitness(1,i);
            BestPosition=Position(i,:);
        end
    end
end
end
