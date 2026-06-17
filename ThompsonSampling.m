classdef ThompsonSampling
    properties
        n_arms          % 策略数量
        alpha           % 每个臂的alpha参数
        beta            % 每个臂的beta参数
    end
    
    methods
        function obj = ThompsonSampling(n_arms)
            obj.n_arms = n_arms;
            % 初始化alpha和beta参数，通常从1开始
            obj.alpha = ones(1, n_arms);
            obj.beta = ones(1, n_arms);
        end
        
        function arm = select(obj)
            % 从每个臂的贝塔分布中采样
            samples = betarnd(obj.alpha, obj.beta);
            [~, arm] = max(samples); % 选择采样值最大的臂
        end
        
        function update(obj, arm, reward)
            % 更新alpha和beta参数
            if reward > 0
                obj.alpha(arm) = obj.alpha(arm) + 1;
            else
                obj.beta(arm) = obj.beta(arm) + 1;
            end
        end
    end
end