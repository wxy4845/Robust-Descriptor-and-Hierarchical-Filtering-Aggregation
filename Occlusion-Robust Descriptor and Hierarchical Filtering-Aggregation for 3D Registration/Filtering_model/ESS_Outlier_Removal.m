function [filtered_S] = ESS_Outlier_Removal(srcSeed, tarSeed, matches_ini, srcDesp, tarDesp, overlap, method)
    % 参数说明：
    % srcSeed, tarSeed: 源和目标点云关键点坐标 (Nx3)
    % matches_ini: 初始匹配点对索引矩阵 (nx2)
    % srcDesp, tarDesp: 源和目标点云描述符矩阵 (dxN)
    % overlap: 筛选保留的匹配比例 (0 < overlap <= 1)
    % method: 筛选方法 (0=主特征向量法, 1=迭代动态更新法)

    
    %% 计算每个对应点对的ω值
    n = size(matches_ini, 1);
   %{ 
    omega = zeros(n, 1);
    for k = 1:n
        a_idx = matches_ini(k, 1);
        b_idx = matches_ini(k, 2);
        delta = pdist2(srcDesp(:, a_idx)', tarDesp(:, b_idx)', @chiSquareDistance);
        omega(k) = exp(-delta); % 公式(3-25)(3-26)
    end
    %}
    %% 构建收益矩阵D_p（只有刚性距离的）
    D_p = zeros(n, n);
    for k = 1:n
        for m = 1:n
            if k == m
                D_p(k, m) = 0; % 对角线设为0
                continue;
            end
            a_i = srcSeed(matches_ini(k, 1), :);
            a_l = srcSeed(matches_ini(m, 1), :);
            b_j = tarSeed(matches_ini(k, 2), :);
            b_h = tarSeed(matches_ini(m, 2), :);
            
            d_A = norm(a_i - a_l);
            d_B = norm(b_j - b_h);
            ratio = min(d_A, d_B) / max(d_A, d_B);
            exp_term = exp(-abs(d_A - d_B));
            omega_geom = ratio * exp_term;
            
            %omega_decc = omega(k) * omega(m);
            %D_p(k, m) = omega_decc * omega_geom;
            D_p(k, m) = omega_geom;
        end
    end
    
    %% 根据 method 参数选择筛选方法
    num_keep = round(overlap * n); % 保留的匹配数量
    
    if method == 0
        %% 方法0: 基于主特征向量的筛选
        [eig_vec, ~] = eigs(D_p, 1); % 获取主特征向量
        scores = abs(eig_vec);
        scores_norm = normalizeMinMax(scores);
        %%使用中间的值作为阈值，宽容性高
         
        %threshold = mean(scores_norm)+std(scores_norm);
        %{
        threshold = median(scores_norm);
        highScoreIndices = scores_norm > threshold;
        filtered_S = matches_ini(highScoreIndices, :);
        %%使用重叠率作为阈值，宽容性低
        %}
        
        [~, indices] = sort(scores_norm, 'descend');
        filtered_S = matches_ini(indices(1:num_keep), :);
        
    elseif method == 1
        %% 方法1: 基于迭代动态更新的筛选
        x = ones(n, 1) / n; % 均匀初始化
        maxIter = 100;
        tolerance = 1e-20;
        
        for iter = 1:maxIter
            %fprintf('iter:%d',iter);
            avgPayoff = D_p * x;
            newX = x .* (avgPayoff ./ (x' * avgPayoff));
            if norm(newX - x, 2) < tolerance
                break;
            end
            x = newX;
        end
        
        x_norm = normalizeMinMax(x);
        %%使用中间的值作为阈值，宽容性高
        %threshold = mean(x_norm)+std(x_norm);
         %{
        threshold = median(x_norm);
        highScoreIndices = x_norm > threshold;
        filtered_S = matches_ini(highScoreIndices, :);
        %}
        
        %%使用重叠率作为阈值，宽容性低    
        [~, indices] = sort(x_norm, 'descend');
        filtered_S = matches_ini(indices(1:num_keep), :);
       

    end
end