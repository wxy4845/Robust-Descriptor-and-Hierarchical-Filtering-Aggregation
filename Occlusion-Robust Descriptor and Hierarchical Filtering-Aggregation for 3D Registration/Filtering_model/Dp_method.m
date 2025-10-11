function [filtered_S] = Dp_method(matches_ini, srcSeed, tarSeed, srcNormals, tarNormals,mode,method,overlap)
    % matches_ini: N×2 匹配对索引
    % srcSeed, tarSeed: 点的坐标
    % srcNormals, tarNormals: 每行是 15 维多尺度法向量（5×3）
    % omega: 点对的重要性系数
    % mode: 0 -> 只用刚性距离，1 -> 用刚性距离 + 法向量夹角
    % methd:0->基于主特征向量的选择，1->基于动态更新的选择
    
    n = size(matches_ini, 1);
    eps_val = 1e-12;
    D_p = zeros(n, n);
    numScales = 5;  % 多尺度数目
    num_keep = round(overlap * n); % 保留的匹配数量
    for k = 1:n
        for m = 1:n
            if k == m
                continue;
            end

            % -----------------------
            % Rigid geometric score
            % -----------------------
            a_i = srcSeed(:,matches_ini(k, 1));
            a_l = srcSeed(:,matches_ini(m, 1));
            b_j = tarSeed(:,matches_ini(k, 2));
            b_h = tarSeed(:,matches_ini(m, 2));

            d_A = norm(a_i - a_l);
            d_B = norm(b_j - b_h);
            max_dist = max(d_A, d_B);
            ratio = min(d_A, d_B) / (max_dist + eps_val);
            exp_term = exp(-abs(d_A - d_B));
            rigid_score = ratio * exp_term;

            % -----------------------
            % Normal similarity score (optional)
            % -----------------------
            if mode == 1
                na_i = srcNormals(:,matches_ini(k, 1));  % 15×1
                na_l = srcNormals(:,matches_ini(m, 1));
                nb_j = tarNormals(:,matches_ini(k, 2));
                nb_h = tarNormals(:,matches_ini(m, 2));

                cosSim_src = 0;
                cosSim_tar = 0;

                for scale = 1:numScales
                    s1 = (scale-1)*3 + 1;
                    s2 = s1 + 2;

                    vec_ai = na_i(s1:s2);
                    vec_al = na_l(s1:s2);
                    vec_bj = nb_j(s1:s2);
                    vec_bh = nb_h(s1:s2);

                    cosSim_src = cosSim_src + dot(vec_ai, vec_al) / (norm(vec_ai)*norm(vec_al) + eps_val);
                    cosSim_tar = cosSim_tar + dot(vec_bj, vec_bh) / (norm(vec_bj)*norm(vec_bh) + eps_val);
                end

                avg_cos_src = cosSim_src / numScales;
                avg_cos_tar = cosSim_tar / numScales;
                max_diff = max(avg_cos_src, avg_cos_tar);
                ratio = min(avg_cos_src, avg_cos_tar) / (max_diff + eps_val);
                normal_score = ratio*exp(-abs(avg_cos_src - avg_cos_tar));  % 保证非负
                
            else
                normal_score = 1;  % 忽略法向量相似性时
            end

            % -----------------------
            % Final payoff
            % -----------------------
            D_p(k, m) = rigid_score * normal_score;
        end
    end
    
    
    if method == 0
        %% 方法0: 基于主特征向量的筛选
        [eig_vec, ~] = eigs(D_p, 1); % 获取主特征向量
        scores = abs(eig_vec);
        scores_norm = normalizeMinMax(scores);
        %%使用中间的值作为阈值，宽容性高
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
