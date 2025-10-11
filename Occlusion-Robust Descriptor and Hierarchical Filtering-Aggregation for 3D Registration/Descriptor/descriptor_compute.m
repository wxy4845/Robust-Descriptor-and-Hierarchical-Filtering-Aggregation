
%不基于先验得到的描述符
%{
function [D_r] = descriptor_compute(keypoints, numBins, features,mr)
% descriptor_compute - 为每个关键点计算描述符
% 输入:
%   keypoints  - M×3 矩阵，关键点坐标（此处其实不参与计算，可以省略）
%   numBins    - 分区数
%   features   - M×1 cell，每个 cell{i} 存储当前关键点邻域点的某一属性值
%
% 输出:
%   D_r        - M×numBins 的描述符矩阵

    N = size(keypoints, 1);  % 获取关键点个数

    % 初始化描述符矩阵
    D_r = zeros(N, numBins);

    
    %data=cell2mat(features);
    % 遍历每个关键点
    for i = 1:N
        feature_i = features{i};  % 当前关键点的邻域属性值

        if isempty(feature_i)
            continue;  % 若无邻域点，跳过
        end

        % 分区计算描述符（例如直方图或分布）
        [D_ri, ~] = divide_area(feature_i,numBins,mr);
        % 存储描述符
        D_r(i, :) = D_ri;
    end
end
%}



%基于先验分布的描述符

function D_r = descriptor_compute(radius_idx, keypoints, features, binnededges)
    % descriptor_compute - 根据分箱边界生成描述符矩阵
    %
    % 输入：
    %   radius_idx  - 半径索引（1, 2, 3, 4, 5），对应binnededges的列顺序：3*mr, 6*mr, 9*mr, 12*mr, 15*mr
    %   keypoints   - 关键点坐标（M×3矩阵）
    %   features    - 关键点邻域点属性值（M×1 cell数组），每个cell存储以下之一：
    %                  h_values, alpha_values, beta_values, gamma_values, DWAV_cell
    %   binnededges - 5×5 cell数组，存储不同属性和半径的分箱边界
    %                 行顺序：h_values(1), alpha_values(2), beta_values(3), gamma_values(4), DWAV_cell(5)
    %                 列顺序：3*mr(1), 6*mr(2), 9*mr(3), 12*mr(4), 15*mr(5)
    %
    % 输出：
    %   D_r - 描述符矩阵（M×numbins），M为关键点数量，numbins为分箱数

    % 检查输入有效性
    if radius_idx < 1 || radius_idx > 5
        error('radius_idx 必须为1到5的整数，对应binnededges的列顺序。');
    end

    % 判断属性类型（1:h, 2:alpha, 3:beta, 4:gamma, 5:DWAV）
    if contains(inputname(3), 'h_values') 
        attr_idx = 1;
    elseif contains(inputname(3), 'alpha_values')
        attr_idx = 2;
    elseif contains(inputname(3), 'beta_values')
        attr_idx = 3;
    elseif contains(inputname(3), 'gamma_values')
        attr_idx = 4;
    elseif contains(inputname(3), 'DWAVs_cell')
        attr_idx = 5;
    else
        error('无法识别features的属性类型，请确保命名包含h_values, alpha_values, beta_values, gamma_values或DWAV_cell。');
    end

    % 获取当前属性和半径的分箱边界
    edges = binnededges{attr_idx, radius_idx};
    if isempty(edges)
        error('分箱边界未定义，请检查binnededges输入。');
    end
    num_bins = length(edges) - 1; % 分箱数

    % 初始化描述符矩阵
    M = size(keypoints, 1);
    D_r = zeros(M, num_bins);

    % 遍历每个关键点
    for kp_idx = 1:M
        % 获取当前关键点的属性值
        if iscell(features{kp_idx})
            attr_values = cell2mat(features{kp_idx}); % 处理嵌套cell
        else
            attr_values = features{kp_idx}; % 直接存储的属性值
        end

        % 去除无效值
        attr_values = attr_values(~isnan(attr_values));

        % 统计属性值在各分箱中的频数（归一化为概率分布）
        if ~isempty(attr_values)
            counts = histcounts(attr_values, edges);
            D_r(kp_idx, :) = counts / sum(counts);
        end
    end
end
