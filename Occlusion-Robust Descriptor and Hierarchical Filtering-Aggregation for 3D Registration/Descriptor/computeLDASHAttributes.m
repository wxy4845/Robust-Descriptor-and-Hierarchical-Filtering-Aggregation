%DWAV只有半径7*mr的描述符
%{
function [h_values, alpha_values, beta_values, gamma_values] = computeLDASHAttributes(pts, keypoints, idx, LRAs, mr,normals)
% computeLDASHAttributes - 计算 LDASH 描述符的五个属性，按关键点分别存在 cell 里
%
% 输入：
%   pts       - N×3 矩阵，点云数据
%   keypoints - M×3 矩阵，关键点
%   idx       - M×1 cell，每个 cell 存储关键点的邻域点索引,径向半径下的
%   idx_all   - pts 中每个点的邻域点索引
%   LRAs      - M×3 矩阵，每个关键点的局部参考轴
%   
%
% 输出：
%   h_values      - M×1 cell，每个 cell 存储当前关键点邻域内所有 h_i
%   alpha_values  - M×1 cell，每个 cell 存储 α_i
%   beta_values   - M×1 cell，每个 cell 存储 β_i
%   gamma_values  - M×1 cell，每个 cell 存储 γ_i
%   radial        - M×1 cell，每个 cell 存储径向距离
%   DWAVs         - DWAVs 描述符
    
    numKeypoints = size(keypoints, 1);
    
    % 初始化 cell，用于存储每个关键点的属性
    h_values      = cell(numKeypoints, 1);
    alpha_values  = cell(numKeypoints, 1);
    beta_values   = cell(numKeypoints, 1);
    gamma_values  = cell(numKeypoints, 1);
    %radial        = cell(numKeypoints, 1);
    %DWAVs_cell     = cell(numKeypoints, 1);
    
    % 计算 DWAVs
    %[idx_all, ~] = rangesearch(pts, pts, radui);

   
    % 遍历每个关键点
    for i = 1:numKeypoints
        % 当前关键点
        key_point = keypoints(i, :);
        neighborIdx = idx{i};
        
        % 如果邻域点太少，跳过
        if numel(neighborIdx) < 3
            continue;
        end
       
        % 获取邻域点坐标
        neighbors = pts(neighborIdx, :);
        
        % 计算邻域点相对关键点的向量
        pp = double(neighbors - key_point);
        
        % 获取邻域点的法向量
        normals_i = normals(neighborIdx, :);

        % 当前关键点的局部参考轴
        LRA = LRAs(i, :);
        
        % ====== 计算特征 ======
        
        % 1. h_i
        h_i = 15*mr + dot(pp, repmat(LRA, size(pp, 1), 1), 2);
        
        % 2. α_i
        cross_LRA_pp = cross(repmat(LRA, size(pp, 1), 1), pp, 2);
        norm_cross = vecnorm(cross_LRA_pp, 2, 2);
        dot_product = dot(cross_LRA_pp, normals_i, 2);
        alpha_i = acos(max(min(dot_product ./ (norm_cross + eps), 1), -1)); % 加 eps 避免除 0
        alpha_i = rad2deg(alpha_i);
        
        % 3. β_i
        beta_i = acos(max(min(dot(pp, normals_i, 2) ./ (vecnorm(pp, 2, 2) + eps), 1), -1));
        beta_i = rad2deg(beta_i);
        
        % 4. γ_i
        gamma_i = acos(max(min(dot(repmat(LRA, size(normals_i, 1), 1), normals_i, 2), 1), -1));
        gamma_i = rad2deg(gamma_i);
       %{ 
        % 5. 径向距离 radial_dist
        radial_dist = sqrt(sum(pp .^ 2, 2));
        radial_dist = radial_dist / (15*mr);
        %}
        % ====== 保存到 cell 中 ======
        h_values{i} = h_i;
        alpha_values{i} = alpha_i;
        beta_values{i} = beta_i;
        gamma_values{i} = gamma_i;
        %radial{i} = radial_dist;

       
        %{
    %for i = 1:numKeypoints
        neighborIdx = idx{i};
        
        if isempty(neighborIdx)
            DWAV_cell{i} = [];
        else
   
            DWAV_cell{i} = DWAVs(neighborIdx, :);  % 直接通过邻域索引提取
        end
    end
        %}
    end
end
%}
function [h_values, alpha_values, beta_values, gamma_values,DWAVs_cell] = computeLDASHAttributes(pts, keypoints, idx, idx_neighbors,LRAs, mr,normals)
% computeLDASHAttributes - 计算 LDASH 描述符的五个属性，按关键点分别存在 cell 里
%
% 输入：
%   pts       - N×3 矩阵，点云数据
%   keypoints - M×3 矩阵，关键点
%   idx       - M×1 cell，每个 cell 存储关键点的邻域点索引,径向半径下的
%   idx_all   - pts 中每个点的邻域点索引
%   LRAs      - M×3 矩阵，每个关键点的局部参考轴
%   
%
% 输出：
%   h_values      - M×1 cell，每个 cell 存储当前关键点邻域内所有 h_i
%   alpha_values  - M×1 cell，每个 cell 存储 α_i
%   beta_values   - M×1 cell，每个 cell 存储 β_i
%   gamma_values  - M×1 cell，每个 cell 存储 γ_i
%   radial        - M×1 cell，每个 cell 存储径向距离
%   DWAVs         - DWAVs 描述符
    
    numKeypoints = size(keypoints, 1);
    
    % 初始化 cell，用于存储每个关键点的属性
    h_values      = cell(numKeypoints, 1);
    alpha_values  = cell(numKeypoints, 1);
    beta_values   = cell(numKeypoints, 1);
    gamma_values  = cell(numKeypoints, 1);
    %radial        = cell(numKeypoints, 1);
    DWAVs_cell     = cell(numKeypoints, 1);
    
    % 计算 DWAVs
    %[idx_all, ~] = rangesearch(pts, pts, radui);

    DWAVs = compute_DWAVs(pts, pts,idx_neighbors,7*mr,normals);
    % 遍历每个关键点
    for i = 1:numKeypoints
        % 当前关键点
        key_point = keypoints(i, :);
        neighborIdx = idx{i};
        
        % 如果邻域点太少，跳过
        if numel(neighborIdx) < 3
            continue;
        end
       
        % 获取邻域点坐标
        neighbors = pts(neighborIdx, :);
        
        % 计算邻域点相对关键点的向量
        pp = double(neighbors - key_point);
        
        % 获取邻域点的法向量
        normals_i = normals(neighborIdx, :);

        % 当前关键点的局部参考轴
        LRA = LRAs(i, :);
        
        % ====== 计算特征 ======
        
        % 1. h_i
        h_i = 15*mr + dot(pp, repmat(LRA, size(pp, 1), 1), 2);
        
        % 2. α_i
        cross_LRA_pp = cross(repmat(LRA, size(pp, 1), 1), pp, 2);
        norm_cross = vecnorm(cross_LRA_pp, 2, 2);
        dot_product = dot(cross_LRA_pp, normals_i, 2);
        alpha_i = acos(max(min(dot_product ./ (norm_cross + eps), 1), -1)); % 加 eps 避免除 0
        alpha_i = rad2deg(alpha_i);
        
        % 3. β_i
        beta_i = acos(max(min(dot(pp, normals_i, 2) ./ (vecnorm(pp, 2, 2) + eps), 1), -1));
        beta_i = rad2deg(beta_i);
        
        % 4. γ_i
        gamma_i = acos(max(min(dot(repmat(LRA, size(normals_i, 1), 1), normals_i, 2), 1), -1));
        gamma_i = rad2deg(gamma_i);
       %{ 
        % 5. 径向距离 radial_dist
        radial_dist = sqrt(sum(pp .^ 2, 2));
        radial_dist = radial_dist / (15*mr);
        %}
        % ====== 保存到 cell 中 ======
        h_values{i} = h_i;
        alpha_values{i} = alpha_i;
        beta_values{i} = beta_i;
        gamma_values{i} = gamma_i;
        %radial{i} = radial_dist;
        DWAVs_cell{i}=DWAVs(neighborIdx);
  
    end
end