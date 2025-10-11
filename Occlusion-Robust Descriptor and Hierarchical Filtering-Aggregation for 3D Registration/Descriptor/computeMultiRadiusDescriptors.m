%{
function [des_multiRdAndAttri_r] = computeMultiRadiusDescriptors(pts,keypoints,LRAs, mr,nl_method)
% computeMultiRadiusDescriptors
% 多半径下计算特征描述符，并将不同半径的描述符拼接。
%
% 输入：
%   pts    - N x 3 点云坐标
%   normals - N x 3 点云法向量
%   LRAs   - N x 3 局部参考轴
%   mr     - 点云的网格分辨率
%
% 输出：
%   des_multiRdAndAttri_r - 拼接后的多半径特征描述符矩阵

    % 初始化特征描述符的元胞数组 (5种半径，r=3*mr,6*mr,...,15*mr)
    fea_DWAV   = cell(1, 1);
    fea_h_r     = cell(1, 5);
    fea_alpha_r = cell(1, 5);
    fea_beta_r  = cell(1, 5);
    fea_gamma_r = cell(1, 5);
    
    % 邻域索引缓存
    idx_rd_r = cell(1, 5);
    
    [idx_neighbors, ~] = rangesearch(pts, pts, 7 * mr);
     % 计算法向量（pts 是整体点云）
    normals = computeNormal(pts, pts, idx_neighbors,nl_method,7*mr);

    DWAVs_cell=cell(length(keypoints),1);
    DWAVs = compute_DWAVs(pts, pts,idx_neighbors,7*mr,normals);
    [idx_DWAV, ~] = rangesearch(pts, keypoints, 7 * mr);
    % 遍历每个关键点
    for i = 1:length(keypoints)
        % 当前关键点
        DWAVs_cell{i} = DWAVs(idx_DWAV{i});  % 直接通过邻域索引提取
    end
    %fea_DWAV{1} = descriptor_compute(1,keypoints, DWAVs_cell,binnedValues);
     fea_DWAV{1} = descriptor_compute(keypoints,14, DWAVs_cell,mr);
    % 多半径处理（半径从3*mr到15*mr，步长3*mr）
    radius_range = 3:3:15;
    for i = radius_range
        idx_index = i / 3; % 1 ~ 5

        % 1. 邻域点索引和距离
        [idx_rd_r{idx_index}, ~] = rangesearch(pts, keypoints, i * mr);

        % 3. LDASH属性计算（h、alpha、beta、gamma，DWAV）
        [h_values, alpha_values, beta_values, gamma_values] = computeLDASHAttributes(...
            pts, keypoints, idx_rd_r{idx_index}, LRAs,mr,normals);
     %{   
        % 4. 生成描述符
        %fea_DWAV_r{idx_index}  = descriptor_compute(idx_index,keypoints, DWAV_cell,binnedValues);
        fea_h_r{idx_index}     = descriptor_compute(idx_index,keypoints, h_values,binnedValues);
        fea_alpha_r{idx_index} = descriptor_compute(idx_index,keypoints, alpha_values,binnedValues);
        fea_beta_r{idx_index}  = descriptor_compute(idx_index,keypoints, beta_values,binnedValues);
        fea_gamma_r{idx_index} = descriptor_compute(idx_index,keypoints, gamma_values,binnedValues);

    %}      
        %fea_DWAV_r{idx_index}  = descriptor_compute(keypoints, 8,DWAV_cell，mr);
        fea_h_r{idx_index}     = descriptor_compute(keypoints,13, h_values,mr);
        fea_alpha_r{idx_index} = descriptor_compute(keypoints,18, alpha_values,mr);
        fea_beta_r{idx_index}  = descriptor_compute(keypoints,15,beta_values,mr);
        fea_gamma_r{idx_index} = descriptor_compute(keypoints,17, gamma_values,mr);
      
    end
    
    % 将各半径下的描述符按属性拼接
    des_Rn_DWAV  = cell2mat(fea_DWAV);
    des_multiRd_h_r     = cell2mat(fea_h_r);
    des_multiRd_alpha_r = cell2mat(fea_alpha_r);
    des_multiRd_gamma_r = cell2mat(fea_gamma_r);
    des_multiRd_beta_r  = cell2mat(fea_beta_r);

    % 最终拼接所有属性的描述符
    des_multiRdAndAttri_r = [des_Rn_DWAV, ...
                             des_multiRd_h_r, ...
                             des_multiRd_alpha_r, ...
                             des_multiRd_gamma_r, ...
                             des_multiRd_beta_r];

    % 显示信息
    fprintf('Multi-radius descriptor computation completed.\n');
end
%}
function [des_multiRdAndAttri_r] = computeMultiRadiusDescriptors(pts,keypoints,LRAs, mr,nl_method,binnedValues)
% computeMultiRadiusDescriptors
% 多半径下计算特征描述符，并将不同半径的描述符拼接。
%
% 输入：
%   pts    - N x 3 点云坐标
%   normals - N x 3 点云法向量
%   LRAs   - N x 3 局部参考轴
%   mr     - 点云的网格分辨率
%
% 输出：
%   des_multiRdAndAttri_r - 拼接后的多半径特征描述符矩阵

    % 初始化特征描述符的元胞数组 (5种半径，r=3*mr,6*mr,...,15*mr)
    fea_DWAV_r   = cell(1, 5);
    fea_h_r     = cell(1, 5);
    fea_alpha_r = cell(1, 5);
    fea_beta_r  = cell(1, 5);
    fea_gamma_r = cell(1, 5);
    
    % 邻域索引缓存
    idx_rd_r = cell(1, 5);
    
    [idx_neighbors, ~] = rangesearch(pts, pts, 7 * mr);
     % 计算法向量（pts 是整体点云）
    normals = computeNormal(pts, pts, idx_neighbors,nl_method,7*mr);

    % 多半径处理（半径从3*mr到15*mr，步长3*mr）
    radius_range = 3:3:15;
    for i = radius_range
        idx_index = i / 3; % 1 ~ 5

        % 1. 邻域点索引和距离
        [idx_rd_r{idx_index}, ~] = rangesearch(pts, keypoints, i * mr);
  

        % 3. LDASH属性计算（h、alpha、beta、gamma，DWAV）
        [h_values, alpha_values, beta_values, gamma_values,DWAVs_cell] = computeLDASHAttributes(...
            pts, keypoints, idx_rd_r{1,idx_index},idx_neighbors, LRAs,mr,normals);
      
        
        % 4. 生成描述符
        %基于先验分布
        
        fea_DWAV_r{idx_index}  = descriptor_compute(idx_index,keypoints, DWAVs_cell,binnedValues);
        fea_h_r{idx_index}     = descriptor_compute(idx_index,keypoints, h_values,binnedValues);
        fea_alpha_r{idx_index} = descriptor_compute(idx_index,keypoints, alpha_values,binnedValues);
        fea_beta_r{idx_index}  = descriptor_compute(idx_index,keypoints, beta_values,binnedValues);
        fea_gamma_r{idx_index} = descriptor_compute(idx_index,keypoints, gamma_values,binnedValues);
        
       
        %无需先验
        %{
        fea_DWAV_r{idx_index}  = descriptor_compute(keypoints, 8,DWAVs_cell,mr);
        fea_h_r{idx_index}     = descriptor_compute(keypoints,13, h_values,mr);
        fea_alpha_r{idx_index} = descriptor_compute(keypoints,18, alpha_values,mr);
        fea_beta_r{idx_index}  = descriptor_compute(keypoints,15,beta_values,mr);
        fea_gamma_r{idx_index} = descriptor_compute(keypoints,17, gamma_values,mr);
       %}
    end
    
    % 将各半径下的描述符按属性拼接
    des_Rn_DWAV  = cell2mat(fea_DWAV_r);
    des_multiRd_h_r     = cell2mat(fea_h_r);
    des_multiRd_alpha_r = cell2mat(fea_alpha_r);
    des_multiRd_gamma_r = cell2mat(fea_gamma_r);
    des_multiRd_beta_r  = cell2mat(fea_beta_r);

    % 最终拼接所有属性的描述符
    des_multiRdAndAttri_r = [des_multiRd_h_r,des_multiRd_alpha_r, des_multiRd_gamma_r,des_multiRd_beta_r,des_Rn_DWAV];

    % 显示信息
    fprintf('Multi-radius descriptor computation completed.\n');
end
