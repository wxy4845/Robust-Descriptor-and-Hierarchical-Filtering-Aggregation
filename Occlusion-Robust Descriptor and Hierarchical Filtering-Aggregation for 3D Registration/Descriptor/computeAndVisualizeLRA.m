function [LRAs,kp_new,idx_R] = computeAndVisualizeLRA(pts, keypoints,R,Rs,nl_method)
% computeAndVisualizeLRA - 从PLY文件中读取点云，进行体素下采样，使用下采样后的所有点作为关键点，
% 对每个关键点计算局部参考轴（LRA），并将结果可视化。
%
% 输入：
%   plyFile - 点云文件名（.ply格式）
%   R       - 支持半径（用于确定局部邻域）
%
% 输出：
%   LRAs - M x 3 的矩阵，每一行为一个关键点的 LRA 向量，
%          其中 M 为下采样点数

    %% 1. 读取点云
    %keypoints =pts;
    numKeypoints = size(keypoints, 1);
    %% 2. 体素下采样
    % 体素大小设为 R/10
%{  
    voxelSize = 1/ 300;
    pc_ds = pcdownsample(pc, 'gridAverage', voxelSize);
    keypoints = pc_ds.Location;  % 下采样后的所有点作为关键点
    numKeypoints = size(keypoints, 1);
%}   
    kp_new=zeros(numKeypoints,3);
    %% 3. 对每个关键点计算 LRA
    % 初始化存储 LRA 的矩阵，每行对应一个关键点的 LRA
    LRAs = zeros(numKeypoints, 3);
    [idx_Rs, ~] = rangesearch(pts, keypoints, Rs);
    for i = 1:numKeypoints
        kp = keypoints(i, :);
        %在原始点云中找到关键点邻域内的均值点，作为新的关键点
        Q_Rs = pts(idx_Rs{i}, :);
        if isempty(Q_Rs)
            kp_new(i,:)=kp;
            continue; % 若该关键点没有邻域点，则跳过
        else
            kp_new(i,:) = mean(Q_Rs, 1);  % 计算均值坐标
        end   
    end
    % 选取距离 kp 小于 R/3 的子集 Qz，用于计算协方差矩阵
    [idx_z, ~] = rangesearch(pts, kp_new, R/3);
    %选取小于R的子集Q用于消歧
    [idx_R, ~] = rangesearch(pts, kp_new, R);  
    v = computeNormal(pts, kp_new, idx_z,nl_method,R/3);
    LRAs=v;

    
%{
    %% 4. 可视化
    figure;
    % 绘制原始点云（灰色点）
    scatter3(pts(:,1), pts(:,2), pts(:,3), 2, [0.7 0.7 0.7], 'filled'); hold on;
    axis equal; grid on;
    xlabel('X'); ylabel('Y'); zlabel('Z');
    title('原始点云、下采样关键点及各关键点处的 LRA');
    
    % 绘制下采样关键点（蓝色点）
    scatter3(keypoints(:,1), keypoints(:,2), keypoints(:,3), 5, 'b', 'filled');
    
    % 对每个关键点绘制 LRA 轴（红色箭头），箭头长度设为 R/2
    for i = 1:numKeypoints
        kp = keypoints(i, :);
        v = LRAs(i, :)';
        quiver3(kp(1), kp(2), kp(3), (R/2)*v(1), (R/2)*v(2), (R/2)*v(3), ...
            'Color', 'r', 'LineWidth', 2, 'MaxHeadSize', 3);
    end
    
    legend('原始点云','下采样关键点','LRA 轴');
    hold off;
%}
end
