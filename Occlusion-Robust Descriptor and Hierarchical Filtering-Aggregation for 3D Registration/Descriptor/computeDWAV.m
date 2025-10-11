function DWAV = computeDWAV(key_point, neighbors, normals, Rn)
% COMPUTEDWAV 计算距离加权角度值（DWAV）属性
%   输入：
%       key_point : 关键点坐标 (1x3)
%       neighbors : 邻域点坐标 (Nx3)
%       normals   : 邻域点法向量 (Nx3)
%       Rn        : 支撑半径（用于距离加权）
%   输出：
%       DWAV      : 距离加权角度值标量

% 输入参数校验
if nargin < 4
    error('函数需要4个输入参数：key_point, neighbors, normals, Rn');
end
if size(neighbors,2) ~= 3 || size(normals,2) ~= 3
    error('邻域点和法向量应为Nx3矩阵');
end
if isempty(neighbors)
    DWAV = 0; % 无邻域点时返回0
    return; 
end

% 1. 计算每个邻域点到关键点的向量
pq = neighbors - repmat(key_point, size(neighbors,1), 1); % Nx3向量

% 2. 计算表面变化角度theta_j
% 点积：pq·normal_j
dot_product = sum(pq .* normals, 2); % Nx1
% 向量模长
norm_pq = sqrt(sum(pq.^2, 2)); % Nx1
% 避免除以零：将模长为0的点替换为eps
norm_pq(norm_pq == 0) = eps; 
% 计算余弦值并限制在[-1,1]范围内防止反余弦错误
cos_theta = dot_product ./ norm_pq;
cos_theta = min(max(cos_theta, -1), 1); % 裁剪到有效范围
theta_j = acos(cos_theta); % Nx1 表面变化角（弧度）

% 3. 计算距离权重 (Rn - d_j)^2
d_j = norm_pq; % 邻域点到关键点的距离
weights = (Rn - d_j).^2; % Nx1 权重

% 4. 计算加权平均角度
sum_weighted_theta = sum(theta_j .* weights);
sum_weights = sum(weights);

% 处理除零情况
if sum_weights == 0
    DWAV = 0;
else
    DWAV = sum_weighted_theta / sum_weights; 
end

% 转换结果为角度（可选）
DWAV = rad2deg(DWAV); 

end