function [DWAVs] =compute_DWAVs(pts,keypoints,idx,Rn,normals)

 numKeypoints = size(keypoints, 1);  % 关键点数量
 DWAVs = zeros(numKeypoints, 1);     % 预分配 DWAV 存储数组
 for i = 1:numKeypoints
        % 获取关键点坐标
     key_point = keypoints(i, :);
        % 获取邻域索引
     neighborIdx = idx{i};

        % 如果邻域点数过少，则跳过
     if numel(neighborIdx) < 3
         continue;
     end

        % 获取邻域点坐标和法向量
     neighbors = pts(neighborIdx, :);
     neighbor_normals = normals(neighborIdx, :);

        % 计算 DWAV
     DWAVs(i) = computeDWAV(key_point, neighbors, neighbor_normals, Rn);
 end

end