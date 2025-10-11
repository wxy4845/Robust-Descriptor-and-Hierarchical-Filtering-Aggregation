% 输入: 
%   srcDesp - 源描述符矩阵 (M x D)
%   tarDesp - 目标描述符矩阵 (N x D)
% 输出:
%   srcIdx - 每个tarDesp对应的最近srcDesp索引 (N x 1)
%   dist   - 对应的卡方距离 (N x 1)

function [srcIdx, dist] = chiSquareMatch(srcDesp, tarDesp)
    numTar = size(tarDesp, 1);
    srcIdx = zeros(numTar, 1);
    dist = inf(numTar, 1); % 初始化为无穷大
    
    for i = 1:numTar
        for j = 1:size(srcDesp, 1)
            % 计算当前描述符对的卡方距离
            currentDist = chiSquareDistance(tarDesp(i,:), srcDesp(j,:));
            
            % 更新最近邻
            if currentDist < dist(i)
                dist(i) = currentDist;
                srcIdx(i) = j;
            end
        end
    end
end