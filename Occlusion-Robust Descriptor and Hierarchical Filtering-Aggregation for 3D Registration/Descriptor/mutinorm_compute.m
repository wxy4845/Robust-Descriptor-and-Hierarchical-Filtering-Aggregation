function [srcNorm, src_treat] = mutinorm_compute(tarData, tarSeed, mr, nl_method)
% Multi scale normal vector calculation of principal function
% input:
%   tarData - target point(3¡ÁN)
%   tarSeed - seed point(3¡ÁM)
%   mr      - Point cloud resolution
%   nl_method- Normal vector calculation method ('none','gaussian','inverse')
% output:
%   srcNorm - Normal vector result
%   src_treat - Eigenvalue variation

% Parameter default value processing
if nargin < 4
    nl_method = 'gaussian'; 
end

%% Multi scale normal vector estimation
srcIdx = rangesearch(tarData', tarSeed', 5*3*mr);
M = length(tarSeed);
idx = num2cell((1:M)');

[s, n] = cellfun(@(x,y) svdCov(x, y, tarData, tarSeed, nl_method, 5*3*mr),...
    srcIdx, idx, 'UniformOutput', false);
n = cell2mat(n);
s = cell2mat(s);

for k = 4:-1:1
    radius = k*3*mr;
    srcIdx = rangesearch(tarData', tarSeed', radius);
    [sk, nk] = cellfun(@(x,y) svdCov(x, y, tarData, tarSeed, nl_method, radius),...
        srcIdx, idx, 'UniformOutput', false);
    
    n = [n cell2mat(nk)];
    s = [s cell2mat(sk)];
end
n = mat2cell(n,3*ones(M,1),5);
%s = mat2cell(s,3*ones(M,1),5);
s = s';
ds = diff(s);
src_treat = reshape(ds,3*4,[]);
srcNorm = cellfun(@(x)reshape(x,[],1),n','uni',false);
%src_treat = cellfun(@(x)reshape(x,[],1),s','uni',false);
srcNorm = cell2mat(srcNorm);
%src_treat = cell2mat(src_treat);

end



