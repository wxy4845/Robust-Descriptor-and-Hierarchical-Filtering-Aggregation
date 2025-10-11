function [Dmulti_r]=des_multi_compute(pts,idx_rd,numBins,features)
N = size(pts, 1);
[Dmulti_r{1:5}]=deal(zeros(N, numBins));
for j=1:5
for i=1:N
     neighbor = idx_rd{1,j};  
     if isempty(neighbor)  % 若无邻域点，跳过
         continue;
     end
     feature_i=features{1,j}(idx_rd{1,j}{i},:);%获取邻域点的属性值
     [D_ri,~]= divide_area(feature_i,numBins);%分区
     Dmulti_r{1,j}(i,:)=D_ri;
end
end
end