filename1='SuperMarioPly003.ply';
filename2='SuperMarioPly000.ply';
folderName='0_3';
params.algorithm = 'kdtree';
params.trees = 8;
params.checks = 64;
srcCloud=pcread(filename1);
srcData = srcCloud.Location';
tarCloud=pcread(filename2);
tarData = tarCloud.Location';

voxelSizes_s = computeVoxelSizesForDownsampling(srcData');%Calculate the edge length of the voxel grid after downsampling
voxelSizes_t = computeVoxelSizesForDownsampling(tarData');
voxelSizes=(voxelSizes_s+voxelSizes_t)/2;
mr=voxelSizes(1);%Calculate the distance between point clouds

overlap=0.4;%Overlap rate preset
nl_method='gaussian';%The parameter settings for the weighted normal vector calculation method can be found in the function mutinord_compute for details
method=0;%Consensus Set Filtering Model parameter settings, please refer to the ESSOutlier_Semoval function for details
dis=2;%Descriptor matching method settings, see function describorMatching for details
Rho=5*mr;

%% Descriptor creation and matching
[srcDesp,srcSeed]=pointsDes_compute(filename1,mr,Rho,nl_method,folderName);
[tarDesp,tarSeed]=pointsDes_compute(filename2,mr,Rho,nl_method,folderName);
srcSeed=srcSeed';
tarSeed=tarSeed';
srcDesp=srcDesp';
tarDesp=tarDesp';
[matches_ini,srcIdx] = descriptorMatching(srcDesp, tarDesp, dis, params);

%% Consensus Set Filtering Model
filtered_S = ESS_Outlier_Removal(srcSeed', tarSeed', matches_ini, srcDesp, tarDesp, overlap, method);

%% Matching Aggregator  
[srcNorm,~]=mutinorm_compute(srcData,srcSeed,mr,nl_method);
[tarNorm,~]=mutinorm_compute(tarData,tarSeed,mr,nl_method);
fprintf('srcNorm and tarNorm.\n');
kf_decdis=chiSquareDistance(srcDesp(:,filtered_S(:,1)),tarDesp(:,filtered_S(:,2)));
M = size(srcSeed,2);
N=length(filtered_S);
seedIdx = srcIdx; 
Err_ou = inf(N,1);
Err_Huber=inf(N,1);
tform = cell(1,N); 
ovNum = ceil(overlap*N); 
thetaThr =6; %Angle threshold

for n = 1:N
    distThr=kf_decdis(n);
    seed = srcSeed(:,filtered_S(n,1));
    seedNorm = srcNorm(:,filtered_S(n,1));
    % source point cloud
    d = bsxfun(@minus,srcSeed,seed);
    d = sqrt(sum(d.^2,1)); % distance
    inProd = bsxfun(@times,srcNorm,seedNorm);
    inProd = inProd(1:3:end,:) + inProd(2:3:end,:) + inProd(3:3:end,:);
    theta = real(acosd(inProd));  % inner product

    % target point cloud
    r = bsxfun(@minus,tarSeed,tarSeed(:,filtered_S(n,2)));
    r = sqrt(sum(r.^2,1)); % distance
    inProd = bsxfun(@times,tarNorm,tarNorm(:,filtered_S(n,2)));
    inProd = inProd(1:3:end,:) + inProd(2:3:end,:) + inProd(3:3:end,:);
    alpha = real(acosd(inProd));  % inner product   

    IDX = rangesearch(r',d',Rho/2,'distance','cityblock');
    
    matches=filtered_S(n,:);
   
    for m = [1:filtered_S(n,1)-1 filtered_S(n,1)+1:M]        
        idx = IDX{m};
        if(isempty(idx))
            continue;
        end
        dTheta = bsxfun(@minus,alpha(:,idx),theta(:,m));
        dTheta = abs(dTheta);
        Tab = dTheta<thetaThr;
        Tab = sum(Tab,1);
        if(all(Tab<size(theta,1)))
            continue;
        end
        sim = mean(dTheta,1);
        sim(Tab<size(theta,1)) = inf;
        [minSim,ol] = min(sim);
        %R = norm(srcDesp(:,m)-tarDesp(:,idx(ol)));%Calculate the Euclidean distance between two descriptors
         R = chiSquareDistance(srcDesp(:,m)', tarDesp(:,idx(ol))');%Calculate the chi square distance of descriptors
        if(minSim<thetaThr && R<=distThr)
            matches = [matches;m idx(ol)];
        end
    end
   
    if(size(matches,1)>10)
        match_srcSeed = srcSeed(:,matches(:,1));
        match_tarSeed = tarSeed(:,matches(:,2));
        CS = ransac(double(match_srcSeed),double(match_tarSeed),mr);
        if(sum(CS)<3)
            continue;
        end
        
        match_srcSeed = match_srcSeed(:,CS);
        match_tarSeed = match_tarSeed(:,CS);
        [T_x, Eps] = estimateRigidTransform(match_tarSeed, match_srcSeed);
        tarEst = T_x*[srcSeed;ones(1,M)];
        tarEst = tarEst(1:3,:);
        tform{n} = T_x;
        
        [index,dist_t] = flann_search(tarEst,tarSeed,1,params);
        [~,ind] = sort(dist_t);   
        Err_Huber(n)=Huber(tarEst(:,index(ind(1:ovNum))),tarSeed(:,ind(1:ovNum)),mr);
        %Err_ini(n) = sum(sum((tarEst(:,index(ind(1:ovNum)))-tarSeed(:,ind(1:ovNum))).^2));
        Err_ou(n) = sum(sum((tarEst(:,index(ind(1:ovNum)))-tarSeed(:,ind(1:ovNum))).^2));
    end
end

%% Optimal Transformation
%[v,idx] = min(Err_Huber);
[v,idx] = min(Err_ou);
T_first = tform{idx};
tarEst = T_first*[srcData;ones(1,length(srcData))];
tarEst = tarEst(1:3,:);
[transformed_srcData,T_sec] = trimmed_icp(tarEst, tarData, overlap);
T_final=T_sec*T_first;
figure;
pcshow(transformed_srcData','r');
hold on;
pcshow(tarData','g');
grid off;
axis off;
