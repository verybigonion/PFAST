clc
clear
close all

%前30行为1500,水层
%% 模型加载
%load ("model2d.mat")  %demo模型
%load("vp_true.mat")  %OVERTRUST
% vp = squeeze(vp_true);
%load("marmousi_part.mat")  %Marmousi
%vp =double(Vp_part) ;
% load("marmousi_134_510.mat")
load("Marmousi_190_700.mat")
vp = squeeze(vp);
%%  模型参数  
dx = 20;  % 水平网格间隔  
dz = 20;  % 深度网格间隔  
a = size(vp);
x = linspace(0, (a(2)-1)*dx, a(2)); % x坐标
z = linspace(0, (a(1)-1)*dz, a(1)); % z坐标

%% 高斯平滑  
% v_smooth = imgaussfilt(vp,30);
% v_smooth(1:40,:) = 1500;
% v_linear = v_smooth;
%% 线性模型
%构建网格  
[X, Z1] = meshgrid(x, z);  
%线性模型相关参数  
v0   = 1500;        % 初始速度 (m/s)  
grad = 0.8;         % 速度梯度 (m/s)/m  
%生成线性速度模型（随深度变化）  
v_linear = v0 + grad .* Z1;  
v_linear(1:30,:) = 1500;
% v_linear(150:end,:) = 6000;


%% 高斯异常体模型  
% amp      = 300;     % 高斯异常体振幅  
% x_center = 1000;    % 高斯异常体在x方向的中心  
% z_center = 500;    % 高斯异常体在z方向的中心  
% sigma_x  = 300;     % x方向标准差  
% sigma_z  = 100;     % z方向标准差    
% gauss_anomaly = amp .* exp( -((X - x_center).^2 ./ (2 * sigma_x^2)) ...  
%                           -((Z1 - z_center).^2 ./ (2 * sigma_z^2)) );  

%% 真实模型
v_final = vp ;

%%  ------------- 可视化 ---------------    
% figure;  
% imagesc(x, z, v_final);   
% %caxis([1500,5500]);
% colormap turbo;colorbar;   
% title('真实模型');  xlabel('x (m)');  ylabel('z (m)');  
% 
% figure;  
% imagesc(x, z, v_linear);  
% %caxis([1500,5500]);
% colormap turbo;colorbar;   
% title('初始模型');  xlabel('x (m)');  ylabel('z (m)');  
% 
% figure;  
% imagesc(x, z, v_final-v_linear);  
% colormap turbo;colorbar;   
% title('真实扰动');  xlabel('x (m)');  ylabel('z (m)');

 
%%  观测系统设计
source_spacing = 100;  % 震源间隔 
m = 140;  % 假定震源数量  
n = 699;   % 假定检波器数量 
% 计算震源坐标  
src_depth = ones(m, 1)*100;  % 深度坐标  
src_horizontal_position = (1:m)' * source_spacing;  % 水平位置坐标  
src = [src_depth, src_horizontal_position, repmat(n, m, 1)];  % 生成震源数据  

% 假设所有检波器深度固定，水平间距设为 10（可按需修改）
rec_depth_c = 100;
rec_spacing = 20; % 检波器间水平距离
rec_horizontal_positions_single = ...
(1 : n)' * rec_spacing; % 单套检波器的水平坐标
rec_depth_single = rec_depth_c* ones(n, 1); % 单套检波器的深度

% 将这套 n 个检波器复制 m 次（相当于 m 个源都用同一套检波器）
rec_depth = repmat(rec_depth_single, m, 1);
rec_horizontal_position = repmat(rec_horizontal_positions_single, m, 1);
rec_fill_col1 = -1 * ones(m*n, 1);
rec_fill_col2 = zeros(m*n, 1);
% 组合检波器表
rec = [rec_depth, rec_horizontal_position, rec_fill_col1, rec_fill_col2]; 
%源索引
js =  src_horizontal_position'/dx;
%检波器深度位置
% z = ones(1,nx)*rec_depth_c';

% %% 观测系统设计
% source_spacing = 100;  % 震源间隔
% rec_depth_c = 100;     % 检波器深度（保持不变）

% [nz, nx] = size(v_final);  % 或者直接用 a(1), a(2)

% % 模型水平最大坐标（最后一个格点）
% x_max = (nx - 1) * dx;

% rec_spacing = 20; % 检波器间水平距离（你原来就是20，并且=dx）

% % --------- 自动匹配覆盖范围 ---------
% % 接收器从 1*rec_spacing 开始，所以要求 n*rec_spacing <= x_max
% n = floor(x_max / rec_spacing);

% % 震源从 1*source_spacing 开始，所以要求 m*source_spacing <= x_max
% m = floor(x_max / source_spacing);

% % 计算震源坐标
% src_depth = ones(m, 1) * 100;
% src_horizontal_position = (1:m)' * source_spacing;
% src = [src_depth, src_horizontal_position, repmat(n, m, 1)];

% % 计算检波器坐标（单套）
% rec_horizontal_positions_single = (1:n)' * rec_spacing;
% rec_depth_single = rec_depth_c * ones(n, 1);

% % 复制 m 次（每个震源用同一套检波器）
% rec_depth = repmat(rec_depth_single, m, 1);
% rec_horizontal_position = repmat(rec_horizontal_positions_single, m, 1);

% rec_fill_col1 = -1 * ones(m*n, 1);
% rec_fill_col2 = zeros(m*n, 1);

% % 组合检波器表
% rec = [rec_depth, rec_horizontal_position, rec_fill_col1, rec_fill_col2];

% % 源索引（按你的写法）
% js = src_horizontal_position' / dx;


%% 反射层 
%假定反射层为水平层
% rz = (a(1)-1)*dz;
% RR = ones(3,400);RR(1,:) = 1000;RR(2,:) = 1395; RR(3,:) = rz;
% Z = zeros(1200,3);Z(1:400,:) = 1000;Z(400:800,:) = 1395;
% Z(800:1200,:) = 1670;Z(:,2) = -1;Z(:,3) = 0;
%非水平层
%1）反射界面检测

V = v_final;
% 1. 参数设置
threshold = 250; % 速度梯度阈值
[nz, nx] = size(V); % V 大小 (nz, nx)
% depthVec 必须事先已知或定义，例如:
depthVec = linspace(0, (nz-1)*dx, nz); % 若每层深度步长为 dz

% 2. 沿深度方向做一阶差分
dV = diff(V, 1, 1); % (nz-1, nx)

% 3. 检测突变点并记录实际深度
interfaceDepths = cell(1, nx); % 存放每个横向位置的界面深度值

for ix = 1:nx
    % 3.1 找到绝对差分超过 threshold 的索引
    idx = find(abs(dV(:, ix)) > threshold);

    %ini
    % 3.2 将索引映射回原始速度矩阵 V 的行索引 (需要 +1)  
    interfaceIdx = idx + 1;  

    % 3.3 从 depthVec 中取出对应的实际深度  
    interfaceDepths{ix} = depthVec(interfaceIdx);  
end

% 4. 可视化示例
% figure; hold on;
% imagesc(1:nx, depthVec, V); axis ij; colormap(jet); colorbar;
% for ix = 1:nx
% plot(ix, interfaceDepths{ix}(3), 'ko', 'MarkerSize', 4, 'MarkerFaceColor', 'k');
% end
% title('检测到的层界面'); xlabel('水平索引'); ylabel('深度');

ref1 =nan(1,nx);
ref2 = nan(1,nx);
for ix = 1:nx
    if ~isempty(interfaceDepths{ix})
        ref1(ix) = interfaceDepths{ix}(1);
        ref2(ix) = interfaceDepths{ix}(3);
    end
end
% ref1(115:132) = 1500;
% idx = [245,257,260,263:264,278,284:285,290:293,297:298,302:303,306,311,317,320,324:326,331:333,...
%     339:345,392,393,395,397,398,407,410,416,420,425,443,453,463,491,507];
% values = [900,780,740,680,680,760,820,820,740,720,700,700,600,600,520,520,460,540,640,620,540,540,520,420,420,400,...
%     300,280,260,240,220,200,180,100,200,400,500,520,740,740,700,680,660,600,580,560,520,480];
% ref1(idx) = values;
for i = 2:length(ref2)-1
    if abs(ref2(i)-ref2(i-1)) >40 || abs(ref2(i)-ref2(i+1))>40
        ref2(i) = ref2(i+1);
    end
end
for i = 2:length(ref2)
    diff = ref2(i)-ref2(i-1);
    if diff > 20
        ref2(i) = ref2(i-1)+20;
    elseif diff<-20
         ref2(i) = ref2(i-1)-20;   
    end
end

%%
S = readHRHorizonTxt('hrs_horizon.txt');

% 你可以直接用：
trace = S.trace;          % Trace 编号列
Hvals = S.Hvals;          % 每行一个 Trace，各列对应 horizon 的域值

% 例如你的文件里有 Horizon 10/11/12：
ref1 = ((S.Horizon11))';        % Ntrace x 1
% h11 = S.Horizon11;
ref2 = ((S.Horizon12))';        % Ntrace x 1

ref3 = ones(1,nx)*3780;



RR = [ref1;ref2;ref3];
ref1_cor = zeros(nx,1);ref1_cor(:,1) = ref1';ref1_cor(:,2) = x' ;
ref2_cor = zeros(nx,1);ref2_cor(:,1) = ref2';ref2_cor(:,2) = x' ;
ref3_cor = zeros(nx,1);ref3_cor(:,1) = ref3';ref3_cor(:,2) = x' ;


ref = [ref1_cor;ref2_cor;ref3_cor];
z = ref(:,1);x = ref(:,2);
n_points = size(ref,1);
fig = figure(1); hold on;
set(fig,'Units','pixels','Position',[100 100 1800 1800]);
imagesc(1:nx, depthVec, V); axis ij; colormap(jet); colorbar;
plot(1:nx,ref1, 'ko', 'MarkerSize', 4, 'MarkerFaceColor', 'k');
plot(1:nx,ref2, 'ko', 'MarkerSize', 4, 'MarkerFaceColor', 'k');
plot(1:nx,ref3, 'ko', 'MarkerSize', 4, 'MarkerFaceColor', 'k');
axis tight;
title('检测到的层界面'); xlabel('水平索引'); ylabel('深度');
normal_nz = zeros(n_points,1);
normal_nx = zeros(n_points,1);
for i = 2 : (n_points - 1)
    d_z = z(i+1)-z(i-1);
    d_x = x(i+1)-x(i-1);
    % (2) 旋转 90° 得到法向量
    nz =  -d_x;      % normal x 分量  
    nx = d_z;      % normal y 分量  

    % (3) 归一化：N = N / |N|  
    mag = sqrt(nz^2 + nx^2);  
    if mag > 0  
        nz = nz / mag;  
        nx = nx / mag;  
    end  

    normal_nz(i) = nz;  
    normal_nx(i) = nx;
end 
normal_nz(end) = normal_nz(end-1);normal_nx(end) = normal_nx(end-1);
normal_nz(1) = normal_nz(2);normal_nx(1) = normal_nx(2);
Z = [z,normal_nz,normal_nx];
%% 反射截面数据，界面深度+法向量分量

%% 反射权重用于联合反演
WR = ones(a(1),a(2))*0.5;

%% 真实及初始模型
 modvp = v_final;
modvp0 = v_linear;
z = ones(1,a(2))*rec_depth_c';
% figure;
% plot(modvp(:,210),'k',LineWidth=1.5);hold on;plot(modvp0(:,210),'r',LineWidth=1.5);
% legend('Truth','Init');
% grid on;
%% 保存参数
 save('mar_190_700.mat','a','dx','dz',"js",'modvp',"modvp0","Z","src","RR","rec",'WR',"z")
