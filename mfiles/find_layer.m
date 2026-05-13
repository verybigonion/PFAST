clc
clear
close all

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
v_linear(1:5,:) = 1500;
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
m = 100;  % 假定震源数量  
n = 509;   % 假定检波器数量 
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

%% ============ 第三种方案：Canny边界检测法 ============
V = v_final;

% ============ 参数设置 ============
[nz, nx] = size(V);
depthVec = linspace(0, (nz-1)*dz, nz);

% 归一化速度模型到 [0,1]
V_min = min(V(:));
V_max = max(V(:));
V_normalized = (V - V_min) / (V_max - V_min);

% Canny 边界检测（参数需根据实际数据调整）
% 第一个参数是低阈值，第二个是高阈值
edges = edge(V_normalized, 'canny', [0.25, 0.75], 2);

fprintf('Canny边界检测完成...\n');

% ============ 定义深度范围和参数 ============
% 根据实际模型调整这些范围
depth_ranges = {
    [200, 1200],      % 第一层范围（m）
    [1000, 2200],     % 第二层范围（m）
    [2200, 3500]      % 第三层范围（m）
};

num_interfaces = 3;
interface_list = cell(num_interfaces, 1);

% ============ 在每个深度范围内提取层位 ============
for iface = 1:num_interfaces
    fprintf('正在提取第 %d 层界面...\n', iface);
    interface = nan(1, nx);
    
    depth_min = depth_ranges{iface}(1);
    depth_max = depth_ranges{iface}(2);
    
    % 对每一道进行处理
    for ix = 1:nx
        col = edges(:, ix);
        
        % 找出在指定深度范围内的边界点
        valid_idx = find((depthVec >= depth_min) & (depthVec <= depth_max) & col');
        
        if ~isempty(valid_idx)
            % 取该范围内第一个边界点作为层界面
            interface(ix) = depthVec(valid_idx(1));
        end
    end
    
    % ============ 边界处理 ============
    % 步骤1：中值滤波去除离群值
    fprintf('  中值滤波处理...\n');
    interface = medfilt1(interface, 15, 'omitnan');
    
    % 步骤2：处理NaN值 - 线性插值
    fprintf('  填充缺失值...\n');
    interface = inpaint_nans(interface);
    
    % 步骤3：高斯平滑
    fprintf('  高斯平滑处理...\n');
    interface = imgaussfilt(interface, 5);
    
    % 步骤4：斜率约束（保证物理合理性）
    fprintf('  应用斜率约束...\n');
    max_slope = 0.25;  % 最大允许斜率
    for i = 2:nx
        slope = (interface(i) - interface(i-1)) / dx;
        if abs(slope) > max_slope
            interface(i) = interface(i-1) + sign(slope) * max_slope * dx;
        end
    end
    
    % 再次平滑
    interface = imgaussfilt(interface, 3);
    
    interface_list{iface} = interface;
end

ref1 = interface_list{1};
ref2 = interface_list{2};
ref3 = interface_list{3};

fprintf('层位拾取完成！\n');

%% ============ 法向量计算 ============
% 创建完整的参考坐标数据
ref1_cor = [ref1', (1:nx) * dx];
ref2_cor = [ref2', (1:nx) * dx];
ref3_cor = [ref3', (1:nx) * dx];

ref = [ref1_cor; ref2_cor; ref3_cor];
z_ref = ref(:, 1);
x_ref = ref(:, 2);
n_points = size(ref, 1);

% ============ 计算法向量 ============
normal_nz = zeros(n_points, 1);
normal_nx = zeros(n_points, 1);

for i = 2:(n_points - 1)
    d_z = z_ref(i+1) - z_ref(i-1);
    d_x = x_ref(i+1) - x_ref(i-1);
    
    % 旋转90°得到法向量（指向深层）
    nz = -d_x;      % normal z 分量  
    nx = d_z;       % normal x 分量  

    % 归一化：N = N / |N|  
    mag = sqrt(nz^2 + nx^2);  
    if mag > 0  
        nz = nz / mag;  
        nx = nx / mag;  
    end  

    normal_nz(i) = nz;  
    normal_nx(i) = nx;
end 

% 边界点法向量处理
normal_nz(end) = normal_nz(end-1);
normal_nx(end) = normal_nx(end-1);
normal_nz(1) = normal_nz(2);
normal_nx(1) = normal_nx(2);

Z = [z_ref, normal_nz, normal_nx];

%% ============ 可视化结果 ============
fig = figure(1);
set(fig, 'Units', 'pixels', 'Position', [100 100 1800 1000]);

% 显示原始速度模型和检测到的边界
subplot(1, 2, 1);
imagesc((1:nx)*dx, depthVec, V);
axis ij;
colormap jet;
colorbar;
hold on;

% 绘制检测到的三条层位
plot(ref1_cor(:,2), ref1_cor(:,1), 'k-', 'LineWidth', 2, 'DisplayName', '界面1');
plot(ref2_cor(:,2), ref2_cor(:,1), 'w-', 'LineWidth', 2, 'DisplayName', '界面2');
plot(ref3_cor(:,2), ref3_cor(:,1), 'y-', 'LineWidth', 2, 'DisplayName', '界面3');

title('检测到的层界面（Canny边界检测）');
xlabel('水平距离 x (m)');
ylabel('深度 z (m)');
legend('Location', 'best');
grid on;

% 显示Canny边界检测的边界图
subplot(1, 2, 2);
imagesc((1:nx)*dx, depthVec, edges);
axis ij;
colormap gray;
colorbar;
hold on;

% 也绘制拾取的层位
plot(ref1_cor(:,2), ref1_cor(:,1), 'r-', 'LineWidth', 1.5);
plot(ref2_cor(:,2), ref2_cor(:,1), 'g-', 'LineWidth', 1.5);
plot(ref3_cor(:,2), ref3_cor(:,1), 'b-', 'LineWidth', 1.5);

title('Canny边界检测结果');
xlabel('水平距离 x (m)');
ylabel('深度 z (m)');

%% ============ 反射截面数据，界面深度+法向量分量 ============
RR = [ref1; ref2; ref3];

%% 反射权重用于联合反演
WR = ones(a(1), a(2)) * 0.5;

%% 真实及初始模型
modvp = v_final;
modvp0 = v_linear;
z_rec = ones(1, a(2)) * rec_depth_c';

figure;
plot(modvp(:, 210), 'k', 'LineWidth', 1.5);
hold on;
plot(modvp0(:, 210), 'r', 'LineWidth', 1.5);
legend('Truth', 'Init');
grid on;
xlabel('深度样点');
ylabel('速度 (m/s)');
title('真实模型与初始模型对比（第210道）');

%% 保存参数
fprintf('正在保存参数...\n');
save('mar_134_510.mat', 'a', 'dx', 'dz', "js", 'modvp', "modvp0", "Z", "src", "RR", "rec", 'WR', "z_rec")
fprintf('参数保存完成！文件名：mar_134_510.mat\n');

fprintf('\n========== 总结信息 ==========\n');
fprintf('模型尺寸: %d × %d\n', a(1), a(2));
fprintf('网格间隔: dx = %d m, dz = %d m\n', dx, dz);
fprintf('第1层界面深度范围: %.1f - %.1f m\n', min(ref1), max(ref1));
fprintf('第2层界面深度范围: %.1f - %.1f m\n', min(ref2), max(ref2));
fprintf('第3层界面深度范围: %.1f - %.1f m\n', min(ref3), max(ref3));
fprintf('==============================\n');

%% ============ 辅助函数 ============
function y = inpaint_nans(x)
    % 使用线性插值填充NaN值
    % 输入: x - 可能包含NaN的向量
    % 输出: y - 填充后的向量
    
    x = x(:);
    nans = isnan(x);
    
    % 如果全是NaN，直接返回
    if all(nans)
        y = x;
        return
    end
    
    % 如果没有NaN，直接返回
    if ~any(nans)
        y = x;
        return
    end
    
    % 找出有效数据的索引
    valid_idx = find(~nans);
    
    if length(valid_idx) < 2
        % 如果有效数据少于2个，用常数填充
        valid_value = x(valid_idx);
        x(nans) = valid_value;
        y = x;
        return
    end
    
    % 线性插值
    y = x;
    nan_idx = find(nans);
    y(nan_idx) = interp1(valid_idx, x(valid_idx), nan_idx, 'linear', 'extrap');
    
    % 处理外推导致的异常值
    y(isnan(y)) = mean(x(valid_idx));
end