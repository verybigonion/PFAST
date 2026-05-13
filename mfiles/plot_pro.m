clear; close all; clc;

iter = 1000;
% load mar_134_510.mat;   % 假设包含 modvp0, modvp, dx, dz, a
% load model2d.mat;
load mar_190_700.mat;
% dz =dy;
nz = a(1);
nx = a(2);

% ---------------------------
% 读反演结果
% ---------------------------
fname = sprintf("../models/RT_SynMod2D_Inv_%d", iter);
fid = fopen(fname, 'rb');
raw = fread(fid, nx*nz, 'double=>double');
fclose(fid);
gname = sprintf("../build/grad_%d",iter);
fid = fopen(gname,'rb');
rawg = fread(fid,nx*nz,'double');
rawg = reshape(rawg,[nx,nz]).';
assert(numel(raw) == nx*nz, '文件大小与 nx*nz 不一致');

% 常见情况：文件中 x 是快方向
minv = reshape(raw, [nx, nz]).';   % 得到 [nz, nx]

% 检查尺寸
assert(all(size(minv) == [nz, nx]), 'minv 尺寸错误');
assert(all(size(modvp0) == [nz, nx]), 'modvp0 尺寸错误');
assert(all(size(modvp)  == [nz, nx]), 'modvp 尺寸错误');

% ---------------------------
% 坐标
% ---------------------------
x = (0:nx-1) * dx;
z = (0:nz-1) * dz;

% 若原始单位是 m，则转 km
if max(x) > 100
    x = x / 1000;
    z = z / 1000;
    xlab = 'x (km)';
    zlab = 'z (km)';
else
    xlab = 'x';
    zlab = 'z';
end

% ---------------------------
% 数据
% ---------------------------
m0    = modvp0;
mtrue = modvp;
% dm    = minv - m0;   % 这是 model update，不是 gradient
dm    = rawg;
vlim = [1500 4450];

tmp = prctile(dm(:), [1 99]);
dmax = max(abs(tmp));
dlim = [-dmax/1.5 dmax];

% ---------------------------
% 画图：别再用会压扁的比例
% ---------------------------
fig = figure('Color','w', 'Units','centimeters', 'Position',[2 2 34 16]);
tl = tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
title(tl, sprintf('Marmousi | Iter = %d', iter), ...
    'FontName','Times New Roman', 'FontSize',13, 'FontWeight','bold');

fs = 11;
lw = 1.0;

% 1
ax1 = nexttile;
imagesc(x, z, m0, vlim);
set(ax1, 'YDir','reverse', 'FontName','Times New Roman', 'FontSize',fs, ...
    'LineWidth',lw, 'TickDir','out', 'Box','on');
title('Initial Model');
xlabel(xlab); ylabel(zlab);
colormap(ax1, turbo(256));
cb1 = colorbar; cb1.Label.String = 'Velocity (m/s)';

% 2
ax2 = nexttile;
imagesc(x, z, minv, vlim);
set(ax2, 'YDir','reverse', 'FontName','Times New Roman', 'FontSize',fs, ...
    'LineWidth',lw, 'TickDir','out', 'Box','on');
title('Inverted Model');
xlabel(xlab); ylabel(zlab);
colormap(ax2, turbo(256));
cb2 = colorbar; cb2.Label.String = 'Velocity (m/s)';

% 3
ax3 = nexttile;
imagesc(x, z, dm, dlim);
set(ax3, 'YDir','reverse', 'FontName','Times New Roman', 'FontSize',fs, ...
    'LineWidth',lw, 'TickDir','out', 'Box','on');
title('Gradient');
xlabel(xlab); ylabel(zlab);
colormap(ax3, local_redblue(256));
cb3 = colorbar; cb3.Label.String = '\Delta';

% 4
ax4 = nexttile;
imagesc(x, z, mtrue, vlim);
set(ax4, 'YDir','reverse', 'FontName','Times New Roman', 'FontSize',fs, ...
    'LineWidth',lw, 'TickDir','out', 'Box','on');
title('Ground Truth');
xlabel(xlab); ylabel(zlab);
colormap(ax4, turbo(256));
cb4 = colorbar; cb4.Label.String = 'Velocity (m/s)';

% exportgraphics(fig, sprintf('Marmousi_iter_%d.png',iter), 'Resolution',600);
% exportgraphics(fig, sprintf('Marmousi_iter_%d.pdf',iter), 'ContentType','vector');

% ---------------------------
function cmap = local_redblue(n)
if nargin < 1, n = 256; end
r = [linspace(0,1,n/2), ones(1,n/2)];
g = [linspace(0,1,n/2), linspace(1,0,n/2)];
b = [ones(1,n/2), linspace(1,0,n/2)];
cmap = [r(:), g(:), b(:)];
end