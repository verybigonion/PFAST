% 假设你有三维数据：A(y, x, frame)
load mar_134_510
A=[];
for k=10:10:1500
    filename =sprintf("../models/RT_SynMod2D_Inv_%d",k);
    fid=fopen(filename,'r');tmp1=zeros(a(2),a(1));tmp1(:)=fread(fid,inf,'double');
    tmp1=permute(tmp1,[2 1]);fclose(fid);
    A(:,:,k/10)=tmp1;
end

figure('Color','w');
h = imagesc(A(:,:,1));      % 只画一次
axis image;
colormap parula;
colorbar;

% （可选）固定颜色映射范围，避免每帧颜色尺度变化
caxis([min(A(:)), max(A(:))]);

% （可选）加标题显示帧数
title('Frame 1');

for k = 1:150
    set(h, 'CData', A(:,:,k));  % 只更新图像数据
    title(sprintf('Frame %d', k));
    drawnow;                      % 立即刷新图窗
    % pause(0.03);               % 可选：控制播放速度
end