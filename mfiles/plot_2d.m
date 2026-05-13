%%
clear all;
iter =2000;
% load model2d
% load mar_134_510.mat;
load mar_190_700.mat;
dy=dz;
% fid=fopen("grad_1",'r');tmp=zeros(a(2),a(1));tmp(:)=fread(fid,inf,'double');
% tmp=permute(tmp,[2 1]);fclose(fid);
modvp1 = modvp0;
modvp1(find(modvp0~=1500))=3000;
fname = sprintf("../models/RT_SynMod2D_Inv_%d",iter);
fid=fopen(fname,'r');tmp1=zeros(a(2),a(1));tmp1(:)=fread(fid,inf,'double');
tmp1=permute(tmp1,[2 1]);fclose(fid);
gname = sprintf("../build/grad_%d",iter);
fid=fopen(gname,'r');tmp2=zeros(a(2),a(1));tmp2(:)=fread(fid,inf,'double');
tmp2=permute(tmp2,[2 1]);fclose(fid);
fig = figure(1);
title_name = sprintf("Marmousi|Iter=%d", iter);
sgtitle(title_name);
set(fig,'Units','pixels','Position',[100 100 1800 1800]); % 宽:高 = 1200:200 = 6:1
subplot(221)
imagesc([1:a(2)]*dx,[1:a(1)]*dy,modvp0,[1500,4450]);colormap turbo;
colorbar;
set(get(gca, 'XLabel'), 'String', 'x/km');
set(get(gca, 'YLabel'), 'String', 'z/km');
set(get(gca, 'Title'), 'String', 'Initial Model');
subplot(222)
imagesc([1:a(2)]*dx,[1:a(1)]*dy,tmp1,[1500,4450]);
colorbar;
set(get(gca, 'XLabel'), 'String', 'x/km');
set(get(gca, 'YLabel'), 'String', 'z/km');
set(get(gca, 'Title'), 'String', 'Result of Inverse');
subplot(223)
imagesc([1:a(2)]*dx,[1:a(1)]*dy,tmp2);
colorbar;
set(get(gca, 'XLabel'), 'String', 'x/km');
set(get(gca, 'YLabel'), 'String', 'z/km');
set(get(gca, 'Title'), 'String', 'Gradient'); 
subplot(224)
imagesc([1:a(2)]*dx,[1:a(1)]*dy,modvp,[1500,4450]);
colorbar;
set(get(gca, 'XLabel'), 'String', 'x/km');
set(get(gca, 'YLabel'), 'String', 'z/km');
set(get(gca, 'Title'), 'String', 'Ground Truth'); 