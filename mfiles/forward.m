clear all
% load model2d
% load mar_134_510.mat;dy = dz;
load mar_190_700.mat;dy = dz;

x=dx:dx:a(2)*dx;y=dy:dy:a(1)*dy;

figure(1)
subplot(311)
imagesc(x,y,modvp);colorbar;
hold on;box on;title('True Model');ylabel('Depth (m)');
plot(rec(1:end,2),rec(1:end,1),'g^');
%plot3(src(25:50:end,2),src(25:50:end,1),src(25:50:end,3),'r*');
plot(src(:,2),src(:,1),'r*');
for i=1:size(RR,1),plot(dx:dx:dx*a(2),RR(i,:),'.-');hold on;end
axis equal tight;hold off;
daspect([1 0.5 1])
subplot(312)
imagesc(x,y,modvp0);colorbar;
box on;title('Background Model');ylabel('Depth (m)');
axis equal tight;
daspect([1 0.5 1])
subplot(313)
imagesc(x,y,modvp-modvp0);colorbar;
hold on;plot(dx:dx:dx*a(2),z,'r:');hold off
box on;title('Anomaly');xlabel('Distance (m)');ylabel('Depth (m)');
axis equal tight;
daspect([1 0.5 1])

%%
% pathdir='..\models';
% fid=fopen([pathdir,'\RT_SynMod2D_FW.rec'],'wb');
pathdir=fullfile('..','models');
fid = fopen(fullfile(pathdir,'RT_SynMod2D_FW.rec'),'wb');
fwrite(fid,permute(rec,[2 1]),'double');
fclose(fid);
fid=fopen(fullfile(pathdir,'RT_SynMod2D.src'),'wb');
fwrite(fid,permute(src,[2 1]),'double');
fclose(fid);
fid=fopen(fullfile(pathdir,'RT_SynMod2D.ref'),'wb');
fwrite(fid,permute(Z,[2 1]),'double');
fclose(fid);
fid=fopen(fullfile(pathdir,'RT_SynMod2D_FW.vp'),'wb');
fwrite(fid,permute(modvp,[2 1]),'double');
fclose(fid);
fid=fopen(fullfile(pathdir,'RT_SynMod2D_Inv.vp'),'wb');
fwrite(fid,permute(modvp0,[2 1]),'double');
fclose(fid);
fid=fopen(fullfile(pathdir,'RT_SynMod2D_Inv.wr'),'wb');
fwrite(fid,permute(WR,[2 1]),'double');
fclose(fid);

%%
pathdir=fullfile('..','par');
fid=fopen(fullfile(pathdir,'RT_SynMod2D_FW.inp'),'w');
fprintf(fid,'#The Input file for Travel time Tomography using Fast Sweeping Method \n');
fprintf(fid,'#software developed by Junwei Huang @ NRCan, Ottawa, starting from Mar 08, 2010\n');
fprintf(fid,'#====================\n');
fprintf(fid,'#The file name of the initial velocity\n');
fprintf(fid,'../models/RT_SynMod2D_FW.vp\n');
fprintf(fid,'#The file name of the source locations\n');
fprintf(fid,'../models/RT_SynMod2D.src\n');
fprintf(fid,'%d %d\n',size(src,1),size(src,2));
fprintf(fid,'#The file name of the receiver locations for Tran and Reflection\n');
fprintf(fid,'../models/RT_SynMod2D_FW.rec\n');
fprintf(fid,'%d %d\n',size(rec,1),size(rec,2));
fprintf(fid,'#The file name of the reflector locations\n');
fprintf(fid,'../models/RT_SynMod2D.ref\n');
fprintf(fid,'%d %d\n',size(Z,1),size(Z,2));
fprintf(fid,'#Size of the model, rows, columns, sample interval\n');
fprintf(fid,'%f %f %f %f\n',a(1),a(2),dx,dy);
fprintf(fid,'#===Output the inversed model===\n');
fprintf(fid,'../models/RT_SynMod2D.finalvp\n');
fprintf(fid,'#===Regularization Parameter: nux, nuz\n');
fprintf(fid,'60 10\n');
fprintf(fid,'#===Weighting factor of Reflection (WR)\n');
fprintf(fid,'../models/RT_SynMod2D_Inv.wr\n');
fprintf(fid,'#===Inversion Scheme tag (schemetag) and Line search tag (lsrc)\n');
fprintf(fid,'#recommend: 3 2, 3 3, 1 2, 1 3, 3 1, 2 2, 2 3, 2 1, 0 0\n');
fprintf(fid,'#schemetag:\n');
fprintf(fid,'#	1-HS Nonlinear Conjugate Method\n');
fprintf(fid,'#	2-CGDESCENT Nonlinear Conjugate Method\n');
fprintf(fid,'#	3-L-BFGS quasi-newton method\n');
fprintf(fid,'#	0-Steepest Decent method\n');
fprintf(fid,'#lsr:\n');
fprintf(fid,'#	1-Secant method with exact Conditions\n');
fprintf(fid,'#	2-Secant method Line Search with Strong Wolfe Conditions\n');
fprintf(fid,'#	3-Cubic Interpolation method with Strong Wolfe Conditions\n');
fprintf(fid,'#	0-No Line Search for Steepest Decent only\n');
fprintf(fid,'3 2\n');
fclose(fid);