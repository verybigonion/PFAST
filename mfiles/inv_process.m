clear all
% load model2d
% load mar_134_510.mat;dy = dz;
load mar_190_700.mat;dy = dz;

%%
% run after travel time is calculated
% to create inversion input files
pathdir=fullfile('..','models');
fid=fopen(fullfile(pathdir,'RT_SynMod2D_FW_Tr2D.bin'),'r');
tmp=zeros(size(Z,1)/a(2)+1,size(rec,1));
tmp(:)=fread(fid,inf,'double');
tmp=permute(tmp,[2 1]);fclose(fid);Tr=tmp;clear tmp
%%
tri=22801:24900;
plot(tri,1000*Tr(tri,1),'k.-',tri,1000*Tr(tri,2),'r.-',tri,1000*Tr(tri,3),'g.-');grid on;
axis tight; legend('Transmission','1^s^t Reflection','2^n^d Reflection');
xlabel('Trace Number');ylabel('Travel Time (ms)');set(gca,'ydir','reverse');hold off

nTr=zeros(size(Tr));
for j=1:length(Tr(1,:))
    for i=1:length(Tr(:,j))
        nTr(i,j)=Tr(i,j)+(rand(1)-0.5)*sqrt(12)*Tr(i,1)*2/100;
    end
end

% plot(tri,1000*nTr(tri,1),'k.-',tri,1000*nTr(tri,2),'r.-',tri,1000*nTr(tri,3),'g.-');grid on;
% axis([-inf inf -50 2050]); 
axis tight;
legend('Transmission','1^s^t Reflection','2^n^d Reflection');
title('Travel Time with 2% Noise')
xlabel('Trace Number');ylabel('Noisy Travel Time (ms)');set(gca,'ydir','reverse');
hold off

%%
rec2=[rec(:,1:4) nTr];
rec2(:,6)=0;
pathdir=fullfile('..','models');%%
% run after travel time is calculated
% to create inversion input files
pathdir=fullfile('..','models');
fid=fopen(fullfile(pathdir,'RT_SynMod2D_FW_Tr2D.bin'),'r');tmp=zeros(size(Z,1)/a(2)+1,size(rec,1));tmp(:)=fread(fid,inf,'double');
tmp=permute(tmp,[2 1]);fclose(fid);Tr=tmp;clear tmp
%%
tri=22801:24900;
% plot(tri,1000*Tr(tri,1),'k.-',tri,1000*Tr(tri,2),'r.-',tri,1000*Tr(tri,3),'g.-');grid on;
axis tight; legend('Transmission','1^s^t Reflection','2^n^d Reflection');
xlabel('Trace Number');ylabel('Travel Time (ms)');set(gca,'ydir','reverse');hold off

nTr=zeros(size(Tr));
for j=1:length(Tr(1,:))
    for i=1:length(Tr(:,j))
        nTr(i,j)=Tr(i,j)+(rand(1)-0.5)*sqrt(12)*Tr(i,1)*2/100;
    end
end

% plot(tri,1000*nTr(tri,1),'k.-',tri,1000*nTr(tri,2),'r.-',tri,1000*nTr(tri,3),'g.-');grid on;
% axis([-inf inf -50 2050]);
axis tight;
legend('Transmission','1^s^t Reflection','2^n^d Reflection');
title('Travel Time with 2% Noise')
xlabel('Trace Number');ylabel('Noisy Travel Time (ms)');set(gca,'ydir','reverse');hold off

%%
rec2=[rec(:,1:4) nTr];
rec2(:,6)=0;
pathdir=fullfile('..','models');
fid=fopen(fullfile(pathdir,'RT_SynMod2D_Inv_rand2p.rec'),'wb');
fwrite(fid,permute(rec2,[2 1]),'double');
fclose(fid);

rec2=[rec(:,1:4) Tr];
rec2(:,6)=0;
pathdir=fullfile('..','models');
fid=fopen(fullfile(pathdir,'RT_SynMod2D_Inv.rec'),'wb');
fwrite(fid,permute(rec2,[2 1]),'double');
fclose(fid);
        
fid=fopen(fullfile(pathdir,'RT_SynMod2D_Inv_rand2p.rec'),'wb');
fwrite(fid,permute(rec2,[2 1]),'double');
fclose(fid);

rec2=[rec(:,1:4) Tr];
rec2(:,6)=0;
pathdir=fullfile('..','models');
fid=fopen(fullfile(pathdir,'RT_SynMod2D_Inv.rec'),'wb');
fwrite(fid,permute(rec2,[2 1]),'double');
fclose(fid);
        
%%
pathdir=fullfile('..','par');
fid=fopen(fullfile(pathdir,'RT_SynMod2D_Inv.inp'),'w');
fprintf(fid,'#The Input file for Travel time Tomography using Fast Sweeping Method \n');
fprintf(fid,'#software developed by Junwei Huang @ NRCan, Ottawa, starting from Mar 08, 2010\n');
fprintf(fid,'#====================\n');
fprintf(fid,'#The file name of the initial velocity\n');
fprintf(fid,'../models/RT_SynMod2D_Inv.vp\n');
fprintf(fid,'#The file name of the source locations\n');
fprintf(fid,'../models/RT_SynMod2D.src\n');
fprintf(fid,'%d %d\n',size(src,1),size(src,2));
fprintf(fid,'#The file name of the receiver locations for Tran and Reflection\n');
fprintf(fid,'../models/RT_SynMod2D_Inv_rand2p.rec\n');
fprintf(fid,'%d %d\n',size(rec2,1),size(rec2,2));
fprintf(fid,'#The file name of the reflector locations\n');
fprintf(fid,'../models/RT_SynMod2D.ref\n');
fprintf(fid,'%d %d\n',size(Z,1),size(Z,2));
fprintf(fid,'#Size of the model, rows, columns, sample interval\n');
fprintf(fid,'%f %f %f %f\n',a(1),a(2),dx,dy);
fprintf(fid,'#===Output the inversed model===\n');
fprintf(fid,'../models/RT_SynMod2D.finalvp\n');
fprintf(fid,'#===Regularization Parameter: nux, nuz\n');
fprintf(fid,'60 20\n');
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
