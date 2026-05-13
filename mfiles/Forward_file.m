clc
clear 
close all


%load model2d
%load('overtruth.mat');
%load("mar_part.mat")
load("mar_134_510.mat")
%load("Gaussanomaly.mat")
dy = dx;
dx = dz;
x=0:dx:(a(1)-1)*dx;y=0:dy:(a(2)-1)*dy;
figure(1)
imagesc(y,x,modvp);colorbar;
hold on;box on;title('True Model');ylabel('Depth (m)');
plot(rec(1:end,2),rec(1:end,1),'g^');
%plot3(src(25:50:end,2),src(25:50:end,1),src(25:50:end,3),'r*');
plot(src(:,2),src(:,1),'r*');
for i=1:size(RR,1),plot(y,RR(i,:),'.-');hold on;end
hold off;
%daspect([1 0.5 1])
figure(2)
imagesc(y,x,modvp0);colorbar;
box on;title('Background Model');ylabel('Depth (m)');
%daspect([1 0.5 1])
figure(3)
imagesc(y,x,modvp-modvp0);colorbar;
hold on;%plot(y,z,'r:')
 hold off
box on;title('Anomaly');xlabel('Distance (m)');ylabel('Depth (m)');
%daspect([1 0.5 1])

pathdir='../models';
fid=fopen([pathdir,'/RT_MarMod2D_FW.rec'],'wb');
fwrite(fid,permute(rec,[2 1]),'double');
fclose(fid);
fid=fopen([pathdir,'/RT_MarMod2D.src'],'wb');
fwrite(fid,permute(src,[2 1]),'double');
fclose(fid);
fid=fopen([pathdir,'/RT_MarMod2D.ref'],'wb');
fwrite(fid,permute(Z,[2 1]),'double');
fclose(fid);
fid=fopen([pathdir,'/RT_MarMod2D_FW.vp'],'wb');
fwrite(fid,permute(modvp,[2 1]),'double');
fclose(fid);
fid=fopen([pathdir,'/RT_MarMod2D_Inv.vp'],'wb');
fwrite(fid,permute(modvp0,[2 1]),'double');
fclose(fid);
fid=fopen([pathdir,'/RT_MarMod2D_Inv.wr'],'wb'); %反射权重
fwrite(fid,permute(WR,[2 1]),'double');
fclose(fid);

%%  forward parameter file
pathpar = fullfile('..','par');
fid=fopen(fullfile(pathpar,'RT_SynMod2D_FW.inp'),'w');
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
fprintf(fid,'#\t1-HS Nonlinear Conjugate Method\n');
fprintf(fid,'#\t2-CGDESCENT Nonlinear Conjugate Method\n');
fprintf(fid,'#\t3-L-BFGS quasi-newton method\n');
fprintf(fid,'#\t0-Steepest Decent method\n');
fprintf(fid,'#lsr:\n');
fprintf(fid,'#\t1-Secant method with exact Conditions\n');
fprintf(fid,'#\t2-Secant method Line Search with Strong Wolfe Conditions\n');
fprintf(fid,'#\t3-Cubic Interpolation method with Strong Wolfe Conditions\n');
fprintf(fid,'#\t0-No Line Search for Steepest Decent only\n');
fprintf(fid,'3 2\n');
fclose(fid);

%% inversion parameter file

pathdir='../par';
fid=fopen([pathdir,'/RT_MarMod2D_Inv.inp'],'w');%反演参数文件
fprintf(fid,'#The Input file for Travel time Tomography using Fast Sweeping Method \n');
fprintf(fid,'#software developed by Junwei Huang @ NRCan, Ottawa, starting from Mar 08, 2010\n');
fprintf(fid,'#====================\n');
fprintf(fid,'#The file name of the initial velocity\n');
fprintf(fid,'../models/RT_MarMod2D_Inv.vp\n');
fprintf(fid,'#The file name of the source locations\n');
fprintf(fid,'../models/RT_MarMod2D.src\n');
fprintf(fid,'%d %d\n',size(src,1),size(src,2));
fprintf(fid,'#The file name of the receiver locations for Tran and Reflection\n');
fprintf(fid,'../models/RT_MarMod2D_Inv_rand2p.rec\n');
fprintf(fid,'%d %d\n',size(rec,1),size(rec,2));
fprintf(fid,'#The file name of the reflector locations\n');
fprintf(fid,'../models/RT_MarMod2D.ref\n');
fprintf(fid,'%d %d\n',size(Z,1),size(Z,2));
fprintf(fid,'#Size of the model, rows, columns, sample interval\n');
fprintf(fid,'%f %f %f %f\n',a(1),a(2),dx,dy);
fprintf(fid,'#===Output the inversed model===\n');
fprintf(fid,'../models/RT_MarMod2D.finalvp\n');
fprintf(fid,'#===Regularization Parameter: nux, nuz\n');
fprintf(fid,'60 20\n');
fprintf(fid,'#===Weighting factor of Reflection (WR)\n');
fprintf(fid,'../models/RT_MarMod2D_Inv.wr\n');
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

%%
%to read downT and upT
% pathdir='D:\走时反演\models';
% airidx=find(modvp<500);
% for srcid=1:length(js)
%     fpname=[pathdir,'\RT_SynMod2D_FW_Src',num2str(srcid-1),'_TTd.2d'];
%     fid=fopen(fpname,'r');tmp1=zeros(a(2),a(1),size(RR,1));
%     tmp1(:)=fread(fid,inf,'double');
%     tmp1=permute(tmp1,[2 1 3]);
%     fclose(fid);
%     tmp1(tmp1>1000)=NaN;
% %     eval(['dT',num2str(ir-1),'=tmp;']);
% %     eval(['dT',num2str(ir-1),'(find(dT',num2str(ir-1),'>1000))=NaN;']);
%     
%     fpname=[pathdir,'\RT_SynMod2D_FW_Src',num2str(srcid-1),'_TTu.2d'];
%     fid=fopen(fpname,'r');tmp2=zeros(a(2),a(1),size(RR,1));
%     tmp2(:)=fread(fid,inf,'double');
%     tmp2=permute(tmp2,[2 1 3]);
%     fclose(fid);
%     tmp2(tmp2>1000)=NaN;
% %     eval(['uT',num2str(ir-1),'=tmp;']);
% %     eval(['uT',num2str(ir-1),'(find(uT',num2str(ir-1),'>1000))=NaN;']);
% %     clear tmp 
%     screen_size = get(0, 'ScreenSize');
%     f1 = figure(1);
%     set(f1, 'Position', [0 0 screen_size(3) screen_size(4) ] );
%     set(gcf,'PaperPositionMode','auto')   
%     for ir=1:size(RR,1)
%         subplot(size(RR,1),1,ir)
%         imagesc(x,y,modvp);colorbar;hold on;
%         for i=1:size(RR,1),plot(dx:dx:dx*a(2),RR(i,:),'k');hold on;end
%         dT(:,:)=tmp1(:,:,ir);dT(airidx)=NaN;
%         uT(:,:)=tmp2(:,:,ir);uT(airidx)=NaN;
%         contour(x,y,dT,30,'w','linewidth',2);
%         contour(x,y,uT,30,'r','linewidth',2);
% %         eval(['contour(x2,y2,dT',num2str(ir-1),'(:,:),30,''w'')']);
% %         eval(['contour(x2,y2,uT',num2str(ir-1),'(:,:),30,''r'')']);
%         axis equal tight
% %         set(gca,'dataaspectratio',[1 0.2 1])
%         caxis([2000 4000])
%         plot(rec(1:10:end,2),rec(1:10:end,1),'^','MarkerEdgeColor','g','MarkerFaceColor','g','MarkerSize',12);
%         plot(src(srcid,2),src(srcid,1),'*','MarkerEdgeColor','r','MarkerFaceColor','r','MarkerSize',12);
%         title(['Shot ',num2str(srcid)],'fontsize',18,'fontweight','b');
%         xlabel('Horizon X (m)','fontsize',18,'fontweight','b');
%         ylabel('Depth Z (m)','fontsize',18,'fontweight','b');
%         set(gca,'fontsize',18,'fontweight','b');
%         
% 
%     end
%     pause(0.1);
% %         filename=['..\models\RT2layer\snapshot\shot',num2str(srcid),'.tif'];
% %      print('-dtiff','-r100',filename);
% end



% load ("PFAST-master\mfiles\model2d.mat")



pathdir='../par';
fid=fopen([pathdir,'/RT_MarMod2D_FW.inp'],'w');
fprintf(fid,'#The Input file for Travel time Tomography using Fast Sweeping Method \n');
% fprintf(fid,'#software devel%);

pathdir='../par';
fid=fopen([pathdir,'/RT_MarMod2D_Inv.inp'],'w');
fprintf(fid,'#The Input file for Travel time Tomography using Fast Sweeping Method \n');
fprintf(fid,'#software developed by Junwei Huang @ NRCan, Ottawa, starting from Mar 08, 2010\n');
fprintf(fid,'#====================\n');
fprintf(fid,'#The file name of the initial velocity\n');
fprintf(fid,'../models/RT_MarMod2D_Inv.vp\n');
fprintf(fid,'#The file name of the source locations\n');
fprintf(fid,'../models/RT_MarMod2D.src\n');
fprintf(fid,'%d %d\n',size(src,1),size(src,2));
fprintf(fid,'#The file name of the receiver locations for Tran and Reflection\n');
fprintf(fid,'../models/RT_MarMod2D_Inv_rand2p.rec\n');
fprintf(fid,'%d %d\n',size(rec2,1),size(rec2,2));
fprintf(fid,'#The file name of the reflector locations\n');
fprintf(fid,'../models/RT_MarMod2D.ref\n');
fprintf(fid,'%d %d\n',size(Z,1),size(Z,2));
fprintf(fid,'#Size of the model, rows, columns, sample interval\n');
fprintf(fid,'%f %f %f %f\n',a(1),a(2),dx,dy);
fprintf(fid,'#===Output the inversed model===\n');
fprintf(fid,'../models/RT_MarMod2D.finalvp\n');
fprintf(fid,'#===Regularization Parameter: nux, nuz\n');
fprintf(fid,'60 20\n');
fprintf(fid,'#===Weighting factor of Reflection (WR)\n');
fprintf(fid,'../models/RT_MarMod2D_Inv.wr\n');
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

%%
%to read downT and upT
% pathdir='D:\走时反演\models';
% airidx=find(modvp<500);
% for srcid=1:length(js)
%     fpname=[pathdir,'\RT_SynMod2D_FW_Src',num2str(srcid-1),'_TTd.2d'];
%     fid=fopen(fpname,'r');tmp1=zeros(a(2),a(1),size(RR,1));
%     tmp1(:)=fread(fid,inf,'double');
%     tmp1=permute(tmp1,[2 1 3]);
%     fclose(fid);
%     tmp1(tmp1>1000)=NaN;
% %     eval(['dT',num2str(ir-1),'=tmp;']);
% %     eval(['dT',num2str(ir-1),'(find(dT',num2str(ir-1),'>1000))=NaN;']);
%     
%     fpname=[pathdir,'\RT_SynMod2D_FW_Src',num2str(srcid-1),'_TTu.2d'];
%     fid=fopen(fpname,'r');tmp2=zeros(a(2),a(1),size(RR,1));
%     tmp2(:)=fread(fid,inf,'double');
%     tmp2=permute(tmp2,[2 1 3]);
%     fclose(fid);
%     tmp2(tmp2>1000)=NaN;
% %     eval(['uT',num2str(ir-1),'=tmp;']);
% %     eval(['uT',num2str(ir-1),'(find(uT',num2str(ir-1),'>1000))=NaN;']);
% %     clear tmp 
%     screen_size = get(0, 'ScreenSize');
%     f1 = figure(1);
%     set(f1, 'Position', [0 0 screen_size(3) screen_size(4) ] );
%     set(gcf,'PaperPositionMode','auto')   
%     for ir=1:size(RR,1)
%         subplot(size(RR,1),1,ir)
%         imagesc(x,y,modvp);colorbar;hold on;
%         for i=1:size(RR,1),plot(dx:dx:dx*a(2),RR(i,:),'k');hold on;end
%         dT(:,:)=tmp1(:,:,ir);dT(airidx)=NaN;
%         uT(:,:)=tmp2(:,:,ir);uT(airidx)=NaN;
%         contour(x,y,dT,30,'w','linewidth',2);
%         contour(x,y,uT,30,'r','linewidth',2);
% %         eval(['contour(x2,y2,dT',num2str(ir-1),'(:,:),30,''w'')']);
% %         eval(['contour(x2,y2,uT',num2str(ir-1),'(:,:),30,''r'')']);
%         axis equal tight
% %         set(gca,'dataaspectratio',[1 0.2 1])
%         caxis([2000 4000])
%         plot(rec(1:10:end,2),rec(1:10:end,1),'^','MarkerEdgeColor','g','MarkerFaceColor','g','MarkerSize',12);
%         plot(src(srcid,2),src(srcid,1),'*','MarkerEdgeColor','r','MarkerFaceColor','r','MarkerSize',12);
%         title(['Shot ',num2str(srcid)],'fontsize',18,'fontweight','b');
%         xlabel('Horizon X (m)','fontsize',18,'fontweight','b');
%         ylabel('Depth Z (m)','fontsize',18,'fontweight','b');
%         set(gca,'fontsize',18,'fontweight','b');
%         
% 
%     end
%     pause(0.1);
% %         filename=['..\models\RT2layer\snapshot\shot',num2str(srcid),'.tif'];
% %      print('-dtiff','-r100',filename);
% end



% load ("PFAST-master\mfiles\model2d.mat")
%
pathdir='../par';
fid=fopen([pathdir,'/RT_MarMod2D_Inv.inp'],'w');
fprintf(fid,'#The Input file for Travel time Tomography using Fast Sweeping Method \n');
fprintf(fid,'#software developed by Junwei Huang @ NRCan, Ottawa, starting from Mar 08, 2010\n');
fprintf(fid,'#====================\n');
fprintf(fid,'#The file name of the initial velocity\n');
fprintf(fid,'../models/RT_MarMod2D_Inv.vp\n');
fprintf(fid,'#The file name of the source locations\n');
fprintf(fid,'../models/RT_MarMod2D.src\n');
fprintf(fid,'%d %d\n',size(src,1),size(src,2));
fprintf(fid,'#The file name of the receiver locations for Tran and Reflection\n');
fprintf(fid,'../models/RT_MarMod2D_Inv_rand2p.rec\n');
fprintf(fid,'%d %d\n',size(rec2,1),size(rec2,2));
fprintf(fid,'#The file name of the reflector locations\n');
fprintf(fid,'../models/RT_MarMod2D.ref\n');
fprintf(fid,'%d %d\n',size(Z,1),size(Z,2));
fprintf(fid,'#Size of the model, rows, columns, sample interval\n');
fprintf(fid,'%f %f %f %f\n',a(1),a(2),dx,dy);
fprintf(fid,'#===Output the inversed model===\n');
fprintf(fid,'../models/RT_MarMod2D.finalvp\n');
fprintf(fid,'#===Regularization Parameter: nux, nuz\n');
fprintf(fid,'60 20\n');
fprintf(fid,'#===Weighting factor of Reflection (WR)\n');
fprintf(fid,'../models/RT_MarMod2D_Inv.wr\n');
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

%%
%to read downT and upT
% pathdir='D:\走时反演\models';
% airidx=find(modvp<500);
% for srcid=1:length(js)
%     fpname=[pathdir,'\RT_SynMod2D_FW_Src',num2str(srcid-1),'_TTd.2d'];
%     fid=fopen(fpname,'r');tmp1=zeros(a(2),a(1),size(RR,1));
%     tmp1(:)=fread(fid,inf,'double');
%     tmp1=permute(tmp1,[2 1 3]);
%     fclose(fid);
%     tmp1(tmp1>1000)=NaN;
% %     eval(['dT',num2str(ir-1),'=tmp;']);
% %     eval(['dT',num2str(ir-1),'(find(dT',num2str(ir-1),'>1000))=NaN;']);
%     
%     fpname=[pathdir,'\RT_SynMod2D_FW_Src',num2str(srcid-1),'_TTu.2d'];
%     fid=fopen(fpname,'r');tmp2=zeros(a(2),a(1),size(RR,1));
%     tmp2(:)=fread(fid,inf,'double');
%     tmp2=permute(tmp2,[2 1 3]);
%     fclose(fid);
%     tmp2(tmp2>1000)=NaN;
% %     eval(['uT',num2str(ir-1),'=tmp;']);
% %     eval(['uT',num2str(ir-1),'(find(uT',num2str(ir-1),'>1000))=NaN;']);
% %     clear tmp 
%     screen_size = get(0, 'ScreenSize');
%     f1 = figure(1);
%     set(f1, 'Position', [0 0 screen_size(3) screen_size(4) ] );
%     set(gcf,'PaperPositionMode','auto')   
%     for ir=1:size(RR,1)
%         subplot(size(RR,1),1,ir)
%         imagesc(x,y,modvp);colorbar;hold on;
%         for i=1:size(RR,1),plot(dx:dx:dx*a(2),RR(i,:),'k');hold on;end
%         dT(:,:)=tmp1(:,:,ir);dT(airidx)=NaN;
%         uT(:,:)=tmp2(:,:,ir);uT(airidx)=NaN;
%         contour(x,y,dT,30,'w','linewidth',2);
%         contour(x,y,uT,30,'r','linewidth',2);
% %         eval(['contour(x2,y2,dT',num2str(ir-1),'(:,:),30,''w'')']);
% %         eval(['contour(x2,y2,uT',num2str(ir-1),'(:,:),30,''r'')']);
%         axis equal tight
% %         set(gca,'dataaspectratio',[1 0.2 1])
%         caxis([2000 4000])
%         plot(rec(1:10:end,2),rec(1:10:end,1),'^','MarkerEdgeColor','g','MarkerFaceColor','g','MarkerSize',12);
%         plot(src(srcid,2),src(srcid,1),'*','MarkerEdgeColor','r','MarkerFaceColor','r','MarkerSize',12);
%         title(['Shot ',num2str(srcid)],'fontsize',18,'fontweight','b');
%         xlabel('Horizon X (m)','fontsize',18,'fontweight','b');
%         ylabel('Depth Z (m)','fontsize',18,'fontweight','b');
%         set(gca,'fontsize',18,'fontweight','b');
%         
% 
%     end
%     pause(0.1);
% %         filename=['..\models\RT2layer\snapshot\shot',num2str(srcid),'.tif'];
% %      print('-dtiff','-r100',filename);
% end



% load ("PFAST-master\mfiles\model2d.mat")




% oped by Junwei Huang @ NRCan, Ottawa, starting from Mar 08, 2010\n');
fprintf(fid,'#====================\n');
fprintf(fid,'#The file name of the initial velocity\n');
fprintf(fid,'../models/RT_MarMod2D_FW.vp\n');
fprintf(fid,'#The file name of the source locations\n');%

pathdir='../par';
fid=fopen([pathdir,'/RT_MarMod2D_Inv.inp'],'w');
fprintf(fid,'#The Input file for Travel time Tomography using Fast Sweeping Method \n');
fprintf(fid,'#software developed by Junwei Huang @ NRCan, Ottawa, starting from Mar 08, 2010\n');
fprintf(fid,'#====================\n');
fprintf(fid,'#The file name of the initial velocity\n');
fprintf(fid,'../models/RT_MarMod2D_Inv.vp\n');
fprintf(fid,'#The file name of the source locations\n');
fprintf(fid,'../models/RT_MarMod2D.src\n');
fprintf(fid,'%d %d\n',size(src,1),size(src,2));
fprintf(fid,'#The file name of the receiver locations for Tran and Reflection\n');
fprintf(fid,'../models/RT_MarMod2D_Inv_rand2p.rec\n');
fprintf(fid,'%d %d\n',size(rec2,1),size(rec2,2));
fprintf(fid,'#The file name of the reflector locations\n');
fprintf(fid,'../models/RT_MarMod2D.ref\n');
fprintf(fid,'%d %d\n',size(Z,1),size(Z,2));
fprintf(fid,'#Size of the model, rows, columns, sample interval\n');
fprintf(fid,'%f %f %f %f\n',a(1),a(2),dx,dy);
fprintf(fid,'#===Output the inversed model===\n');
fprintf(fid,'../models/RT_MarMod2D.finalvp\n');
fprintf(fid,'#===Regularization Parameter: nux, nuz\n');
fprintf(fid,'60 20\n');
fprintf(fid,'#===Weighting factor of Reflection (WR)\n');
fprintf(fid,'../models/RT_MarMod2D_Inv.wr\n');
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

%%
%to read downT and upT
% pathdir='D:\走时反演\models';
% airidx=find(modvp<500);
% for srcid=1:length(js)
%     fpname=[pathdir,'\RT_SynMod2D_FW_Src',num2str(srcid-1),'_TTd.2d'];
%     fid=fopen(fpname,'r');tmp1=zeros(a(2),a(1),size(RR,1));
%     tmp1(:)=fread(fid,inf,'double');
%     tmp1=permute(tmp1,[2 1 3]);
%     fclose(fid);
%     tmp1(tmp1>1000)=NaN;
% %     eval(['dT',num2str(ir-1),'=tmp;']);
% %     eval(['dT',num2str(ir-1),'(find(dT',num2str(ir-1),'>1000))=NaN;']);
%     
%     fpname=[pathdir,'\RT_SynMod2D_FW_Src',num2str(srcid-1),'_TTu.2d'];
%     fid=fopen(fpname,'r');tmp2=zeros(a(2),a(1),size(RR,1));
%     tmp2(:)=fread(fid,inf,'double');
%     tmp2=permute(tmp2,[2 1 3]);
%     fclose(fid);
%     tmp2(tmp2>1000)=NaN;
% %     eval(['uT',num2str(ir-1),'=tmp;']);
% %     eval(['uT',num2str(ir-1),'(find(uT',num2str(ir-1),'>1000))=NaN;']);
% %     clear tmp 
%     screen_size = get(0, 'ScreenSize');
%     f1 = figure(1);
%     set(f1, 'Position', [0 0 screen_size(3) screen_size(4) ] );
%     set(gcf,'PaperPositionMode','auto')   
%     for ir=1:size(RR,1)
%         subplot(size(RR,1),1,ir)
%         imagesc(x,y,modvp);colorbar;hold on;
%         for i=1:size(RR,1),plot(dx:dx:dx*a(2),RR(i,:),'k');hold on;end
%         dT(:,:)=tmp1(:,:,ir);dT(airidx)=NaN;
%         uT(:,:)=tmp2(:,:,ir);uT(airidx)=NaN;
%         contour(x,y,dT,30,'w','linewidth',2);
%         contour(x,y,uT,30,'r','linewidth',2);
% %         eval(['contour(x2,y2,dT',num2str(ir-1),'(:,:),30,''w'')']);
% %         eval(['contour(x2,y2,uT',num2str(ir-1),'(:,:),30,''r'')']);
%         axis equal tight
% %         set(gca,'dataaspectratio',[1 0.2 1])
%         caxis([2000 4000])
%         plot(rec(1:10:end,2),rec(1:10:end,1),'^','MarkerEdgeColor','g','MarkerFaceColor','g','MarkerSize',12);
%         plot(src(srcid,2),src(srcid,1),'*','MarkerEdgeColor','r','MarkerFaceColor','r','MarkerSize',12);
%         title(['Shot ',num2str(srcid)],'fontsize',18,'fontweight','b');
%         xlabel('Horizon X (m)','fontsize',18,'fontweight','b');
%         ylabel('Depth Z (m)','fontsize',18,'fontweight','b');
%         set(gca,'fontsize',18,'fontweight','b');
%         
% 
%     end
%     pause(0.1);
% %         filename=['..\models\RT2layer\snapshot\shot',num2str(srcid),'.tif'];
% %      print('-dtiff','-r100',filename);
% end



% load ("PFAST-master\mfiles\model2d.mat")

%

pathdir='../par';
fid=fopen([pathdir,'/RT_MarMod2D_Inv.inp'],'w');
fprintf(fid,'#The Input file for Travel time Tomography using Fast Sweeping Method \n');
fprintf(fid,'#software developed by Junwei Huang @ NRCan, Ottawa, starting from Mar 08, 2010\n');
fprintf(fid,'#====================\n');
fprintf(fid,'#The file name of the initial velocity\n');
fprintf(fid,'../models/RT_MarMod2D_Inv.vp\n');
fprintf(fid,'#The file name of the source locations\n');
fprintf(fid,'../models/RT_MarMod2D.src\n');
fprintf(fid,'%d %d\n',size(src,1),size(src,2));
fprintf(fid,'#The file name of the receiver locations for Tran and Reflection\n');
fprintf(fid,'../models/RT_MarMod2D_Inv_rand2p.rec\n');
fprintf(fid,'%d %d\n',size(rec2,1),size(rec2,2));
fprintf(fid,'#The file name of the reflector locations\n');
fprintf(fid,'../models/RT_MarMod2D.ref\n');
fprintf(fid,'%d %d\n',size(Z,1),size(Z,2));
fprintf(fid,'#Size of the model, rows, columns, sample interval\n');
fprintf(fid,'%f %f %f %f\n',a(1),a(2),dx,dy);
fprintf(fid,'#===Output the inversed model===\n');
fprintf(fid,'../models/RT_MarMod2D.finalvp\n');
fprintf(fid,'#===Regularization Parameter: nux, nuz\n');
fprintf(fid,'60 20\n');
fprintf(fid,'#===Weighting factor of Reflection (WR)\n');
fprintf(fid,'../models/RT_MarMod2D_Inv.wr\n');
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

%%
%to read downT and upT
% pathdir='D:\走时反演\models';
% airidx=find(modvp<500);
% for srcid=1:length(js)
%     fpname=[pathdir,'\RT_SynMod2D_FW_Src',num2str(srcid-1),'_TTd.2d'];
%     fid=fopen(fpname,'r');tmp1=zeros(a(2),a(1),size(RR,1));
%     tmp1(:)=fread(fid,inf,'double');
%     tmp1=permute(tmp1,[2 1 3]);
%     fclose(fid);
%     tmp1(tmp1>1000)=NaN;
% %     eval(['dT',num2str(ir-1),'=tmp;']);
% %     eval(['dT',num2str(ir-1),'(find(dT',num2str(ir-1),'>1000))=NaN;']);
%     
%     fpname=[pathdir,'\RT_SynMod2D_FW_Src',num2str(srcid-1),'_TTu.2d'];
%     fid=fopen(fpname,'r');tmp2=zeros(a(2),a(1),size(RR,1));
%     tmp2(:)=fread(fid,inf,'double');
%     tmp2=permute(tmp2,[2 1 3]);
%     fclose(fid);
%     tmp2(tmp2>1000)=NaN;
% %     eval(['uT',num2str(ir-1),'=tmp;']);
% %     eval(['uT',num2str(ir-1),'(find(uT',num2str(ir-1),'>1000))=NaN;']);
% %     clear tmp 
%     screen_size = get(0, 'ScreenSize');
%     f1 = figure(1);
%     set(f1, 'Position', [0 0 screen_size(3) screen_size(4) ] );
%     set(gcf,'PaperPositionMode','auto')   
%     for ir=1:size(RR,1)
%         subplot(size(RR,1),1,ir)
%         imagesc(x,y,modvp);colorbar;hold on;
%         for i=1:size(RR,1),plot(dx:dx:dx*a(2),RR(i,:),'k');hold on;end
%         dT(:,:)=tmp1(:,:,ir);dT(airidx)=NaN;
%         uT(:,:)=tmp2(:,:,ir);uT(airidx)=NaN;
%         contour(x,y,dT,30,'w','linewidth',2);
%         contour(x,y,uT,30,'r','linewidth',2);
% %         eval(['contour(x2,y2,dT',num2str(ir-1),'(:,:),30,''w'')']);
% %         eval(['contour(x2,y2,uT',num2str(ir-1),'(:,:),30,''r'')']);
%         axis equal tight
% %         set(gca,'dataaspectratio',[1 0.2 1])
%         caxis([2000 4000])
%         plot(rec(1:10:end,2),rec(1:10:end,1),'^','MarkerEdgeColor','g','MarkerFaceColor','g','MarkerSize',12);
%         plot(src(srcid,2),src(srcid,1),'*','MarkerEdgeColor','r','MarkerFaceColor','r','MarkerSize',12);
%         title(['Shot ',num2str(srcid)],'fontsize',18,'fontweight','b');
%         xlabel('Horizon X (m)','fontsize',18,'fontweight','b');
%         ylabel('Depth Z (m)','fontsize',18,'fontweight','b');
%         set(gca,'fontsize',18,'fontweight','b');
%         
% 
%     end
%     pause(0.1);
% %         filename=['..\models\RT2layer\snapshot\shot',num2str(srcid),'.tif'];
% %      print('-dtiff','-r100',filename);
% end



% load ("PFAST-master\mfiles\model2d.mat")




fprintf(fid,'../models/RT_MarMod2D.src\n');
fprintf(fid,'%d %d\n',size(src,1),size(src,2));
fprintf(fid,'#The file name of the receiver locations for Tran and Reflection\n');
fprintf(fid,'../models/RT_MarMod2D_FW.rec\n');
fprintf(fid,'%d %d\n',size(rec,1),size(rec,2));
fprintf(fid,'#The file name of the reflector locations\n');
fprintf(fid,'../models/RT_MarMod2D.ref\n');
fprintf(fid,'%d %d\n',size(Z,1),size(Z,2));
fprintf(fid,'#Size of the model, rows, columns, sample interval\n');
fprintf(fid,'%f %f %f %f\n',a(1),a(2),dx,dy);
fprintf(fid,'#===Output the inversed model===\n');
fprintf(fid,'../models/RT_MarMod2D.finalvp\n');
fprintf(fid,'#===Regularization Parameter: nux, nuz\n');
fprintf(fid,'60 10\n');
fprintf(fid,'#===Weighting factor of Reflection (WR)\n');
fprintf(fid,'../models/RT_MarMod2D_Inv.wr\n');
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



