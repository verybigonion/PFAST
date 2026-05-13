clear all
% load model2d
% load mar_134_510.mat;dy = dz;
load mar_190_700.mat;dy = dz;

%%
%to read downT and upT
pathdir=fullfile('..','models');
airidx=find(modvp<500);
for srcid=1:length(js)
    fpname=fullfile(pathdir,['RT_SynMod2D_FW_Src',num2str(srcid-1),'_TTd.2d']);
    fid=fopen(fpname,'r');tmp1=zeros(a(2),a(1),size(RR,1));
    tmp1(:)=fread(fid,inf,'double');
    tmp1=permute(tmp1,[2 1 3]);
    fclose(fid);
    tmp1(tmp1>1000)=NaN;
%     eval(['dT',num2str(ir-1),'=tmp;']);
%     eval(['dT',num2str(ir-1),'(find(dT',num2str(ir-1),'>1000))=NaN;']);
    
    fpname=fullfile(pathdir,['RT_SynMod2D_FW_Src',num2str(srcid-1),'_TTu.2d']);
    fid=fopen(fpname,'r');tmp2=zeros(a(2),a(1),size(RR,1));
    tmp2(:)=fread(fid,inf,'double');
    tmp2=permute(tmp2,[2 1 3]);
    fclose(fid);
    tmp2(tmp2>1000)=NaN;
%     eval(['uT',num2str(ir-1),'=tmp;']);
%     eval(['uT',num2str(ir-1),'(find(uT',num2str(ir-1),'>1000))=NaN;']);
%     clear tmp 
    screen_size = get(0, 'ScreenSize');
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
%         filename=['..\models\RT2layer\snapshot\shot',num2str(srcid),'.tif'];
%      print('-dtiff','-r100',filename);
end

%%
pathdir=fullfile('..','models');
% pathdir='.\';
for iter=1
    fid=fopen(fullfile(pathdir,['RT_SynMod2D_Inv_bf_regu_RT',num2str(iter)]),'r');tmp=zeros(a(2),a(1));tmp(:)=fread(fid,inf,'double');
    tmp=permute(tmp,[2 1 ]);fclose(fid);RTbf=tmp;
    fid=fopen(fullfile(pathdir,['RT_SynMod2D_Inv_af_regu_RT',num2str(iter)]),'r');tmp=zeros(a(2),a(1));tmp(:)=fread(fid,inf,'double');
    tmp=permute(tmp,[2 1 ]);fclose(fid);RTaf=tmp;

    fid=fopen(fullfile(pathdir,['RT_SynMod2D_Inv_bf_regu_R',num2str(iter)]),'r');tmp=zeros(a(2),a(1));tmp(:)=fread(fid,inf,'double');
    tmp=permute(tmp,[2 1 ]);fclose(fid);Rbf=tmp;
    fid=fopen(fullfile(pathdir,['RT_SynMod2D_Inv_af_regu_R',num2str(iter)]),'r');tmp=zeros(a(2),a(1));tmp(:)=fread(fid,inf,'double');
    tmp=permute(tmp,[2 1 ]);fclose(fid);Raf=tmp;

    fid=fopen(fullfile(pathdir,['RT_SynMod2D_Inv_bf_regu_T',num2str(iter)]),'r');tmp=zeros(a(2),a(1));tmp(:)=fread(fid,inf,'double');
    tmp=permute(tmp,[2 1 ]);fclose(fid);Tbf=tmp;
    fid=fopen(fullfile(pathdir,['RT_SynMod2D_Inv_af_regu_T',num2str(iter)]),'r');tmp=zeros(a(2),a(1));tmp(:)=fread(fid,inf,'double');
    tmp=permute(tmp,[2 1 ]);fclose(fid);Taf=tmp;

    subplot(311)
    imagesc([1:a(2)]*dx,[1:a(1)]*dy,Taf);colorbar;axis tight
    % hold on;for i=1:size(RR,2),plot(dx:dx:dx*a(2),RR(:,i),'w.-');end
    title('Gradient of Transmission','fontsize',12,'fontweight','b');
    ylabel('Depth Z (m)','fontsize',12,'fontweight','b');
    set(gca,'fontsize',12,'fontweight','b');
    subplot(312)
    imagesc([1:a(2)]*dx,[1:a(1)]*dy,Raf);colorbar;axis tight
    % hold on;for i=1:size(RR,2),plot(dx:dx:dx*a(2),RR(:,i),'w.-');end
    title('Gradient of Reflection','fontsize',12,'fontweight','b');
    ylabel('Depth Z (m)','fontsize',12,'fontweight','b');
    set(gca,'fontsize',12,'fontweight','b');
    subplot(313)
    imagesc([1:a(2)]*dx,[1:a(1)]*dy,RTaf);colorbar;axis tight
    % hold on;for i=1:size(RR,2),plot(dx:dx:dx*a(2),RR(:,i),'w.-');end
    title('Gradient in use','fontsize',12,'fontweight','b');
    xlabel('Distance X (m)','fontsize',12,'fontweight','b');
    ylabel('Depth Z (m)','fontsize',12,'fontweight','b');
    set(gca,'fontsize',12,'fontweight','b');
end

%%
pathdir=fullfile('..','models');
fid=fopen(fullfile(pathdir,'RT_SynMod2D.finalvp'),'r');tmp=zeros(a(2),a(1));tmp(:)=fread(fid,inf,'double');
tmp=permute(tmp,[2 1]);fclose(fid);

subplot(211)
imagesc([1:a(2)]*dx,[1:a(1)]*dy,tmp-modvp0);
hold on;plot(rec(1:5:end,2),rec(1:5:end,1),'k^');plot(src(:,2),src(:,1),'r*');
for i=1:size(RR,1),plot(dx:dx:dx*a(2),RR(i,:),'.-');hold on;end;hold off
colorbar;caxis([ -400 400])
title('Reflection Tomography');ylabel('Depth Z (m)');
subplot(212)
imagesc([1:a(2)]*dx,[1:a(1)]*dy,modvp-modvp0);
hold on;plot(rec(1:5:end,2),rec(1:5:end,1),'k^');plot(src(:,2),src(:,1),'r*');
for i=1:size(RR,1),plot(dx:dx:dx*a(2),RR(i,:),'.-');hold on;end;hold off
colorbar;caxis([ -400 400])
title('True Perturbation');ylabel('Depth Z (m)');xlabel('Distance X (km)');