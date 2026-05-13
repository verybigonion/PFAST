%%

% fid=fopen("grad_1",'r');tmp=zeros(a(2),a(1));tmp(:)=fread(fid,inf,'double');
% tmp=permute(tmp,[2 1]);fclose(fid);
modvp1 = modvp0;
modvp1(find(modvp0~=330))=3000;
fid=fopen("../build/grad_1",'r');tmp1=zeros(a(2),a(1));tmp1(:)=fread(fid,inf,'double');
tmp1=permute(tmp1,[2 1]);fclose(fid);
figure(1)
% subplot(131)
imagesc([1:a(2)]*dx,[1:a(1)]*dy,tmp1);
colorbar;
colormap turbo;
% subplot(132)
% imagesc([1:a(2)]*dx,[1:a(1)]*dy,modvp,[330,4000]);
% subplot(133)
% imagesc([1:a(2)]*dx,[1:a(1)]*dy,modvp1,[330,4000]);