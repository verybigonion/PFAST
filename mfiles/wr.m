mat_path = 'model2d.mat';

% 1) 只加载 Z（尽量减少内存占用）
S = load(mat_path,'a','WR');
WR = S.WR;
a = S.a;
% 2) 修改 Z
WR = ones(a(1),a(2))*0.3;

% 3) 只更新 Z，保留其他变量
save('model2d.mat', 'WR', '-append');