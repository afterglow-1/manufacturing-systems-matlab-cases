function case1_production_lp(root)
% 柑橘加工企业月度产品组合线性规划。所有数值均为教学模拟数据。
% 设置输出文件夹，保证计算结果与图像集中保存。
base=fileparts(root); out=fullfile(base,'计算结果'); figs=fullfile(base,'运行结果截图');
% x=[浓缩橙汁, NFC橙汁, 高端橙汁]，单位：吨/月；利润：千元/吨。
% 目标函数系数：三种产品的单位利润。
profit=[4.8;3.1;6.2];
% 原料橙(吨)、加工线(百小时)、包装能力(千箱)的单位消耗
% 约束矩阵：每一行对应一种有限资源，每一列对应一种产品。
A=[1.65 1.10 1.35; .42 .55 .78; 0 1.0 1.7];
b=[1200;430;620]; ub=[650;500;280];
names={'浓缩橙汁';'NFC橙汁';'高端橙汁'}; resourceNames={'原料橙_吨';'加工线_百小时';'包装能力_千箱'};
opts=optimoptions('linprog','Display','none');
% linprog 默认求最小值，因此将利润最大化改写为最小化利润的相反数。
[x,fval,exitflag,output,lambda]=linprog(-profit,A,b,[],[],zeros(3,1),ub,opts);
if exitflag<=0, error('案例一 linprog 未得到最优解。'); end
% 计算资源使用量、资源剩余量和最大利润。
used=A*x; slack=b-used; z=-fval;
T=table(names,x,profit,x.*profit,'VariableNames',{'产品','月产量_吨','单位利润_千元每吨','利润_千元'});
R=table(resourceNames,b,used,slack,100*used./b,'VariableNames',{'资源','上限','使用量','剩余量','利用率百分比'});
writetable(T,fullfile(out,'案例1_生产计划.csv'),'Encoding','UTF-8'); writetable(R,fullfile(out,'案例1_资源使用.csv'),'Encoding','UTF-8');
fid=fopen(fullfile(out,'案例1_摘要.txt'),'w','n','UTF-8'); fprintf(fid,'最优月利润：%.4f 千元\n',z); for i=1:3,fprintf(fid,'%s：%.4f 吨/月\n',names{i},x(i));end; fprintf(fid,'资源使用：\n');for i=1:3,fprintf(fid,'%s：%.4f / %.4f（余量 %.4f）\n',resourceNames{i},used(i),b(i),slack(i));end;fprintf(fid,'求解器：linprog；迭代次数：%d\n',output.iterations);fclose(fid);
fig=figure('Visible','off','Color','w','Position',[100 100 1050 430]);tiledlayout(1,2);nexttile;bar(x);set(gca,'XTickLabel',names,'FontName','Microsoft YaHei');ylabel('吨/月');title(sprintf('最优生产组合，利润 %.1f 千元/月',z),'FontName','Microsoft YaHei');grid on;nexttile;bar(100*used./b);set(gca,'XTickLabel',resourceNames,'FontName','Microsoft YaHei');ylabel('利用率（%）');title('资源利用率','FontName','Microsoft YaHei');grid on;exportgraphics(fig,fullfile(figs,'案例1_生产计划.png'),'Resolution',180);close(fig);
save(fullfile(out,'案例1_数据与解.mat'),'profit','A','b','ub','x','z','used','slack','lambda');
fprintf('案例一：最优月利润 %.3f 千元；产量（吨）=[%.3f %.3f %.3f]\n',z,x);
end


