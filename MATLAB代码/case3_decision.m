function case3_decision(root)
% 制造企业产能扩张的不确定型决策。收益矩阵为模拟情景数据。
% 设置结果表和图像的保存位置。
base=fileparts(root);out=fullfile(base,'计算结果');figs=fullfile(base,'运行结果截图');
plans={'小幅改造';'新建生产线';'外协生产'};states={'需求高';'需求中';'需求低';'原料紧缺'};
% 收益矩阵：行表示方案，列表示需求和原料状态；数值为模拟数据。
payoff=[780 430 120 -180; 1250 520 -240 -520; 520 390 210 80];
% 三种非概率准则：乐观、悲观(Maximin)、最小最大后悔值
% 分别计算每个方案的最好收益、最差收益和最大后悔值。
best=max(payoff,[],2); worst=min(payoff,[],2); stateBest=max(payoff,[],1);regret=stateBest-payoff;maxRegret=max(regret,[],2);
% 根据三种非概率准则确定对应的方案。
[~,iOpt]=max(best);[~,iPes]=max(worst);[minReg,iReg]=min(maxRegret);
T=array2table(payoff,'VariableNames',{'需求高','需求中','需求低','原料紧缺'});T=addvars(T,string(plans),'Before',1,'NewVariableNames','方案');
R=array2table(regret,'VariableNames',{'需求高','需求中','需求低','原料紧缺'});R=addvars(R,string(plans),'Before',1,'NewVariableNames','方案');
C=table(string(plans),best,worst,maxRegret,'VariableNames',{'方案','最大收益_万元','最小收益_万元','最大后悔值_万元'});
writetable(T,fullfile(out,'案例3_收益矩阵.csv'),'Encoding','UTF-8');writetable(R,fullfile(out,'案例3_后悔值矩阵.csv'),'Encoding','UTF-8');writetable(C,fullfile(out,'案例3_准则比较.csv'),'Encoding','UTF-8');
fid=fopen(fullfile(out,'案例3_摘要.txt'),'w','n','UTF-8');fprintf(fid,'收益单位：万元，决策期：未来三年累计经营收益。\n乐观准则：%s（最大可能收益 %.0f 万元）\n悲观准则：%s（最差情形收益 %.0f 万元）\n最小最大后悔值准则：%s（最大后悔值 %.0f 万元）\n',plans{iOpt},best(iOpt),plans{iPes},worst(iPes),plans{iReg},minReg);fclose(fid);
fig=figure('Visible','off','Color','w','Position',[100 100 1080 450]);tiledlayout(1,2);nexttile;bar(payoff,'grouped');set(gca,'XTickLabel',plans,'FontName','Microsoft YaHei');ylabel('累计收益（万元）');legend(states,'Location','best');title('扩产方案收益矩阵（模拟）','FontName','Microsoft YaHei');grid on;nexttile;bar(maxRegret);set(gca,'XTickLabel',plans,'FontName','Microsoft YaHei');ylabel('最大后悔值（万元）');title(['最小最大后悔值选择：',plans{iReg}],'FontName','Microsoft YaHei');grid on;exportgraphics(fig,fullfile(figs,'案例3_扩产决策.png'),'Resolution',180);close(fig);
fprintf('案例三：乐观=%s；悲观=%s；最小最大后悔=%s（%.0f万元）\n',plans{iOpt},plans{iPes},plans{iReg},minReg);
end
