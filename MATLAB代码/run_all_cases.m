function run_all_cases()
% 三案例大作业运行入口（MATLAB R2026b；案例一需要优化工具箱）
% 运行本文件后，三个案例依次计算，并把表格、摘要和图像写入上一级文件夹。
root=fileparts(mfilename('fullpath')); base=fileparts(root);
mkdir_if_missing(fullfile(base,'计算结果')); mkdir_if_missing(fullfile(base,'运行结果截图'));
case1_production_lp(root); case2_navigation(root); case3_decision(root);
fprintf('\n全部案例已完成。输出位于：%s\n',base);
end
function mkdir_if_missing(p), if ~exist(p,'dir'), mkdir(p); end, end
