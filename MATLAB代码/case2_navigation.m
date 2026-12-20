function case2_navigation(root)
% 美国高速路简化图上的导航查询对比。
base=fileparts(root);
data=fullfile(base,'路网数据'); out=fullfile(base,'计算结果');
figs=fullfile(base,'运行结果截图');
N=readtable(fullfile(data,'nodes_latlon.csv'));
E=readtable(fullfile(data,'edges_distance_km.csv'));
lat=N.latitude; lon=N.longitude; n=height(N);
u=E.source; v=E.target; d=E.distance_km;
assert(isequal(N.node_id,(0:n-1)'),'节点表与道路端点编号不匹配。');
G=graph(u,v,d,n);
s=nearest_city(lat,lon,34.0522,-118.2437);
t=nearest_city(lat,lon,40.7128,-74.0060);
% 用每条道路与球面直线距离的最小比值校准启发函数。
air=haversine(lat(u),lon(u),lat(v),lon(v));
alpha=min([1;d(air>0)./air(air>0)]);
adj=tabulate_edges(u,v,n); zeroH=zeros(n,1);
% 取地理中位线，在跨线道路一端选取割集，递归后再收缩割集。
clock=tic;
order=separator_order((1:n)',lat,lon,adj,false(n,1));
[up,rank]=cch_topology(adj,order);
topSec=toc(clock);
% 拓扑只构造一次，再分别定制两组边权。
clock=tic; [W,via]=cch_customize(up,order,u,v,d); distSec=toc(clock);
speed=55+45*(d>=5)+15*(d>=15); timeMin=60*d./speed;
clock=tic; [WT,viaT]=cch_customize(up,order,u,v,timeMin); timeSec=toc(clock);
GT=graph(u,v,timeMin,n);
[pathBi,timeBi,expandedBi]=bidijkstra_scan(E,n,timeMin,s,t);
[~,matTime]=shortestpath(GT,s,t,'Method','positive');
[timeC,~,pathCT]=cch_query(up,rank,order,WT,viaT,s,t);
assert(abs(timeBi-matTime)<1e-7 && abs(timeC-matTime)<1e-7);
assert(abs(path_weight(pathCT,GT)-timeC)<1e-7);
% 主算例与固定种子抽样：所有查询均来自起终点所在连通分量。
cc=conncomp(G); pool=find(cc==cc(s)); assert(cc(t)==cc(s));
state=rng; rng(2026,'twister'); ids=randperm(numel(pool),40); rng(state);
queries=[s t;reshape(pool(ids),[],2)]; kq=size(queries,1);
values=zeros(kq,4); counts=values; elapsed=values; paths=cell(1,4);
for q=1:kq
    a=queries(q,1); b=queries(q,2);
    h=alpha*haversine(lat,lon,lat(b),lon(b));
    methods={@() search_route(adj,d,a,b,zeroH), ...
        @() search_route(adj,d,a,b,h), ...
        @() search_route(adj,d,a,b,1.5*h), ...
        @() cch_query(up,rank,order,W,via,a,b)};
    [~,ref]=shortestpath(G,a,b,'Method','positive');
    for j=1:4
        query=methods{j}; [z,c,p]=query(); % 先预热，再取五次在线查询的中位数。
        lap=zeros(5,1);
        for rep=1:5, clock=tic; [~,~,~]=query(); lap(rep)=toc(clock); end
        values(q,j)=z; counts(q,j)=c; elapsed(q,j)=1000*median(lap);
        assert(abs(path_weight(p,G)-z)<1e-7,'输出路线与距离不符。');
        if q==1, paths{j}=p; end
    end
    assert(max(abs(values(q,[1 2 4])-ref))<1e-7,'距离交叉核对失败。');
end
labels=["Dijkstra";"A* λ=1";"A* λ=1.5";"CCH"];
T=table(labels,values(1,:)',counts(1,:)',elapsed(1,:)', ...
    median(counts,1)',median(elapsed,1)', ...
    'VariableNames',{'算法','主路线距离_km','主路线处理次数','主路线在线_ms', ...
    '批量处理次数中位数','批量在线_ms中位数'});
write(T,out,'案例2_算法比较.csv');
TQ=table(queries(:,1),queries(:,2),values(:,1),values(:,2),values(:,3), ...
    values(:,4),abs(values(:,4)-values(:,1)),counts(:,1),counts(:,2), ...
    counts(:,3),counts(:,4),elapsed(:,1),elapsed(:,2),elapsed(:,3),elapsed(:,4), ...
    'VariableNames',{'起点','终点','Dijkstra_km','标准A星_km','加权A星_km', ...
    'CCH_km','误差_km','Dijkstra处理次数','标准A星处理次数', ...
    '加权A星处理次数','CCH处理次数','Dijkstra_ms','标准A星_ms', ...
    '加权A星_ms','CCH_ms'});
write(TQ,out,'案例2_CCH大图核对.csv');
write(TQ,out,'案例2_CCH核对.csv');
nUp=sum(cellfun(@numel,up)); nBase=nnz(triu(adjacency(G),1));
TP=table(n,height(E),numel(pool),nUp-nBase,topSec,distSec,timeSec, ...
    alpha,timeBi,timeC,expandedBi,numel(paths{1}), ...
    'VariableNames',{'节点数','边数','连通分量节点数','填充边数','拓扑_s', ...
    '距离定制_s','时间定制_s','启发校准系数','双向时间_min', ...
    'CCH时间_min','时间搜索处理次数','主路线节点数'});
write(TP,out,'案例2_CCH预处理与定制.csv');
path_table(paths{1},N,out,'案例2_洛杉矶至纽约距离最短路径.csv');
path_table(paths{4},N,out,'案例2_CCH距离路径.csv');
path_table(pathBi,N,out,'案例2_洛杉矶至纽约时间最短路径.csv');
fid=fopen(fullfile(out,'案例2_摘要.txt'),'w','n','UTF-8');
fprintf(fid,'路网：%d 个节点、%d 条边；主路线：%d → %d。\n',n,height(E),s,t);
for j=1:4
    fprintf(fid,'%s：%.3f km，处理 %d 个节点，在线 %.3f ms。\n', ...
        labels(j),values(1,j),counts(1,j),elapsed(1,j));
end
fprintf(fid,'CCH 与 Dijkstra 一致：%d/%d；填充边 %d 条。\n',kq,kq,nUp-nBase);
fprintf(fid,'拓扑 %.3f s；距离定制 %.3f s；时间定制 %.3f s。\n', ...
    topSec,distSec,timeSec);
fprintf(fid,'双向 Dijkstra 与 CCH 的模拟最短时间：%.3f min。\n',timeC);
fclose(fid);
save(fullfile(out,'案例2_数据与解.mat'),'queries','values','counts','elapsed', ...
    'paths','pathBi','pathCT','timeBi','timeC','order','topSec','distSec','timeSec');
% 绘制原始路网和 CCH 解包后的路线。
f=figure('Visible','off','Color','w','Position',[100 100 900 455]);
plot([lon(u)';lon(v)'],[lat(u)';lat(v)'],'Color',[.79 .82 .86]); hold on;
p=paths{4}; plot(lon(p),lat(p),'-','LineWidth',2,'Color',[.8 .23 .12]);
plot(lon([s t]),lat([s t]),'o','MarkerFaceColor',[.14 .36 .68]);
xlim([-126 -65]); ylim([23 51]); grid on; xlabel('经度'); ylabel('纬度');
title(sprintf('洛杉矶至纽约的距离最短路线（%.0f km）',values(1,4)));
exportgraphics(f,fullfile(figs,'案例2_跨区路径.png'),'Resolution',180); close(f);
f=figure('Visible','off','Color','w','Position',[100 100 900 410]);
tiledlayout(1,2,'TileSpacing','compact');
nexttile; bar(values(1,:),'FaceColor',[.20 .43 .67]);
xticklabels(labels); ylabel('路线距离（km）'); grid on;
nexttile; bar(counts(1,:),'FaceColor',[.18 .55 .46]);
xticklabels(labels); ylabel('处理节点次数'); set(gca,'YScale','log'); grid on;
exportgraphics(f,fullfile(figs,'案例2_CCH大图比较.png'),'Resolution',180); close(f);
fprintf('案例二：CCH 大图查询 %d/%d 一致，距离 %.3f km，时间 %.3f min。\n', ...
    kq,kq,values(1,4),timeC);
end

function write(T,out,name)
writetable(T,fullfile(out,name),'Encoding','UTF-8');
end

function path_table(p,N,out,name)
T=table((1:numel(p))',p(:),N.latitude(p),N.longitude(p), ...
    'VariableNames',{'序号','节点编号','纬度','经度'});
write(T,out,name);
end

function id=nearest_city(lat,lon,a,b)
[~,id]=min(haversine(lat,lon,a,b));
end

function h=haversine(lat,lon,a,b)
x=sind((a-lat)/2).^2+cosd(lat).*cosd(a).*sind((b-lon)/2).^2;
h=12742*asin(sqrt(min(1,max(0,x))));
end

function adj=tabulate_edges(u,v,n)
% 邻接表每行记录邻居编号和原始边编号。
adj=repmat({zeros(0,2)},n,1);
for k=1:numel(u)
    adj{u(k)}(end+1,:)=[v(k) k];
    adj{v(k)}(end+1,:)=[u(k) k];
end
end

function [cost,count,path]=search_route(adj,w,s,t,h)
% Dijkstra 与 A* 共用同一搜索过程，仅改变启发项。
n=numel(adj); g=inf(n,1); f=g; prev=zeros(n,1);
g(s)=0; f(s)=h(s); count=0;
while true
    [best,u]=min(f);
    if isinf(best), break; end
    f(u)=inf; count=count+1;
    if u==t, break; end
    for row=adj{u}'
        v=row(1); z=g(u)+w(row(2));
        if z<g(v), g(v)=z; f(v)=z+h(v); prev(v)=u; end
    end
end
cost=g(t); path=unwind(prev,s,t);
end

function order=separator_order(ids,lat,lon,adj,inside)
% 地理中位线把节点分两侧，删除跨线道路一端后两侧无跨边。
if numel(ids)<=24, order=ids; return; end
x=lon(ids)*cosd(median(lat(ids))); y=lat(ids);
if range(x)>=range(y), coord=x; else, coord=y; end
[~,perm]=sort(coord); ids=ids(perm); m=floor(numel(ids)/2);
left=ids(1:m); right=ids(m+1:end); inside(left)=true;
sep=false(size(right));
for k=1:numel(right), sep(k)=any(inside(adj{right(k)}(:,1))); end
inside(left)=false;
order=[separator_order(left,lat,lon,adj,inside); ...
    separator_order(right(~sep),lat,lon,adj,inside); right(sep)];
end

function [up,rank]=cch_topology(adj,order)
% 收缩低层节点时，将其高层邻居补成团，过程不依赖任何权重。
n=numel(order); rank=zeros(n,1); rank(order)=1:n;
up=cell(n,1); for i=1:n, up{i}=unique(adj{i}(:,1))'; end
for i=1:n
    x=order(i); h=up{x}; h=h(rank(h)>i); up{x}=h;
    for a=1:numel(h)-1
        for b=a+1:numel(h)
            y=h(a); z=h(b);
            if rank(y)>rank(z), tmp=y; y=z; z=tmp; end
            if ~any(up{y}==z), up{y}(end+1)=z; end
        end
    end
end
end

function [W,via]=cch_customize(up,order,u,v,w)
% 对下三角形做松弛，记录改善权重的中间节点供路线解包。
n=numel(order); W=sparse([u;v],[v;u],[w;w],n,n); via=sparse(n,n);
for i=1:n
    x=order(i); h=up{x};
    for a=1:numel(h)-1
        y=h(a);
        for b=a+1:numel(h)
            z=h(b); candidate=W(y,x)+W(x,z);
            if W(y,z)==0 || candidate<W(y,z)
                W(y,z)=candidate; W(z,y)=candidate;
                via(y,z)=x; via(z,y)=x;
            end
        end
    end
end
end

function [cost,count,path]=cch_query(up,rank,order,W,via,s,t)
% 在两侧上行有向无环图按层级松弛，在公共节点拼接路线。
[ds,ps,a]=upward(up,rank,order,W,s);
[dt,pt,b]=upward(up,rank,order,W,t);
[cost,m]=min(ds+dt); count=a+b; path=[];
if isinf(cost), return; end
left=unwind(ps,s,m); right=unwind(pt,t,m);
route=[left;flipud(right(1:end-1))]; path=route(1);
for i=1:numel(route)-1
    segment=unpack(via,route(i),route(i+1));
    path=[path;segment(2:end)]; %#ok<AGROW>
end
end

function [d,prev,count]=upward(up,rank,order,W,s)
% 先标记可达上行节点，再按层级只计算这些节点。
n=numel(rank); seen=false(n,1); todo=zeros(n,1); todo(1)=s;
seen(s)=true; tail=1; head=1;
while head<=tail
    u=todo(head); head=head+1; h=up{u}; h=h(~seen(h));
    todo(tail+(1:numel(h)))=h; tail=tail+numel(h); seen(h)=true;
end
count=tail; ids=order(sort(rank(todo(1:tail))));
d=inf(n,1); prev=zeros(n,1); d(s)=0;
for u=ids'
    for v=up{u}
        z=d(u)+W(u,v);
        if z<d(v), d(v)=z; prev(v)=u; end
    end
end
end

function path=unpack(via,u,v)
m=via(u,v);
if m==0, path=[u;v]; return; end
a=unpack(via,u,m); b=unpack(via,m,v); path=[a;b(2:end)];
end

function d=path_weight(p,G)
ids=findedge(G,p(1:end-1),p(2:end));
assert(all(ids>0),'路线包含非原始道路。');
d=sum(G.Edges.Weight(ids));
end

function [path,cost,expanded]=bidijkstra_scan(E,n,w,s,t)
adj=cell(n,1);ww=cell(n,1);for k=1:height(E),u=E.source(k);v=E.target(k);adj{u}(end+1)=v;ww{u}(end+1)=w(k);adj{v}(end+1)=u;ww{v}(end+1)=w(k);end
df=inf(n,1);db=df;pf=zeros(n,1);pb=pf;of=false(n,1);ob=of;cf=of;cb=of;df(s)=0;db(t)=0;of(s)=true;ob(t)=true;best=inf;meet=0;expanded=0;
while any(of)||any(ob)
 if min(df(of)) + min(db(ob)) >= best,break,end
 if min(df(of))<=min(db(ob)),ids=find(of);[~,j]=min(df(ids));u=ids(j);of(u)=false;cf(u)=true;expanded=expanded+1;for k=1:numel(adj{u}),v=adj{u}(k);z=df(u)+ww{u}(k);if z<df(v),df(v)=z;pf(v)=u;of(v)=true;cf(v)=false;end;if isfinite(db(v))&&df(v)+db(v)<best,best=df(v)+db(v);meet=v;end,end
 else,ids=find(ob);[~,j]=min(db(ids));u=ids(j);ob(u)=false;cb(u)=true;expanded=expanded+1;for k=1:numel(adj{u}),v=adj{u}(k);z=db(u)+ww{u}(k);if z<db(v),db(v)=z;pb(v)=u;ob(v)=true;cb(v)=false;end;if isfinite(df(v))&&df(v)+db(v)<best,best=df(v)+db(v);meet=v;end,end,end
end
cost=best;if meet==0,path=[];return,end;left=unwind(pf,s,meet);right=unwind(pb,t,meet);path=[left;flipud(right(1:end-1))];
end
function p=unwind(prev,s,t),p=t;if isinf(t)||t==0,p=[];return,end;u=t;while u~=s&&u>0,u=prev(u);if u==0,p=[];return,end;p=[u;p];end,end
