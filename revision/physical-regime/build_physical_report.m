function build_physical_report(out,art)
% Derive every plotted series and table entry from the saved pilot.
cfg = physical_config;
if nargin<1, out = fullfile(cfg.root,'results'); end
if nargin<2, art = fullfile(cfg.root,'report','generated'); end
if ~isfolder(art), mkdir(art); end
read = @(file)readtable(fullfile(out,file),'TextType','string');
C = read('cases.csv'); T = read('endpoints.csv'); H = read('theory.csv');
V = read('rf_reference.csv'); W = read('witness.csv');
assert(height(V)==height(T)+height(W) && max(V.valueError)<1e-10);
assert(isequal(V{1:height(T),{'id','run'}},T{:,{'id','run'}}));
assert(isequal(H.id,C.id) && nnz(T.phase=="primary")==1824);
J = jsondecode(fileread(fullfile(out,'independent.json')));
assert(strcmp(J.status,'PASS') && J.endpoints.counts.replay==nnz(T.phase=="replay"));
history = read('historical.csv');
fid = fopen(fullfile(art,'history.tex'),'w');
labels = ["Adversarial","Normalized","Stored","Step 1","Step 1, fine","Prefactor","Correction"];
cohorts = unique(history.cohort,'stable');
for j = 1:numel(cohorts)
    h = history(history.cohort==cohorts(j),:);
    texrow(fid,[labels(j),string(h.Q(1)),compose("%.1f--%.1f",[min(h.S) max(h.S)]), ...
        compose("%.5f",min(h.minPhi)),compose("%.6f",max(h.chi)), ...
        string(sum(h.pass95))+"/"+height(h)]);
end
fclose(fid);
C = C(logical(C.pilot),:); P = T(T.phase=="primary",:);
B = C(:,{'id','shape','mode','level','pmax_W','S'});
B.local = strings(height(B),1);
for name = ["run","bestL","cosMRT","active","concentration","phiCV","peak_V","rf_dBm","dc_W","MRTlossF","toneLossF","clusters","tight","loose","stationary","matched","toneMargin"]
    B.(name) = zeros(height(B),1);
end
for j = 1:height(B)
    id = B.id(j); f = T(T.id==id,:); q = P(P.id==id,:);
    assert(height(q)==24 && nnz(q.feas<=cfg.feasTol)>0);
    g = f(logical(f.stationary),:);
    [~,k] = max(g.L); row = g(k,:);
    for key = ["run","bestL","cosMRT","active","concentration","phiCV","peak_V","rf_dBm","dc_W"]
        B.(key)(j) = row.(key);
    end
    B.MRTlossF(j) = -expm1(H.Lmrt(H.id==id)-row.bestL);
    L0 = H.Lmrt(H.id==id);
    v0 = cfg.eta*cfg.VT;
    v = fzero(@(z) z/v0+log1p(z/(cfg.Is*cfg.RL))-L0,[0 v0*L0]);
    if j==1
        B.MRTdc_W = zeros(height(B),1); B.MRTlossDC = B.MRTdc_W;
    end
    B.MRTdc_W(j) = v^2/cfg.RL; B.MRTlossDC(j) = 1-B.MRTdc_W(j)/row.dc_W;
    B.toneLossF(j) = -expm1(H.Ltone(H.id==id)-row.bestL);
    B.clusters(j) = max(q.class); B.tight(j) = max(q.tight); B.loose(j) = max(q.loose);
    B.stationary(j) = sum(q.stationary); B.matched(j) = sum(q.matched);
    B.local(j) = H.local(H.id==id); B.toneMargin(j) = H.margin(H.id==id);
end
writetable(B,fullfile(out,'case_summary.csv'));
L = cfg.levels; A = zeros(numel(L),10);
for j = 1:numel(L)
    sub = B.id(B.mode=="controlled" & B.level==L(j));
    b = B(ismember(B.id,sub),:);
    h = H(H.mode=="controlled" & H.level==L(j),:);
    p = P(ismember(P.id,sub),:);
    rates = zeros(1,3);
    for k = 1:3, rates(k) = mean(p.matched(p.solver==cfg.solvers(k))); end
    A(j,:) = [median(b.cosMRT),min(b.cosMRT),median(b.active), ...
        median(b.MRTlossF),rates,nnz(h.local=="strict"),sum(h.intervalPass),sum(h.pass95)];
end
fid = fopen(fullfile(art,'controlled.tex'),'w');
for j = 1:numel(L)
    b = B(B.mode=="controlled" & B.level==L(j),:);
    texrow(fid,[string(L(j)),compose("%.4f",A(j,1:2)),compose("%.1f",A(j,3)), ...
        compose("%.2f",100*[A(j,4) median(b.MRTlossDC)]),compose("%.2f",median(b.rf_dBm)), ...
        compose("%.3f",max(b.peak_V)),string(sum(b.matched))])
end
fclose(fid);
fid = fopen(fullfile(art,'fixed.tex'),'w');
for m = cfg.mW
    b = B(B.mode=="fixed" & B.level==m,:);
    texrow(fid,[string(m),compose("%.2f",[min(b.rf_dBm) max(b.rf_dBm)]), ...
        compose("%.3f",[max(b.peak_V) median(b.cosMRT)]),compose("%.1f",median(b.active)), ...
        string(sum(b.stationary)),string(sum(b.matched))]);
end
fclose(fid);
fid = fopen(fullfile(art,'solvers.tex'),'w'); pairs = {};
for s = cfg.solvers
    p = P(P.solver==s,:);
    texrow(fid,[s,string([nnz(p.flag>0) sum(p.stationary) sum(p.matched) ...
        nnz(p.stationary & ~p.matched & p.active==1)]), ...
        compose("%.1f",[median(p.nf) median(p.ng) 1000*median(p.seconds)])]);
    a = p(p.start=="MRT",:);
    for name = unique(p.start,'stable')'
        if name=="MRT", continue, end
        b = p(p.start==name,:); assert(isequal(a.id,b.id));
        gate = logical(a.matched & b.matched);
        r.solver = s; r.alternative = name; r.paired = sum(gate);
        r.mrtWins = sum(a.seconds(gate)<b.seconds(gate));
        r.mrtMatched = sum(a.matched); r.otherMatched = sum(b.matched);
        for key = ["seconds","nf","ng","iterations"]
            r.("mrt_"+key) = median(a.(key)(gate));
            r.("other_"+key) = median(b.(key)(gate));
        end
        pairs{end+1} = r; %#ok<AGROW>
    end
end
fclose(fid);
D = struct2table(vertcat(pairs{:})); writetable(D,fullfile(out,'pairs.csv'));
fid = fopen(fullfile(art,'pairs.tex'),'w');
for j = find(ismember(D.alternative,["uniform","random1","strongest"]))'
    d = D(j,:);
    texrow(fid,[d.solver,d.alternative,string([d.paired d.mrtWins]), ...
        compose("%.1f",1000*[d.mrt_seconds d.other_seconds]), ...
        compose("%.1f",[d.mrt_nf d.other_nf])]);
end
fclose(fid);
fid = fopen(fullfile(art,'sensitivity.tex'),'w');
for tol = [1e-7 1e-6 1e-5]
    counts = zeros(1,3);
    for j = 1:3
        p = P(P.solver==cfg.solvers(j),:);
        counts(j) = sum(p.feas<=cfg.feasTol & p.pg<=tol);
    end
    texrow(fid,["$10^{"+log10(tol)+"}$",string(counts),string(sum(counts))]);
end
fclose(fid);
fprintf('Primary classes (tight/default/loose) %d %d %d\n',sum(B.tight),sum(B.clusters),sum(B.loose))
[~,plan] = run_physical_study;
p = P(ismember(P.id,B.id(B.mode=="controlled")),:);
fixed = P(~ismember(P.id,B.id(B.mode=="controlled")),:);
budget = [mean(p.seconds)*plan.controlledPrimary, mean(fixed.seconds)*plan.fixedPrimary, ...
    mean(p.seconds(p.start=="MRT"))*plan.references]/3600;
fprintf('Hours controlled/fixed/extra MRT %.4f %.4f %.4f\n',budget)
save_plots(A,L,art);
end

function texrow(fid,values)
fprintf(fid,'%s\n',strjoin(values," & ")+" \\");
end

function save_plots(A,L,art)
% Marker spacing reflects the actual power step. Reports retain every case.
fig = figure('Visible','off','Color','w','Position',[50 50 1030 415]);
guard = onCleanup(@()close(fig)); %#ok<NASGU>
colors = [0 .37 .44; .76 .29 .09; .25 .28 .54];
for k = 1:2
    clf(fig); tiledlayout(1,2,'TileSpacing','compact','Padding','compact')
    if k==1
        panel(L,A(:,1:2),colors,'Similarity to MRT','Cosine',{'Median','Minimum'},[0 1.06])
        panel(L,[A(:,3)],colors,'Active tones','Median count',{},[0 17])
        dest = 'directions.pdf';
    else
        panel(L,100*A(:,5:7),colors,'Stationary and matched','Primary returns (%)', ...
            {'SCP','PGA','SQP'},[70 100])
        panel(L,A(:,8:10),colors,'Strongest-tone and high-drive tests','Cases out of 59', ...
            {'Strict local','Interval','Eq. (32)'},[-1 max(A(:,8))+4])
        dest = 'evidence.pdf';
    end
    exportgraphics(fig,fullfile(art,dest),'ContentType','vector','BackgroundColor','white');
end
end

function panel(L,Y,colors,heading,label,entries,limits)
nexttile; hold on
markers = {'-o','--s',':^'};
for j = 1:size(Y,2)
    plot(L,Y(:,j),markers{j},'Color',colors(j,:),'LineWidth',2.2,'MarkerSize',7);
end
ink = [.07 .20 .28];
set(gca,'FontName','Arial','FontSize',14,'Box','off','YGrid','on','TickDir','out', ...
    'Color','white','XColor',ink,'YColor',ink,'GridColor',ink,'GridAlpha',.15);
xlim([-21 1]); ylim(limits); xticks(L);
title(heading,'FontSize',15,'Color',ink); ylabel(label,'Color',ink); xlabel('RF ceiling (dBm)','Color',ink);
if ~isempty(entries)
    legend(entries,'Location','best','Box','off','FontSize',12,'TextColor',ink,'Color','white');
end
end
