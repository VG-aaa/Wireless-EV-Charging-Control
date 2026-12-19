function output = main(mode)
%MAIN Minimal self-contained MATLAB entry (MATLAB R2020b or newer).
% main('build') : instantiate model/design and run ONE switching period, stop.
% main or main('all') runs all 15 switching cases in MATLAB.
% Base MATLAB only. No cached results required.
if nargin<1, mode='all'; end
mode=validatestring(mode,{'all','build'});
root=fileparts(mfilename('fullpath'));
stamp=char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'));
out=fullfile(root,['results_matlab_' stamp]); mkdir(out); mkdir(fullfile(out,'raw'));
diary(fullfile(out,'run.log')); cleanup=onCleanup(@() diary('off')); %#ok<NASGU>
fprintf('Backend: MATLAB %s\n',version);
p=wpt_parameters(); m=wpt_model(p);
assert(norm(m.equilibriumResidual)<1e-7,'Invalid nominal model equilibrium.');
write_json(fullfile(out,'requirements_frozen.json'),p.req);
write_json(fullfile(out,'parameters.json'),p);
writematrix(m.A,fullfile(out,'A.csv')); writematrix(m.B,fullfile(out,'B.csv'));
writematrix(m.C,fullfile(out,'C.csv')); writematrix(m.Ed,fullfile(out,'Ed.csv'));
writematrix([m.x0;m.U0;m.phi0;m.gphi],fullfile(out,'operating_point.csv'));
noise=readmatrix(fullfile(root,'noise.csv')); noise=noise(:);
assert(numel(noise)>=p.N,'Provided shared noise sequence is missing or incomplete.');
sc=scene(p,'warmup','fixed',p.k0); sc.type='load_bus';
sc.event1=p.warmN+1; sc.event2=p.warmN+1; sc.N=p.warmN;
if strcmp(mode,'build')
    d=wpt_design(p,m); sc.N=1;
    check=wpt_simulate(p,m,[],sc,zeros(5,1),noise);
    save(fullfile(out,'build.mat'),'p','m','d','check');
    write_raw(out,check);
    output=struct('status','ONE_PERIOD_BUILD_RUN_COMPLETED','directory',out);
    fprintf('One-period build/run completed. Stop. No performance validation claimed.\n%s\n',out);
    return
end
fprintf('Warming the repaired fixed-drive switching circuit.\n');
warm=wpt_simulate(p,m,[],sc,zeros(5,1),noise); write_raw(out,warm);
sc=scene(p,'model_validation','small_signal',p.k0); sc.N=p.modelN;
sc.event2=p.modelN+1; sc.deltaPhi=.01*m.U0/m.gphi;
val=wpt_simulate(p,m,[],sc,warm.finalState,noise); write_raw(out,val);
modelcheck=wpt_analyze('model',p,m,val,warm);
writematrix([modelcheck.time,modelcheck.fullIncrement,modelcheck.ltiIncrement,modelcheck.inputIncrement], ...
    fullfile(out,'model_validation.csv'));
fprintf('Output-increment model NRMSE: %.6g %%\n',100*modelcheck.NRMSE);
assert(modelcheck.NRMSE<=p.req.modelNRMSE,'Design model failed the frozen validation gate; raw data retained.');
% Only now synthesize controller and observer candidates from the course method.
d=wpt_design(p,m);
gainrows=zeros(3,8);
for j=1:3, gainrows(j,:)=[j,d(j).K,d(j).L']; end
writematrix(gainrows,fullfile(out,'gains.csv'));
sc=scene(p,'fixed_nominal','fixed',p.k0);
records=wpt_simulate(p,m,[],sc,warm.finalState,noise); write_raw(out,records);
metrics=wpt_analyze('metrics',p,m,records);
scores=zeros(3,1); cleanIndices=zeros(3,1); noisyIndices=zeros(3,1);
for j=1:3
    for noisy=0:1
        sc=scene(p,[d(j).name suffix(noisy)],'observer',p.k0); sc.noisy=logical(noisy);
        sc.e0=p.initialEstimateDeviation.*m.x0;
        fprintf('Running %s\n',sc.name);
        log=wpt_simulate(p,m,d(j),sc,warm.finalState,noise);
        records(end+1)=log; write_raw(out,log); %#ok<AGROW>
        metrics(end+1)=wpt_analyze('metrics',p,m,log); %#ok<AGROW>
        if noisy==0, cleanIndices(j)=numel(records); else, noisyIndices(j)=numel(records); end
    end
    clean=metrics(cleanIndices(j)); noisy=metrics(noisyIndices(j));
    settling=max(clean.settle1_ms,clean.settle2_ms);
    if ~isfinite(settling), settling=1000; end
    normalizedError=norm([noisy.err_I1_RMS_A;noisy.err_I2_RMS_A;noisy.err_vo_RMS_V]./m.x0);
    % Declared score: feasibility first, then speed + command ripple + state error.
    scores(j)=1000*double(~clean.all_pass)+settling/(1000*p.req.settleMax) ...
        +noisy.command_std_V/1+0.01*normalizedError;
end
[~,selected]=min(scores);
fprintf('Selected candidate %d: %s\n',selected,d(selected).name);
writematrix([(1:3)',scores],fullfile(out,'candidate_selection.csv'));
% One shared load/bus scenario, and a small FIXED-k grid. Nominal cases are reused.
for controlled=0:1
    sc=scene(p,['load_bus_' suffix_method(controlled)],suffix_mode(controlled),p.k0);
    sc.type='load_bus'; sc.event2=p.busEvent;
    sc.e0=p.initialEstimateDeviation.*m.x0;
    if controlled, dd=d(selected); else, dd=[]; end
    log=wpt_simulate(p,m,dd,sc,warm.finalState,noise);
    records(end+1)=log; write_raw(out,log); metrics(end+1)=wpt_analyze('metrics',p,m,log); %#ok<AGROW>
end
caseGrid=p.kGrid;
for k=caseGrid(2:end)
    for controlled=0:1
        sc=scene(p,sprintf('k_%03d_%s',round(1000*k),suffix_method(controlled)),suffix_mode(controlled),k);
        sc.e0=p.initialEstimateDeviation.*m.x0;
        if controlled, dd=d(selected); else, dd=[]; end
        log=wpt_simulate(p,m,dd,sc,warm.finalState,noise);
        records(end+1)=log; write_raw(out,log); metrics(end+1)=wpt_analyze('metrics',p,m,log); %#ok<AGROW>
    end
end
reportParameters=p; reportParameters.kGrid=caseGrid;
loop=wpt_analyze('loop',reportParameters,m,d(selected));
writematrix([loop.omega,loop.magnitude_dB,loop.phase_deg,loop.realLoop,loop.imagLoop],fullfile(out,'loop_frequency.csv'));
writematrix([loop.gainGrid,loop.gainSpectralRadius],fullfile(out,'gain_scan.csv'));
writematrix([loop.kGrid,loop.kSpectralRadius,loop.continuousAbscissa],fullfile(out,'stability_scan.csv'));
write_json(fullfile(out,'loop_margins.json'),loop.margins);
ranges=wpt_analyze('range',reportParameters,m,d(selected));
write_json(fullfile(out,'stability_ranges.json'),rmfield(ranges,{'openLoopPoles','controllerPoles','observerPoles'}));
writetable(struct2table(metrics),fullfile(out,'metrics.csv'));
caseNames=arrayfun(@(q)q.scenario.name,records,'UniformOutput',false)';
backends=arrayfun(@(q)q.backend,records,'UniformOutput',false)';
writetable(table(caseNames,backends,'VariableNames',{'case_name','simulation_backend'}), ...
    fullfile(out,'case_backends.csv'));
e0=p.initialEstimateDeviation.*m.x0;
tt=linspace(0,.02,401)'; ee=zeros(numel(tt),3);
for j=1:numel(tt), ee(j,:)=(expm((m.A-d(selected).L*m.C)*tt(j))*e0)'; end
writematrix([tt,ee],fullfile(out,'matched_linear_observer_error.csv'));
save(fullfile(out,'all_results.mat'),'p','m','d','records','metrics','loop','modelcheck','selected','scores','-v7.3');
try
    wpt_plot(reportParameters,m,d,records,metrics,loop,modelcheck,selected,out);
catch plotError
    warning('wpt_plot failed, but all numerical results are saved: %s',plotError.message);
end
output=struct('status','SPECIFIED_EXPERIMENTS_COMPLETED','directory',out,'selectedCandidate',selected, ...
    'modelNRMSE',modelcheck.NRMSE,'allScenariosPass',all([metrics.all_pass]), ...
    'reusedVerifiedNominal',false,'caseCount',numel(records),'couplingCases',caseGrid);
isControlled=strcmp({metrics.mode},'observer');
output.closedLoopScenariosPass=all([metrics(isControlled).all_pass]);
output.baselineCount=sum(~isControlled);
write_json(fullfile(out,'run_status.json'),output);
fprintf('Finished specified cases. Fixed-drive performance is reported separately.\n%s\n',out);
end

function sc=scene(p,name,mode,k)
sc=struct('name',name,'mode',mode,'type','tracking','k',k,'N',p.N, ...
    'event1',p.event1,'event2',p.event2,'r0',p.references(1),'r1',p.references(2),'r2',p.references(3), ...
    'Rafter',p.Rafter,'VdcAfter',p.VdcAfter,'deltaPhi',0,'noisy',false,'e0',zeros(3,1));
end
function s=suffix(noisy)
if noisy, s='_noise'; else, s='_clean'; end
end
function s=suffix_method(controlled)
if controlled, s='observer'; else, s='fixed'; end
end
function s=suffix_mode(controlled)
if controlled, s='observer'; else, s='fixed'; end
end
function write_raw(out,log)
path=fullfile(out,'raw',[log.scenario.name '.csv']);
writecell(log.columns,path); writematrix(log.data,path,'WriteMode','append');
end
function write_json(path,value)
fid=fopen(path,'w'); assert(fid>=0,'Cannot write output file.'); cleanup=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s',jsonencode(value));
end
