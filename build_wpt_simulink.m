function result=build_wpt_simulink(mode,scenario)
%BUILD_WPT_SIMULINK Create, update and save an actual Simulink .slx locally.
% build_wpt_simulink              : build/update diagram and stop; no simulation
% build_wpt_simulink('run')       : nominal tracking, then CSV and metrics
% build_wpt_simulink('run','load_bus') : the specified load/bus scenario
% Requires MATLAB + Simulink; no SPS, Simscape, Coder or Control Toolbox.
if nargin<1, mode='build'; end
if nargin<2, scenario='tracking'; end
mode=validatestring(mode,{'build','run'});
scenario=validatestring(scenario,{'tracking','load_bus'});
assert(~isempty(ver('simulink')),'MATLAB + Simulink must be installed to build this model.');
root=fileparts(mfilename('fullpath')); addpath(root);
mdl=['wpt_observer_' scenario]; path=fullfile(root,[mdl '.slx']);
load_system('simulink');
if bdIsLoaded(mdl)
    assert(strcmp(get_param(mdl,'Dirty'),'off'),'Save your current model edits before invoking the builder.');
elseif isfile(path)
    load_system(path);
else
    p=wpt_parameters(); m=wpt_model(p); candidates=wpt_design(p,m);
    cfg=struct('p',p,'m',m,'d',candidates(2),'plant_k',p.k0,'scenario',scenario);
    new_system(mdl); mw=get_param(mdl,'ModelWorkspace'); assignin(mw,'wpt_cfg',cfg);
    set_param(mdl,'SolverType','Fixed-step','Solver','FixedStepDiscrete', ...
        'FixedStep',number(p.T),'StartTime','0','StopTime',number(p.N*p.T), ...
        'SimulationMode','normal','ReturnWorkspaceOutputs','on', ...
        'PostLoadFcn',sprintf('addpath(fileparts(get_param(''%s'',''FileName'')));',mdl));
    scalar(mdl,'ReferenceBase',p.Vref,[30 40 80 65]);
    amp=[5,-10]; if strcmp(scenario,'load_bus'), amp=[0,0]; end
    step(mdl,'ReferenceStep1',p.event1*p.T,amp(1),p.T,[30 90 80 115]);
    step(mdl,'ReferenceStep2',p.event2*p.T,amp(2),p.T,[30 140 80 165]);
    add_block('simulink/Math Operations/Sum',[mdl '/Reference'],'Inputs','+++','Position',[125 65 150 145]);
    wire(mdl,'ReferenceBase/1','Reference/1'); wire(mdl,'ReferenceStep1/1','Reference/2'); wire(mdl,'ReferenceStep2/1','Reference/3');
    scalar(mdl,'LoadBase',p.R,[340 20 390 45]); scalar(mdl,'BusBase',p.Vdc,[340 155 390 180]);
    loadAmp=0; busAmp=0;
    if strcmp(scenario,'load_bus'), loadAmp=p.Rafter-p.R; busAmp=p.VdcAfter-p.Vdc; end
    step(mdl,'LoadStep',p.event1*p.T,loadAmp,p.T,[340 70 390 95]);
    step(mdl,'BusStep',p.busEvent*p.T,busAmp,p.T,[340 205 390 230]);
    add_block('simulink/Math Operations/Sum',[mdl '/Load'],'Inputs','++','Position',[435 30 460 85]);
    add_block('simulink/Math Operations/Sum',[mdl '/Bus'],'Inputs','++','Position',[435 165 460 220]);
    wire(mdl,'LoadBase/1','Load/1'); wire(mdl,'LoadStep/1','Load/2');
    wire(mdl,'BusBase/1','Bus/1'); wire(mdl,'BusStep/1','Bus/2');
    lib='simulink/User-Defined Functions/Level-2 MATLAB S-Function';
    add_block(lib,[mdl '/ObserverIntegralFeedback'],'FunctionName','wpt_sl_observer', ...
        'Parameters','wpt_cfg','Position',[215 290 390 420]);
    add_block(lib,[mdl '/FullSwitchingPlant'],'FunctionName','wpt_sl_plant', ...
        'Parameters','wpt_cfg','Position',[630 245 805 425]);
    scalar(mdl,'EnableFeedback',1,[420 330 470 355]);
    scalar(mdl,'FixedPhase',m.phi0,[420 385 470 410]);
    add_block('simulink/Signal Routing/Switch',[mdl '/DriveSelection'], ...
        'Threshold','0.5','Criteria','u2 >= Threshold','Position',[525 290 565 395]);
    wire(mdl,'ObserverIntegralFeedback/1','DriveSelection/1');
    wire(mdl,'EnableFeedback/1','DriveSelection/2'); wire(mdl,'FixedPhase/1','DriveSelection/3');
    wire(mdl,'DriveSelection/1','FullSwitchingPlant/1');
    wire(mdl,'Load/1','FullSwitchingPlant/2'); wire(mdl,'Bus/1','FullSwitchingPlant/3');
    wire(mdl,'Reference/1','FullSwitchingPlant/4'); wire(mdl,'Reference/1','ObserverIntegralFeedback/3');
    wire(mdl,'FullSwitchingPlant/1','ObserverIntegralFeedback/1');
    wire(mdl,'FullSwitchingPlant/2','ObserverIntegralFeedback/2');
    % Current/state evaluation signals have NO connection to the controller.
    logger(mdl,'MeanVoltage','wpt_mean','FullSwitchingPlant/3',[895 260 985 285]);
    logger(mdl,'PeakStress','wpt_peaks','FullSwitchingPlant/4',[895 310 985 335]);
    logger(mdl,'OfflineEnvelope','wpt_envelope','FullSwitchingPlant/5',[895 360 985 385]);
    logger(mdl,'RawPeriod','wpt_raw','FullSwitchingPlant/6',[895 410 985 435]);
    logger(mdl,'EstimatedState','wpt_hat','ObserverIntegralFeedback/2',[215 480 310 505]);
    logger(mdl,'Integral','wpt_eta','ObserverIntegralFeedback/3',[340 480 430 505]);
    logger(mdl,'Saturation','wpt_sat','ObserverIntegralFeedback/4',[460 480 550 505]);
    logger(mdl,'Command','wpt_cmd','ObserverIntegralFeedback/5',[580 480 670 505]);
    add_block('simulink/Signal Routing/Mux',[mdl '/VoltageComparison'],'Inputs','2','Position',[1035 165 1055 215]);
    add_block('simulink/Sinks/Scope',[mdl '/OutputVoltage'],'Position',[1100 170 1150 210]);
    wire(mdl,'Reference/1','VoltageComparison/1'); wire(mdl,'FullSwitchingPlant/3','VoltageComparison/2');
    wire(mdl,'VoltageComparison/1','OutputVoltage/1');
    set_param(mdl,'Description',sprintf(['Online full nonlinear switching plant with five physical states; ' ...
        'three-state nominal observer, integral state feedback, actual measured bridge input.\n' ...
        'Fixed-k scenario only. Internal RK4 max step T/128 with gate-edge partitions.\n' ...
        'EnableFeedback=0 selects the repaired fixed-drive baseline.\n' ...
        'This is an equation/S-function plant, not an SPS electrical network.\n' ...
        'No local Simulink execution was available when these sources were delivered.']));
end
% Compile/update the real diagram before declaring a successful local build.
set_param(mdl,'SimulationCommand','update'); save_system(mdl,path); open_system(mdl);
fprintf('Simulink diagram updated and saved: %s\n',path);
result=struct('model',mdl,'file',path,'status','LOCAL_MODEL_UPDATE_AND_SAVE_COMPLETED');
if strcmp(mode,'build'), return; end

cfg=getVariable(get_param(mdl,'ModelWorkspace'),'wpt_cfg'); p=cfg.p; m=cfg.m;
stamp=char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'));
outdir=fullfile(root,['results_simulink_' stamp]); mkdir(outdir);
diary(fullfile(outdir,'run.log')); cleanup=onCleanup(@() diary('off')); %#ok<NASGU>
fprintf('MATLAB %s; Simulink backend; model %s\n',version,mdl);
simout=sim(mdl,'ReturnWorkspaceOutputs','on');
save(fullfile(outdir,'simulation.mat'),'simout','cfg','-v7.3');
q=samples(simout.get('wpt_raw')); hat=samples(simout.get('wpt_hat'));
eta=samples(simout.get('wpt_eta')); sat=samples(simout.get('wpt_sat')); cmd=samples(simout.get('wpt_cmd'));
assert(size(q,1)==p.N+1 && size(hat,1)==p.N+1,'Unexpected sample count; preserve simulation.mat.');
q=q(2:end,:); % first sample is the initial warmup record, not a new period
enabled=str2double(get_param([mdl '/EnableFeedback'],'Value'));
assert(ismember(enabled,[0,1]),'EnableFeedback must be a literal 0 or 1.');
if enabled
    q(:,12:14)=(hat(1:end-1,:)+hat(2:end,:))/2;
    q(:,15:17)=q(:,12:14)-q(:,[8,11,3]);
    q(:,26)=sat(1:end-1); q(:,27)=m.U0+cmd(1:end-1);
    q(:,30)=eta(2:end); q(:,31:33)=hat(2:end,:);
else
    q(:,[12:17,30:33])=NaN; q(:,26)=0; q(:,27)=m.U0;
end
sc=struct('name',['simulink_' scenario],'mode','fixed','type',scenario, ...
    'k',cfg.plant_k,'N',p.N,'event1',p.event1,'event2',p.event2, ...
    'r0',p.references(1),'r1',p.references(2),'r2',p.references(3));
if enabled, sc.mode='observer'; end
if strcmp(scenario,'load_bus'), sc.event2=p.busEvent; end
record=struct('data',q,'scenario',sc,'backend',['Simulink, MATLAB ' version]);
metrics=wpt_analyze('metrics',p,m,record);
names={'t_mid_s','reference_V','vo_mean_V','vo_end_V','phi_rad','U_real_V','U_imag_V', ...
    'I1_cos_A','I1_sin_A','I2_cos_A','I2_sin_A','hat_I1_A','hat_I2_A','hat_vo_V', ...
    'err_I1_A','err_I2_A','err_vo_V','peak_i1_A','peak_i2_A','peak_vCp_V','peak_vCs_V', ...
    'peak_vo_V','Pin_W','Pout_W','Ploss_W','saturated','U_command_coordinate_V', ...
    'load_ohm','Vdc_V','eta_Vs','hat_end_I1_A','hat_end_I2_A','hat_end_vo_V','i1_end_A'};
writecell(names,fullfile(outdir,'raw.csv')); writematrix(q,fullfile(outdir,'raw.csv'),'WriteMode','append');
writetable(struct2table(metrics),fullfile(outdir,'metrics.csv'));
save(fullfile(outdir,'results.mat'),'cfg','record','metrics');
result.status='LOCAL_SIMULINK_RUN_COMPLETED'; result.resultsDirectory=outdir;
fprintf('Saved actual Simulink results: %s\n',outdir);
end

function scalar(mdl,name,value,pos)
add_block('simulink/Sources/Constant',[mdl '/' name],'Value',number(value),'Position',pos);
end
function step(mdl,name,t,amplitude,h,pos)
add_block('simulink/Sources/Step',[mdl '/' name],'Time',number(t),'Before','0', ...
    'After',number(amplitude),'SampleTime',number(h),'Position',pos);
end
function wire(mdl,source,target)
add_line(mdl,source,target,'autorouting','on');
end
function logger(mdl,name,variable,source,pos)
add_block('simulink/Sinks/To Workspace',[mdl '/' name],'VariableName',variable, ...
    'SaveFormat','Timeseries','MaxDataPoints','inf','Position',pos);
wire(mdl,source,[name '/1']);
end
function s=number(value)
s=num2str(value,17);
end
function q=samples(ts)
n=numel(ts.Time); q=squeeze(ts.Data);
if size(q,1)~=n, q=reshape(ts.Data,[],n)'; end
end
