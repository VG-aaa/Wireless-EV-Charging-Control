function wpt_sl_plant(block)
%WPT_SL_PLANT Online carrier-period map of the full five-state switch circuit.
% Level-2 MATLAB S-function. Each Update integrates ONE new physical period.
% No saved response, precomputed closed-loop trajectory or LTI plant is used.
% The microstep/gate/diode solver is the existing wpt_simulate implementation.
% Inputs: applied phi(rad), load(ohm), supply(V), reference(V, logging only).
% Outputs: endpoint vo, previous UR, cycle mean vo, five peaks,
%          three offline envelope projections, 34-column raw period record.
setup(block);
end

function setup(block)
block.NumDialogPrms=1; block.DialogPrmsTunable={'Nontunable'};
cfg=block.DialogPrm(1).Data;
block.NumInputPorts=4; block.NumOutputPorts=6;
block.SetPreCompInpPortInfoToDynamic;
block.SetPreCompOutPortInfoToDynamic;
for j=1:4
    block.InputPort(j).Dimensions=1; block.InputPort(j).DatatypeID=0;
    block.InputPort(j).Complexity='Real'; block.InputPort(j).DirectFeedthrough=false;
end
dims=[1,1,1,5,3,34];
for j=1:6
    block.OutputPort(j).Dimensions=dims(j); block.OutputPort(j).DatatypeID=0;
    block.OutputPort(j).Complexity='Real';
end
block.NumContStates=0; block.SampleTimes=[cfg.p.T,0];
block.SimStateCompliance='DefaultSimState';
block.RegBlockMethod('PostPropagationSetup',@states);
block.RegBlockMethod('InitializeConditions',@initialize);
block.RegBlockMethod('Outputs',@outputs);
block.RegBlockMethod('Update',@update);
end

function states(block)
block.NumDworks=2;
names={'physicalState','previousPeriod'}; dims=[5,34];
for j=1:2
    block.Dwork(j).Name=names{j}; block.Dwork(j).Dimensions=dims(j);
    block.Dwork(j).DatatypeID=0; block.Dwork(j).Complexity='Real';
    block.Dwork(j).UsedAsDiscState=true;
end
end

function initialize(block)
cfg=block.DialogPrm(1).Data; p=cfg.p; m=cfg.m;
% Same nominal physical warmup as main.m, not a warmup at retuned gains/k.
sc=scene(p); sc.N=p.warmN; sc.mode='fixed'; sc.type='load_bus';
sc.event1=p.warmN+1; sc.event2=p.warmN+1;
w=wpt_simulate(p,m,[],sc,zeros(5,1),0);
block.Dwork(1).Data=w.finalState;
block.Dwork(2).Data=w.data(end,:)';
end

function outputs(block)
x=block.Dwork(1).Data; q=block.Dwork(2).Data;
block.OutputPort(1).Data=x(5);
block.OutputPort(2).Data=q(6);
block.OutputPort(3).Data=q(3);
block.OutputPort(4).Data=q(18:22);
block.OutputPort(5).Data=[q(8);q(11);q(3)];
block.OutputPort(6).Data=q;
end

function update(block)
cfg=block.DialogPrm(1).Data; p=cfg.p; m=cfg.m;
if round(block.CurrentTime/p.T)>=p.N, return; end
phi=block.InputPort(1).Data;
assert(isfinite(phi) && phi>=p.phiMin-1e-12 && phi<=p.phiMax+1e-12,'Applied phase is outside its limits.');
p.R=block.InputPort(2).Data; p.Vdc=block.InputPort(3).Data;
assert(p.R>0 && p.Vdc>0,'Supply/load must be positive.');
sc=scene(p); sc.k=cfg.plant_k; sc.mode='small_signal';
sc.N=1; sc.event1=0; sc.deltaPhi=phi-m.phi0;
r=wpt_simulate(p,m,[],sc,block.Dwork(1).Data,0);
q=r.data(1,:); q(1)=block.CurrentTime+p.T/2;
q(2)=block.InputPort(4).Data; % metadata only: never used to integrate the plant
block.Dwork(1).Data=r.finalState; block.Dwork(2).Data=q';
end

function sc=scene(p)
sc=struct('name','simulink_period','mode','small_signal','type','tracking', ...
    'k',p.k0,'N',1,'event1',p.event1,'event2',p.event2, ...
    'r0',p.Vref,'r1',p.Vref,'r2',p.Vref,'Rafter',p.Rafter, ...
    'VdcAfter',p.VdcAfter,'deltaPhi',0,'noisy',false,'e0',zeros(3,1));
end
