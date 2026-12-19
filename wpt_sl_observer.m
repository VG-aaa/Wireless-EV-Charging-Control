function wpt_sl_observer(block)
%WPT_SL_OBSERVER Source-method observer/integral feedback, online in Simulink.
% Only vo, previous ACTUAL UR and r enter this block. No physical state input.
% Same H,K,L, operating point, phase clamp and back-calculation as main.m.
setup(block);
end

function setup(block)
block.NumDialogPrms=1; block.DialogPrmsTunable={'Nontunable'};
cfg=block.DialogPrm(1).Data;
block.NumInputPorts=3; block.NumOutputPorts=5;
block.SetPreCompInpPortInfoToDynamic; block.SetPreCompOutPortInfoToDynamic;
for j=1:3
    block.InputPort(j).Dimensions=1; block.InputPort(j).DatatypeID=0;
    block.InputPort(j).Complexity='Real'; block.InputPort(j).DirectFeedthrough=true;
end
dims=[1,3,1,1,1];
for j=1:5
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
block.NumDworks=5;
names={'previousEstimateDeviation','previousIntegral','previousCommand','previousPhase','previousSaturation'};
dims=[3,1,1,1,1];
for j=1:5
    block.Dwork(j).Name=names{j}; block.Dwork(j).Dimensions=dims(j);
    block.Dwork(j).DatatypeID=0; block.Dwork(j).Complexity='Real';
    block.Dwork(j).UsedAsDiscState=true;
end
end

function initialize(block)
cfg=block.DialogPrm(1).Data; p=cfg.p; m=cfg.m; d=cfg.d;
xh=p.initialEstimateDeviation.*m.x0;
cmd=-d.K(1:3)*xh; trial=m.phi0+cmd/m.gphi;
phi=min(max(trial,p.phiMin),p.phiMax);
block.Dwork(1).Data=xh; block.Dwork(2).Data=0;
block.Dwork(3).Data=cmd; block.Dwork(4).Data=phi;
block.Dwork(5).Data=double(phi~=trial);
end

function outputs(block)
cfg=block.DialogPrm(1).Data;
[xh,eta,cmd,phi,sat]=values(block);
block.OutputPort(1).Data=phi;
block.OutputPort(2).Data=cfg.m.x0+xh;
block.OutputPort(3).Data=eta; block.OutputPort(4).Data=sat;
block.OutputPort(5).Data=cmd;
end

function update(block)
cfg=block.DialogPrm(1).Data;
if round(block.CurrentTime/cfg.p.T)>=cfg.p.N, return; end
[xh,eta,cmd,phi,sat]=values(block);
block.Dwork(1).Data=xh; block.Dwork(2).Data=eta;
block.Dwork(3).Data=cmd; block.Dwork(4).Data=phi; block.Dwork(5).Data=sat;
end

function [xh,eta,cmd,phi,sat]=values(block)
cfg=block.DialogPrm(1).Data; p=cfg.p; m=cfg.m; d=cfg.d;
xh=block.Dwork(1).Data; eta=block.Dwork(2).Data;
if block.CurrentTime>p.T/2
    y=block.InputPort(1).Data; actualU=block.InputPort(2).Data;
    xh=d.H*(xh+p.T*(m.B*(actualU-m.U0)+d.L*(y-m.x0(3))));
    correction=0;
    if block.Dwork(5).Data~=0
        correction=(block.Dwork(3).Data-m.gphi*(block.Dwork(4).Data-m.phi0))/(d.K(4)*p.antiWindupTime);
    end
    eta=eta+p.T*(y-block.InputPort(3).Data+correction);
end
cmd=-d.K(1:3)*xh-d.K(4)*eta;
trial=m.phi0+cmd/m.gphi; phi=min(max(trial,p.phiMin),p.phiMax);
sat=double(phi~=trial);
end
