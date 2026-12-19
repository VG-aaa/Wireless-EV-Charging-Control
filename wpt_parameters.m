function p = wpt_parameters()
%WPT_PARAMETERS All SI values and frozen design-study requirements.
% Original circuit values: pinned GitHub SLX, commit 5101cc250d9831a06707cb814dde33e6f1c7b3b8.
% Changed M, Rm, compensation and gate drive are PROJECT DESIGN choices.
% Limits below are simulation-study limits, NOT measured device ratings.
p.T = 1.176e-5;
p.L1 = 90e-6; p.L2 = 1.1e-3;
p.Lpe = 100e-6; p.Lse = 100e-6;
p.r1 = 1.1; p.r2 = 1.1; p.Ron = 1e-3;
p.k0 = 0.2;                         % chosen loose-coupling study point
p.Cp = 1/((2*pi/p.T)^2*(p.L1+p.Lpe));
p.Cs = 1/((2*pi/p.T)^2*(p.L2+p.Lse));
p.Co = 10e-6; p.R = 100; p.Vdc = 200;
p.Vref = 100;
p.deadtime = 0.02*p.T;              % project blanking assumption, not a datasheet value
p.phiMin = 0.05; p.phiMax = 2.9;
p.antiWindupTime = 1/1200;           % chosen tracking time for source-taught back-calculation
p.substeps = 128;                    % maximum RK4 step; gate events are aligned exactly
p.N = round(0.040/p.T);
p.warmN = round(0.030/p.T);
p.modelN = round(0.020/p.T);
p.event1 = round(0.005/p.T);
p.event2 = round(0.017/p.T);
p.busEvent = round(0.015/p.T);
p.Rafter = 80; p.VdcAfter = 180;
p.references = [100,105,95];
p.kGrid = [0.20,0.16,0.12,0.08];    % finite grid only, not a continuous-domain proof
p.noiseSigma = 0.1; p.noiseSeed = 3304;
p.initialEstimateDeviation = [0.10;-0.10;0.02]; % multiplied by nominal x0
% Requirements fixed before the final experiment batch.
p.req.modelNRMSE = 0.05;
p.req.steadyRelative = 0.01;
p.req.overshootFractionOfStep = 0.05;
p.req.settleFractionOfStep = 0.02;
p.req.riseMax = 0.006;
p.req.settleMax = 0.008;
p.req.recoveryRelative = 0.01;
p.req.recoveryMax = 0.010;
p.req.I1PeakMax = 8;
p.req.I2PeakMax = 3;
p.req.VoutPeakMax = 140;
p.req.VcapPeakMax = 2000;
p.req.PoutMeanMax = 150;
p.req.steadyWindowFraction = 0.20;
p.req.minimumWindowCycles = 10;
p.backend = 'MATLAB';
end
