function m = wpt_model(p,k,R)
%WPT_MODEL Energy-derived, tuned SS envelope model; not the switching plant.
% State x=[I1c;I2s;vo], i1 ~= I1c*cos(ws*t), i2 ~= I2s*sin(ws*t).
% Peak (not RMS) coordinates. The receiver rectifier assumes I2s>0.
% 2Lp*dI1=U-r1*I1-ws*M*I2;
% 2Ls*dI2=ws*M*I1-(r2+2Ron)*I2-(4/pi)*vo;
% Co*dvo=(2/pi)*I2-vo/R.
% These coefficients follow resonant stored energy and average real power.
% Fixed phase, small envelope bandwidth, tuned capacitors and weak coupling
% are physical approximations; validate against wpt_simulate, not this model.
if nargin<2, k=p.k0; end
if nargin<3, R=p.R; end
assert(abs(k)<1 && R>0,'Nonphysical coupling/load.');
Lp=p.L1+p.Lpe; Ls=p.L2+p.Lse;
M=k*sqrt(p.L1*p.L2); ws=2*pi/p.T;
assert(Lp*Ls-M^2>0 && p.L1*p.L2-M^2>0,'Inductance energy must be positive definite.');
A=[-p.r1/(2*Lp),-ws*M/(2*Lp),0; ...
   ws*M/(2*Ls),-(p.r2+2*p.Ron)/(2*Ls),-2/(pi*Ls); ...
   0,2/(pi*p.Co),-1/(R*p.Co)];
B=[1/(2*Lp);0;0]; C=[0,0,1];
dc=-C*(A\B);
U0=p.Vref/dc; x0=-(A\(B*U0));
% First-order deadtime compensation sets a feasible initial bias. The full
% switching baseline is independently warmed; no ideal mapping is declared exact.
phi0=2*asin(pi*(U0+2*p.Ron*x0(1))/(4*p.Vdc))+2*pi*p.deadtime/p.T;
gphi=2*p.Vdc/pi*cos(phi0/2);
Ed=zeros(3,3); % columns: Delta R, Delta k, Delta Vdc at fixed APPLIED U
Ed(3,1)=x0(3)/(p.Co*R^2);
Ed(1,2)=-ws*sqrt(p.L1*p.L2)*x0(2)/(2*Lp);
Ed(2,2)= ws*sqrt(p.L1*p.L2)*x0(1)/(2*Ls);
m=struct('A',A,'B',B,'C',C,'D',0,'Ed',Ed,'x0',x0,'U0',U0, ...
    'phi0',phi0,'gphi',gphi,'Lp',Lp,'Ls',Ls,'M',M,'k',k,'R',R, ...
    'equilibriumResidual',A*x0+B*U0,'dcGain',dc);
end
