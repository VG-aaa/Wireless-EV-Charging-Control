function a = wpt_analyze(action,p,m,varargin)
%WPT_ANALYZE Traceable metrics, local model check and actual digital loop.
switch action
    case 'model'
        validation=varargin{1}; warm=varargin{2}; q=validation.data; b=warm.data;
        baseV=mean(b(end-99:end,3)); baseU=mean(b(end-99:end,6));
        Q=zeros(5); Q(1:3,1:3)=m.A; Q(1:3,5)=m.B; Q(4,1:3)=m.C;
        E=expm(p.T*Q); F=E(1:3,1:3); G=E(1:3,5);
        Cm=E(4,1:3)/p.T; Dm=E(4,5)/p.T;
        x=zeros(3,1); prediction=zeros(size(q,1),1); du=q(:,6)-baseU;
        for j=1:size(q,1)
            prediction(j)=Cm*x+Dm*du(j); x=F*x+G*du(j);
        end
        truth=q(:,3)-baseV; after=q(:,1)>=validation.scenario.event1*p.T;
        denominator=sqrt(mean(truth(after).^2));
        assert(denominator>0,'No output increment: NRMSE is undefined.');
        err=sqrt(mean((prediction(after)-truth(after)).^2))/denominator;
        a=struct('time',q(:,1),'fullIncrement',truth,'ltiIncrement',prediction, ...
            'inputIncrement',du,'NRMSE',err,'baselineVoltage',baseV,'baselineInput',baseU, ...
            'periodicOutputRange',max(b(end-99:end,3))-min(b(end-99:end,3)), ...
            'quadratureRatio',mean(abs(b(end-99:end,7)))/mean(abs(b(end-99:end,6))), ...
            'measuredPhaseGain',mean(du(end-99:end))/validation.scenario.deltaPhi);
    case 'metrics'
        q=varargin{1}.data; sc=varargin{1}.scenario;
        z=struct('name',sc.name,'mode',sc.mode,'k',sc.k);
        if strcmp(sc.type,'tracking')
            first=tracking(q,p,sc.event1*p.T,sc.event2*p.T,sc.r0,sc.r1);
            second=tracking(q,p,sc.event2*p.T,sc.N*p.T,sc.r1,sc.r2);
            z.ss1_pct=first.ess; z.ss2_pct=second.ess;
            z.overshoot1_pct=first.overshoot; z.overshoot2_pct=second.overshoot;
            z.rise1_ms=first.rise*1000; z.rise2_ms=second.rise*1000;
            z.settle1_ms=first.settle*1000; z.settle2_ms=second.settle*1000;
            z.recovery1_ms=NaN; z.recovery2_ms=NaN;
            performance=first.pass && second.pass;
        else
            first=disturbance(q,p,sc.event1*p.T,sc.event2*p.T,sc.r0);
            second=disturbance(q,p,sc.event2*p.T,sc.N*p.T,sc.r0);
            z.ss1_pct=first.ess; z.ss2_pct=second.ess;
            z.overshoot1_pct=NaN; z.overshoot2_pct=NaN;
            z.rise1_ms=NaN; z.rise2_ms=NaN; z.settle1_ms=NaN; z.settle2_ms=NaN;
            z.recovery1_ms=first.recovery*1000; z.recovery2_ms=second.recovery*1000;
            performance=first.pass && second.pass;
        end
        tail=max(1,size(q,1)-ceil(p.req.steadyWindowFraction*size(q,1))+1):size(q,1);
        z.IAE_Vs=p.T*sum(abs(q(:,2)-q(:,3)));
        z.I1_peak_A=max(q(:,18)); z.I2_peak_A=max(q(:,19));
        z.Vcp_peak_V=max(q(:,20)); z.Vcs_peak_V=max(q(:,21)); z.Vout_peak_V=max(q(:,22));
        z.Pout_peak_cycle_W=max(q(:,24));
        z.phi_min_rad=min(q(:,5)); z.phi_max_rad=max(q(:,5)); z.saturation_fraction=mean(q(:,26));
        z.err_I1_RMS_A=sqrt(mean(q(tail,15).^2));
        z.err_I2_RMS_A=sqrt(mean(q(tail,16).^2)); z.err_vo_RMS_V=sqrt(mean(q(tail,17).^2));
        z.err_I1_bias_A=mean(q(tail,15)); z.err_I2_bias_A=mean(q(tail,16)); z.err_vo_bias_V=mean(q(tail,17));
        z.command_std_V=std(q(tail,27),1);
        z.constraints_pass= z.I1_peak_A<=p.req.I1PeakMax && z.I2_peak_A<=p.req.I2PeakMax ...
            && z.Vout_peak_V<=p.req.VoutPeakMax && z.Vcp_peak_V<=p.req.VcapPeakMax ...
            && z.Vcs_peak_V<=p.req.VcapPeakMax && z.Pout_peak_cycle_W<=p.req.PoutMeanMax;
        z.performance_pass=performance; z.all_pass=performance && z.constraints_pass;
        a=z;
    case 'loop'
        d=varargin{1};
        [Ao,Bo,Cr]=digital_open(p,m,m,d);
        frequencies=logspace(log10(.5),log10(pi/p.T),1600)';
        response=zeros(size(frequencies));
        for j=1:numel(frequencies)
            response(j)=-Cr*((exp(1i*frequencies(j)*p.T)*eye(7)-Ao)\Bo);
        end
        mag=20*log10(abs(response)); phase=unwrap(angle(response))*180/pi;
        margins=all_crossings(frequencies,mag,phase);
        % For a discrete loop, z=-1 at the Nyquist endpoint is a real-axis
        % crossing. Do not turn a missed endpoint into an infinite gain margin.
        endpoint=-Cr*((-eye(7)-Ao)\Bo);
        if real(endpoint)<0 && abs(imag(endpoint))<1e-9*max(1,abs(endpoint))
            if isempty(margins.phaseCrossover_rad_s) || all(abs(margins.phaseCrossover_rad_s-pi/p.T)>1e-6)
                margins.gainMargins_dB(end+1,1)=-20*log10(abs(endpoint));
                margins.phaseCrossover_rad_s(end+1,1)=pi/p.T;
            end
        end
        gainGrid=[.5,.75,1,1.25,1.5]; gainRadius=zeros(5,1);
        for j=1:5, gainRadius(j)=max(abs(eig(Ao+Bo*gainGrid(j)*Cr))); end
        kRadius=zeros(numel(p.kGrid),1); continuousAbscissa=kRadius;
        for j=1:numel(p.kGrid)
            mp=wpt_model(p,p.kGrid(j),p.R);
            [Ap,Bp,Cp]=digital_open(p,m,mp,d);
            kRadius(j)=max(abs(eig(Ap+Bp*Cp)));
            Ac=[mp.A,-mp.B*d.K(1:3),-mp.B*d.K(4); ...
                d.L*mp.C,m.A-d.L*m.C-m.B*d.K(1:3),-m.B*d.K(4);mp.C,zeros(1,3),0];
            continuousAbscissa(j)=max(real(eig(Ac)));
        end
        a=struct('omega',frequencies,'magnitude_dB',mag,'phase_deg',phase, ...
            'realLoop',real(response),'imagLoop',imag(response),'margins',margins, ...
            'digitalPoles',eig(Ao+Bo*Cr),'gainGrid',gainGrid(:),'gainSpectralRadius',gainRadius, ...
            'kGrid',p.kGrid(:),'kSpectralRadius',kRadius,'continuousAbscissa',continuousAbscissa);
    case 'range'
        % Stability ranges of the implemented digital 7-state loop. No simulation.
        d=varargin{1};
        [Ao,Bo,Cr]=digital_open(p,m,m,d);
        rhoOf=@(Ao_,Bo_,Cr_) max(abs(eig(Ao_+Bo_*Cr_)));
        a=struct();
        a.nominalRadius=rhoOf(Ao,Bo,Cr);
        [~,a.alphaMax]=stable_interval(@(q) rhoOf(Ao,Bo,q*Cr));
        names={'K1','K2','K3','ki'}; nominal=[d.K(1:3),d.K(4)];
        a.gainNames=names; a.gainNominal=nominal; a.gainLower=zeros(1,4); a.gainUpper=zeros(1,4);
        for j=1:4
            [lo,hi]=stable_interval(@(q) rhoOf(Ao,Bo,scale_gain(Cr,j+3,q)));
            a.gainLower(j)=lo*nominal(j); a.gainUpper(j)=hi*nominal(j);
        end
        a.kGrid=(0.01:0.01:0.90)'; a.kRadius=zeros(size(a.kGrid));
        for j=1:numel(a.kGrid)
            mp=wpt_model(p,a.kGrid(j),p.R); [Ap,Bp,Cq]=digital_open(p,m,mp,d);
            a.kRadius(j)=rhoOf(Ap,Bp,Cq);
        end
        a.RGrid=[10,25,50,80,100,150,200,500,1000,5000]'; a.RRadius=zeros(size(a.RGrid));
        for j=1:numel(a.RGrid)
            mp=wpt_model(p,p.k0,a.RGrid(j)); [Ap,Bp,Cq]=digital_open(p,m,mp,d);
            a.RRadius(j)=rhoOf(Ap,Bp,Cq);
        end
        betaGrid=[0,0.25,0.5,1,2,5,10,100]; a.observerScale=betaGrid; a.observerRadius=zeros(size(betaGrid));
        for j=1:numel(betaGrid)
            dq=d; dq.L=betaGrid(j)*d.L; dq.H=(eye(3)-p.T*(m.A-dq.L*m.C))\eye(3);
            [Ap,Bp,Cq]=digital_open(p,m,m,dq); a.observerRadius(j)=rhoOf(Ap,Bp,Cq);
        end
        w=logspace(log10(.5),log10(pi/p.T),6000); gap=zeros(size(w));
        for j=1:numel(w)
            gap(j)=abs(1+(-Cr*((exp(1i*w(j)*p.T)*eye(7)-Ao)\Bo)));
        end
        [a.minDistanceToMinusOne,idx]=min(gap); a.minDistanceHz=w(idx)/(2*pi);
        % Matched continuous LTI unit reference step: prediction used in the report.
        Ae=[m.A,zeros(3,1);m.C,0]; Be=[m.B;0]; Acl=Ae-Be*d.K; b=[0;0;0;-1];
        t=(0:1e-6:0.02)'; Ad=expm(Acl*1e-6); Bd=Acl\((Ad-eye(4))*b);
        x=zeros(4,1); y=zeros(size(t)); u=zeros(size(t));
        for j=1:numel(t)
            y(j)=x(3); u(j)=-d.K*x; x=Ad*x+Bd;
        end
        a.ltiOvershootPct=100*(max(y)-1);
        a.ltiRise_ms=1e3*(t(find(y>=.9,1))-t(find(y>=.1,1)));
        a.ltiSettle_ms=1e3*t(find(abs(y-1)>.02,1,'last')+1);
        a.ltiPeakInputPerVolt=max(u);
        a.openLoopPoles=eig(m.A); a.controllerPoles=d.controllerPoles; a.observerPoles=d.observerPoles;
        a.detReach=det([m.B,m.A*m.B,m.A*m.A*m.B]); a.detObs=det([m.C;m.C*m.A;m.C*m.A*m.A]);
    otherwise
        error('Unknown analysis action.');
end
end

function Cq=scale_gain(Cr,index,q)
Cq=Cr; Cq(index)=q*Cr(index);
end

function [lo,hi]=stable_interval(radiusOf)
% Largest interval containing multiplier q=1 with spectral radius below one.
hi=edge(radiusOf,1); lo=edge(radiusOf,-1);
end

function bound=edge(radiusOf,direction)
grid=1+direction*logspace(-3,6,1500); last=1; bound=NaN;
for x=grid
    if radiusOf(x)>=1
        a=last; b=x;
        for j=1:60
            c=(a+b)/2;
            if radiusOf(c)>=1, b=c; else, a=c; end
        end
        bound=a; return
    end
    last=x;
end
bound=direction*Inf;
end

function z=tracking(q,p,t0,t1,r0,r1)
idx=find(q(:,1)>=t0 & q(:,1)<t1); y=q(idx,3); t=q(idx,1); step=r1-r0;
assert(step~=0 && numel(idx)>=p.req.minimumWindowCycles,'Invalid tracking window.');
tail=tail_indices(numel(idx),p); z.ess=100*abs(mean(y(tail))-r1)/abs(r1);
progress=(y-r0)/step;
i10=find(progress>=.1,1); i90=find(progress>=.9,1);
z.rise=NaN; if ~isempty(i10) && ~isempty(i90), z.rise=t(i90)-t(i10); end
z.overshoot=100*max(0,max(sign(step)*(y-r1)))/abs(step);
z.settle=settling(t,abs(y-r1)<=p.req.settleFractionOfStep*abs(step),t0);
z.pass=isfinite(z.rise) && isfinite(z.settle) && z.ess<=100*p.req.steadyRelative ...
    && z.overshoot<=100*p.req.overshootFractionOfStep && z.rise<=p.req.riseMax && z.settle<=p.req.settleMax;
end

function z=disturbance(q,p,t0,t1,r)
idx=find(q(:,1)>=t0 & q(:,1)<t1); y=q(idx,3); t=q(idx,1);
tail=tail_indices(numel(idx),p);
z.ess=100*abs(mean(y(tail))-r)/abs(r);
z.recovery=settling(t,abs(y-r)<=p.req.recoveryRelative*abs(r),t0);
z.pass=isfinite(z.recovery) && z.recovery<=p.req.recoveryMax && z.ess<=100*p.req.steadyRelative;
end

function idx=tail_indices(n,p)
assert(n>=p.req.minimumWindowCycles,'Insufficient steady-state window.');
count=max(p.req.minimumWindowCycles,ceil(p.req.steadyWindowFraction*n)); idx=n-count+1:n;
end

function t=settling(time,inside,eventTime)
bad=find(~inside,1,'last');
if isempty(bad), t=0;
elseif bad==numel(time), t=NaN;
else, t=time(bad+1)-eventTime;
end
end

function [Ao,Bo,Cr]=digital_open(p,m,mp,d)
% Local phase-actuator model in the recorded current-polarity regime:
% UR=4Vdc/pi*sin((phi-delta)/2)*cos(delta/2)-2Ron*I1c.
% delta=ws*deadtime; phi=phi0+v_cmd/gphi. The observer sees the cycle MEAN
% terminal fundamental, including its current-dependent conduction loss.
delta=2*pi*p.deadtime/p.T;
gamma=(2*p.Vdc/pi*cos((m.phi0-delta)/2)*cos(delta/2))/m.gphi;
rho=2*p.Ron; e1=[1,0,0]; C=mp.C;
Ap=mp.A-mp.B*rho*e1;
Q=zeros(7); Q(1:3,1:3)=Ap; Q(1:3,7)=mp.B*gamma; Q(4:6,1:3)=eye(3);
E=expm(p.T*Q); F=E(1:3,1:3); G=E(1:3,7);
averageF=E(4:6,1:3)/p.T; averageG=E(4:6,7)/p.T;
Ux=-rho*e1*averageF; Uv=gamma-rho*e1*averageG;
Ao=[F,zeros(3,4);d.H*p.T*(m.B*Ux+d.L*C*F),d.H,zeros(3,1);p.T*C*F,zeros(1,3),1];
Bo=[G;d.H*p.T*(m.B*Uv+d.L*(C*G));p.T*C*G];
Cr=[zeros(1,3),-d.K(1:3),-d.K(4)];
% u=Cr*[xp;xhat;eta] is POSITIVE return closure; the conventional negative
% feedback loop supplied to Bode/Nyquist is L=-Cr*(zI-Ao)^-1*Bo.
% The break is the scalar phase-command coordinate v_cmd. The local actuator,
% sampled observer/integrator and shared actual-input reconstruction remain.
% This is a SAMPLED ENVELOPE loop, not a global switched-circuit margin.
end

function s=all_crossings(w,mag,phase)
pm=[]; pmw=[]; gm=[]; gmw=[];
for j=1:numel(w)-1
    if mag(j)*mag(j+1)<0
        a=-mag(j)/(mag(j+1)-mag(j));
        pm(end+1,1)=180+phase(j)+a*(phase(j+1)-phase(j)); %#ok<AGROW>
        pmw(end+1,1)=exp(log(w(j))+a*log(w(j+1)/w(j))); %#ok<AGROW>
    end
    for k=-4:4
        target=-180+360*k;
        if (phase(j)-target)*(phase(j+1)-target)<0
            a=(target-phase(j))/(phase(j+1)-phase(j));
            gm(end+1,1)=-(mag(j)+a*(mag(j+1)-mag(j))); %#ok<AGROW>
            gmw(end+1,1)=exp(log(w(j))+a*log(w(j+1)/w(j))); %#ok<AGROW>
        end
    end
end
s=struct('phaseMargins_deg',pm,'gainCrossover_rad_s',pmw,'gainMargins_dB',gm,'phaseCrossover_rad_s',gmw);
end
