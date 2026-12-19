function logdata = wpt_simulate(p,m,d,sc,initial,noise)
%WPT_SIMULATE Full five-state nonlinear switching circuit, not the design LTI.
% Physical state: [i1;i2;vCp;vCs;vo], all instantaneous SI quantities.
% Four gate signals have complementary commands with explicit blanking.
% Off-state inverter diodes freewheel; receiver diodes block at i2=0 when
% their required port voltage is below vo. Diode turn-off is located within
% the step. Gate edges are exact integration boundaries; maximum step T/128.
% Period means and synchronous components are recorded at period centres.
% Interpolated observer estimates at those centres are OFFLINE evaluation;
% the actual controller uses only current vo and the PREVIOUS applied input.
N=sc.N; dtmax=p.T/p.substeps;
plant=struct('T',p.T,'Lp',p.L1+p.Lpe,'Ls',p.L2+p.Lse, ...
    'M',sc.k*sqrt(p.L1*p.L2),'Cp',p.Cp,'Cs',p.Cs,'Co',p.Co, ...
    'rp',p.r1,'rs',p.r2,'ron',p.Ron,'deadtime',p.deadtime,'V',p.Vdc,'R',p.R, ...
    'ga',0,'gb',0);
assert(abs(sc.k)<1 && plant.Lp*plant.Ls>plant.M^2,'Nonpassive circuit.');
x=initial(:); xh=sc.e0(:); eta=0; cmd=0; phi=m.phi0; sat=0;
controlled=strcmp(sc.mode,'observer');
if controlled
    cmd=-d.K(1:3)*xh;
    trial=m.phi0+cmd/m.gphi; phi=min(max(trial,p.phiMin),p.phiMax); sat=double(phi~=trial);
end
raw=zeros(N,34);
for j=0:N-1
    r=reference(sc,j);
    plant.R=p.R; plant.V=p.Vdc;
    if strcmp(sc.type,'load_bus')
        if j>=sc.event1, plant.R=sc.Rafter; end
        if j>=sc.event2, plant.V=sc.VdcAfter; end
    end
    if strcmp(sc.mode,'fixed'), phi=m.phi0; end
    if strcmp(sc.mode,'small_signal'), phi=m.phi0+double(j>=sc.event1)*sc.deltaPhi; end
    acc=zeros(10,1); pk=zeros(5,1);
    blank=2*pi*p.deadtime/p.T;
    edges=[0,blank,pi,pi+blank];
    cuts=[0,p.T,mod(edges-phi/2,2*pi)*p.T/(2*pi),mod(edges+phi/2,2*pi)*p.T/(2*pi)];
    cuts=sort(cuts); cuts=cuts([true,diff(cuts)>1e-15]);
    for seg=1:numel(cuts)-1
        span=cuts(seg+1)-cuts(seg); if span<=1e-15, continue; end
        mid=(cuts(seg)+cuts(seg+1))/2;
        plant.ga=gate_state(2*pi*mid/p.T+phi/2,blank);
        plant.gb=gate_state(2*pi*mid/p.T-phi/2,blank);
        ns=ceil(span/dtmax); h=span/ns;
        for k=0:ns-1
            t=j*p.T+cuts(seg)+k*h;
            old=x; x=switch_step(plant,x,h);
            midx=(old+x)/2; theta=2*pi*(t+h/2)/p.T; weight=h/p.T;
            pk=max(pk,max(abs([old,x]),[],2));
            rail=bridge_rail(plant,midx(1)); vab=rail-2*p.Ron*midx(1);
            % Form one scalar before concatenation. A leading + after an
            % ellipsis inside [] can become a second column in MATLAB.
            lossPower=plant.rp*midx(1)^2+plant.rs*midx(2)^2;
            lossPower=lossPower+2*plant.ron*(midx(1)^2+midx(2)^2);
            acc=acc+weight*[midx(5);2*vab*cos(theta);-2*vab*sin(theta); ...
                2*midx(1)*cos(theta);2*midx(1)*sin(theta); ...
                2*midx(2)*cos(theta);2*midx(2)*sin(theta);rail*midx(1); ...
                midx(5)^2/plant.R;lossPower];
        end
    end
    assert(all(isfinite(x)) && abs(x(5))<1e5,'Numerical circuit divergence; keep failed scenario.');
    nh=xh; ne=eta; nc=cmd; np=phi; nextsat=0;
    if controlled
        y=x(5); if sc.noisy, y=y+noise(j+1); end
        % Lecture 11 p48-49: implicit update, previous actual input and new y.
        nh=d.H*(xh+p.T*(m.B*(acc(2)-m.U0)+d.L*(y-m.x0(3))));
        % Lecture 11 p45 footnote: back-calculation for the integral state.
        % u=-K*xhat-ki*eta => eta_dot=e+(u_cmd-u_sat)/(ki*Taw).
        correction=0;
        if sat~=0, correction=(cmd-m.gphi*(phi-m.phi0))/(d.K(4)*p.antiWindupTime); end
        edot=y-reference(sc,j+1); ne=eta+p.T*(edot+correction);
        nc=-d.K(1:3)*nh-d.K(4)*ne;
        trial=m.phi0+nc/m.gphi;
        np=min(max(trial,p.phiMin),p.phiMax); nextsat=double(np~=trial);
    end
    hatmid=m.x0+(xh+nh)/2; err=hatmid-[acc(4);acc(7);acc(1)];
    raw(j+1,:)=[(j+.5)*p.T,r,acc(1),x(5),phi,acc(2),acc(3), ...
        acc(4),acc(5),acc(6),acc(7),hatmid',err',pk(1),pk(2),pk(3),pk(4),pk(5), ...
        acc(8),acc(9),acc(10),sat,m.U0+cmd,plant.R,plant.V,ne,(m.x0+nh)',x(1)];
    if ~controlled, raw(j+1,[12:17,30:33])=NaN; end
    xh=nh; eta=ne; cmd=nc; phi=np; sat=nextsat;
end
columns={'t_mid_s','reference_V','vo_mean_V','vo_end_V','phi_rad','U_real_V','U_imag_V', ...
    'I1_cos_A','I1_sin_A','I2_cos_A','I2_sin_A','hat_I1_A','hat_I2_A','hat_vo_V', ...
    'err_I1_A','err_I2_A','err_vo_V','peak_i1_A','peak_i2_A','peak_vCp_V', ...
    'peak_vCs_V','peak_vo_V','Pin_W','Pout_W','Ploss_W','saturated', ...
    'U_command_coordinate_V','load_ohm','Vdc_V','eta_Vs','hat_end_I1_A','hat_end_I2_A', ...
    'hat_end_vo_V','i1_end_A'};
logdata=struct('data',raw,'columns',{columns},'scenario',sc,'initialState',initial(:), ...
    'finalState',x,'backend',['MATLAB ',version]);
end

function r=reference(sc,j)
r=sc.r0;
if strcmp(sc.type,'tracking')
    if j>=sc.event1, r=sc.r1; end
    if j>=sc.event2, r=sc.r2; end
end
end

function gate=gate_state(phase,blank)
a=mod(phase,2*pi);
if a>=blank && a<pi, gate=1;
elseif a>=pi+blank, gate=0;
else, gate=-1;
end
end

function v=bridge_rail(p,i)
a=p.ga; b=p.gb;
if a<0, a=double(i<0); end
if b<0, b=double(i>0); end
v=p.V*(a-b);
end

function f=rhs(p,x,forced)
vab=bridge_rail(p,x(1))-2*p.ron*x(1);
f1=vab-p.rp*x(1)-x(3);
if forced~=0
    vr=forced*x(5)+2*p.ron*x(2);
elseif abs(x(2))>1e-12
    vr=sign(x(2))*x(5)+2*p.ron*x(2);
else
    need=-x(4)-p.M*f1/p.Lp;
    if abs(need)<=x(5)
        f=[f1/p.Lp;0;x(1)/p.Cp;0;-x(5)/(p.R*p.Co)]; return
    end
    vr=sign(need)*x(5);
end
f2=-p.rs*x(2)-x(4)-vr; detL=p.Lp*p.Ls-p.M^2;
di1=(p.Ls*f1-p.M*f2)/detL; di2=(-p.M*f1+p.Lp*f2)/detL;
if forced~=0, ir=forced*x(2); else, ir=abs(x(2)); end
f=[di1;di2;x(1)/p.Cp;x(2)/p.Cs;(ir-x(5)/p.R)/p.Co];
end

function y=rk4(p,x,h,forced)
a=rhs(p,x,forced); b=rhs(p,x+h*a/2,forced);
c=rhs(p,x+h*b/2,forced); d=rhs(p,x+h*c,forced);
y=x+h*(a+2*b+2*c+d)/6;
end

function y=switch_step(p,x,h)
s=0; if abs(x(2))>1e-12, s=sign(x(2)); end
y=rk4(p,x,h,s);
if s~=0 && x(2)*y(2)<0
    hc=h*abs(x(2))/(abs(x(2))+abs(y(2)));
    y=rk4(p,x,hc,s); y(2)=0; y=rk4(p,y,h-hc,0);
end
end
