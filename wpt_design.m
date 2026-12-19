function d = wpt_design(p,m)
%WPT_DESIGN Lecture 9 coefficient matching + Lecture 10 observer duality.
% No Control System Toolbox is required. This is the SISO pole-placement
% formula obtained from the lecture's reachable canonical-form construction.
% K=(alpha-a)*T with T=Wcanonical/W is equivalently e_n'/W*p_desired(A).
% This compact evaluation implements that SAME coefficient-matching design.
% Engineering and time scales avoid unscaled high powers in ctrb/obsv.
A=m.A; B=m.B; C=m.C; x0=m.x0;
Ae=[A,zeros(3,1);C,0]; Be=[B;0];
ts=1/1200; us=m.U0;
S=diag([x0;100/1200]); Sx=diag(x0);
As=ts*(S\(Ae*S)); Bs=ts*(S\Be)*us;
Ao=ts*(Sx\(A*Sx)); Co=C*Sx/100;
structure.plant=rank_evidence(Ao,ts*(Sx\B)*us);
structure.augmented=rank_evidence(As,Bs);
structure.observer=rank_evidence(Ao',Co');
assert(structure.plant.fullRank && structure.augmented.fullRank && structure.observer.fullRank, ...
    'Reachability/observability not established; inspect physical coordinates.');
fp=eig(A); fp=fp(abs(imag(fp))>1);
assert(numel(fp)==2,'This pole specification expects one natural fast pair.');
spec=[800,1;1200,1;1200,2];
names={'slow_feedback','nominal_feedback','fast_observer'};
for j=1:3
    wn=spec(j,1); factor=spec(j,2);
    pc=[-.8*wn+1i*.6*wn;-.8*wn-1i*.6*wn;fp];
    po=[-3000*factor;-2500*factor+1i*abs(imag(fp(1))); ...
        -2500*factor-1i*abs(imag(fp(1)))];
    Ks=coefficient_gain(As,Bs,pc*ts);
    Ke=real(us*Ks/S);
    Ls=coefficient_gain(Ao',Co',po*ts)';
    L=real(Sx*Ls/(ts*100));
    H=(eye(3)-p.T*(A-L*C))\eye(3); % Lecture 11 backward differences
    Ac=[A,-B*Ke(1:3),-B*Ke(4); ...
        L*C,A-L*C-B*Ke(1:3),-B*Ke(4);C,zeros(1,3),0];
    desired=[pc;po]; actual=eig(Ac);
    poleError=pole_match_error(actual,desired);
    assert(all(real(actual)<0) && poleError<1e-5,'Nominal pole-placement failure.');
    d(j)=struct('name',names{j},'K',Ke,'L',L,'H',H,'controllerPoles',pc, ...
        'observerPoles',po,'combinedPoles',actual,'poleRelativeError',poleError, ...
        'structure',structure,'stateScales',diag(Sx),'timeScale',ts); %#ok<AGROW>
end
end

function K=coefficient_gain(A,B,poles)
n=size(A,1); W=B;
for j=1:n-1, W=[W,A*W(:,end)]; end %#ok<AGROW>
coeff=poly(poles); assert(max(abs(imag(coeff)))<1e-7*max(1,max(abs(coeff))),'Poles must be conjugate.');
P=eye(n);
for j=2:n+1, P=A*P+real(coeff(j))*eye(n); end
last=zeros(1,n); last(end)=1;
K=(last/W)*P; % linear solve, not inv(W)
end

function r=rank_evidence(A,B)
n=size(A,1); W=B;
for j=1:n-1, W=[W,A*W(:,end)]; end %#ok<AGROW>
s=svd(W); tol=max(size(W))*eps(max(s)); rk=sum(s>tol);
ee=eig(A); minsv=zeros(n,1); pbhRank=zeros(n,1); pbhTol=zeros(n,1);
for j=1:n
    Q=[ee(j)*eye(n)-A,B]; ss=svd(Q);
    pbhTol(j)=max(size(Q))*eps(max(ss));
    pbhRank(j)=sum(ss>pbhTol(j)); minsv(j)=min(ss);
end
r=struct('rank',rk,'dimension',n,'singularValues',s,'tolerance',tol, ...
    'pbhRanks',pbhRank,'pbhSmallestSingularValues',minsv,'pbhTolerances',pbhTol, ...
    'fullRank',rk==n && all(pbhRank==n));
end

function e=pole_match_error(actual,desired)
remaining=actual(:); e=0;
for j=1:numel(desired)
    [q,idx]=min(abs(remaining-desired(j)));
    e=max(e,q/max(1,abs(desired(j)))); remaining(idx)=[];
end
end
