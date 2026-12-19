function wpt_plot(p,m,d,logs,metrics,loop,mc,selected,out)
%WPT_PLOT Uniform vector figures; numerical tables come from raw data only.
folder=fullfile(out,'figures'); if ~isfolder(folder), mkdir(folder); end
blue=[50,104,168]/255; orange=[219,145,84]/255;
green=orange; purple=orange; % Two categorical colors requested for the report.
names=arrayfun(@(q)q.scenario.name,logs,'UniformOutput',false);
best=find(strcmp(names,[d(selected).name '_clean']),1);
noisy=find(strcmp(names,[d(selected).name '_noise']),1);
base=logs(1).data; q=logs(best).data; n=logs(noisy).data;
set(groot,'defaultAxesFontName','Arial','defaultAxesFontSize',9,'defaultLineLineWidth',1.2);
f=newfig(); tiledlayout(2,1,'TileSpacing','compact');
nexttile; plot(mc.time*1000,mc.fullIncrement,'Color',blue); hold on;
plot(mc.time*1000,mc.ltiIncrement,'--','Color',orange); ylabel('Voltage increment (V)'); legend('Switching','LTI','Location','southeast'); grid on;
nexttile; plot(mc.time*1000,mc.ltiIncrement-mc.fullIncrement,'Color',green); ylabel('Model error (V)'); xlabel('Time (ms)'); grid on; finish(f,'model_validation',folder);
f=newfig(); tiledlayout(2,1,'TileSpacing','compact');
nexttile; plot(q(:,1)*1000,q(:,2),':k'); hold on; plot(base(:,1)*1000,base(:,3),'Color',orange); plot(q(:,1)*1000,q(:,3),'Color',blue); ylabel('Output voltage (V)'); legend('Reference','Fixed drive','Observer feedback','Location','best'); grid on;
nexttile; plot(base(:,1)*1000,base(:,5),'Color',orange); hold on; plot(q(:,1)*1000,q(:,5),'Color',blue); ylabel('Phase command (rad)'); xlabel('Time (ms)'); grid on; finish(f,'tracking',folder);
f=newfig(); tiledlayout(2,1,'TileSpacing','compact');
nexttile; plot(q(:,1)*1000,q(:,18),'Color',blue); hold on; plot(q(:,1)*1000,q(:,19),'Color',green); yline(p.req.I1PeakMax,'--','I1 limit'); yline(p.req.I2PeakMax,':','I2 limit'); ylabel('Cycle peak current (A)'); legend('Primary','Secondary','Location','best'); grid on;
nexttile; plot(q(:,1)*1000,q(:,5),'Color',blue); hold on; yline(p.phiMin,'--'); yline(p.phiMax,'--'); ylabel('Phase (rad)'); xlabel('Time (ms)'); grid on; finish(f,'constraints',folder);
f=newfig(); tiledlayout(3,1,'TileSpacing','compact');
labels={'Primary error (A)','Secondary error (A)','Voltage error (V)'};
for j=1:3
    nexttile; plot(q(:,1)*1000,q(:,14+j),'Color',blue); hold on;
    plot(n(:,1)*1000,n(:,14+j),'Color',purple); ylabel(labels{j}); grid on;
    if j==1, legend('No noise','Common sampled noise','Location','best'); end
end
xlabel('Time (ms)'); finish(f,'observer_error',folder);
f=newfig(); tiledlayout(2,1,'TileSpacing','compact');
colors={orange,blue};
for j=0:1
    idx=find(strcmp(names,['load_bus_' choose(j)]),1); a=logs(idx).data;
    nexttile(1); plot(a(:,1)*1000,a(:,3),'Color',colors{j+1}); hold on;
    nexttile(2); plot(a(:,1)*1000,a(:,5),'Color',colors{j+1}); hold on;
end
nexttile(1); yline(p.Vref,':k'); xline(p.event1*p.T*1000,'--'); xline(p.busEvent*p.T*1000,'--'); ylabel('Output voltage (V)'); legend('Fixed','Observer','Reference','Location','best'); grid on;
nexttile(2); ylabel('Phase (rad)'); xlabel('Time (ms)'); grid on; finish(f,'disturbances',folder);
f=newfig(); tiledlayout(2,1,'TileSpacing','compact');
for j=0:1
    kval=[]; errors=[]; peaks=[];
    for kk=p.kGrid
        if kk==p.k0, if j, idx=best; else, idx=1; end
        else, idx=find(strcmp(names,sprintf('k_%03d_%s',round(1000*kk),choose(j))),1); end
        kval(end+1)=kk; errors(end+1)=max(metrics(idx).ss1_pct,metrics(idx).ss2_pct); peaks(end+1)=metrics(idx).I1_peak_A; %#ok<AGROW>
    end
    nexttile(1); plot(kval,errors,'o-','Color',colors{j+1}); hold on;
    nexttile(2); plot(kval,peaks,'o-','Color',colors{j+1}); hold on;
end
nexttile(1); yline(100*p.req.steadyRelative,'--'); ylabel('Worst steady error (%)'); legend('Fixed','Observer','Limit','Location','best'); grid on;
nexttile(2); yline(p.req.I1PeakMax,'--'); ylabel('Primary peak (A)'); xlabel('Fixed coupling k'); grid on; finish(f,'coupling_boundary',folder);
f=newfig(); tiledlayout(2,1,'TileSpacing','compact');
nexttile; semilogx(loop.omega/(2*pi),loop.magnitude_dB,'Color',blue); hold on; yline(0,':k'); ylabel('Loop gain (dB)'); grid on;
nexttile; semilogx(loop.omega/(2*pi),loop.phase_deg,'Color',blue); hold on; yline(-180,':k'); ylabel('Loop phase (deg)'); xlabel('Frequency (Hz)'); grid on; finish(f,'actual_digital_loop',folder);
end
function s=choose(j)
if j, s='observer'; else, s='fixed'; end
end
function f=newfig()
f=figure('Visible','off','Color','w','Units','centimeters','Position',[2,2,16,12]);
end
function finish(f,name,folder)
exportgraphics(f,fullfile(folder,[name '.pdf']),'ContentType','vector');
print(f,fullfile(folder,[name '.svg']),'-dsvg'); close(f);
end
