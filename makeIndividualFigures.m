function makeIndividualFigures(outDir)
%MAKEINDIVIDUALFIGURES  Regenerate every manuscript panel as a SINGLE-graph figure.
%   One plot per figure (no multi-panel tiles), saved as Figure1..Figure21.png.
%   Reuses the same data/computations as makeFig1..8; output to the manuscript
%   figures folder so the manuscript references them directly.

arguments
    outDir (1,1) string = "C:\Users\Mehmet\Desktop\Nuclear3\manuscript\figures"
end
if ~isfolder(outDir), mkdir(outDir); end
dataDir = "C:\Users\Mehmet\Desktop\Nuclear3\data\raw";
Tu = loadCHFDataset(fullfile(dataDir, "uniform.xml"));
Tn = loadCHFDataset(fullfile(dataDir, "nonuniform.xml"));
sty = figStyle();

%% Figure 1 -- workflow block diagram (single schematic)
fig = figure("Color","w","Position",[100 100 1000 430]); axes(fig,"Position",[0 0 1 1]); axis off;
boxes = ["Phase II"+newline+"tube data","feature /"+newline+"profile audit", ...
    "uniform"+newline+"baseline","residual"+newline+"engine","conformal"+newline+"LCB", ...
    "transient DT"+newline+"margin","headroom"+newline+"proxy"];
w=0.20; h=0.20; cx1=[0.12 0.37 0.62 0.87]; y1=0.62; cx2=[0.87 0.55 0.23]; y2=0.20;
cx=[cx1 cx2]; cy=[y1 y1 y1 y1 y2 y2 y2];
faces=[repmat([0.93 0.95 0.99],4,1); 1.00 0.93 0.85; 0.90 0.96 0.90; 0.97 0.92 0.97];
for i=1:7
    annotation(fig,"textbox",[cx(i)-w/2,cy(i)-h/2,w,h],"String",boxes(i), ...
        "HorizontalAlignment","center","VerticalAlignment","middle","FontSize",11, ...
        "EdgeColor",[0.2 0.2 0.2],"LineWidth",1.1,"BackgroundColor",faces(i,:),"FitBoxToText","off");
end
for i=1:3, annotation(fig,"arrow",[cx1(i)+w/2,cx1(i+1)-w/2],[y1 y1],"LineWidth",1.4); end
annotation(fig,"arrow",[cx1(4),cx2(1)],[y1-h/2,y2+h/2],"LineWidth",1.4);
for i=1:2, annotation(fig,"arrow",[cx2(i)-w/2,cx2(i+1)+w/2],[y2 y2],"LineWidth",1.4); end
annotation(fig,"textbox",[0.50 0.01 0.49 0.06],"String","Python: optional external cross check (off the main path)", ...
    "FontSize",8,"FontAngle","italic","EdgeColor","none","HorizontalAlignment","right");
saveFig(fig,outDir,1);

%% Figures 2-4 -- data coverage + example profiles
fig=figure("Color","w","Position",[100 100 560 430]); ax=axes(fig); hold(ax,"on");
scatter(ax,Tu.Pressure/1e6,Tu.MassFlux,12,sty.colBase,"filled","MarkerFaceAlpha",0.30);
scatter(ax,Tn.Pressure/1e6,Tn.MassFlux,12,sty.colEngine,"filled","MarkerFaceAlpha",0.30);
hold(ax,"off"); set(ax,"XScale","log","YScale","log"); grid(ax,"on");
xlabel(ax,"pressure (MPa)"); ylabel(ax,"mass flux (kg m^{-2} s^{-1})");
legend(ax,["uniform","non uniform"],"Location","southeast","FontSize",9); saveFig(fig,outDir,2);

fig=figure("Color","w","Position",[100 100 560 430]); ax=axes(fig); hold(ax,"on");
scatter(ax,Tu.Diameter*1000,Tu.Length,12,sty.colBase,"filled","MarkerFaceAlpha",0.30);
scatter(ax,Tn.Diameter*1000,Tn.Length,12,sty.colEngine,"filled","MarkerFaceAlpha",0.30);
hold(ax,"off"); grid(ax,"on");
xlabel(ax,"diameter (mm)"); ylabel(ax,"heated length (m)");
legend(ax,["uniform","non uniform"],"Location","northeast","FontSize",9); saveFig(fig,outDir,3);

fig=figure("Color","w","Position",[100 100 620 430]); ax=axes(fig); hold(ax,"on");
pk=profileFeatureMatrix(Tn); peaking=pk(:,1); skew=pk(:,2);
h=gobjects(0); L=strings(0,1);
h(end+1)=plot(ax,[0 1],[1 1],"-","LineWidth",sty.lw,"Color",[0.2 0.2 0.2]); L(end+1)="uniform";
examples={find(skew<0.42 & peaking>1.5,1),"inlet peaked"; ...
          find(skew>0.46 & skew<0.54 & peaking>1.5,1),"middle peaked"; ...
          find(skew>0.58 & peaking>1.5,1),"outlet peaked"};
[~,iSpike]=max(peaking); examples(end+1,:)={iSpike,"spike"};
for e=1:size(examples,1)
    ii=examples{e,1};
    if ~isempty(ii)
        z=Tn.axialPosition{ii}/Tn.Length(ii);
        h(end+1)=plot(ax,z,Tn.WallPower{ii},"-","LineWidth",sty.lw); %#ok<AGROW>
        L(end+1)=examples{e,2}; %#ok<AGROW>
    end
end
hold(ax,"off"); grid(ax,"on"); xlabel(ax,"z / L (-)"); ylabel(ax,"q''(z) / q''_{avg} (-)");
legend(ax,h,L,"Location","best","FontSize",9); saveFig(fig,outDir,4);

%% Figures 5-6 -- uniform baseline floor
rng(0,"twister"); n=height(Tu); idx=randperm(n); ntr=round(0.8*n);
Ttr=Tu(idx(1:ntr),:); Tte=Tu(idx(ntr+1:end),:); y=Tte.HeatFlux;
qMean=repmat(mean(Ttr.HeatFlux),height(Tte),1); qMed=repmat(median(Ttr.HeatFlux),height(Tte),1);
rawcols=@(T)[ones(height(T),1),T.Diameter,T.Length,T.Pressure,T.MassFlux,T.InletEnthalpy];
bLin=rawcols(Ttr)\Ttr.HeatFlux; qLin=rawcols(Tte)*bLin;
model=fitLogLinearCHF(Ttr); qLL=predictLogLinearCHF(model,Tte);
M=[chfErrorMetrics(qMean,y).MARE,chfErrorMetrics(qMed,y).MARE,chfErrorMetrics(qLin,y).MARE,chfErrorMetrics(qLL,y).MARE];

fig=figure("Color","w","Position",[100 100 560 430]); ax=axes(fig);
hb=bar(ax,M,"FaceColor","flat"); hb.CData=[sty.colBase;sty.colBase;sty.colBase;sty.colEngine];
set(ax,"XTickLabel",["mean","median","linear","log linear"],"FontSize",9);
ylabel(ax,"MARE (%)"); grid(ax,"on"); saveFig(fig,outDir,5);

fig=figure("Color","w","Position",[100 100 560 430]); ax=axes(fig); hold(ax,"on");
scatter(ax,y,qLL,14,sty.colEngine,"filled","MarkerFaceAlpha",0.30);
lims=[min(y)*0.6,max(y)*1.6]; plot(ax,lims,lims,"k--","LineWidth",sty.lw);
hold(ax,"off"); set(ax,"XScale","log","YScale","log"); axis(ax,[lims lims]); grid(ax,"on");
xlabel(ax,"measured CHF (W m^{-2})"); ylabel(ax,"predicted CHF (W m^{-2})"); saveFig(fig,outDir,6);

%% Figures 7-9 -- uniform-equivalent baseline failure on non-uniform data
baseModel=fitLogLinearCHF(Tu); qB=predictLogLinearCHF(baseModel,Tn); yN=Tn.HeatFlux;
R=qB./yN; mB=chfErrorMetrics(qB,yN); pk1=profileFeatureMatrix(Tn); pk1=pk1(:,1);

fig=figure("Color","w","Position",[100 100 560 430]); ax=axes(fig); hold(ax,"on");
scatter(ax,yN,qB,14,sty.colBase,"filled","MarkerFaceAlpha",0.30);
lims=[min(yN)*0.6,max(yN)*1.6]; plot(ax,lims,lims,"k--","LineWidth",sty.lw);
hold(ax,"off"); set(ax,"XScale","log","YScale","log"); axis(ax,[lims lims]); grid(ax,"on");
xlabel(ax,"measured CHF (W m^{-2})"); ylabel(ax,"predicted CHF (W m^{-2})"); saveFig(fig,outDir,7);

fig=figure("Color","w","Position",[100 100 560 430]); ax=axes(fig); hold(ax,"on");
histogram(ax,R,40,"FaceColor",sty.colBase,"EdgeColor","none");
xline(ax,1,"--","Color",sty.colUnsafe,"LineWidth",sty.lw,"Label","R = 1");
hold(ax,"off"); grid(ax,"on");
xlabel(ax,"R = q''_{base} / q''_{measured} (-)"); ylabel(ax,"count"); saveFig(fig,outDir,8);

fig=figure("Color","w","Position",[100 100 560 430]); ax=axes(fig);
eK=quantile(pk1,[1/3 2/3]); g=discretize(pk1,[-inf,eK(1),eK(2),inf]);
fr=arrayfun(@(t)mean(R(g==t)>1),1:3);
bar(ax,fr,"FaceColor",sty.colUnsafe); set(ax,"XTickLabel",["low","mid","high"],"FontSize",9);
ylim(ax,[0 1]); grid(ax,"on");
xlabel(ax,"axial peaking tertile"); ylabel(ax,"unsafe over prediction fraction, R > 1 (-)"); saveFig(fig,outDir,9);

%% Figures 10-11 -- non-uniform penalty envelope (engine via 5-fold out-of-fold)
Rbase=qB./yN; nN=height(Tn); K=5; rng(0,"twister"); fold=mod(randperm(nN)',K)+1; qEng=zeros(nN,1);
for k=1:K
    tr=fold~=k; te=fold==k; eng=fitProfileAwareCHFEngine(Tu,Tn(tr,:));
    qEng(te)=predictProfileAwareCHFEngine(eng,Tn(te,:));
end
Reng=qEng./yN; pk2=profileFeatureMatrix(Tn); pk2=pk2(:,1);
nb=10; edges=linspace(min(pk2),max(pk2),nb+1); ctr=((edges(1:end-1)+edges(2:end))/2).';
[medB,loB,hiB,medE]=deal(nan(nb,1));
for b=1:nb
    if b<nb, m=pk2>=edges(b)&pk2<edges(b+1); else, m=pk2>=edges(b)&pk2<=edges(b+1); end
    if any(m), medB(b)=median(Rbase(m)); loB(b)=quantile(Rbase(m),0.10); hiB(b)=quantile(Rbase(m),0.90); medE(b)=median(Reng(m)); end
end
vv=~isnan(medB);
fig=figure("Color","w","Position",[100 100 640 470]); ax=axes(fig); hold(ax,"on");
scatter(ax,pk2,Rbase,8,sty.band,"filled","MarkerFaceAlpha",0.30);
fill(ax,[ctr(vv);flipud(ctr(vv))],[loB(vv);flipud(hiB(vv))],sty.colBase,"FaceAlpha",0.18,"EdgeColor","none");
hMedB=plot(ax,ctr(vv),medB(vv),"-","Color",sty.colBase,"LineWidth",sty.lw+0.4);
hMedE=plot(ax,ctr(vv),medE(vv),"-","Color",sty.colEngine,"LineWidth",sty.lw+0.4);
hThr=yline(ax,1,"--","Color",sty.colUnsafe,"LineWidth",sty.lw);
hold(ax,"off"); grid(ax,"on");
xlabel(ax,"axial peaking factor (-)"); ylabel(ax,"R = q''_{base} / q''_{measured} (-)");
legend(ax,[hMedB,hMedE,hThr],["base median (10 to 90% band)","engine median (out of fold)","R = 1 (CHF threshold)"],"Location","northwest","FontSize",9);
saveFig(fig,outDir,10);

fig=figure("Color","w","Position",[100 100 560 430]); ax=axes(fig);
eK=quantile(pk2,[1/3 2/3]); g=discretize(pk2,[-inf,eK(1),eK(2),inf]);
mb=arrayfun(@(t)mean(Rbase(g==t)),1:3); me=arrayfun(@(t)mean(Reng(g==t)),1:3);
hb=bar(ax,[mb;me].'); hb(1).FaceColor=sty.colBase; hb(2).FaceColor=sty.colEngine;
yline(ax,1,"--","Color",sty.colUnsafe,"LineWidth",sty.lw);
set(ax,"XTickLabel",["low","mid","high"]); xlabel(ax,"axial peaking tertile"); ylabel(ax,"mean R (-)");
legend(ax,["base","engine"],"Location","northwest","FontSize",9); grid(ax,"on"); saveFig(fig,outDir,11);

%% Figures 12-13 -- engine improvement + domain-out robustness
rng(0,"twister"); n=height(Tn); idx=randperm(n); ntr=round(0.8*n);
Ttr=Tn(idx(1:ntr),:); Tte=Tn(idx(ntr+1:end),:); eng=fitProfileAwareCHFEngine(Tu,Ttr);
qE=predictProfileAwareCHFEngine(eng,Tte); qBn=predictLogLinearCHF(eng.baseModel,Tte); y2=Tte.HeatFlux;
fig=figure("Color","w","Position",[100 100 560 430]); ax=axes(fig); hold(ax,"on");
scatter(ax,y2,qBn,14,sty.colBase,"filled","MarkerFaceAlpha",0.30);
scatter(ax,y2,qE,14,sty.colEngine,"filled","MarkerFaceAlpha",0.30);
lims=[min(y2)*0.6,max(y2)*1.6]; plot(ax,lims,lims,"k--","LineWidth",sty.lw);
hold(ax,"off"); set(ax,"XScale","log","YScale","log"); axis(ax,[lims lims]); grid(ax,"on");
xlabel(ax,"measured CHF (W m^{-2})"); ylabel(ax,"predicted CHF (W m^{-2})");
legend(ax,["base","engine","y = x"],"Location","northwest","FontSize",9); saveFig(fig,outDir,12);

Rd=runDomainOutAudit(Tu,Tn);
fig=figure("Color","w","Position",[100 100 640 440]); ax=axes(fig);
hb=bar(ax,1:height(Rd),[Rd.BaseMARE,Rd.EngineMARE]); hb(1).FaceColor=sty.colBase; hb(2).FaceColor=sty.colEngine;
labels=strings(height(Rd),1); for i=1:height(Rd), labels(i)=shortSplit(Rd.Split(i)); end
set(ax,"XTick",1:height(Rd),"XTickLabel",labels,"XTickLabelRotation",30,"FontSize",9);
ylabel(ax,"MARE (%)"); legend(ax,["base","engine"],"Location","northwest","FontSize",9); grid(ax,"on"); saveFig(fig,outDir,13);

%% Figures 14-16 -- conformal calibration + domain-shift audit
rng(0,"twister"); n=height(Tn); idx=randperm(n); ntr=round(0.6*n); nca=round(0.2*n);
Ttr=Tn(idx(1:ntr),:); Tca=Tn(idx(ntr+1:ntr+nca),:); Tte=Tn(idx(ntr+nca+1:end),:);
eng=fitProfileAwareCHFEngine(Tu,Ttr);
qCal=predictProfileAwareCHFEngine(eng,Tca); yc=Tca.HeatFlux;
qTe=predictProfileAwareCHFEngine(eng,Tte); y=Tte.HeatFlux; qBb=predictLogLinearCHF(eng.baseModel,Tte);
alphas=(0.02:0.02:0.30)'; emp=zeros(numel(alphas),1);
for i=1:numel(alphas)
    c=calibrateConservativeCHFBound(qCal,yc,alphas(i)); bnd=conservativeCHFBound(qTe,c); emp(i)=mean(bnd.qLCB>y);
end
c05=calibrateConservativeCHFBound(qCal,yc,0.05); b05=conservativeCHFBound(qTe,c05);
ubase=mean(qBb>y); ueng=mean(qTe>y); ulcb=mean(b05.qLCB>y);
fig=figure("Color","w","Position",[100 100 560 430]); ax=axes(fig); hold(ax,"on");
plot(ax,alphas,emp,"-o","Color",sty.colLCB,"LineWidth",sty.lw,"MarkerFaceColor",sty.colLCB,"MarkerSize",4);
plot(ax,[0 0.30],[0 0.30],"k--","LineWidth",sty.lw); hold(ax,"off"); grid(ax,"on"); axis(ax,[0 0.30 0 0.30]);
xlabel(ax,"target \alpha (-)"); ylabel(ax,"empirical unsafe rate (-)");
legend(ax,["LCB","ideal"],"Location","northwest","FontSize",9); saveFig(fig,outDir,14);

fig=figure("Color","w","Position",[100 100 560 430]); ax=axes(fig);
hb=bar(ax,[ubase ueng ulcb],"FaceColor","flat"); hb.CData=[sty.colBase;sty.colEngine;sty.colLCB];
yline(ax,0.05,"--","Color",sty.colUnsafe,"LineWidth",sty.lw,"Label","\alpha = 0.05");
set(ax,"XTickLabel",["base pt","engine pt","engine+LCB"],"FontSize",9);
ylabel(ax,"unsafe over prediction (-)"); grid(ax,"on"); saveFig(fig,outDir,15);

S=runConformalShiftAudit(Tu,Tn,0.05);
fig=figure("Color","w","Position",[100 100 640 440]); ax=axes(fig);
hb3=bar(ax,S.LCBUnsafe,"FaceColor","flat"); cmap=[0.0 0.6 0.3; 0.9 0.7 0.0; 0.8 0.1 0.1];
for i=1:height(S)
    switch S.Verdict(i)
        case "calibrated", hb3.CData(i,:)=cmap(1,:);
        case "marginal",   hb3.CData(i,:)=cmap(2,:);
        otherwise,         hb3.CData(i,:)=cmap(3,:);
    end
end
yline(ax,0.05,"--","Color",sty.colUnsafe,"LineWidth",sty.lw);
labels=strings(height(S),1); for i=1:height(S), labels(i)=shortSplit(S.Split(i)); end
set(ax,"XTick",1:height(S),"XTickLabel",labels,"XTickLabelRotation",30,"FontSize",9);
ylabel(ax,"LCB unsafe rate (-)"); grid(ax,"on"); saveFig(fig,outDir,16);

%% Figures 17-20 -- transient margin demonstrator
rng(0,"twister"); n=height(Tn); idx=randperm(n); ntr=round(0.6*n); nca=round(0.2*n);
Ttr=Tn(idx(1:ntr),:); Tca=Tn(idx(ntr+1:ntr+nca),:); Tte=Tn(idx(ntr+nca+1:end),:);
eng=fitProfileAwareCHFEngine(Tu,Ttr);
cal=calibrateConservativeCHFBound(predictProfileAwareCHFEngine(eng,Tca),Tca.HeatFlux,0.05);
% Demonstrator channel (R3): the hot interior subchannel of the PSBT 5x5 cosine
% bundle (assembly A4) at the conditions of DNB test 04-5250, a PWR pressure case
% (14.75 MPa, 3019 kg m^-2 s^-1, inlet 287 degC): D = 4 A_sc/(pi d) = 11.78 mm,
% L = 3.658 m, 24 node cosine profile (Vol I Table 16), see run_r3_bundle_psbt.
dRod=9.5e-3; pitchRod=12.6e-3; Lsc=3.658; Dsc=4*(pitchRod^2-pi*dRod^2/4)/(pi*dRod);
cosine=[0.42 0.47 0.56 0.67 0.80 0.94 1.08 1.22 1.34 1.44 1.51 1.55 1.55 1.51 1.44 1.34 1.22 1.08 0.94 0.80 0.67 0.56 0.47 0.42];
wmesh=(Lsc/24)*ones(1,24); zc=cumsum(wmesh)-wmesh/2;
Cpsbt=readtable(fullfile(fileparts(dataDir),"psbt","psbt_dnb_conditions.csv"),"TextType","string"); rowP=Cpsbt(Cpsbt.test=="04-5250",:);
P0=rowP.P_kgcm2a*98066.5; G0=rowP.G_1e6kgm2hr*1e6/3600; Tin0=rowP.Tin_C;
lp=fzero(@(lp) iapwsSat(exp(lp)).TsatC-Tin0,log(2e6)); sIn=iapwsSat(exp(lp)); hin0=sIn.h_f+(P0-exp(lp))/sIn.rho_f;
caseS=struct('Diameter',Dsc,'Length',Lsc,'WallPower',cosine,'WallMesh',wmesh,'axialPosition',zc,'P0',P0,'G0',G0,'hin0',hin0);
fprintf("Demonstrator: PSBT 04-5250 hot subchannel, D = %.2f mm, P0 = %.2f MPa, G0 = %.0f kg/m2s, hin0 = %.0f kJ/kg (h_f = %.0f kJ/kg at P0)\n", Dsc*1e3, P0/1e6, G0, hin0/1e3, iapwsSat(P0).h_f/1e3);
vn5={'Diameter','Length','Pressure','MassFlux','InletEnthalpy','WallPower','WallMesh','axialPosition'};
Tb=table(caseS.Diameter,caseS.Length,caseS.P0,caseS.G0,caseS.hin0,{caseS.WallPower},{caseS.WallMesh},{caseS.axialPosition},'VariableNames',vn5);
bb=conservativeCHFBound(predictProfileAwareCHFEngine(eng,Tb),cal);
caseS.qavg0=bb.qLCB/(1.4*max(caseS.WallPower));
nt=50; t=linspace(0,1,nt); o=ones(1,nt); scen={};
scen{1}=struct('name',"power ramp",'t',t,'Pressure',caseS.P0*o,'MassFlux',caseS.G0*o,'InletEnthalpy',caseS.hin0*o,'qavg',caseS.qavg0*(1+0.5*t));
scen{2}=struct('name',"flow reduction",'t',t,'Pressure',caseS.P0*o,'MassFlux',caseS.G0*(1-0.5*t),'InletEnthalpy',caseS.hin0*o,'qavg',caseS.qavg0*o);
scen{3}=struct('name',"depressurization",'t',t,'Pressure',caseS.P0*(1-0.3*t),'MassFlux',caseS.G0*o,'InletEnthalpy',caseS.hin0*o,'qavg',caseS.qavg0*o);
scen{4}=struct('name',"inlet enthalpy",'t',t,'Pressure',caseS.P0*o,'MassFlux',caseS.G0*o,'InletEnthalpy',caseS.hin0*(1+0.2*t),'qavg',caseS.qavg0*o);   % +20%: inlet stays subcooled at PWR pressure
outs=cell(4,1); for s=1:4, outs{s}=transientCHFMargin(eng,cal,caseS,scen{s}); end
zL=caseS.axialPosition/caseS.Length; cols=lines(4);
for s=1:4
    o=outs{s}; k=find(o.minM<1,1,"first");
    if isempty(k), cr="no crossing"; else, cr=sprintf("crosses M = 1 at t/T = %.2f, z/L = %.2f", o.t(k), o.minLocationFraction(k)); end
    fprintf("Figure 17 %-16s: min M start %.2f, end %.2f, %s; end state P %.2f MPa, G %.0f, hin %.0f kJ/kg, qLCB %.2f MW/m2\n", ...
        scen{s}.name, o.minM(1), o.minM(end), cr, scen{s}.Pressure(end)/1e6, scen{s}.MassFlux(end), scen{s}.InletEnthalpy(end)/1e3, o.qLCB(end)/1e6);
end

fig=figure("Color","w","Position",[100 100 560 430]); ax=axes(fig); hold(ax,"on");
for s=1:4, plot(ax,outs{s}.t,outs{s}.minM,"LineWidth",sty.lw,"Color",cols(s,:)); end
yline(ax,1,"--","Color",sty.colUnsafe,"LineWidth",sty.lw,"Label","M = 1"); hold(ax,"off"); grid(ax,"on");
xlabel(ax,"normalized time (-)"); ylabel(ax,"min_z M_{LCB} (-)");
legend(ax,[scen{1}.name,scen{2}.name,scen{3}.name,scen{4}.name],"Location","southwest","FontSize",9); saveFig(fig,outDir,17);

fig=figure("Color","w","Position",[100 100 600 440]); ax=axes(fig);
imagesc(ax,outs{1}.t,zL,outs{1}.M); set(ax,"YDir","normal"); colorbar(ax); hold(ax,"on");
contour(ax,outs{1}.t,zL,outs{1}.M,[1 1],"Color",sty.colUnsafe,"LineWidth",sty.lw); hold(ax,"off");
xlabel(ax,"normalized time (-)"); ylabel(ax,"z / L (-)"); title(ax,"M_{LCB}(z,t), power ramp (red = M = 1)","FontSize",sty.font); saveFig(fig,outDir,18);

fig=figure("Color","w","Position",[100 100 560 430]); ax=axes(fig); hold(ax,"on");
plot(ax,outs{1}.t,operationalHeadroom(outs{1}.minM,1.0),"LineWidth",sty.lw,"Color",sty.colLCB);
plot(ax,outs{1}.t,operationalHeadroom(outs{1}.minM,1.3),"LineWidth",sty.lw,"Color",sty.colEngine);
yline(ax,0,"--","Color",sty.colUnsafe,"LineWidth",sty.lw); hold(ax,"off"); grid(ax,"on");
xlabel(ax,"normalized time (-)"); ylabel(ax,"headroom proxy H (-)");
legend(ax,["M_{limit} = 1.0","M_{limit} = 1.3"],"Location","southwest","FontSize",9); saveFig(fig,outDir,19);

fig=figure("Color","w","Position",[100 100 560 430]); ax=axes(fig); hold(ax,"on");
plot(ax,zL,outs{1}.M(:,1),"LineWidth",sty.lw,"Color",sty.colLCB);
plot(ax,zL,outs{1}.M(:,end),"LineWidth",sty.lw,"Color",sty.colEngine);
yline(ax,1,"--","Color",sty.colUnsafe,"LineWidth",sty.lw); hold(ax,"off"); grid(ax,"on");
xlabel(ax,"z / L (-)"); ylabel(ax,"M_{LCB}(z) (-)");
legend(ax,["t = 0","t = end"],"Location","best","FontSize",9); saveFig(fig,outDir,20);

%% Figure 21 -- power ramp with fuel/clad thermal lag, physical time (R2, Reviewer 1 comment 7)
Tramp=30; tt=linspace(0,Tramp,121); oo=ones(size(tt)); taus=[0 2 5 10]; tCross=nan(size(taus));
fig=figure("Color","w","Position",[100 100 560 430]); ax=axes(fig); hold(ax,"on"); cl=lines(numel(taus));
for i=1:numel(taus)
    sc=struct('name',"power ramp",'t',tt,'Pressure',caseS.P0*oo,'MassFlux',caseS.G0*oo,'InletEnthalpy',caseS.hin0*oo, ...
        'qavg',caseS.qavg0*(1+0.5*tt/Tramp),'ThermalTimeConstant',taus(i));
    o=transientCHFMargin(eng,cal,caseS,sc);
    plot(ax,o.t,o.minM,"LineWidth",sty.lw,"Color",cl(i,:));
    k=find(o.minM<1,1,"first"); if ~isempty(k), tCross(i)=o.t(k); end
end
yline(ax,1,"--","Color",sty.colUnsafe,"LineWidth",sty.lw,"Label","M = 1"); hold(ax,"off"); grid(ax,"on");
xlabel(ax,"time (s)"); ylabel(ax,"min_z M_{LCB} (-)");
legend(ax,"\tau = "+string(taus)+" s","Location","southwest","FontSize",9); saveFig(fig,outDir,21);
fprintf("Figure 21: +50%% power ramp over %g s, crossing times [s] for tau = %s : %s\n", Tramp, mat2str(taus), mat2str(tCross,3));

%% Figure 22 -- PSBT rod bundle DNB exercise cases: rank matched measured vs predicted (R3, Reviewer 2 comment 2)
psbt=fullfile(fileparts(outDir),"..","results","psbt_bundle.mat");
if ~isfile(psbt), psbt="C:\Users\Mehmet\Desktop\Nuclear3\results\psbt_bundle.mat"; end
if isfile(psbt)
    S=load(psbt); pE=S.pred{1}.pE; pL=S.pred{1}.pL; ser=S.ser; sers=["00","02","03","04","08","13"];
    mk=["o","s","d","^","v",">"]; cl=lines(6);
    fig=figure("Color","w","Position",[100 100 600 460]); ax=axes(fig); hold(ax,"on");
    hh=gobjects(0); lab=strings(0,1);
    for s=1:6
        kk=find(ser==sers(s)); mv=sort(S.meas(char(sers(s)))); [pe,o]=sort(pE(kk)); pl=pL(kk(o)); nm=min(numel(pe),numel(mv));
        hh(end+1)=scatter(ax,mv(1:nm),pe(1:nm),42,cl(s,:),mk(s),"filled"); lab(end+1)="series "+string(str2double(sers(s))); %#ok<AGROW>
        scatter(ax,mv(1:nm),pl(1:nm),24,cl(s,:),mk(s),"LineWidth",1.0);
    end
    xm=[0 10]; hRef=plot(ax,xm,xm,"--","Color",[0.2 0.2 0.2],"LineWidth",sty.lw); hFac=plot(ax,xm,xm/1.3,":","Color",sty.colUnsafe,"LineWidth",sty.lw);
    grid(ax,"on"); axis(ax,[0 10 0 10]); axis(ax,"square");
    xlabel(ax,"measured DNB power, rank matched (MW)"); ylabel(ax,"predicted DNB power (MW)");
    legend(ax,[hh(:);hRef;hFac],[lab(:);"measured = predicted";"bundle factor 1.3"],"Location","northwest","FontSize",8);
    hold(ax,"off"); saveFig(fig,outDir,22);
    fprintf("Figure 22: filled = engine, open = conformal LCB; %d PSBT cases\n", numel(pE));
end

fprintf("Saved 22 individual figures to %s\n", outDir);
end

function saveFig(fig, outDir, n)
ax=findall(fig,"Type","axes"); set(ax,"FontSize",10);
exportgraphics(fig, fullfile(outDir, "Figure"+string(n)+".png"), "Resolution", 600);
vdir=fullfile(outDir,"vector"); if ~isfolder(vdir), mkdir(vdir); end
exportgraphics(fig, fullfile(vdir, "Figure"+string(n)+".pdf"), "ContentType", "vector");
close(fig);
end

function s = shortSplit(name)
s=replace(name,"pressure-","P:"); s=replace(s,"peaking-","pk:"); s=replace(s,"-out",""); s=replace(s,"random (reference)","random");
end
