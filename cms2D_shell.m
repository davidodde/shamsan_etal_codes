clear;close all;clc
%% Simulation Parameters %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Module Parameters
mpool=1000; %total number of motors shared by modules
cpool=750; %total number of clutches shared by modules
totact=10^5; %total available actin pool in polymerized length, nm
maxpoly=200; %max polymerization rate in nm/s
kmod0=1; %base module birth rate in 1/s
kcap=0.001; %module capping rate in 1/s
lcell=5000; %initial length of a module in nm
lmin=100; %minimum module length
Kcell=1000; %cell spring constant in pN/nm
nc=10; %total number of clutches in the cell body, independent of cpool
% Motor-Clutch Parameters
Fm=2; %motor stall force in pN
vu=120; %unloaded motor velocity in nm/s
kon=1; %module clutch on rate constant in 1/s
koff=0.1; %module clutch off rate constant in 1/s
Kc=0.8; %module clutch spring constant in pN/nm
Fb=2; %Bond (module clutch) rupture force in pN
% Substrate stiffness
Ksub= 100; %Substrate spring constant in pN/nm
% Additional Parameters
tint=1; %seconds, simulation output interval
tanalysis=15; %minutes, time interval for analysis
texc=60; %minutes, amount of time at beginning of simulation to exclude from analysis
durr=10; %hours, total duration of sim
cellnum = 50; %number of cells to run
nucr = 10000; %radius of the cell nucleus in nm
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Plotting
dynamicPlot = struct('show',true,...
    'windowSize',30,'sampleInt',0.05,'plotInt',0.1,...
    'flowtrac',true,'clutches_mm',true,'clutches_tot',false,...
    'modnum',true,'modlength_mm',true,'polyrate',true,'cellspeed',true);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% book keeping
% setup saving files in specified directory
savename = sprintf('cms2Dv1_0_Ksub%g_Nmotors%d_Nclutch%d',Ksub,mpool,cpool);
savedir=[savename,'_',datestr(now,'mm_dd_yyyy'),'\'];
mkdir(savedir);
rng('shuffle') %shuffle the random number generator
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% create summary structure arrays, assign parameters, preallocate arrays
wrkspc = whos;
for ii = 1:numel(wrkspc); cmsSummary.(wrkspc(ii).name) = eval(wrkspc(ii).name);end
allCells = struct('cell',[],'module',[],'mc',[],'trec',[],'cellpos',[],'trac',[],'modnum',[],'aflow',[],...
    'polyrate',[],'gactin',[],'Forcec',[],'t',[],'msd',[],'sem',[],'gof',[]);allCells = repmat(allCells,1,cellnum);
cmsSummary.rmc = zeros(cellnum,1);cmsSummary.traction=zeros(cellnum,1);cmsSummary.rgflow=zeros(cellnum,1);cmsSummary.modulenum=zeros(cellnum,1);cmsSummary.modulel=zeros(cellnum,1);
cmsSummary.csl=zeros(cellnum,1);cmsSummary.gactin=zeros(cellnum,1);cmsSummary.area=zeros(cellnum,1);cmsSummary.aratio=zeros(cellnum,1);

simstart = tic;
%%
for j = 1:cellnum
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% run simulation
    [cell,module,mc,trec,Forcec,xrefc,xsubc,cengc,ctheta,cellpos,polyrate,gactin,trac,aflow,modnum,sdist,mdist] =...
        cms2Dv1_0(mpool,cpool,totact,maxpoly,kmod0,kcap,lcell,lmin,Kcell,nc,Fm,vu,kon,koff,Kc,Fb,Ksub,tint,durr,dynamicPlot,savedir,savename,j);
    
    %% analyze simulation output
    [cellpos,trac,modnum,aflow,polyrate,gactin,trec,Forcec,t,msd,sem,gof,rmc,traction,rgflow,modulenum,modulel,csl,gact,area,aratio]=...
        analyzeCMSoutputv1_0(tint,tanalysis,texc,nucr,mc,trec,Forcec,cellpos,polyrate,gactin,trac,aflow,modnum,sdist,mdist);
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% plot single run results
    figure(1);clf
    set(gcf,'WindowStyle','normal')
    figpos = get(gcf,'Position');figpos = [figpos(1:2),figpos(4)*2.5,figpos(4)];set(gcf,'Position',figpos)
    subplot(2,4,[1,2,5,6])
    plot(cellpos(1,:)/1000,cellpos(2,:)/1000,'b-','LineWidth',2)
    hold on;plot(cellpos(1,1)/1000,cellpos(2,1)/1000,'go','MarkerSize',8,'LineWidth',2)
    plot(cellpos(1,end)/1000,cellpos(2,end)/1000,'ro','MarkerSize',8,'LineWidth',2)
    xlabel('x-position (\mum)','FontSize',14)
    ylabel('y-position (\mum)','FontSize',14)
    title(sprintf('Results: Cell %d of %d',j,cellnum),'FontSize',14)
    axis equal
    
    subplot(2,4,3)
    plot(trec/60,trac,'b-')
    xlabel('time (min)','FontSize',12)
    ylabel('traction force (pN)','FontSize',12)
    set(gca,'XLim',[min(trec/60),max(trec/60)])
    
    subplot(2,4,4)
    plot(trec/60,aflow,'b-')
    xlabel('time (min)','FontSize',12)
    ylabel('actin retrograde flow (nm/s)','FontSize',12)
    set(gca,'XLim',[min(trec/60),max(trec/60)])
    
    subplot(2,4,7)
    plot(trec/60,polyrate,'b-')
    xlabel('time (min)','FontSize',12)
    ylabel('actin polymerization rate (nm/s)','FontSize',12)
    set(gca,'XLim',[min(trec/60),max(trec/60)])
    
    subplot(2,4,8)
    plot(trec/60,modnum,'b-')
    xlabel('time (min)','FontSize',12)
    ylabel('module number','FontSize',12)
    set(gca,'XLim',[min(trec/60),max(trec/60)])
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Summary plots
    if j==1
        figure(2);clf
        set(gcf,'WindowStyle','normal')
        figpos = get(figure(1),'Position');figpos = figpos-[0 500 0 0];set(figure(2),'Position',figpos)
    else
        figure(2);
    end
    subplot(1,2,1)
    errorbar(t,msd,sem,'bo');hold on;
    plot(t,4*rmc*t,'r-')
    xlabel('time (min)','FontSize',12)
    ylabel('MSD (\mum^2)','FontSize',12)
    
    subplot(1,2,2)
    plot((cellpos(1,:)-cellpos(1,1))/1000,(cellpos(2,:)-cellpos(2,1))/1000,'b-');hold on
    axis equal
    xlabel('x-position (\mum)','FontSize',14)
    ylabel('y-position (\mum)','FontSize',14)
    pause(0.01)
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% gather output for summary
    allCells(j).cell = cell;
    allCells(j).module = module;
    allCells(j).mc=mc;
    allCells(j).trec = trec;
    allCells(j).cellpos = cellpos;
    allCells(j).trac = trac;
    allCells(j).modnum = modnum;
    allCells(j).aflow = aflow;
    allCells(j).polyrate = polyrate;
    allCells(j).gactin = gactin;
    allCells(j).Forcec = Forcec;
    allCells(j).t = t;
    allCells(j).msd = msd;
    allCells(j).sem = sem;
    allCells(j).gof = gof;
    
    
    cmsSummary.rmc(j) = rmc;
    cmsSummary.traction(j) = traction;
    cmsSummary.rgflow(j) = rgflow;
    cmsSummary.modulenum(j) = modulenum;
    cmsSummary.modulel(j) = modulel;
    cmsSummary.csl(j) = csl;
    cmsSummary.gactin(j) = gact;
    cmsSummary.area(j) = area;
    cmsSummary.aratio(j) = aratio;
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    percent = (j/cellnum)*100;
    runtime = toc(simstart);
    torun = (runtime/3600)/(percent)*(100-percent);
    clc;fprintf('Completed %d Cells of %d, Approx. %.2f hrs remaining\n',j,cellnum,torun)
    
end

save([savedir,'Summary_',savename],'cmsSummary','allCells','-mat')
%% summary plots
figure(3)
set(gcf,'WindowStyle','normal')
subplot(2,2,1)
hist(cmsSummary.rmc)
xlabel('Random Motility Coeff. (\mum^2/min)','FontSize',12)
ylabel('Number of Cells','FontSize',12)

subplot(2,2,2)
hist(cmsSummary.modulenum)
xlabel('Average Module Number','FontSize',12)
ylabel('Number of Cells','FontSize',12)

subplot(2,2,3)
hist(cmsSummary.area)
xlabel('Average Cell Spread Area (\mum^2)','FontSize',12)
ylabel('Number of Cells','FontSize',12)

subplot(2,2,4)
hist(cmsSummary.aratio)
xlabel('Average Cell Aspect Ratio','FontSize',12)
ylabel('Number of Cells','FontSize',12)

