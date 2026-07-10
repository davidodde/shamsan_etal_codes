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
%% book keeping
% setup saving files in specified directory
savename = sprintf('cms2Dv1_0_Ksub%g_Nmotors%d_Nclutch%d',Ksub,mpool,cpool);
savedir=[savename,'_',datestr(now,'mm_dd_yyyy'),'\'];
mkdir(savedir);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% create summary structure arrays, assign parameters, preallocate arrays
wrkspc = whos;
for ii = 1:numel(wrkspc); cmsSummary.(wrkspc(ii).name) = eval(wrkspc(ii).name);end
allCells = struct('cell',[],'module',[],'mc',[],'trec',[],'cellpos',[],'trac',[],'modnum',[],'aflow',[],...
    'polyrate',[],'gactin',[],'Forcec',[],'t',[],'msd',[],'sem',[],'gof',[]);allCells = repmat(allCells,1,cellnum);
rmcAll = zeros(cellnum,1);tractionAll=zeros(cellnum,1);rgflowAll=zeros(cellnum,1);modulenumAll=zeros(cellnum,1);modulelAll=zeros(cellnum,1);
cslAll=zeros(cellnum,1);gactAll=zeros(cellnum,1);areaAll=zeros(cellnum,1);aratioAll=zeros(cellnum,1);
% progress monitoring
pfile = 'cmsprogress.txt';
fid = fopen([savedir,pfile],'w');
fprintf(fid,'%d\n',cellnum);
fclose(fid);

%% parallel pool
pool = parpool();
spmd % randomize random number generator for each worker
    seed = 0;
    while seed==0
        stream = rng('shuffle');
        seed = stream.Seed;
        seed = round(seed/labindex);
    end
    rng(seed);
end
%% 
simstart = tic;
parfor j = 1:cellnum
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% run simulation
    [cell,module,mc,trec,Forcec,xrefc,xsubc,cengc,ctheta,cellpos,polyrate,gactin,trac,aflow,modnum,sdist,mdist] =...
        cms2Dv1_0(mpool,cpool,totact,maxpoly,kmod0,kcap,lcell,lmin,Kcell,nc,Fm,vu,kon,koff,Kc,Fb,Ksub,tint,durr,[],savedir,savename,j);
    
    %% analyze simulation output
    [cellpos,trac,modnum,aflow,polyrate,gactin,trec,Forcec,t,msd,sem,gof,rmc,traction,rgflow,modulenum,modulel,csl,gact,area,aratio]=...
        analyzeCMSoutputv1_0(tint,tanalysis,texc,nucr,mc,trec,Forcec,cellpos,polyrate,gactin,trac,aflow,modnum,sdist,mdist);
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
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
    
    rmcAll(j) = rmc;
    tractionAll(j) = traction;
    rgflowAll(j) = rgflow;
    modulenumAll(j) = modulenum;
    modulelAll(j) = modulel;
    cslAll(j) = csl;
    gactAll(j) = gact;
    areaAll(j) = area;
    aratioAll(j) = aratio;
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    fid = fopen([savedir,pfile],'a+');
    fprintf(fid,'%d\n',1);
    fseek(fid,0,'bof');
    progress = fscanf(fid,'%d');fclose(fid);
    completed = numel(progress)-1;
    percent = completed/progress(1)*100;
    runtime = toc(simstart);
    torun = (runtime/3600)/(percent)*(100-percent);
    clc;fprintf('Completed %d Cells of %d, Approx. %.2f hrs remaining\n',completed,cellnum,torun)
    
end
delete([savedir,pfile]);

cmsSummary.rmc = rmcAll;
cmsSummary.traction = tractionAll;
cmsSummary.rgflow = rgflowAll;
cmsSummary.modulenum = modulenumAll;
cmsSummary.modulel = modulelAll;
cmsSummary.csl = cslAll;
cmsSummary.gactin = gactAll;
cmsSummary.area = areaAll;
cmsSummary.aratio = aratioAll;

save([savedir,'Summary_',savename],'cmsSummary','allCells','-mat')

delete(pool)

