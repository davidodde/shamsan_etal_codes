function [cell,module,mc,trec,Forcec,xrefc,xsubc,cengc,ctheta,cellpos,polyrate,gactin,trac,aflow,modnum,sdist,mdist] =...
    cms2Dv1_0(mpool,cpool,totact,maxpoly,kmod0,kcap,lcell,lmin,Kcell,nc,Fm,vu,kon,koff,Kc,Fb,Ksub,tint,durr,dynamicPlot,savedir,savename,runnum)
%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Benjamin Bangasser
%University of Minnesota
%19 July 2014

%Sept 2017 - Brian Castle modified function input and output to allow for
%calling from a shell script, added progress monitoring, and added plotting functionality.


%When using the CMS code in published work, please include the following 
%statement if the code has not been modified from its downloaded version,

%“CMS v1.0 was used without modification, current as of [date downloaded].”

%If the code has been modified from its original version, please include a 
%description of the modification(s).  We are not responsible for subsequent
%modifications to a downloaded copy of any of the files, including 
%cms2D_shell.m, cms2D_par_shell.m, cms2Dv1_0.m, analyzeCMSoutputv1_0.m. 
%Additionally, please cite the following paper in the bibliography section 
%of any publication that uses CMS v1.0:

%Bangasser BL, Shamsan GA, Chan CE, Opoku KN, Tüzel E, Schlichtmann BW, 
%Kasim JA, Fuller BJ, McCullough BR, Rosenfeld SS, and Odde DJ. (2017) 
%Shifting the optimal stiffness for cell migration. Nature Communications, 8:15313.

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% 2-D motor-clutch migration
% 0 - disengaged clutch
% 1 - engaged clutch


options=optimset('Display','off'); %options for fsolve

% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
nummod=3; %number of modules (cell protrusions)
maxm=mpool*0.1; %maximum number of motors in a single module
maxc=cpool*0.1; %maximum number of clutches in a single module
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
datapoints=floor(durr*60*(60/tint)+1); %total number of datapoints to record
rec=tint; %check for time interval
r=1; %data recording index

%initialize output vectors
t=0;%zeros(1,eventmax+1);
trec=zeros(1,datapoints);
Forcec=zeros(2,datapoints);
xrefc=zeros(2,datapoints);
xsubc=zeros(2,datapoints);
cengc=zeros(1,datapoints);
ctheta=zeros(1,datapoints);
cellpos=zeros(2,datapoints);
polyrate=zeros(1,datapoints);
gactin=zeros(1,datapoints);
trac=zeros(1,datapoints);
aflow=zeros(1,datapoints);
modnum=zeros(1,datapoints);
for i=1:nummod
    module(i).xref=zeros(2,datapoints);
    module(i).xsub=zeros(2,datapoints);
    module(i).xm=zeros(2,datapoints);
    module(i).Force=zeros(2,datapoints);
    module(i).xc=zeros(2,datapoints);
    module(i).ceng=zeros(1,datapoints);
    module(i).theta=zeros(1,datapoints);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%set parameters for cell and modules
cell.nc=nc; %number of cell clutches
cell.kon=kon; %cell clutch on rate constant in 1/s
cell.koff=koff; %cell clutch off rate constant in 1/s
cell.Fb=Fb; %Bond (cell clutch) rupture force in pN
cell.Kc=Kc; %cell clutch spring constant of cell clutches in pN/nm
totm=0; %total number of active motors
totc=0; %total number of active clutches
for i=1:nummod
    mc(i).nm=maxm;
    mc(i).nc=maxc;
    totm=totm+mc(i).nm;
    totc=totc+mc(i).nc;
end

for i=1:nummod
    mc(i).Fm=Fm; %motor stall force in pN
    mc(i).vu=vu; %unloaded motor velocity in nm/s
    mc(i).kon=kon; %module clutch on rate constant in 1/s
    mc(i).koff=koff; %module clutch off rate constant in 1/s
    mc(i).Fb=Fb; %Bond (module clutch) rupture force in pN
    mc(i).Kc=Kc; %module clutch spring constant in pN/nm
    mc(i).kcap=kcap; %module capping rate in 1/s
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%set initial state (all clutches disengaged)
xcell=[0;0]; %set cell position to zero
cell.xc=zeros(2,cell.nc); %cell clutch offsets
cell.xsub=xcell; %cell substrate postion
cell.xref=xcell; %cell reference postion
cell.cstate(1:cell.nc)=0; %set cell clutches to disengaged
cell.ceng=find(cell.cstate==1); %find indices of engaged clutches
cell.cdisen=find(cell.cstate==0); %find indices of disengaged clutches
cell.Fc=cell.Kc*(repmat(cell.xsub-xcell,1,cell.nc)-cell.xc); %calculate force on each clutch
cell.theta=0;
cell.vec=[cos(cell.theta);sin(cell.theta)]; %cell orientation vector
for i=1:nummod
    mc(i).theta=(2*pi/nummod)*i;
    mc(i).vec=[cos(mc(i).theta);sin(mc(i).theta)];
    mc(i).xm=xcell; %set motor positions to cell position
    mc(i).xc=repmat(mc(i).vec*lcell,1,mc(i).nc); %offset between motor and clutch bonds
    mc(i).xcl=(mc(i).xc(1,:).^2+mc(i).xc(2,:).^2).^0.5; %distance before clutches get chopped
    mc(i).xsub=xcell+mc(i).vec*lcell; %substrate postion
    mc(i).xref=mc(i).xsub; %reference substrate position
    mc(i).cstate(1:mc(i).nc)=0; %set all clutches to disengaged
    mc(i).ceng=find(mc(i).cstate==1); %find indices of engaged clutches
    mc(i).cdisen=find(mc(i).cstate==0); %find indices of disengaged clutches
    mc(i).Fc=mc(i).Kc*(repmat(mc(i).xsub-mc(i).xm,1,mc(i).nc)-mc(i).xc); %calculate force on each clutch
    mc(i).state=0; %set module to uncapped state
end

%record inital values (t=0)
cellpos(:,1)=xcell;
Forcec(:,1)=[0;0];
xrefc(:,1)=cell.xref;
xsubc(:,1)=cell.xsub;
cengc(1)=sum(cell.cstate);
ctheta(1)=cell.theta;
% t(1)=0;
trec(1)=0;
factin=nummod*lcell;
freeact=totact-factin;
polyrate(1)=maxpoly*(1-(factin/totact));
gactin(1)=freeact;
trac(1)=0;
aflow(1)=vu;
modnum(1)=nummod;
for i=1:nummod
    module(i).xref(:,1)=mc(i).xref;
    module(i).xsub(:,1)=mc(i).xsub;
    module(i).xm(:,1)=mc(i).xm;
    module(i).Force(:,1)=[0;0];
    module(i).xc(:,1)=mean(mc(i).xc,2);
    module(i).ceng(1)=sum(mc(i).cstate);
    module(i).theta(1)=mc(i).theta;
end

tdrec = 0;tdplot = 0;ppos = xcell;ptime = 0;plotCount = 0;
if isempty(dynamicPlot);dynamicPlot.show = false;end
if dynamicPlot.show
    dynamicPlot.plotfields = fieldnames(dynamicPlot);
    tdrec = dynamicPlot.sampleInt; %seconds
    tdplot = dynamicPlot.plotInt; %seconds
    darraysize = round(dynamicPlot.windowSize/dynamicPlot.sampleInt);
    dynamicPlot.arrays.time = zeros(darraysize,1);
    dynamicPlot.arrays.rgflow = zeros(darraysize,1);
    dynamicPlot.arrays.traction = zeros(darraysize,1);
    dynamicPlot.arrays.clutches = zeros(darraysize,3);
    dynamicPlot.arrays.modnum = zeros(darraysize,1);
    dynamicPlot.arrays.polyrate = zeros(darraysize,1);
    dynamicPlot.arrays.modlength = zeros(darraysize,2);
    dynamicPlot.arrays.cellspeed = zeros(darraysize,1);
end

outputinterval = (durr/20)*3600;
simstart = tic;
while t<durr*60*60
    kmod=kmod0*(1-(factin/totact))^4; %module birth rate in 1/s
    %calculate time to next event
    k=zeros(1,cell.nc);
    k(cell.cdisen)=cell.kon;
    k(cell.ceng)=cell.koff.*exp((sum(cell.Fc(:,cell.ceng).^2).^0.5)./cell.Fb);
    cell.ind=[1:numel(k)];
    for i=1:nummod
        ktemp=zeros(1,mc(i).nc);
        ktemp(mc(i).cdisen)=mc(i).kon;
        mc(i).Fc=mc(i).Kc*(repmat(mc(i).xsub-mc(i).xm,1,mc(i).nc)-mc(i).xc); %calculate force on each clutch
        ktemp(mc(i).ceng)=mc(i).koff.*exp((sum(mc(i).Fc(:,mc(i).ceng).^2).^0.5)./mc(i).Fb); %off-rate increases with load according to Bell Model
        ktemp=[ktemp mc(i).kcap]; %add capping rate to ktemp
        mc(i).ind=[(numel(k)+1):(numel(k)+numel(ktemp))];
        k=[k ktemp]; %concatenate array with all event rates
    end
    birthind=numel(k)+1;
    k=[k kmod]; %concatenate with module birth rate
    dt=-log(rand)/sum(k); %first-order rates sum
    
    %determine event
    eventfrac=k/sum(k);
    eventcum=cumsum(eventfrac);
    eventdiff=eventcum-rand;
    eventind=find(eventdiff>0,1,'first');
    
    %Transport and polymerize actin
    for i=1:nummod
        mc(i).ceng=find(mc(i).cstate==1); %find indices of engaged clutches
        mc(i).cdisen=find(mc(i).cstate==0); %find indices of disengaged clutches
        mc(i).sdisp=((mc(i).xsub(1)-mc(i).xref(1))^2+(mc(i).xsub(2)-mc(i).xref(2))^2)^0.5; %calculate substrate displacement
        mc(i).vf=mc(i).vu*(1-((Ksub*mc(i).sdisp)/(mc(i).nm*mc(i).Fm))); %calculate actin filament velocity
        if mc(i).vf<0; mc(i).vf=0; end
        mc(i).xcl(mc(i).ceng)=mc(i).xcl(mc(i).ceng)-mc(i).vf*dt; %subtract retro flow from distance before clutch gets chopped
        mc(i).xc(:,mc(i).ceng)=mc(i).xc(:,mc(i).ceng)-repmat(mc(i).vec*mc(i).vf*dt,1,numel(mc(i).ceng)); %calculate offset of engaged clutches
        mc(i).cstate(mc(i).xcl<0)=0; %detach clutches that have gone past motors
        mc(i).xc(:,mc(i).xcl<0)=repmat(mc(i).xsub-mc(i).xm,1,sum(mc(i).xcl<0));
        mc(i).poly=maxpoly*(1-(factin/totact))*dt; %calculate polymerization distance in nm
        if mc(i).state==0
            mc(i).xsub=mc(i).xsub+mc(i).poly*mc(i).vec; %update substrate position to end of actin
            mc(i).xc=mc(i).xc+repmat(mc(i).poly*mc(i).vec,1,mc(i).nc); %update clutch positions by polymerization length
            mc(i).xref=mc(i).xref+mc(i).poly*mc(i).vec; %update reference position by polymerization length
        end
    end
    
    %execute event
    if any(ismember(cell.ind,eventind)) %cell clutch binds or unbinds
        if cell.cstate(eventind)==0 %free cell clutch binds
            cell.cstate(eventind)=1;
        elseif cell.cstate(eventind)==1 %bound cell clutch unbinds
            cell.cstate(eventind)=0;
            cell.xc(:,eventind)=cell.xsub-xcell;
        end
    elseif any(ismember(birthind,eventind)) %new module is born
        if freeact<lcell
            lmod=freeact;
        else
            lmod=lcell;
        end
        totm=0; %initialize total active motors
        totc=0; %initialize total active clutches
        for i=1:nummod
            totm=totm+mc(i).nm;
            totc=totc+mc(i).nc;
        end
        nummod=nummod+1;
        if totm<mpool
            mc(nummod).nm=ceil(maxm*(1-totm/mpool));
        else
            mc(nummod).nm=1;
        end
        if totc<cpool
            mc(nummod).nc=ceil(maxc*(1-totc/cpool));
        else
            mc(nummod).nc=1;
        end
        mc(nummod).Fm=Fm; %motor stall force in pN
        mc(nummod).vu=vu; %unloaded motor velocity in nm/s
        mc(nummod).kon=kon; %On rate constant in 1/s
        mc(nummod).koff=koff; %Off rate constant in 1/s
        mc(nummod).Fb=Fb; %Bond rupture force in pN
        mc(nummod).Kc=Kc; %Clutch spring constant in pN/nm
        mc(nummod).kcap=kcap; %module capping rate in 1/s
        mc(nummod).theta=rand*2*pi; %randomly generate angle for new module
        mc(nummod).vec=[cos(mc(nummod).theta);sin(mc(nummod).theta)];
        mc(nummod).xm=xcell; %set motor positions to cell position
        mc(nummod).xc=repmat(mc(nummod).vec*lmod,1,mc(nummod).nc); %offset between motor and clutch bonds
        mc(nummod).xcl=(mc(nummod).xc(1,:).^2+mc(nummod).xc(2,:).^2).^0.5;
        mc(nummod).xsub=xcell+mc(nummod).vec*lmod; %substrate postion
        mc(nummod).xref=mc(nummod).xsub; %reference substrate position
        mc(nummod).cstate(1:mc(nummod).nc)=0; %set all clutches to disengaged
        mc(nummod).ceng=find(mc(nummod).cstate==1); %find indices of engaged clutches
        mc(nummod).cdisen=find(mc(nummod).cstate==0); %find indices of disengaged clutches
        mc(nummod).Force=[0;0];
        mc(nummod).vf=120;
        mc(nummod).state=0;
    else %module clutch binds or unbinds or module is capped
        for i=1:nummod
            if any(ismember(mc(i).ind,eventind))
                mcind=find(mc(i).ind==eventind);
                if eventind==mc(i).ind(end) %cap module
                    mc(i).state=1;
                elseif mc(i).cstate(mcind)==0 %free module clutch binds
                    mc(i).cstate(mcind)=1;
                    mc(i).xcl(mcind)=(mc(i).xc(1,mcind).^2+mc(i).xc(2,mcind).^2).^0.5;
                elseif mc(i).cstate(mcind)==1 %bound module clutch unbinds
                    mc(i).cstate(mcind)=0;
                    mc(i).xc(:,mcind)=mc(i).xsub-mc(i).xm;
                end
            end
        end
    end
    
    %kill module if motors have run past substrate position
    factin=0;
    mdist=zeros(1,nummod);
    sdist=zeros(1,nummod);
    for i=1:nummod
        mdist(i)=((mc(i).xm(1)-xcell(1))^2+(mc(i).xm(2)-xcell(2))^2)^0.5;
        sdist(i)=((mc(i).xsub(1)-xcell(1))^2+(mc(i).xsub(2)-xcell(2))^2)^0.5;
        factin=factin+sdist(i)-mdist(i); %calcuate total filamentous actin length
    end
    freeact=totact-factin;
    mc(sdist-mdist<lmin)=[];
    nummod=length(mc);
    
    %Prepare for force balance
    cell.ceng=find(cell.cstate==1); %find indices of engaged cell clutches
    cell.cdisen=find(cell.cstate==0); %find indices of disengaged cell clutches
    if sum(cell.cstate)==0 %if no clutches engaged
        cell.Keff=0; %set effective spring constant to zero
        cell.xceff=mean((cell.xc(1,:).^2+cell.xc(2,:).^2).^0.5); %calculate effective clutch position
    else
        cell.Keff=(1/(sum(cell.cstate)*cell.Kc)+1/Ksub)^-1; %calulate module effective spring constant
        cell.xceff=mean((cell.xc(1,cell.ceng).^2+cell.xc(2,cell.ceng).^2).^0.5);
    end
    
    for i=1:nummod
        mc(i).ceng=find(mc(i).cstate==1); %find indices of engaged clutches
        mc(i).cdisen=find(mc(i).cstate==0); %find indices of disengaged clutches
        if sum(mc(i).cstate)==0 %if no clutches engaged
            mc(i).Keff=0; %set effective spring constant to zero
            mc(i).xceff=mean((mc(i).xc(1,:).^2+mc(i).xc(2,:).^2).^0.5); %calculate effective clutch position
            mc(i).xcoff=(mc(i).xc(1,:).^2+mc(i).xc(2,:).^2).^0.5-mc(i).xceff; %claculate offset between xceff and xc for each clutch
        else
            mc(i).Keff=(1/Kcell+1/(sum(mc(i).cstate)*mc(i).Kc)+1/Ksub)^-1; %calulate module effective spring constant
            mc(i).xceff=mean((mc(i).xc(1,mc(i).ceng).^2+mc(i).xc(2,mc(i).ceng).^2).^0.5);
            mc(i).xcoff=(mc(i).xc(1,:).^2+mc(i).xc(2,:).^2).^0.5-mc(i).xceff;
        end
    end
    
    G=fsolve(@forcebalance,xcell,options); %solve force balance for cell position
    xcell=G;
    
    Frc=cell.Keff*(((cell.xref(1)-xcell(1))^2+(cell.xref(2)-xcell(2))^2)^0.5-cell.xceff);
    cell.theta=atan2((cell.xref(2)-xcell(2)),(cell.xref(1)-xcell(1)));
    cell.vec=[cos(cell.theta);sin(cell.theta)];
    cell.Force=[Frc*cell.vec(1);Frc*cell.vec(2)];
    if sum(cell.cstate)==0
        cell.xsub=xcell;
        cell.xref=cell.xsub;
    else
        cell.xsub=-cell.Force/Ksub+cell.xref;
    end
    cell.xc(:,cell.cdisen)=repmat(cell.xsub-xcell,1,length(cell.cdisen));
    cell.Fc=cell.Kc*(repmat(cell.xsub-xcell,1,cell.nc)-cell.xc); %calculate force on each clutch
    
    for i=1:nummod
        thetaold=mc(i).theta;
        Fr(i)=mc(i).Keff*(((mc(i).xref(1)-xcell(1))^2+(mc(i).xref(2)-xcell(2))^2)^0.5-mc(i).xceff);
        mc(i).theta=atan2((mc(i).xref(2)-xcell(2)),(mc(i).xref(1)-xcell(1)));
        if sum(mc(i).cstate)==0
            mc(i).theta=thetaold;
        end
        mc(i).vec=[cos(mc(i).theta);sin(mc(i).theta)];
        mc(i).Force=[Fr(i)*mc(i).vec(1);Fr(i)*mc(i).vec(2)];
        mc(i).xm=mc(i).Force/Kcell+xcell;
        
        if sum(mc(i).cstate)==0
            mc(i).xsub=mc(i).xm+mc(i).xceff*mc(i).vec;
            mc(i).xref=mc(i).xsub;
            mc(i).xc(:,mc(i).cdisen)=repmat(mc(i).xsub-mc(i).xm,1,length(mc(i).cdisen));
        else
            mc(i).xsub=-mc(i).Force/Ksub+mc(i).xref;
            mc(i).xc(:,mc(i).cdisen)=repmat(mc(i).xsub-mc(i).xm,1,length(mc(i).cdisen));
            mc(i).xc(:,mc(i).ceng)=repmat(mc(i).xceff*mc(i).vec,1,length(mc(i).ceng))+mc(i).vec*mc(i).xcoff(mc(i).ceng);
        end
    end
    
    t=t+dt;
    
    %record data for specified intervals
    if t>rec
        r=r+1;
        trec(r)=t;
        cellpos(:,r)=xcell;
        Forcec(:,r)=cell.Force;
        xrefc(:,r)=cell.xref;
        xsubc(:,r)=cell.xsub;
        cengc(r)=sum(cell.cstate);
        ctheta(r)=cell.theta;
        polyrate(r)=maxpoly*(1-(factin/totact));
        gactin(r)=freeact;
        trac(r)=abs(Frc)+sum(abs(Fr));
        aflow(r)=0;
        for i=1:nummod
            module(i).xref(:,r)=mc(i).xref;
            module(i).xsub(:,r)=mc(i).xsub;
            module(i).xm(:,r)=mc(i).xm;
            module(i).Force(:,r)=mc(i).Force;
            module(i).xc(:,r)=mean(mc(i).xc,2);
            module(i).ceng(r)=sum(mc(i).cstate);
            module(i).theta(r)=mc(i).theta;
            aflow(r)=aflow(r)+mc(i).vf;
        end
        aflow(r)=aflow(r)/nummod;
        modnum(r)=nummod;
        
        rec=rec+tint;
    end
    
    
    %dynamic output as simulation runs
    if t>tdrec && dynamicPlot.show
        tdrec = tdrec+dynamicPlot.sampleInt;
        currflow = 0;currceng = zeros(nummod,1);
        for qq = 1:nummod;
            currflow = currflow+mc(qq).vf;
            currceng(qq) = sum(mc(qq).cstate);
        end
        currflow = currflow/nummod;currclutch = [mean(currceng),median(currceng),sum(currceng)];
        currspeed = sqrt(sum((xcell-ppos).^2))/(t-ptime); ppos = xcell; ptime = t;
        
        dynamicPlot.arrays.time = [dynamicPlot.arrays.time(2:end);t];
        dynamicPlot.arrays.rgflow = [dynamicPlot.arrays.rgflow(2:end);currflow];
        dynamicPlot.arrays.traction = [dynamicPlot.arrays.traction(2:end);abs(Frc)+sum(abs(Fr))];
        dynamicPlot.arrays.clutches = [dynamicPlot.arrays.clutches(2:end,:);currclutch];
        dynamicPlot.arrays.modnum = [dynamicPlot.arrays.modnum(2:end);nummod];
        dynamicPlot.arrays.polyrate = [dynamicPlot.arrays.polyrate(2:end);maxpoly*(1-(factin/totact))];
        dynamicPlot.arrays.modlength = [dynamicPlot.arrays.modlength(2:end,:);[mean(sdist-mdist),median(sdist-mdist)]];
        dynamicPlot.arrays.cellspeed = [dynamicPlot.arrays.cellspeed(2:end);currspeed];
        
        if t>tdplot
            tdplot = tdplot+dynamicPlot.plotInt;
            plotCount = plotCount+1;
            makeDynamicPlot(plotCount,dynamicPlot)
        end        
    end
    
    if t>outputinterval
        totsimtime = toc(simstart);
        percent = (t/(durr*3600))*100;
        torun = (totsimtime/3600)/(percent)*(100-percent);
        fprintf('Cell %d is %.2f%% Complete, %.2f hrs to finish\n',runnum,percent,torun)
        outputinterval = outputinterval+(durr/20)*3600;
    end
end

save([savedir,savename,sprintf('_run%d.mat',runnum)])


    function F=forcebalance(xcell)
        
        Frc=cell.Keff*(((cell.xref(1)-xcell(1))^2+(cell.xref(2)-xcell(2))^2)^0.5-cell.xceff);
        thetac=atan2((cell.xref(2)-xcell(2)),(cell.xref(1)-xcell(1)));
        Fxc=Frc*cos(thetac);
        Fyc=Frc*sin(thetac);
        Fx=zeros(1,nummod);
        Fy=zeros(1,nummod);
        theta=zeros(1,nummod);
        for ii=1:nummod
            Fr(ii)=mc(ii).Keff*(((mc(ii).xref(1)-xcell(1))^2+(mc(ii).xref(2)-xcell(2))^2)^0.5-mc(ii).xceff);
            theta(ii)=atan2((mc(ii).xref(2)-xcell(2)),(mc(ii).xref(1)-xcell(1)));
            Fx(ii)=Fr(ii)*cos(theta(ii));
            Fy(ii)=Fr(ii)*sin(theta(ii));
        end
        F=[sum(Fx)+Fxc;sum(Fy)+Fyc];
        
    end

end


function [] = makeDynamicPlot(plotCount,dynamicPlot)

toPlot = zeros(numel(dynamicPlot.plotfields)-4,1);
for qq=1:numel(toPlot);
    toPlot(qq) = dynamicPlot.(dynamicPlot.plotfields{qq+4});
end
plotNum = sum(toPlot);
if plotCount==1;
    figure(100);clf;set(gcf,'WindowStyle','normal')
    screen = get(groot,'ScreenSize');
%     screen(4) = round((screen(4)*0.85)./numel(toPlot));
    set(gcf,'Position',[10,1,screen(3)/3,screen(4)*0.95])
else
    figure(100);
end
plotIndex = find(toPlot);subplotCount = 0;
for qq = 1:numel(plotIndex)
    subplotCount = subplotCount+1;
    xscale = [min(dynamicPlot.arrays.time),max(dynamicPlot.arrays.time)];
    switch plotIndex(qq)
        case 1 %rgflow and traction force
            subplot(plotNum,1,subplotCount)
            [ax,~,~] = plotyy(dynamicPlot.arrays.time,dynamicPlot.arrays.rgflow,...
                dynamicPlot.arrays.time,dynamicPlot.arrays.traction);
            set(ax(1),'XLim',xscale); set(ax(2),'XLim',xscale); 
            xlabel('time (s)');
            ylabel(ax(1),'actin flow rate (nm/s)');
            ylabel(ax(2),'traction force (pN)');
        case 2 %clutches mean and median
            subplot(plotNum,1,subplotCount)
            plot(dynamicPlot.arrays.time,dynamicPlot.arrays.clutches(:,1:2));
            set(gca,'XLim',xscale);
            xlabel('time (s)');ylabel('engaged clutches')
        case 3 %total engaged clutches
            subplot(plotNum,1,subplotCount)
            plot(dynamicPlot.arrays.time,dynamicPlot.arrays.clutches(:,3));
            set(gca,'XLim',xscale);
            xlabel('time (s)');ylabel('engaged clutches')
        case 4
            subplot(plotNum,1,subplotCount)
            plot(dynamicPlot.arrays.time,dynamicPlot.arrays.modnum);
            set(gca,'XLim',xscale);
            xlabel('time (s)');ylabel('number of modules')
        case 5
            subplot(plotNum,1,subplotCount)
            plot(dynamicPlot.arrays.time,dynamicPlot.arrays.modlength/1000);
            set(gca,'XLim',xscale);
            xlabel('time (s)');ylabel('module length (\mum)')
        case 6
            subplot(plotNum,1,subplotCount)
            plot(dynamicPlot.arrays.time,dynamicPlot.arrays.polyrate);
            set(gca,'XLim',xscale);
            xlabel('time (s)');ylabel('polymerization rate (nm/s)')
        case 7
%             subplot(plotNum-subrow,subcol,1:subcol:(plotNum-subrow)*subcol);
%             plot(dynamicPlot.arrays.cellpos(:,1)/1000,dynamicPlot.arrays.cellpos(:,2)/1000);hold on;
%             plot(dynamicPlot.arrays.cellpos(end,1)/1000,dynamicPlot.arrays.cellpos(end,2)/1000,'ko','MarkerSize',14);hold off;
%             xlabel('x-position (\mum)');ylabel('y-position (\mum)')
%             axis equal;axis([-10 10 -10 10])
            subplot(plotNum,1,subplotCount)
            wts = ones(20,1);wts = wts/sum(wts);
            yy = conv(dynamicPlot.arrays.cellspeed,wts,'same');
            plot(dynamicPlot.arrays.time,yy);
            set(gca,'XLim',xscale)
            xlabel('time (s)');ylabel('cell speed (nm/s)');
    end
end
pause(0)
end
