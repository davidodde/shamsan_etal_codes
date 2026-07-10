%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%3D Tumor Particle Model(TPM) with Immune Response V 1p5_1p8
%Update 2019/09/11
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% This code can simulate any number of cells within any time period using a
% Brownian Dynamics approach. Proliferation and Growth rates are set as
% input into the model, and their distribution can also be accounted for.
% Other factors dictate the rigidity of the cells upon contact. Cells are
% chosen at random to move, grow&divide, and the process is sampled every 5
% minutes. To ensure homogeneity in initial conditions, please consider
% using more than a single cell (and a cubed number) for starter. The code
% does not incorporate progenitor and stem like glioma cells for the time
% being. Upon division, a small "gene noise" alters the motility
% coefficient of both mother and daughter cells. Growth is in a spherical
% fashion with constant volume addition. Movement maps a 3D random walker
% in space. No ECM component (directional guidance) is added to the model
% at this poin. 
% Make sure your tau<sample rate, and tau itself is small, such that
% overjump
% (sqrt(MSD)<~2r*Prob(normall.distribution.number.generator~3.for.safety))
% or in a more acurate sense, a plausible movement (growth or diffusion)
% step should less than the diameter of the Brownian Particle
% Once cancer cell apoptoses it cannot cause exhaustion (no IS)
% once Tcell exhausts it can move but no IS or Growth
% multiple Tcells can be attached to A cancer cell 5max
% Cancer cell WILL die after 5 and Tcell WILL exhaust after 20 contacts
% this death could be sooner given the degree to which cancer is tired!

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


%%%   Initialization 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%   Shuffling the machine random number generator to ensure stochasticity

trial=12;
cc=clock;
kk=sum([cc(2),cc(3),cc(4),cc(5)])*100*(cc(6))*trial^2;
while kk>(2^32)
    kk=ceil(kk/100);
end
rng(kk,'twister')


%%%   Initialize General Parameters
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Define number of cells at start
init_cells=27; %should be a cubed number

%Define number of immune Tcells at start
init_tcells=8; %should be a cubed number

%Define seading proximity
close=3; %what is the centroid to centroid distance/cell radius
%-2close:close:2.25close (how packed cells start in simulation)
%this should be checked as well

%Define Cell Radius (um)
r=10;

%Define TCell Radius (um)
rt=3;

%Define Diffusion Coefficient
D=0.7; %um^2/min

%Define Tcell iffusion Coefficient
Dt=5; %um^2/min   20

%Define cell proliferation
p=2; %[day] doubling time (in numbers) assuming exponential growth
%for a cell to grow v um^3 in volume
% ln(2)/growthrate = doublingtime

%Define cell proliferation
pt=1; %[day] doubling time (in numbers) assuming exponential growth
%pt=0.25

%Define volume growwth rate
V_grow_orig=(log(2)/(p*24*60))*(4/3*pi*r^3); % 1/min * um^3
%log(2) appears here if you assume an exponential cell culture growth model

%Define volume growwth rate of Tcell
V_growt_orig=(log(2)/(pt*24*60))*(4/3*pi*rt^3); % 1/min * um^3

%Define Relaxation factor
%relax=1 must double volume; relax 0.98 means can reach 0.95 of former volume and then double 
relax=0.999999;

%Define Gene expression noise 
%Mother and Daughter cell will both have a +/- 5% change in their Motility
%value, as this is passed down from mother to daughter. Constant with time.
genoise=0.005;

%Define Rigidity
%1 no overlap allowed 0 full overlap (Drasdo; Hohme Phys. Biol. 2005)
rigid=1;

%Define discrete timestep (min)
tau=100; %One time interval incremented after a certain number of time-steps

%Define Samplling Rate
tsamp=100; %[min] 
%Must Satisfy  intrvl>(tau/init_cells) else code crashes

%Define Desired Simulation Time
%%%%%
maxtime=16*24*60; %in day*(hr*min)
maxtimedec=maxtime;
%Change a floating value to strings and create Text out of number
if rem(maxtimedec,1)~=0;  
    maxtimedec=num2str(maxtimedec);
     maxtimedec = strrep(maxtimedec, '.', 'pt');
 else maxtimedec=num2str(maxtimedec);
end
%%%%%

%Define How many times the code loops
t=1; %iterations

%Define Saving iteration period
savept=1000; %will save every 10000 iterations
%if RAM memory issues occur, increase this value


%Define parameters to save and sample time
tsave=0; %save the time for simulation NOT the general time
timefix=1; %used for sampling and counting how many times the tsamp is reached
timefixsave=0; %saves this value

%Define Inhibition Counters
collisions=0; %inhibition of movement caused by migration
volcollisions=0; %if caused by growth and not migration
divcollisions=0; %if caused by division

%Define how many cells will be simulation cut-off limit
maxcells=10000;

%Define cell counter. Will increase through iterations
num_cells=init_cells;
num_tcells=init_tcells;
num_cells_previous=num_cells;
num_tcells_previous=num_tcells;
%required for later checking to see if a new
%cell is to be created or not.

%How many times do you want the code to check if overlap can be avoided?
trytimes=5;

%%%%%  Immune Cancer Cell Interactio Parameters
cd=10; %contact time in min 9 before immunological synapse is broken
mk=20; %maximum number of kill-hits a tcell can impact before exhaustion
%once exhausted, it will not grow, but just move around. it will not die
%either. How to model death? Once exhausted, dead after 1 day post
%exhaustion?
mt=10; %max num of hits cancer cell can take before apoptosing
%killing rate will be extracted from the model rather than input
icontact=[]; %matrix indicating which immune cells have an active IS
%this later helps to have the icells "piggy back" on the cancer cell
isrigliml=0.98; %Into which % of R cancer cell not even an IS can be formed
isriglimu=1.02; %upper limit within which we assume IS is created (ratio r+rt)
itoc=1.5; %Immune to Cancer cell proximity of creation! (ratio r+rt)
itocpig=1.001 ; %Immune to Cancer cell proximity of piggyback! (ratio r+rt)
incch=2; %increased chance of killing as a result of cooperativity
mtclc=5; %max number of Tcells allowed to be in IS with ONE cancer cell
kps=0.5; %killing probability success if Pexhaistion*Pkill>kps
%Pexhaustion=1.6321(1-exp((attacks-mk)/mk))
%Pkill=exp(0.6321*(cancercontacted-mt))
iamexhausted=0; %for the fun of it
iamdead=0; %if cancer cells is dying or not...

totapoptosecell=0;
totapoptosetcell=0;

%IMPORTANT This model does not take into account recruting of Tcell.
%Assumes they are present in the tumor and once divide, maintain their
%ability to bind to the MHC-I present on the cancer cell towards which they
%were once primed.


%Overjump error
% Cells could overjump but not overlap if D is high that within tau, a cell
% steps out of another neighboring cell's radius D*tau>(r^2)/(9*2)      9 is
% from assuming 3 standard deviation could occur and
% sqrt(MSD)/r=move=3*sqrtt(2dDtau)/r >1 is error and d=1 in 1 dimension
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%% Initialize Cell Parameters
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%% Start create seeding initial locations
cellnumb=1;
num=num_cells^(1/3);

x=(-floor(num/2)*close*r):(close*r):(close*ceil(num/2)*r);  %cells 22 microns apart on a 2D surface
[X,Y,Z]=meshgrid(x);


       while cellnumb < num_cells 
    for i=1:num
        for j=1:num
           for k=1:num
            
        init(cellnumb).loc(1,1)= X(i,j,k);
        init(cellnumb).loc(2,1)= Y(i,j,k);
        init(cellnumb).loc(3,1)= Z(i,j,k); %2r and not r later for volume measurements
       %%% %cell(cellnumb).vol(1,1)=(4/3)*pi*(r^3); %keep track of the volume
        
        cellnumb=cellnumb+1;
        
           end
       end
    end
       end

clear X Y Z i j k cellnumb x dim num
%%% End create seeding initial locations

%%% Start create gamma input motility distribution
MeanPar=D;
ShapePar=0.025; %shape/scale for mean=1 was found to be 0.025 n FindingInput Dist nRas PDGF...
%could be set in according to CMS output distribution
ScalePar=MeanPar/ShapePar;
ic=init_cells; n=1;
% YY = gamrnd(ShapePar,ScalePar,[m,n]); 
%if gamma input is actually desired
YY=D.*ones(ic,n);
YYt=Dt.*ones(init_tcells,n);
%no gamma input for gene noise check
%%% End create gamma input motility distribution

%%% Start Creating Cells
for i=1:num_cells   

    %cell is that which is overwritten
    cell(i).centroid(:,1)=init(i).loc(:,1); %centroid of a cell [um]
    cell(i).birthloc(:,1)=init(i).loc(:,1); %location of birth
    cell(i).birthtime(1,1)=0;  %[min]       %time of cell birth
    cell(i).r(1,1)=r+r.*(2^(1/3)-1).*rand; %radius according to volume
    cell(i).vol(1,1)=4/3*pi*cell(i).r(1,1).^3; %a cell given Volume 0 or 2*Volume0
    %tot.vol/number*One.vol is indicating if proliferation was jammed
    cell(i).voldist=1; %(randg).^(0.01); %Proliferation distribution input if wanteed: Gamma Distribution with shape and scale 1
    cell(i).ddist(1,1)=YY(i,1); %Motility input distribution D (No input Gamma Here)
    cell(i).contact(1,1)=0; %number of times the cacer cell was touched by immune cell
    cell(i).contactnow(1,1)=0; %how many Tcells in contact with cancer cell now
    cell(i).contactr=[0;0;0]; %location at which an immune cell contact was made
    cell(i).contactt(1,1)=0; %time at which a contact from an immune cell is made to cell
    cell(i).apoptose=0; %apoptosis marker for cancer cell
    
    %cellz are saved every samplilng interval
    cellz(i).centroid(:,1)=init(i).loc(:,1); 
    cellz(i).birthloc(:,1)=init(i).loc(:,1); 
    cellz(i).birthtime(1,1)=0;          
    cellz(i).vol(1,1)=cell(i).vol(1,1);
    cellz(i).voldist=cell(i).voldist; 
    cellz(i).ddist(1,1)=cell(i).ddist(1,1); 
    cellz(i).r(1,1)=cell(i).r(1,1);
    cellz(i).time(1,1)=0;
    cellz(i).parent(1,1)=i; 
    %to follow progeny. myself, my father, my father's father, etc...
    cellz(i).contact(1,1)=cell(i).contact(1,1); 
    cellz(i).contactr=cell(i).contactr; 
    cellz(i).contactt(1,1)=cell(i).contactt(1,1); 
    cellz(i).apoptose=0;
    cellz(i).apoptoset=0;
    cellz(i).apoptoser=[0;0;0];
    
end


% since cell writes back and forth, two columns are needed
    for j=1:num_cells
    cell(j).centroid(:,2)=cell(j).centroid(:,2-1);
    cell(j).r(1,2)=cell(j).r(1,2-1);
    cell(j).vol(1,2)=cell(j).vol(1,2-1);
    end  
    % due to this choice of time sampling, there is no need to inform
    % Matlab that, if cell i moved, then all the Other j~=i cells did not
    % move. That should have been updated, but now, if a value is not
    % updated, it is assumed that it has not changed.


%%% Start initializing immune cells
for i=1:num_tcells   

    vect=2*rand(1,3)-[1,1,1]; %Random values between -1 and 1 
    unitvect=(vect./sqrt(sum(vect.^2)))';
    rcc=floor((rand).*num_cells) +1; %random cancer cell around which immune cell is
    %cell is that which is overwritten
    icell(i).centroid(:,1)=init(rcc).loc(:,1) + unitvect(:,1).*(itoc*(r+rt)); %centroid of immune cell
    %is 2 * (r+rt ) away from  a random direction of a cancer cell chosen by random[um]
    icell(i).birthloc(:,1)=init(rcc).loc(:,1) + unitvect(:,1).*(itoc*(r+rt)); %location of entry of immune cell to tumor
    icell(i).birthtime(1,1)=0;  %[min]       %time of cell birth
    icell(i).r(1,1)=rt+rt.*(2^(1/3)-1).*rand; %radius according to volume
    icell(i).vol(1,1)=4/3*pi*icell(i).r(1,1).^3; %a cell given Volume 0 or 2*Volume0
    %tot.vol/number*One.vol is indicating if proliferation was jammed
    icell(i).voldist=1; %(randg).^(0.01); %Proliferation distribution input if wanteed: Gamma Distribution with shape and scale 1
    icell(i).ddist(1,1)=YYt(i,1); %Motility input distribution D (No input Gamma Here)
    icell(i).exhaust(1,1)=0; %number of times immune cell touches cancer cell (exhaust)
    icell(i).exhaustr=[0;0;0]; %location at which an immune cell contact was made
    icell(i).exhaustt(1,1)=0; %time at which a contact from an immune cell is made to cell
    icell(i).apoptose=0; %is tcell driven to apoptoses?
    icell(i).attack=0; %how many attacks has the tcell done?
    icell(i).is=0; %is the tcell in Immunological Synapse with any cancer cell?
    icell(i).isid=0; %to which cancer cell is bound?
    icell(i).istime=0; %when was the immunological synapse knitted?
    
    %cellz are saved every samplilng interval
    icellz(i).centroid(:,1)=init(rcc).loc(:,1) + unitvect(:,1).*(itoc*(r+rt)); 
    icellz(i).birthloc(:,1)=init(rcc).loc(:,1) + unitvect(:,1).*(itoc*(r+rt)); 
    icellz(i).birthtime(1,1)=0;          
    icellz(i).vol(1,1)=icell(i).vol(1,1);
    icellz(i).voldist=icell(i).voldist; 
    icellz(i).ddist(1,1)=icell(i).ddist(1,1); 
    icellz(i).r(1,1)=icell(i).r(1,1);
    icellz(i).time(1,1)=0;
    icellz(i).parent(1,1)=i; 
    %to follow progeny. myself, my father, my father's father, etc...
    icellz(i).exhaust(1,1)=icell(i).exhaust(1,1); 
    icellz(i).exhaustr=icell(i).exhaustr; 
    icellz(i).exhaustt(1,1)=icell(i).exhaustt(1,1);
    icellz(i).apoptose=0; %is tcell driven to apoptoses?
    icellz(i).attack=0; %how many attacks has the tcell done?
    icellz(i).is=0;
    icellz(i).isid=zeros(1,mk+1); %to which cancer cell is bound? %longer array to store memory
    icellz(i).istime=zeros(1,mk+1); %when was the immunological synapse knitted?
    icellz(i).apoptose=0;
    icellz(i).apoptoset=0;
    icellz(i).apoptoser=[0;0;0];
    
end

% since cell writes back and forth, two columns are needed for immune cells
    for j=1:num_tcells
    icell(j).centroid(:,2)=icell(j).centroid(:,2-1);
    icell(j).r(1,2)=icell(j).r(1,2-1);
    icell(j).vol(1,2)=icell(j).vol(1,2-1);
    end    


clear  ic n asynch YY init YYt 
%%% End Create Cells and End Create immune cells

%%% End Initialize Cell Parameters
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%



%%% Start initialization for time loop
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

time(1,1)=0;
% At every iteration, a random cancer cell and a rancom immune cell are
% chosen; threfore, whichever number is higher will be the denominator of
% the dt=tau/max(num_cells || num_tcells)
% dt=tau/num_cells; %Eq 4 Chapter 2 Klank Dissertation 
% dt=tau/max(num_cells,num_tcells);
dt=tau/(num_cells+num_tcells);
time(2,1)=time(2-1,1)+dt;

numcellcount=[0,0,0,0,0,0,0,0];
numcellcount(1,1)=time(1,1); %keep track of time
numcellcount(1,2)=init_cells; %keep track of cell number (Discrete Volume)
for i=1:num_cells
    volsum(i,1)=cell(i).vol(1);
end
volsumtot=sum(volsum,1);
numcellcount(1,3)=volsumtot; %keep track of all cell volumes 
numcellcount(1,4)=0; %movement prohibition
numcellcount(1,5)=0; %growth prohibition
numcellcount(1,6)=0; %division prohibition
numcellcount(1,7)=1; %How many times loop was circled?
numcellcount(1,8)=init_tcells; %keep track of immune cell number

%to check how long the simulation continues
simlength(:,1)=clock;

clear volsum volsumtot

%%% End initialization for time loop
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%% Loop checkers
kk=0; %cell growth counter V_New<2VolCell
mm=0; %cell division counter
dd=0; %cell growth inhibited by physical space within growth loop
gg=0; %cell growth permitted within growth loop
yy=0; %cells don't divide given space limitation
oo=0; %cells divide given enough space


%%% Start Time Loop
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Chose random cell, equal probability, among all cells, and move in dt as
% if moving within tau. Do this tau/N_cells within each dt to increment
% actuall time tau minutes. If overlap, cell does not move. Chose another
% cell and grow; if overlap, does not grow, whereas if after growth, volume
% was larger than twice the original volume, cell will attempt to divide
% unless overlapped (and tries 5 more times, just like diffusion, to rotate
% and find space). Otherwise, division is inhibited. Loop repeats.

% While -> Diffusion -> Growth (Division) -> Repeat
    
while (time(2,1)<maxtime)  && (num_cells<maxcells)   &&  (totapoptosecell<num_cells)  &&  (totapoptosetcell<num_tcells) %the code itself
t=t+1;


    %Time is checked and advanced from iteration to the next
    % dt=tau/num_cells; %Eq 4 Chapter 2 Klank Dissertation 
    %dt=tau/max(num_cells,num_tcells); %(tau was 1Minute though)
    %%%   dt=tau/(num_cells+num_tcells-totapoptosecell-totapoptosetcell);
    dt=tau/(num_cells-totapoptosecell);
    
    
    time(2,1)=time(2-1,1)+dt; %elapsed time (min)
    %you need to tell it that 1 is the Older time now
    %otherwise time will be repeated at the same hour in perpetuity 
    time(1,1)=time(2,1);

 

    %%%%%%%%%%%%%%%%%%%%%%%%%       Diffusion     %%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    %This, first and foremost,allows the immune cells to piggy back behind
    %cancer cells. To do so, it has to find which immune cells are in an
    %immunological synapse, and have they extended the IS time or not.
    %{
    if numel(icontact)==1 && icontact(1,1)==0
        icontact=[]; %otherwise, Matlab fills up [] arrays with 0 every time it encounters them
    end
     %all the Tcells currently having an IS
    if ~isempty(icontact) %~isempty(iscells) %&& icontact(1,1)~=0
    countbreak=0; %count how many IS broken
    iscells=numel(icontact);
    for identity=1:iscells

         k1=icontact(identity); %what is the id of the Tcell in IS?
         k2=icell(k1).isid; %what is the cancer cell in IS with this Tcell?
             vect=2*rand(1,3)-[1,1,1]; %Random values between -1 and 1 
             unitvect=(vect./sqrt(sum(vect.^2)))';
             rcc=k2; %the cancer cell with which IS is engaged
             %immune cell will piggy back behind cancer cell while in IS
             icell(k1).centroid(:,1)=cell(rcc).centroid(:,2) + unitvect(:,1).*(itocpig*(r+rt)); %centroid of immune cell
             icell(k1).centroid(:,2)=cell(rcc).centroid(:,2) + unitvect(:,1).*(itocpig*(r+rt)); %centroid of immune cell
          
         timecheck=((time(2,1)-icell(k1).istime)./cd);  %cannot sustain IS longer than the maximum allowed time  
         if timecheck>=1
             countbreak=countbreak+1;
             icell(k1).is=0; %IS is broken
             icell(k1).isid=0; 
             icell(k1).istime=0;
             broken(countbreak,1)=k1; %the Tcell which broke off the IS
         end
    
    end
             %to break off the IS restrictions of the model
             oldicontact=icontact;
             icontact=setdiff(oldicontact,broken);
    
    
    clear iscells countbreak k1 k2 identity rcc timecheck oldicontact   
    
    end
    %}
    countbreak=0; %count how many IS broken
    for ii2=1:num_tcells
        if icell(ii2).is==1
            countbreak=countbreak+1;
            icontact(countbreak,1)=ii2;
        end
    end
    countbreak=0;
    %check to see if rotation is allowed on a cell while IS is engaged.
    %will the cancer cell come back if Tcell piggybacking on it cannot
    %rotate? Unlikely two unfavorable instances happen.....
    
    for ii2=1:num_tcells

           k1=icell(ii2).is; %what is the id of the Tcell in IS?
           k2=icell(ii2).isid; %what is the cancer cell in IS with this Tcell?
           %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
           if k1==1  %is the tcell IS or not
           
                     %%%%%%%%%  Check to see if time is up for breaking up the IS
          %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
             timecheck=((time(2,1)-icell(ii2).istime)./cd);  %cannot sustain IS longer than the maximum allowed time  
             if timecheck>=1
             countbreak=countbreak+1;
             icell(ii2).is=0; %IS is broken
             thiscell=icell(ii2).isid;
             cell(thiscell).contactnow=cell(thiscell).contactnow-1; %one contact from that already multiply contacted Tcell is lost
             icell(ii2).isid=0; 
             icell(ii2).istime=0;
             
             if icell(ii2).attack>=mk  %MAYBE THIS SHOULD BE >=mk... since I have mk+1 for max contacts
                   icell(ii2).exhaust=1;
                   icell(ii2).r(1,1)=0.001; %once exhuased (apoptosed) Tcell will be ClEEAREED away
                   icell(ii2).r(1,2)=0.001;
                   icell(ii2).apoptose=1; %now we assume Tcell will apoptose once exhausted
                   icell(ii2).exhaustt=time(2,1);
                   icell(ii2).exhaustr=icell(ii2).centroid(:,2);
                   icellz(ii2).exhaust=1;
                   icellz(ii2).exhaustt=time(2,1);
                   icellz(ii2).exhaustr=icellz(ii2).centroid(:,2);
                   icellz(ii2).apoptoset=time(2,1);
                   icellz(ii2).apoptoser=icellz(ii2).centroid(:,2);
             end
             
             broken(countbreak,1)=ii2; %the Tcell which broke off the IS
             elseif timecheck<1
                    broken=[];
             end
             
          
           %%%%%%%%%%%%%%%%%%%%%%%   Else, see if it is synapsed or not
           %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%5

           %%%%%%%%%%%%%%%%%%%%   Checking for SYnapse   %%%%%%%%%%%%%%%%
           %%%%%%%%%%%%%  Piggy back   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
           
               
             vect=2*rand(1,3)-[1,1,1]; %Random values between -1 and 1 
             unitvect=(vect./sqrt(sum(vect.^2)))';
             rcc=k2; %the cancer cell with which IS is engaged
             %immune cell will piggy back behind cancer cell while in IS
             icell(ii2).centroid(:,1)=cell(rcc).centroid(:,2) + unitvect(:,1).*(itocpig*(cell(rcc).r(1,2)+icell(ii2).r(1,2))); %centroid of immune cell
             icell(ii2).centroid(:,2)=cell(rcc).centroid(:,2) + unitvect(:,1).*(itocpig*(cell(rcc).r(1,2)+icell(ii2).r(1,2))); %centroid of immune cell
             
             %%%we should check to make sure there is no overlap either.
             %%%This section does not require for the creation of IS
             
             
             
             %%%%%%%%5   Check for Tcell rotation overlap   %%%%%%%%%%%%%%%%%%%%%%%%%%
clear test ttest
ii=ii2; %search is conducted for THIS immune cell
    j=0;
    while j < num_cells
            j=j+1;
         test(j)=(  abs(  sqrt(   (cell(j).centroid(1,2)-icell(ii).centroid(1,2)).^2   +   (cell(j).centroid(2,2)-icell(ii).centroid(2,2)).^2    +    (cell(j).centroid(3,2)-icell(ii).centroid(3,2)).^2    )   )  /   (rigid*( icell(ii).r(1,2) + cell(j).r(1,2) ))    <  1  );%  &&  (j~=i));

    end
    
    j=0;
    while j < num_tcells
            j=j+1;
         ttest(j)=(  (abs(  sqrt(   (icell(j).centroid(1,2)-icell(ii).centroid(1,2)).^2   +   (icell(j).centroid(2,2)-icell(ii).centroid(2,2)).^2    +    (icell(j).centroid(3,2)-icell(ii).centroid(3,2)).^2    )   )  /   (rigid*( icell(ii).r(1,2) + icell(j).r(1,2) ))    <  1  )  &&  (j~=ii));

    end
    
    num=find(test==1); %finds potential locations of overlap (which j it was)
    tnum=find(ttest==1);
    dist0n=zeros(size(num)); %making space for normalized values
    tdist0n=zeros(size(tnum));

    k=0; %cancer immune 
    for j=num
            k=k+1; %checks for possible overlap conditions that might exist
         dist0n(k)=sqrt(   (icell(ii).centroid(1,2)-cell(j).centroid(1,2))^2 + (icell(ii).centroid(2,2)-cell(j).centroid(2,2))^2  + (icell(ii).centroid(3,2)-cell(j).centroid(3,2))^2   )/ (rigid*( icell(ii).r(1,2) + cell(j).r(1,2)) );

    end 
    k=0; %immune immune 
    for j=tnum
            k=k+1; %checks for possible overlap conditions that might exist
         tdist0n(k)=sqrt(   (icell(ii).centroid(1,2)-icell(j).centroid(1,2))^2 + (icell(ii).centroid(2,2)-icell(j).centroid(2,2))^2  + (icell(ii).centroid(3,2)-icell(j).centroid(3,2))^2   )/ (rigid*( icell(ii).r(1,2) + icell(j).r(1,2)) );

    end 
    
    %Checking for overlap
    trytimes=0;
    while sum( dist0n < 1 )>=1 || sum( tdist0n < 1 )>=1 %cancer cancer or immune cancer overlap      
        trytimes=trytimes+1;  %on pg 92 of Klank dissertation, this was 100 times! why 5 here?
        if trytimes>5 %25 each combination of two 5x5=25
            %if there is overlap, will try trytimes to find new location 
            %will enter through this IF when overlap is inevitable 
            if sum( dist0n < 1 )>=1 %because immune cancer movement might overlap
%             cell(i).centroid(:,2)=cell(i).centroid(:,1);
            icell(ii).centroid(:,2)=icell(ii).centroid(:,1); %the immune cell will not rotate
            end
            if sum( tdist0n < 1 )>=1 %but cancer cancer not overlap . So we must distinguish between these two
            icell(ii).centroid(:,2)=icell(ii).centroid(:,1);
            end
            collisions=collisions+1;
            break
        end
        
        %rotate again
             vect=2*rand(1,3)-[1,1,1]; %Random values between -1 and 1 
             unitvect=(vect./sqrt(sum(vect.^2)))';
             %rcc=k2; %the cancer cell with which IS is engaged
             %immune cell will piggy back behind cancer cell while in IS
             icell(ii2).centroid(:,1)=cell(rcc).centroid(:,2) + unitvect(:,1).*(itocpig*(cell(rcc).r(1,2)+icell(ii2).r(1,2))); %centroid of immune cell
             icell(ii2).centroid(:,2)=cell(rcc).centroid(:,2) + unitvect(:,1).*(itocpig*(cell(rcc).r(1,2)+icell(ii2).r(1,2))); %centroid of immune cell
             
             
             clear test ttest

    j=0;
    while j < num_cells
            j=j+1;
         test(j)=(  abs(  sqrt(   (cell(j).centroid(1,2)-icell(ii).centroid(1,2)).^2   +   (cell(j).centroid(2,2)-icell(ii).centroid(2,2)).^2    +    (cell(j).centroid(3,2)-icell(ii).centroid(3,2)).^2    )   )  /   (rigid*( icell(ii).r(1,2) + cell(j).r(1,2) ))    <  1  );%  &&  (j~=i));

    end
    
    j=0;
    while j < num_tcells
            j=j+1;
         ttest(j)=(  (abs(  sqrt(   (icell(j).centroid(1,2)-icell(ii).centroid(1,2)).^2   +   (icell(j).centroid(2,2)-icell(ii).centroid(2,2)).^2    +    (icell(j).centroid(3,2)-icell(ii).centroid(3,2)).^2    )   )  /   (rigid*( icell(ii).r(1,2) + icell(j).r(1,2) ))    <  1  )  &&  (j~=ii));

    end
    
    num=find(test==1); %finds potential locations of overlap (which j it was)
    tnum=find(ttest==1);
    dist0n=zeros(size(num)); %making space for normalized values
    tdist0n=zeros(size(tnum));

    k=0; %cancer immune 
    for j=num
            k=k+1; %checks for possible overlap conditions that might exist
         dist0n(k)=sqrt(   (icell(ii).centroid(1,2)-cell(j).centroid(1,2))^2 + (icell(ii).centroid(2,2)-cell(j).centroid(2,2))^2  + (icell(ii).centroid(3,2)-cell(j).centroid(3,2))^2   )/ (rigid*( icell(ii).r(1,2) + cell(j).r(1,2)) );

    end 
    k=0; %immune immune 
    for j=tnum
            k=k+1; %checks for possible overlap conditions that might exist
         tdist0n(k)=sqrt(   (icell(ii).centroid(1,2)-icell(j).centroid(1,2))^2 + (icell(ii).centroid(2,2)-icell(j).centroid(2,2))^2  + (icell(ii).centroid(3,2)-icell(j).centroid(3,2))^2   )/ (rigid*( icell(ii).r(1,2) + icell(j).r(1,2)) );

    end 

        
    end
    
    %%%%%%%%%%% If it could not rotate, it would stay where it is  %%%%%%%
   

           end %it will check for piggyback and if IS has to be broken down only if, among all the Tcell, that Tcell was already synapsed
           
    end
    
             %to break off the IS restrictions of the model
             if ~isempty(icontact)
             oldicontact=icontact;
             icontact=setdiff(oldicontact,broken);
             end
    
    
    clear iscells countbreak k1 k2 identity rcc timecheck oldicontact   
    
    
    
    cellapoptose=1;
    loopcounter=0;
    
    while cellapoptose==1  %avoide moving cells which are dead. They will not be cleared (will remain in the stroma as occupying debris)
        loopcounter=loopcounter+1;
        if loopcounter>(num_cells^2)
            allcellsaredead=1;
            break
        end
  
    %Select a cell from a uniform probability pool
    i=round(rand(1,1)*(num_cells-1))+1; 
    cellapoptose=cell(i).apoptose;
    end
    
    cellapoptose=1; cellisyn=0;
    loopcounter=0;
    
    while cellapoptose==1 && cellisyn==0 %immune cell can move if exhausted but not proliferate
        loopcounter=loopcounter+1;
        if loopcounter>(num_tcells^2)
            alltcellsaredead=1;
            break
        end
        % But we changed it to This: Immune cell, once exhausted, will DIE,
        % so no proliferation or migration
    %Select a Tcell from a uniform probability pool
    ii=round(rand(1,1)*(num_tcells-1))+1; 
    cellapoptose=icell(ii).apoptose;
    cellisyn=icell(ii).is; %if it is synapsed, it will no longer diffuse, but only piggy back
    %in Castle et al. 2013, a Uniform Distribution is justified
    end
    
% %     %The Mean Squared Displacement of a cell is chosen from its motility
% %     %distribution, and an xyz step created from a normal (Gaussian) pool
% %     if num_cells>num_tcells
% %     MSD=2*tau*cell(i).ddist(1,1); %
% %     MSDt=2*tau*icell(ii).ddist(1,1)*(num_tcells/num_cells); %
% %     elseif num_cells<=num_tcells
% %     MSD=2*tau*cell(i).ddist(1,1)*(num_cells/num_tcells); %
% %     MSDt=2*tau*icell(ii).ddist(1,1); %    
% %     end %the same argument applies to growth
    
    MSD=2*tau*cell(i).ddist(1,1); %
    MSDt=2*tau*icell(ii).ddist(1,1); %
    
    %The ratio of num_cells over num)tcells determines if you are allowing
    %to take each species take more steps than necessary or not. Since at
    %each diffusion step, each of the immune and cancer species are given
    %to have an equal probability of moving (one immune and one cancer moving simultaneously), 
    %you should either have them take shorter time-steps or smaller
    %distance-steps within the same "tau" period so as not to overdo the
    %first-to-last scan of cells in each species. 
    xyz_step=sqrt(MSD).*randn(1,3); %mean of ddist is D
    xyz_tstep=sqrt(MSDt).*randn(1,3); 
    
    %Cell position is updated
    cell(i).centroid(1,2)=cell(i).centroid(1,1)+xyz_step(1,1); %2-1
    cell(i).centroid(2,2)=cell(i).centroid(2,1)+xyz_step(1,2);
    cell(i).centroid(3,2)=cell(i).centroid(3,1)+xyz_step(1,3); %cell(i).centroid(3,2-1)
    %TCell position is updated
    icell(ii).centroid(1,2)=icell(ii).centroid(1,1)+xyz_tstep(1,1); %2-1
    icell(ii).centroid(2,2)=icell(ii).centroid(2,1)+xyz_tstep(1,2);
    icell(ii).centroid(3,2)=icell(ii).centroid(3,1)+xyz_tstep(1,3); %cell(i).centroid(3,2-1)
    %Boundary imposed: Tcell cannot escape the tumor edge (due to
    %vasculature and chemotactic gradients) but allowed to rummage through.
    %but direction of escape won't be checked. Just that Rtcell within Rmax
    %of a tumor cell within the whole tumor
    
    %%%%%%%%%  Imposing Tumor Boundary || Chemotactic Gradient
    clear maxr radii ee tradius
    radii=zeros(1,1);
    for ee=1:num_cells
        radii(ee,1)= abs(sqrt(( cell(i).centroid(1,1).^2 + cell(i).centroid(2,1).^2 + cell(i).centroid(3,1).^2 )));
    end
    maxr=max(radii);
    tradius=abs(sqrt(( icell(ii).centroid(1,2).^2 + icell(ii).centroid(2,2).^2 + icell(ii).centroid(3,2).^2 ))); 
    
    boundcheck=0;
        while boundcheck<100
        boundcheck=boundcheck+1;
        if  tradius> maxr
           xyz_tstep=sqrt(MSDt).*randn(1,3); 
           icell(ii).centroid(1,2)=icell(ii).centroid(1,1)+xyz_tstep(1,1); %2-1
           icell(ii).centroid(2,2)=icell(ii).centroid(2,1)+xyz_tstep(1,2);
           icell(ii).centroid(3,2)=icell(ii).centroid(3,1)+xyz_tstep(1,3); %cell(i).centroid(3,2-1)
           
           clear maxr radii ee tradius
           radii=zeros(1,1);
           for ee=1:num_cells
                    radii(ee,1)= abs(sqrt(( cell(i).centroid(1,1).^2 + cell(i).centroid(2,1).^2 + cell(i).centroid(3,1).^2 )));
           end
           maxr=max(radii);
           tradius=abs(sqrt(( icell(ii).centroid(1,2).^2 + icell(ii).centroid(2,2).^2 + icell(ii).centroid(3,2).^2 ))); 
           
        elseif  tradius< maxr
            clear maxr radii ee tradius
            break
        end
        
        end
     %%%%%%%  END of tumor boundary imposition  %%%%%%%%
    
    %%%%%%%%%%%%%%%%%%%%%%FIRTS, check for Tcell-Tcell or Cell-Cell %%%%
    %%% Tcell-Cancer Cell OVerlpa (IS) is the next step)%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%Overlpa%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    %Check for overlap
    clear test ttest 
    %%%%********************************
    
    j=0;
    while j < num_cells
            j=j+1;
         test(j)=((  abs(  sqrt(   (cell(j).centroid(1,2)-cell(i).centroid(1,2)).^2   +   (cell(j).centroid(2,2)-cell(i).centroid(2,2)).^2    +    (cell(j).centroid(3,2)-cell(i).centroid(3,2)).^2    )   )  /   (rigid*( cell(i).r(1,2) + cell(j).r(1,2) ))    <  1  )  &&  (j~=i));
         %with the new volume growth (no SPHERES), (2*(2^(1/3)))*r is the
         %maximal centroid to centroid distance within which overlap
         %happens. rigid is a measure for rigidity, varying from [0,1], with 0 allowing for full overlap and 1 denying anything 
         %This ratio is normalized to the sum of the radii of both cells,
         %beacuse radii of cells are not necessarily equal in this code.

    end
        
    j=0;
    while j < num_tcells  %check for tcell tcell contact inhibition of locomotion
                j=j+1;
        ttest(j)=((  abs(  sqrt(   (icell(j).centroid(1,2)-icell(ii).centroid(1,2)).^2   +   (icell(j).centroid(2,2)-icell(ii).centroid(2,2)).^2    +    (icell(j).centroid(3,2)-icell(ii).centroid(3,2)).^2    )   )  /   (rigid*( icell(ii).r(1,2) + icell(j).r(1,2) ))    <  1  )  &&  (j~=ii));
        
    end
    
        
    clear tnum num dist0n tdist0n dist1 dist2 dist3 dist4
    num=find(test==1); %finds potential locations of overlap (which j it was)
    tnum=find(ttest==1);
    %"find" function returns columnwise locations such as element2x2 being5
    %numofRow/numofColumn=size(X)
    %zeros created with the exact shape and size of "num"

    dist0n=zeros(size(num)); %making space for normalized values
    tdist0n=zeros(size(tnum));

    k=0; %cancer cancer
    for j=num
            k=k+1; %checks for possible overlap conditions that might exist
         dist0n(k)=sqrt(   (cell(i).centroid(1,2)-cell(j).centroid(1,2))^2 + (cell(i).centroid(2,2)-cell(j).centroid(2,2))^2  + (cell(i).centroid(3,2)-cell(j).centroid(3,2))^2   )/ (rigid*( cell(i).r(1,2) + cell(j).r(1,2)) );

    end 
    
    k=0; %immune immune
    for j=tnum
            k=k+1; %checks for possible overlap conditions that might exist
         tdist0n(k)=sqrt(   (icell(ii).centroid(1,2)-icell(j).centroid(1,2))^2 + (icell(ii).centroid(2,2)-icell(j).centroid(2,2))^2  + (icell(ii).centroid(3,2)-icell(j).centroid(3,2))^2   )/ (rigid*( icell(ii).r(1,2) + icell(j).r(1,2)) );

    end 

    %Checking for overlap
    trytimes=0;
    while sum( dist0n < 1 )>=1 || sum( tdist0n < 1 )>=1 %cancer cancer or immune cancer overlap      
        trytimes=trytimes+1;  %on pg 92 of Klank dissertation, this was 100 times! why 5 here?
        if trytimes>5 %25 each combination of two 5x5=25
            %if there is overlap, will try trytimes to find new location 
            %will enter through this IF when overlap is inevitable 
            if sum( dist0n < 1 )>=1 %because immune cancer movement might overlap
            cell(i).centroid(:,2)=cell(i).centroid(:,1);
            end
            if sum( tdist0n < 1 )>=1 %but cancer cancer not overlap . So we must distinguish between these two
            icell(ii).centroid(:,2)=icell(ii).centroid(:,1);
            end
            collisions=collisions+1;
            break
        end

        %try a new direction and length of moevement
         if sum( dist0n < 1 )>=1
         
% %          if num_cells>num_tcells
% %          MSD=2*tau*cell(i).ddist(1,1); %
% % %          MSDt=2*tau*icell(ii).ddist(1,1)*(num_tcells/num_cells); %
% %          elseif num_cells<=num_tcells
% %          MSD=2*tau*cell(i).ddist(1,1)*(num_cells/num_tcells); %
% % %          MSDt=2*tau*icell(ii).ddist(1,1); %    
% %          end
         
         
         MSD=2*tau*cell(i).ddist(1,1);

         xyz_step=sqrt(MSD).*randn(1,3); %mean of ddist is D
%          xyz_tstep=sqrt(MSDt).*randn(1,3);     
             
% %          MSD=2*tau*cell(i).ddist(1,1); %
% %          xyz_step=sqrt(MSD).*randn(1,3); %mean of ddist is D

         %Cell position is updated
         cell(i).centroid(1,2)=cell(i).centroid(1,1)+xyz_step(1,1); %2-1
         cell(i).centroid(2,2)=cell(i).centroid(2,1)+xyz_step(1,2);
         cell(i).centroid(3,2)=cell(i).centroid(3,1)+xyz_step(1,3); %cell(i).centroid(3,2-1)
         
         %check for overlap (again)
         clear test 
         %%%%********************************
         j=0;
           while j < num_cells
            j=j+1;
              test(j)=((  abs(  sqrt(   (cell(j).centroid(1,2)-cell(i).centroid(1,2)).^2   +   (cell(j).centroid(2,2)-cell(i).centroid(2,2)).^2    +    (cell(j).centroid(3,2)-cell(i).centroid(3,2)).^2    )   )  /   (rigid*( cell(i).r(1,2) + cell(j).r(1,2) ))    <  1  )  &&  (j~=i));

           end

         clear  num  dist0n dist1 dist2 dist3 dist4
         num=find(test==1); %finds potential locations of overlap 
         dist0n=zeros(size(num)); %making space for normalized values

         k=0; %cancer cancer
            for j=num
            k=k+1; %checks for possible overlap conditions that might exist
              dist0n(k)=sqrt(   (cell(i).centroid(1,2)-cell(j).centroid(1,2))^2 + (cell(i).centroid(2,2)-cell(j).centroid(2,2))^2  + (cell(i).centroid(3,2)-cell(j).centroid(3,2))^2   )/ (rigid*( cell(i).r(1,2) + cell(j).r(1,2)) );

            end 
         
         end %for the new movement section of sum( dist0n < 1 )>=1
         
         if sum( tdist0n < 1 )>=1

         
% %          if num_cells>num_tcells
% % %          MSD=2*tau*cell(i).ddist(1,1); %
% %          MSDt=2*tau*icell(ii).ddist(1,1)*(num_tcells/num_cells); %
% %          elseif num_cells<=num_tcells
% % %          MSD=2*tau*cell(i).ddist(1,1)*(num_cells/num_tcells); %
% %          MSDt=2*tau*icell(ii).ddist(1,1); %    
% %          end
         
         MSDt=2*tau*icell(ii).ddist(1,1);
         

%          xyz_step=sqrt(MSD).*randn(1,3); %mean of ddist is D
         xyz_tstep=sqrt(MSDt).*randn(1,3);
             
% %          MSDt=2*tau*icell(ii).ddist(1,1); 
% %          xyz_tstep=sqrt(MSDt).*randn(1,3);

         %TCell position is updated
         icell(ii).centroid(1,2)=icell(ii).centroid(1,1)+xyz_tstep(1,1); %2-1
         icell(ii).centroid(2,2)=icell(ii).centroid(2,1)+xyz_tstep(1,2);
         icell(ii).centroid(3,2)=icell(ii).centroid(3,1)+xyz_tstep(1,3); %cell(i).centroid(3,2-1)
             %%%%%%%%%  Imposing Tumor Boundary || Chemotactic Gradient
    clear maxr radii ee tradius
    radii=zeros(1,1);
    for ee=1:num_cells
        radii(ee,1)= abs(sqrt(( cell(i).centroid(1,1).^2 + cell(i).centroid(2,1).^2 + cell(i).centroid(3,1).^2 )));
    end
    maxr=max(radii);
    tradius=abs(sqrt(( icell(ii).centroid(1,2).^2 + icell(ii).centroid(2,2).^2 + icell(ii).centroid(3,2).^2 ))); 
    
    boundcheck=0;
        while boundcheck<100
        boundcheck=boundcheck+1;
        if  tradius> maxr
           xyz_tstep=sqrt(MSDt).*randn(1,3); 
           icell(ii).centroid(1,2)=icell(ii).centroid(1,1)+xyz_tstep(1,1); %2-1
           icell(ii).centroid(2,2)=icell(ii).centroid(2,1)+xyz_tstep(1,2);
           icell(ii).centroid(3,2)=icell(ii).centroid(3,1)+xyz_tstep(1,3); %cell(i).centroid(3,2-1)
           
           clear maxr radii ee tradius
           radii=zeros(1,1);
           for ee=1:num_cells
                    radii(ee,1)= abs(sqrt(( cell(i).centroid(1,1).^2 + cell(i).centroid(2,1).^2 + cell(i).centroid(3,1).^2 )));
           end
           maxr=max(radii);
           tradius=abs(sqrt(( icell(ii).centroid(1,2).^2 + icell(ii).centroid(2,2).^2 + icell(ii).centroid(3,2).^2 ))); 
           
        elseif  tradius< maxr
            clear maxr radii ee tradius
            break
        end
        
        end
     %%%%%%%  END of tumor boundary imposition  %%%%%%%%
         

         %check for overlap (again)
         clear ttest

         j=0; %given the size of immune cell and tcell, tcell tcell is unlikely and computationally too demanding
         %immune cancer cell is a different story
         while j < num_tcells
            j=j+1;
         ttest(j)=(  ( abs(  sqrt(   (icell(j).centroid(1,2)-icell(ii).centroid(1,2)).^2   +   (icell(j).centroid(2,2)-icell(ii).centroid(2,2)).^2    +    (icell(j).centroid(3,2)-icell(ii).centroid(3,2)).^2    )   )  /   (rigid*( icell(ii).r(1,2) + icell(j).r(1,2) ))    <  1 )    &&  (j~=ii)  );

         end

         clear tnum  tdist0n 

         tnum=find(ttest==1);
         tdist0n=zeros(size(tnum));

         k=0; %immune cancer
             for j=tnum
            k=k+1; %checks for possible overlap conditions that might exist
         tdist0n(k)=sqrt(   (icell(ii).centroid(1,2)-icell(j).centroid(1,2))^2 + (icell(ii).centroid(2,2)-icell(j).centroid(2,2))^2  + (icell(ii).centroid(3,2)-icell(j).centroid(3,2))^2   )/ (rigid*( icell(ii).r(1,2) + icell(j).r(1,2)) );

             end  

         end %for the new movement section of sum( tdist0n < 1 )>=1
         

    end  %for the trytimes search within the WHILE sum( dist0n < 1)>=1 || sum (tdist0n<1)>=1 ) 
    
    %%%%  Done Cehck Tcell Tcell or Cell Cell Overlap  %%%%%%%%%%%%%%%%%
    
    %%% If there was an overlap which was not acceptable, the cancer cell
    %%% or tcell movements will be denied. Now, we have new positions of
    %%% cancer and tcell which satisfied overlap conditions
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    
  %%%%%%%%%%%%%  CHECK FOR IS CREATION    %%%%%%%%%%%%%%%%%%%%%%%%%  
  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 
    
    clear istest distancecheck ischeck
    %%%%  Immune cell overlap and potential for IS engagement
    %it is physically improbable for there to be a candidate for IS, yet a
    %Tcell Cancer Cell overlap to occur. Tcell can engage an IS with Cancer
    %if within ISRigidLimit isriglim of the radius of the cancer, and the
    %same radius plus twice the radius of a Tcell.
   
    %%%%  FOR the same ii Tcell which just made the move, the code will
    %%%%  check and see if it will be making any IS or not
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    
    j=0; %given the size of immune cell and tcell, tcell tcell is unlikely and computationally too demanding
    %immune cancer cell is a different story
    while j < num_cells
            j=j+1;
% % %          ttest(j)=(  abs(  sqrt(   (cell(j).centroid(1,2)-icell(ii).centroid(1,2)).^2   +   (cell(j).centroid(2,2)-icell(ii).centroid(2,2)).^2    +    (cell(j).centroid(3,2)-icell(ii).centroid(3,2)).^2    )   )  /   (rigid*( icell(ii).r(1,2) + cell(j).r(1,2) ))    <  1  ); %  &&  (j~=ii);
         %  &&  (j~=ii); unncessary since we are only interested in immune
         %  cancer cell overlap not immume immune
         %checking for overlap possibilities
         %the distance between Tcell and Cancer Cell
         distancecheck(j)=abs(  sqrt(   (cell(j).centroid(1,2)-icell(ii).centroid(1,2)).^2   +   (cell(j).centroid(2,2)-icell(ii).centroid(2,2)).^2    +    (cell(j).centroid(3,2)-icell(ii).centroid(3,2)).^2    )   )  ; %/   (rigid*( cell(j).r(1,2) ));
         %overlap checking
%          ttest(j)=(   ( distancecheck(j)./isrigliml*( cell(j).r(1,2) + icell(ii).r(1,2) ) )   <=  1  ); %  &&  (j~=ii);
         %possibility of immunological synapse
% %          istest(j)=(      (distancecheck(j) > isriglim*( cell(j).r(1,2)))   ||   (distancecheck(j)  <= ( cell(j).r(1,2)) + 2*icell(ii).r(1,2))    ); %  &&  (j~=ii);
         istest(j)=(    (   ( isrigliml*( cell(j).r(1,2) + icell(ii).r(1,2) )) <=  distancecheck(j)  )    &&  ( distancecheck(j)  <= ( isriglimu*( cell(j).r(1,2) + icell(ii).r(1,2) )) )    &&  (icell(ii).is==0)  ); %  &&  (j~=ii);
%%%%% ( distancecheck(j) > isrigliml*( cell(j).r(1,2) + icell(ii).r(1,2) ) )
         %          istest(j)=(   ( (distancecheck(j) > isriglim*( cell(j).r(1,2)))  ||  (distancecheck(j)  <= ( cell(j).r(1,2)) + 2*icell(ii).r(1,2)) )  &&  icell(ii).is==0  && (icell(ii).isid~=icellz(ii).isid(icell(ii).attack+1)) ); %  &&  (j~=ii);
         %last part [ &&  icell(ii).is==0  ]has to be added. Otherwise, a cell, piggybacking, will be recognized as if maintaining a NEW IS which definetely is not. 
    end


    ischeck=find(istest==1); %possibility of IS
%     iscandid=numel(ischeck); %avoide matlab turning [] to 0 by moving
%     into the if ~isempty(ischeck) portion
    
    if ~isempty(ischeck)   %synapse and killing procedure
    
        iscandid=numel(ischeck); %number of candidates for the IS engagement
        %i.e., IS will happen only with the closest neighbor. And yet, this
        %happens deterministically so far.
      clear alldistance  
      for iscandidi=1:iscandid
               j2=ischeck(iscandidi);
               alldistance(iscandidi,1)=distancecheck(j2); %all the distances calculated to check for the closest IS
      end
               [whichis whereis]=min(alldistance); %which cancer cell will be Synapsed, if more than one satisfied the condition
               synapsedcell=ischeck(whereis); %which cell is going to be synapsed?
               %should check if this cancer cell is already apoptosed or
               %not? and if Tcell is already exhausted or not? Also check
               %that the maximum number of contacts has not been exceeded
               
               if icell(ii).exhaust==0  &&  cell(synapsedcell).apoptose==0  %else, Tcell engages in IS with a dead cell
               
               icell(ii).is=1; %create the synapse
               icell(ii).istime=time(2,1);
               icell(ii).isid=synapsedcell;
               icellz(ii).isid(1,icell(ii).attack+1)=synapsedcell; %keep a track of who kills whom
               icellz(ii).istime(1,icell(ii).attack+1)=time(2,1); %keep a track of when the kill happens

               icell(ii).attack=icell(ii).attack+1; %Tcell after so and so number of attacks, it will exhaust               
               cell(synapsedcell).contact=cell(synapsedcell).contact+1; %cancer will apoptose after so and so number of contacts
               cell(synapsedcell).contactnow=cell(synapsedcell).contactnow+1; %how many Tcells are in IS with cell now?
               cellz(synapsedcell).contactt(1,cell(synapsedcell).contact+1)=time(2,1);
               cellz(synapsedcell).contactr(:,cell(synapsedcell).contact+1)=cell(synapsedcell).centroid(:,2);
               
               %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% The Kill  %%%%%%%%%%%%%%
               %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% %%%%%%%%%%%%%%%%%%%%%%%%%
%                Pexht=1.6321*(1-exp((icell(ii).attack-mk)/mk)); %exhaustion probability
               Pexht=(mk-icell(ii).attack)/mk; %linear model
%                Pcapop=exp(0.6321*(cell(synapsedcell).contact-mt)); %probability that the target will be killed
               Pcapop=cell(synapsedcell).contact/mt; %linear
               %cooperative killing ability: Tcells might be more than 1
               %attached to a cancer cell
%                Pcoop=1; %one for now 
               Pcoop=((incch-1)/(mtclc-1))*cell(synapsedcell).contactnow; %1@1 and 2@5 slope 1.25 at 5 max contact 
               %if there are no Tcells attached 
               Pkill=Pexht*Pcapop*Pcoop; %the actuall killing probability
               if Pkill>kps || cell(synapsedcell).contact>=mt   %if more than mt contacts made, it will apoptose
                   cell(synapsedcell).apoptose=1;
                   cell(synapsedcell).contactt=time(2,1); %when it died
                   cell(synapsedcell).contactr(:,1)=cell(synapsedcell).centroid(:,2); %where it died
                   cellz(synapsedcell).apoptose=1;
%                    cellz(synapsedcell).contactt=time(2,1); %when it died
%                    cellz(synapsedcell).contactr(:,1)=cellz(synapsedcell).centroid(:,2); %where it died
                   cellz(synapsedcell).apoptoset=time(2,1); %when it died
                   cellz(synapsedcell).apoptoser(:,1)=cellz(synapsedcell).centroid(:,2); %where it died
               end
               if icell(ii).attack>=mk  %MAYBE THIS SHOULD BE >=mk... since I have mk+1 for max contacts
                   icell(ii).exhaust=1;
                   icell(ii).r(1,1)=0.001; %once exhuased (apoptosed) Tcell will be ClEEAREED away
                   icell(ii).r(1,2)=0.001;
                   icell(ii).apoptose=1; %now we assume Tcell will apoptose once exhausted
                   icell(ii).exhaustt=time(2,1);
                   icell(ii).exhaustr=icell(ii).centroid(:,2);
                   icellz(ii).exhaust=1;
                   icellz(ii).exhaustt=time(2,1);
                   icellz(ii).exhaustr=icellz(ii).centroid(:,2);
                   icellz(ii).apoptoset=time(2,1);
                   icellz(ii).apoptoser=icellz(ii).centroid(:,2);
               end
                   
               
               %add the synapsed Tcell to the pool of contacted Tcells
               alliss=numel(icontact);
               icontact2=zeros(alliss+1,1);
               for ij=1:alliss  %sort and add the new cell to contacts
               icontact2(ij,1)=icontact(ij);
               end
               icontact2(ij+1,1)=synapsedcell;
               clear icontact
               icontact=icontact2;
               clear icontact2
               
               elseif icell(ii).exhaust==1
                   
               iamexhausted=iamexhausted+1;
               iamdead=iamdead+1;
               
               end
                   
               
               
    end
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
     %%%%%%%%%%%%%%%%%%%    END IS CREATION      %%%%%%%%%%%%%%%%%%%%%%%%%          


    % After movement is performed, the new locations will be dumped back into 
    % the older locations to inform the cell it has actually moved
    % if  while sum( dist0n < 1 )>=1 was not satisfied, cell.(...2) is
    % already the cell.(...1) data.
    
% %     if sum( dist0n < 1 )>=1 %so that if one of them did not have an overlap issue, an unnecessary repetition would not be made
% %     cell(i).centroid(:,1)=cell(i).centroid(:,2);
% %     end
% %     if sum( tdist0n < 1 )>=1
% %     icell(ii).centroid(:,1)=icell(ii).centroid(:,2);
% %     end
        cell(i).centroid(:,1)=cell(i).centroid(:,2);
        icell(ii).centroid(:,1)=icell(ii).centroid(:,2);
        %either way, with movement or rejection due to overlap, the new
        %location (never changed if there was overlap) will be dumped into old location 
        %otherwise, it will keep on updating location2 based on
        %neverchanging location1
        
    
    clear ttest test dist0n tdist0n dist1 dist2 dist3 dist4 num numt tnum istest distancecheck ischeck
    
    
    %%%%%%%%%%%%      End of Diffusion segment    %%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    
    %%%% Unnecessary check
    %{
    %Initialize cell locations as previous locations and volume
    %because in one itration, you will not check ALL cells
    %so MATLAB needs to know that these properties of ALL the OTHER celss
    %have not changed from one timestep to the next. This should be done 
    %at the end of whichever location you start over with a new cell, 
    %as in "i" for either Diffusion OR Growth/division
    %since I am not directly advacing time with cell but rather with cellz,
    %and since j~=i did not move, their 1 and 2 locations are the same, so
    %need not be updated. Just update the time.
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% % %     j=0;
% % %     while j < num_cells
% % %         j=j+1;
% % %    
% % %         if j~=i
% % %             cell(j).centroid(:,2)=cell(j).centroid(:,1);
% % %             cell(j).vol(1,2)=cell(j).vol(1,1);
% % %             cell(j).r(1,2)=cell(j).r(1,1);
% % %             
% % %         end
% % %     end
% % %         %for the cell that already moved, put new data into older one, since 
% % %         %in the growth, another cell will be chosen and you will assume all
% % %         %the OTHER cells did not move/grow and you will end up putting the 
% % %         %former location of this cell that just moved into its new place
% % %         %and end up nullifying the actual movement!!! :/
% % %             cell(i).centroid(:,1)=cell(i).centroid(:,2);
% % %             cell(i).vol(1,1)=cell(i).vol(1,2);
% % %             cell(i).r(1,1)=cell(i).r(1,2);
    
    
  %Growth And Division 
    %}

   
    %%%%%%%%%%%%%%%%            Growth       %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    
    %randomly select cell from uniform distribution (which cell will grow?)
    cellapoptose=1;
     loopcounter=0;
    while cellapoptose==1  %avoide moving cells which are dead. They will not be cleared (will remain in the stroma as occupying debris)
        loopcounter=loopcounter+1;
        if loopcounter>(num_cells^2)
            allcellsaredead=1;
            break
        end
    %Select a cell from a uniform probability pool
    i=round(rand(1,1)*(num_cells-1))+1; 
    cellapoptose=cell(i).apoptose;
    end
    
    cellapoptose=1; cellexhaust=1;
    loopcounter=0;
% %     while cellapoptose==1 || cellexhaust==1 %Tcell cannot proliferate
% if exhausted or apoptosed (|| is a bug in the code.... should be &&)
    while cellexhaust==1 %Tcell cannot proliferate if exhausted or apoptosed
        loopcounter=loopcounter+1;
        if loopcounter>(num_tcells^2)
            alltcellsaredead=1;
            break
        end
    %Select a Tcell from a uniform probability pool
    ii=round(rand(1,1)*(num_tcells-1))+1; 
%     cellapoptose=icell(ii).apoptose;
    cellexhaust=icell(ii).exhaust;
    %in Castle et al. 2013, a Uniform Distribution is justified
    end
    
    V0=4/3*pi*(cell(i).r(1,1).^3);
    V0t=4/3*pi*(icell(ii).r(1,1).^3);
    
    
% %     if num_cells>num_tcells
% %     V_grow=V_grow_orig; %
% %     V_growt=V_growt_orig*(num_tcells/num_cells); %
% %     elseif num_cells<=num_tcells
% %     V_grow=V_grow_orig*(num_cells/num_tcells); %
% %     V_growt=V_growt_orig; %    
% %     end
    
    V_grow=V_grow_orig;
    V_growt=V_growt_orig;
    
% %     %What is the volume of the cell
% %     V0=4/3*pi*(cell(i).r(1,1).^3); %since growth is assumed to be spherical in shape not like a cylinder
% %     V0t=4/3*pi*(icell(ii).r(1,1).^3);
    
    %Growth occurs in linear volume addition
    V_new=(V0)+V_grow*tau*cell(i).voldist; 
    V_newt=(V0t)+V_growt*tau*icell(ii).voldist; 
    %calculate the new radius of the cell
    R_new=((3/(4*pi))*V_new)^(1/3); 
    R_newt=((3/(4*pi))*V_newt)^(1/3); 
    

    %Check loop to see if cell should grow or divide. Both cases, checks
    %overlap and decides.
    
              if (  (R_new < relax*r*(2^(1/3))) ||  (R_newt < relax*rt*(2^(1/3)))  )  %grow only if both satisfy condition. Check for immune OR cancer division separately
        %growth here is checked by radius for simplicity
        %a relaxation radius factor is added: relax=1 must double volume
        %relax 0.98 means can reach 0.95 volume and double 
        
        %%%%%%%%%%%  Up to this point I have nothing that checks for Immune
        %%%%%%%%%%%  Cancer cell overlap as a result of growth
        
        if R_new < relax*r*(2^(1/3))
            
        %Grow Cancer Cell
        cell(i).vol(1,2)=V_new; 
        cell(i).r(1,2)=R_new;

        
        
    %check for overlap (cancer cell Volume this time)
    clear test 
    %%%%********************************
    j=0;
    while j < num_cells
            j=j+1;
         test(j)=( (  abs(  sqrt(   (cell(j).centroid(1,2)-cell(i).centroid(1,2)).^2   +   (cell(j).centroid(2,2)-cell(i).centroid(2,2)).^2    +    (cell(j).centroid(3,2)-cell(i).centroid(3,2)).^2    )   )  /   (rigid*( cell(i).r(1,2) + cell(j).r(1,2) ))    <  1  )  &&  (j~=i) );

    end
   
    clear  num dist0n  tdist0n tnum dist1 dist2 dist3 dist4
    num=find(test==1); %finds potential locations of overlap 
    dist0n=zeros(size(num)); %making space for normalized values

    k=0; %cancer cancer
    for j=num
            k=k+1; %checks for possible overlap conditions that might exist
         dist0n(k)=sqrt(   (cell(i).centroid(1,2)-cell(j).centroid(1,2))^2 + (cell(i).centroid(2,2)-cell(j).centroid(2,2))^2  + (cell(i).centroid(3,2)-cell(j).centroid(3,2))^2   )/ (rigid*( cell(i).r(1,2) + cell(j).r(1,2)) );

    end 

    
    if sum( dist0n < 1 )>=1 %&& sum( tdist0n < 1 )>=1  
       
            %Volume is not grown
            cell(i).vol(1,2)=cell(i).vol(1,2-1);
            cell(i).r(1,2)=cell(i).r(1,2-1);
            %centroid need not be updated, since it never changed
            volcollisions=volcollisions+1;
     
    end  
    
        end %for the part of cancer cell growth
            cell(i).vol(1,1)=cell(i).vol(1,2); %so that, if id DID grow, old radius would be updated by the new. Else, never changing R1 will remain as the base of growth
            cell(i).r(1,1)=cell(i).r(1,2);
        
        
        if R_newt < relax*rt*(2^(1/3))   %for immune cell growth
    
    %Grow Tcell
    icell(ii).vol(1,2)=V_newt; 
    icell(ii).r(1,2)=R_newt;

    clear ttest

    j=0; %tcell tcell overlap
    while j < num_tcells
            j=j+1;
         ttest(j)=( (  abs(  sqrt(   (icell(j).centroid(1,2)-icell(ii).centroid(1,2)).^2   +   (icell(j).centroid(2,2)-icell(ii).centroid(2,2)).^2    +    (icell(j).centroid(3,2)-icell(ii).centroid(3,2)).^2    )   )  /   (rigid*( icell(ii).r(1,2) + icell(j).r(1,2) ))    <  1  )  &&  (j~=ii) );

    end

    clear tnum tdist0n 

    tnum=find(ttest==1);
    tdist0n=zeros(size(tnum));

    k=0; %immune cancer
    for j=tnum
            k=k+1; %checks for possible overlap conditions that might exist
         tdist0n(k)=sqrt(   (icell(ii).centroid(1,2)-icell(j).centroid(1,2))^2 + (icell(ii).centroid(2,2)-icell(j).centroid(2,2))^2  + (icell(ii).centroid(3,2)-icell(j).centroid(3,2))^2   )/ (rigid*( icell(ii).r(1,2) + icell(j).r(1,2)) );

    end 

    if    sum( tdist0n < 1 )>=1  
       
            %Volume is not grown
            icell(ii).vol(1,2)=icell(ii).vol(1,2-1);
            icell(ii).r(1,2)=icell(ii).r(1,2-1);
            %centroid need not be updated, since it never changed
            volcollisions=volcollisions+1;
     
    end  
        end %for immune cell growth
            icell(ii).vol(1,1)=icell(ii).vol(1,2);
            icell(ii).r(1,1)=icell(ii).r(1,2);
    
%{    
        %if there was no volume restrictions and the cell grew, its 2
        %point are kept intact, but vol and r for point 1 will be updated
        %with the 2 value. this 2 value is either the same as 1 (nothing
        %happened) if dist0n <1  or is actually the new r and vol (which
        %again will replace the old values and make room for new iterations
% % %         if R_new < relax*r*(2^(1/3))
% % %         cell(i).vol(1,1)=cell(i).vol(1,2); 
% % %         cell(i).r(1,1)=cell(i).r(1,2);
% % %         end
% % %         if R_newt < relax*rt*(2^(1/3)) 
% % %         icell(ii).vol(1,1)=icell(ii).vol(1,2); 
% % %         icell(ii).r(1,1)=icell(ii).r(1,2);
% % %         end
%}    
        %unnecessary part. Else, everything just loops the same r number
        
        clear test dist0n ttest tdist0n tnum num  
    
         
    %%%%%%%%%%%%%         End of Cell Growth        %%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  
    
    
    % Cell Division Checks the SAME cell which was chosen for growth 
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%          Cell Division           %%%%%%%%%%%%%%%%%%%%%%%
    
   %for growth or division, cancer-cancer and immune-immune overlap is
   %taken into account. Otherwise, if cancer immune is looked into it, you
   %will have IS cells being cancelled to move or grow regardless; and also
   %we assume in IS, a cell is allowed to proliferate. Will it do so? this
   %code assumes yes. otherwise, every immune-cancer cell will never grow
   %because ther will be some violation of these things.
    
              elseif R_new > relax*r*(2^(1/3)) || R_newt > relax*rt*(2^(1/3))
                             %CELL DIVISION  (comes from the IF for the cell growth V<2*V0 or R_new<...etc
        
         
         
         %create Cancer cell DIVISION
         %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
         %only create a new centroids and check to see if there is
         %overlap. If there is none, update. 
         
         
              if R_new > relax*r*(2^(1/3))
         
         
            new_cell=num_cells+1; %cell is created
            vect=2*rand(1,3)-[1,1,1]; %Random values between -1 and 1 
            unitvect=(vect./sqrt(sum(vect.^2)))'; %create a unit vector
            %trnaspose because of structures
            
            %many models can be true, but for simplicity, it is assumed the
            %i'th cell is where it is, and the new_cell will rotate to find
            %a new place to reside (grow birth )
            
            %the new_cell centroid
            centroidnew(:,1)=(cell(i).centroid(:,2)+(2*r.*unitvect)); 
            

    %check for overlap (cell division)
    clear test
    %%%%********************************
    
    j=0; 
    while j < num_cells
            j=j+1; 
      
         test(j)=( ((  abs(  sqrt(   (cell(j).centroid(1,2)-centroidnew(1,1)).^2   +   (cell(j).centroid(2,2)-centroidnew(2,1)).^2    +    (cell(j).centroid(3,2)-centroidnew(3,1)).^2    )   )  /   (rigid*( r + cell(j).r(1,2) ))   )    <  1  )  &&  (j~=i) );

    end
    
    clear num dist0n dist1 dist2 dist3 dist4
    num=find(test==1); %
    dist0n=zeros(size(num));

        k=0;
         for j=num
              k=k+1; 
                dist0n(k)=sqrt(   ((centroidnew(1,1)-cell(j).centroid(1,2))^2 + (centroidnew(2,1)-cell(j).centroid(2,2))^2  + (centroidnew(3,1)-cell(j).centroid(3,2))^2   ))/ (rigid*( r + cell(j).r(1,2)) );
         end

         %in case of overlap, cell will not divide     
         trytimes=0;
         overlap=0; 
         
    while sum( dist0n < 1 )>=1     
        trytimes=trytimes+1; 
      
% % %         overlap=0; %no overlap exists so proceed with the code
% % %         %this will only be the case if it did not enter (if trytimes>5)  
        
        if trytimes>5 
            
            overlap=1; %if overlap==0, cell will be created in the coming IF
            divcollisions=divcollisions+1;
            break
        end
        
        
            %create another possible direction into which cell grows
            new_cell=num_cells+1; %cell is created
            vect=2*rand(1,3)-[1,1,1]; %Random values between -1 and 1 
            unitvect=(vect./sqrt(sum(vect.^2)))'; %create a unit vector           
            centroidnew(:,1)=(cell(i).centroid(:,2)+(2*r.*unitvect)); 
            
            %test for overlap once more
            clear test
     
            j=0;  
                while j < num_cells
                    j=j+1; 
      
                 test(j)=( ((  abs(  sqrt(   (cell(j).centroid(1,2)-centroidnew(1,1)).^2   +   (cell(j).centroid(2,2)-centroidnew(2,1)).^2    +    (cell(j).centroid(3,2)-centroidnew(3,1)).^2    )   )  /   (rigid*( r + cell(j).r(1,2) ))   )    <  1  )  &&  (j~=i) );

                end
     
             clear num dist0n dist1 dist2 dist3 dist4
             num=find(test==1); 
             dist0n=zeros(size(num));

    
            k=0;
                for j=num
                     k=k+1; 
 
                     dist0n(k)=sqrt(   ((centroidnew(1,1)-cell(j).centroid(1,2))^2 + (centroidnew(2,1)-cell(j).centroid(2,2))^2  + (centroidnew(3,1)-cell(j).centroid(3,2))^2   ))/ (rigid*( r + cell(j).r(1,2)) );

                end

                
    end
    
        
    clear test dist0n num
    %%% Division checks have been finished by now   
 
    
              if (overlap == 0)    %if no overlap, cell divides
           
            oo=oo+1; %does the cell divide?
            
            num_cells_previous=num_cells;
            %given overlap, cell did not divide so we want to know that
            
            num_cells=num_cells+1;

            %centroidnew, IF a cell was created, was never deleted
            cell(num_cells).centroid(:,1)=centroidnew(:,1);
            cell(num_cells).centroid(:,2)=centroidnew(:,1);
            cell(num_cells).birthloc(:,1)=centroidnew(:,1);
            cell(num_cells).birthtime(1,1)=time(2,1); %time of birth
            
            cell(num_cells).r(1,1)=r;
            cell(num_cells).r(1,2)=r;

            cell(num_cells).ddist(1,1)=cell(i).ddist(1,1).*(1+(2*rand-1).*genoise); %cell(i) mother cell could mutate as well
            cell(i).ddist(1,1)=cell(i).ddist(1,1).*(1+(2*rand-1).*genoise); %Gene noise mutation
            
            cell(num_cells).vol(1,1)=(4/3)*pi*(r^3);  %new volume updated of new cell
            cell(num_cells).vol(1,2)=(4/3)*pi*(r^3);  %new volume updated of new cell lcoation 2
            
            cell(num_cells).voldist=1; %(randg).^(0.01); %taken from a scale 1 shape 1 gamma dist func
           
            cell(i).vol(1,2)=(4/3)*pi*(r^3); %else voulme will always increase
            cell(i).vol(1,1)=(4/3)*pi*(r^3);
            %cell(i).voldist=abs(randn(1,1)); %mother cell has the same
            cell(i).r(1,1)=r; %the older cell gains its volume and radius
            cell(i).r(1,2)=r;
            
            cell(num_cells).contact(1,1)=0; %number of times the cacer cell was touched by immune cell
            cell(num_cells).contactnow(1,1)=0;  %how many Tcells attached to cancer cell NOW?
            cell(num_cells).contactr=[0;0;0]; %location at which an immune cell contact was made
            cell(num_cells).contactt(1,1)=0; %time at which a contact from an immune cell is made to cell
            cell(num_cells).apoptose=0; 
                       
                        
              end %end for determining if cells divides or not. If the cell DID divide, the former loop is completed
         
              
              %Unless there Was a division, we need not add to cellz. If
              %the cell DID divide, we have this new loop to update a new Cellz
              if num_cells~=num_cells_previous
                  
              cellz(num_cells).centroid(:,1)=cell(num_cells).centroid(:,2); %centroid of a cell
              cellz(num_cells).birthloc(:,1)=cell(num_cells).centroid(:,2); %location of birth
              cellz(num_cells).birthtime(1,1)=time(2,1);            %time of cell birth
              cellz(num_cells).vol(1,1)=(4/3)*pi*(r^3);
              cellz(num_cells).r(1,1)=r;
              cellz(num_cells).voldist=cell(num_cells).voldist; %for now let's do a Gamma Distribution with shape and scale 1
              cellz(num_cells).ddist(1,1)=cell(num_cells).ddist(1,1); %set input distribution for D
              cellz(num_cells).time(1,1)=time(2,1);
              cellz(num_cells).parent(1,1)=i; %first cell its own parent
% %               father=numel(cellz(num_cells).parent);
% %               cellz(num_cells).parent(1,father+1)=i; %myself, my father, my father's father...
              father=numel(cellz(i).parent);
              cellz(num_cells).parent(1,2:father+1)=cellz(i).parent(1,1:father); %myself, my father, my father's father...
              cellz(num_cells).contact(1,1)=0; 
              cellz(num_cells).contactr=[0;0;0]; 
              cellz(num_cells).contactt(1,1)=0; 
              cellz(num_cells).apoptose=0;
              cellz(num_cells).apoptoset=0;
              cellz(num_cells).apoptoser=[0;0;0];
              
              end
                           %as if overlap=1 so no cells divided. If you
                           %don't have this, it will create a cell
                           %regardless
              num_cells_previous=num_cells; %double check, else will fall back into the IF loop of creating cellz
            
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            
              end  %for cancer cell division 
              
               if R_newt > relax*rt*(2^(1/3))


         %create immune cell DIVISION
         %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
         %only create a new centroids and check to see if there is
         %overlap. If there is none, update. 
         
            new_tcell=num_tcells+1; %cell is created
            vect=2*rand(1,3)-[1,1,1]; %Random values between -1 and 1 
            unitvect=(vect./sqrt(sum(vect.^2)))'; %create a unit vector

            %the new_cell centroid
            centroidnew(:,1)=(icell(ii).centroid(:,2)+(2*rt.*unitvect)); 

    %check for overlap (cell division)
    clear ttest
    %%%%********************************
    
    j=0; 
    while j < num_tcells
            j=j+1; 
      
         ttest(j)=( ((  abs(  sqrt(   (icell(j).centroid(1,2)-centroidnew(1,1)).^2   +   (icell(j).centroid(2,2)-centroidnew(2,1)).^2    +    (icell(j).centroid(3,2)-centroidnew(3,1)).^2    )   )  /   (rigid*( rt + icell(j).r(1,2) ))   )    <  1  ) &&  (j~=ii)) ;

    end
    
    clear tnum tdist0n 
    tnum=find(ttest==1); %
    tdist0n=zeros(size(tnum));

             k=0;
                for j=tnum
                     k=k+1; 
                     tdist0n(k)=sqrt(   ((centroidnew(1,1)-icell(j).centroid(1,2))^2 + (centroidnew(2,1)-icell(j).centroid(2,2))^2  + (centroidnew(3,1)-icell(j).centroid(3,2))^2   ))/ (rigid*( rt + icell(j).r(1,2)) );

                end
   
         %in case of overlap, cell will not divide     
         trytimes=0;
         overlap=0; 
         
    while sum( tdist0n < 1 )>=1     
        trytimes=trytimes+1; 
      
% % %         overlap=0; %no overlap exists so proceed with the code
% % %         %this will only be the case if it did not enter (if trytimes>5)  
        
        if trytimes>5 
            
            overlap=1; %if overlap==0, cell will be created in the coming IF
%             icell(ii).r(1,2)=icell(ii).r(1,1);  %double check again
%unnecessary for division since it would loop back again every time but
%necessary for growth since it would never grow to begin with, and if r is
%beyond growing limit, then it will not bother to grow either.
            divcollisions=divcollisions+1;
            break
        end
        
        
            %create another possible direction into which cell grows
            new_tcell=num_tcells+1; %cell is created
            vect=2*rand(1,3)-[1,1,1]; %Random values between -1 and 1 
            unitvect=(vect./sqrt(sum(vect.^2)))'; %create a unit vector           
            centroidnew(:,1)=(icell(ii).centroid(:,2)+(2*rt.*unitvect)); 
            
            %test for overlap once more
            clear ttest
     
            j=0;  
                while j < num_tcells
                    j=j+1; 
      
                 ttest(j)=( ((  abs(  sqrt(   (icell(j).centroid(1,2)-centroidnew(1,1)).^2   +   (icell(j).centroid(2,2)-centroidnew(2,1)).^2    +    (icell(j).centroid(3,2)-centroidnew(3,1)).^2    )   )  /   (rigid*( rt + icell(j).r(1,2) ))   )    <  1  )  &&  (j~=ii) );

                end
     
             clear tnum tdist0n 
             tnum=find(ttest==1); 
             tdist0n=zeros(size(tnum));

    
            k=0;
                for j=tnum
                     k=k+1; 
                     tdist0n(k)=sqrt(   ((centroidnew(1,1)-icell(j).centroid(1,2))^2 + (centroidnew(2,1)-icell(j).centroid(2,2))^2  + (centroidnew(3,1)-icell(j).centroid(3,2))^2   ))/ (rigid*( rt + icell(j).r(1,2)) );

                end
         
    end
    
        
    clear ttest tdist0n tnum
    %%% Division checks have been finished by now   
 
    
              if (overlap == 0)    %if no overlap, cell divides
           
            oo=oo+1; %does the cell divide?
            
            num_tcells_previous=num_tcells;
            %given overlap, cell did not divide so we want to know that
            
            num_tcells=num_tcells+1;

            %centroidnew, IF a cell was created, was never deleted
            icell(num_tcells).centroid(:,1)=centroidnew(:,1);
            icell(num_tcells).centroid(:,2)=centroidnew(:,1);
            icell(num_tcells).birthloc(:,1)=centroidnew(:,1);
            icell(num_tcells).birthtime(1,1)=time(2,1); %time of birth
            
            icell(num_tcells).r(1,1)=rt;
            icell(num_tcells).r(1,2)=rt;

            icell(num_tcells).ddist(1,1)=icell(ii).ddist(1,1).*(1+(2*rand-1).*genoise); %cell(i) mother cell could mutate as well
            icell(ii).ddist(1,1)=icell(ii).ddist(1,1).*(1+(2*rand-1).*genoise); %Gene noise mutation
            
            icell(num_tcells).vol(1,1)=(4/3)*pi*(rt^3);  %new volume updated of new cell
            icell(num_tcells).vol(1,2)=(4/3)*pi*(rt^3);  %new volume updated of new cell lcoation 2
            
            icell(num_tcells).voldist=1; %(randg).^(0.01); %taken from a scale 1 shape 1 gamma dist func
            
            icell(num_tcells).exhaust(1,1)=0; %number of times immune cell touches cancer cell (exhaust)
            icell(num_tcells).exhaustr=[0;0;0]; %location at which an immune cell contact was made
            icell(num_tcells).exhaustt(1,1)=0; %time at which a contact from an immune cell is made to cell
            icell(num_tcells).apoptose=0; %is tcell driven to apoptoses?
            icell(num_tcells).attack=0; %how many attacks has the tcell done?
            icell(num_tcells).is=0; %is the tcell in Immunological Synapse with any cancer cell?
            icell(num_tcells).isid=0; %to which cancer cell is bound?
            icell(num_tcells).istime=0; %when was the immunological synapse knitted?
            
            icell(ii).vol(1,2)=(4/3)*pi*(rt^3); %else voulme will always increase
            icell(ii).vol(1,1)=(4/3)*pi*(rt^3);
            %cell(i).voldist=abs(randn(1,1)); %mother cell has the same
            icell(ii).r(1,1)=rt; %the older cell gains its volume and radius
            icell(ii).r(1,2)=rt;
                        
              end %end for determining if cells divides or not
         
              
              %Unless there Was a division, we need not add to cellz
              if num_tcells~=num_tcells_previous
                  
              icellz(num_tcells).centroid(:,1)=icell(num_tcells).centroid(:,2); %centroid of a cell
              icellz(num_tcells).birthloc(:,1)=icell(num_tcells).centroid(:,2); %location of birth
              icellz(num_tcells).birthtime(1,1)=time(2,1);            %time of cell birth
              icellz(num_tcells).vol(1,1)=(4/3)*pi*(rt^3);
              icellz(num_tcells).r(1,1)=rt;
              icellz(num_tcells).voldist=icell(num_tcells).voldist; %for now let's do a Gamma Distribution with shape and scale 1
              icellz(num_tcells).ddist(1,1)=icell(num_tcells).ddist(1,1); %set input distribution for D
              icellz(num_tcells).time(1,1)=time(2,1);
              
              icellz(num_tcells).parent(1,1)=ii; %first cell its own parent
% %               father=numel(cellz(num_cells).parent);
% %               cellz(num_cells).parent(1,father+1)=i; %myself, my father, my father's father...
              father=numel(icellz(ii).parent);
              icellz(num_tcells).parent(1,2:father+1)=icellz(ii).parent(1,1:father); %myself, my father, my father's father...
              
% %               icellz(num_tcells).parent(1,1)=num_tcells; %first cell its own parent
% %               father=numel(icellz(num_tcells).parent);
% %               icellz(num_tcells).parent(1,father+1)=ii; %myself, my father, my father's father...
              
              icellz(num_tcells).exhaust(1,1)=0; %number of times immune cell touches cancer cell (exhaust)
              icellz(num_tcells).exhaustr=[0;0;0]; %location at which an immune cell contact was made
              icellz(num_tcells).exhaustt(1,1)=0; %time at which a contact from an immune cell is made to cell
              icellz(num_tcells).apoptose=0; %is tcell driven to apoptoses?
              icellz(num_tcells).attack=0; %how many attacks has the tcell done?
              icellz(num_tcells).is=0; %is the tcell in Immunological Synapse with any cancer cell?
              icellz(num_tcells).isid=zeros(1,mk+1); %to which cancer cell is bound? %longer array to store memory
              icellz(num_tcells).istime=zeros(1,mk+1); %when was the immunological synapse knitted?
              icellz(num_tcells).apoptoset=0;
              icellz(num_tcells).apoptoser=[0;0;0];
              
              end
            
              num_tcells_previous=num_tcells; %double check, else will fall back into the IF loop of creating cellz
            
              
              
              
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
              end %for Immune cell division
              
              
              
              

              end  %if else end for the no growth if overlap loop
              %this goes back to the beginning of cell Volume growth IF
               %if V<2V grow Else divide (check overlap) END  this is the End
 
                   clear numt ttest tdist0n
                   
%%%%%%%%%%%%%%%%%       End of Cell Division      %%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

totapoptosecell=0;
for qq=1:num_cells
   if cell(qq).apoptose==1
       totapoptosecell=totapoptosecell+1;
   end
end

totapoptosetcell=0;
for qq=1:num_tcells
   if icell(qq).exhaust==1
       totapoptosetcell=totapoptosetcell+1;
   end
end




%%%%%%%%%%%%%%%%   End of "if" for cell growth/division      %%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 
    
    
    
 %Save data for parameter analysis
 Date=date;
 %Nima
 Diff=D;
 Clz=close;
 Prolif=p;
 ShP=ShapePar;
 SclP=ScalePar;
 tauu=tau;
 genenoise=genoise;
 
 if rem(Diff,1)~=0;
     Diff=num2str(Diff);
     Diff = strrep(Diff, '.', 'pt');
 else Diff=num2str(Diff);
 end
 
 if rem(Clz,1)~=0;
     Clz=num2str(Clz);
     Clz = strrep(Clz, '.', 'pt');
 else Clz=num2str(Clz);
 end
 
  if rem(Prolif,1)~=0;
     Prolif=num2str(Prolif);
     Prolif = strrep(Prolif, '.', 'pt');
 else Prolif=num2str(Prolif);
  end
  
  if rem(ShP,1)~=0;
     ShP=num2str(ShP);
     ShP = strrep(ShP, '.', 'pt');
 else ShP=num2str(ShP);
 end 
  
 if rem(SclP,1)~=0;
     SclP=num2str(SclP);
     SclP = strrep(SclP, '.', 'pt');
 else SclP=num2str(SclP);
  end
  
 if rem(tauu,1)~=0;
     tauu=num2str(tauu);
     tauu = strrep(tauu, '.', 'pt');
 else tauu=num2str(tauu);
 end
 
 if rem(genenoise,1)~=0;
     genenoise=num2str(genenoise);
     genenoise = strrep(genenoise, '.', 'pt');
 else genenoise=num2str(genenoise);
 end
  
  
  
 
 %%%%%%%%%%%%%%%%%%%%%   Time Save and Sampling %%%%%%%%%%%%%%%%%%%%%%%%%%%
  
 if fix(time(2,1)/tsamp)<timefixsave
     
        continue  %ignore saving
        
 elseif fix(time(2,1)/tsamp)>=timefixsave
        
     %%%%%%%%%%%%%%%%%%%%%%   The Saving Chore     %%%%%%%%%%%%%%%%%%%%%%%%
     clear a b
     %save  whichever minute of tsamp interval into the other data
     [a b]=size(tsave);
     tsave(a+1,1)=time(2,1);
     numcellcount(a+1,1)=time(2,1); %keep track of time
     numcellcount(a+1,2)=num_cells-totapoptosecell; %keep track of cell number
     numcellcount(a+1,8)=num_tcells-totapoptosetcell;
     voltemp=0;
     for i=1:num_cells
         voltemp=voltemp+cell(i).vol(1,2);
     end
     numcellcount(a+1,3)=voltemp; 
     %keep track of cell volume EVEN if division is not happening
     numcellcount(a+1,4)=collisions;
     numcellcount(a+1,5)=volcollisions;
     numcellcount(a+1,6)=divcollisions;
     numcellcount(a+1,7)=t;
     
     simlength(:,a+1)=clock; %to know how long simulation takes 
     
     
    clear a b  
    for i=1:num_cells 
      % cellz will be the one in which timesteps will be saved
    
       [b a]=size(cellz(i).centroid);  %otherwise I'd have to fill everything before with NaN
      
    cellz(i).centroid(:,a+1)=cell(i).centroid(:,2); %centroid of a cell
    cellz(i).r(1,a+1)=cell(i).r(1,2);
% % %     cellz(i).birthloc(:,1)=cell(i).birthloc(:,1); %location of birth
% % %     cellz(i).birthtime(1,1)=cell(i).birthtime(1,1);            %time of cell birth
%these are updated as the cell was created
    cellz(i).vol(1,a+1)=cell(i).vol(1,2);
% % %     cellz(i).voldist=cell(i).voldist; %for now let's do a Gamma Distribution with shape and scale 1
% % %     cellz(i).ddist(1,1)=cell(i).ddist(1,1); %set input distribution for D
    cellz(i).time(a+1)=time(2,1);
    cellz(i).contact=cell(i).contact;
%     cellz(i).contactt=cell(i).contactt;
%     cellz(i).contactr=cell(i).contactr;
    cellz(i).apoptose=cell(i).apoptose;
    
    end
    
    clear a b  
    for ii=1:num_tcells 
      % cellz will be the one in which timesteps will be saved
    
       [b a]=size(icellz(ii).centroid);  %otherwise I'd have to fill everything before with NaN
      
    icellz(ii).centroid(:,a+1)=icell(ii).centroid(:,2); %centroid of a cell
    icellz(ii).r(1,a+1)=icell(ii).r(1,2);
% % %     cellz(i).birthloc(:,1)=cell(i).birthloc(:,1); %location of birth
% % %     cellz(i).birthtime(1,1)=cell(i).birthtime(1,1);            %time of cell birth
%these are updated as the cell was created
    icellz(ii).vol(1,a+1)=icell(ii).vol(1,2);
% % %     cellz(i).voldist=cell(i).voldist; %for now let's do a Gamma Distribution with shape and scale 1
% % %     cellz(i).ddist(1,1)=cell(i).ddist(1,1); %set input distribution for D
    icellz(ii).time(a+1)=time(2,1);
    icellz(ii).exhaust=icell(ii).exhaust;
    icellz(ii).exhaustt=icell(ii).exhaustt;
    icellz(ii).exhaustr=icell(ii).exhaustr;
    icellz(ii).apoptose=icell(ii).apoptose;
    icellz(ii).attack=icell(ii).attack;
    
   
    
    end
    
     
 
    timefixsave(timefix,1)=timefix;  %set the parameters for next saving 
    timefix=timefix+1;
    %%%%%%%%%%%%%%%%%%%%  Finish The Saving Chore   %%%%%%%%%%%%%%%%%%%%%%%
    
    
 end   %refers to if for saving/sampling if conditions were suitable
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 
 
 %Save data every time step
 if ~mod((t/savept),1)||time(end)>=maxtime
    %filename=sprintf('TPM_3D_20190911_Tcell_V1p9_Diff_%s_Prolif_%s_tau_%s_Shp_%s_Sclp_%s_Genenoise_%s_Proximityr_%s_trial_%d',Diff,Prolif,tauu,ShP,SclP,genenoise,Clz,trial);
    filename=sprintf('TPM_3D_20190911_Tcell_V1p9_Diff_%s_Prolif_%s_tau_%s_Genenoise_%s_Proximityr_%s_trial_%d',Diff,Prolif,tauu,genenoise,Clz,trial);
    
    save(filename,'-v7.3');
    sprintf('iterations = %d', t)
    sprintf('%.2f%% Complete', time(end)/maxtime*100)
 end
 
 
 
 
end   %refers to the While as the Main Loop


  clear test ttest dist1 dist2 dist3 dist4 dist0n tdist0n num numt a b cellnumb unitvect MSD MSDt hh V_new V_newt cc xyz_step xyz_tstep voltemp cell icell 
  %getting rid of the CHECKpoint input data

  %finalize saving after simulation is done
     filename=sprintf('TPM_3D_20190911_Tcell_V1p9_Diff_%s_Prolif_%s_tau_%s_Genenoise_%s_Proximityr_%s_trial_%d',Diff,Prolif,tauu,genenoise,Clz,trial);
     save(filename,'-v7.3');