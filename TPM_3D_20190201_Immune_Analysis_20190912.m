%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 09/12/2019
% The code is designed to conduct a series of analysis on the output of the
% Brownian Dynamcis code with Immune Response
% It is based on the main time-sample based code of the original BD
% simulation, but designed to run without the redundancies of "sphere" etc. 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

tic   %to measure how long analysis takes time

clear a b ans cc cell icell centroidnew new_cell gg hh i j ii ii2 ij iscandid iscandidid icontact kk k dt m mm oo time overlap R_new R_newt V_newt V_new V_grow trytimes yy xyz_step xyz_tstep unitvect vect dd voltemp num_cells_previous num_tcells_previous alldistance 
%segregtion of tumor into seg number of cut thick shells
cut=50; % Size of analysis section cuts
intrvl=10; %[min] %sampling interval (should be longer than saving rate)
%as default, intrvl=tau/(init_cells+1)
%make sure intrvl>(tau/init_cells) else code crashes

t1indays=11; 
t1indaysw=t1indays;
t1=t1indays*24*60; %starting point [day]
t2indays=12;       %less than max time
t2indaysw=t2indays; 
t2=t2indays*24*60; %ending point [day]

%first t1 and last t2 [min] of searching time
SimTime=tsave(end)./(60*24);% Actual Simulated Time in days
Max_Time=maxtime/60/24; % Desired input Simulation Time in days

num_acr=25; % Numerical accuracy of motility fit: how many time-points?


 if rem(t1indaysw,1)~=0;
     t1indaysw=num2str(t1indaysw);
     t1indaysw = strrep(t1indaysw, '.', 'pt');
 else t1indaysw=num2str(t1indaysw);
  end
  
 if rem(t2indaysw,1)~=0;
     t2indaysw=num2str(t2indaysw);
     t2indaysw = strrep(t2indaysw, '.', 'pt');
 else t2indaysw=num2str(t2indaysw);
 end


%%%%%%%%%%%%%%%% Time Segmentation Analysis %%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

[m n]=size(tsave);
fixx=1; 
location=ones(1,1);
temporary=zeros(1,1);
cellcount=init_cells*ones(1,1); %discrete cell count

count=2; % I want the initial location and time be iteration 1 time 0
for i=1:m

    if fix(tsave(i)/intrvl)<fixx
        continue
    end
    
    fixx=fixx+1; %to check and make sure we are advancing in time
    location(count,1)=i;
    temporary(count,1)=tsave(i);
    cellcount(count,1)=numcellcount(i,2);
    count=count+1;
    
end
clear i m n fixx count 
%%%%%%%%%%%%%%%%%%%%%%%%%  End of time segmentation analysis %%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


%%%%%%%%%%%%%%%%%%%%%%    Motility Analysis    %%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%   setting dist1  and dist2 and msd0    %%%%%%%%%%%%%%%%%%%%
%%%%%%%%%% collecting ~15min intervals for Each cellz     %%%%%%%%%%%%
%%%%%%%%%%%%   More accurate for cells given birth to at the end %%%%%
%%% accuracy increased if samples in the original sim Collected with lesser
%%% stringency 1.05 and .95 of a given save point, plus the intrvl rate be
%%% increased as well, say 30min instead of the current 15 min   %%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%loc will give us the elemental location of the item in each matrix
%temp will store that point's time in its own respective Cellz
for i=1:num_cells
    cellz(i).loc=ones(1,1);
    cellz(i).temp=cellz(i).time(1);
end

for j=1:num_cells
  fixx=fix(cellz(j).time(1)/intrvl)+1;  %necessary; else the first cell
  %crash becaue time starts from 0 and jumps to 100 so no 15 in between
  count=2; % I want the initial location and time be 1 and birthtime
  %and THEN, measure 15 min intervals from that
  clear i m n
  [m n]=size(cellz(j).time);
  
  for i=1:n

    if fix(cellz(j).time(i)/intrvl)<fixx
        continue
    end
    
    fixx=fixx+1; %to check and make sure we are advancing in time
    cellz(j).loc(count,1)=i;
    cellz(j).temp(count,1)=cellz(j).time(i);
    count=count+1;
  end
end
clear i j m n fixx count 
 
%{
%%%%%%%%%%%%%%%  Initialization for dist1 dist2   %%%%%%%%%%%%%%%%%%%%%
count=0; countid=1; %to count the actual id and cellz size sample
for j=1:num_cells
    
    clear countingt1 countingt2 m n t1loc t2loc t1loctemp t2loctemp
    
%     msdx0(j)=0; msdy0(j)=0; msdz0(j)=0; %need to have these created 
%     %else it would try to access something which is not there: Error!
    
    [m n]=size(cellz(j).temp);
    
    countingt1=zeros(1,m);
    countingt2=zeros(1,m);
        
    if cellz(j).temp(1) < t2  
        
        cellz(j).included=1;
        count=count+1; %since not ALL cells will be included in analysis
        countid(count,1)=j;
        clear check1 check2
        for i=1:m
            
            check1=cellz(j).temp(i)/t1;
            check2=cellz(j).temp(i)/t2;
            countingt1(1,i)=fix(check1);
            countingt2(1,i)=fix(check2);
        end
        
        t1loctemp=find(countingt1==1,1,'first');
        t2loctemp=find(countingt2==1,1,'first');

        if isempty(t1loctemp)
            t1loctemp=find(countingt1>=2,1,'first'); %sometimes it is empty
            %so it might have started from a larger value
        end
        
        if isempty(t2loctemp)
            t2loctemp=find(countingt2>=2,1,'first'); 
        end
        
               t1loc = cellz(j).loc(t1loctemp);
               t2loc = cellz(j).loc(t2loctemp);
               %this will tell me, from the TEMP data (saved intrvl time)
               %wehre in the Actuall TIME to be looking for stuff
        
            sdx0(j)=cellz(j).centroid(1,t1loc); %they will be included
            sdy0(j)=cellz(j).centroid(2,t1loc);
            sdz0(j)=cellz(j).centroid(3,t1loc);
            %
            tsd0(j)=cellz(j).time(t1loc); %to subtract from main time
            
            
            
            
    %%%%%%%%%%%%%%    Only done for cells which included in RMC  %%%%%%%%%
    
    clear m n put put2 k

    k=0; 
    
    %initializing for directionality etc...
%     dist1(count).x0s(1)=0;dist1(count).y0s(1)=0;dist1(count).z0s(1)=0;
    dist1(count).x0absz(1)=0;
    dist1(count).y0absz(1)=0;
    dist1(count).z0absz(1)=0;
    
    dist2(count).xmoveabsz(1)=0;
    dist2(count).ymoveabsz(1)=0;
    dist2(count).zmoveabsz(1)=0;
    dist2(count).rmoveabsz(1)=0;
    
    
    for n=t1loctemp:t2loctemp-1  %one less step than total permissble steps
        
        put=cellz(j).loc(n);
        put2=cellz(j).loc(n+1);
        
        
        k=k+1; 
            dist2(count).t(k) = cellz(j).time(put);
            dist2(count).vol(k) = cellz(j).vol(put);
            dist2(count).identify=j;  %to identify which cell was added
            dist2(count).t1loc = t1loc;
            dist2(count).t2loc = t2loc;
            dist2(count).t1loctemp = t1loctemp;
            dist2(count).t2loctemp = t2loctemp;
            
            dist2(count).delt(k) = cellz(j).time(put2)-cellz(j).time(put);  %might be useful for instant velocities
            dist2(count).rmove(k) = sqrt(( (cellz(j).centroid(1,put) - cellz(j).centroid(1,put2) ).^2  +  (cellz(j).centroid(2,put) - cellz(j).centroid(2,put2) ).^2  +  (cellz(j).centroid(3,put) - cellz(j).centroid(3,put2) ).^2 ))  ; 
            dist2(count).xmove(k) = ( cellz(j).centroid(1,put2) - cellz(j).centroid(1,put) ); %deltaX @ each timepoint
            dist2(count).ymove(k) = ( cellz(j).centroid(2,put2) - cellz(j).centroid(2,put) );
            dist2(count).zmove(k) = ( cellz(j).centroid(3,put2) - cellz(j).centroid(3,put) );
            
%             dist2(count).xmoveabs(k) = abs(( cellz(j).centroid(1,put2) - cellz(j).centroid(1,put) ));%abs deltaX @ each timepoint
%             dist2(count).ymoveabs(k) = abs(( cellz(j).centroid(2,put2) - cellz(j).centroid(2,put) ));
%             dist2(count).zmoveabs(k) = abs(( cellz(j).centroid(3,put2) - cellz(j).centroid(3,put) ));
            
            dist2(count).xmoveabsz(k+1) =  dist2(count).xmoveabsz(k) + abs(dist2(count).xmove(k));%sum abs deltaX @ each timepoint back to t0
            dist2(count).ymoveabsz(k+1) =  dist2(count).ymoveabsz(k) + abs(dist2(count).ymove(k));
            dist2(count).zmoveabsz(k+1) =  dist2(count).zmoveabsz(k) + abs(dist2(count).zmove(k));
            dist2(count).rmoveabsz(k+1) =  dist2(count).rmoveabsz(k) + dist2(count).rmove(k);
            
            

            
            dist1(count).t(k) = cellz(j).time(put);
            dist1(count).vol(k) = cellz(j).vol(put);
            dist1(count).identify=j; 
            dist1(count).tsd(k) = cellz(j).time(put)- tsd0(j) ; %time-time0 for SD
            dist1(count).t1loc = t1loc;
            dist1(count).t2loc = t2loc;
            
            dist1(count).delt(k) = cellz(j).time(put2)-cellz(j).time(put);
            dist1(count).r(k) = sqrt(( ( cellz(j).centroid(1,put) ).^2  +  ( cellz(j).centroid(2,put) ).^2  +  ( cellz(j).centroid(3,put) ).^2  )) ; %R at each location from 0,0,0 NOT MSD
            dist1(count).rx(k) = ( cellz(j).centroid(1,put) ) ;
            dist1(count).ry(k) = ( cellz(j).centroid(2,put) ) ;
            dist1(count).rz(k) = ( cellz(j).centroid(3,put) ) ;
            
            
            %calculate relative squared displacement for each timepoint
            dist1(count).x(k)   = (cellz(j).centroid(1,put)- sdx0(j)).^2 ; %SD_x
            dist1(count).y(k)   = (cellz(j).centroid(2,put)- sdy0(j)).^2 ; %SD_y
            dist1(count).z(k)   = (cellz(j).centroid(3,put)- sdz0(j)).^2 ; %SD_z
            dist1(count).xyz(k) = dist1(count).x(k) + dist1(count).y(k) + dist1(count).z(k) ; %SD
            
            
            dist1(count).x0(k)  = (cellz(j).centroid(1,put)- sdx0(j)) ; %x_x0
            dist1(count).y0(k)  = (cellz(j).centroid(2,put)- sdy0(j)) ; %y_y0
            dist1(count).z0(k)  = (cellz(j).centroid(3,put)- sdz0(j)) ; %z_z0
%             dist1(count).xyzr(k)= ( dist1(count).x0(k).^2 + dist1(count).y0(k).^2 + dist1(count).z0(k).^2 ).^0.5  ; %R-R0 @ each time
            
%             dist1(count).x0s(k+1)  = dist1(count).x0s(k) + dist1(count).x0(k) ; %sum x_x0 %later move from 2:end
%             dist1(count).y0s(k+1)  = dist1(count).y0s(k) + dist1(count).y0(k) ;
%             dist1(count).z0s(k+1)  = dist1(count).z0s(k) + dist1(count).z0(k) ;
            
%             dist1(count).x0abs(k)  = abs((cellz(j).centroid(1,put)- sdx0(j))) ; %x_x0 abs
%             dist1(count).y0abs(k)  = abs((cellz(j).centroid(2,put)- sdy0(j))) ; %y_y0 abs
%             dist1(count).z0abs(k)  = abs((cellz(j).centroid(3,put)- sdz0(j))) ; %z_z0 abs
            
            dist1(count).x0absz(k+1) = dist1(count).x0absz(k) + abs(dist1(count).x0(k)); %sum x_x0 abs %later from 2:end
            dist1(count).y0absz(k+1) = dist1(count).y0absz(k) + abs(dist1(count).y0(k));
            dist1(count).z0absz(k+1) = dist1(count).z0absz(k) + abs(dist1(count).z0(k));

            %%%%  for directional persistence Ghaidan's idea
            if dist2(count).xmoveabsz(k+1)~=0 %cell was Not stationary
                dist2(count).xprst(k) = abs(dist1(count).x0(k))./dist2(count).xmoveabsz(k+1); %abs x-x0 / abs sum DeltaX(from t0) at Each timepoint
            elseif dist2(count).xmoveabsz(k+1)==0 %cell was stationary
                dist2(count).xprst(k) = nan;
            end
            if dist2(count).ymoveabsz(k+1)~=0 
                dist2(count).yprst(k) = abs(dist1(count).y0(k))./dist2(count).ymoveabsz(k+1); 
            elseif dist2(count).ymoveabsz(k+1)==0
                dist2(count).yprst(k) = nan;
            end
            if dist2(count).zmoveabsz(k+1)~=0 
                dist2(count).zprst(k) = abs(dist1(count).z0(k))./dist2(count).zmoveabsz(k+1); 
            elseif dist2(count).zmoveabsz(k+1)==0
                dist2(count).zprst(k) = nan;
            end
            if dist2(count).rmoveabsz(k+1)~=0 
                dist2(count).rprst(k) = abs( dist1(count).xyz(k).^0.5 )./dist2(count).rmoveabsz(k+1); 
            elseif dist2(count).rmoveabsz(k+1)==0
                dist2(count).rprst(k) = nan;
            end
            %%%%%

            
            
            
    end
                      clear sizecell
                                 sizecell=k;
    %Adherence to a straight path
            dist2(count).sumxmove=sum(dist2(count).xmove);
            dist2(count).sumymove=sum(dist2(count).ymove);
            dist2(count).sumzmove=sum(dist2(count).zmove);
            dist2(count).sumrmove=sum(dist2(count).rmove);
            
            dist2(count).abssumxmove=sum(abs(dist2(count).xmove));
            dist2(count).abssumymove=sum(abs(dist2(count).ymove));
            dist2(count).abssumzmove=sum(abs(dist2(count).zmove));
            
            dist2(count).purexmove=dist1(count).rx(end)-dist1(count).rx(1);
            dist2(count).pureymove=dist1(count).ry(end)-dist1(count).ry(1);
            dist2(count).purezmove=dist1(count).rz(end)-dist1(count).rz(1);
            
            dist2(count).abspurexmove=abs(dist1(count).rx(end)-dist1(count).rx(1));
            dist2(count).abspureymove=abs(dist1(count).ry(end)-dist1(count).ry(1));
            dist2(count).abspurezmove=abs(dist1(count).rz(end)-dist1(count).rz(1));
            
            %%%%%%  according to Arja's paper  %should be done for the
            %%%%%%  whole span of t2-t1
            if sizecell>1 %directionality sumDeltaX/sumAbsDeltaX etc...
                
                
            %%%%% overall direction of movement analysis
            dist1(count).xyzval =sqrt(( (dist1(count).rx(end)-dist1(count).rx(1)).^2 + (dist1(count).ry(end)-dist1(count).ry(1)).^2 + (dist1(count).rz(end)-dist1(count).rz(1)).^2 ));
            %delta Movement t1 t2
            dist1(count).xyzvect(1) = (dist1(count).rx(end)-dist1(count).rx(1))./dist1(count).xyzval;
            dist1(count).xyzvect(2) = (dist1(count).ry(end)-dist1(count).ry(1))./dist1(count).xyzval;
            dist1(count).xyzvect(3) = (dist1(count).rz(end)-dist1(count).rz(1))./dist1(count).xyzval;
            %vector at t1
            dist1(count).rvect1(1) = dist1(count).rx(1)./dist1(count).r(1);
            dist1(count).rvect1(2) = dist1(count).ry(1)./dist1(count).r(1);
            dist1(count).rvect1(3) = dist1(count).rz(1)./dist1(count).r(1);
            
            dist1(count).DRdegR0 = acosd(  dot(dist1(count).xyzvect,dist1(count).rvect1)./(norm(dist1(count).xyzvect).*norm(dist1(count).rvect1))  );
            DRdegR0(count,1) = dist1(count).identify;
            DRdegR0(count,2) = dist1(count).DRdegR0;
            %%%%%%%%%%%%
                
                
                if dist2(count).abssumxmove~=0
                         dist2(count).drc(1)=dist2(count).sumxmove/dist2(count).abssumxmove;
                elseif dist2(count).abssumxmove==0
                         dist2(count).drc(1)=nan;
                end
                if dist2(count).abssumymove~=0
                         dist2(count).drc(2)=dist2(count).sumymove/dist2(count).abssumymove;
                elseif dist2(count).abssumymove==0
                         dist2(count).drc(2)=nan;
                end
                if dist2(count).abssumzmove~=0
                         dist2(count).drc(3)=dist2(count).sumzmove/dist2(count).abssumzmove;
                elseif dist2(count).abssumzmove==0
                         dist2(count).drc(3)=nan;
                end
                
            elseif sizecell<=1
                         dist2(count).drc_x=nan;dist2(count).drc_y=nan;dist2(count).drc_z=nan;
                         dist1(count).xyzvect=nan;dist1(count).rvect1=nan;
            end
            %%%%%%%%%%%%    
            

            
            
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      
    
    elseif cellz(j).temp(1) > t2
        
        cellz(j).included=0; %to know if included in RMC analysis
        
    end
     
    clear  countingt1 countingt2 m n t1loc t2loc put put2 m n k i j 
    
end
   totcellzincluded=count; %whichever many cells were included
   clear count i j k m n
%%%%%%%%%%%%%%%%%  End of Initialization dist1 dist2 %%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%}

%%%%%%%%%%%%%%%%%%%%%%%%   for BLI best approximation so far  %%%%%%%%%
%%%%%%%%%%%%%%%    ALL cells    sampled HALF a Day 12*60 min in tsamp
%%%%%%%%%%%%%%%    original code %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clear k1 k2 m n 
[m n]=size(cellz(1).centroid); %start from largest possible required array
%assuming each location is saved in a tsamp (maybe 5 min) interval, we
%create quarter of a day location saving grids of ALL cells WHENEVER

allxposs=NaN(num_cells,ceil(n/(6*60/tsamp)));
allyposs=NaN(num_cells,ceil(n/(6*60/tsamp)));
allxyposs=NaN(num_cells,ceil(n/(6*60/tsamp)));
allzposs=NaN(num_cells,ceil(n/(6*60/tsamp)));
allrposs=NaN(num_cells,ceil(n/(6*60/tsamp)));
alltime=NaN(num_cells,ceil(n/(6*60/tsamp)));

clear m n 

for k1=1:num_cells
        %each location is sampled at tsamp interval in the original code
    clear m n 
    [m n]=size(cellz(k1).centroid); %1xblah   m is 3 in this case
    counter=ceil(n/(6*60/tsamp));%this gives Quarter a day interval saves of the original saved time
          %assuming each location is saved in a tsamp (maybe 5 min) interval
     saveme=floor(6*60/tsamp);
     count=1;
    for k2=n:-saveme:1 %code to give them from last to first
          if (cellz(k1).apoptose==0)  || ( (cellz(k1).apoptose==1) && (cellz(k1).contactt(end)>cellz(k1).time(1,k2)) ) %apoptosed cells will not be counted to have position at that time point
          allxposs(k1,count) = cellz(k1).centroid(1,k2);
          allyposs(k1,count) = cellz(k1).centroid(2,k2);
          allzposs(k1,count) = cellz(k1).centroid(3,k2);
          allxyposs(k1,count)= real(sqrt((cellz(k1).centroid(1,k2).^2 + cellz(k1).centroid(2,k2).^2))) ;
          allrposs(k1,count) = real(sqrt((cellz(k1).centroid(1,k2).^2 + cellz(k1).centroid(2,k2).^2 + cellz(k1).centroid(3,k2)))) ;
          alltime(k1,count) = cellz(k1).time(1,k2);

          count=count+1; %in count=1, closest to initial value (not exactl initial time)
          end
    end
    
end

clear k1 k2 look m n check1 check2 saveme
%for some reason matlab needs an extra column to FLIP it! lol
allxposs=fliplr(allxposs); %flip to have them back : first to last 
allyposs=fliplr(allyposs);
allxyposs=fliplr(allxyposs);
allzposs=fliplr(allzposs);
allrposs=fliplr(allrposs);
alltime=fliplr(alltime);

DayNumber=sum(~isnan(allxposs));
DayTime=(nanmean(alltime))./(60*24); %Sampled Time Days

%%%%%%%%%%%%  Calculating time and location of percentiles of cancers %%%%
smalltime=nanmean(alltime)'; %for wider gap analysis
bigtime=numcellcount(:,1)./(60*24); %lazy...convert it to dat
percentiles = prctile(allrposs,[50 90 95 99.9],1)';
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%



%%%%%%%%%%  Location of Tcells  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clear k1 k2 m n 
[m n]=size(icellz(1).centroid); %start from largest possible required array
%assuming each location is saved in a tsamp (maybe 5 min) interval, we
%create quarter of a day location saving grids of ALL cells WHENEVER

allxposst=NaN(num_tcells,ceil(n/(6*60/tsamp)));
allyposst=NaN(num_tcells,ceil(n/(6*60/tsamp)));
allxyposst=NaN(num_tcells,ceil(n/(6*60/tsamp)));
allzposst=NaN(num_tcells,ceil(n/(6*60/tsamp)));
allrposst=NaN(num_tcells,ceil(n/(6*60/tsamp)));
alltimet=NaN(num_tcells,ceil(n/(6*60/tsamp)));

clear m n 

for k1=1:num_tcells
        %each location is sampled at tsamp interval in the original code
    clear m n 
    [m n]=size(icellz(k1).centroid); %1xblah   m is 3 in this case
    counter=ceil(n/(6*60/tsamp));%this gives Quarter a day interval saves of the original saved time
          %assuming each location is saved in a tsamp (maybe 5 min) interval
     saveme=floor(6*60/tsamp);
     count=1;
    for k2=n:-saveme:1 %code to give them from last to first
          if (icellz(k1).exhaust==0)  || ( (icellz(k1).exhaust==1) && (icellz(k1).exhaustt>icellz(k1).time(1,k2)) ) %apoptosed cells will not be counted to have position at that time point
          allxposst(k1,count) = icellz(k1).centroid(1,k2);
          allyposst(k1,count) = icellz(k1).centroid(2,k2);
          allzposst(k1,count) = icellz(k1).centroid(3,k2);
          allxyposst(k1,count)= real(sqrt((icellz(k1).centroid(1,k2).^2 + icellz(k1).centroid(2,k2).^2))) ;
          allrposst(k1,count) = real(sqrt((icellz(k1).centroid(1,k2).^2 + icellz(k1).centroid(2,k2).^2 + icellz(k1).centroid(3,k2)))) ;
          alltimet(k1,count) = icellz(k1).time(1,k2);

          count=count+1; %in count=1, closest to initial value (not exactl initial time)
          end
    end
    
end

clear k1 k2 look m n check1 check2 saveme
%for some reason matlab needs an extra column to FLIP it! lol
allxposst=fliplr(allxposst); %flip to have them back : first to last 
allyposst=fliplr(allyposst);
allxyposst=fliplr(allxyposst);
allzposst=fliplr(allzposst);
allrposst=fliplr(allrposst);
alltimet=fliplr(alltimet);

DayNumbert=sum(~isnan(allxposst));
DayTimet=(nanmean(alltimet))./(60*24); %Sampled Time Days

%%%%%%%%%%%%  Calculating time and location of percentiles of cancers %%%%
smalltimet=nanmean(alltimet)'; %for wider gap analysis
%bigtime=numcellcount(:,1)./(60*24); %lazy...convert it to dat
percentilest = prctile(allrposst,[50 90 95 99.9],1)';
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%






%%%%%%%%%%%%%%%%  Locations Estimated   %%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%5  Segmentation for BLI analysis
%{
%creating cuts that will tell us how many segments 2D and 3D we have 
rmax_3D_end=(max((dist3(:,1))));
rmax_2D_end=(max((dist3(:,5))));
num_cuts=ceil(rmax_3D_end./cut);
num_cuts_bli=ceil(rmax_2D_end./cut);

cut3D=0:cut:num_cuts*cut; %generating the actual length of the cuts
cut2D=0:cut:num_cuts_bli*cut;

for ii=1:length(cut3D)-1;
tmp1=cut3D(ii)<dist3(:,1);
tmp2=dist3(:,1)<cut3D(ii+1);
num_cells_3D_shell(ii)=sum((tmp1+tmp2)==2);
end
num_cells_3D_shell(length(cut3D))=0; %assuming ZERO cells beyond the edge of the MAX
clear tmp1 tmp2 

for ii=1:length(cut2D)-1;
tmp1=cut2D(ii)<dist3(:,5);
tmp2=dist3(:,5)<cut2D(ii+1);
num_cells_2D_cylin(ii)=sum((tmp1+tmp2)==2);
end
num_cells_2D_cylin(length(cut2D))=0; %assuming ZERO cells beyond the edge of the MAX
clear tmp1 tmp2 dist3

%%%%%%   Analyzing Volume Fraction  and Surface Fraction   %%%%%%%%%%%%
 seg_vol_numbased=(4/3)*pi*(cut3D(2:end).^3-cut3D(1:end-1).^3); %um^3
 seg_vol_numbased(length(seg_vol_numbased)+1)=0; %no cells there, let it know
 seg_volnumdens_numbased=num_cells_3D_shell./seg_vol_numbased;
 seg_volfrac_numbased=seg_volnumdens_numbased.*(4/3*pi*r.^3);

 seg_surf_numbased=pi*(cut2D(2:end).^2-cut2D(1:end-1).^2); %um^2
 seg_surf_numbased(length(seg_surf_numbased)+1)=0;
 seg_surfnumdens_numbased=num_cells_2D_cylin./seg_surf_numbased;
 seg_surffrac_numbased=seg_surfnumdens_numbased.*(4/3*pi*r.^3);

%%%%%%%%%%%%   now we know how many cells in each section   %%%%%%%%%%%%%%%
%how about at time t1 and t2 to get a course of time evolution?


%%%%%%%%% for t1 
rt1_3D=(max((rposs(:,1))));
rt1_2D=(max((xyposs(:,1))));
num_cuts_t1=ceil(rt1_3D./cut);
num_cuts_bli_t1=ceil(rt1_2D./cut);

cut3Dt1=0:cut:num_cuts_t1*cut; %generating the actual length of the cuts
cut2Dt1=0:cut:num_cuts_bli_t1*cut;

for ii=1:length(cut3Dt1)-1;
tmp1=cut3Dt1(ii)<rposs(:,1);
tmp2=rposs(:,1)<cut3Dt1(ii+1);
tmp3=((tmp1+tmp2)==2);
actual_vol_t1(ii)=nansum(volposs(:,1).*tmp3,1);
num_cells_3D_shell_t1(ii)=sum((tmp1+tmp2)==2);
end
num_cells_3D_shell_t1(length(cut3Dt1))=0; %assuming ZERO cells beyond the edge of the MAX
actual_vol_t1(length(cut3Dt1))=0;
volt13D=sum(volposs(:,1));
clear tmp1 tmp2 tmp3

for ii=1:length(cut2Dt1)-1;
tmp1=cut2Dt1(ii)<xyposs(:,1);
tmp2=xyposs(:,1)<cut2Dt1(ii+1);
num_cells_2D_cylin_t1(ii)=sum((tmp1+tmp2)==2);
end
num_cells_2D_cylin_t1(length(cut2Dt1))=0; %assuming ZERO cells beyond the edge of the MAX
clear tmp1 tmp2 

 seg_vol_t1=(4/3)*pi*(cut3Dt1(2:end).^3-cut3Dt1(1:end-1).^3); %um^3
 seg_vol_t1(length(seg_vol_t1)+1)=0; %no cells there, let it know
 seg_actual_volfrac_t1=actual_vol_t1./seg_vol_t1;   
%  figure(103)
%  plot(cut3Dt1(:),seg_actual_volfrac_t1(:))



%%%%%%%%%%   end of t1

%%%%%%%%% for t2 
rt2_3D=(max((rposs(:,end))));
rt2_2D=(max((xyposs(:,end))));
num_cuts_t2=ceil(rt2_3D./cut);
num_cuts_bli_t2=ceil(rt2_2D./cut);

cut3Dt2=0:cut:num_cuts_t2*cut; %generating the actual length of the cuts
cut2Dt2=0:cut:num_cuts_bli_t2*cut;

for ii=1:length(cut3Dt2)-1;
tmp1=cut3Dt2(ii)<rposs(:,end);
tmp2=rposs(:,end)<cut3Dt2(ii+1);
tmp3=((tmp1+tmp2)==2);
actual_vol_t2(ii)=nansum(volposs(:,end).*tmp3,1);
num_cells_3D_shell_t2(ii)=sum((tmp1+tmp2)==2);
end
num_cells_3D_shell_t2(length(cut3Dt2))=0; %assuming ZERO cells beyond the edge of the MAX
actual_vol_t2(length(cut3Dt2))=0;
volt23D=sum(volposs(:,end));
clear tmp1 tmp2 tmp3

for ii=1:length(cut2Dt2)-1;
tmp1=cut2Dt2(ii)<xyposs(:,end);
tmp2=xyposs(:,end)<cut2Dt2(ii+1);
num_cells_2D_cylin_t2(ii)=sum((tmp1+tmp2)==2);
end
num_cells_2D_cylin_t2(length(cut2Dt2))=0; %assuming ZERO cells beyond the edge of the MAX
clear tmp1 tmp2 

 seg_vol_t2=(4/3)*pi*(cut3Dt2(2:end).^3-cut3Dt2(1:end-1).^3); %um^3
 seg_vol_t2(length(seg_vol_t2)+1)=0; %no cells there, let it know
 seg_actual_volfrac_t2=actual_vol_t2./seg_vol_t2;   
%  figure(104)
%  plot(cut3Dt2(:),seg_actual_volfrac_t2(:))

%%%%%%%%%%   end of t2
%}


%%%%%%%    Estimating the location and Time of Cancer cell Death  %%%%%%%
count=0;
DeathR=zeros(1,1); %Location of cancer cell death Radius um
DeathT=zeros(1,1); %time of cancer cell death Day
for i=1:num_cells
   if cellz(i).apoptose==1
      
       count=count+1;
       DeathR(count,1)=abs(sqrt((sum(cellz(i).contactr(:,end).^2))));
       DeathT(count,1)=cellz(i).contactt(end)./(60*24);
       Deathid(count,1)=i;
   end
    
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%    Estimating the location and Time of Tcell exhaustion  %%%%%%%
count=0;
ExR=zeros(1,1); %Location of cancer cell death Radius um
ExT=zeros(1,1); %time of cancer cell death Day
for i=1:num_tcells
   if icellz(i).exhaust==1
      
       count=count+1;
       ExR(count,1)=abs(sqrt((sum(icellz(i).exhaustr(:).^2))));
       ExT(count,1)=icellz(i).exhaustt./(60*24);
       Exid(count,1)=i;
   end
    
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%   Birth Location and Time    ALL TIME   %%%%%%%%%%%%
 for i=1:num_cells

      %insert Calculated Time and Location of Birth in Days
      Birth(i,1)=cellz(i).birthloc(1,1);
      Birth(i,2)=cellz(i).birthloc(2,1);
      Birth(i,3)=cellz(i).birthloc(3,1);
      Birth(i,4)=sqrt(Birth(i,1).^2 + Birth(i,2).^2 + Birth(i,3).^2);
      Birth(i,5)=cellz(i).birthtime./(60*24);
      
       if cellz(i).apoptose==1
           Birth(i,6)=abs(sqrt((sum(cellz(i).contactr(:,end).^2))));
           Birth(i,7)=cellz(i).contactt(end)./(60*24);
       elseif cellz(i).apoptose==0
           Birth(i,6)=NaN;
           Birth(i,7)=NaN;
       end
      
      
 end 
 for i=1:num_tcells

      %insert Calculated Time and Location of Birth in Days
      Birtht(i,1)=icellz(i).birthloc(1,1);
      Birtht(i,2)=icellz(i).birthloc(2,1);
      Birtht(i,3)=icellz(i).birthloc(3,1);
      Birtht(i,4)=sqrt(Birtht(i,1).^2 + Birtht(i,2).^2 + Birtht(i,3).^2);
      Birtht(i,5)=icellz(i).birthtime./(60*24);
      
       if icellz(i).exhaust==1
           Birtht(i,6)=abs(sqrt((sum(icellz(i).exhaustr(:).^2))));
           Birtht(i,7)=icellz(i).exhaustt./(60*24);
       elseif icellz(i).exhaust==0
           Birtht(i,6)=NaN;
           Birtht(i,7)=NaN;
       end
      
 end
%%%%%%%%%%%%%%%%%%   End of Birth and Location Time  %%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%   Finding time and location of interception  %%%%%%%%
count=0;
for i=1:num_cells
    
    if numel(cellz(i).contactt)~=1
       
        count=count+1;
        interceptid(count,1)=i;
        qwe=numel(cellz(i).contactt);
        interceptt(count,1:qwe-1)=cellz(i).contactt(2:end);
                for j=2:qwe
                    interceptr(count,j-1)=abs(sqrt((sum(cellz(i).contactr(:,j).^2))));
                end
        
    end
    
end

interceptt(interceptt==0)=NaN;
interceptr(interceptr==0)=NaN;
%change to column format and sort ascending
intr=interceptr';
intt=interceptt';
intrz=reshape(intr,[],1);
inttz=reshape(intt,[],1);
intrz=sort(intrz,1);
inttz=sort(inttz,1);
intrz(isnan(intrz))=[];
inttz(isnan(inttz))=[];
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear cell icell xyz_step xyz_tstep whereis whichis vect voltemp volcollisions V_newt V_new V_growt_orig V_growt V_grow V_grow_orig V0 V0t unitvect trytimes thiscell synapsedcell R_new R_newt MSD MSDt kk k j i ii j2 loopcounter father divcollisions collisions a b broken coundcheck cellisyn

%finalize saving
  filename=sprintf('TPM_3D_Immune_20190912_nrasAnalysis_Diff_%s_Prolif_%s_tau_%s_trial_%d',Diff,Prolif,tauu,trial);
  save(filename,'-v7.3');
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%