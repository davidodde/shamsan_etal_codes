function [cellpos,trac,modnum,aflow,polyrate,gactin,trec,Forcec,t,msd,sem,gof,rmc,traction,rgflow,modulenum,modulel,csl,gact,area,aratio]=...
    analyzeCMSoutputv1_0(tint,tanalysis,texc,nucr,mc,trec,Forcec,cellpos,polyrate,gactin,trac,aflow,modnum,sdist,mdist)
    
% Original code written by Benjamin Bangasser and Ghaidan Shamsan

% Oct 2017 Brian Castle created analysis function from original code and
% modified for efficiency and speed

    maxtind=find(trec,1,'last');
    exind=find(trec-texc*60>0,1,'first');
    
    cellpos = cellpos(:,exind+1:maxtind);
    trac = trac(exind+1:maxtind);
    modnum = modnum(exind+1:maxtind);
    aflow = aflow(exind+1:maxtind);
    polyrate = polyrate(exind+1:maxtind);
    gactin = gactin(exind+1:maxtind);
    trec = trec(exind+1:maxtind);
    Forcec = Forcec(:,exind+1:maxtind);
    
    % MSD and random motility coefficient (RMC) analysis
    celldisp = sqrt(diff(cellpos(1,:)).^2+diff(cellpos(2,:)).^2);
    jump_mask = celldisp>(1000*tint);
    if any(jump_mask(:))
        tmp1 = [0,diff(cellpos(1,:)).*jump_mask];tmp1=cumsum(tmp1);
        tmp2 = [0,diff(cellpos(2,:)).*jump_mask];tmp2=cumsum(tmp2);
        filter_cellpos = cellpos - [tmp1;tmp2];
    else
        filter_cellpos = cellpos;
    end
    
    cellpos = filter_cellpos(:,1:(tanalysis*(60/tint)):end);
    trac = trac(1:(tanalysis*(60/tint)):end);
    modnum = modnum(1:(tanalysis*(60/tint)):end);
    aflow = aflow(1:(tanalysis*(60/tint)):end);
    polyrate = polyrate(1:(tanalysis*(60/tint)):end);
    gactin = gactin(1:(tanalysis*(60/tint)):end);
    trec = trec(1:(tanalysis*(60/tint)):end);
    Forcec = Forcec(:,1:(tanalysis*(60/tint)):end);
    
    t = (trec-min(trec))/60+tanalysis; %convert to minutes
    [~,col] = size(cellpos);
    maxcol = 0;
    if col>maxcol;maxcol = col;end
    msd = zeros(1,col-1);
    sem = zeros(1,col-1);
    for i = 1:col-1
        xdif = cellpos(1,1:end-i)-cellpos(1,(1+i):end);
        ydif = cellpos(2,1:end-i)-cellpos(2,(1+i):end);
        
        sqdisp = xdif.^2+ydif.^2;
        sqdisp(isnan(sqdisp)) = [];
        msd(i) = mean(sqdisp);
        sem(i) = std(sqdisp)/sqrt(numel(sqdisp));
    end
    t = t(1:numel(msd));
    msd(sem==0 | isnan(sem)) = [];
    t(sem==0 | isnan(sem)) = [];
    sem(sem==0 | isnan(sem)) = [];
    
    if length(msd)>5;
        msd = msd*10^-6;
        sem = sem*10^-6;
        
        msdfun = fittype(@(D,x)4*D.*x);
        wght = 1./sqrt(sem);
        [fitresult,gof,~] = fit(t(1:ceil(end/2))',msd(1:ceil(end/2))',msdfun,'Weights',wght(1:ceil(end/2))',...
            'Lower',0,'Upper',1000,'StartPoint',(msd(ceil(end/2))/msd(2))./(t(ceil(end/2))/t(2)));
        D = fitresult.D;
    else
        D = NaN;
        msd = [];sem = [];
    end
    
    rmc = D; %value in um^2/min
    traction = mean(trac);
    rgflow = mean(aflow);
    modulenum = mean(modnum);
    modulel = mean(sdist-mdist);
    csl = mean(mdist);
    gact = mean(gactin);
    
    % cell spread area calculations
    pix = 65.2;
    maxmodlength = max(sdist-mdist);
    numpix = round(maxmodlength/pix)*4;
    polymask = zeros(numpix,numpix);
    [q,p] = size(polymask);
    
    for i = 1:numel(mc)
%         polytheta = mc(i).theta;
        polyx = mc(i).xsub(1);
        polyy = mc(i).xsub(2);
        
        tang = real(sqrt((polyx-cellpos(1,end)).^2+(polyy-cellpos(2,end)).^2-nucr.^2))+1;
        [xout,yout] = circcirc(cellpos(1,end),cellpos(2,end),nucr,polyx,polyy,tang);
        
        if isfinite(sum([xout yout]))
            tmpmaskx = ([xout,polyx]-cellpos(1,end))/pix+p/2;
            tmpmasky = ([yout,polyy]-cellpos(2,end))/pix+q/2;
            trimask = poly2mask(tmpmaskx,tmpmasky,q,p);
            polymask = polymask+trimask;
        end
    end
    
    nucentx=p/2;
    nucenty=q/2;
    [x,y] = meshgrid(-(nucentx-1):(p-nucentx),-(nucenty-1):(q-nucenty));
    nucmask=((x.^2+y.^2)<=(nucr/pix)^2);
    cellmask = nucmask+polymask;
    cellmask = im2bw(cellmask,0);
    
    stats = regionprops(cellmask,'Area','MajorAxisLength','MinorAxisLength');
    area = max(stats.Area)*(pix^2)*(1/1000)^2;
    aratio = max(stats.MajorAxisLength)./max(stats.MinorAxisLength);
end
    