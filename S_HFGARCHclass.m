%%%% This script runs exact Bayesian estimation and prediction from the
%%%% GARCH-type model with the option to include high-frequency
%%%% observations in the GARCH specifications. The model assumes Gaussian
%%%% errors, and order p=1, q=1.
%%%% Models: 'GARCH', 'GJR', 'GARCHRV', 'HFGARCH','HFGJR'
%%%% score: 'LS', 'CRPS', 'MSIS', 'CS10','CS20', 'CS80', 'CS90'
%%%% Inputs: yt = vector of returns of size Tx1
%%%         HFdat = vector of 5 minutes returns from previous day   (Tx78)
clear; clc;
addpath('HFGARCHclass_fn')
score='CS10'; %Note 'LS' corresponds to likelihood-based analysis.
model='GARCH'; %change model here

%forcast horizons
horz=[1 5 10 20]; %Enter the desired forecast horizon

%construct spline basis - static for all assets (B=5)
day=1; %change this for larger lags of HF data. Can go up to lag 21 in the sample data
x=1:(day*78); %for HFGARCH, only use a certain number of lags, with lag specified above
B=5;
W = bspline_basis2(x,B);

%MCMC blocking structure
nbasis = size(W,2);
switch model
    case 'GARCH'
        q=4;
    case 'GARCHRV'
        q=4;
    case 'GJR' 
        q=5;
    case 'HFGJR'
        q = 2*(nbasis+2)+3; %2*(nbasis+2) due to one spline for downside one for upside
    case 'HFGARCH'
        q=nbasis+3+2;
end

numb=5; %number of blocks
blk=repmat(floor(q/numb),1,numb);
if(sum(blk)<q)
    blk=[blk q-sum(blk)];
elseif(sum(blk)>q)
    blk=[blk(1:length(blk)-1) q-sum(blk(1:length(blk)-1))];
    if(blk(end)==0)
        blk=blk(1:length(blk)-1);
    end
end

%for models with q<5, sample parameter one at a time
if(strcmp(model,'GARCH')||strcmp(model,'GARCHRV'))
    blk=ones(1,q); 
    numb=length(blk);
end

%% Loading sample data file. 
    model
    dat=load('sample_data.mat');
    rdaily=dat.rdaily;
    num_eval=1; %evaluating one predictive density - change according to your analysis
    window=1500; %initial window size for estimation. if num_eval>1, the code will expand the window

    nhorz=length(horz);
    PHAT_MCMC = cell(num_eval,nhorz);  %Storing predictive density objects   
    efbar_MCMC_p = zeros(num_eval,78,nhorz);  %Storing the estimated weights   
    efbar_MCMC_n = zeros(num_eval,78,nhorz);
for h=1:nhorz
    tmph=horz(h);
    disp(['Specific Horizon h=' num2str(horz(h))])
    
    %grab the lag "h" HF data
    %rHF contains the past 21 lags of squared 5 mins returns.
    %the column is stacked by time: from oldest in time to newest in time
    [~,TM]=size(dat.rHF);
    start=TM-(tmph*78)+1;
    stop=TM-(tmph-1)*78;
    HFdat=dat.rHF(:,start:stop); %note that HF data is staced from beginning of day to end of day

    for it = 1:num_eval
        rng(1990)
        stper = window + (it-1);
        y_full = rdaily(1:stper);
        HF_lag=HFdat(1:stper,:);
        J = [5000 20000];
        %initial parameter value and RW step
        param = [mean(y_full) log(var(y_full)) norminv(0.5) zeros(1,q-3)];        
        step = ones(1,q); 

        switch score
            case 'LS'
                negloglikely = @(x) ll_HFGARCHclass_horz(x,y_full,HF_lag,W,model,tmph);
            case 'CRPS'
                wT = 2.3; %estimated from our initial analysis
                negloglikely = @(x) -wT*ll_CRPS_HFGARCHclass(x,y_full,HF_lag,W,model,tmph);
            case 'CS10'
                wT = 1;
                negloglikely = @(x) ll_LS_fsr_HFGARCH(x,y_full,HF_lag,W,0.1,model,tmph);
            case 'CS20'
                wT = 1;
                negloglikely = @(x) ll_LS_fsr_HFGARCH(x,y_full,HF_lag,W,0.2,model,tmph);
            case 'CS80'
                wT = 1;
                negloglikely = @(x) ll_LS_fsr_HFGARCH(x,y_full,HF_lag,W,0.8,model,tmph);
            case 'CS90'
                wT = 1;
                negloglikely = @(x) ll_LS_fsr_HFGARCH(x,y_full,HF_lag,W,0.9,model,tmph);
            case 'MSIS'
                wT = 1;
                negloglikely = @(x) -MSIS_HFGARCH(x,y_full,HF_lag,W,0.95,model,tmph);
        end

        %calculating log posterior
        logpostold = -negloglikely(param)+log_prior_HFGARCHclass(param,W,model);

        %initialize storage vectors for acceptances and parameters
        num_ac = zeros(1,q);
        acrate=zeros(1,q);
        store_par = zeros(J(2),q);

       %MCMC starts here - stage 1 is burn-in, only save posterior samples
       %from stage 2.
        for stage = 1:2
            for j =1:J(stage)
                %Parameter generation with randomized blocking
                [param,num_ac,logpostold] = gen_par_HFGARCHclass(param,negloglikely,step,num_ac,logpostold,blk,W,model);
                if stage==2
                    store_par(j,:) = param;
                end

                %Adapt the steps for RW-MH every 100 steps
                if mod(j,100)==0
                    if(stage==2) 
                        acrate=acrate+num_ac;
                    end
                    step = (num_ac>70).*step*(1.5)+(num_ac<30).*step*(1/1.5)+(num_ac>=30).*(num_ac<=70).*step;    %Step adapted to target acceptance between 30% and 70%
                    num_ac = zeros(1,q);
                end

                %Display iterations every 1000 steps
                if mod(j,1000)==0
                    disp(['Iteration = ' mat2str(j) '; OutEval = ' mat2str(it)])
                    % if stage==2
                    %     disp([' Running MH Acceptance = ' mat2str(acrate/j)])
                    % end
                end
            end
        end
        
        %thin the parameters for storage 
        store_par_thin = store_par(10:10:end,:);
    
        %Grabbing the HF data for prediction
        idx=(stper+1)-tmph+1:(stper+1);
        rHFh=dat.rHF(idx,(TM-78+1):TM);
        
        %Perform the prediction and save the resulting predictives
        [dist,efbar]=HFGARCHclass_predictHorz(y_full,HF_lag,rHFh,store_par_thin,W,model,tmph);
        PHAT_MCMC{it,h} = dist;
        if(strcmp(model,'HFGARCH'))
            efbar_MCMC_p(it,:,h)=efbar(:,1)';
            efbar_MCMC_n=[];
        elseif(strcmp(model,'HFGJR'))
            efbar_MCMC_p(it,:,h)=efbar(:,1)';
            efbar_MCMC_n(it,:,h)=efbar(:,2)';
        else
            efbar_MCMC_p=[];
            efbar_MCMC_n=[];
        end

        disp(['Out of sample period = ' num2str(it) '; h=' num2str(tmph) ' done!'])
    end

end

savename=[model '_' score '.mat'];
save(savename,'PHAT_MCMC','efbar_MCMC_p','efbar_MCMC_n');
disp(['ALL DONE!'])
