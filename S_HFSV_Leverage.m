clear
rng(1990)
addpath('HFSVclass_fn');
load('sample_data.mat');
%%%Defining starting sample and number of out-of-sample evaluations
stper_start = 1500;
n_out_eval = size(rdaily,1)-stper_start;
y = rdaily;
HFdat=rHF(:,(end-78+1):end);

%%%Defining spline
x=1:78; %for HFSV, we only accommodate 1 lag.
B=5;
W = bspline_basis2(x,B);
W = W -mean(W); %demea for identification in HFSV


horz_all = [1 5 10 20];  %Targetting horizon.
nhorz = length(horz_all);


% This predictive uses average RV for long horizon predictions
PHAT_MCMC = cell(n_out_eval,nhorz);  %Storing predictive density objects
efbar_MCMC_p = zeros(n_out_eval,78,nhorz);  %Storing the fitted weights
efbar_MCMC_n = zeros(n_out_eval,78,nhorz);  %Storing the fitted weights

for it = n_out_eval
    stper = stper_start + (it-1);
    y_full = y(1:stper);
    HF_lag=HFdat(1:stper,:);
    T = length(y_full);
    J=[5000 20000]; %burnin and sampling period
    % initialize the Markov chain state, and any state dependent terms
    htp1 = zeros(J(2),nhorz);  % store h_{t+1}
    muhorz = zeros(J(2),nhorz);  % store h_{t+1}
    for horzi = 1:nhorz
        horz = horz_all(horzi);
        sumW=zeros(78,2);
         % initialize the Markov chain state, and any state dependent terms
        rhoh = 0.8;
        sig2h = 0.1;
        hbar = -3;
        rhoHF1 = 0.2;
        rhoHF2 = 0.1;
        mu=0; %set to zero
        logtau2 = [0;0];
        psit = [0;0];
        h=zeros(size(y_full)); %set to (log) marginal unit variance- not sure if good initial value
        c = zeros(2*size(W,2),1);

        store_psi = zeros(J(2),20); % psi=[rhoh sig2h hbar mu c tau2 psi rhoHF1 rhoHF2]
        store_h = zeros(J(2),T);  % store exp(h_t/2)
        num_ac = zeros(1,2*B+4);
        step = ones(1,2*B+4);
        acrate=zeros(1,2*B+4);

        % sampling scheme
        logHFterm1 = log(mean(HF_lag,2));
        logHFterm2 = log(mean(HF_lag,2));
        Indy = (y_full(1:end-1)-mu)>=0;
        IndyLHF1 = ([0.5; Indy]).*logHFterm1;
        IndyLHF2 = ([0.5; ~Indy]).*logHFterm2;
        for l=1:2
            for j=1:J(l)
                % sample h
                h = genh_HF(y_full-mu,h,0,rhoh,sig2h,hbar,rhoHF1*IndyLHF1+rhoHF2*IndyLHF2,horz);

                % sample rhoh, sigh, hbar
                [rhoh,sig2h,hbar,rhoHF1,rhoHF2] = genhparam_Lev(rhoh,hbar,h,rhoHF1,rhoHF2,IndyLHF1,IndyLHF2,horz);

                % sample mu----> Prior is N(0;1/s), cond posterior is N(V*sum(yt/exp(ht)),V) with V = 1/(s+sum(exp(-ht)))
                V = 1/(sum(exp(-h)));
                mu = randn*sqrt(V)+V*sum(y_full./exp(h));

                % sample c-----> Sampling spline coefficients
                [c,logtau2,psit,logHFterm1,logHFterm2,num_ac] = genc_Lev(HF_lag,W,h,rhoh,sig2h,hbar,c,logtau2,psit,rhoHF1,rhoHF2,step,num_ac,Indy,horz);
                IndyLHF1 = ([0.5; Indy]).*logHFterm1;
                IndyLHF2 = ([0.5; ~Indy]).*logHFterm2;

                % collect and tidy
                if(mod(j,1000)==0)
                    disp(['Sampling stage ' num2str(l) ', iteration number ' num2str(j) ', horizon ' mat2str(horz)] );
                end
                if l==2
                    c1 = c(1:B);
                    c2 = c((B+1):(2*B));
                    expWc1 = exp(W*c1);
                    expWc2 = exp(W*c2);
                    sumW=sumW+[expWc1 expWc2];

                    logHF1 = log(sum(HFdat(stper+2-horz:stper+1,:).*(expWc1'),2));
                    logHF2 = log(sum(HFdat(stper+2-horz:stper+1,:).*(expWc2'),2));
                    Indyit = (y_full((end+1-horz):end)-mu)>=0;
                    ht = h(end);
                    for s = 1:horz
                        logHF1s = logHF1(s).*Indyit(s);
                        logHF2s = logHF2(s).*(~Indyit(s));
                        ht = hbar+rhoh*(ht-hbar)+rhoHF1*logHF1s+rhoHF2*logHF2s+randn*sqrt(sig2h);
                    end
                    htp1(j,horzi) = ht;
                    muhorz(j,horzi) = mu;
                    store_h(j,:) = h';
                    store_psi(j,:) = [rhoh sig2h hbar mu c' logtau2(:)' psit(:)' rhoHF1 rhoHF2];
                end
                if mod(j,100)==0
                    if(l==2)
                        acrate=acrate+num_ac/J(l);
                    end
                    step = (num_ac>70).*step*(1.5)+(num_ac<30).*step*(1/1.5)+(num_ac>=30).*(num_ac<=70).*step;    %Step adapted to target acceptance between 30% and 70%
                    num_ac = zeros(1,2*B+4);
                end

            end
        end
        meanW=sumW./J(2);
        efbar_MCMC_p(it,:,horzi)=meanW(:,1);
        efbar_MCMC_n(it,:,horzi)=meanW(:,2);

        ygrid = -15:0.01:15;
        pdfgrid = mean(normpdf(ygrid,muhorz(:,horzi),exp(0.5*htp1(:,horzi))));
        output = pdfgrid2cdfgrid(ygrid,pdfgrid);
        x = output.x;
        Fx = output.Fx;
        PHAT_MCMC{it,j} = makedist('PiecewiseLinear','x',x,'Fx',Fx);
    end
end

save('HFSV-L_allHorz.mat','PHAT_MCMC','efbar_MCMC_p','efbar_MCMC_n');
