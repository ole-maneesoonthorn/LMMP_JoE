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
efbar_MCMC = zeros(n_out_eval,78,nhorz);  %Storing the fitted weights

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
        sumW=zeros(78,1);
        % initialize the Markov chain state, and any state dependent terms
        rhoh = 0.8;
        sig2h = 0.1;
        hbar = -3;
        rhoHF = 0;
        mu=0; %set to zero
        logtau2 = 0;
        psit = 0;
        h=zeros(size(y_full)); %set to (log) marginal unit variance- not sure if good initial value
        logHFterm = log(mean(HF_lag,2));
        c = zeros(size(W,2),1);

        store_psi = zeros(J(2),12); % psi=[rhoh sig2h hbar mu c tau2 psi rhoHF]
        store_h = zeros(J(2),T);  % store exp(h_t/2)
        num_ac = zeros(1,B+2);
        step = ones(1,B+2);
        acrate=zeros(1,B+2);
        % sampling scheme
        for l=1:2
            for j=1:J(l)
                % sample h
                h = genh_HF(y_full-mu,h,0,rhoh,sig2h,hbar,rhoHF*logHFterm,horz);

                % sample rhoh, sigh, hbar
                [rhoh,sig2h,hbar,rhoHF] = genhparam(rhoh,hbar,h,rhoHF,logHFterm,horz);

                % sample mu----> Prior is N(0;1/s), cond posterior is N(V*sum(yt/exp(ht)),V) with V = 1/(s+sum(exp(-ht)))
                V = 1/(sum(exp(-h)));
                mu = randn*sqrt(V)+V*sum(y_full./exp(h));

                % sample c-----> Sampling spline coefficients
                [c,logtau2,psit,logHFterm,num_ac] = genc(HF_lag,W,h,rhoh,sig2h,hbar,c,logtau2,psit,rhoHF,step,num_ac,horz);

                % collect and tidy
                if(mod(j,1000)==0)
                    disp(['Sampling stage ' num2str(l) ', iteration number ' num2str(j) ', horizon ' mat2str(horz)] );
                end

                if l==2
                    sumW=sumW+exp(W*c);
                    logHF = log(sum(HFdat(stper+2-horz:stper+1,:).*(exp(W*c)'),2));
                    ht = h(end);
                    for s = 1:horz
                        logHFs = logHF(s);
                        ht = hbar+rhoh*(ht-hbar)+rhoHF*logHFs+randn*sqrt(sig2h);
                    end
                    htp1(j,horzi) = ht;
                    muhorz(j,horzi) = mu;
                    store_h(j,:) = h';
                    store_psi(j,:) = [rhoh sig2h hbar mu c' logtau2 psit rhoHF];
                end
                if mod(j,100)==0
                    if(l==2)
                        acrate=acrate+num_ac/J(l);
                    end
                    step = (num_ac>70).*step*(1.5)+(num_ac<30).*step*(1/1.5)+(num_ac>=30).*(num_ac<=70).*step;    %Step adapted to target acceptance between 30% and 70%
                    num_ac = zeros(1,B+2);
                end

            end
        end
        
        meanW=sumW./J(2);
        efbar_MCMC(it,:,horzi)=meanW;

        ygrid = -15:0.01:15;
        pdfgrid = mean(normpdf(ygrid,muhorz(:,horzi),exp(0.5*htp1(:,horzi))));
        output = pdfgrid2cdfgrid(ygrid,pdfgrid);
        x = output.x;
        Fx = output.Fx;
        PHAT_MCMC{it,j} = makedist('PiecewiseLinear','x',x,'Fx',Fx);
    end
end

save('HFSV_allHorz.mat','PHAT_MCMC','efbar_MCMC');
