README
Supplementary MATLAB code for:

Loaiza-Maya, R., Maneesoonthorn, W., & Patton, A. J. (2026). Improved Density Forecasts Using Mixed Frequency Data: A Bayesian Approach. Journal of Econometrics, https://doi.org/10.1016/j.jeconom.2026.106257.

Main code files:
1. S_HFGARCHclass.m
	Bayesian prediction of the GARCH class models. Models that can be estimated are:
	- HFGARCH
	- HFGJR
	- GARCH(1,1)
	- GJR(1,1)
	- GARCHRV(1,1)
	Users can customize the predictions to "focus" on certain scoring rules. When "LS" is chosen, the 	Bayesian estimation utilizes the likelihood function. Other options are censored score (CS10, CS20, 	CS80 and CS90), continuous ranked probability score (CRPS) and interval scores (MSIS).
2. S_HFSV.m
	Bayesian prediction of the HFSV model.
3. S_HFSV_Leverage.m
	Bayesian prediction of the HFSV model with leverage effect.

For all three files, users may estimate and compute the predictive distribution over multiple horizon of their choice. An expanding window scheme is used if more than one out-of-sample period is indicated.

Data: "sample_data.mat" - bootstrapped sample of one of the thirteen indices used. Provided as an example only. Actual data is not provided due to data being propriety to the provider.

Supplementary folders: "HFGARCHclass_fn" and "HFSVclass_fn" provide supplementary functions for the GARCH and SV classes of models, respectively.