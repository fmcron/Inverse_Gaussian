Alpha Power Inverse Gaussian (APIG): code for simulations and the FTSE/JSE application

R code accompanying the manuscript

F. M. Correa and P. E. Omaku. Modelling Financial Loss Distributions with the Alpha Power Inverse Gaussian: A Two-Stage Tail-Diagnostic Framework for VaR and TVaR Estimation.

The repository contains the code for (i) the Monte Carlo simulation study and (ii) the application to daily losses of 20 constituents of the FTSE/JSE Top 40 Index (2 January 2020 to 30 December 2025), including the spliced APIG--GPD model, VaR/TVaR estimation and the out-of-sample backtest.

Contents
File	Purpose
simulation_apig_unified_v2.r	Main simulation study: nine configurations C1--C9 (alpha from 1.2 to 5,000) with n in {50, 250, 500, 1,000}. Compares the MLE, the least-squares estimator (LSE) and the maximum product of spacings estimator (MPS). Output prefix v2_.
simulation_apig_designB_v2.r	Design B: factorial grid in phi = lambda/mu in {0.1, 0.3, 0.7, 1.5} and alpha in {5, 100, 1,000, 5,000, 40,000}, with n in {250, 500, 1,000}, plus two control settings with mu = 100. Output prefix B2_.
script_v3.r	Application to the 20 JSE series: data download and cleaning, tail diagnostics and routing, APIG/IG/Lognormal fits, Vuong tests, spliced APIG--GPD fit, VaR and TVaR, threshold sensitivity and stability, rolling-window backtest. Comments are in Portuguese.
fig_hist.r	Draws the fitted densities on the histograms of the losses (fig_hist.pdf). Requires jse_apig_data.RData, written by script_v3.r.
Estimator

The shape parameter is handled as eta = log(alpha), with eta allowed to take any sign. For given (mu, lambda), eta solves the monotone score equation

g(eta) = 1/eta - 1/(exp(eta) - 1) = mean(1 - F_IG(x_i; mu, lambda)),

which has a unique root. The MLE therefore maximises a two-dimensional profile likelihood over (mu, lambda). The standard error of eta-hat is

Var(eta_hat) = d' Sigma d + 1 / (n * i_eta(eta_hat)),   i_eta(eta) = 1/eta^2 - 1/(4 sinh(eta/2)^2),

where Sigma is the inverse numerical Hessian of the profile and d is the gradient of eta-hat(mu, lambda). The standard error of alpha-hat is alpha-hat times the standard error of eta-hat. The same estimator is used in the simulation scripts and in script_v3.r.

Requirements

R with the following packages.

Simulations: parallel, tidyverse.
Application: quantmod, tidyverse, moments, kableExtra, gridExtra, PerformanceAnalytics, zoo, ggrepel, evir, POT, parallel.
r
install.packages(c("tidyverse", "quantmod", "moments", "kableExtra", "gridExtra",
                   "PerformanceAnalytics", "zoo", "ggrepel", "evir", "POT"))
How to run

Run each script from an empty working directory, because the scripts write their outputs to the current directory.

r
source("simulation_apig_unified_v2.r")   # writes v2_* files
source("simulation_apig_designB_v2.r")   # writes B2_* files
source("script_v3.r")                    # writes the application outputs
source("fig_hist.r")                     # needs jse_apig_data.RData from script_v3.r

Both simulation scripts use R = 1000 replications, the L'Ecuyer-CMRG random number generator and a fixed seed (2024 for the main study, 2025 for Design B). The replications run in parallel with detectCores() - 2 cores. The full runs are computationally demanding, and R can be reduced at the top of each script for a quick test.

Outputs

Simulations (<prefix> is v2_ or B2_).

File	Content
<prefix>sim_bias_rmse.csv	Bias and RMSE of the estimators
<prefix>sim_ci_coverage.csv	Coverage of the 95% Wald intervals of the MLE
<prefix>sim_se_accuracy.csv	Accuracy of the standard errors (mean standard error divided by the standard deviation of the estimates)
<prefix>sim_convergence.csv	Convergence rates and computing times
<prefix>sim_rmse_alpha.csv	RMSE of alpha-hat
<prefix>sim_routing.csv	Proportion of replications with alpha-hat > 50
<prefix>sim_unified_results.csv	Summary of all configurations
<prefix>sim_reps_raw.rds	Estimates of every replication, from which all summaries and plots can be recomputed
<prefix>sim_*.pdf	Diagnostic plots

Application (script_v3.r).

File	Content
comparacao.csv	AIC, BIC and Vuong tests: APIG, IG and Lognormal
params.csv	Maximum likelihood estimates of the APIG with standard errors
spliced_resultados.csv	Spliced APIG--GPD fit (threshold, exceedances, shape, scale, tail mass, AIC)
var.csv, var_final.csv	VaR and TVaR at the 95%, 99% and 99.5% levels, per model and for the routed model
xi_out.csv	GPD shape estimates used for the routing
sensibilidade_resumo.csv, sensibilidade_rota.csv	Sensitivity of the routing to the threshold percentile and to the cut-off
estabilidade_limiar.csv	Threshold stability of the GPD shape estimate
backtest_resultados.csv, backtest_resumo.csv	Rolling-window backtest of VaR and expected shortfall
dependencia.csv	Ljung--Box and ARCH-LM tests
limpeza_dados.csv	Log of the observations removed as data errors
fig_*.pdf, p_*.pdf	Figures
jse_apig_data.RData	Workspace with all fitted objects
Data

The daily adjusted closing prices of the 20 constituents are downloaded from Yahoo Finance with quantmod::getSymbols when script_v3.r is run, so an internet connection is needed. The tickers are listed at the top of the script. Daily simple returns are computed in basis points, and the losses are the negative returns taken in absolute value. Yahoo Finance may revise adjusted prices, so values obtained at a later date can differ slightly from those reported in the manuscript. The BHP series (BHG.JO) starts on 31 January 2022. The series were not otherwise imputed. Four pairs of returns identified as data errors are removed by the rule documented in the manuscript (see limpeza_dados.csv).

Citation

If you use this code, please cite the manuscript above.
