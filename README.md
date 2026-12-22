# Bayesian borrowing and historical control drift

Nooscend Inc. · Small-N, Big Evidence

Reproducible simulation for “Can 15 historical patients really replace 15 randomized controls?” The experiment compares fixed normal borrowing, a robust normal mixture and a capped empirical Bayes rule with randomized controls alone. All inputs are synthetic.

## Reproduce the analysis

Download and extract the code. Run the following from the project root in a writable directory. The scripts overwrite generated outputs, including the three reference CSV files. R 4.5.0 with PNG support was used. Only standard R packages are required.

```sh
Rscript --vanilla run.R
```

Optionally run the separate computational check after the R analysis using Python with NumPy, SciPy and pandas installed.

```sh
python audit.py
```

The included tables give reference values for the article. The R command generates the full set of tables and five figures, including sensitivity.png. Under the illustrative ±0.3 SD calibration and zero actual drift, fixed borrowing yields 67.68% power versus 65.30% without borrowing. These estimates depend on the model, allocation and error criterion. This code is for methodological illustration.

## Paper check

Fontana & Held, https://arxiv.org/pdf/2612.26917v1, Table 1 and Appendix A. Known SD 88, effect 60, clinical threshold 50, target average power .80. The SC requires posterior probability .95 of a positive effect. DC additionally requires probability .50 above 50. At its optimum this second constraint binds. With prior ESS 20 and matched normal design and analysis distributions, the unrounded control size equals n0 minus 20. Only Table 1 was replicated. Table 5 values in the text are quoted numerical findings. No reproduction of the authors' fitted MAP model is claimed.

## Simulation

Independent normal sufficient statistics X and Y for concurrent control and treatment, means d and d+delta, variances 1/nC and 1/40. Within each simulation stream, the same 100,000 independent standard normal pairs are reused across scenarios for paired comparisons. Delta = 0 and .6. Grid = 4 control sizes x 11 drifts x (1 reference + 4 positive k values x 3 models). k is 5,10,15,20. Priors below are on the control mean. Treatment prior flat. Variance notation throughout.

* None uses flat priors. Fixed uses N(0,1/k).
* Mixture is an illustrative robust prior with a normal approximation to the informative component, 80% N(0,1/k) and 20% N(0,1). Component weights update by predictive likelihood. k describes only the informative component. No meta-analysis was fitted.
* EB is a plug-in sensitivity analysis. Estimate prior variance by maximizing the marginal likelihood of X subject to a lower bound of 1/k. This gives max(1/k, X^2 - 1/nC). No hyperparameter uncertainty propagation.
* aligned.csv separately draws d from N(0,1/15) with fixed borrowing k=15 and allocation 40/25. It is not the d=0 row.

## Reading the checks

type1 and power are rejection proportions at the two effects. Bias and RMSE use posterior mean minus truth. Coverage uses posterior CDF at truth between .025 and .975. These three estimation diagnostics are invariant to the true effect by translation in Y. Positive drift favors an apparent benefit. The baseline uses one common cutoff. The calibrated analyses use a common maximum error target.

For fixed borrowing set m=nC+k, b=d*k/m, s^2=1/40+1/m and u^2=1/40+nC/m^2. Success probability is Phi((delta+b-z*s)/u) with z=qnorm(.975). For the other methods integrate over standard normal control noise from -8 to 8 by .005, solving mixture quantiles by bisection. ref_* are deterministic checks. maxZ is the largest absolute difference in Monte Carlo SE units across the three probabilities. moments.csv integrates control shrinkage on a separate grid and adds treatment variance. MCSE uses binomial variance for probabilities, sample SE for bias and delta method for RMSE. The five-SE check is a diagnostic, not a statistical test for equivalence. Shared draws make rows correlated. No independent external review.

## Calibration and checks

Run run.R once from this directory, keeping the scripts together. It calls validate.R, calibrate.R, figures.R, key_results.R and sensitivity.R. The two seeds are 20261222 and 20261223. Baseline and calibrated sets each use common draws internally, with separate streams between sets. Use deterministic ref_* values for comparisons. Differences of two MC estimates across sets are not paired. A zero effect is the least favorable null at a given drift because the decision is increasing in the treatment mean.

For each of 4 nC x 4 k x 3 methods (48 designs), find the posterior cutoff q solving max over d in [-width,width] for width in {0.1,0.2,0.3,0.4,0.5} of P(success | effect=0,d)=0.025. Invert the posterior success condition at each possible control mean x to find the critical treatment mean h(x). Integrate the conditional normal tail above h(x) with respect to the distribution of x. R uses Simpson quadrature on [-3,3], split at EB kinks. Search both endpoints and interior peaks on a 0.01 mesh with local refinement. This is numerical evidence, not a formal proof of a global bound. No observed trial outcome enters calibration. No-borrowing stays at 0.975. Thresholds affect the binary decision only. Bias, RMSE and 95% interval coverage do not change. Use results.csv for those estimates.

* thresholds.csv shows all calibrated cutoffs, worst drift and pre/post maximum error. calibrated.csv contains 2,640 calibrated scenarios, including stress tests beyond the calibration range. The 44 randomized-only references are in results.csv. nT=40 throughout.
* article_table.csv extracts the nine borrowing rows for the main comparison. crossings.csv gives reference rates and analytical crossings. Figures join deterministic values at 0.1 SD steps. Cutoffs shown in text are rounded for display.
* Optional independent audit: python audit.py (NumPy, SciPy, pandas). Uses piecewise Gauss-Legendre quadrature and an independent 0.001 drift mesh with local refinement. audit.csv gives check_d and check_max. audit.log reports maximum absolute differences, in order Type I error, power, coverage, bias, RMSE for baseline and Type I error, power for calibrated designs. run.log records the R checks. Python is only needed to regenerate audit.csv and audit.log.
* Load CSV files with keep_default_na=False in pandas to preserve the method label None.

## Version 3 sensitivity analysis

width is the assumed calibration half-width and drift is the actual standardized difference. In sensitivity.csv the latter is always zero. The reference randomized power is 0.652998908. The equality target permits cutoffs below .975. Decisions are calibrated separately for every width and design, never to observed drift. For 239 of 240 designs the maximum occurred at the positive endpoint. Capped EB with nC=40, k=20 and width=.5 peaked at about .48524. For the featured 40/25 design k=15, breakpoints.csv solves for the crossover continuously, without linearly interpolating plotted values. sensitivity.R first finds the cutoff giving randomized power, then the width where the null rejection rate reaches .025. audit.py checks the full range at each solution. Use unrounded probabilities. For the original design at width=.3, recovered fraction = (0.6767799834 - 0.6529989082)/(0.7652576053 - 0.6529989082).

The R scripts use parallel from the standard R distribution with four workers on Unix and serial evaluation on Windows. All random draws are generated in the parent process. The R program regenerates the CSVs except audit.csv, plus five PNGs and session.txt. To refresh logs redirect standard output to run.log and audit.log. This archive is intended for distribution with the article. No external data download is required.
