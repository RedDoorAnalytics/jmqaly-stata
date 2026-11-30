//==============================================================================
// jmqaly example analysis: restricted QALYs from a joint model
//
// A worked example of estimating restricted quality-adjusted life years
// (QALYs), with confidence intervals, in a treated and a control arm, and the
// difference between them, using -merlin- and -jmqaly-. The data are
// simulated, so the analysis can be shared and reproduced exactly.
//
// The data generating process follows the simulated example of:
//
//	Crowther, M. J., A. Gasparini, S. Ekberg, F. Felizzi, E. Gallagher,
//	and N. Paracha (2026). A Framework for the Estimation of
//	Quality-Adjusted Life-Years Using Joint Models of Longitudinal and
//	Survival Data. Medical Decision Making.
//	doi:10.1177/0272989X261477224
//
// restricted to quality of life and survival.
//
// Requirements: StataNow 19.5, merlin 2.5.0, jmqaly 1.6.5, survsim.
//
// Run from the root of the jmqaly-stata repository:
//	do examples/jmqaly_example.do
//
// Michael J. Crowther, Red Door Analytics AB
//==============================================================================

//------------------------------------------------------------------------------
// 0. Install (once)
//------------------------------------------------------------------------------

// jmqaly needs merlin 2.5.0 specifically, so both are installed at fixed
// versions from the Red Door Analytics website. Remove the comments to run.
//
// net install merlin, from("https://reddooranalytics.se/install/stata/merlin/2.5.0/") replace
// net install jmqaly, from("https://reddooranalytics.se/install/stata/jmqaly/1.6.5/") replace
// ssc install survsim, replace

version 19.5
clear all
set more off
cap mkdir examples/output

//------------------------------------------------------------------------------
// 1. Simulate the data
//------------------------------------------------------------------------------

// 1,000 patients, randomised 1:1 to treatment (trt = 1) or control (trt = 0)
set seed 72541
set obs 1000
gen id  = _n
gen trt = rbinomial(1, 0.5)

// random intercept and slope for quality of life, on the logit scale
matrix Sigma = (0.114, -0.002 \ -0.002, 0.013)
drawnorm b0 b1, cov(Sigma)

// survival times from a Weibull proportional hazards model (lambda = 0.05,
// gamma = 1.5), with a log hazard ratio for treatment of -0.5, linked to
// quality of life through its random intercept and slope (association
// parameters -0.5 and -0.1). Administrative censoring at 10 years.
survsim stime event, distribution(weibull) lambdas(0.05) gammas(1.5)	///
	covariates(trt -0.5 b0 -0.5 b1 -0.1) maxt(10)

// quality of life measured at baseline, then every 6 to 18 months, until
// death or censoring
expand 50
bys id : gen n = _n
gen u = runiform(0.5, 1.5)
replace u = 0 if n == 1
bys id (n) : gen time = sum(u)
drop if time > stime
drop u

// logit quality of life: a cubic trajectory over time, which differs by
// treatment arm, with a residual standard deviation of 0.2
gen xb = (0.07281 + b0) + (-0.29413 + b1) * time		///
	+ 0.00734 * time^2 - 0.00006 * time^3			///
	+ trt * (0.07979 * time - 0.00212 * time^2 + 0.00002 * time^3)
gen logit_qol = rnormal(xb, 0.2)
gen qol = invlogit(logit_qol)
drop xb b0 b1

// one survival time per patient, on its first row
replace stime = . if n > 1
replace event = . if n > 1

label var id 		"Patient identifier"
label var trt 		"Treatment (0 = control, 1 = treated)"
label var stime 	"Survival time (years)"
label var event 	"Death (0 = censored, 1 = died)"
label var n 		"Measurement number"
label var time 		"Time of measurement (years)"
label var logit_qol 	"Quality of life, logit scale"
label var qol 		"Quality of life (0 to 1)"

describe
tab trt event
su qol time

//------------------------------------------------------------------------------
// 2. Fit the joint model
//------------------------------------------------------------------------------

// Step 1: a linear mixed model for logit quality of life alone, with a
// restricted cubic spline of time that differs by treatment arm, and a random
// intercept (M1) and random slope (M2). Its random effect variances are used
// as starting values for the joint model.
merlin	(logit_qol trt rcs(time, df(3)) rcs(time, df(3))#trt		///
		M1[id]@1 time#M2[id]@1					///
		, family(gaussian) timevar(time))			///
	, covariance(unstructured) technique(bfgs)

local var_M1 = exp(_b[lns1_1:_cons])^2
local var_M2 = exp(_b[lns1_2:_cons])^2

// Step 2: the joint model. Survival is a flexible parametric model with one
// degree of freedom, which is a Weibull model, with treatment and the two
// random effects of the quality of life submodel as covariates.
merlin	(stime trt M1[id] M2[id]					///
		, family(rp, df(1) failure(event)) timevar(stime))	///
	(logit_qol trt rcs(time, df(3)) rcs(time, df(3))#trt		///
		M1[id]@1 time#M2[id]@1					///
		, family(gaussian) timevar(time))			///
	, covariance(unstructured) technique(bfgs)			///
	restartvalues(M1 `var_M1' M2 `var_M2')

estimates store jm

//------------------------------------------------------------------------------
// 3. Restricted QALYs, by arm, and the difference
//------------------------------------------------------------------------------

// a grid of horizons from 0 to 10 years, in steps of 0.1
range tvar 0 10 101

// QALY(t) in the treated arm (at1), the control arm (at2), and the difference
// treated minus control, with 95% confidence intervals. Quality of life was
// modelled on the logit scale, so -transform- maps it back to (0,1) before
// it is integrated.
jmqaly qaly, at1(trt 1) at2(trt 0) timevar(tvar) ci transform

// Results at 2, 5 and 10 years
gen byte horizon = inlist(round(tvar * 10), 20, 50, 100)
format qaly_* %6.3f
// treated
list tvar qaly_at1 qaly_at1_lci qaly_at1_uci if horizon, noobs sep(0)
// control
list tvar qaly_at2 qaly_at2_lci qaly_at2_uci if horizon, noobs sep(0)
// difference, treated - control
list tvar qaly_diff qaly_diff_lci qaly_diff_uci if horizon, noobs sep(0)

//------------------------------------------------------------------------------
// 4. Survival and restricted mean survival time, for context
//------------------------------------------------------------------------------

// marginal (population-averaged) survival and RMST from the survival
// submodel, by arm, and the difference in RMST
predict s1, survival marginal at(trt 1) outcome(1) timevar(tvar) ci
predict s0, survival marginal at(trt 0) outcome(1) timevar(tvar) ci
predict rmst1, rmst marginal at(trt 1) outcome(1) timevar(tvar) ci
predict rmst0, rmst marginal at(trt 0) outcome(1) timevar(tvar) ci
predict rmstd, rmstdifference marginal at1(trt 1) at2(trt 0)		///
	outcome(1) timevar(tvar) ci

format s1* s0* rmst* %6.3f
list tvar s1 s1_lci s1_uci s0 s0_lci s0_uci if horizon, noobs sep(0)
list tvar rmst1 rmst0 rmstd rmstd_lci rmstd_uci if horizon, noobs sep(0)

//------------------------------------------------------------------------------
// 5. Graphs
//------------------------------------------------------------------------------

twoway	(rarea qaly_at2_lci qaly_at2_uci tvar, color(black%10))		///
	(rarea qaly_at1_lci qaly_at1_uci tvar, color(stred%10))		///
	(line qaly_at2 tvar, lcolor(black) lpattern(dash))		///
	(line qaly_at1 tvar, lcolor(stred))				///
	, legend(order(3 "Control" 4 "Treated") position(12) rows(1))	///
	xtitle("Time since randomisation (years)")			///
	ylabel(, format(%3.1f)) ytitle("Restricted QALYs") name(qaly, replace)
graph export examples/output/qaly.png, replace width(1600)

twoway	(rarea qaly_diff_lci qaly_diff_uci tvar, color(black%10))	///
	(line qaly_diff tvar, lcolor(black))				///
	, yline(0, lpattern(dot)) ylabel(, format(%3.1f)) legend(off)	///
	xtitle("Time since randomisation (years)")			///
	ytitle("Difference in restricted QALYs" "(treated - control)")	///
	name(qaly_diff, replace)
graph export examples/output/qaly_diff.png, replace width(1600)

twoway	(rarea s0_lci s0_uci tvar, color(black%10))			///
	(rarea s1_lci s1_uci tvar, color(stred%10))			///
	(line s0 tvar, lcolor(black) lpattern(dash))			///
	(line s1 tvar, lcolor(stred))					///
	, legend(order(3 "Control" 4 "Treated") position(12) rows(1))	///
	ylabel(0(0.2)1, format(%3.1f))					///
	xtitle("Time since randomisation (years)")			///
	ytitle("Marginal survival") name(survival, replace)
graph export examples/output/survival.png, replace width(1600)
