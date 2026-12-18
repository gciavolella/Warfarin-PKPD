# Warfarin population PK/PD

Population PK/PD analysis of the warfarin dataset distributed with `nlmixr2`, and simulation of daily maintenance doses against the clinical target for anticoagulation.

This is a self-directed project, written to learn population PK/PD modelling in R. It follows a first project on [theophylline PK](https://github.com/gciavolella/Theophylline-pk) and adds the pharmacodynamic part: a drug whose effect is delayed with respect to the plasma concentration, which cannot be described by a direct concentration/effect relation.

## Data

`nlmixr2data::warfarin`: 32 subjects, a single oral dose of warfarin (about 1.5 mg/kg), with two quantities measured over time for each subject:

- `cp`, plasma warfarin concentration in mg/L
- `pca`, prothrombin complex activity, the clotting activity of the plasma as a percentage of normal. 100% means normal clotting, a low value means the blood clots slowly, which is the intended effect of the drug.

Covariates available: body weight, age, sex. Some subjects have no measurement before 25 h.

Two features of the data set the model structure:

- the concentration peaks after a few hours and then declines slowly, with a half-life of around two days
- PCA reaches its minimum around 50 h, long after the concentration peak

Plotting the effect against the concentration instead of against time (script 01) gives a loop rather than a single curve: at the same concentration the effect differs depending on whether the concentration is rising or falling. This is the usual signature of an indirect effect.

## Models

Warfarin blocks the synthesis of the vitamin K dependent clotting factors. It does not destroy the factors already circulating, so the clotting activity falls only as the existing factors are degraded. The delay is therefore expected from the mechanism, not just observed in the data.

### PK, one compartment with first order absorption

$$
d(dgut)/dt   = -ka * dgut
d(dblood)/dt =  ka * dgut - CL * dblood / V
C = dblood / V
$$

with a lag time on the absorption. Parameters: `ka` absorption rate constant, `CL` clearance, `V` volume of distribution, `lag` delay before absorption starts.

### PD, direct effect (tested and rejected)

$$
PCA = E0 * (1 - Imax * C / (IC50 + C))
$$

The effect follows the concentration with no delay, so the minimum of PCA is forced to fall at the peak of the concentration. The fit confirmed it does not work (residual error around 12% of PCA, individual profiles clearly off).

### PD, indirect response (turnover)

$$
d(PCA)/dt = kin * (1 - Imax * C / (IC50 + C)) - kout * PCA
kin = E0 * kout
PCA(0) = E0
$$

PCA is produced at a constant rate `kin` and degraded at rate `kout`. The drug reduces the production term. Writing `kin = E0 * kout` keeps the baseline at `E0` when no drug is present, so the baseline is not a free parameter in the differential equation.

The delay is now a property of the system and not of the drug: after a change in production, PCA moves to its new level with a time constant `1/kout`, independently of how fast the concentration changes.

`Imax` is fixed to 1, that is, complete inhibition of synthesis is assumed possible. It was also estimated: unconstrained it came out slightly above 1, which is outside the physical range, and bounding it in (0,1) with a logit parameterisation gave a worse fit because the optimum sits at the boundary. `IC50` moved together with `Imax` across those runs, so the two are not separately identifiable with single-dose data over this concentration range.

### Estimation

Sequential, with SAEM. The PK model is fitted first on the concentration records. The individual PK parameters are then written into the PD dataset as columns (`ka_i`, `CL_i`, `V_i`, `lag_i`) and held fixed, so only the PD parameters are estimated. This keeps the two steps simple, at the cost of not propagating the PK uncertainty into the PD estimates.

Individual parameters are lognormal, `P_i = P_pop * exp(eta_i)`.

## Model development

### PK

| model | covariates | AIC | OFV |
|---|---|---|---|
| base | none | 766.9 | 285.6 |
| weight on V and CL | wt | 682.6 | 201.3 |

The random effects of `CL` and `V` of the base model showed a trend with body weight, so weight was added on both, normalised to 70 kg. The exponents were fixed to the allometric values, 1 on a volume and 0.75 on a clearance. Estimating the exponent on `CL` gave 0.6 with a confidence interval that includes 0.75 and a drop in objective function of about 4, which is borderline for one extra parameter, so with 32 subjects the theoretical value was preferred.

Age was not retained: few subjects are over 40 and the apparent direction was not plausible. The difference between men and women in `eta.CL` disappeared once weight was on `CL`, so it was a weight effect.

### PD

| model | AIC | OFV | residual error on PCA |
|---|---|---|---|
| direct Emax | 1832.0 | 1395.7 | 12.4% |
| turnover | 1469.0 | 1028.6 | 3.9% |
| turnover, eta.IC50/eta.kout correlated | 1465.6 | 1023.2 | 3.9% |

The turnover model is a large improvement, as expected from the shape of the data.

In the turnover model the random effects of `IC50` and `kout` were still correlated with each other on the diagnostic plots. None of the three covariates explains that correlation (the confidence band of the slope always includes zero), so instead of adding a covariate the correlation itself was estimated, by using a full 2x2 variance matrix for the two random effects. The estimated correlation is 0.67, with a drop in objective function of 5.4 for one extra parameter. Shrinkage of the individual parameters is low (3 to 21%), so the correlation is unlikely to be an artefact of poorly determined random effects.

## Model evaluation

Visual predictive check, 500 replicates of the study design, in `04_vpc.R`.

The PK check is good: the observed percentiles stay inside the bands of the simulated ones.

The PD check is acceptable but shows a systematic pattern. The observed median lies in the upper part of its band up to about 25 h and in the lower part afterwards, and the 95th percentile falls outside its band around 45 to 55 h. The model therefore reproduces the overall shape but not the exact timing of the trough, which is discussed in the limitations.

The individual concentration/effect plots show the model reproduces the loop seen in the raw data.

## Simulation of dosing regimens

The data contain a single large dose, while warfarin is given daily. The simulation answers a question the data cannot: which daily maintenance dose keeps PCA within the therapeutic window?

The target used is PCA between 33 and 50%, which corresponds to INR 2 to 3, the standard range for most indications. Below 33% the patient is over-anticoagulated and at risk of bleeding, above 50% under-treated.

1000 virtual patients were built by drawing random effects from the estimated variance matrices and resampling body weight from the 32 observed values. Four doses were simulated for 15 days, and the last dosing interval was used for the steady state assessment.

| dose | in window (%) | below 33% (%) | above 50% (%) | reached target | median days to target |
|---|---|---|---|---|---|
| 3.5 mg | 36.8 | 10.5 | 52.7 | 517 / 1000 | 3.6 |
| 5 mg | 45.5 | 26.2 | 28.3 | 752 / 1000 | 3.1 |
| 7.5 mg | 37.1 | 53.7 | 9.2 | 925 / 1000 | 2.2 |
| 8.5 mg | 30.9 | 62.3 | 6.8 | 950 / 1000 | 2.0 |

Two results worth noting:

- 5 mg daily is the best of the four, which is also the standard starting dose in clinical practice. The model was built only on single-dose data from healthy volunteers and was not informed by any dosing guideline, so this is a useful external check.
- even at the best dose, around 55% of patients fall outside the window. No fixed dose works for everyone, which is why warfarin is dosed by INR monitoring rather than by weight. The simulation reproduces the clinical reason for monitoring.

Time to target barely changes with the dose, from 2.0 to 3.6 days. The onset is governed by the time constants of the system, the elimination half-life of the drug (around 42 h) and the turnover of PCA (half-life around 13 h), not by the size of the dose. The practical consequence is that after a change of dose the effect takes days to settle, so adjusting the dose day by day makes little sense.

Between-subject variability is larger on `IC50` (around 49%) than on clearance, that is, patients differ more in how sensitive they are to the drug than in how fast they clear it. This is the quantitative reason why warfarin is individualised on the measured effect rather than on a PK covariate.

## Limitations

- **One `kout` for several clotting factors.** PCA is an aggregate measure of factors II, VII, IX and X, whose half-lives differ widely (around 6 h for VII, 60 h or more for II). A single degradation rate cannot reproduce the sum of processes with different time constants, which is the most likely cause of the systematic pattern in the PD visual predictive check. Separating the factors would mean a mechanistic model of the coagulation network, which is what QSP models of this system do.
- **Single dose, healthy volunteers.** Extrapolating to repeated dosing assumes the parameters do not change over time and that there is no feedback or tolerance. Nothing in the data can test that.
- **No genotype.** `CYP2C9` and `VKORC1` variants are the main known sources of variability in warfarin dose requirement, and the dataset contains neither, so part of the unexplained between-subject variability is almost certainly genetic.
- **Sequential estimation.** The PK uncertainty is not propagated into the PD step, so the PD standard errors are optimistic.
- **Independent PK and PD random effects in the simulation**, for the same reason: no correlation between them was estimated.
- **32 subjects.** Covariate exponents were fixed rather than estimated, and no external dataset was used for validation.

## Project files

The R scripts are in the Code/ folder. 
- `01_exploration.R` : data description, concentration and effect over time, concentration/effect loops 
- `model_pk.R` : PK model definitions 
- `02_fit_pk_model.R` : PK estimation, model comparison, covariate check 
- `model_pd.R` : PD model definitions (direct, turnover, turnover with correlation) 
- `03_fit_pd_model.R` : PD estimation, model comparison, covariate check 
- `04_vpc.R` : visual predictive checks and individual fits 
- `05_dose_simulation.R` : virtual population and simulation of daily doses 
- `utils.R` : helper functions for saving results and plotting random effects 

Each script creates its own output folders (`figures/`, `results_pk/`, `results_pd/`, `results_sim/`) next to the scripts. Scripts 03, 04 and 05 read the saved fits, so they must be run in order.

## Run project

The code was run with R version 4.6.2 and nlmixr2 7.0.1. Install the packages with:

```r
install.packages(c("nlmixr2", "ggplot2"), dependencies = TRUE)
```

nlmixr2 compiles the models, so a C compiler is needed (on macOS, the Xcode command line tools and gfortran; see the [nlmixr2 installation page](https://nlmixr2.org/)).

Open the scripts in RStudio and run them in order from 01 to 05. The working directory is set from the script location, so no path needs editing.

## References

- Holford NHG (1986), Clinical pharmacokinetics and pharmacodynamics of warfarin. *Clinical Pharmacokinetics* 11:483-504. Source of the dataset and of the initial estimate for `IC50`.
- Dayneka NL, Garg V, Jusko WJ (1993), Comparison of four basic models of indirect pharmacodynamic responses. *Journal of Pharmacokinetics and Biopharmaceutics* 21:457-478. The four turnover models, of which this project uses inhibition of production.
- Wajima T, Isbister GK, Duffull SB (2009), A comprehensive model for the humoral coagulation network in humans. *Clinical Pharmacology and Therapeutics* 86:290-298. Mechanistic model of the coagulation network, the QSP alternative to a single `kout`.

Author: Giorgia Ciavolella, 2026
