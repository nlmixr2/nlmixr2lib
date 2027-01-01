Xu_2016_nnrti_mbma <- function() {
  description <- paste(
    "MBMA. Class-level exposure-response model for the change from",
    "baseline in plasma HIV-1 RNA (log10 copies/mL) during short-term",
    "(7-14 day) monotherapy with a nonnucleoside reverse transcriptase",
    "inhibitor (NNRTI) in treatment-naive adults with HIV-1 (Xu 2016;",
    "9 randomised placebo-controlled monotherapy trials of doravirine,",
    "efavirenz, etravirine, IDX899, lersivirine, MK-1, nevirapine,",
    "RDEA806 and rilpivirine). The drug effect is a sigmoid Emax in the",
    "potency-normalised steady-state trough, C = CTROUGH / IC50_HIV1, with",
    "a single class-wide EC50 (0.458) and Hill coefficient (1.78); the",
    "maximal effect develops with time on treatment as",
    "Emax * (1 - exp(-Kon * t)), Kon = 0.0986 1/day, and scales with the",
    "trial's mean baseline log10 viral load as",
    "-3.81 * (log10 baseline / 4.55)^1.81. The placebo term E0 of the",
    "source was a non-parametric value per trial and time and is not",
    "reported, so it is fixed at 0 here and the output is the drug effect",
    "relative to placebo; supply a trial's placebo change through ini() to",
    "recover an absolute change. Trial-level random effect and residual",
    "variances (omega^2/N, sigma^2/N) were not reported: typical-trial",
    "predictions only. Simulates trial-arm mean responses, NOT",
    "individual patients. Companion InSTI model: Xu_2016_insti_mbma."
  )
  reference <- paste(
    "Xu Y, Li YF, Zhang D, Dockendorf M, Tetteh E, Rizk ML, Grobler JA,",
    "Lai M-T, Gobburu J, Ankrom W. Characterizing Class-Specific",
    "Exposure-Viral Load Suppression Response of HIV Antiretrovirals Using",
    "A Model-Based Meta-Analysis. Clin Transl Sci. 2016;9(4):192-200.",
    "doi:10.1111/cts.12395"
  )
  vignette <- "Xu_2016_hiv_antiretroviral_mbma"
  units <- list(
    time = "day",
    dosing = "n/a (no dose events; exposure enters as the CTROUGH and IC50_HIV1 columns)",
    concentration = "d_viral_load (placebo-adjusted change from baseline in plasma HIV-1 RNA, log10 copies/mL; negative = a decline)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Steady-state trough plasma concentration of the NNRTI at the arm's dose and regimen.",
      units = "nM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TOTAL plasma drug, STEADY STATE, one value per trial arm (a",
        "study-arm summary, not an individual prediction). Xu 2016",
        "Methods 'Analysis data': taken from the monotherapy trial where",
        "reported, otherwise from a pharmacokinetic study in HIV patients",
        "at the matching dose and regimen or from the drug label. Must be",
        "in the same molar unit as IC50_HIV1 -- only the ratio enters the",
        "model; Table 1 lists each compound's molecular weight for the",
        "mass-to-molar conversion. Held constant from the first day of",
        "monotherapy: the time course of the response is carried by the",
        "onset of Emax, not by drug accumulation."
      ),
      source_name = "Ctrough"
    ),
    IC50_HIV1 = list(
      description = "In vitro antiviral potency (inflection point, IP) of the NNRTI against wild-type HIV-1 in a standardised single-cycle infection assay in 100% normal human serum.",
      units = "nM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Xu 2016 Methods 'Analysis data' and Table 1 'In vitro potency",
        "(nM)': the inflection point of a single-cycle HIV-1 infection",
        "assay with wild-type virus in the presence of 100% normal human",
        "serum, so it is a TOTAL-drug potency consistent with a total",
        "plasma CTROUGH and needs no protein-binding correction. Values",
        "for the nine NNRTIs: doravirine 12, efavirenz 30, etravirine 67,",
        "IDX899 617, lersivirine 14, MK-1 64, nevirapine 246, RDEA806 236,",
        "rilpivirine 56 nM. The fitted EC50 is on the scale of THIS assay;",
        "potencies from another assay are not interchangeable. Must be",
        "strictly positive."
      ),
      source_name = "IP"
    ),
    HIV_VLOAD = list(
      description = "Baseline plasma HIV-1 RNA of the trial arm.",
      units = "copies/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Carried LINEAR in copies/mL as the register requires; the model",
        "takes log10() inside model(). The source covariate is the trial",
        "arm's baseline viral load in log10 copies/mL ('Baseline' in the",
        "Table 2 footnote, centred at 4.55), so supply 10^(arm mean",
        "baseline log10 copies/mL). The scale is fixed by Results: a",
        "baseline of 5.5 vs 3.5 log10 copies/mL gives an Emax about",
        "2.3-fold larger, and (5.5/3.5)^1.81 = 2.27; Figure 3 plots",
        "baselines of 3.5-5.5 log10 copies/mL."
      ),
      source_name = "Baseline"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age.",
      units = "years",
      type = "continuous",
      notes = "Screened on Emax, EC50, gamma and Kon (Xu 2016 Methods 'Modeling analysis': 'baseline viral load, demographic characteristics of age, race, body weight, etc.'); not retained in the final model."
    ),
    WT = list(
      description = "Body weight.",
      units = "kg",
      type = "continuous",
      notes = "Screened (Xu 2016 Methods 'Modeling analysis'); not retained in the final model."
    ),
    RACE = list(
      description = "Race.",
      units = "(categorical)",
      type = "categorical",
      notes = "Screened (Xu 2016 Methods 'Modeling analysis'); not retained in the final model. Not a register canonical; documentation only."
    )
  )

  population <- list(
    species = "human",
    n_studies = 9L,
    n_subjects = "not reported; 6-21 patients per arm (Table 1)",
    n_arms = "9 trials, 1-5 active dose arms each plus placebo (Table 1)",
    age_range = "17 years or older (inclusion criterion)",
    disease_state = "HIV-1-infected, antiretroviral treatment-naive adults (one trial, elvitegravir, mixed naive and experienced -- InSTI only)",
    dose_range = "NNRTI monotherapy for 7 days (14 days for efavirenz and nevirapine); doravirine 25/200 mg QD, efavirenz 200 mg QD, etravirine 900 mg BID (Table 1 prints '0/900 mg BID'), IDX899 30-800 mg QD, lersivirine 10-500 mg BID or 100-750 mg QD, MK-1 40/150 mg QD, nevirapine 200 mg QD, RDEA806 400 mg BID or 600-1000 mg QD, rilpivirine 25-150 mg QD (Table 1)",
    regions = "not reported",
    notes = paste(
      "Model-based meta-analysis of published, regulatory and internal",
      "Merck monotherapy trials identified by a PubMed search to",
      "30 June 2014 (Table 1; Supplementary Material 1). All trials were",
      "randomised, double-blind, multiple-dose, parallel-group and",
      "placebo-controlled. One NNRTI trial (doravirine) did not report",
      "placebo viral load and median placebo values were imputed; two",
      "trials (doravirine, nevirapine) did not report exposure, which was",
      "taken from the label or another PK study. Delavirdine was",
      "excluded for want of a reliable in vitro potency. Fitted in R",
      "nlme (gnls) with observations weighted by the square root of the",
      "arm sample size."
    )
  )

  ini({
    # Xu 2016 Eq. 1: VL = E0 + Edrug + eta + eps; Eq. 2: Edrug = Emax,t *
    # C^gamma / (EC50^gamma + C^gamma) with C = Ctrough / IP; Eq. 3:
    # Emax,t = Emax,drug * (1 - exp(-Kon * t)). Final estimates from Table 2,
    # NNRTI column, 'Estimate (RSE%)'.

    # E0 was a non-parametric placebo value for each trial-time combination
    # (Eq. 1 text) and none is reported. Fixed at 0 so d_viral_load is the
    # placebo-adjusted change, as Xu 2016 Figures 3 and 4 plot it.
    e0 <- fixed(0)
    label("Placebo change from baseline in HIV-1 RNA, E0; 0 gives the placebo-adjusted drug effect (log10 copies/mL)") # Xu 2016 Eq. 1; value not reported (trial- and time-specific)

    emax <- -3.81
    label("Maximal drug effect relative to placebo at baseline viral load 4.55 log10 copies/mL, Emax,drug (log10 copies/mL)") # Xu 2016 Table 2, NNRTI 'Emax (log10 copies/mL)' = -3.81 (RSE 14.4%)

    cov_hiv_vload_emax <- 1.81
    label("Power exponent of (log10 baseline viral load / 4.55) on Emax (unitless)") # Xu 2016 Table 2, NNRTI 'Baseline effect on Emax' = 1.81 (RSE 21.5%); footnote a: Emax = (-3.81)*(Baseline/4.55)^1.81

    lec50 <- log(0.458)
    label("Potency-normalised steady-state trough (Ctrough/IP) giving half of Emax, EC50 (unitless)") # Xu 2016 Table 2, NNRTI 'EC50 (Unitless)' = 0.458 (RSE 11.3%)

    hill <- 1.78
    label("Hill coefficient of the exposure-response curve, gamma (unitless)") # Xu 2016 Table 2, NNRTI 'gamma' = 1.78 (RSE 21.2%)

    lemax_exp_kdes <- log(0.0986)
    label("Onset rate constant of the maximal drug effect, Kon (1/day)") # Xu 2016 Table 2, NNRTI 'Kon (1/day)' = 0.0986 (RSE 22.4%)
  })

  model({
    ec50 <- exp(lec50)
    emax_exp_kdes <- exp(lemax_exp_kdes)

    # Table 2 footnote a: the baseline covariate is on the log10 scale
    # centred at 4.55 log10 copies/mL.
    emaxBl <- emax * (log10(HIV_VLOAD) / 4.55)^cov_hiv_vload_emax

    # Eq. 3: maximal effect attained by time t on treatment (t in days from
    # the first monotherapy dose).
    emaxT <- emaxBl * (1 - exp(-emax_exp_kdes * t))

    # Eq. 2: sigmoid Emax in the potency-normalised trough.
    cNorm <- CTROUGH / IC50_HIV1
    edrug <- emaxT * cNorm^hill / (ec50^hill + cNorm^hill)

    # Eq. 1 with the trial random effect and residual error at zero.
    d_viral_load <- e0 + edrug
  })
}
