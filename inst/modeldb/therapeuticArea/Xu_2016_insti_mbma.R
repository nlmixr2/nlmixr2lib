Xu_2016_insti_mbma <- function() {
  description <- paste(
    "MBMA. Class-level exposure-response model for the change from",
    "baseline in plasma HIV-1 RNA (log10 copies/mL) during 10-day",
    "monotherapy with an integrase strand transfer inhibitor (InSTI) in",
    "adults with HIV-1 (Xu 2016; 5 randomised placebo-controlled",
    "monotherapy trials of cabotegravir, dolutegravir, elvitegravir, MK-2",
    "and raltegravir). The drug effect is a simple Emax (Hill coefficient",
    "fixed to 1) in the potency-normalised steady-state trough,",
    "C = CTROUGH / IC50_HIV1, with a single class-wide EC50 (0.113); the",
    "maximal effect, -3.20 log10 copies/mL, develops with time on",
    "treatment as Emax * (1 - exp(-Kon * t)), Kon = 0.129 1/day. Baseline",
    "viral load was not a significant covariate for this class. The",
    "placebo term E0 of the source was a non-parametric value per trial and",
    "time and is not reported, so it is fixed at 0 here and the output is",
    "the drug effect relative to placebo; supply a trial's placebo change",
    "through ini() to recover an absolute change. Trial-level random",
    "effect and residual variances (omega^2/N, sigma^2/N) were not",
    "reported: typical-trial predictions only. Simulates trial-arm mean",
    "responses, NOT individual patients. Companion NNRTI model:",
    "Xu_2016_nnrti_mbma."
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
      description = "Steady-state trough plasma concentration of the InSTI at the arm's dose and regimen.",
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
      description = "In vitro antiviral potency (inflection point, IP) of the InSTI against wild-type HIV-1 in a standardised single-cycle infection assay in 100% normal human serum.",
      units = "nM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Xu 2016 Methods 'Analysis data' and Table 1 'In vitro potency",
        "(nM)': the inflection point of a single-cycle HIV-1 infection",
        "assay with wild-type virus in the presence of 100% normal human",
        "serum, so it is a TOTAL-drug potency consistent with a total",
        "plasma CTROUGH and needs no protein-binding correction. Values",
        "for the five InSTIs: cabotegravir 1304, dolutegravir 170,",
        "elvitegravir 149, MK-2 30, raltegravir 88 nM. The fitted EC50 is",
        "on the scale of THIS assay; potencies from another assay are not",
        "interchangeable. Must be strictly positive."
      ),
      source_name = "IP"
    )
  )

  covariatesDataExcluded <- list(
    HIV_VLOAD = list(
      description = "Baseline plasma HIV-1 RNA of the trial arm.",
      units = "copies/mL",
      type = "continuous",
      notes = "Tested on Emax and not retained: 'baseline viral load levels had no statistically significant effect on the E-R of InSTIs' (Xu 2016 Results; Table 2 InSTI 'Baseline effect on Emax' = '-'). The authors attribute this to the smaller number of InSTI trials (5 vs 9 for NNRTIs)."
    ),
    AGE = list(
      description = "Age.",
      units = "years",
      type = "continuous",
      notes = "Screened on Emax, EC50, gamma and Kon (Xu 2016 Methods 'Modeling analysis'); not retained in the final model."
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
    n_studies = 5L,
    n_subjects = "not reported; 2-10 patients per arm (Table 1)",
    n_arms = "5 trials, 2-5 active dose arms each plus placebo (Table 1)",
    age_range = "17 years or older (inclusion criterion)",
    disease_state = "HIV-1-infected, antiretroviral treatment-naive adults; the elvitegravir trial (DeJesus 2006) reported combined results for treatment-naive and treatment-experienced patients and was used as reported",
    dose_range = "InSTI monotherapy for 10 days; cabotegravir 5/30 mg QD, dolutegravir 2/10/50 mg QD, elvitegravir 800 mg QD or 200/400/800 mg BID, MK-2 50/200/800 mg QD or 25/100 mg BID, raltegravir 100/200/400/600 mg BID (Table 1)",
    regions = "not reported",
    notes = paste(
      "Model-based meta-analysis of published, regulatory and internal",
      "Merck monotherapy trials identified by a PubMed search to",
      "30 June 2014 (Table 1; Supplementary Material 1). All trials were",
      "randomised, double-blind, multiple-dose, parallel-group and",
      "placebo-controlled. MK-2 was an unpublished Merck trial with 2",
      "patients per arm. Fitted in R nlme (gnls) with observations",
      "weighted by the square root of the arm sample size."
    )
  )

  ini({
    # Xu 2016 Eq. 1: VL = E0 + Edrug + eta + eps; Eq. 2: Edrug = Emax,t *
    # C^gamma / (EC50^gamma + C^gamma) with C = Ctrough / IP; Eq. 3:
    # Emax,t = Emax,drug * (1 - exp(-Kon * t)). Final estimates from Table 2,
    # InSTI column, 'Estimate (RSE%)'.

    # E0 was a non-parametric placebo value for each trial-time combination
    # (Eq. 1 text) and none is reported. Fixed at 0 so d_viral_load is the
    # placebo-adjusted change, as Xu 2016 Figure 4 plots it.
    e0 <- fixed(0)
    label("Placebo change from baseline in HIV-1 RNA, E0; 0 gives the placebo-adjusted drug effect (log10 copies/mL)") # Xu 2016 Eq. 1; value not reported (trial- and time-specific)

    # Table 2 prints -3.20; its footnote a writes 'For InSTI, Emax = 3.20'
    # without the sign. The table value is used: a viral-load DECLINE is
    # negative throughout the paper (Figures 1b and 2b).
    emax <- -3.20
    label("Maximal drug effect relative to placebo, Emax,drug (log10 copies/mL)") # Xu 2016 Table 2, InSTI 'Emax (log10 copies/mL)' = -3.20 (RSE 8.21%)

    lec50 <- log(0.113)
    label("Potency-normalised steady-state trough (Ctrough/IP) giving half of Emax, EC50 (unitless)") # Xu 2016 Table 2, InSTI 'EC50 (Unitless)' = 0.113 (RSE 21.3%)

    hill <- fixed(1)
    label("Hill coefficient of the exposure-response curve, gamma (unitless)") # Xu 2016 Table 2, InSTI 'gamma' = '1 Fixed'; Results: could not be reliably estimated

    lemax_exp_kdes <- log(0.129)
    label("Onset rate constant of the maximal drug effect, Kon (1/day)") # Xu 2016 Table 2, InSTI 'Kon (1/day)' = 0.129 (RSE 14.1%)
  })

  model({
    ec50 <- exp(lec50)
    emax_exp_kdes <- exp(lemax_exp_kdes)

    # Eq. 3: maximal effect attained by time t on treatment (t in days from
    # the first monotherapy dose).
    emaxT <- emax * (1 - exp(-emax_exp_kdes * t))

    # Eq. 2: Emax in the potency-normalised trough (gamma fixed to 1).
    cNorm <- CTROUGH / IC50_HIV1
    edrug <- emaxT * cNorm^hill / (ec50^hill + cNorm^hill)

    # Eq. 1 with the trial random effect and residual error at zero.
    d_viral_load <- e0 + edrug
  })
}
