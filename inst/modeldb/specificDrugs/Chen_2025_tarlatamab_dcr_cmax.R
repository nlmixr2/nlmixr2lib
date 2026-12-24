Chen_2025_tarlatamab_dcr_cmax <- function() {
  description <- paste(
    "Exposure-efficacy Emax model for the probability of DISEASE",
    "CONTROL (complete response, partial response or stable disease",
    "(RECIST)) versus the Cmax, first cycle (CMAX, ng/mL) in adults",
    "with previously treated small cell lung cancer receiving",
    "tarlatamab, pooled from DeLLphi-300 and DeLLphi-301 (Chen 2025, n",
    "= 377). The probability is Emax * CMAX / (EC50 + CMAX) with no",
    "placebo or zero-exposure intercept (Chen 2025 Eq. B): Emax =",
    "0.643, EC50 = 221 ng/mL. There is no PK layer and no ODE; exposure",
    "is supplied as a data column, in the source a post hoc prediction",
    "from the Kong 2025 population PK model. One of 21 models in the",
    "Chen_2025_tarlatamab_* family (5 efficacy endpoints x 3 cycle-1",
    "exposure metrics, plus 6 safety models)."
  )
  reference <- paste(
    "Chen P-W, Minocha M, Kong S, Jiang T, Anderson ES, Parkes A, Martinez P,",
    "Houk BE, Lin C-W. Tarlatamab Exposure-Efficacy and Exposure-Safety",
    "Relationships to Inform Dose Selection in Patients with Small Cell Lung",
    "Cancer. Clin Cancer Res. 2025;31(22):4688-4697.",
    "doi:10.1158/1078-0432.CCR-25-2134. PMCID PMC12616239.",
    "Parameters from Supplemental Table 3 (DCR rows)."
  )
  vignette <- "Chen_2025_tarlatamab_exposure_response"
  units <- list(
    time = "n/a (static cycle-1 landmark regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as a data column)",
    concentration = "prob_dcr (probability of disease control, 0-1)"
  )

  covariateData <- list(
    CMAX = list(
      description = "Model-predicted maximum serum tarlatamab concentration over the first treatment cycle (Cmax, first cycle)",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Supplied as data; this model has no PK layer. Chen 2025 Methods:",
        "derived for each patient from the tarlatamab population PK model",
        "of Kong et al. (Clin Pharmacokinet 2025;64:729-41,",
        "doi:10.1007/s40262-025-01499-z) using the actual dosing records.",
        "The paper does not state whether the concentration is total or",
        "free tarlatamab. Enters LINEARLY through the Emax function (not on",
        "the log scale). Units are ng/mL, the units of the EC50 / IC50 rows",
        "of Supplemental Tables 1-3; Figure 6 plots the same metric in",
        "ug/mL. Figure 6 Cmax quartile medians (safety set, n = 412):",
        "0.352, 4.06, 24.9 and 39.4 ug/mL (352, 4060, 24900 and 39400",
        "ng/mL); quartile ranges 0.001-3.27, 3.27-5.45, 5.45-32.6 and",
        "32.6-81.4 ug/mL."
      ),
      source_name = "Cmax, first cycle"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 377L,
    n_studies = 2L,
    age_range = "32-82 years (median 63)",
    weight_range = "35-149 kg (median 73)",
    sex_female_pct = 36.2,
    race_ethnicity = c(White = 69.4, Asian = 24.3, Black = 1.9, Other = 4.4),
    disease_state = "Small cell lung cancer that progressed or recurred after at least one platinum-based regimen (DeLLphi-300) or after two or more prior lines (DeLLphi-301)",
    dose_range = "Tarlatamab IV 0.003-100 mg every 2 weeks and 200 mg every 3 weeks (DeLLphi-300 dose exploration, including one-step, two-step and extended-infusion cycle-1 regimens); 10 or 100 mg every 2 weeks (DeLLphi-301)",
    regions = "Multinational",
    notes = paste(
      "Efficacy analysis set (Figure 1): 377 of the 412 ER patients,",
      "after excluding 31 DeLLphi-301 safety-monitoring-substudy",
      "patients, 3 DeLLphi-300 patients outside the interim analysis and",
      "1 patient without a baseline target-lesion assessment. Pooled",
      "DeLLphi-300 (phase I, n = 195) and DeLLphi-301 (phase II, n = 217)",
      "patients who received at least one dose of tarlatamab monotherapy",
      "and had at least one post-dose concentration (Chen 2025 Table 1",
      "and Figure 1). Table 1 (n = 412): 64% male; 10.0% ADA-positive at",
      "any time; median baseline sum of target lesion diameters 97 mm",
      "(11-643; 61 missing); 26% brain and 40% liver metastases at",
      "screening; 67% prior PD-1/PD-L1 therapy; prior anticancer",
      "therapies 1 (13%), 2 (53%), 3 (18%), > 3 (15%)."
    )
  )

  ini({
    # Chen 2025 Supplemental Table 3, DCR rows. The fit is the Emax model
    # of Eq. B, p = Emax * PK / (EC50 + PK), selected over the log-linear
    # logistic model by BIC and predictive checks. The printed 95%
    # confidence intervals are asymmetric about the estimates, consistent
    # with estimation of EC50 on the log scale; the values below are the
    # printed point estimates.
    lemax <- log(0.643); label("Maximal probability of disease control from drug effect, Emax (fraction)") # Supplemental Table 3 DCR 'Emax: maximum DCR from drug effect' 0.643, SE 0.0318, 95% CI [0.579, 0.703]
    lec50 <- log(221); label("Cmax, first cycle giving half the maximal probability, EC50 (ng/mL)") # Supplemental Table 3 DCR 'EC50' 221 ng/mL, SE 113, 95% CI [81.2, 603]

    # No between-subject variability and no residual error: the source is
    # a Bernoulli-likelihood regression on one binary outcome per patient.
    # The placeholder additive term exists only because rxode2 requires an
    # observation declaration; see the vignette Assumptions and
    # deviations.
    addSd_prob_dcr <- fixed(0.001); label("Placeholder additive residual SD on the event probability; the source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    # Chen 2025 Eq. B; no zero-exposure intercept, so the probability is 0
    # at CMAX = 0.
    prob_dcr <- emax * CMAX / (ec50 + CMAX)

    prob_dcr ~ add(addSd_prob_dcr)
  })
}
