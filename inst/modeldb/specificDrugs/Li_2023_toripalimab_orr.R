Li_2023_toripalimab_orr <- function() {
  description <- paste0(
    "Binomial logistic-regression exposure-efficacy model for the probability ",
    "of objective response (confirmed complete or partial response by ",
    "independent review committee per RECIST v1.1) as a function of average ",
    "toripalimab serum concentration (CAV) in a typical patient (no liver ",
    "disease, ECOG performance status 0) with recurrent or metastatic ",
    "nasopharyngeal carcinoma in the phase III JUPITER-02 study (Li 2023, ",
    "n = 234). The paper publishes this model only as fitted prediction curves ",
    "(Figure 4A); intercept and exposure slope were recovered by digitising ",
    "the Figure 4A curves (R^2 = 0.99985). The paper's final ORR model also ",
    "retained liver disease and ECOG performance status (joint shift -1.68 ",
    "logit for liver disease plus ECOG 1), whose individual coefficients are ",
    "not separately reported and therefore cannot be decomposed here. No PK ",
    "layer and no ODE: CAV is supplied as a data column derived from ",
    "Li_2023_toripalimab."
  )
  reference <- paste(
    "Li L, Qu J, Song M, Zhao Q, Yang Y, Tan X, Hu Y, Li J, Lin Y, Feng H,",
    "Yao S, Keegan P, Chen M. Flat dose regimen of toripalimab based on",
    "model-informed drug development approach. Front Pharmacol. 2023 Jan",
    "13;13:1069818 (eCollection 2022). doi:10.3389/fphar.2022.1069818.",
    "PMID: 36712659. PMCID: PMC9880172.",
    "Coefficients digitised from the fitted curves of Figure 4A.",
    sep = " "
  )
  vignette <- "Li_2023_toripalimab"
  units <- list(
    time = "n/a (static landmark exposure-efficacy regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "prob_orr_central (probability of confirmed CR or PR by IRC per RECIST v1.1, 0-1; also logit_orr)"
  )

  covariateData <- list(
    CAV = list(
      description = "Individual average serum toripalimab concentration (Cave) predicted from the companion PopPK model Li_2023_toripalimab. Supplied as data: this model has no PK layer.",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Set CAV = 0 for the placebo + chemotherapy arm; treated patients in",
        "JUPITER-02 spanned approximately 25.2-94.9 ug/mL (Figure 4 caption).",
        "Enters linearly and uncentred; slope is per 1 ug/mL."
      ),
      source_name = "Cave"
    )
  )

  covariatesDataExcluded <- list(
    ECOG = list(
      description = "Baseline Eastern Cooperative Oncology Group performance status (1 vs 0)",
      units = "(categorical)",
      type = "categorical",
      notes = paste(
        "Retained in Li 2023's final ORR logistic model alongside liver disease",
        "(Figure 4A caption: lower red dotted curve shows a patient with liver",
        "disease and ECOG = 1, shifted by -1.680 logit relative to the typical",
        "patient). Because only the combined curve is plotted and neither",
        "individual coefficient is printed, the separate ECOG effect cannot be",
        "identified; this file encodes the typical-patient curve."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 234L,
    n_studies = 1L,
    n_observations = "234 binary confirmed best-overall-response records (one per patient; IRC RECIST v1.1)",
    disease_state = "Recurrent or metastatic nasopharyngeal carcinoma (JUPITER-02, NCT03581786)",
    dose_range = "Toripalimab 240 mg IV Q3W or placebo in combination with gemcitabine and cisplatin",
    regions = "Asia (multicenter phase III study JUPITER-02)",
    notes = paste(
      "Patients in JUPITER-02 with both PK and best-overall-response data",
      "(Li 2023 Methods, Dataset; Results, ORR and PFS analysis; Figure 4A).",
      "Observed response probability across active Cave quartiles is flat",
      "(approximately 86% across Q1-Q4 vs ~66% in placebo + chemotherapy)."
    )
  )

  ini({
    # Li 2023 Figure 4A: fitted probability of response vs Cave for a typical
    # patient (upper red dotted curve) and a patient with liver disease and
    # ECOG = 1 (lower red dotted curve). Neither coefficient is printed in the
    # text or tables. Digitised by the maintainers from the publisher Figure 4
    # raster (204 paired points over Cave 0-94.2 ug/mL; shared-slope linear
    # logit regression R^2 = 0.99985, max |residual| = 0.056 logit).
    logit_ref   <- 1.182;   label("Logit of ORR probability at CAV = 0 for typical patient without liver disease and ECOG 0 (unitless)") # Figure 4A fitted curve, digitised; intercept 1.18242 (not printed)
    cov_cav_logit <- 0.02337; label("Log-odds of ORR per 1 ug/mL increase in toripalimab CAV (1/(ug/mL))") # Figure 4A fitted curve, digitised; slope 0.023370 per ug/mL (not printed)

    # Bernoulli likelihood in the source; placeholder residual so rxode2 has an
    # error model attached to the probability output.
    addSd_prob_orr_central <- fixed(0.001); label("Placeholder additive residual SD on typical-value ORR probability; source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_orr <- logit_ref + cov_cav_logit * CAV
    prob_orr_central <- expit(logit_orr)
    prob_orr_central ~ add(addSd_prob_orr_central)
  })
}
