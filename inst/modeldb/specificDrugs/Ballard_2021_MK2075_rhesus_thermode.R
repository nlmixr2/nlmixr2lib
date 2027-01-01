Ballard_2021_MK2075_rhesus_thermode <- function() {
  description <- paste(
    "Preclinical (rhesus monkey). Direct-effect inhibitory Emax pharmacodynamic",
    "model relating terminal total plasma concentration of the selective NaV1.7",
    "inhibitor MK-2075 to forearm thermode heat response score (0-2 scale) at",
    "46 degC in rhesus macaques following subcutaneous administration",
    "(Ballard 2021, Eq. 4, Results, Figure 4). E = E0 * (1 - C / (IC50 + C))",
    "with E0 = 0.80 and IC50 = 7.9 uM (Hill coefficient = 1). PD-only static",
    "model with no PK layer: terminal plasma concentration at 1 h post-dose is",
    "supplied as the covariate CONC_MK2075_UM (uM). Fitted in Phoenix 64",
    "without reported IIV or residual error."
  )
  reference <- paste(
    "Ballard JE, Pall PS, Vardigan J, Zhao F, Holahan MA, Zhou X,",
    "Jochnowitz N, Kraus RL, Klein RM, Henze DA, Houghton AK, Burgey CS,",
    "Gibson C, Struyk A. Translational Pharmacokinetic-Pharmacodynamic",
    "Modeling of NaV1.7 Inhibitor MK-2075 to Inform Human Efficacious Dose.",
    "Front Pharmacol. 2021;12:786078. doi:10.3389/fphar.2021.786078.",
    "PMID: 35002718. PMCID: PMC8740778."
  )
  vignette <- "Ballard_2021_MK2075"
  units <- list(
    time = "h",
    dosing = "(none; PD-only direct-effect model driven by terminal total plasma concentration CONC_MK2075_UM)",
    concentration = "uM (driving covariate CONC_MK2075_UM); heat_response_score is on a 0-2 score scale"
  )

  covariateData <- list(
    CONC_MK2075_UM = list(
      description = "Terminal total plasma concentration of MK-2075 measured 1 h after subcutaneous dosing in rhesus macaques.",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Total (bound plus unbound) plasma concentration C in Ballard 2021",
        "Eq. 4; observed values in Figure 4 span 0 (vehicle) to ~29 uM.",
        "Rhesus plasma fraction unbound fu,p = 0.077 and rhesus in vitro NaV1.7",
        "IC50 = 0.257 uM (Table 2), giving an in vivo/in vitro unbound scalar",
        "of 2.37 at IC50 = 7.9 uM. Set to 0 for vehicle baseline (E = E0)."
      ),
      source_name = "C (Plasma Concentration, uM)"
    )
  )

  population <- list(
    species = "rhesus monkey",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "Healthy rhesus macaques (acute thermal nociception forearm thermode assay)",
    dose_range = "Subcutaneous vehicle or MK-2075 at 2 to 4 dose levels (specific SC dose levels not tabulated; 1-h plasma concentrations 0 to ~29 uM in Figure 4)",
    notes = paste(
      "Forearm thermal stimuli at 44, 46, 48, and 50 degC delivered randomly",
      "with 6 replicates per temperature at 30 min post-SC dose; blood sampled",
      "at 1 h post-dose. Response rated 0 (no movement), 1 (single movement),",
      "or 2 (multiple movements) and averaged across the 6 replicates. Model",
      "fit to the 46 degC score in Phoenix 64 (Build 8.1.0.3530). Note that",
      "Figure 4A mislabels the E0 unit as 'sec' and IC50 as 'EC50'; the",
      "Results text, Eq. 4, Table 2, and Figure 4B confirm a dimensionless",
      "0-2 response score and IC50 = 7.9 +/- 2.7 uM."
    )
  )

  paper_specific_compartments <- c("heat_response_score")

  ini({
    # Ballard 2021 Eq. 4, Results text, Table 2, and Figure 4
    le0 <- log(0.80)
    label("Baseline 46 degC forearm heat response score at zero plasma concentration, E0 (unitless)") # Results & Figure 4A, E0 = 0.80 +/- 0.08 (0-2 score scale)
    lic50 <- log(7.9)
    label("Total plasma concentration reducing heat response score by 50%, IC50 (uM)") # Results & Table 2 & Figure 4, IC50 = 7.9 +/- 2.7 uM

    # Residual error not reported in Ballard 2021; held at zero for
    # deterministic prediction.
    addSd <- fixed(0)
    label("Additive residual error SD on heat response score; not reported in source (unitless)") # not reported in paper
  })

  model({
    e0 <- exp(le0)
    ic50 <- exp(lic50)

    # Ballard 2021 Eq. 4: E = E0 * (1 - C / (IC50 + C))
    heat_response_score <- e0 * (1 - CONC_MK2075_UM / (ic50 + CONC_MK2075_UM))
    heat_response_score ~ add(addSd)
  })
}
