Jia_2024_kaempferol_ast_rat <- function() {
  description <- paste(
    "Preclinical (Sprague-Dawley rat, pituitrin-induced myocardial ischemia).",
    "Effect-compartment-linked sigmoid Emax PK/PD model relating plasma",
    "kaempferol concentration to plasma aspartate aminotransferase (AST) activity after a single",
    "2 g/kg oral dose of Rhodiola crenulata ethanol extract in myocardial-ischemia",
    "rats (MDG, n = 6; Jia 2024 Tables 6-7). There is no structural PK model:",
    "Jia 2024 reports non-compartmental PK summaries only (Table 5), so",
    "kaempferol plasma concentration enters as the external time-varying",
    "covariate CP_KAEMPFEROL_NGML (ng/mL = ug/L) and is converted to ug/mL (= mg/L,",
    "dividing by 1000) to match the DAS 3.2.8 concentration scale of Table 7",
    "ED50, driving an effect compartment (Ke0 = 2.998 1/h) and a sigmoid Emax",
    "response without baseline (E = Emax * Ce^gamma / (ED50^gamma + Ce^gamma);",
    "Emax = 1422.742, ED50 = 0.01 ug/mL, gamma = 0.451; R^2 = 0.417, p = 0.323).",
    "AST was rejected by Jia 2024 as unsuitable for PK-PD correlation (p > 0.05), but is encoded as printed in Tables 6-7. ED50 sits at the 0.01 ug/mL lower estimator bound. Ke0 sits at the 2.998 1/h upper estimator bound.",
    "Biomarker activity units are not stated in the paper, and neither",
    "between-subject variability nor residual error SD was reported (addSd is",
    "fixed at 0). One of 25 constituent-by-biomarker fits from Jia 2024",
    "Tables 6-7 sharing the vignette Jia_2024_rhodiola_crenulata."
  )
  reference <- paste(
    "Jia Z, Zou G, Xie Y, Zhang E, Yimingjiang M, Cheng X, Fang C, Wei F.",
    "(2024). Pharmacokinetic-Pharmacodynamic Correlation Analysis of Rhodiola",
    "crenulata in Rats with Myocardial Ischemia. Pharmaceuticals 17(5):595.",
    "doi:10.3390/ph17050595. PMCID: PMC11124525.",
    "Model equations: Table 6. Parameter estimates: Table 7 (kaempferol,",
    "AST column). Plasma PK profiles and NCA: Figure 4 and Table 5.",
    "Biomarker profiles: Figures 1 and 5."
  )
  vignette <- "Jia_2024_rhodiola_crenulata"
  units <- list(
    time = "h",
    dosing = "none (kaempferol plasma concentration enters as covariate CP_KAEMPFEROL_NGML in ng/mL)",
    concentration = "not stated (AST activity units not stated in Jia 2024; driving covariate CP_KAEMPFEROL_NGML is in ng/mL)"
  )

  depends <- c("CP_KAEMPFEROL_NGML")

  covariateData <- list(
    CP_KAEMPFEROL_NGML = list(
      description = "Instantaneous plasma concentration of kaempferol supplied as an external time-varying covariate driving the effect compartment",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying plasma concentration in ng/mL (= ug/L), matching Figure 4",
        "and Table 5; converted inside model() to ug/mL (= mg/L, / 1000) to match",
        "the concentration scale of Table 7 ED50 (confirmed against Figure 5).",
        "Jia 2024 reports non-compartmental PK parameters only (Table 5) and no",
        "compartmental PK model, so users supply the plasma trajectory externally.",
        "Observed MDG mean Cmax = 38.40 +/- 4.92 ug/L at Tmax = 0.75 +/- 0 h",
        "and AUC(0-t) = 354.36 +/- 50.37 ug*h/L after 2 g/kg oral Rhodiola",
        "crenulata ethanol extract (Table 5); assay LOQ = 1 ng/mL (Table 1).",
        "Set to 0 before dosing."
      ),
      source_name = "C (Jia 2024 Table 6; Figure 4 plasma concentration in ng/mL; Table 5 in ug/L)"
    )
  )

  compartmentData <- list(
    effect = list(
      analyte = "kaempferol",
      units = "ug/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = 6L,
    n_studies = 1L,
    weight_range = "200 +/- 5 g (mean +/- SD)",
    sex_female_pct = 0,
    disease_state = "pituitrin-induced acute myocardial ischemia (single IP injection 20 U/kg in 10 mL/kg saline)",
    dose_range = "Rhodiola crenulata ethanol extract 2 g/kg single oral gavage (individual constituent doses in the extract are not reported)",
    sampling = "Fundus venous plexus blood sampled at 0, 5, 10, 15, 30, 45 min and 1, 2, 4, 6, 8, 12, 24 h post-gavage",
    regions = "China (Beijing / Nanchang)",
    notes = paste(
      "Male Sprague-Dawley rats (200 +/- 5 g) divided into four groups of n = 6:",
      "sham (SG), sham + RC extract (SDG), myocardial ischemia model (MG), and",
      "myocardial ischemia model + RC extract (MDG); Methods 4.4. PK-PD models",
      "in Tables 6-7 were fitted in DAS 3.2.8 to the MDG (n = 6) mean profiles.",
      "No individual-level variability or residual error SD was reported."
    )
  )

  ini({
    # Jia 2024 Table 7 (kaempferol, AST column; R^2 = 0.417, p = 0.323)
    # and Table 6 equation: E = 1422.742*C^0.451 / (0.01^0.451 + C^0.451).
    lemax <- log(1422.742)
    label("Log maximal AST response Emax (not stated)") # Jia 2024 Table 7, kaempferol AST Emax = 1422.742

    lec50 <- log(0.01)
    label("Log effect-site kaempferol concentration for half-maximal AST response ED50 (ug/mL)") # Jia 2024 Table 7, kaempferol AST ED50 = 0.01 (ug/mL = mg/L scale) [estimator lower bound]

    hill <- 0.451
    label("Hill sigmoid shape factor gamma (unitless)") # Jia 2024 Table 7, kaempferol AST gamma = 0.451

    lke0 <- log(2.998)
    label("Log effect-compartment equilibration rate constant Ke0 (1/h)") # Jia 2024 Table 7, kaempferol AST Ke0 = 2.998 [estimator upper bound]

    # Table 7 reports R^2 and p only, with no residual SD or parameter SEs.
    addSd <- fixed(0)
    label("Additive residual SD on AST; not reported in source (not stated)") # Jia 2024 Table 7 reports R^2 and p only
  })

  model({
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    ke0 <- exp(lke0)

    # Convert plasma concentration from ng/mL (= ug/L, Figure 4 / Table 5) to
    # ug/mL (= mg/L, DAS 3.2.8 scale of Table 7 ED50; verified against Figure 5).
    cp_ugml <- CP_KAEMPFEROL_NGML / 1000

    # Effect-compartment equilibration (Table 7 Ke0 in 1/h), capturing the
    # hysteresis lag described in Jia 2024 Abstract and Discussion p. 10.
    d/dt(effect) <- ke0 * (cp_ugml - effect)
    effect(0) <- 0

    # max(effect, 0): integration noise can take the effect-site concentration
    # slightly negative, where a non-integer Hill power would return NaN.
    effect_pos <- max(effect, 0)

    # Jia 2024 Tables 6-7 sigmoid Emax model (no baseline E0 term):
    #   E = Emax * Ce^gamma / (ED50^gamma + Ce^gamma)
    ast <- emax * effect_pos^hill / (ec50^hill + effect_pos^hill)
    ast ~ add(addSd)
  })
}
