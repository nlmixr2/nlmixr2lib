Masuda_2026_tolvaptanSodiumPhosphate_cyp_invitro <- function() {
  description <- paste(
    "In vitro (cryopreserved human hepatocytes, donor lot THM). Three-endpoint",
    "Emax concentration-response model for CYP2B6, CYP2C9, and CYP3A4 mRNA",
    "induction by tolvaptan sodium phosphate (OPC-61815) measured in parallel",
    "by RT-qPCR after 48 h incubation (medium refreshed 12 times every 4 h to",
    "limit tolvaptan formation to <= 20%) across 0.02 to 50 uM. Each endpoint",
    "uses the standard baseline-1 induction form fold = 1 + emax * C / (ec50 + C),",
    "where emax is the maximal fold increase above vehicle control (Table S8",
    "Emax) and ec50 is the half-maximal inducing concentration (uM). Parameter",
    "values are from hepatocyte lot THM, which the authors selected as the most",
    "sensitive of the three assayed lots (ACB, COR, THM) based on Emax/EC50",
    "across all three CYPs and carried into their DDI risk assessment. No",
    "between-donor variance or residual error is reported for the single",
    "selected lot, so residual SDs are fixed at zero; all three donor lots and",
    "the rifampicin positive control are compared in the validation vignette.",
    "The paper's Simcyp v19 full-PBPK DDI layer is not packaged because its",
    "whole-body ODEs, tissue partition coefficients, physiology, and CYP",
    "turnover rate constants (kdeg) are platform-internal. Sibling models:",
    "Masuda_2026_tolvaptanSodiumPhosphate_oatp1b1_invitro and",
    "Masuda_2026_tolvaptanSodiumPhosphate_oatp1b3_invitro.",
    sep = " "
  )

  reference <- paste(
    "Masuda M, Matsunaga M, Kaneko Y, Takahashi H, Yamasaki Y, Kim S, Kawai Y.",
    "Physiologically Based Pharmacokinetic Modeling of OPC-61815, A Prodrug of",
    "Tolvaptan, for Prediction of Drug-Drug Interaction.",
    "CPT Pharmacometrics Syst Pharmacol. 2026;15(12):e70390.",
    "doi:10.1002/psp4.70390. PMID: 43149968. PMCID: PMC13844762.",
    "Assay design: Methods, 'In Vitro CYP Induction'.",
    "Lot selection (THM) and Emax/EC50 estimates: Results, 'In Vitro CYP",
    "Induction Parameters of OPC-61815' and Supplementary Information 1,",
    "Table S8.",
    sep = " "
  )

  vignette <- "Masuda_2026_tolvaptanSodiumPhosphate_invitro"

  units <- list(
    time = "h",
    dosing = "(none; static in vitro concentration-response model driven by nominal medium concentration covariate CP_TOLVAPTAN_SODIUM_PHOSPHATE_UM in uM)",
    concentration = "(dimensionless fold mRNA induction over vehicle control; driving substrate concentration in uM)"
  )

  covariateData <- list(
    CP_TOLVAPTAN_SODIUM_PHOSPHATE_UM = list(
      description = paste(
        "Nominal tolvaptan sodium phosphate (OPC-61815) concentration in the",
        "hepatocyte culture medium, supplied as a covariate."
      ),
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Methods 'In Vitro CYP Induction': cryopreserved human hepatocytes",
        "were treated with OPC-61815 over 0.02 to 50 umol/L with medium",
        "exchanged 12 times every 4 h (48 h total) so conversion to tolvaptan",
        "remained <= 20%. Set to 0 for vehicle control (fold = 1 by",
        "construction).",
        sep = " "
      ),
      source_name = "OPC-61815 concentration (umol/L)"
    )
  )

  population <- list(
    species = "in vitro (cryopreserved human hepatocytes, donor lot THM; screened across 3 lots: ACB, COR, THM)",
    n_subjects = 3L,
    n_studies = 1L,
    donor_lots = "ACB, COR, THM (lot THM selected as most sensitive for all three CYPs by Emax/EC50)",
    system = paste(
      "Cryopreserved human hepatocytes incubated with OPC-61815 (0.02 to",
      "50 uM), phenobarbital (50 to 1000 uM, CYP2B6 positive control, NC),",
      "or rifampicin (0.005 to 10 uM, CYP2C9 and CYP3A4 positive control),",
      "with medium refreshed 12 times every 4 h; CYP2B6, CYP2C9, and CYP3A4",
      "mRNA quantified in parallel by RT-qPCR (Methods, 'In Vitro CYP",
      "Induction')."
    ),
    concentration_range = "0.02 to 50 uM nominal OPC-61815",
    disease_state = "not applicable (in vitro primary human hepatocyte assay)",
    notes = paste(
      "Table S8 reports per-lot Emax (fold increase above vehicle) and EC50",
      "(uM) from nonlinear regression for each of the three donor lots. Results",
      "states that lot THM was the most sensitive to OPC-61815 for all three",
      "CYP mRNAs based on Emax/EC50 and was used for the DDI risk assessment.",
      "Because all three CYP mRNAs were quantified in parallel in the same",
      "incubations, they are packaged as three outputs of one model file.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Supplementary Information 1 Table S8, hepatocyte lot THM (selected by
    # the authors as the most sensitive lot across CYP2B6, CYP2C9, CYP3A4).
    # Table S8 reports Emax as the net maximal fold increase above baseline
    # (confirmed by Table S8 Emax/EC50 ratios and by Model Application's
    # 10x Emax / 0.1x EC50 = 100x potency scaling).
    # =====================================================================

    lemax_cyp2b6 <- log(2.24)
    label("Log maximal fractional increase in CYP2B6 mRNA over vehicle control, lot THM (unitless)") # Supp 1 Table S8 'CYP2B6 OPC-61815 Emax (fold)' lot THM = 2.24
    lec50_cyp2b6 <- log(3.54)
    label("Log OPC-61815 concentration for half-maximal CYP2B6 mRNA induction, lot THM (uM)") # Supp 1 Table S8 'CYP2B6 OPC-61815 EC50 (uM)' lot THM = 3.54

    lemax_cyp2c9 <- log(1.24)
    label("Log maximal fractional increase in CYP2C9 mRNA over vehicle control, lot THM (unitless)") # Supp 1 Table S8 'CYP2C9 OPC-61815 Emax (fold)' lot THM = 1.24
    lec50_cyp2c9 <- log(2.87)
    label("Log OPC-61815 concentration for half-maximal CYP2C9 mRNA induction, lot THM (uM)") # Supp 1 Table S8 'CYP2C9 OPC-61815 EC50 (uM)' lot THM = 2.87

    lemax_cyp3a4 <- log(24.3)
    label("Log maximal fractional increase in CYP3A4 mRNA over vehicle control, lot THM (unitless)") # Supp 1 Table S8 'CYP3A4 OPC-61815 Emax (fold)' lot THM = 24.3
    lec50_cyp3a4 <- log(2.37)
    label("Log OPC-61815 concentration for half-maximal CYP3A4 mRNA induction, lot THM (uM)") # Supp 1 Table S8 'CYP3A4 OPC-61815 EC50 (uM)' lot THM = 2.37

    # No residual error model is reported for the per-lot nonlinear
    # regression fits; held at 0 so the model returns deterministic curves.
    addSd_foldCyp2b6 <- fixed(0)
    label("Additive residual SD on fold CYP2B6 mRNA induction; not reported by source (unitless)") # Methods: nonlinear regression; no residual model reported
    addSd_foldCyp2c9 <- fixed(0)
    label("Additive residual SD on fold CYP2C9 mRNA induction; not reported by source (unitless)") # Methods: nonlinear regression; no residual model reported
    addSd_foldCyp3a4 <- fixed(0)
    label("Additive residual SD on fold CYP3A4 mRNA induction; not reported by source (unitless)") # Methods: nonlinear regression; no residual model reported
  })

  model({
    emax_cyp2b6 <- exp(lemax_cyp2b6)
    ec50_cyp2b6 <- exp(lec50_cyp2b6)
    emax_cyp2c9 <- exp(lemax_cyp2c9)
    ec50_cyp2c9 <- exp(lec50_cyp2c9)
    emax_cyp3a4 <- exp(lemax_cyp3a4)
    ec50_cyp3a4 <- exp(lec50_cyp3a4)

    # Fold mRNA induction over vehicle control (baseline = 1 at C = 0).
    foldCyp2b6 <- 1 + emax_cyp2b6 * CP_TOLVAPTAN_SODIUM_PHOSPHATE_UM /
      (ec50_cyp2b6 + CP_TOLVAPTAN_SODIUM_PHOSPHATE_UM)
    foldCyp2c9 <- 1 + emax_cyp2c9 * CP_TOLVAPTAN_SODIUM_PHOSPHATE_UM /
      (ec50_cyp2c9 + CP_TOLVAPTAN_SODIUM_PHOSPHATE_UM)
    foldCyp3a4 <- 1 + emax_cyp3a4 * CP_TOLVAPTAN_SODIUM_PHOSPHATE_UM /
      (ec50_cyp3a4 + CP_TOLVAPTAN_SODIUM_PHOSPHATE_UM)

    # Induction efficiency ratios reported in Table S8 (fold/uM):
    #   CYP2B6: 2.24 / 3.54 = 0.633
    #   CYP2C9: 1.24 / 2.87 = 0.432
    #   CYP3A4: 24.3 / 2.37 = 10.25 (Table S8 prints 10.2)
    ind_eff_cyp2b6 <- emax_cyp2b6 / ec50_cyp2b6
    ind_eff_cyp2c9 <- emax_cyp2c9 / ec50_cyp2c9
    ind_eff_cyp3a4 <- emax_cyp3a4 / ec50_cyp3a4

    foldCyp2b6 ~ add(addSd_foldCyp2b6)
    foldCyp2c9 ~ add(addSd_foldCyp2c9)
    foldCyp3a4 ~ add(addSd_foldCyp3a4)
  })
}
