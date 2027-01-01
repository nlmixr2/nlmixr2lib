Masuda_2026_tolvaptanSodiumPhosphate_oatp1b3_invitro <- function() {
  description <- paste(
    "In vitro (HEK293 cells expressing human OATP1B3). Michaelis-Menten model",
    "of the net active (OATP1B3-mediated) cellular uptake velocity of tolvaptan",
    "sodium phosphate (OPC-61815) into OATP1B3-transfected HEK293 cells across",
    "nominal substrate concentrations of 1 to 101 uM, paired with the passive",
    "diffusion clearance measured in mock-transfected HEK293 control cells",
    "(0.49 uL/min/10^6 cells). The primary endpoint is the net active uptake",
    "velocity (pmol/min/10^6 cells) fitted by nonlinear regression in R",
    "(Table S7 and Figure S1); derived outputs report the linear-range active",
    "uptake intrinsic clearance (Jmax/Km = 5.10 uL/min/10^6 cells, 5.3-fold",
    "higher than OATP1B1), passive uptake velocity, total uptake velocity, and",
    "active uptake fraction. The paper's Simcyp v19 full-PBPK layer",
    "(13-compartment permeability-limited liver model for OPC-61815 linked to",
    "a 13-compartment tolvaptan PBPK model and Simcyp library perpetrator/victim",
    "files) is not packaged because its whole-body ODEs, tissue partition",
    "coefficients, organ volumes and flows, and S9/hepatocyte scaling factors",
    "are platform-internal. Sibling models:",
    "Masuda_2026_tolvaptanSodiumPhosphate_oatp1b1_invitro (HEK293-OATP1B1",
    "uptake) and Masuda_2026_tolvaptanSodiumPhosphate_cyp_invitro (human",
    "hepatocyte CYP2B6, CYP2C9, and CYP3A4 mRNA induction).",
    sep = " "
  )

  reference <- paste(
    "Masuda M, Matsunaga M, Kaneko Y, Takahashi H, Yamasaki Y, Kim S, Kawai Y.",
    "Physiologically Based Pharmacokinetic Modeling of OPC-61815, A Prodrug of",
    "Tolvaptan, for Prediction of Drug-Drug Interaction.",
    "CPT Pharmacometrics Syst Pharmacol. 2026;15(12):e70390.",
    "doi:10.1002/psp4.70390. PMID: 43149968. PMCID: PMC13844762.",
    "Assay design: Methods, 'In Vitro OATP1B1/1B3 Uptake' and 'Software Tools'.",
    "OATP1B3 Jmax and Km: Results, 'In Vitro OATP1B1/1B3 Uptake Parameters of",
    "OPC-61815'; Supplementary Information 1, Table S7 and Figure S1.",
    "Control HEK293 passive diffusion clearance CLpd: Table 1.",
    sep = " "
  )

  vignette <- "Masuda_2026_tolvaptanSodiumPhosphate_invitro"

  units <- list(
    time = "min",
    dosing = "(none; static in vitro Michaelis-Menten model driven by nominal medium concentration covariate CP_TOLVAPTAN_SODIUM_PHOSPHATE_UM in uM)",
    concentration = "pmol/min/10^6 cells (net active uptake velocity; driving substrate concentration in uM)"
  )

  paper_specific_parameters <- c("lcl_passive")

  covariateData <- list(
    CP_TOLVAPTAN_SODIUM_PHOSPHATE_UM = list(
      description = paste(
        "Nominal tolvaptan sodium phosphate (OPC-61815) concentration in the",
        "in vitro incubation medium, supplied as a covariate."
      ),
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Methods 'In Vitro OATP1B1/1B3 Uptake': substrate concentration range",
        "1 to 101 umol/L in HEK293 control and OATP1B3-expressing HEK293 cells",
        "(five assayed concentrations in Figure S1: approximately 1, 4, 11,",
        "31, and 101 uM). OPC-61815 free-acid MW = 528.92 g/mol (Table 1).",
        "Set to 0 for baseline (zero uptake velocity).",
        sep = " "
      ),
      source_name = "Concentration (uM)"
    )
  )

  population <- list(
    species = "in vitro (HEK293 cells expressing human OATP1B3)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    system = paste(
      "Human embryonic kidney 293 (HEK293) cells stably expressing human",
      "OATP1B3 and mock-transfected HEK293 control cells (Methods, 'In Vitro",
      "OATP1B1/1B3 Uptake')."
    ),
    concentration_range = "1 to 101 uM nominal OPC-61815 (five concentrations in Figure S1: ~1, 4, 11, 31, and 101 uM)",
    disease_state = "not applicable (in vitro transporter assay)",
    notes = paste(
      "Jmax and Km were estimated by nonlinear regression using the",
      "Michaelis-Menten equation in R version 3.5.1 (Methods, 'In Vitro",
      "OATP1B1/1B3 Uptake' and 'Software Tools'). Table S7 reports point",
      "estimates and regression standard errors (Jmax = 124 +/- 7.90",
      "pmol/min/10^6 cells; Km = 24.3 +/- 4.19 uM; Jmax/Km = 5.10 +/- 1.89",
      "uL/min/10^6 cells). Passive diffusion clearance CLpd = 0.49",
      "uL/min/10^6 cells was determined in HEK293 control cells (Table 1).",
      sep = " "
    )
  )

  ini({
    # Results 'In Vitro OATP1B1/1B3 Uptake Parameters of OPC-61815' and
    # Supplementary Information 1 Table S7 (OATP1B3 rows):
    #   Jmax = 124  (SE 7.90) pmol/min/million cells
    #   Km   = 24.3 (SE 4.19) uM
    # Standard errors are regression SEs of the nonlinear fit, not
    # between-subject variability.
    lvmax <- log(124)
    label("Log maximal OATP1B3 active uptake rate of tolvaptan sodium phosphate, Jmax (pmol/min/10^6 cells)") # Results; Supp 1 Table S7 'OATP1B3 Jmax' = 124 (SE 7.90); Figure S1

    lkm <- log(24.3)
    label("Log Michaelis constant for OATP1B3 active uptake of tolvaptan sodium phosphate, Km (uM)") # Results; Supp 1 Table S7 'OATP1B3 Km' = 24.3 (SE 4.19); Figure S1

    # Table 1: CLpd = 0.49 uL/min/million cells, 'Calculated from uptake of
    # OPC-61815 in HEK293 control cells'. Treated as a known assay constant
    # from the control cell line rather than an estimated Michaelis-Menten
    # parameter of the transporter curve.
    lcl_passive <- fixed(log(0.49))
    label("Log passive diffusion uptake clearance in control HEK293 cells, CLpd (uL/min/10^6 cells)") # Table 1 'CLpd' = 0.49

    # No residual error model is reported for the nonlinear regression fit;
    # held at 0 so the model returns the deterministic Michaelis-Menten curve.
    addSd <- fixed(0)
    label("Additive residual SD on OATP1B3 active uptake velocity; not reported by source (pmol/min/10^6 cells)") # Methods: nonlinear regression in R v3.5.1; no residual model reported
  })

  model({
    vmax <- exp(lvmax)
    km <- exp(lkm)
    cl_passive <- exp(lcl_passive)

    # Net active OATP1B3 uptake velocity (pmol/min/10^6 cells), matching the
    # blue fitted curve in Supplementary Information 1 Figure S1.
    uptake <- vmax * CP_TOLVAPTAN_SODIUM_PHOSPHATE_UM /
      (km + CP_TOLVAPTAN_SODIUM_PHOSPHATE_UM)

    # Linear-range intrinsic active uptake clearance:
    # (pmol/min/10^6 cells) / (umol/L) = uL/min/10^6 cells.
    # Table S7 reports Jmax/Km = 5.10 (SE 1.89) uL/min/10^6 cells.
    clint_uptake <- vmax / km

    # Passive diffusion velocity in HEK293 control cells:
    # (uL/min/10^6 cells) * (umol/L) = pmol/min/10^6 cells.
    uptake_passive <- cl_passive * CP_TOLVAPTAN_SODIUM_PHOSPHATE_UM
    uptake_total <- uptake + uptake_passive

    # Active share of total linear-range uptake clearance in this assay.
    f_active_linear <- clint_uptake / (clint_uptake + cl_passive)

    uptake ~ add(addSd)
  })
}
