Cuello_2012_bromochloromethane_twobindingsite_rat_pbpk <- function() {
  description <- paste(
    "Preclinical (rat). PBPK (whole-body, flow-limited, closed-chamber",
    "inhalation gas-uptake; two-binding-site CYP2E1 metabolism). Seven-",
    "compartment Fischer 344 rat model (lung, blood, adipose, rapidly perfused",
    "tissue, slowly perfused tissue, liver, and kidney) calibrated to digitized",
    "closed-chamber vapor-uptake curves (200-4000 ppm, Gargas et al. 1986).",
    "Venous blood and alveolar lung gas exchange are algebraic steady-state",
    "equations (Appendix Eqs. A.2, A.4-A.5); the five perfused tissues and the",
    "closed chamber air pool are dynamic mass-balance ODEs (Eqs. A.6-A.11).",
    "Metabolism is split 94.8% liver / 5.2% kidney and follows the atypical",
    "single-enzyme two-binding-site CYP2E1 hypothesis (Eq. 2; Korzekwa et al.",
    "1998, Evans and Caldwell 2010): first-site Michaelis-Menten constants",
    "(vmax1, km1) plus a second-site intrinsic clearance (cl2 = Vmax2/Km2)",
    "producing an asymptotically linear high-concentration term.",
    "Companion sibling model Cuello_2012_bromochloromethane_twopathway_rat_pbpk",
    "implements the equally plausible two-pathway CYP2E1 + GST hypothesis (Eq. 1).",
    "Deterministic typical-value model (no IIV, no residual error): metabolic",
    "constants were optimized against mean closed-chamber curves via MATLAB",
    "fminsearch. Dosing enters as an initial BCM bolus (mg) into a_chamber.",
    sep = " "
  )
  reference <- paste(
    "Cuello WS, Janes TAT, Jessee JM, Venecek MA, Sawyer ME, Eklund CR,",
    "Evans MV. (2012). Physiologically Based Pharmacokinetic (PBPK) Modeling",
    "of Metabolic Pathways of Bromochloromethane in Rats.",
    "Journal of Toxicology 2012:629781.",
    "doi:10.1155/2012/629781. PMID:22719758; PMCID:PMC3377357.",
    "Physiological, partition, and chamber parameters Table 1;",
    "two-binding-site kinetics Eq. 2; optimized parameters Eq. 4, Table 2,",
    "Figs. 4b and 6; mass-balance ODEs Appendix Eqs. A.1-A.12.",
    sep = " "
  )
  vignette <- "Cuello_2012_bromochloromethane"
  dosing <- "a_chamber"

  paper_specific_parameters <- c("f_met_kidney", "f_met_liver", "k_loss", "n_rats", "qv_qc_ratio")
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L",
    amount = "mg",
    weight = "kg"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Table 1 sets BW = 0.25 kg for adult Fischer 344 rats (cited to Gargas",
        "et al. 1986; Section 2.3 also mentions 225 g as an adult reference",
        "when justifying QCC = 15 L/h/kg^0.75). Tissue volumes scale linearly",
        "with WT and cardiac output scales allometrically as WT^0.75. The",
        "optimized rat-level metabolic constants (vmax1, km1, cl2) are not",
        "body-weight scaled in Eq. 2.",
        sep = " "
      ),
      source_name = "BW"
    )
  )

  compartmentData <- list(
    a_chamber = list(
      analyte = "Bromochloromethane",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    a_rapidly_perfused = list(
      analyte = "Bromochloromethane",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    a_fat = list(
      analyte = "Bromochloromethane",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    a_slowly_perfused = list(
      analyte = "Bromochloromethane",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    a_kidney = list(
      analyte = "Bromochloromethane",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    a_liver = list(
      analyte = "Bromochloromethane",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    a_metabolized = list(
      analyte = "Bromochloromethane, cumulative metabolized amount per rat",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_chamber_loss = list(
      analyte = "Bromochloromethane, cumulative non-biological chamber loss",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  # Closed-chamber air pool (Appendix Eq. A.6, A_inh) and cumulative chamber
  # leak accumulator used to verify exact closed-system mass conservation.
  paper_specific_compartments <- c("a_chamber", "a_chamber_loss")

  population <- list(
    species = "rat (Fischer 344)",
    n_subjects = 15L,
    n_studies = 1L,
    age_range = "adult (Fischer 344 rats; no age term in model)",
    weight_range = "0.25 kg (Table 1; Section 2.3 notes 225 g adult reference)",
    sex_female_pct = NA_real_,
    race_ethnicity = NA_character_,
    disease_state = "healthy adult rats (closed-chamber inhalation toxicology)",
    dose_range = paste(
      "Closed-chamber inhalation vapor uptake at five initial air",
      "concentrations: 200, 500, 1000, 2000, and 4000 ppm (N = 3 rats per",
      "9 L chamber, digitized from Gargas et al. 1986).",
      sep = " "
    ),
    regions = "United States (US EPA / North Carolina State University)",
    notes = paste(
      "Deterministic PBPK optimization against five digitized closed-chamber",
      "mean concentration-time curves from Gargas et al. 1986 (3 rats per",
      "experiment across 5 concentrations, 15 rats total; no individual-level",
      "data, so no IIV or residual error). F344 tissue flows and volumes from",
      "Delp et al. 1998 [11]; cardiac output from Brown et al. 1997 [10],",
      "Delp et al. 1998 [11], and Medinsky et al. 1989 [12]; ventilation-",
      "perfusion ratio from Medinsky et al. 1989 [12]; partition coefficients",
      "and chamber parameters from Gargas et al. 1986 [9]; liver/kidney",
      "metabolic split (94.8% / 5.2%) from Andersen et al. 1987 [25].",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Physiological, chamber, and partition parameters -- Table 1.
    # All are literature constants held constant during optimization.
    # =====================================================================
    qc_per_kg <- fixed(15)
    label("Cardiac output coefficient (L/h/kg^0.75)") # Table 1, 'QCC' = 15 L/hr/kg^0.75 [10-12]
    cov_wt_flow <- fixed(0.75)
    label("Allometric exponent on cardiac output (unitless)") # Table 1, 'QCC' units L/hr/kg^0.75
    qv_qc_ratio <- fixed(1.7)
    label("Alveolar ventilation to cardiac output ratio (unitless)") # Table 1, 'QV' = 1.7 [12]; Section 2.3 ventilation/perfusion ratio

    k_loss <- fixed(0.025)
    label("First-order closed-chamber loss rate constant (1/h)") # Table 1, 'loss' = 0.025 (1/hr) [9]
    n_rats <- fixed(3)
    label("Number of rats in closed chamber (unitless)") # Table 1, 'N' = 3 [9]
    v_chamber <- fixed(9)
    label("Closed-chamber volume (L)") # Table 1, 'Vcha' = 9 (L) [9]

    # Tissue blood flows, fraction of cardiac output (Table 1; [11]).
    # Rapidly perfused flow is the balance q1 = QC - (q2 + q3 + q4 + q5),
    # i.e. fraction 1 - 0.719 = 0.281 (Table 1 misprints 'QV - sum(qi)').
    fq_fat <- fixed(0.082)
    label("Adipose blood flow, fraction of cardiac output (fraction)") # Table 1, 'q2' = 0.082 [11]
    fq_slowly_perfused <- fixed(0.257)
    label("Slowly perfused tissue blood flow, fraction of cardiac output (fraction)") # Table 1, 'q3' = 0.257 (Muscle+bone+skin [11])
    fq_kidney <- fixed(0.138)
    label("Kidney blood flow, fraction of cardiac output (fraction)") # Table 1, 'q4' = 0.138 [11]
    fq_liver <- fixed(0.242)
    label("Liver blood flow, fraction of cardiac output (fraction)") # Table 1, 'q5' = 0.242 [11]

    # Tissue volumes, fraction of body weight (Table 1; [11]).
    # Rapidly perfused volume is 0.91 - sum(Vi) = 0.0725 (blood is 9% of BW).
    fvol_slowly_perfused <- fixed(0.674)
    label("Slowly perfused tissue volume, fraction of body weight (fraction)") # Table 1, 'Vslow' = 0.674 [11]
    fvol_liver <- fixed(0.044)
    label("Liver volume, fraction of body weight (fraction)") # Table 1, 'Vliv' = 0.044 [11]
    fvol_kidney <- fixed(0.0075)
    label("Kidney volume, fraction of body weight (fraction)") # Table 1, 'Vkidney' = 0.0075 [11]
    fvol_fat <- fixed(0.112)
    label("Adipose volume, fraction of body weight (fraction)") # Table 1, 'Vadi' = 0.112 [11]
    fvol_tissue_total <- fixed(0.91)
    label("Total perfused tissue volume excluding 9% blood, fraction of body weight (fraction)") # Table 1, 'Vrap = 0.91 - sum(Vi); Blood is 9% of BW'

    # Partition coefficients (Table 1; [9]).
    pc_blood_air <- fixed(41.5)
    label("Blood:air partition coefficient (unitless)") # Table 1, 'Part' (Eqs. A.3-A.5 'PBld') = 41.5 [9]
    pc_liver <- fixed(0.7)
    label("Liver:blood partition coefficient (unitless)") # Table 1, 'Pliv' = 0.7 [9]
    pc_rapidly_perfused <- fixed(0.7)
    label("Rapidly perfused tissue:blood partition coefficient (unitless)") # Table 1, 'Prap' = 0.7 (assumed same as liver)
    pc_kidney <- fixed(0.7)
    label("Kidney:blood partition coefficient (unitless)") # Table 1, 'Pkid' = 0.7 (assumed same as liver)
    pc_slowly_perfused <- fixed(0.267)
    label("Slowly perfused tissue:blood partition coefficient (unitless)") # Table 1, 'Pslow' = 0.267 (Muscle [9])
    pc_fat <- fixed(7.8)
    label("Adipose:blood partition coefficient (unitless)") # Table 1, 'Padi' = 7.8 [9]

    # Organ split of total body metabolism (Section 2.1.5, Eq. 2; [25]).
    f_met_liver <- fixed(0.948)
    label("Fraction of total body metabolism in liver (fraction)") # Section 2.1.5, Eq. 2: 0.948 [25]
    f_met_kidney <- fixed(0.052)
    label("Fraction of total body metabolism in kidney (fraction)") # Section 2.1.5, Eq. 2: 0.052 [25]

    # =====================================================================
    # Optimized two-binding-site CYP2E1 metabolic parameters.
    # Unrounded MATLAB optimization values printed in Figs. 4b and 6
    # (rounded in Eq. 4 and Table 2 to Vmax1=3.7, Km1=0.3, CL2=0.047;
    # Abstract misprints Km1 units as mg/hour instead of mg/liter).
    # =====================================================================
    vmax <- 3.702
    label("Maximum metabolic rate for first CYP2E1 binding site (mg/h)") # Fig. 4b, Fig. 6: Vmax1 = 3.702 mg/h (Abstract, Eq. 4, Table 2: 3.7 mg/h)
    km <- 0.3018
    label("Affinity constant for first CYP2E1 binding site (mg/L)") # Fig. 4b, Fig. 6: Km1 = 0.3018 mg/L (Eq. 4, Table 2: 0.3 mg/L; Abstract unit typo mg/h)
    cl_cyp2e1_low_affinity <- 0.0472
    label("Clearance ratio Vmax2/Km2 for second CYP2E1 binding site (L/h)") # Fig. 4b, Fig. 6: CL2 = 0.0472 L/h (Abstract, Eq. 4, Table 2: 0.047 L/h)

    # =====================================================================
    # Standard physical constants for ppm <-> mg/L display conversion.
    # Section 5.1 notes params.m converts between ppm and mg/L without
    # printing MW or molar volume; core ODEs operate purely in mg and mg/L.
    # =====================================================================
    mw <- fixed(129.38)
    label("Molecular weight of bromochloromethane, CH2BrCl (g/mol)") # standard chemical constant; not printed in paper (see vignette Errata)
    molar_vol <- fixed(24450)
    label("Ideal-gas molar volume at 25 C and 1 atm for ppm conversion (mL/mol)") # standard gas-law constant; not printed in paper (see vignette Errata)

    # No IIV and no residual error: deterministic PBPK fit to mean curves.
  })

  model({
    # 1. Scaled physiological flows (L/h) and tissue volumes (L).
    qc <- qc_per_kg * WT^cov_wt_flow
    qv <- qv_qc_ratio * qc

    q_fat <- fq_fat * qc
    q_slowly_perfused <- fq_slowly_perfused * qc
    q_kidney <- fq_kidney * qc
    q_liver <- fq_liver * qc
    q_rapidly_perfused <- qc - (q_fat + q_slowly_perfused + q_kidney + q_liver)

    v_slowly_perfused <- fvol_slowly_perfused * WT
    v_liver <- fvol_liver * WT
    v_kidney <- fvol_kidney * WT
    v_fat <- fvol_fat * WT
    v_rapidly_perfused <- (fvol_tissue_total - (fvol_slowly_perfused + fvol_liver + fvol_kidney + fvol_fat)) * WT

    # 2. Venous-effluent concentrations leaving each tissue (mg/L, Appendix)
    #    and chamber air concentration (mg/L).
    c_rapidly_perfused <- a_rapidly_perfused / (v_rapidly_perfused * pc_rapidly_perfused)
    c_fat <- a_fat / (v_fat * pc_fat)
    c_slowly_perfused <- a_slowly_perfused / (v_slowly_perfused * pc_slowly_perfused)
    c_kidney <- a_kidney / (v_kidney * pc_kidney)
    c_liver <- a_liver / (v_liver * pc_liver)
    c_chamber <- a_chamber / v_chamber

    # 3. Algebraic steady-state venous blood, arterial blood, and exhaled air
    #    concentrations (Appendix Eqs. A.2, A.4, A.5).
    c_venous <- (q_rapidly_perfused * c_rapidly_perfused +
      q_fat * c_fat +
      q_slowly_perfused * c_slowly_perfused +
      q_kidney * c_kidney +
      q_liver * c_liver) / qc
    c_arterial <- (qc * c_venous + qv * c_chamber) / (qc + qv / pc_blood_air)
    c_exhaled <- c_arterial / pc_blood_air

    # 4. Two-binding-site CYP2E1 metabolism (Eq. 2).
    met_liver <- f_met_liver * ((vmax * c_liver + cl_cyp2e1_low_affinity * c_liver * c_liver) / (km + c_liver))
    met_kidney <- f_met_kidney * ((vmax * c_kidney + cl_cyp2e1_low_affinity * c_kidney * c_kidney) / (km + c_kidney))

    # 5. Mass-balance ODEs (Appendix Eqs. A.6-A.11) plus accumulators.
    d/dt(a_chamber) <- n_rats * qv * (c_exhaled - c_chamber) - k_loss * a_chamber
    d/dt(a_rapidly_perfused) <- q_rapidly_perfused * (c_arterial - c_rapidly_perfused)
    d/dt(a_fat) <- q_fat * (c_arterial - c_fat)
    d/dt(a_slowly_perfused) <- q_slowly_perfused * (c_arterial - c_slowly_perfused)
    d/dt(a_kidney) <- q_kidney * (c_arterial - c_kidney) - met_kidney
    d/dt(a_liver) <- q_liver * (c_arterial - c_liver) - met_liver
    d/dt(a_metabolized) <- met_liver + met_kidney
    d/dt(a_chamber_loss) <- k_loss * a_chamber

    # 6. Outputs. Cc is arterial blood BCM concentration (mg/L); Cchamber_ppm
    #    is the closed-chamber vapor concentration plotted in Figure 4b;
    #    Cliver is the liver venous-effluent concentration in Eq. 2 and Fig. 6.
    Cc <- c_arterial
    Cvenous <- c_venous
    Cchamber <- c_chamber
    Cchamber_ppm <- c_chamber * molar_vol / mw
    Cexhaled <- c_exhaled
    Cliver <- c_liver
    Cliver_tissue <- a_liver / v_liver
    Ckidney <- c_kidney
    Cfat <- c_fat
    Crapid <- c_rapidly_perfused
    Cslow <- c_slowly_perfused
    Amass_total <- a_chamber +
      n_rats * (a_rapidly_perfused + a_fat + a_slowly_perfused + a_kidney + a_liver + a_metabolized) +
      a_chamber_loss
  })
}
