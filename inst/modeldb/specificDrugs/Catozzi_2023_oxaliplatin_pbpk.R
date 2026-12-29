Catozzi_2023_oxaliplatin_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, 9 compartments, deterministic MATLAB CMA-ES fit).",
    "Mechanistic whole-body human pharmacokinetic model of oxaliplatin",
    "(measured as platinum, Pt) inferred from ex vivo whole-blood kinetics",
    "and calibrated to clinical patient data (130 mg/m^2 2-h IV infusion,",
    "572.6 umol for a reference BSA of 1.75 m^2) plus a 5-day 55% renal",
    "elimination constraint. Tracks free and protein-bound Pt in plasma,",
    "red blood cells (RBCs), liver, and lumped non-eliminating organs, plus",
    "cumulative renal elimination (urine). Plasma and intracellular binding",
    "and unbinding rate constants are carried directly from the human ex vivo",
    "independent whole-blood fit (Table 1; ODEs_invivo.m), and plasma-RBC",
    "exchange clearances are scaled by total RBC volume (2142 / 2.1 = 1020).",
    "Liver and non-eliminating organ bidirectional exchange clearances and",
    "first-order renal elimination from free plasma Pt are estimated from",
    "total plasma Pt alone, yielding an ultrafiltrate renal clearance of",
    "4.07 L/h (kel * v_plasma). States hold molar amounts (umol); Cc and",
    "Cc_free report total and unbound plasma Pt concentrations (umol/L).",
    "Deterministic typical-patient model with no between-subject variability",
    "or residual error. The ex vivo three-species whole-blood model is",
    "Catozzi_2023_oxaliplatin_exvivo_pbpk.",
    sep = " "
  )
  reference <- paste(
    "Catozzi S, Hill R, Li XM, Dulong S, Collard E, Ballesta A.",
    "Interspecies and in vitro-in vivo scaling for quantitative modeling of",
    "whole-body drug pharmacokinetics in patients: Application to the",
    "anticancer drug oxaliplatin. CPT Pharmacometrics Syst Pharmacol.",
    "2023;12(2):221-235. doi:10.1002/psp4.12895. PMID: 36537068.",
    "PMCID: PMC9931436. Equations: Supplementary File S1 Section 1.2 and",
    "Supplementary File S2 Section 1.2 (ODEs_invivo.m). Parameter values:",
    "Results p. 231, Table 1 (Independent fits, Human all), Supplementary",
    "File S1 Tables S1-S2, and Supplementary File S2 (invivo_plot.m,",
    "ODEs_invivo.m).",
    sep = " "
  )
  vignette <- "Catozzi_2023_oxaliplatin_pbpk"
  units <- list(time = "h", dosing = "umol", concentration = "umol/L")

  # Intravenous oxaliplatin infusion enters unbound plasma Pt (umol).
  dosing <- c("plasma_unbound")

  paper_specific_compartments <- c(
    "plasma_unbound",
    "plasma_bound",
    "rbc_unbound",
    "rbc_bound",
    "liver_unbound",
    "liver_bound",
    "other_unbound",
    "other_bound"
  )

  paper_specific_parameters <- c(
    "lkb_plasma",
    "lkb_tissue"
  )

  compartmentData <- list(
    plasma_unbound = list(
      analyte = "unbound platinum (oxaliplatin-derived)",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    plasma_bound = list(
      analyte = "protein-bound platinum (oxaliplatin-derived)",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    rbc_unbound = list(
      analyte = "unbound platinum (oxaliplatin-derived)",
      units = "umol",
      specimen = "blood cell",
      verified = TRUE
    ),
    rbc_bound = list(
      analyte = "protein-bound platinum (oxaliplatin-derived)",
      units = "umol",
      specimen = "blood cell",
      verified = TRUE
    ),
    liver_unbound = list(
      analyte = "unbound platinum (oxaliplatin-derived)",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_bound = list(
      analyte = "protein-bound platinum (oxaliplatin-derived)",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_unbound = list(
      analyte = "unbound platinum (oxaliplatin-derived)",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_bound = list(
      analyte = "protein-bound platinum (oxaliplatin-derived)",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    urine = list(
      analyte = "eliminated platinum (oxaliplatin-derived)",
      units = "umol",
      specimen = "urine",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 13L,
    n_studies = 1L,
    sex_female_pct = 46.2,
    disease_state = "Advanced-stage solid tumors with normal renal function",
    dose_range = "130 mg/m^2 oxaliplatin over 2-h IV infusion every 3 weeks (572.6 umol for reference BSA 1.75 m^2)",
    notes = paste(
      "Clinical patient dataset from Graham et al. (2000, ref. 36): 7 men",
      "and 6 women with advanced solid tumors and normal renal function",
      "receiving 130 mg/m^2 oxaliplatin as a 2-h IV infusion. Observations",
      "were binned into 0.5-h intervals over 0-4 h and 4-h intervals",
      "thereafter (Methods and Supplement S2 global_variables_invivo.m).",
      "Only total plasma Pt and a 55% 5-day renal clearance constraint",
      "(ref. 46) were used for parameter estimation; plasma ultrafiltrate",
      "and total RBC Pt were held out for validation.",
      sep = " "
    )
  )

  ini({
    # Estimated whole-body in vivo parameters (Supplement S2 invivo_plot.m
    # full-precision best-fit vector; Results p. 231 prints 5589, 88393, 1.376)
    lps_liver <- log(5558.8866); label("Bidirectional plasma-liver platinum exchange clearance (mL/h)") # Supplement S2 invivo_plot.m k_lp = k_pl = 5558.88662352992 mL/h (Results p. 231 prints 5589 [4184, 7106])
    lps_other <- log(88393.0577); label("Bidirectional plasma-organs platinum exchange clearance (mL/h)") # Supplement S2 invivo_plot.m k_po = k_op = 88393.0576669774 mL/h (Results p. 231: 88393 [87600, 91552])
    lkel <- log(1.376324); label("First-order renal elimination rate constant from unbound plasma platinum (1/h)") # Supplement S2 invivo_plot.m c_p = 1.37632445750443 h^-1 (Results p. 231: 1.376 [1.375, 1.377])

    # Carried from human ex vivo independent whole-blood fit (Table 1
    # Independent fits - Human all; Supplement S2 ODEs_invivo.m)
    lkb_plasma <- fixed(log(1.45)); label("Plasma platinum protein binding rate constant (1/h)") # ODEs_invivo.m b_p = 1.45; Table 1 Independent fits Human kbp = 1.45 h^-1
    lku_plasma <- fixed(log(0.24)); label("Plasma platinum protein unbinding rate constant (1/h)") # ODEs_invivo.m u_p = 0.24; Table 1 Independent fits Human kup = 0.24 h^-1
    lkb_tissue <- fixed(log(2.61)); label("Intracellular (RBC, liver, organs) platinum binding rate constant (1/h)") # ODEs_invivo.m b_e = b = 2.61; Table 1 Independent fits Human kb = 2.61 h^-1
    lku_tissue <- fixed(log(0.39)); label("Intracellular (RBC, liver, organs) platinum unbinding rate constant (1/h)") # ODEs_invivo.m u_e = u = 0.39; Table 1 Independent fits Human ku = 0.39 h^-1
    lclin_rbc_exvivo <- fixed(log(3.40)); label("Ex vivo human plasma-to-RBC platinum uptake clearance (mL/h)") # ODEs_invivo.m k_pe = 3.40 * V_eryth_WB / Ve_invitro; Table 1 Independent fits Human kin = 3.40 mL/h
    lclef_rbc_exvivo <- fixed(log(3.80)); label("Ex vivo human RBC-to-plasma platinum efflux clearance (mL/h)") # ODEs_invivo.m k_ep = 3.80 * V_eryth_WB / Ve_invitro; Table 1 Independent fits Human kout = 3.80 mL/h

    # Human physiological volumes and hematocrit (Supplement S1 Tables S1-S2;
    # Supplement S2 global_variables_invivo.m)
    v_blood <- fixed(5100); label("Human whole-body blood volume (mL)") # Table S1: Human in vivo Blood volume V = 5100 mL
    v_blood_exvivo <- fixed(5); label("Ex vivo whole-blood reference volume for RBC surface scaling (mL)") # Table S1: Human in vitro Blood volume V = 5 mL
    hct <- fixed(0.42); label("Human hematocrit (fraction)") # Table S2: Human Hematocrit = 42% (gives Vp = 2958 mL, Vr = 2142 mL)
    v_liver <- fixed(1057); label("Human liver volume (mL)") # Table S1: Liver volume Vl = 1057 mL
    v_other <- fixed(73900); label("Human non-eliminating organs volume (mL)") # Table S1: Organs' volume Vo = 73900 mL

    # Residual error (deterministic CMA-ES fit; no estimated error parameter)
    propSd <- fixed(0); label("Proportional residual error; zero, not reported by the source (fraction)") # Methods: deterministic CMA-ES least-squares fit
  })

  model({
    # 1. Physiological volumes (mL) and ex vivo-to-in vivo RBC scaling factor
    v_plasma <- (1 - hct) * v_blood
    v_rbc <- hct * v_blood
    v_rbc_exvivo <- hct * v_blood_exvivo
    rbc_scale <- v_rbc / v_rbc_exvivo

    # 2. Structural rate constants (1/h) and transport clearances (mL/h)
    kb_plasma <- exp(lkb_plasma)
    ku_plasma <- exp(lku_plasma)
    kb_tissue <- exp(lkb_tissue)
    ku_tissue <- exp(lku_tissue)
    clin_rbc <- exp(lclin_rbc_exvivo) * rbc_scale
    clef_rbc <- exp(lclef_rbc_exvivo) * rbc_scale
    ps_liver <- exp(lps_liver)
    ps_other <- exp(lps_other)
    kel <- exp(lkel)

    # 3. Concentrations in umol/mL (= mmol/L)
    c_plasma_unbound_ml <- plasma_unbound / v_plasma
    c_plasma_bound_ml <- plasma_bound / v_plasma
    c_rbc_unbound_ml <- rbc_unbound / v_rbc
    c_rbc_bound_ml <- rbc_bound / v_rbc
    c_liver_unbound_ml <- liver_unbound / v_liver
    c_liver_bound_ml <- liver_bound / v_liver
    c_other_unbound_ml <- other_unbound / v_other
    c_other_bound_ml <- other_bound / v_other

    # 4. ODE system (amount form of Supplement S1 Section 1.2 and ODEs_invivo.m)
    d/dt(plasma_unbound) <- -(ps_liver + clin_rbc + ps_other) * c_plasma_unbound_ml +
      ps_liver * c_liver_unbound_ml +
      clef_rbc * c_rbc_unbound_ml +
      ps_other * c_other_unbound_ml -
      (kb_plasma + kel) * plasma_unbound +
      ku_plasma * plasma_bound
    d/dt(plasma_bound) <- kb_plasma * plasma_unbound - ku_plasma * plasma_bound

    d/dt(rbc_unbound) <- clin_rbc * c_plasma_unbound_ml - clef_rbc * c_rbc_unbound_ml -
      kb_tissue * rbc_unbound + ku_tissue * rbc_bound
    d/dt(rbc_bound) <- kb_tissue * rbc_unbound - ku_tissue * rbc_bound

    d/dt(liver_unbound) <- ps_liver * (c_plasma_unbound_ml - c_liver_unbound_ml) -
      kb_tissue * liver_unbound + ku_tissue * liver_bound
    d/dt(liver_bound) <- kb_tissue * liver_unbound - ku_tissue * liver_bound

    d/dt(other_unbound) <- ps_other * (c_plasma_unbound_ml - c_other_unbound_ml) -
      kb_tissue * other_unbound + ku_tissue * other_bound
    d/dt(other_bound) <- kb_tissue * other_unbound - ku_tissue * other_bound

    d/dt(urine) <- kel * plasma_unbound

    # 5. Outputs: concentrations in umol/L (= uM = nmol/mL = 1000 * umol/mL)
    Cc_unbound <- c_plasma_unbound_ml * 1000
    Cc_bound <- c_plasma_bound_ml * 1000
    Cc <- (c_plasma_unbound_ml + c_plasma_bound_ml) * 1000
    Crbc_unbound <- c_rbc_unbound_ml * 1000
    Crbc_bound <- c_rbc_bound_ml * 1000
    Crbc <- (c_rbc_unbound_ml + c_rbc_bound_ml) * 1000
    Cliver_unbound <- c_liver_unbound_ml * 1000
    Cliver_bound <- c_liver_bound_ml * 1000
    Cliver <- (c_liver_unbound_ml + c_liver_bound_ml) * 1000
    Cother_unbound <- c_other_unbound_ml * 1000
    Cother_bound <- c_other_bound_ml * 1000
    Cother <- (c_other_unbound_ml + c_other_bound_ml) * 1000

    Cc ~ prop(propSd)
  })
}
