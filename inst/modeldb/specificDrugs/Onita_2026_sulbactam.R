Onita_2026_sulbactam <- function() {
  description <- paste(
    "Hybrid plasma-plus-cerebrospinal-fluid (CSF) population PK model for",
    "intravenous sulbactam in pediatric patients (Onita 2026). The plasma layer",
    "is the Onita 2025 pediatric two-compartment model carried with every value",
    "fixed (clearance scaled by body weight and by age, each with a fixed 0.75",
    "exponent; central volume linear in body weight); a third CSF compartment",
    "is fed from the central concentration by the physiological CSF flow",
    "(0.021 L/h, fixed) and drains by the same flow divided by a CSF-to-serum",
    "partition coefficient, so steady-state CSF concentration is KPCSF x serum.",
    "KPCSF (0.058 at the cohort-median CSF protein 48 mg/dL and CSF glucose",
    "50.5 mg/dL) rises with CSF protein and falls with CSF glucose, both as",
    "estimated power terms, so meningeal inflammation increases penetration.",
    "Fitted to 22 serum and 27 CSF concentrations from 21 children pooled from",
    "nine published Japanese studies, and used for a 60% T > MIC",
    "probability-of-target-attainment analysis for Acinetobacter baumannii",
    "meningitis."
  )
  reference <- paste(
    "Onita T, Ikawa K. Cerebrospinal pharmacokinetic and pharmacodynamic",
    "evaluation of sulbactam: dosing considerations for Acinetobacter baumannii",
    "meningitis in pediatric patients. J Pediatric Infect Dis Soc.",
    "2026;15(4):piag017. doi:10.1093/jpids/piag017. PMCID PMC13076937.",
    "All parameter values are from Supplementary Table 2; the ODE system is the",
    "display equation set in Methods, 'Cerebrospinal PK Modeling'. The plasma",
    "layer is Onita T et al. J Pediatric Infect Dis Soc. 2025;14(5):piaf043",
    "(doi:10.1093/jpids/piaf043), also available in this package as",
    "Onita_2025_sulbactam.",
    sep = " "
  )
  vignette <- "Onita_2026_sulbactam"
  # Dose in mg and volumes in L, so concentrations are mg/L, numerically equal
  # to the ug/mL the paper uses for concentrations and MICs.
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # The pooled serum and CSF concentrations are total sulbactam ('The total
  # CSF concentration was not adjusted for the free fraction because the
  # protein binding of sulbactam in CSF is currently unknown', Methods 'PK/PD
  # Simulation').
  compartmentData <- list(
    central = list(analyte = "sulbactam", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "sulbactam", units = "mg", specimen = "plasma", verified = TRUE),
    csf = list(analyte = "sulbactam", units = "mg", specimen = "CSF", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Plasma layer only (Supplementary Table 2 footnote a, from Onita 2025):",
        "CL = thetaCL x (BWT/22.45)^0.75 x (AGE/8)^0.75 and",
        "Vcentral = thetaVcentral x (BWT/22.45). Cohort mean 20.4 kg (SD 17.7,",
        "range 4-54.9; Table 1); missing weights were imputed from the 2000",
        "Japanese Children's Body Size Table (Methods 'PK Data')."
      ),
      source_name = "BWT"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power term on CL with a fixed exponent of 0.75, normalised to 8 years",
        "(Supplementary Table 2 footnote a, from Onita 2025). Cohort mean",
        "5.1 years (SD 4.2, range 0.083-13.5; Table 1). Age was also screened",
        "on KPCSF and not retained (Supplementary Figure 3, R = 0.307,",
        "p = 0.175)."
      ),
      source_name = "AGE"
    ),
    CSF_TPRO = list(
      description = "Cerebrospinal-fluid total protein at diagnosis",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Source unit is mg/dL; converted inside model() as CSF_TPRO * 100.",
        "Power term (PRO/48)^thetaPRO on KPCSF, thetaPRO = 0.953, centred on",
        "48 mg/dL (= 0.48 g/L), the cohort median (Supplementary Table 2;",
        "Methods covariate model KPCSF x (xi/median(x))^theta). Cohort mean",
        "131.8 mg/dL (SD 203.3, range 7-750; Table 1); missing values were",
        "imputed to the median of the available data (Methods 'PK Data').",
        "Measured once, at diagnosis; carried as a subject-level constant."
      ),
      source_name = "PRO"
    ),
    CSF_GLU = list(
      description = "Cerebrospinal-fluid glucose at diagnosis",
      units = "mmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Source unit is mg/dL; converted inside model() as CSF_GLU * 18.016.",
        "Inverse power term (50.5/GLU)^thetaGLU on KPCSF, thetaGLU = 0.659, so",
        "KPCSF rises as CSF glucose falls; centred on 50.5 mg/dL",
        "(= 2.803 mmol/L), the cohort median (Supplementary Table 2; Methods",
        "covariate model KPCSF x (median(x)/xi)^theta). Cohort mean 43.6 mg/dL",
        "(SD 20.0, range 2-70; Table 1); missing values imputed to the median.",
        "Measured once, at diagnosis; carried as a subject-level constant."
      ),
      source_name = "GLU"
    )
  )

  covariatesDataExcluded <- list(
    CSF_WBC = list(
      description = "Cerebrospinal-fluid white blood cell count at diagnosis",
      units = "cells/mm^3",
      type = "continuous",
      notes = paste(
        "Screened on KPCSF (Methods 'Cerebrospinal PK Modeling'; Supplementary",
        "Figure 3, R = 0.568 against base-model individual KPCSF) but not",
        "retained in the final model (Results: 'CSF protein and CSF glucose",
        "were incorporated into KPCSF'). Cohort mean 9420.5/mm^3 (range",
        "0-62000; Table 1). Documentation only; no register entry."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 21L,
    n_studies = 9L,
    n_observations = 49L,
    age_range = "0.083-13.5 years",
    age_mean = "5.1 years (SD 4.2)",
    weight_range = "4-54.9 kg",
    weight_mean = "20.4 kg (SD 17.7)",
    sex_female_pct = 19.0,
    age_strata = c(
      "infant (4 weeks to 11 months)" = 5L,
      "child (1-6 years)" = 10L,
      "pediatric (7-16 years)" = 6L
    ),
    disease_state = paste(
      "Pediatric patients with suspected meningitis in whom serum and CSF",
      "sulbactam were measured (14 single-dose, 7 multiple-dose). CSF at",
      "diagnosis: protein 131.8 +/- 203.3 mg/dL (7-750), glucose",
      "43.6 +/- 20.0 mg/dL (2-70), white cells 9420.5 +/- 17591.3/mm^3",
      "(0-62000)."
    ),
    dose_range = "4.5-50 mg/kg sulbactam IV, as a bolus or a 0.5-hour or 1-hour infusion",
    regions = "Japan (all nine source studies are in the Japanese Journal of Antibiotics, 1984 and 1989)",
    notes = paste(
      "Table 1 of Onita 2026 (sex male:female 17:4, so 4/21 = 19.0% female).",
      "22 serum and 27 CSF concentrations, sampled 0.25-4.5 h after the last",
      "dose, were digitised from nine publications found by a MEDLINE search",
      "(Supplementary Table 1 and Figure 2). The plasma layer comes from 122",
      "children in 23 studies (Onita 2025) and the CSF flow and volume from a",
      "physiological reference (ref 13). Only KPCSF's two covariate exponents",
      "and the three CSF interindividual variances were estimated (NONMEM 7.5)."
    )
  )

  ini({
    # ---- Plasma layer (Supplementary Table 2, footnote a: 'parameters derived
    # from [12]', i.e. Onita 2025 sulbactam; every value printed 'Fixed'). The
    # same values, exponents and reference covariates as Onita_2025_sulbactam.
    lcl <- fixed(log(7.65))
    label("Clearance at WT 22.45 kg and AGE 8 years (L/h)") # Supp Table 2: thetaCL(L/h) 7.65 Fixed
    lvc <- fixed(log(4.75))
    label("Central volume of distribution at WT 22.45 kg (L)") # Supp Table 2: thetaVcentral (L) 4.75 Fixed
    lq <- fixed(log(3.03))
    label("Intercompartmental clearance (L/h)") # Supp Table 2: Q (L/h) = thetaQ 3.03 Fixed
    lvp <- fixed(log(4.88))
    label("Peripheral volume of distribution (L)") # Supp Table 2: Vperipheral (L) = thetaVperipheral 4.88 Fixed
    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent on body weight for CL (unitless)") # Supp Table 2 equation 'CL = thetaCL x (BWT/22.45)^0.75 x (AGE/8)^0.75'
    cov_age_cl <- fixed(0.75)
    label("Power exponent on age for CL (unitless)") # Supp Table 2 equation '(AGE/8)^0.75'
    cov_wt_vc <- fixed(1)
    label("Exponent on body weight for central volume (unitless)") # Supp Table 2 equation 'Vcentral = thetaVcentral x (BWT/22.45)', no exponent printed

    # ---- CSF layer (Supplementary Table 2) ----
    lkp_csf <- fixed(log(0.058))
    label("CSF-to-serum partition coefficient at CSF protein 48 mg/dL and CSF glucose 50.5 mg/dL (unitless)") # Supp Table 2: thetaKPCSF 0.058 Fixed (footnote b: median CSF/serum ratio from refs 17-25); Results: 'set to 0.058'
    cov_csf_tpro_kp_csf <- 0.953
    label("Power exponent on (CSF protein / 48 mg/dL) for KPCSF (unitless)") # Supp Table 2: thetaPRO 0.953 (RSE 38.7%), bootstrap 95% CI 0.432-1.78
    cov_csf_glu_kp_csf <- 0.659
    label("Power exponent on (50.5 mg/dL / CSF glucose) for KPCSF (unitless)") # Supp Table 2: thetaGLU 0.659 (RSE 0.06% as printed), bootstrap 95% CI 0.0421-1.51
    lq_csf <- fixed(log(0.021))
    label("CSF flow (L/h)") # Supp Table 2: QCSF (L/h) = thetaQCSF 0.021 Fixed (footnote c, ref 13); Methods 'QCSF = 0.021 (L/h)'
    lv_csf <- fixed(log(0.092))
    label("CSF volume (L)") # Supp Table 2: VCSF (L) = thetaVCSF 0.092 Fixed (footnote c, ref 13); Methods 'VCSF = 0.092 (L)'

    # ---- Interindividual variability (Supplementary Table 2, 'exponential
    # error model'). Entries are VARIANCES (footnote: eta 'normally distributed
    # with a mean of zero and variance'); the four plasma-layer values are the
    # Onita 2025 Table S1 variances, carried fixed. No covariances listed. ----
    etalcl ~ fixed(0.229) # Supp Table 2: etaCL 0.229, carried from Onita 2025 (footnote a)
    etalvc ~ fixed(0.223) # Supp Table 2: etaVcentral 0.223, carried from Onita 2025 (footnote a)
    etalq ~ fixed(0.430) # Supp Table 2: etaQ 0.430, carried from Onita 2025 (footnote a)
    etalvp ~ fixed(0.504) # Supp Table 2: etaVperipheral 0.504, carried from Onita 2025 (footnote a)
    etalkp_csf ~ 0.828 # Supp Table 2: etaKPCSF 0.828 (RSE 50.9%), bootstrap 95% CI 0.112-2.039
    etalq_csf ~ 2.036 # Supp Table 2: etaQCSF 2.036 (RSE 166.3%), bootstrap 95% CI 0.126-469.27
    etalv_csf ~ 2.034 # Supp Table 2: etaVCSF 2.034 (RSE 215.3%), bootstrap 95% CI 0.126-436.06

    # ---- Residual variability (Supplementary Table 2, 'proportional error
    # model'). The single epsilon 0.0699 is a variance (the Onita 2025 value),
    # so SD = sqrt(0.0699) = 0.2644. One epsilon is listed for both matrices;
    # nlmixr2 needs one residual parameter per endpoint, so the same fixed
    # value is carried on each. ----
    propSd <- fixed(0.2644)
    label("Proportional residual SD, serum sulbactam Cc (fraction)") # Supp Table 2: epsilon 0.0699 Fixed; sqrt(0.0699) = 0.2644
    propSd_Ccsf <- fixed(0.2644)
    label("Proportional residual SD, CSF sulbactam Ccsf (fraction)") # Supp Table 2: same single epsilon 0.0699 Fixed
  })

  model({
    # CSF covariates are carried in SI units (CSF_TPRO g/L, CSF_GLU mmol/L);
    # the published equation and its reference values are in mg/dL.
    csf_tpro_mgdl <- CSF_TPRO * 100
    csf_glu_mgdl <- CSF_GLU * 18.016

    # Individual parameters (Supplementary Table 2 parameter equations,
    # exponential IIV). KPCSF = thetaKPCSF x (PRO/48)^thetaPRO x
    # (50.5/GLU)^thetaGLU, the glucose term inverted per the Methods covariate
    # model 'KPCSF x (median(x)/xi)^theta'.
    cl <- exp(lcl + etalcl) * (WT / 22.45)^cov_wt_cl * (AGE / 8)^cov_age_cl
    vc <- exp(lvc + etalvc) * (WT / 22.45)^cov_wt_vc
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)
    kp_csf <- exp(lkp_csf + etalkp_csf) *
      (csf_tpro_mgdl / 48)^cov_csf_tpro_kp_csf *
      (50.5 / csf_glu_mgdl)^cov_csf_glu_kp_csf
    q_csf <- exp(lq_csf + etalq_csf)
    v_csf <- exp(lv_csf + etalv_csf)

    # Methods display equations, in amounts (mg); the infusion rate Rinf
    # enters central through the dosing records:
    #   dX(central)/dt    = Rinf - (CL/Vc + Q/Vc) X(central) + Q X(peripheral)/Vp
    #   dX(peripheral)/dt = Q X(central)/Vc - Q X(peripheral)/Vp
    #   dX(CSF)/dt        = QCSF X(central)/Vc - QCSF X(CSF)/VCSF/KPCSF
    # The CSF exchange does not appear in the central equation: the CSF
    # compartment is a satellite of the plasma model, so the serum profile is
    # exactly that of Onita 2025. At equilibrium Ccsf = KPCSF x Cc.
    d/dt(central) <- -(cl / vc + q / vc) * central + q * peripheral1 / vp
    d/dt(peripheral1) <- q * central / vc - q * peripheral1 / vp
    d/dt(csf) <- q_csf * central / vc - q_csf * csf / v_csf / kp_csf

    Cc <- central / vc
    Ccsf <- csf / v_csf

    Cc ~ prop(propSd)
    Ccsf ~ prop(propSd_Ccsf)
  })
}
