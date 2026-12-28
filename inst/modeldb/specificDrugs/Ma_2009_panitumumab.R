Ma_2009_panitumumab <- function() {
  description <- "Two-compartment population PK model for panitumumab in adults with advanced solid tumors (Ma 2009), with parallel linear and Michaelis-Menten elimination from the central compartment."
  reference <- "Ma P, Yang BB, Wang YM, Peterson M, Narayanan A, Sutjandra L, Rodriguez R, Chow A. Population pharmacokinetic analysis of panitumumab in patients with advanced solid tumors. J Clin Pharmacol. 2009;49(10):1142-1156. doi:10.1177/0091270009344989"
  vignette <- "Ma_2009_panitumumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "panitumumab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "panitumumab", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline body weight; power-function covariate on CL, V1 (vc), and Vmax referenced to 80 kg (Ma 2009 Table III).",
      source_name = "WT"
    ),
    AGE = list(
      description = "Baseline age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline age; power-function covariate on Vmax referenced to 60 years (Ma 2009 Table III).",
      source_name = "AGE"
    ),
    SEXF = list(
      description = "Biological sex indicator, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Ma 2009 Table III footnote a defines SEX as 1 for female and 0 for male, matching canonical SEXF directly. Applied multiplicatively as theta^SEXF on CL (0.769) and V1 (0.831).",
      source_name = "SEX"
    ),
    TUMTP_NSCLC = list(
      description = "Non-small cell lung cancer tumor-type indicator, 1 = NSCLC, 0 = other",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (colorectal cancer reference when TUMTP_NSCLC = TUMTP_RCC = TUMTP_OTHER = 0)",
      notes = "Source binary indicator LUNG = 1 for non-small cell lung cancer (13.7% of cohort, n = 164), 0 otherwise (Ma 2009 Table I and Table III footnote a). Applied as 0.861^TUMTP_NSCLC on CL.",
      source_name = "LUNG"
    ),
    TUMTP_RCC = list(
      description = "Renal cell carcinoma tumor-type indicator, 1 = renal cancer, 0 = other",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (colorectal cancer reference when TUMTP_NSCLC = TUMTP_RCC = TUMTP_OTHER = 0)",
      notes = "Source binary indicator RENAL = 1 for renal cancer (17.7% of cohort, n = 212), 0 otherwise (Ma 2009 Table I and Table III footnote a). Applied as 0.957^TUMTP_RCC on CL (retained in final model Table III; 90% CI 0.873-1.03 spans 1).",
      source_name = "RENAL"
    ),
    TUMTP_OTHER = list(
      description = "Other solid tumors indicator, 1 = other solid tumors, 0 = colorectal, NSCLC, or renal",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (colorectal cancer reference when TUMTP_NSCLC = TUMTP_RCC = TUMTP_OTHER = 0)",
      notes = "Source binary indicator OTHER = 1 for solid tumors other than colorectal, NSCLC, or renal (11.3% of cohort, n = 136; e.g., prostate, esophageal, pancreatic, breast per Table IV footnote a), 0 otherwise (Ma 2009 Table I and Table III footnote a). Applied as 0.870^TUMTP_OTHER on CL.",
      source_name = "OTHER"
    )
  )

  covariatesDataExcluded <- list(
    RACE_JAPANESE = list(
      description = "Japanese heritage indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Japanese)",
      notes = "Evaluated on CL, V1, and Vmax in covariate selection and by 1000-run randomization test (P = 0.817, 994 available runs; ratios 0.900, 0.910, 0.910 with 90% CIs spanning 1); not retained in final model (Ma 2009 Results p. 1152).",
      source_name = "Japanese"
    ),
    ADA_POS = list(
      description = "Anti-panitumumab antibody positive status indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (antibody negative)",
      notes = "Evaluated post hoc on steady-state exposure at 6 mg/kg Q2W (overall immunogenicity 3.4%, 18/530 across 6 studies; AUC 8% lower, t-test P = 0.35, Cmax P = 0.44, Cmin P = 0.31); not included in final model (Ma 2009 Results p. 1151).",
      source_name = "Pos"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1200L,
    n_studies = 14L,
    age_median = "62 years (male), 59 years (female)",
    age_mean_sd = "61 +/- 11 years (male), 59 +/- 12 years (female)",
    weight_median = "83.6 kg (male), 65.9 kg (female)",
    weight_mean_sd = "85.9 +/- 18.4 kg (male), 69.8 +/- 19.0 kg (female)",
    sex_female_pct = 36.4,
    race_ethnicity = c(
      White = 84.0,
      Black = 6.6,
      Hispanic = 4.3,
      Japanese = 3.2,
      Asian_non_Japanese = 1.6,
      Other = 0.4
    ),
    disease_state = "Advanced solid tumors (colorectal 57.3%, renal 17.7%, non-small cell lung 13.7%, other solid tumors 11.3%)",
    dose_range = "0.01-9 mg/kg IV infusion (1-2 h) QW, Q2W, or Q3W (2.5 mg/kg QW 40.3%, 6 mg/kg Q2W 44.9%, 9 mg/kg Q3W 4.2%, other multiple dose 10.6%)",
    regions = "Multiregional (including 2 studies conducted exclusively in Japanese patients, n = 38)",
    notes = "Demographics from Ma 2009 Table I (N = 1200 patients, 8482 serum panitumumab concentrations from 14 Phase I-III clinical studies; 384 intensive PK, 816 peak/trough; 86.0% monotherapy, 14.0% concurrent chemotherapy). Concomitant chemotherapy (IFL, FOLFIRI, paclitaxel/carboplatin) and baseline tumor EGFR staining intensity did not alter panitumumab PK."
  )

  ini({
    # Structural PK parameters for reference male patient (80 kg, 60 years, colorectal cancer)
    lcl   <- log(0.273); label("Linear clearance at reference covariates (L/day)")                       # Table III: theta_CL = 0.273 L/d (90% CI 0.258-0.294)
    lvc   <- log(3.95);  label("Central volume of distribution at reference covariates (L)")             # Table III: theta_V1 = 3.95 L (90% CI 3.83-4.10)
    lvp   <- log(2.59);  label("Peripheral volume of distribution (L)")                                  # Table III: theta_V2 = 2.59 L (90% CI 2.30-2.87)
    lq    <- log(0.390); label("Inter-compartmental clearance (L/day)")                                  # Table III: theta_Q = 0.390 L/d (90% CI 0.323-0.475)
    lvmax <- log(12.1);  label("Maximum Michaelis-Menten elimination rate at reference covariates (mg/day)") # Table III: theta_Vmax = 12.1 mg/d (90% CI 11.4-12.7)
    lkm   <- log(0.426); label("Michaelis-Menten constant (ug/mL)")                                      # Table III: theta_Km = 0.426 mcg/mL (90% CI 0.364-0.586)

    # Covariate effects on CL
    cov_wt_cl          <- 0.411; label("Power exponent of body weight on CL (unitless)")                   # Table III: theta_CL,WT = 0.411 (90% CI 0.261-0.572)
    cov_sexf_cl        <- 0.769; label("Multiplicative factor of female sex on CL (unitless)")             # Table III: theta_CL,SEX = 0.769 (90% CI 0.721-0.818)
    cov_tumtp_nsclc_cl <- 0.861; label("Multiplicative factor of NSCLC on CL (unitless)")                  # Table III: theta_CL,LUNG = 0.861 (90% CI 0.799-0.937)
    cov_tumtp_rcc_cl   <- 0.957; label("Multiplicative factor of renal cancer on CL (unitless)")           # Table III: theta_CL,RENAL = 0.957 (90% CI 0.873-1.03)
    cov_tumtp_other_cl <- 0.870; label("Multiplicative factor of other solid tumors on CL (unitless)")     # Table III: theta_CL,OTHER = 0.870 (90% CI 0.792-0.956)

    # Covariate effects on Vc (V1)
    cov_wt_vc   <- 0.526; label("Power exponent of body weight on Vc (unitless)")                          # Table III: theta_V1,WT = 0.526 (90% CI 0.415-0.632)
    cov_sexf_vc <- 0.831; label("Multiplicative factor of female sex on Vc (unitless)")                    # Table III: theta_V1,SEX = 0.831 (90% CI 0.792-0.871)

    # Covariate effects on Vmax
    cov_wt_vmax  <-  0.621; label("Power exponent of body weight on Vmax (unitless)")                      # Table III: theta_Vmax,WT = 0.621 (90% CI 0.488-0.725)
    cov_age_vmax <- -0.495; label("Power exponent of age on Vmax (unitless)")                              # Table III: theta_Vmax,AGE = -0.495 (90% CI -0.688 to -0.297)

    # Inter-individual variability: Table III reports SD(eta) and cov(eta_i, eta_j) directly
    # (confirmed by Base Model text p. 1147: var(CL) = 0.178 = 0.422^2).
    # Variances are SD(eta)^2: CL = 0.277^2 = 0.076729, V1 = 0.338^2 = 0.114244,
    # Vmax = 0.286^2 = 0.081796, Km = 0.797^2 = 0.635209, V2 = 0.383^2 = 0.146689.
    etalcl + etalvc   ~ c(0.277^2, 0.062, 0.338^2)                                                       # Table III: SD(eta_CL) = 0.277, cov(eta_CL, eta_V1) = 0.062, SD(eta_V1) = 0.338
    etalvmax + etalkm ~ c(0.286^2, 0.105, 0.797^2)                                                       # Table III: SD(eta_Vmax) = 0.286, cov(eta_Vmax, eta_Km) = 0.105, SD(eta_Km) = 0.797
    etalvp            ~ 0.383^2                                                                          # Table III: SD(eta_V2) = 0.383 (90% CI 0.274-0.491)

    # Combined proportional + additive residual error: Y = F*(1 + eps1) + eps2
    propSd <- 0.420; label("Proportional residual error SD (fraction)")                                  # Table III: SD(eps1) = 0.420 (90% CI 0.363-0.484)
    addSd  <- 0.030; label("Additive residual error SD (ug/mL)")                                         # Table III: SD(eps2) = 30 ng/mL = 0.030 ug/mL (90% CI 5-50 ng/mL)
  })

  model({
    # Individual PK parameters (Ma 2009 Table III)
    cl <- exp(lcl + etalcl) *
      (WT / 80)^cov_wt_cl *
      cov_sexf_cl^SEXF *
      cov_tumtp_nsclc_cl^TUMTP_NSCLC *
      cov_tumtp_rcc_cl^TUMTP_RCC *
      cov_tumtp_other_cl^TUMTP_OTHER
    vc <- exp(lvc + etalvc) *
      (WT / 80)^cov_wt_vc *
      cov_sexf_vc^SEXF
    vp <- exp(lvp + etalvp)
    q  <- exp(lq)
    vmax <- exp(lvmax + etalvmax) *
      (WT / 80)^cov_wt_vmax *
      (AGE / 60)^cov_age_vmax
    km <- exp(lkm + etalkm)

    # Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Concentration in central compartment (mg/L = ug/mL)
    Cc <- central / vc

    # Two-compartment ODE with parallel linear and Michaelis-Menten elimination (Figure 1)
    d/dt(central)     <- -kel * central - vmax * Cc / (km + Cc) - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # Combined additive and proportional residual error
    Cc ~ add(addSd) + prop(propSd)
  })
}
