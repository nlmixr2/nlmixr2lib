Widmer_2006_imatinib_agp_renal <- function() {
  description <- paste0(
    "One-compartment mechanistic population PK model with first-order ",
    "absorption, saturable alpha-1 acid glycoprotein (AGP) plasma protein ",
    "binding, and Cockcroft-Gault creatinine clearance (CRCL) effects for ",
    "oral imatinib in adults with GIST, CML, or ALL (Widmer 2006, Appendix ",
    "IV n = 47 renal subpopulation model, Table 2, Equations 5 and 10-11, ",
    "and 2010 Erratum PMC2911563). Extends Widmer_2006_imatinib.R by ",
    "encoding the Appendix IV n = 47 linear Cockcroft-Gault CRCL terms ",
    "(Eq. 5, centered at 75 mL/min) on apparent unbound clearance CLu/F ",
    "(+336 L/h, Delta OF = -5.7, +29.0% per doubling) and apparent volume ",
    "of distribution Vd/F (+168 L, Delta OF = -7.0, +53.2% per doubling). ",
    "Because Appendix IV estimated these two CRCL slopes univariately in ",
    "separate n = 47 runs (theta_a = 1160 L/h for CLu; theta_b = 316 L for ",
    "Vd) and Table 2 prints structural means without covariate slopes, ",
    "this file pairs Table 2 structural means, Kd, IIV, and sigma with ",
    "the printed Appendix IV slopes; at reference CRCL = 75 mL/min it ",
    "matches Widmer_2006_imatinib.R identically."
  )
  reference <- paste0(
    "Widmer N, Decosterd LA, Csajka C, Leyvraz S, Duchosal MA, Rosselet A, ",
    "Rochat B, Eap CB, Henry H, Biollaz J, Buclin T. Population ",
    "pharmacokinetics of imatinib and the role of alpha1-acid glycoprotein. ",
    "Br J Clin Pharmacol. 2006;62(1):97-112. ",
    "doi:10.1111/j.1365-2125.2006.02719.x. PMC1885072. PMID:16842382. ",
    "Table 2 (p. 103), Equations 5 and 10-11 (pp. 100-101), Results ",
    "(p. 105), and Appendix IV (p. 109). ",
    "ERRATUM: Erratum. Br J Clin Pharmacol. 2010;70(2):316. ",
    "doi:10.1111/j.1365-2125.2010.03738.x. PMC2911563 (corrects C_tot ",
    "unit in Equation 11 on p. 100 from ug/L to mg/L)."
  )
  vignette <- "Widmer_2006_imatinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "imatinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "imatinib", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    AAG = list(
      description = "Plasma alpha-1 acid glycoprotein concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Enters Equation 11 saturable 1:1 binding as L * AAG with L = 11.7 ",
        "mg/L per g/L (C_tot in mg/L per 2010 erratum PMC2911563). Study ",
        "cohort median 0.9 g/L (range 0.4-3.2 g/L, Table 1; population ",
        "mean 0.95 g/L, Methods p. 100). The unprinted linear AGP slope ",
        "on Vd (Eq. 5, Delta OF = -11.7) remains unencoded."
      ),
      source_name = "AGPtot"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Enters CLu/F linearly as relative deviation (WT - 70) / 70 per ",
        "Equation 3 and Appendix IV (BWmean = 70 kg; slope theta_1 = 1000 ",
        "L/h from Appendix IV n = 51 BW row). Full cohort median 71 kg ",
        "(range 44-110 kg, Table 1)."
      ),
      source_name = "BW"
    ),
    TUMTP_GIST = list(
      description = "Gastrointestinal stromal tumor indicator (1 = GIST, 0 = CML)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (CML)",
      notes = paste0(
        "Source codes p = 0 for CML and p = 1 for GIST in +theta_2 * p - ",
        "theta_2 * (1 - p), same orientation as canonical TUMTP_GIST ",
        "(Appendix IV n = 51 BW + diagnosis row: -120 L/h)."
      ),
      source_name = "p"
    ),
    CRCL = list(
      description = "Cockcroft-Gault creatinine clearance (raw, not BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Calculated via Cockcroft-Gault formula (Methods p. 101, ref [47]), ",
        "raw mL/min (NOT BSA-normalized). Enters CLu/F and Vd/F linearly ",
        "as relative deviation (CRCL - 75) / 75 per Equation 5 (CLCRTmean ",
        "= 75 mL/min, Methods p. 101; Appendix IV n = 47, 271 samples, ",
        "p. 109). Note: the two slopes (+336 L/h on CLu, Delta OF = -5.7; ",
        "+168 L on Vd, Delta OF = -7.0) were estimated in two separate ",
        "univariate n = 47 runs and are combined here onto Table 2 ",
        "structural means."
      ),
      source_name = "CLCRT"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      notes = "Re-tested in the AGP model (Appendix IV, n = 51) and not retained (Results p. 104).",
      source_name = "AGE"
    ),
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Re-tested in the AGP model (Appendix IV, n = 51) and not retained once AGP was included (Results p. 104).",
      source_name = "q"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 47L,
    n_studies = 1L,
    n_observations = "271 plasma samples with both AGP and Cockcroft-Gault creatinine clearance from 47 patients (subpopulation of 51 AGP / 59 total patients)",
    age_range = "20-79 years (full n = 59 cohort)",
    age_median = "55 years (full n = 59 cohort)",
    weight_range = "44-110 kg (full n = 59 cohort)",
    weight_median = "71 kg (full n = 59 cohort)",
    sex_female_pct = 44.1,
    agp_range = "0.4-3.2 g/L",
    agp_median = "0.9 g/L (mean 0.95 g/L)",
    renal_function = "Cockcroft-Gault creatinine clearance (CLCRT), population mean 75 mL/min (range not tabulated)",
    disease_state = "Adults with GIST, CML, or ALL (n = 47 with AGP and CLCRT; full n = 59 cohort: 38 GIST, 20 CML, 1 ALL)",
    dose_range = "Oral imatinib 150-800 mg daily under steady-state conditions (>= 1 month unchanged dosage)",
    regions = "Switzerland (University Hospital, Lausanne)",
    bioanalytical = paste0(
      "Imatinib: validated reversed-phase HPLC (LLOQ 50 ug/L = 50 ng/mL); ",
      "AGP: immunoturbidimetric assay on COBAS INTEGRA 400 (LLOQ 0.16 g/L)"
    ),
    notes = paste0(
      "Appendix IV (p. 109) n = 47 subpopulation analysis of Cockcroft-Gault ",
      "creatinine clearance on top of the mechanistic AGP model. Table 1 ",
      "reports demographic ranges for the full n = 59 cohort."
    )
  )

  ini({
    # ----- Structural parameters (Table 2, p. 103, AGP model; Results p. 105) -----
    # Note: Appendix IV n = 47 baseline prints theta_a = 1120 L/h, theta_b =
    # 311 L, theta_c = 0.695 /h; CLCRT-on-CLu row prints 1160 / 306 / 0.692;
    # CLCRT-on-Vd row prints 1300 / 316 / 0.702. Table 2 structural means
    # anchor this model so at CRCL = 75 mL/min it matches Widmer_2006_imatinib.
    lka <- log(0.61); label("First-order absorption rate constant ka (1/h)")  # Table 2, AGP: ka = 0.61 /h (SE 18.9%)
    lcl <- log(1310); label("Apparent unbound clearance CLu/F at covariate center (L/h)")  # Table 2, AGP: CLu = 1310 L/h (SE 13.1%)
    lvc <- log(301); label("Apparent volume of distribution Vd/F at CRCL 75 mL/min (L)")  # Table 2, AGP: Vd = 301 L (SE 7.8%)
    lkd <- log(0.0897); label("In vivo AGP-imatinib equilibrium dissociation constant Kd (mg/L)")  # Results p. 105: Kd = 8.97e-2 mg/L (Table 2 rounded to 0.090 mg/L, SE 14.3%)

    # ----- Covariate slopes (Appendix IV, p. 109) -----
    cov_wt_cl <- 1000; label("Linear body-weight slope on CLu/F per relative deviation from 70 kg (L/h)")  # Appendix IV n = 51 row 'Does BW influence CLu?': theta_1 = 1000
    cov_tumtp_gist_cl <- -120; label("Diagnosis half-difference on CLu/F, +GIST / -CML (L/h)")  # Appendix IV n = 51 row 'Does BW + pathology diagnosis influence CLu?': -120
    cov_crcl_cl <- 336; label("Linear Cockcroft-Gault CRCL slope on CLu/F per relative deviation from 75 mL/min (L/h)")  # Appendix IV n = 47 row 'Does CLCRT influence CLu?': theta_3 = 336 (Delta OF = -5.7)
    cov_crcl_vc <- 168; label("Linear Cockcroft-Gault CRCL slope on Vd/F per relative deviation from 75 mL/min (L)")  # Appendix IV n = 47 row 'Vd?': theta_4 = 168 (Delta OF = -7.0)

    # ----- Inter-individual variability (Table 2, p. 103, AGP; Eq. 14 log-normal) -----
    etalcl ~ 0.028490  # Table 2, AGP: IIV CLu 17% CV (SE 40.7%) -> log(0.17^2 + 1)
    etalvc ~ 0.36158  # Table 2, AGP: IIV Vd 66% CV (SE 46.5%) -> log(0.66^2 + 1)

    # ----- Residual unexplained variability (Table 2, p. 103; Eq. 15) -----
    propSd <- 0.23; label("Proportional residual error (fraction)")  # Table 2, AGP: sigma = 23% CV (SE 20.3%)
  })

  model({
    # ----- 1. Individual parameters -----
    ka <- exp(lka)
    cl <- (
      exp(lcl) +
        cov_wt_cl * (WT - 70) / 70 +
        cov_tumtp_gist_cl * TUMTP_GIST - cov_tumtp_gist_cl * (1 - TUMTP_GIST) +
        cov_crcl_cl * (CRCL - 75) / 75
    ) * exp(etalcl)
    vc <- (exp(lvc) + cov_crcl_vc * (CRCL - 75) / 75) * exp(etalvc)
    kd <- exp(lkd)

    # ----- 2. Saturable 1:1 AGP binding (Eq. 11, p. 100; 2010 Erratum PMC2911563) -----
    Cc_total_mg_l <- ifelse(central > 0, central / vc, 0)
    l_agp <- 11.7
    b_bind <- Cc_total_mg_l - kd - l_agp * AAG
    disc_bind <- sqrt(b_bind * b_bind + 4 * kd * Cc_total_mg_l)
    Cc_unbound_mg_l <- ifelse(
      b_bind >= 0,
      0.5 * (b_bind + disc_bind),
      (2 * kd * Cc_total_mg_l) / (disc_bind - b_bind)
    )

    # ----- 3. ODE system (Eqs. 1 and 10, p. 100) -----
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - cl * Cc_unbound_mg_l

    # ----- 4. Observation and error -----
    Cc <- 1000 * central / vc
    Cc_unbound <- 1000 * Cc_unbound_mg_l
    fu <- ifelse(Cc_total_mg_l > 0, Cc_unbound_mg_l / Cc_total_mg_l, kd / (kd + l_agp * AAG))
    Cc ~ prop(propSd)
  })
}
