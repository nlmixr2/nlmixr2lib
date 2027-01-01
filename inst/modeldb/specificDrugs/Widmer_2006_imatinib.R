Widmer_2006_imatinib <- function() {
  description <- paste0(
    "One-compartment mechanistic population PK model with first-order ",
    "absorption and saturable alpha-1 acid glycoprotein (AGP) plasma ",
    "protein binding for oral imatinib in adults with gastrointestinal ",
    "stromal tumor (GIST), chronic myeloid leukemia (CML), or acute ",
    "lymphoblastic leukemia (ALL) (Widmer 2006, final AGP model, n = 51, ",
    "Table 2, Equations 10-11, Appendix IV, and 2010 Erratum PMC2911563). ",
    "Only unbound imatinib (Cu, computed from total plasma concentration ",
    "Ctot in mg/L per the 2010 erratum, total AGP concentration AAG in ",
    "g/L, scaling factor L = 11.7 mg/L per g/L, and in vivo dissociation ",
    "constant Kd = 0.0897 mg/L) undergoes first-order elimination via ",
    "apparent unbound clearance CLu/F. Structural typical values, Kd, IIV, ",
    "and proportional residual error come from Table 2 (p. 103) and ",
    "Results (p. 105); printed n = 51 CLu covariate slopes for body weight ",
    "(WT) and diagnosis (TUMTP_GIST) come from Appendix IV (p. 109). ",
    "Cockcroft-Gault creatinine clearance (CRCL, tested univariately in ",
    "the n = 47 subpopulation screening block of Appendix IV) is omitted ",
    "from this n = 51 final AGP model and encoded separately in ",
    "Widmer_2006_imatinib_agp_renal.R."
  )
  reference <- paste0(
    "Widmer N, Decosterd LA, Csajka C, Leyvraz S, Duchosal MA, Rosselet A, ",
    "Rochat B, Eap CB, Henry H, Biollaz J, Buclin T. Population ",
    "pharmacokinetics of imatinib and the role of alpha1-acid glycoprotein. ",
    "Br J Clin Pharmacol. 2006;62(1):97-112. ",
    "doi:10.1111/j.1365-2125.2006.02719.x. PMC1885072. PMID:16842382. ",
    "ERRATUM: Erratum. Br J Clin Pharmacol. 2010;70(2):316. ",
    "doi:10.1111/j.1365-2125.2010.03738.x. PMC2911563 (corrects C_tot ",
    "unit in Equation 11 on p. 100 from ug/L to mg/L, and Figure 4 ",
    "upper-left label from L*AGP_b to L*AGP_u)."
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
        "mg/L per g/L (1000 * 493.6 / 42000; C_tot in mg/L per 2010 ",
        "erratum PMC2911563). Study cohort median 0.9 g/L (range 0.4-3.2 ",
        "g/L, Table 1; population mean 0.95 g/L, Methods p. 100). The ",
        "additional linear AGP slope on Vd (Equation 5, Delta OF = -11.7) ",
        "is not printed in the paper and remains unencoded."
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
        "L/h from Appendix IV n = 51 row 'Does BW influence CLu?'; ",
        "simultaneous BW slope is unprinted in the BW + diagnosis row). ",
        "Full cohort median 71 kg (range 44-110 kg, Table 1)."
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
        "(Appendix IV n = 51 row 'Does BW + pathology diagnosis influence ",
        "CLu?': -120 L/h printed in theta_1 column, Delta OF = -6.8 vs BW ",
        "alone)."
      ),
      source_name = "p"
    )
  )

  covariatesDataExcluded <- list(
    CRCL = list(
      description = "Cockcroft-Gault creatinine clearance",
      units = "mL/min",
      type = "continuous",
      notes = paste0(
        "Tested univariately in the n = 47 (271 samples) subpopulation ",
        "screening block of Appendix IV (p. 109) alongside MDR1 (n = 36) ",
        "and CYP3A4 (n = 39), using Equation 5 centered at CLCRTmean = 75 ",
        "mL/min: CLu = 1160 + 336 * (CLCRT - 75) / 75 (Delta OF = -5.7, ",
        "+29.0% per doubling) and separately Vd = 316 + 168 * (CLCRT - 75) ",
        "/ 75 (Delta OF = -7.0, +53.2% per doubling). Omitted from this ",
        "n = 51 final AGP model because Table 2 prints no covariate slopes ",
        "and Appendix IV never fits CRCL jointly on CLu and Vd or in n = ",
        "51. Both CRCL terms are encoded in Widmer_2006_imatinib_agp_renal.R."
      ),
      source_name = "CLCRT"
    ),
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      notes = paste0(
        "Re-tested in the AGP model (Appendix IV, n = 51) and not ",
        "retained (combined with sex, Delta OF = -4.7 over BW alone, ",
        "Results p. 104; Discussion p. 105 notes correlation with AGP)."
      ),
      source_name = "AGE"
    ),
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = paste0(
        "Re-tested in the AGP model (Appendix IV, n = 51) and not ",
        "retained once AGP was included (Results p. 104; Discussion p. 105)."
      ),
      source_name = "q"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 51L,
    n_studies = 1L,
    n_observations = "278 plasma samples with measured AGP from 51 patients (subset of 321 samples from 59 total patients)",
    age_range = "20-79 years (full n = 59 cohort)",
    age_median = "55 years (full n = 59 cohort)",
    weight_range = "44-110 kg (full n = 59 cohort)",
    weight_median = "71 kg (full n = 59 cohort)",
    sex_female_pct = 44.1,
    agp_range = "0.4-3.2 g/L",
    agp_median = "0.9 g/L (mean 0.95 g/L)",
    disease_state = "Adults with GIST, CML, or ALL (n = 51 with measured AGP; full n = 59 cohort: 38 GIST, 20 CML, 1 ALL)",
    dose_range = "Oral imatinib 150-800 mg daily under steady-state conditions (>= 1 month unchanged dosage)",
    regions = "Switzerland (University Hospital, Lausanne)",
    bioanalytical = paste0(
      "Imatinib: validated reversed-phase HPLC (LLOQ 50 ug/L = 50 ng/mL); ",
      "AGP: immunoturbidimetric assay on COBAS INTEGRA 400 (LLOQ 0.16 g/L)"
    ),
    notes = paste0(
      "Baseline demographics from Widmer 2006 Table 1 (p. 99) and Results ",
      "(p. 102). Table 1 reports demographic ranges for the full n = 59 ",
      "cohort; AGP was measured in 51 patients (278 samples). MDR1 3435C>T ",
      "genotype (n = 36, 245 samples) and urinary 6beta-hydroxycortisol/",
      "cortisol ratio for CYP3A4 activity (n = 39, 154 samples) were ",
      "non-significant (Appendix IV)."
    )
  )

  ini({
    # ----- Structural parameters (Table 2, p. 103, AGP model; Results p. 105) -----
    # Note: Appendix IV n = 51 BW + diagnosis row prints theta_a = 1180 L/h,
    # theta_b = 324 L, theta_c = 0.698 /h without SEs/IIV/sigma. Table 2
    # provides the final published structural means, Kd, IIV, and sigma.
    lka <- log(0.61); label("First-order absorption rate constant ka (1/h)")  # Table 2, AGP: ka = 0.61 /h (SE 18.9%)
    lcl <- log(1310); label("Apparent unbound clearance CLu/F at covariate center (L/h)")  # Table 2, AGP: CLu = 1310 L/h (SE 13.1%)
    lvc <- log(301); label("Apparent volume of distribution Vd/F (L)")  # Table 2, AGP: Vd = 301 L (SE 7.8%)
    lkd <- log(0.0897); label("In vivo AGP-imatinib equilibrium dissociation constant Kd (mg/L)")  # Results p. 105: Kd = 8.97e-2 mg/L (Table 2 rounded to 0.090 mg/L, SE 14.3%)

    # ----- Covariate slopes on CLu/F (Appendix IV, n = 51, p. 109) -----
    # Linear AGP slope on Vd (Eq. 5, Delta OF = -11.7) is not printed in the
    # paper and remains unencoded.
    cov_wt_cl <- 1000; label("Linear body-weight slope on CLu/F per relative deviation from 70 kg (L/h)")  # Appendix IV n = 51 row 'Does BW influence CLu?': theta_1 = 1000
    cov_tumtp_gist_cl <- -120; label("Diagnosis half-difference on CLu/F, +GIST / -CML (L/h)")  # Appendix IV n = 51 row 'Does BW + pathology diagnosis influence CLu?': -120

    # ----- Inter-individual variability (Table 2, p. 103, AGP; Eq. 14 log-normal) -----
    # Exact log-normal variance omega^2 = log(CV^2 + 1). CLu-Vd covariance
    # is not printed in Table 2 or Appendix IV.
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
        cov_tumtp_gist_cl * TUMTP_GIST - cov_tumtp_gist_cl * (1 - TUMTP_GIST)
    ) * exp(etalcl)
    vc <- exp(lvc + etalvc)
    kd <- exp(lkd)

    # ----- 2. Saturable 1:1 AGP binding (Eq. 11, p. 100; 2010 Erratum PMC2911563) -----
    # central is in mg and vc is in L, so ctot_mg_l is in mg/L -- the unit
    # required by Eq. 11 per Br J Clin Pharmacol. 2010;70(2):316 (PMC2911563).
    # L = 11.7 mg/L per g/L AGP (Methods p. 100-101: 1000 * 493.6 / 42000 ~= 11.75,
    # fixed to 11.7 by the authors).
    Cc_total_mg_l <- ifelse(central > 0, central / vc, 0)
    l_agp <- 11.7
    b_bind <- Cc_total_mg_l - kd - l_agp * AAG
    disc_bind <- sqrt(b_bind * b_bind + 4 * kd * Cc_total_mg_l)
    # Algebraically identical to Eq. 11: 0.5 * (b + sqrt(b^2 + 4*kd*Ctot));
    # rationalized branch avoids catastrophic cancellation when b < 0.
    Cc_unbound_mg_l <- ifelse(
      b_bind >= 0,
      0.5 * (b_bind + disc_bind),
      (2 * kd * Cc_total_mg_l) / (disc_bind - b_bind)
    )

    # ----- 3. ODE system (Eqs. 1 and 10, p. 100) -----
    # cl (CLu, L/h) * cu_mg_l (mg/L) = mg/h, matching d/dt(central).
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - cl * Cc_unbound_mg_l

    # ----- 4. Observation and error -----
    # Convert mg/L -> ng/mL (ug/L) by multiplying by 1000.
    Cc <- 1000 * central / vc
    Cc_unbound <- 1000 * Cc_unbound_mg_l
    fu <- ifelse(Cc_total_mg_l > 0, Cc_unbound_mg_l / Cc_total_mg_l, kd / (kd + l_agp * AAG))
    Cc ~ prop(propSd)
  })
}
