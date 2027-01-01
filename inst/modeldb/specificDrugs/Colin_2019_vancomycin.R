Colin_2019_vancomycin <- function() {
  description <- paste(
    "Two-compartment IV population PK model for vancomycin throughout life (Colin 2019),",
    "pooled from 14 studies covering preterm neonates to very elderly, critically ill and",
    "extremely obese adults. Volumes scale linearly with WT/70; clearance scales with the",
    "individual central volume to the 0.75 power ('compartmental allometry'), with sigmoidal",
    "postmenstrual-age maturation and decline functions normalised to a 35-year-old adult, and",
    "exponentially with serum creatinine centred on an age-standardised creatinine; Q scales",
    "with the individual peripheral volume to the 0.75 power. Study-specific effects:",
    "higher clearance in adults with haematological malignancy and lower V1 and Q with",
    "heel-prick (capillary) sampling in preterm neonates.",
    sep = " "
  )
  reference <- paste(
    "Colin PJ, Allegaert K, Thomson AH, Touw DJ, Dolton M, de Hoog M, Roberts JA, Adane ED,",
    "Yamamoto M, Santos-Buelga D, Martin-Suarez A, Simon N, Taccone FS, Lo YL, Barcia E,",
    "Struys MMRF, Eleveld DJ. Vancomycin Pharmacokinetics Throughout Life: Results from a",
    "Pooled Population Analysis and Evaluation of Current Dosing Recommendations.",
    "Clin Pharmacokinet. 2019;58(6):767-780. doi:10.1007/s40262-018-0727-5.",
    "(Eqs. 5-13 and Table 3; final NONMEM control stream and output in Electronic",
    "Supplementary Material 2.)",
    sep = " "
  )
  vignette <- "Colin_2019_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  paper_specific_parameters <- c("ltdec50")

  compartmentData <- list(
    central = list(analyte = "vancomycin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "vancomycin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying. Fsize = WT/70 (Eq. 10), applied linearly to V1 and V2 (Eqs. 7-8). CL and",
        "Q are not scaled by WT directly but by the individual volume ratios (V1/thetaV1)^0.75",
        "and (V2/thetaV2)^0.75 (Eqs. 6 and 9), so the eta on V1 and the heel-prick effect on V1",
        "also reach CL. Table 1 study medians 0.90-148 kg (range 0.42-282 kg).",
        sep = " "
      ),
      source_name = "WGT"
    ),
    PAGE = list(
      description = "Postmenstrual age",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Supplied in weeks and converted to years inside the model (PAGE/52): the control stream",
        "carries PMA in years and evaluates the maturation, decline and standardised-creatinine",
        "functions on that scale (reference PMA_R = 35 + 40/52 years, a 35-year-old born at",
        "40 weeks). Table 3 reports PMA50 in weeks (46.4 weeks = exp(-0.113) years x 52).",
        "For patients other than neonates the paper took PMA as postnatal age plus 40 weeks",
        "(Methods 2.1; Table 1 footnote a). Table 1 range 0.45-101 years.",
        sep = " "
      ),
      source_name = "PMA"
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying (backward constant interpolation in the source analysis; Methods 2.4).",
        "Enters as FSCR = exp(-thetaSCR * (SCR - SCRstd)) (Eq. 13), where SCRstd is the",
        "PMA-standardised creatinine of Eq. 5 (0.83 mg/dL for a 35-year-old). Missing values",
        "were imputed with the study median. Table 1 range 0.15-9.75 mg/dL.",
        sep = " "
      ),
      source_name = "SCR"
    ),
    DIS_HEME_MALIG = list(
      description = "Haematological malignancy indicator (1 = patient with a haematological malignancy)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (all other patients)",
      notes = paste(
        "Coded in the control stream as the study indicator CANCER = 1 when STDY = 10, the",
        "Buelga 2005 study of 286 adult Spanish patients with haematological malignancies",
        "(Table 1). Enters as CL * (1 + 0.294 * DIS_HEME_MALIG) (Eq. 6, thetaSTDY10; Results",
        "'+29.4%'). No other study recorded haematological malignancy, so the effect is",
        "estimated from that one study (Discussion).",
        sep = " "
      ),
      source_name = "STDY == 10"
    ),
    SAMPLE_CAPILLARY = list(
      description = "Heel-prick (capillary) sampling indicator (1 = heel-prick samples)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (arterial or venous samples)",
      notes = paste(
        "Coded in the control stream as the study indicator HEEL = 1 when STDY = 13, the Lo",
        "study of 116 preterm Malaysian neonates sampled by heel prick (Table 1; Results).",
        "Enters as V1 * (1 - 0.312 * SAMPLE_CAPILLARY) and Q * (1 - 0.597 * SAMPLE_CAPILLARY)",
        "(Eqs. 7 and 9). In the source the indicator is constant within a subject; hold it",
        "constant per subject in simulations, because it changes V1.",
        sep = " "
      ),
      source_name = "STDY == 13"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 2544L,
    n_studies = 14L,
    age_range = "Postmenstrual age 0.45-101 years (preterm neonates to very elderly adults)",
    age_median = "Study medians 0.55-77.8 years postmenstrual age",
    weight_range = "0.42-282 kg",
    weight_median = "Study medians 0.90-148 kg",
    sex_female_pct = 44.2,
    race_ethnicity = "Not reported; studies from Belgium, UK, Netherlands, Australia, USA, Japan, Spain, France and Malaysia",
    disease_state = paste(
      "Pooled routine-care and study data: preterm and term neonates (559), children and",
      "adolescents (118), adults (720), elderly (512), very elderly (213), underweight adults",
      "(158) and obese adults (274), including critically ill, septic, trauma, burn-injured and",
      "haematological-malignancy patients and Japanese healthy volunteers. Patients on renal",
      "replacement therapy, haemodialysis, haemodiafiltration or ECMO were excluded.",
      sep = " "
    ),
    dose_range = "Intermittent and continuous IV infusion; observations restricted to the first 31 days of therapy",
    regions = "Europe, Australia, USA, Japan, Malaysia",
    renal_function = "Serum creatinine 0.15-9.75 mg/dL (study medians 0.57-1.10 mg/dL)",
    n_concentrations = 8253L,
    notes = paste(
      "Colin 2019 Table 1 (14 component datasets) and Results 3.1. 2554 individuals and 8300",
      "concentrations were collected; 10 outlying individuals were removed, leaving 2544",
      "individuals and 8253 observation records in the final NONMEM run (ESM 2). Female",
      "percentage is the N-weighted complement of the per-study '% Male' column of Table 1.",
      sep = " "
    )
  )

  ini({
    # Reference subject: WT 70 kg, PMA 35 + 40/52 years, CREAT equal to the
    # age-standardised value, DIS_HEME_MALIG = 0, SAMPLE_CAPILLARY = 0. The
    # control stream parameterises CL, V1, V2, Q and the maturation terms as
    # EXP(THETA), so its final $THETA values are already on the log scale.
    lcl <- 1.67; label("Clearance at the reference subject (L/h)")
    # ESM 2 final THETA(1) 1.67 (exp = 5.31); Table 3 thetaCL 5.31 L/h/70 kg (RSE 1.6%)
    lvc <- 3.76; label("Central volume at 70 kg (L)")
    # ESM 2 final THETA(2) 3.76 (exp = 42.9); Table 3 thetaV1 42.9 L/70 kg (RSE 1.9%)
    lvp <- 3.73; label("Peripheral volume at 70 kg (L)")
    # ESM 2 final THETA(3) 3.73 (exp = 41.7); Table 3 thetaV2 41.7 L/70 kg (RSE 3.5%)
    lq <- 1.17; label("Intercompartmental clearance at the reference peripheral volume (L/h)")
    # ESM 2 final THETA(4) 1.17 (exp = 3.22); Table 3 thetaQ2 3.22 L/h/70 kg (RSE 7.1%)

    # Compartmental allometry: the exponents are written as constants in the
    # control stream and in Eqs. 6 and 9.
    cov_wt_cl <- fixed(0.75); label("Exponent on the individual V1/thetaV1 ratio for CL (unitless)")
    # Eq. 6 '(V1/thetaV1)^0.75'; ESM 2 TVCL '(V1/RV1)**0.75'
    cov_wt_q <- fixed(0.75); label("Exponent on the individual V2/thetaV2 ratio for Q (unitless)")
    # Eq. 9 '(V2/thetaV2)^0.75'; ESM 2 TVQ '(V2/RV2)**0.75'

    # Maturation, decline and creatinine shape (log scale as in the stream).
    ltdec50 <- 4.12; label("Postmenstrual age at 50% clearance decline (year)")
    # ESM 2 final THETA(5) DEG50 4.12 (exp = 61.6); Table 3 AGE50 61.6 y (RSE 4.0%)
    ltmat50 <- -0.113; label("Postmenstrual age at 50% clearance maturation (year)")
    # ESM 2 final THETA(6) MAT50 -0.113 (exp = 0.893 y = 46.4 wk); Table 3 PMA50 46.4 wk (RSE 4.2%)
    lhill_mat <- 1.06; label("Hill coefficient of clearance maturation (unitless)")
    # ESM 2 final THETA(7) GAM 1.06 (exp = 2.89); Table 3 gamma1 2.89 (RSE 7.6%)
    lhill_dec <- 0.807; label("Hill coefficient of clearance decline (unitless)")
    # ESM 2 final THETA(8) 0.807, used as GAM2 = -EXP(THETA(8)) (exp = 2.24); Table 3 gamma2 2.24 (RSE 6.5%)
    lcov_creat_cl <- -0.433; label("Exponential serum-creatinine coefficient on CL (dL/mg)")
    # ESM 2 final THETA(9) EXPO2 -0.433 (exp = 0.649); Table 3 thetaSCR 0.649 (RSE 2.3%)

    # Study-specific effects.
    cov_heme_malig_cl <- 0.294; label("Fractional increase in CL with haematological malignancy (fraction)")
    # ESM 2 final THETA(12) 0.294; Table 3 thetaSTDY10 0.294 (RSE 9.2%)
    cov_capillary_vc <- 0.312; label("Fractional decrease in V1 with heel-prick sampling (fraction)")
    # ESM 2 final THETA(10) 0.312; Table 3 thetaSTDY13_V1 0.312 (RSE 11%)
    cov_capillary_q <- 0.597; label("Fractional decrease in Q with heel-prick sampling (fraction)")
    # ESM 2 final THETA(11) 0.597; Table 3 thetaSTDY13_Q2 0.597 (RSE 10%)

    # IIV: ESM 2 final $OMEGA variances (diagonal; the eta on Q is 0 FIX and
    # omitted). Table 3 prints CV% = sqrt(exp(omega) - 1) * 100.
    # final OMEGA(1,1) 7.46E-02 (27.8% CV); Table 3 IIV CL 27.9%
    etalcl ~ 0.0746
    # final OMEGA(2,2) 7.16E-02 (27.2% CV); Table 3 IIV V1 27.3%
    etalvc ~ 0.0716
    # final OMEGA(3,3) 6.84E-01 (99.1% CV); Table 3 IIV V2 97.9%
    etalvp ~ 0.684

    # Residual error: Y = IPRED*(1+EPS(1)) + EPS(2); $SIGMA are variances.
    propSd <- 0.214476; label("Proportional residual error (fraction)")
    # sqrt of ESM 2 final SIGMA(1,1) 4.60E-02; Table 3 proportional 21.5% (RSE 3.2%)
    addSd <- 1.232883; label("Additive residual error (mg/L)")
    # sqrt of ESM 2 final SIGMA(2,2) 1.52; Table 3 additive 1.23 mg/L SD (RSE 9.8%)
  })
  model({
    # Postmenstrual age in years and the reference age (control stream
    # PMA_R = 35+(40/52)).
    pma_yrs <- PAGE / 52
    pma_ref <- 35 + 40 / 52

    tdec50 <- exp(ltdec50)
    tmat50 <- exp(ltmat50)
    hill_mat <- exp(lhill_mat)
    hill_dec <- exp(lhill_dec)
    cov_creat_cl <- exp(lcov_creat_cl)

    # Standardised serum creatinine (Eq. 5; control stream LnSCRstd, which
    # uses LOG10 of PMA in years). 0.83 mg/dL at the reference age.
    creat_std <- exp(-1.22839 + log10(pma_yrs) * 0.67190 + 6.27017 * exp(-3.10940 * pma_yrs))

    fsize <- WT / 70
    # Eqs. 11-12 as coded in the control stream: each function is divided by
    # its value at the reference age, so exp(lcl) is the clearance of the
    # reference 35-year-old.
    fmat <- pma_yrs^hill_mat / (pma_yrs^hill_mat + tmat50^hill_mat)
    fmat_ref <- pma_ref^hill_mat / (pma_ref^hill_mat + tmat50^hill_mat)
    fdec <- pma_yrs^(-hill_dec) / (pma_yrs^(-hill_dec) + tdec50^(-hill_dec))
    fdec_ref <- pma_ref^(-hill_dec) / (pma_ref^(-hill_dec) + tdec50^(-hill_dec))
    fscr <- exp(-cov_creat_cl * (CREAT - creat_std))

    vc <- exp(lvc + etalvc) * fsize * (1 - SAMPLE_CAPILLARY * cov_capillary_vc)
    vp <- exp(lvp + etalvp) * fsize
    # CL and Q scale with the INDIVIDUAL volumes (V1 and V2 include their etas
    # and, for V1, the heel-prick effect), as in the control stream.
    cl <- exp(lcl + etalcl) * (vc / exp(lvc))^cov_wt_cl * (fmat / fmat_ref) * (fdec / fdec_ref) *
      fscr * (1 + DIS_HEME_MALIG * cov_heme_malig_cl)
    q <- exp(lq) * (vp / exp(lvp))^cov_wt_q * (1 - SAMPLE_CAPILLARY * cov_capillary_q)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # S1 = V1: dose in mg over volume in L gives mg/L.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
