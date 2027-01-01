ElKhateeb_2023_tacrolimus_ckdstage <- function() {
  description <- "Middle-out (PBPK-informed) one-compartment population PK model for oral tacrolimus whole-blood trough concentrations in adult renal transplant recipients with chronic kidney disease, with the CKD stage (1, 2, 3a, 3b, 4, 5; stage 1 reference), derived from eGFR at each occasion, as a categorical covariate on the hepatic intrinsic clearance. The only estimated structural parameter is the hepatic unbound intrinsic clearance CLint; hepatic blood flow, the blood:plasma ratio, the unbound fraction, renal clearance (filtration only), bioavailability (fa * fg * fh, well-stirred liver) and the steady-state blood volume of distribution are computed bottom-up from body weight, height, sex, hematocrit, serum albumin and eGFR at every occasion. Absorption is taken as complete within a dosing interval (ka >> kel), so the dose enters the central compartment directly. Between-subject and inter-occasion variability on CLint, where every trough measurement is its own occasion. Sibling models: ElKhateeb_2023_tacrolimus (base) and ElKhateeb_2023_tacrolimus_egfr."
  reference <- paste(
    "El-Khateeb E, Chinnadurai R, Al Qassabi J, Scotcher D, Darwich AS,",
    "Kalra PA, Rostami-Hodjegan A. Using Prior Knowledge on Systems Through",
    "PBPK to Gain Further Insight into Routine Clinical Data on Trough",
    "Concentrations: The Case of Tacrolimus in Chronic Kidney Disease.",
    "Ther Drug Monit. 2023;45(6):743-753. doi:10.1097/FTD.0000000000001108.",
    "Structural equations are Eq. 3-17; the bottom-up formulas and system",
    "constants are those of the authors' calculation spreadsheet",
    "(Supplementary File 1) and Monolix script (Supplementary File 2);",
    "estimates are the Table 1 'CKD stage' rows.",
    sep = " "
  )
  vignette <- "ElKhateeb_2023_tacrolimus"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    central = list(analyte = "tacrolimus", units = "mg", specimen = "whole blood", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying (recorded at every trough measurement). Enters the cardiac output CO = 187 * WT^0.81 mL/min (hepatic blood flow Qh = 0.227 * CO), the sex-specific blood volume (Eq. 14-15) and the tissue volumes, which are ICRP reference organ masses scaled linearly by WT / 60 kg (female) or WT / 73 kg (male).",
      source_name = "BW"
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters only the total blood volume, Eq. 14 (male) and Eq. 15 (female), which take height in metres; the model divides HT by 100.",
      source_name = "HEIGHT"
    ),
    SEXF = list(
      description = "Biological sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Selects the female or male blood-volume equation (Eq. 14 vs 15) and the female (60 kg) or male (73 kg) ICRP reference organ masses. Supplementary File 1 codes Gender = 0 for female and 1 for male, so SEXF = 1 - Gender.",
      source_name = "Gender"
    ),
    HCT = list(
      description = "Hematocrit",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying. The source records hematocrit as a volume fraction (median 0.36); the canonical column is in percent, so the model uses HCT / 100. Sets the blood:plasma ratio B/P = E:P * Hct + (1 - Hct) (Eq. 16 rearranged, E:P = 77.27) and splits blood volume into plasma (Eq. 12) and erythrocyte (Eq. 13) volumes.",
      source_name = "HCT"
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying. Scales the plasma unbound fraction from its healthy-volunteer value (0.013 at 45 g/L), Eq. 10.",
      source_name = "ALB"
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate (CKD-EPI creatinine equation)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying. Computed by the authors with the 2009 CKD-EPI creatinine equation without a race coefficient (Supplementary File 1). The model converts it to L/h/1.73 m^2 (x 60/1000) and uses it, without de-normalising for body surface area, as the glomerular filtration rate in the renal blood clearance CLr,b = fub * eGFR (Eq. 7), as the Monolix script does. It also sets the CKD stage used as the covariate on CLint, with the thresholds of the authors' spreadsheet: >= 90 stage 1, 60-90 stage 2, 45-60 stage 3a, 30-45 stage 3b, 15-30 stage 4, < 15 stage 5 (lower bound inclusive).",
      source_name = "eGFR"
    ),
    OCC = list(
      description = "Occasion index for inter-occasion variability on CLint",
      units = "(count)",
      type = "categorical",
      reference_category = "n/a -- nesting level of the inter-occasion random effect",
      notes = "El-Khateeb 2023: 'Each Ctrough measurement was considered a separate occasion for each patient', so OCC increments with every trough (1167 occasions over 40 patients). Consumed by the ini() nesting syntax 'etaiov_lclint ~ ... | OCC', not by a model() expression. rxode2 draws the occasion effect per subject and occasion only when at least one subject has two or more OCC levels. If every subject has exactly one level, all subjects on a level share one draw; if the whole event table has a single level, rxSolve() fails with 'parameter(s) are required for solving: THETA[1]' (also with zeroRe()). When each subject has one occasion, add one evid = 2 record (no dose, no observation) that gives one subject a second OCC level.",
      source_name = "Occasion for each row"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 40L,
    n_studies = 1L,
    n_observations = 1167L,
    age_range = "IQR 33.6-50.9 years at baseline",
    age_median = "41.6 years",
    weight_range = "40-141 kg over all measurements (IQR 65-85 kg; Supplementary File 1)",
    weight_median = "73 kg over all measurements (Supplementary File 1)",
    sex_female_pct = 42.5,
    race_ethnicity = c(White = 77.5, Other = 22.5),
    disease_state = "Adult renal transplant recipients more than 3 months post-transplant with chronic kidney disease of the graft: 20 with stable transplant function and 20 with failing transplant function (annual eGFR fall > 5 mL/min/1.73 m^2). eGFR 4.97-119.2 mL/min/1.73 m^2 over the follow-up (CKD stages 1-5); baseline eGFR median 45 (IQR 34.5-55.5).",
    dose_range = "Immediate-release tacrolimus (Prograf) capsules twice daily, 2-14 mg/day; troughs normalised to 5 mg every 12 h for the analysis",
    regions = "Salford Royal Hospital, United Kingdom (single centre)",
    notes = "Retrospective TDM cohort, median 29 steady-state whole-blood troughs per patient (1167 in total) over a median 3.3-year follow-up. Baseline demographics from El-Khateeb 2023 Results and Supplementary File 3 Table 2. Estimated in Monolix 2020 (SAEM)."
  )

  ini({
    lclint <- log(6377.46); label("Hepatic unbound intrinsic clearance CLint in CKD stage 1 (L/h)") # El-Khateeb 2023 Table 1, CKD stage rows: CLintpop = 6377.46 L/h (RSE 11.2%)

    # Table 1 prints the stage coefficients without a sign (0.047, 0.011,
    # 0.1, 0.19, 0.31). Taken as positive in Eq. 20, CLint would RISE with CKD
    # stage, the opposite of the paper's finding that CLint 'declined with
    # advancing CKD stages' (36% lower in stage 5 than stage 1). They are
    # encoded as negative: CLintpop * exp(-0.31) = 4677 L/h in stage 5 against
    # the reported stage-5 mean of 4754, and on the authors' dataset
    # (Supplementary File 1) the negative set lowers -2LL by 45 from the base
    # model (published 42) while the positive set raises it by 160.
    cov_ckd2_clint <- -0.047; label("Effect of CKD stage 2 vs stage 1 on log CLint (unitless)") # El-Khateeb 2023 Table 1: Stage 2 beta 0.047 (SE 0.096), sign restored
    cov_ckd3a_clint <- -0.011; label("Effect of CKD stage 3a vs stage 1 on log CLint (unitless)") # El-Khateeb 2023 Table 1: Stage 3a beta 0.011 (SE 0.11), sign restored
    cov_ckd3b_clint <- -0.1; label("Effect of CKD stage 3b vs stage 1 on log CLint (unitless)") # El-Khateeb 2023 Table 1: Stage 3b beta 0.1 (SE 0.11), sign restored
    cov_ckd4_clint <- -0.19; label("Effect of CKD stage 4 vs stage 1 on log CLint (unitless)") # El-Khateeb 2023 Table 1: Stage 4 beta 0.19 (SE 0.11), sign restored
    cov_ckd5_clint <- -0.31; label("Effect of CKD stage 5 vs stage 1 on log CLint (unitless)") # El-Khateeb 2023 Table 1: Stage 5 beta 0.31 (SE 0.11), sign restored

    fa <- fixed(1); label("Fraction of the oral dose absorbed (unitless)") # El-Khateeb 2023 Methods below Eq. 5: fa = 1, held constant; Monolix script fa = 1
    egut <- fixed(0.86); label("Gut-wall extraction ratio, 1 - fg (unitless)") # El-Khateeb 2023 Methods below Eq. 5: fg = 0.14, held constant; Monolix script fg = 0.14; egut = 1 - 0.14

    etalclint ~ 0.1089 # El-Khateeb 2023 Table 1, CKD stage rows: BSV omega = 0.33 (Monolix SD); 0.33^2
    etaiov_lclint ~ 0.0361 | OCC # El-Khateeb 2023 Table 1, CKD stage rows: IOV gamma = 0.19 (Monolix SD); 0.19^2; one occasion per trough

    # NOT FROM THE PAPER. The residual-error magnitude is not reported
    # anywhere in the article or supplements. The value is the
    # profile-likelihood estimate on the authors' own per-measurement dataset
    # (Supplementary File 1, 1167 troughs) with every other parameter held at
    # the Table 1 CKD-stage values (signs restored); the error is proportional
    # on the log-transformed observation, Monolix's proportional error for
    # log-normally distributed observations.
    propSd <- 0.105; label("Proportional residual error on log-transformed concentration (fraction)")
  })

  model({
    # Bottom-up system and drug parameters, recomputed at every occasion from
    # the formulas of the authors' spreadsheet (Supplementary File 1).
    sexm <- 1 - SEXF
    hct <- HCT / 100

    # Blood:plasma ratio, Eq. 16 rearranged; E:P = 77.27 is the value used in
    # Supplementary File 1 (the text rounds the fit to 77.4).
    ep_ratio <- 77.27
    bpr <- ep_ratio * hct + (1 - hct)

    # Plasma unbound fraction, Eq. 10: fup,healthy = 0.013, albumin 45 g/L.
    fu_plasma <- 1 / (1 + (ALB / 45) * (1 - 0.013) / 0.013)
    fu_blood <- fu_plasma / bpr # Eq. 9

    # Total blood volume (L), Eq. 14 (male) and Eq. 15 (female), height in m.
    vb <- sexm * (0.3669 * (HT / 100)^3 + 0.03219 * WT + 0.6041) +
      SEXF * (0.3561 * (HT / 100)^3 + 0.03308 * WT + 0.1833)
    vplasma <- vb * (1 - hct) # Eq. 12
    verythro <- vb * hct # Eq. 13

    # Sum over tissues of Vt * Pt:p per kg body weight (L/kg). Organ mass (g)
    # at the ICRP reference weight (female 60 kg, male 73 kg) / tissue density
    # (g/L) * Rodgers Pt:p, in the order adipose, bone, brain, gut, heart,
    # kidney, liver, lung, pancreas, muscle, skin, spleen, other organs.
    # Masses and densities: Supplementary File 1; Pt:p: Supplementary File 3
    # Table 1 (Simcyp V18, Rodgers method).
    vtkp_female <- (22500 / 950 * 1.90 + 7800 / 1920 * 1.89 + 1300 / 1050 * 1.91 +
      1965 / 1040 * 1.56 + 250 / 1050 * 0.74 + 275 / 1050 * 0.96 +
      1400 / 1070 * 1.33 + 420 / 384 * 0.52 + 120 / 1050 * 1.37 +
      17500 / 1050 * 0.96 + 2300 / 1090 * 1.07 + 130 / 1040 * 0.97 +
      4040 / 1050 * 1.90) / 60
    vtkp_male <- (18200 / 950 * 1.90 + 10500 / 1920 * 1.89 + 1450 / 1050 * 1.91 +
      2110 / 1040 * 1.56 + 330 / 1050 * 0.74 + 310 / 1050 * 0.96 +
      1800 / 1070 * 1.33 + 500 / 384 * 0.52 + 140 / 1050 * 1.37 +
      29000 / 1050 * 0.96 + 3300 / 1090 * 1.07 + 150 / 1040 * 0.97 +
      5210 / 1050 * 1.90) / 73

    # Steady-state volume, Eq. 11, with every Pt:p multiplied by 10 to recover
    # the literature blood Vss (Methods, after Eq. 16).
    vss_plasma <- vplasma + verythro * ep_ratio +
      10 * WT * (SEXF * vtkp_female + sexm * vtkp_male)
    vss_b <- vss_plasma / bpr

    # Hepatic blood flow (L/h): CO = 187 * WT^0.81 mL/min, Qh = 0.227 * CO.
    co <- 187 * WT^0.81 * 0.001 * 60
    qh <- 0.227 * co

    # CKD stage from eGFR (Supplementary File 1 thresholds); stage 1 is the
    # reference.
    ckd2 <- (CRCL >= 60) * (CRCL < 90)
    ckd3a <- (CRCL >= 45) * (CRCL < 60)
    ckd3b <- (CRCL >= 30) * (CRCL < 45)
    ckd4 <- (CRCL >= 15) * (CRCL < 30)
    ckd5 <- (CRCL < 15)

    clint <- exp(lclint + cov_ckd2_clint * ckd2 + cov_ckd3a_clint * ckd3a +
      cov_ckd3b_clint * ckd3b + cov_ckd4_clint * ckd4 + cov_ckd5_clint * ckd5 +
      etalclint + etaiov_lclint)

    clh <- qh * fu_blood * clint / (qh + fu_blood * clint) # Eq. 8, hepatic blood clearance
    clr <- fu_blood * CRCL * 60 / 1000 # Eq. 7, renal blood clearance
    eh <- clh / qh # Eq. 5, fh = 1 - eh
    fbio <- fa * (1 - egut) * (1 - eh) # Eq. 4
    kel <- (clh + clr) / vss_b # Eq. 6

    d / dt(central) <- -kel * central
    f(central) <- fbio

    # mg / L * 1000 = ng/mL whole blood
    Cc <- 1000 * central / vss_b
    Cc ~ lnorm(NA) + propT(propSd)
  })
}
