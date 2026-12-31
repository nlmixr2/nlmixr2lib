Abdelgawad_2022_rifampicin <- function() {
  description <- paste(
    "One-compartment population PK model for oral rifampicin on the third",
    "day of standard first-line tuberculosis treatment (rifampicin /",
    "isoniazid / pyrazinamide / ethambutol fixed-dose combination tablets,",
    "weight-banded) in South African adults hospitalized with HIV-associated",
    "tuberculosis and in tuberculosis outpatients with or without HIV",
    "(Abdelgawad 2022). Absorption passes through a chain of 12 compartments",
    "(the dosing compartment plus 11 transit compartments at ktr = 12 / MTT,",
    "mean transit time 0.342 h) and leaves the last one at first-order ka",
    "1.38 1/h; bioavailability is fixed to 1. Apparent clearance (8.82 L/h)",
    "and volume (56.8 L) are allometrically scaled on fat-free mass with",
    "fixed 0.75 / 1 exponents referenced to 43.5 kg, and clearance falls with",
    "conjugated (direct) bilirubin as (DBIL / 6 umol/L)^-0.333. Hospitalized",
    "patients absorb more slowly: one factor per group multiplies ka and",
    "divides MTT, lengthening the mean absorption time MTT + 1/ka by 49.9% in",
    "hospitalized patients who survived and by 154% in those who died within",
    "12 weeks, relative to outpatients. Random effects are between-subject",
    "variability on CL (42.4%) and between-occasion variability on",
    "bioavailability (21.3%), ka (119%) and MTT (93.8%), reported as",
    "log-scale omega standard deviations. Residual error is combined",
    "proportional (17.2%) plus additive (0.0234 mg/L, fixed to 20% of the",
    "LLOQ)."
  )
  reference <- paste(
    "Abdelgawad N, Chirehwa M, Schutz C, Barr D, Ward A, Janssen S,",
    "Burton R, Wilkinson RJ, Shey M, Wiesner L, McIlleron H, Maartens G,",
    "Meintjes G, Denti P. Pharmacokinetics of antitubercular drugs in",
    "patients hospitalized with HIV-associated tuberculosis: a population",
    "modeling analysis. Wellcome Open Res. 2022;7:72 (version 3, published 1 March 2024).",
    "doi:10.12688/wellcomeopenres.17660.3.",
    "Parameter estimates from Table 3; structure from the final NONMEM",
    "control stream RIF.mod deposited by the authors at",
    "https://github.com/noha-abdelgawad/PMX-TB-Models",
    "(Project.KDHTB.Hospitalized).",
    "Fat-free mass follows Janmahasatian et al. (2005)",
    "Clin Pharmacokinet 44(10):1051-1065 doi:10.2165/00003088-200544100-00004.",
    sep = " "
  )
  vignette <- "Abdelgawad_2022_antitubercular_hospitalized"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    transit4 = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    transit5 = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    transit6 = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    transit7 = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    transit8 = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    transit9 = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    transit10 = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    transit11 = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "rifampicin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    OCC = list(
      description = "Occasion: 1 = doses before the PK day and the predose sample; 2 = the observed PK-day dose and its samples",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Selects the between-occasion etas on bioavailability, ka and MTT.",
        "Methods: 'There were two occasions per patient. An occasion is",
        "defined as any dosing event followed by at least one sample.'",
        "Control stream $ABBREVIATED REPLACE ETA(OCC_BIO)=ETA(,6 to 7 by 1)",
        "etc. with OCC = 1 or 2 in the deposited simulated dataset."
      ),
      source_name = "OCC"
    ),
    FFM = list(
      description = "Fat-free mass (Janmahasatian et al. 2005), from body weight, height and sex",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling of CL (exponent 0.75) and V (exponent 1), both",
        "fixed, referenced to 43.5 kg (control stream TVFFM = 43.5; Table 3",
        "footnote b rounds it to 'the median FFM of 43 kg'). FFM was preferred",
        "over total body weight (dOFV -30 versus -7.7, df = 2)."
      ),
      source_name = "FFM"
    ),
    DBIL = list(
      description = "Conjugated (direct) serum bilirubin at enrolment",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on CL referenced to the cohort median 6 umol/L:",
        "CL = TVCL * (DBIL / 6)^-0.333 (Results equation and Table 3",
        "footnote e). Conjugated bilirubin was missing in 8 of 108",
        "participants; the control stream sets the effect to 1 for a missing",
        "value (IF (BRC.NE.-99)), which is the same as supplying DBIL = 6."
      ),
      source_name = "BRC"
    ),
    OUTPATIENT = list(
      description = "1 = tuberculosis outpatient; 0 = hospitalized HIV-associated tuberculosis patient",
      units = "(binary)",
      type = "binary",
      reference_category = 1,
      notes = paste(
        "Outpatients are the reference group for the absorption effect.",
        "Hospitalized patients were too ill to start treatment as outpatients",
        "but did not need intensive care. Together with DEATH_WITHIN_12WK this",
        "rebuilds the control stream PATIENT column (0 = outpatient,",
        "1 = hospitalized and survived, 2 = hospitalized and died within",
        "12 weeks): OUTPATIENT = as.integer(PATIENT == 0)."
      ),
      source_name = "PATIENT (HOSPITALIZED = 1 - OUTPATIENT)"
    ),
    DEATH_WITHIN_12WK = list(
      description = "1 = hospitalized patient died within 12 weeks of starting tuberculosis treatment; 0 = survived 12 weeks",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Outcome-defined severity stratum used by the authors to split the",
        "hospitalized patients (11 of 60 died). Only read for hospitalized",
        "patients (OUTPATIENT = 0); set to 0 for outpatients, whose 12-week",
        "outcome was not recorded (control stream DIED = -99).",
        "DEATH_WITHIN_12WK = as.integer(PATIENT == 2)."
      ),
      source_name = "DIED (PATIENT == 2)"
    )
  )

  covariatesDataExcluded <- list(
    FORM_RHZE_SINGLE = list(
      description = "1 = single-drug tablets instead of the fixed-dose combination",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Statistically significant on bioavailability (dOFV -12.9, individual",
        "tablets 21.8% of the FDC bioavailability) but not retained in the",
        "final model because only two participants took single-drug tablets",
        "and one of them vomited during the study (Results and Discussion);",
        "commented out in the deposited control stream."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 108,
    n_studies = 1,
    age_range = "19-77 years (median 37)",
    weight_range = "35-88 kg (median 56)",
    ffm_median = "43 kg (IQR 38-49)",
    sex_female_pct = 40,
    race_ethnicity = "Not reported; South African cohort",
    disease_state = paste(
      "Pulmonary or extrapulmonary tuberculosis. 60 adults hospitalized with",
      "HIV-associated tuberculosis at Khayelitsha Hospital (49 survived and",
      "11 died within 12 weeks) and 48 tuberculosis outpatients (29",
      "HIV-positive) from the same catchment area."
    ),
    dose_range = paste(
      "Weight-banded fixed-dose combination tablets (150 / 75 / 400 / 275 mg",
      "rifampicin / isoniazid / pyrazinamide / ethambutol): 2 tablets for",
      "30-37 kg, 3 for 38-54 kg, 4 for 55-70 kg and 5 above 70 kg, once",
      "daily (450-750 mg rifampicin)."
    ),
    regions = "South Africa (Cape Town)",
    notes = paste(
      "Plasma sampled on the third day of treatment, predose and 1, 2.5, 4,",
      "6 and 8 h post-dose, after an overnight fast; 632 rifampicin",
      "concentrations, 5.2% below the LLOQ of 0.117 mg/L. Conjugated",
      "bilirubin median 6 umol/L (IQR 3-9). Baseline characteristics in",
      "Table 2."
    )
  )

  ini({
    # Point estimates are Table 3 (95% CI from a 500-sample bootstrap). The
    # deposited control stream RIF.mod carries the same values to more
    # significant figures for CL, V, ka, MTT, the omegas and the
    # proportional error; it disagrees with Table 3 on the bilirubin
    # exponent and the two absorption factors, where Table 3 is used (see
    # the vignette's Assumptions and deviations).
    lcl <- log(8.82)
    label("Apparent clearance CL/F at 43.5 kg fat-free mass and 6 umol/L conjugated bilirubin (L/h)") # Table 3 rifampicin CL = 8.82 L/h (8.10-9.48); control stream $THETA 8.8248 ; 1 CL
    lvc <- log(56.8)
    label("Apparent volume of distribution V/F at 43.5 kg fat-free mass (L)") # Table 3 rifampicin V = 56.8 L (53.9-61.2); control stream $THETA 56.7748 ; 2 V
    lka <- log(1.38)
    label("Absorption rate constant ka in outpatients (1/h)") # Table 3 rifampicin ka = 1.38 1/h (1.04-1.70); control stream $THETA 1.3798 ; 4 KA
    lmtt <- log(0.342)
    label("Mean transit time MTT in outpatients, defined by ktr = 12 / MTT (h)") # Table 3 rifampicin MTT = 0.342 h (0.259-0.534); control stream $THETA 0.34167 ; 5 MTT
    lfdepot <- fixed(log(1))
    label("Oral bioavailability F (fraction)") # Table 3 'Bioavailability, F (%)' = 100 fixed; control stream $THETA 1 FIX ; 3 BIO

    # Allometric exponents, fixed (Methods: 'fixed power exponents of 0.75
    # for clearance and 1 for volume').
    cov_ffm_cl <- fixed(0.75)
    label("Allometric exponent of fat-free mass on CL (unitless)") # control stream ALLMCLFFM = (FFM/TVFFM)**0.75
    cov_ffm_vc <- fixed(1)
    label("Allometric exponent of fat-free mass on V (unitless)") # control stream ALLMVFFM = FFM/TVFFM

    cov_dbil_cl <- -0.333
    label("Exponent of the power effect of conjugated bilirubin on CL (unitless)") # Table 3 'Exponent of power relationship between Clearance and conjugated bilirubin' = -0.333 (-0.474 to -0.194); Results equation beta_BRC = -0.333

    # Patient-group absorption factor theta: ka_group = theta * ka and
    # MTT_group = MTT / theta (Results equations, Table 3 footnote d), so
    # the mean absorption time MTT + 1/ka is divided by theta and
    # theta = 1 / (1 + %difference in MAT / 100).
    cov_hosp_surv_ka <- 1 / 1.499
    label("Factor multiplying ka and dividing MTT in hospitalized patients who survived (unitless)") # Table 3 '% difference in mean absorption time (MAT) for hospitalized survivors' = +49.9% (+2.80 to +80.9); 1/1.499 = 0.667
    cov_hosp_death_ka <- 1 / 2.54
    label("Factor multiplying ka and dividing MTT in hospitalized patients who died within 12 weeks (unitless)") # Table 3 '% difference in MAT for hospitalized deaths' = +154% (+63.9 to 351); 1/2.54 = 0.394

    # Random effects. Table 3 percentages are log-scale omega SDs: the
    # control stream variances reproduce them as square roots
    # (sqrt(0.179394) = 0.424, sqrt(0.0453815) = 0.213, sqrt(1.41447) =
    # 1.189, sqrt(0.879587) = 0.938). Between-subject variability on V,
    # bioavailability, ka and MTT is $OMEGA 0 FIX in the control stream and
    # is omitted.
    etalcl ~ 0.179394 # Table 3 BSV CL = 42.4% (37.3-49.4); control stream $OMEGA 0.179394 ; 1 BSV CL

    # Two occasions per subject (Methods: 'There were two occasions per
    # patient'): occasion 1 holds the doses before the PK day and the predose
    # sample, occasion 2 the observed dose. One shared variance per
    # parameter ($OMEGA BLOCK(1) followed by BLOCK(1) SAME).
    etaiov_fdepot_1 ~ 0.0453815 # Table 3 BOV bioavailability = 21.3% (16.4-27.6); control stream $OMEGA BLOCK(1) 0.0453815 ; 6,7 BOVBIO
    etaiov_fdepot_2 ~ fix(0.0453815) # control stream $OMEGA BLOCK(1) SAME
    etaiov_ka_1 ~ 1.41447 # Table 3 BOV ka = 119% (100-137); control stream $OMEGA BLOCK(1) 1.41447 ; 8,9 BOVKA
    etaiov_ka_2 ~ fix(1.41447) # control stream $OMEGA BLOCK(1) SAME
    etaiov_mtt_1 ~ 0.879587 # Table 3 BOV MTT = 93.8% (67.4-111); control stream $OMEGA BLOCK(1) 0.879587 ; 10,11 BOVMTT
    etaiov_mtt_2 ~ fix(0.879587) # control stream $OMEGA BLOCK(1) SAME

    # Residual error W = sqrt(ADD^2 + PROP^2), SIGMA 1 FIX (combined2).
    propSd <- 0.172
    label("Proportional residual error (fraction)") # Table 3 rifampicin proportional error = 17.2% (14.9-18.5); control stream $THETA 0.172284 ; 6 PROP
    addSd <- fixed(0.0234)
    label("Additive residual error (mg/L)") # Table 3 additive error = 0.0234 fixed, footnote g; control stream ADD = 0.2*LLOQ + THETA(7) with LLOQ = 0.117 and THETA(7) = 0 FIX
  })
  model({
    # Occasion indicators for the between-occasion variability.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2
    iov_ka <- oc1 * etaiov_ka_1 + oc2 * etaiov_ka_2
    iov_mtt <- oc1 * etaiov_mtt_1 + oc2 * etaiov_mtt_2

    # Patient-group factor (control stream PATKAMTT: 1 for outpatients,
    # THETA(9) for hospitalized survivors, THETA(10) for hospitalized deaths).
    hosp_surv <- (1 - OUTPATIENT) * (1 - DEATH_WITHIN_12WK)
    hosp_death <- (1 - OUTPATIENT) * DEATH_WITHIN_12WK
    patkamtt <- OUTPATIENT + hosp_surv * cov_hosp_surv_ka + hosp_death * cov_hosp_death_ka

    # Covariate effects on CL and V.
    allm_cl <- (FFM / 43.5)^cov_ffm_cl
    allm_v <- (FFM / 43.5)^cov_ffm_vc
    dbil_cl <- (DBIL / 6)^cov_dbil_cl

    # Individual parameters.
    cl <- exp(lcl + etalcl) * allm_cl * dbil_cl
    vc <- exp(lvc) * allm_v
    ka <- exp(lka + iov_ka) * patkamtt
    mtt <- exp(lmtt + iov_mtt) / patkamtt
    fdepot <- exp(lfdepot + iov_fdepot)

    # Control stream KTR = (NN+1)/MTT with NN = 11 FIX: the dose compartment
    # and the 10 compartments after it pass drug on at ktr (11 transfers),
    # and the 12th compartment (the control stream's ABS) empties into
    # central at ka. Table 3 reports the chain as '12 fixed'.
    ktr <- (11 + 1) / mtt
    kel <- cl / vc

    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(transit4) <- ktr * transit3 - ktr * transit4
    d/dt(transit5) <- ktr * transit4 - ktr * transit5
    d/dt(transit6) <- ktr * transit5 - ktr * transit6
    d/dt(transit7) <- ktr * transit6 - ktr * transit7
    d/dt(transit8) <- ktr * transit7 - ktr * transit8
    d/dt(transit9) <- ktr * transit8 - ktr * transit9
    d/dt(transit10) <- ktr * transit9 - ktr * transit10
    d/dt(transit11) <- ktr * transit10 - ka * transit11
    d/dt(central) <- ka * transit11 - kel * central

    f(depot) <- fdepot

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd) + combined2()
  })
}
