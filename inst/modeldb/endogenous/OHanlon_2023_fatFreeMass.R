OHanlon_2023_fatFreeMass <- function() {
  description <- paste(
    "Fractional fat-free mass (FRFFM) model from premature neonates to adults",
    "(O'Hanlon 2023): the ratio of observed fat-free mass to the adult",
    "Janmahasatian 2005 prediction from body weight, height and sex, as a",
    "sex-specific function of postmenstrual age. FRFFM is the sum of an",
    "exponentially decaying neonate/infant component (from FMAT_PRE at 24",
    "weeks PMA, half-life TFF_PRE in PMA years) and an asymmetric sigmoid",
    "child component rising toward FMAT_MAX (A50 in PMA years, Hill exponent",
    "HILL_Y below A50 and HILL_O at or above it); the lower asymptote FFMIN is",
    "0 because its fraction FFMAT is fixed to 0. The prediction is capped at",
    "1.16 (males) and 1.19 (females), and FRFFM = 1 from 20 years of postnatal",
    "age. Log-normal PPV on TFF_PRE and A50 (sex-specific variances) and a",
    "proportional residual error. The model also returns the predicted",
    "fat-free mass FFM = FRFFM x adult FFM (kg), limited to 95% of body",
    "weight, which is the size covariate of the companion creatinine",
    "production rate and normal GFR models. Algebraic covariate model: no",
    "dosing, no compartments, time is not used.",
    sep = " "
  )
  reference <- paste(
    "O'Hanlon CJ, Holford N, Sumpter A, Al-Sallami HS.",
    "Consistent methods for fat-free mass, creatinine clearance, and glomerular",
    "filtration rate to describe renal function from neonates to adults.",
    "CPT Pharmacometrics Syst Pharmacol. 2023;12(3):401-412.",
    "doi:10.1002/psp4.12924.",
    "Correction: CPT Pharmacometrics Syst Pharmacol. 2024;13(1):181.",
    "doi:10.1002/psp4.13081 (corrects Eqs. 7-8 and Figure 1).",
    "Parameter values from Table 1; equation forms from Methods Eqs. 5-10 (Eqs. 7-8 as corrected) and",
    "the authors' R functions FFMADULT(), FRFFM() and FFM() in Appendix S2.",
    sep = " "
  )
  vignette <- "OHanlon_2023_renalFunction"
  units <- list(
    time = "n/a (algebraic covariate model; the rxode2 time variable is not used)",
    dosing = "n/a (no dosing)",
    concentration = "frffm unitless (fraction of adult-predicted fat-free mass); ffm in kg"
  )

  covariateData <- list(
    PAGE = list(
      description = "Postmenstrual age",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Declared in WEEKS (not the register default of months), matching the",
        "authors' code argument PMAW. Converted inside model() to PMA in years",
        "(PMAY = PMAW * 7 / 365.25), the scale of TFF_PRE, A50 and the 24-week",
        "(24/52 year) anchor of the neonate/infant component."
      ),
      source_name = "PMAW"
    ),
    PNA = list(
      description = "Postnatal age",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Used only for the adult switch: the authors' FRFFM() returns 1 when",
        "postnatal age is 20 years or more (PNAY >= 20). Canonical months;",
        "the code argument is PNAD (days), PNAY = PNAD / 365.25 = PNA / 12."
      ),
      source_name = "PNAD"
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Every FRFFM parameter is sex specific (Table 1) and the adult",
        "Janmahasatian constants are sex specific. Source coding M1F2",
        "(1 = male, 2 = female), so SEXF = M1F2 - 1."
      ),
      source_name = "M1F2"
    ),
    WT = list(
      description = "Total body mass",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters only the adult-predicted FFM (Janmahasatian 2005) and the 95%",
        "of body weight limit on the returned ffm. FRFFM itself does not",
        "depend on weight."
      ),
      source_name = "WTKG"
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters only the adult-predicted FFM (Janmahasatian 2005), as height in",
        "metres squared. The authors' FFMADULT() imputes a missing height from",
        "the Boyd body-surface-area formula; that imputation is not encoded,",
        "so HT must be supplied."
      ),
      source_name = "HTCM"
    )
  )

  paper_specific_parameters <- c(
    "ffmat_female",
    "ffmat_male",
    "frffm_cap_female",
    "frffm_cap_male",
    "frffm_max_female",
    "frffm_max_male",
    "frffm_pre_female",
    "frffm_pre_male"
  )

  population <- list(
    species = "human",
    n_subjects = 4462L,
    n_studies = 15L,
    n_observations = 2847L,
    age_range = "Postmenstrual age 95th percentile interval 40.6 to 1134 weeks (24 weeks PMA to 30 years)",
    weight_range = "Not reported numerically (Figure S1 shows the covariate distributions)",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not reported; pooled studies from Kenya, the United States, the Netherlands, Germany, New Zealand, Sweden, Ireland and India (Table S1 references)",
    disease_state = "Healthy (body composition reference studies of preterm and term neonates, infants, children and young adults)",
    dose_range = "n/a (no drug)",
    notes = paste(
      "Pooled from 15 studies (Table S1): 2747 individual FFM observations",
      "(Duggan 1986, Cochran 1986, Al-Sallami 2015 DXA 1779 observations,",
      "Fields 2011 ADP 914 observations) and 100 study-mean FFM values from 11",
      "further studies. FFM methods: DXA, air displacement plethysmography,",
      "TOBEC, deuterium / doubly labelled water, bioimpedance and",
      "anthropometry. Mean data were weighted by an inverse-N residual",
      "variance (Eq. 10). NONMEM 7.5.1, FOCE-I; 100 bootstrap replicates."
    )
  )

  ini({
    # Eq. 6: FRFFM = FFMIN + FFNEO + FFKID
    # Eq. 8: FFNEO = (FMAT_PRE - FFMIN) * exp(-log(2) / TFF_PRE * (PMAY - 24/52))
    # Eq. 9: FFKID = (FMAT_MAX - FFMIN) / (1 + (PMAY / A50)^(-HILL))
    # Eq. 7 as corrected (doi:10.1002/psp4.13081): FFMIN = FFMAT * FMAT_MAX,
    # matching Appendix S2 FRFFM() (FMATLO = FMATHI * FFMAT_F). FFMAT is fixed
    # to 0, so FFMIN = 0. The original article printed FMAT_PRE * FMAT_MAX.

    # ---- Females (Table 1 'Females') ----
    frffm_pre_female <- 0.837
    label("Females: FRFFM of the neonate/infant component at 24 weeks PMA, FMAT_PRE (unitless)") # Table 1 Females 'FMAT_PRE' = 0.837 (bootstrap 95% CI 0.850-1.76)
    lthalf_frffm_pre_female <- log(0.12)
    label("Females: half-life of decline of the neonate/infant component in postmenstrual-age years, TFF_PRE (year)") # Table 1 Females 'TFF_PRE' = 0.12 PMA y (95% CI 0.08-0.12)
    ffmat_female <- fixed(0)
    label("Females: lower asymptote of FRFFM as a fraction of FMAT_MAX, FFMAT (unitless)") # Table 1 Females 'FFMAT' = 0 FIXED
    frffm_max_female <- 2.03
    label("Females: asymptote of the child component, FMAT_MAX (unitless)") # Table 1 Females 'FMAT_MAX' = 2.03 (95% CI 2.02-2.08)
    la50_frffm_female <- log(1.53)
    label("Females: PMA at 50% of the child component in postmenstrual-age years, A50 (year)") # Table 1 Females 'A50' = 1.53 PMA y (95% CI 0.255-4.48)
    hill_frffm_young_female <- 0.0339
    label("Females: Hill exponent below A50, HILL_Y (unitless)") # Table 1 Females 'HILL_Y' = 0.0339 (95% CI 0.0170-0.0386)
    hill_frffm_old_female <- 0.0306
    label("Females: Hill exponent at or above A50, HILL_O (unitless)") # Table 1 Females 'HILL_O' = 0.0306 (95% CI 0.0144-0.0325)
    frffm_cap_female <- fixed(1.19)
    label("Females: upper limit on predicted FRFFM (unitless)") # Methods 'Model for FFM': 'limited at ... 1.19 for females' (upper 95th percentile of observed FRFFM)

    # ---- Males (Table 1 'Males') ----
    frffm_pre_male <- 5.20
    label("Males: FRFFM of the neonate/infant component at 24 weeks PMA, FMAT_PRE (unitless)") # Table 1 Males 'FMAT_PRE' = 5.20 (95% CI 1.62-9.95)
    lthalf_frffm_pre_male <- log(0.060)
    label("Males: half-life of decline of the neonate/infant component in postmenstrual-age years, TFF_PRE (year)") # Table 1 Males 'TFF_PRE' = 0.060 PMA y (95% CI 0.051-0.090)
    ffmat_male <- fixed(0)
    label("Males: lower asymptote of FRFFM as a fraction of FMAT_MAX, FFMAT (unitless)") # Table 1 Males 'FFMAT' = 0 FIXED
    frffm_max_male <- 1.74
    label("Males: asymptote of the child component, FMAT_MAX (unitless)") # Table 1 Males 'FMAT_MAX' = 1.74 (95% CI 1.68-1.75)
    la50_frffm_male <- log(3.54)
    label("Males: PMA at 50% of the child component in postmenstrual-age years, A50 (year)") # Table 1 Males 'A50' = 3.54 PMA y (95% CI 2.34-4.06)
    hill_frffm_young_male <- 0.127
    label("Males: Hill exponent below A50, HILL_Y (unitless)") # Table 1 Males 'HILL_Y' = 0.127 (95% CI 0.063-0.178)
    hill_frffm_old_male <- 0.164
    label("Males: Hill exponent at or above A50, HILL_O (unitless)") # Table 1 Males 'HILL_O' = 0.164 (95% CI 0.144-0.206)
    frffm_cap_male <- fixed(1.16)
    label("Males: upper limit on predicted FRFFM (unitless)") # Methods 'Model for FFM': 'limited at 1.16 for males' (upper 95th percentile of observed FRFFM)

    # ---- Population parameter variability ----
    # Appendix S1 'Data Analysis': exponential PPV, theta_i = theta_grp * exp(eta_i).
    # Table 1 footnote: PPV is 'calculated from the square root of omega', so the
    # variance is PPV^2. The sex-specific values are applied to subjects of that sex.
    etalthalf_frffm_pre_female ~ 0.000256 # Table 1 Females 'PPV_TFF_PRE' = 0.016 -> 0.016^2
    etala50_frffm_female ~ 13.4689 # Table 1 Females 'PPV_A50' = 3.67 -> 3.67^2
    etalthalf_frffm_pre_male ~ 0.0169 # Table 1 Males 'PPV_TFF_PRE' = 0.130 -> 0.130^2
    etala50_frffm_male ~ 1.030225 # Table 1 Males 'PPV_A50' = 1.015 -> 1.015^2

    # ---- Residual error ----
    propSd_frffm <- 0.046
    label("Proportional residual error on FRFFM (fraction)") # Table 1 'CV_FRFFM' = 0.046 (square root of sigma; 95% CI 0.042-0.051)
  })

  model({
    pmay <- PAGE * 7 / 365.25
    pnay <- PNA / 12

    # Sex-specific parameters
    frffm_pre <- SEXF * frffm_pre_female + (1 - SEXF) * frffm_pre_male
    thalf_pre_female <- exp(lthalf_frffm_pre_female + etalthalf_frffm_pre_female)
    thalf_pre_male <- exp(lthalf_frffm_pre_male + etalthalf_frffm_pre_male)
    thalf_pre <- SEXF * thalf_pre_female + (1 - SEXF) * thalf_pre_male
    ffmat <- SEXF * ffmat_female + (1 - SEXF) * ffmat_male
    frffm_max <- SEXF * frffm_max_female + (1 - SEXF) * frffm_max_male
    a50_female <- exp(la50_frffm_female + etala50_frffm_female)
    a50_male <- exp(la50_frffm_male + etala50_frffm_male)
    a50 <- SEXF * a50_female + (1 - SEXF) * a50_male
    hill_young <- SEXF * hill_frffm_young_female + (1 - SEXF) * hill_frffm_young_male
    hill_old <- SEXF * hill_frffm_old_female + (1 - SEXF) * hill_frffm_old_male
    frffm_cap <- SEXF * frffm_cap_female + (1 - SEXF) * frffm_cap_male

    # The Hill exponent switches at A50 (Eq. 9; HILL_Y below, HILL_O at or above).
    hill_frffm <- hill_young
    if (pmay >= a50) {
      hill_frffm <- hill_old
    }

    ffmin <- ffmat * frffm_max
    ffneo <- (frffm_pre - ffmin) * exp(-log(2) / thalf_pre * (pmay - 24 / 52))
    ffkid <- (frffm_max - ffmin) / (1 + (pmay / a50)^(-hill_frffm))
    frffm_child <- ffmin + ffneo + ffkid
    if (frffm_child > frffm_cap) {
      frffm_child <- frffm_cap
    }
    # Appendix S2 FRFFM(): FRFFM = 1 from 20 years of postnatal age.
    # The endpoint is assigned once, outside any if-block: rxode2 (5.1.8)
    # mis-evaluates an endpoint variable that is reassigned inside one.
    adult_ffm <- 0
    if (pnay >= 20) {
      adult_ffm <- 1
    }
    frffm <- frffm_child * (1 - adult_ffm) + adult_ffm

    # Adult-predicted FFM, Janmahasatian 2005 (Appendix S2 FFMADULT()):
    # FFM = WHSMAX * HT^2 * WT / (WHS50 * HT^2 + WT), HT in metres.
    whsmax <- SEXF * 37.99 + (1 - SEXF) * 42.92
    whs50 <- SEXF * 35.98 + (1 - SEXF) * 30.93
    htm <- HT / 100
    ffm_adult <- whsmax * htm^2 * WT / (whs50 * htm^2 + WT)

    # Appendix S2 FFM(): FFM = FFMADULT * FRFFM, limited to 0.95 * WT.
    ffm <- ffm_adult * frffm
    if (ffm > 0.95 * WT) {
      ffm <- 0.95 * WT
    }

    frffm ~ prop(propSd_frffm)
  })
}
