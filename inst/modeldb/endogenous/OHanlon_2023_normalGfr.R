OHanlon_2023_normalGfr <- function() {
  description <- paste(
    "Normal glomerular filtration rate (nGFR) model from premature neonates to",
    "adults with normal kidney function (O'Hanlon 2023), an update of the",
    "Rhodin 2009 GFR model on the same 1153 gold-standard GFR measurements.",
    "nGFR = GFRstd x Fsize x Fmat,PMA x Fmat,PNA, with theory-based",
    "allometric size Fsize = (NFM / NFMstd)^(3/4) on normal fat mass",
    "(Ffat fixed to 0, so size is fat-free mass relative to 56.1 kg), a",
    "sigmoid Hill maturation on postmenstrual age (weeks), and an asymptotic",
    "exponential postnatal transition (birth effect) on postnatal age (days).",
    "Log-normal PPV on GFRstd and a proportional residual error. GFR is",
    "absolute (mL/min, not indexed to body surface area). Fat-free mass is",
    "supplied as a covariate, predicted with the companion",
    "OHanlon_2023_fatFreeMass model. Algebraic covariate model: no dosing,",
    "no compartments, time is not used.",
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
    "Parameter values from Table 3; equation forms from Methods Eqs. 2-4 and",
    "19-21 and the authors' R function NGFR() in Appendix S2.",
    "Data from Rhodin MM et al. Pediatr Nephrol. 2009;24(1):67-76.",
    sep = " "
  )
  vignette <- "OHanlon_2023_renalFunction"
  units <- list(
    time = "n/a (algebraic covariate model; the rxode2 time variable is not used)",
    dosing = "n/a (no dosing)",
    concentration = "ngfr in mL/min (absolute GFR, not indexed to body surface area)"
  )

  covariateData <- list(
    FFM = list(
      description = "Fat-free mass",
      units = "kg",
      type = "continuous",
      no_reference = paste(
        "A body-size input to an expression that combines two size covariates and normalises",
        "neither of them, so this covariate carries no reference of its own."
      ),
      reference_category = NULL,
      notes = paste(
        "Size descriptor, standardised to 56.1 kg (the FFM of a 70 kg, 176 cm",
        "male). Predicted with the O'Hanlon 2023 neonate-to-adult FFM model",
        "(FRFFM x Janmahasatian adult FFM, limited to 95% of body weight),",
        "i.e. the ffm output of OHanlon_2023_fatFreeMass, not the adult",
        "Janmahasatian formula alone."
      ),
      source_name = "FFMKG"
    ),
    WT = list(
      description = "Total body mass",
      units = "kg",
      type = "continuous",
      no_reference = paste(
        "A body-size input to an expression that combines two size covariates and normalises",
        "neither of them, so this covariate carries no reference of its own."
      ),
      reference_category = NULL,
      notes = paste(
        "Enters only the fat-mass term of normal fat mass,",
        "NFM = FFM + Ffat * (WT - FFM) (Eq. 2). Ffat for GFR is fixed to 0",
        "(Table 3 'FFAT 0 FIXED'), so WT has no effect on the prediction."
      ),
      source_name = "WTKG"
    ),
    PAGE = list(
      description = "Postmenstrual age",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Declared in WEEKS (not the register default of months) because the",
        "maturation half-time PMAT50 = 33.6 weeks is on that scale (Eq. 20)."
      ),
      source_name = "PMAW"
    ),
    PNA = list(
      description = "Postnatal age",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Canonical months; the birth effect (Eq. 21) is in DAYS (code argument",
        "PNAD), so model() converts with PNA * 30.4375 days per month."
      ),
      source_name = "PNAD"
    )
  )

  paper_specific_parameters <- c(
    "ffat_gfr",
    "pnamax_gfr"
  )

  population <- list(
    species = "human",
    n_subjects = 923L,
    n_studies = NA_integer_,
    n_observations = 1153L,
    age_range = "Postmenstrual age percentile interval 28.3 to 1071 weeks (premature neonates to adults)",
    weight_range = "Not reported in this paper (Rhodin 2009 data)",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not reported",
    disease_state = "Subjects without known kidney disease (normal renal function)",
    dose_range = "n/a (no drug)",
    notes = paste(
      "Gold-standard GFR measurements (not indexed to body surface area)",
      "from the pooled dataset of Rhodin et al. 2009 (Pediatr Nephrol",
      "24:67-76), refitted with the O'Hanlon 2023 fat-free-mass size model",
      "and a postnatal birth-effect maturation. NONMEM 7.5.1, FOCE-I; 100",
      "bootstrap replicates."
    )
  )

  ini({
    # Eq. 19: nGFR = GFRstd * Fsize * Fmat,PMA * Fmat,PNA
    lgfr <- log(116)
    label("Standard GFR for a 70 kg, 176 cm male (56.1 kg FFM), GFR_STD (mL/min)") # Table 3 'GFR_STD' = 116 mL/min/70 kg TBM (95% CI 112-120)
    ffat_gfr <- fixed(0)
    label("Fat-mass fraction of normal fat mass for GFR, Ffat (unitless)") # Table 3 'FFAT' = 0 FIXED
    cov_ffm_gfr <- fixed(0.75)
    label("Theory-based allometric exponent on normal fat mass, WBE (unitless)") # Methods Eq. 4 and 'Model for nGFR'; Appendix S2 NGFR(): FSZGFR = (NFMGFR / NFMGFRSTD)^(3/4)
    ltmat50 <- log(33.6)
    label("Postmenstrual age at 50% of mature GFR, PMAT50 (week)") # Table 3 'PMAT50' = 33.6 PMA week (95% CI 29.5-39.1)
    hill_mat <- 3.49
    label("Hill exponent of the PMA maturation, PMAHILL (unitless)") # Table 3 'PMAHILL' = 3.49 (95% CI 2.95-4.50)
    pnamax_gfr <- 0.588
    label("Fractional increase of the birth-associated (postnatal) maturation, PNAMAX (unitless)") # Table 3 'PNAMAX' = 0.588 (95% CI 0.474-0.674)
    lthalf_pna_gfr <- log(6.94)
    label("Postnatal half-time of the birth-associated maturation, PNAT50 (day)") # Table 3 'PNAT50' = 6.94 PNA day (95% CI 3.54-11.9)

    # Appendix S1 'Data Analysis': exponential PPV; Table 3 footnote 'PPV ...
    # calculated from the square root of omega', so the variance is PPV^2.
    etalgfr ~ 0.038809 # Table 3 'PPV_GFR' = 0.197 -> 0.197^2

    propSd_ngfr <- 0.249
    label("Proportional residual error on GFR (fraction)") # Table 3 'CV_GFR' = 0.249 (square root of sigma; 95% CI 0.209-0.279)
  })

  model({
    pna_days <- PNA * 30.4375

    # Eqs. 2-4: NFM = FFM + Ffat * (WT - FFM); NFMstd = 56.1 + Ffat * (70 - 56.1).
    nfm <- FFM + ffat_gfr * (WT - FFM)
    nfm_std <- 56.1 + ffat_gfr * (70 - 56.1)
    fsize <- (nfm / nfm_std)^cov_ffm_gfr

    # Eq. 20: sigmoid PMA maturation.
    tmat50 <- exp(ltmat50)
    fmat_pma <- 1 / (1 + (PAGE / tmat50)^(-hill_mat))

    # Eq. 21: asymptotic exponential postnatal (birth) transition.
    thalf_pna <- exp(lthalf_pna_gfr)
    fmat_pna <- 1 - pnamax_gfr + pnamax_gfr * (1 - exp(-log(2) * pna_days / thalf_pna))

    ngfr <- exp(lgfr + etalgfr) * fsize * fmat_pma * fmat_pna

    ngfr ~ prop(propSd_ngfr)
  })
}
