OHanlon_2023_creatinineProduction <- function() {
  description <- paste(
    "Creatinine production rate (CPR) model from premature neonates to adults",
    "(O'Hanlon 2023), fitted to CPR = GFR x serum creatinine in 108 subjects",
    "of the Rhodin 2009 dataset (creatinine clearance assumed equal to GFR,",
    "Jaffe creatinine converted to the enzymatic equivalent with FScr =",
    "0.748). CPR = CPRstd x Fsize x FMAT,CPR, with CPRstd the enzymatic",
    "equivalent of the Matthews 2004 standard (0.516 mmol/h Jaffe for a",
    "40-year-old 70 kg male), size linear in fat-free mass relative to 56.1",
    "kg (Ffat 0, allometric exponent 1), and a three-segment maturation",
    "function: a sex-specific constant CPRint up to 37 weeks PMA, a",
    "sex-specific linear function of PMA up to 1080 weeks PMA (20 years), and",
    "the Matthews 2004 age and sex factor for adults, with a lower-CPR branch",
    "when Jaffe serum creatinine is below 0.06 mmol/L. Proportional residual",
    "error whose SD carries a log-normal random effect. The model also returns",
    "the creatinine clearance (eCLcr = eGFR = CPR / serum creatinine, mL/min).",
    "Fat-free mass is supplied as a covariate, predicted with the companion",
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
    "Parameter values from Table 2; equation forms from Methods Eqs. 11-17 and",
    "23 and the authors' R functions FSCR(), SCRME(), CPR() and CLCR() in",
    "Appendix S2. Adult factors from Matthews I, Kirkpatrick C, Holford N.",
    "Br J Clin Pharmacol. 2004;58(1):8-19. Data from Rhodin MM et al.",
    "Pediatr Nephrol. 2009;24(1):67-76.",
    sep = " "
  )
  vignette <- "OHanlon_2023_renalFunction"
  units <- list(
    time = "n/a (algebraic covariate model; the rxode2 time variable is not used)",
    dosing = "n/a (no dosing)",
    concentration = paste(
      "cpr in mmol/h (enzymatic-equivalent creatinine); crcl in mL/min",
      "(creatinine clearance, taken as equal to GFR)"
    )
  )

  paper_specific_etas <- c("etaRUV")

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
        "Size descriptor with exponent 1 (CPR comes from muscle mass, a",
        "structural property), standardised to 56.1 kg (the FFM of a 70 kg,",
        "176 cm male). Predicted with the O'Hanlon 2023 neonate-to-adult FFM",
        "model, i.e. the ffm output of OHanlon_2023_fatFreeMass."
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
        "NFM = FFM + Ffat * (WT - FFM) (Eq. 2). Ffat for CPR is 0 (Results",
        "'FfatCPR = 0'; Appendix S2 CPR_FFAT = 0), so WT has no effect on",
        "the prediction."
      ),
      source_name = "WTKG"
    ),
    PAGE = list(
      description = "Postmenstrual age",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Declared in WEEKS (not the register default of months): the",
        "maturation breakpoints are 37 and 1080 weeks PMA (Eqs. 14-15) and",
        "the slope is per 100 weeks of PMA."
      ),
      source_name = "PMAW"
    ),
    PNA = list(
      description = "Postnatal age",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Used only in the adult (PMA >= 1080 weeks) Matthews 2004 factor,",
        "which is linear in age in years (Eqs. 16-17). Canonical months;",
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
        "Selects the sex-specific CPRint and CPRslope (Table 2) and the adult",
        "female factor 0.82 (Eq. 16). Source coding M1F2 (1 = male,",
        "2 = female), so SEXF = M1F2 - 1."
      ),
      source_name = "M1F2"
    ),
    CREAT = list(
      description = "Serum creatinine measured by the Jaffe method",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Jaffe-method serum creatinine in umol/L (code argument SCRUJ). It",
        "is converted inside model() to the enzymatic equivalent in mmol/L",
        "(SCRME = SCRUJ / 1000 * FScr, FScr = (88.4 - 22.25) / 88.4 = 0.748,",
        "Eq. 12). It selects the adult low-creatinine CPR branch (Jaffe",
        "creatinine at or below 0.06 mmol/L, Eq. 17) and is the denominator",
        "of the returned creatinine clearance (Eq. 23). For an",
        "enzymatic-method creatinine, supply CREAT = enzymatic value / 0.748."
      ),
      source_name = "SCRU"
    )
  )

  paper_specific_parameters <- c(
    "ffat_cpr",
    "ncr_offset",
    "f_maturation_kprod_creatinine_female",
    "f_maturation_kprod_creatinine_male"
  )

  population <- list(
    species = "human",
    n_subjects = 108L,
    n_studies = NA_integer_,
    n_observations = 108L,
    age_range = "Postmenstrual age percentile interval 27.8 to 872 weeks (premature neonates to young adults)",
    weight_range = "Not reported in this paper (Figure S2 shows the covariate distributions)",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not reported",
    disease_state = "Subjects from the Rhodin 2009 GFR dataset with paired GFR and serum creatinine measurements",
    dose_range = "n/a (no drug)",
    notes = paste(
      "108 subjects of the Rhodin et al. 2009 dataset with both GFR (not",
      "indexed to body surface area) and serum creatinine. CPR was",
      "calculated as GFR x Scr (Eq. 11), with the nonspecific Jaffe Scr",
      "corrected by FScr = 0.748 to its enzymatic equivalent. The adult",
      "segment (Matthews 2004) is not estimated from these data.",
      "NONMEM 7.5.1, FOCE-I; 100 bootstrap replicates."
    )
  )

  ini({
    # Eq. 13: CPR = CPRstd * Fsize * FMAT,CPR
    # Eq. 12: FScr = (88.4 - NCrstd) / 88.4 = 0.748
    ncr_offset <- fixed(22.25)
    label("Noncreatinine chromogen offset of the Jaffe assay, NCrstd (umol/L)") # Methods Eq. 12: 'an average offset of 22.25 umol/L may be used, giving an FScr value of 0.748'; Appendix S2 NCRSTD = 22.25
    lkprod_creatinine_std_jaffe <- fixed(log(0.516))
    label("Standard CPR for a 40-year-old 70 kg male on the Jaffe scale (mmol/h)") # Methods 'CPRstd ... (0.386 mmol/h/70 kg = 0.516 mmol/h/70 kg x FScr)' from Matthews 2004; Appendix S2 STDCPR = 0.516
    ffat_cpr <- fixed(0)
    label("Fat-mass fraction of normal fat mass for CPR, Ffat (unitless)") # Results 'FfatCPR = 0'; Appendix S2 CPR_FFAT = 0
    cov_ffm_cpr <- fixed(1)
    label("Theory-based allometric exponent on normal fat mass for CPR (unitless)") # Methods 'The allometric exponent for CPR uses the theory-based value of one'; Appendix S2 PWRCPR = 1

    f_maturation_kprod_creatinine_female <- 0.720
    label("Females: CPR maturation factor relative to adult at PMA <= 37 weeks, CPRint (fraction)") # Table 2 Females 'CPRint' = 0.720 (95% CI 0.609-0.822)
    slope_maturation_kprod_creatinine_female <- -0.0274
    label("Females: slope of the CPR maturation factor per 100 weeks of PMA, CPRslope (unitless)") # Table 2 Females 'CPRslope' = -0.0274 (95% CI -0.0464 to -0.0123)
    f_maturation_kprod_creatinine_male <- 0.764
    label("Males: CPR maturation factor relative to adult at PMA <= 37 weeks, CPRint (fraction)") # Table 2 Males 'CPRint' = 0.764 (95% CI 0.623-1.075)
    slope_maturation_kprod_creatinine_male <- -0.0315
    label("Males: slope of the CPR maturation factor per 100 weeks of PMA, CPRslope (unitless)") # Table 2 Males 'CPRslope' = -0.0315 (95% CI -0.0515 to -0.0217)

    # Appendix S1 'Data Analysis': proportional residual error. Table 2
    # 'PPV_RUV_CPR': a log-normal random effect on the residual SD (PPV is the
    # square root of omega, so the variance is PPV^2).
    etaRUV ~ 0.253009 # Table 2 'PPV_RUV_CPR' = 0.503 -> 0.503^2
    propSd_cpr <- 0.228
    label("Proportional residual error on CPR (fraction)") # Table 2 'CV_CPR' = 0.228 (square root of sigma; 95% CI 0.169-0.255)
  })

  model({
    pnay <- PNA / 12

    # Eq. 12 and Appendix S2 SCRME(): Jaffe umol/L -> enzymatic mmol/L.
    fscr <- (88.4 - ncr_offset) / 88.4
    scr_enz <- CREAT / 1000 * fscr

    # Enzymatic-equivalent CPR standard (Methods: 0.386 mmol/h).
    cpr_std <- exp(lkprod_creatinine_std_jaffe) * fscr

    # Maturation (Eqs. 14-17; Appendix S2 CPR()). The pediatric segments
    # apply below 1080 weeks PMA (20 years * 52 + 40 weeks).
    cpr_int <- SEXF * f_maturation_kprod_creatinine_female + (1 - SEXF) * f_maturation_kprod_creatinine_male
    cpr_slope <- SEXF * slope_maturation_kprod_creatinine_female + (1 - SEXF) * slope_maturation_kprod_creatinine_male
    pma_adult <- 20 * 52 + 40
    fmat_cpr <- 1 + cpr_slope / 100 * (pma_adult - PAGE)
    if (PAGE <= 37) {
      fmat_cpr <- cpr_int
    }
    # Matthews 2004 adult factor, female factor 0.82 (Eq. 16).
    fsex_cpr <- SEXF * 0.82 + (1 - SEXF)
    if (PAGE >= pma_adult) {
      fmat_cpr <- (112 - pnay) * fsex_cpr / (112 - 40)
      # Jaffe Scr at or below 0.06 mmol/L (enzymatic 0.06 * FScr): lower CPR
      # without a sex factor (Eq. 17).
      if (scr_enz <= 0.06 * fscr) {
        fmat_cpr <- (119 - pnay) * 0.7 / (119 - 40)
      }
    }

    # Eqs. 2-4: NFM = FFM + Ffat * (WT - FFM); NFMstd = 56.1 + Ffat * 13.9.
    nfm <- FFM + ffat_cpr * (WT - FFM)
    nfm_std <- 56.1 + ffat_cpr * (70 - 56.1)
    fsize <- (nfm / nfm_std)^cov_ffm_cpr

    cpr <- cpr_std * fsize * fmat_cpr

    # Eq. 23: eCLcr = eGFR = CPR / Scr (L/h), returned in mL/min.
    crcl <- cpr / scr_enz * 1000 / 60

    # Proportional residual SD scaled by a log-normal random effect.
    propSd_i <- propSd_cpr * exp(etaRUV)
    cpr ~ prop(propSd_i)
  })
}
