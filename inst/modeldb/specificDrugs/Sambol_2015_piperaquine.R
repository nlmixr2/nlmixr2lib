# Population pharmacokinetic model of oral piperaquine in young Ugandan
# children (6 months to 2 years of age) treated with dihydroartemisinin-
# piperaquine for uncomplicated Plasmodium falciparum malaria
# (Sambol et al. 2015, Clin Pharmacol Ther 98(1):87-95;
# doi:10.1002/cpt.104; PMID:25732044; PMCID:PMC5088713).

Sambol_2015_piperaquine <- function() {
  description <- paste(
    "Three-compartment population PK model with first-order oral absorption",
    "for capillary plasma piperaquine in young Ugandan children (6 months to",
    "2 years old) treated with dihydroartemisinin-piperaquine for",
    "uncomplicated malaria (Sambol 2015; n = 107 children, 218 treatment",
    "episodes, 1,282 capillary plasma samples). Body weight enters all",
    "apparent clearances (exponent 0.75) and volumes (exponent 1) via",
    "allometric scaling centred at 8.36 kg (typical 1-year-old weight).",
    "Chronological age enters apparent oral clearance CL/F as a power",
    "function (age_months / 12)^0.35. Exponential inter-individual",
    "variability is included on all 7 structural parameters (diagonal",
    "elements reported in Table 1; off-diagonals of the full covariance",
    "matrix were not published), with inter-occasion variability across",
    "treatment episodes (OCC = 1..4) on CL/F and relative bioavailability F.",
    "Doses are in mg of piperaquine base (piperaquine tetraphosphate salt",
    "multiplied by 0.577) and predictions Cc are capillary plasma",
    "concentrations in ng/mL with log-normal (exponential) residual error.",
    sep = " "
  )
  reference <- paste(
    "Sambol NC, Yan L, Creek DJ, McCormack SA, Arinaitwe E, Bigira V,",
    "Wanzira H, Kakuru A, Tappero JW, Lindegardh N, Tarning J, Nosten F,",
    "Aweeka FT, Parikh S (2015). Population pharmacokinetics of piperaquine",
    "in young Ugandan children treated with dihydroartemisinin-piperaquine",
    "for uncomplicated malaria. Clin Pharmacol Ther 98(1):87-95.",
    "doi:10.1002/cpt.104. PMID:25732044. PMCID:PMC5088713.",
    sep = " "
  )
  vignette <- "Sambol_2015_piperaquine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot       = list(analyte = "piperaquine", units = "mg", specimen = "administration site", verified = TRUE),
    central     = list(analyte = "piperaquine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "piperaquine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "piperaquine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight measured on the first treatment day of each malaria episode",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying across treatment occasions. Included unconditionally",
        "with allometric exponents 0.75 on CL/F, Q2/F, Q3/F and 1 on Vc/F,",
        "V2/F, V3/F, centred on 8.36 kg (approximate median weight of a",
        "1-year-old child in this study population; Results, Equation 1,",
        "and Table 1 footnote a). Cohort median (range) of individual means",
        "across episodes: 9.0 (5.1-12.5) kg.",
        sep = " "
      ),
      source_name = "WT"
    ),
    AGE = list(
      description = "Subject chronological age measured on the first treatment day of each malaria episode",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Supplied in canonical years and converted internally to months",
        "(age_mo <- AGE * 12) to match Sambol 2015 Equation 1,",
        "(AGE_months / 12)^0.35 on CL/F (equivalently AGE^0.35 in years;",
        "centred at 12 months = 1 year). Observed study range: 206-693 days",
        "(approximately 0.56-1.90 years; median 445 days = 1.22 years).",
        "Authors caution not to extrapolate this power relation beyond",
        "2 years of age (Discussion).",
        sep = " "
      ),
      source_name = "AGE"
    ),
    OCC = list(
      description = "Integer-valued malaria treatment-episode occasion index (1 to 4)",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "One occasion per three-day dihydroartemisinin-piperaquine",
        "treatment episode. Sambol 2015 analysed up to 4 treatment",
        "occasions per child (samples by occasion: 1st = 571, 2nd = 471,",
        "3rd = 214, 4th = 26) and retained inter-occasion variability on",
        "both CL (22% CV) and F (21% CV; Table 1). Encoded as 4 per-occasion",
        "eta slots multiplexed by binary indicators (OCC == 1..4) sharing",
        "one variance per parameter (equivalent to NONMEM $OMEGA BLOCK(1)",
        "SAME). Set OCC = 1 for a single-episode simulation; OCC = 0 or",
        "values outside 1..4 zero all IOV indicators.",
        sep = " "
      ),
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    HGB = list(
      description = "Hemoglobin measured on the first treatment day of each occasion",
      units = "g/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened formally on CL/F (Methods, Results); median 10.0 (range 5.6-14.7) g/dL. Not statistically significant and not retained in the final model."
    ),
    HAZ = list(
      description = "Height-for-age z-score measured on the first treatment day of each occasion",
      units = "unitless",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened formally on CL/F (Methods, Results); median -2.2 (range -5.8 to 0.6). Not retained in the final model."
    ),
    PARA = list(
      description = "Baseline parasite density measured on the first treatment day of each occasion",
      units = "parasites/uL",
      type = "continuous",
      reference_category = NULL,
      notes = "Reported in Sambol 2015 Results as median 45,126 (range 32-322,560) parasites/mL (= 45.1, range 0.032-322.6 parasites/uL). Screened formally on CL/F; not retained in the final model."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "43 of 107 children (40.2%) were female (Results). Sex was not retained in the final model."
    ),
    HIV_POS = list(
      description = "HIV-infected status indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (HIV-uninfected)",
      notes = "12 of 107 children were HIV-infected (Results). Screened formally on CL/F; not retained in the final model."
    ),
    COTRIMOXAZOLE = list(
      description = "Concurrent trimethoprim-sulfamethoxazole (TS) prophylaxis indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no TS use)",
      notes = "41 of 107 children received daily TS during at least one occasion (Results). Screened formally on CL/F; not retained in the final model."
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 107L,
    n_studies      = 1L,
    n_occasions    = 218L,
    n_observations = 1282L,
    age_range      = "206-693 days (approximately 6 months to 2 years)",
    age_median     = "445 days (14.6 months; median of individual means across episodes)",
    weight_range   = "5.1-12.5 kg",
    weight_median  = "9.0 kg (median of individual means across episodes; 8.36 kg typical 1-year-old reference)",
    sex_female_pct = 40.2,
    disease_state  = "Uncomplicated Plasmodium falciparum malaria in young Ugandan children (6 months to 2 years of age; NCT00527800)",
    dose_range     = paste(
      "Oral dihydroartemisinin-piperaquine (Duo-Cotecxin) once daily for",
      "3 days: 20/160 mg DHA/piperaquine tetraphosphate salt per dose",
      "(92.32 mg piperaquine base) for WT 5.1-10.4 kg, and 30/240 mg per",
      "dose (138.48 mg piperaquine base) for WT 10.5-14.5 kg, given as",
      "crushed tablets in 5 mL water with 150 mL reconstituted cow milk",
      "(approximately 5 g fat). Target total salt dose approximately",
      "51.2 mg/kg piperaquine tetraphosphate.",
      sep = " "
    ),
    regions = "Tororo, Uganda",
    notes = paste(
      "Demographics from Results ('Population Pharmacokinetics'). Additional",
      "screened covariates not retained in the final model: breastfeeding",
      "during >= 1 occasion (n = 50), vomiting associated with dosing during",
      ">= 1 occasion (n = 25), and concurrent antiretroviral therapy with",
      "nevirapine + lamivudine + stavudine/zidovudine (n = 10). Capillary",
      "plasma samples assayed by LC-MS/MS (LLOQ 1.50 ng/mL, LOD 0.375 ng/mL;",
      "23 BLQ samples and 2 outlier points omitted; 1,282 evaluable samples",
      "on days 0, 2, 3, 7, 14, 21, and 28). Fitted in NONMEM 7.3.0 with",
      "FOCE-I and PsN 3.5 bootstrap.",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters from Sambol 2015 Table 1 ('Structural
    # Parameters', apparent values relative to F = 1 on a piperaquine-base
    # dose scale, referenced to WT = 8.36 kg and AGE = 12 months).
    # Note: Equation 1 in the text prints 6.39 L/h for CL/F and the
    # Discussion cites approximately 3990 L and 722 L for V2/F and V3/F;
    # Table 1 is the complete final parameter table (6.34, 4036, 700) and
    # is used throughout. See vignette Assumptions and deviations.
    lcl  <- log(6.34)
    label("Apparent oral clearance CL/F at WT = 8.36 kg and AGE = 12 months (L/h)")
    # Table 1, 'CL/F (L/h)' = 6.34 (SE 6%, 95% CI 5.54-7.04); Eq 1 prints 6.39

    lq   <- log(10.9)
    label("Apparent intercompartmental clearance to first peripheral compartment Q2/F at WT = 8.36 kg (L/h)")
    # Table 1, 'Q2/F (L/h)' = 10.9 (SE 6%, 95% CI 9.6-12.2)

    lq2  <- log(49.4)
    label("Apparent intercompartmental clearance to second peripheral compartment Q3/F at WT = 8.36 kg (L/h)")
    # Table 1, 'Q3/F (L/h)' = 49.4 (SE 32%, 95% CI 27.5-98.7)

    lvc  <- log(138)
    label("Apparent central volume of distribution Vc/F at WT = 8.36 kg (L)")
    # Table 1, 'Vc/F (L/8.36 kg)' = 138 (SE 29%, 95% CI 67-239)

    lvp  <- log(4036)
    label("Apparent first peripheral volume of distribution V2/F at WT = 8.36 kg (L)")
    # Table 1, 'V2/F (L/8.36 kg)' = 4036 (SE 8%, 95% CI 3459-4649); Discussion mentions ~3990 L

    lvp2 <- log(700)
    label("Apparent second peripheral volume of distribution V3/F at WT = 8.36 kg (L)")
    # Table 1, 'V3/F (L/8.36 kg)' = 700 (SE 10%, 95% CI 561-832); Discussion mentions ~722 L

    lka  <- log(0.274)
    label("First-order oral absorption rate constant ka (1/h)")
    # Table 1, 'ka (h-1)' = 0.274 (SE 35%, 95% CI 0.155-0.536)

    # Structural bioavailability anchor F = 1 for apparent-parameter oral
    # model; carries inter-occasion variability (IOV F = 21% CV in Table 1).
    lfdepot <- fixed(log(1))
    label("Relative oral bioavailability anchor F (fraction)")
    # Structural anchor F = 1; Table 1 IOV on F = 21% CV

    # Unconditional allometric body-weight exponents (Results and Table 1
    # footnote a: clearances scaled by (WT/8.36)^0.75, volumes by (WT/8.36)).
    e_wt_cl <- fixed(0.75)
    label("Allometric body-weight exponent on CL/F, Q2/F, and Q3/F (unitless)")
    # Results and Table 1 footnote a: (WT/8.36)^0.75

    e_wt_vc <- fixed(1)
    label("Allometric body-weight exponent on Vc/F, V2/F, and V3/F (unitless)")
    # Results: (WT/8.36)^1 on each volume of distribution parameter

    # Estimated power exponent of chronological age on CL/F (Equation 1
    # and Table 1: (AGE_months / 12)^0.35).
    e_age_cl <- 0.35
    label("Power exponent of chronological age on CL/F (unitless)")
    # Table 1, 'Age effect on CL' = 0.35 (SE 41%, 95% CI 0.06-0.67); Eq 1

    # Inter-individual variability (Table 1, 'Interindividual Variability
    # (CV, %)'). Results state a full covariance matrix was modelled using
    # an exponential form for each PK parameter, but only the diagonal
    # elements are reported in Table 1. Converted to log-normal variance
    # via omega^2 = log(1 + CV^2).
    etalcl  ~ log(1 + 0.22^2)   # Table 1, IIV 'CL/F' = 22% CV (SE 62%, 95% CI 15-30)
    etalq   ~ log(1 + 0.14^2)   # Table 1, IIV 'Q2/F' = 14% CV (SE 97%, 95% CI 6-27)
    etalq2  ~ log(1 + 0.70^2)   # Table 1, IIV 'Q3/F' = 70% CV (SE 81%, 95% CI 30-117)
    etalvc  ~ log(1 + 1.60^2)   # Table 1, IIV 'Vc/F' = 160% CV (SE 52%, 95% CI 100-188)
    etalvp  ~ log(1 + 0.31^2)   # Table 1, IIV 'V2/F' = 31% CV (SE 66%, 95% CI 20-46)
    etalvp2 ~ log(1 + 0.24^2)   # Table 1, IIV 'V3/F' = 24% CV (SE 96%, 95% CI 13-46)
    etalka  ~ log(1 + 1.44^2)   # Table 1, IIV 'ka' = 144% CV (SE 55%, 95% CI 91-186)

    # Inter-occasion variability across malaria treatment episodes
    # (Table 1, 'Interoccasion Variability (CV, %)': CL = 22%, F = 21%).
    # Multiplexed across up to 4 occasions (matching the 4 occasions
    # observed in the clinical study), with occasions 2-4 sharing the
    # occasion-1 variance (NONMEM $OMEGA BLOCK(1) SAME equivalent).
    etaiov_cl_1     ~ log(1 + 0.22^2)         # Table 1, IOV 'CL' = 22% CV (SE 64%, 95% CI 15-29); occasion 1
    etaiov_cl_2     ~ fixed(log(1 + 0.22^2))  # Table 1, IOV 'CL' = 22% CV; shared variance, occasion 2
    etaiov_cl_3     ~ fixed(log(1 + 0.22^2))  # Table 1, IOV 'CL' = 22% CV; shared variance, occasion 3
    etaiov_cl_4     ~ fixed(log(1 + 0.22^2))  # Table 1, IOV 'CL' = 22% CV; shared variance, occasion 4

    etaiov_fdepot_1 ~ log(1 + 0.21^2)         # Table 1, IOV 'F' = 21% CV (SE 59%, 95% CI 11-31); occasion 1
    etaiov_fdepot_2 ~ fixed(log(1 + 0.21^2))  # Table 1, IOV 'F' = 21% CV; shared variance, occasion 2
    etaiov_fdepot_3 ~ fixed(log(1 + 0.21^2))  # Table 1, IOV 'F' = 21% CV; shared variance, occasion 3
    etaiov_fdepot_4 ~ fixed(log(1 + 0.21^2))  # Table 1, IOV 'F' = 21% CV; shared variance, occasion 4

    # Residual error: Results and Methods state an exponential error model
    # implemented as additive error on log-transformed capillary plasma
    # concentrations, estimated at 61% CV (Table 1, SE 17.3%, 95% CI
    # 59-63%). Encoded with lnorm(expSd) using exact log-normal SD
    # sqrt(log(1 + 0.61^2)) = 0.5624.
    expSd <- sqrt(log(1 + 0.61^2))
    label("Log-scale residual error SD for capillary plasma piperaquine (unitless)")
    # Table 1, 'Residual error (CV, %)' = 61 (SE 17.3%, 95% CI 59-63)
  })

  model({
    # 1. Derived covariate and occasion terms
    # Allometric scaling centred on 8.36 kg (approximate median 1-year-old
    # weight in the Ugandan cohort; Results and Table 1 footnote a).
    allom_cl <- (WT / 8.36)^e_wt_cl
    allom_v  <- (WT / 8.36)^e_wt_vc

    # Chronological age in months (canonical AGE is in years), centred at
    # 12 months per Equation 1: (AGE_months / 12)^0.35.
    age_mo <- AGE * 12
    age_cl <- (age_mo / 12)^e_age_cl

    # Inter-occasion random effects selected by episode index OCC (1..4).
    # OCC = 0 (or outside 1..4) zeroes all IOV terms.
    iov_cl <- (OCC == 1) * etaiov_cl_1 +
              (OCC == 2) * etaiov_cl_2 +
              (OCC == 3) * etaiov_cl_3 +
              (OCC == 4) * etaiov_cl_4

    iov_fdepot <- (OCC == 1) * etaiov_fdepot_1 +
                  (OCC == 2) * etaiov_fdepot_2 +
                  (OCC == 3) * etaiov_fdepot_3 +
                  (OCC == 4) * etaiov_fdepot_4

    # 2. Individual PK parameters
    cl     <- exp(lcl  + etalcl  + iov_cl) * allom_cl * age_cl
    q      <- exp(lq   + etalq)            * allom_cl
    q2     <- exp(lq2  + etalq2)           * allom_cl
    vc     <- exp(lvc  + etalvc)           * allom_v
    vp     <- exp(lvp  + etalvp)           * allom_v
    vp2    <- exp(lvp2 + etalvp2)          * allom_v
    ka     <- exp(lka  + etalka)
    fdepot <- exp(lfdepot + iov_fdepot)

    # 3. Three-compartment micro-constants
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # 4. ODE system: oral first-order absorption into three-compartment disposition
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central -
                          k12 * central + k21 * peripheral1 -
                          k13 * central + k31 * peripheral2
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1
    d/dt(peripheral2) <-  k13 * central - k31 * peripheral2

    # 5. Relative oral bioavailability
    f(depot) <- fdepot

    # 6. Capillary plasma concentration (ng/mL) and exponential residual error
    # Dose amounts are mg of piperaquine base (salt dose * 0.577) and Vc is
    # in L, so central / vc is in mg/L (= ug/mL); multiply by 1000 for ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ lnorm(expSd)
  })
}
