Denti_2015_isoniazid <- function() {
  description <- paste(
    "Two-compartment population PK model for oral isoniazid in Tanzanian",
    "adults with newly diagnosed sputum smear-positive pulmonary tuberculosis",
    "with or without HIV (Denti 2015). Absorption is a Savic transit-compartment",
    "chain (mean transit time 0.924 h, 2.73 transit compartments) whose rate",
    "constant also serves as the absorption rate constant (ka = ktr).",
    "Clearance is bimodal in NAT2 acetylator status (26.1 L/h rapid or",
    "intermediate, 15.5 L/h slow). Clearances and volumes are allometrically",
    "scaled on fat-free mass (exponents 0.75 / 1, reference 43 kg). Random",
    "effects are between-subject variability on clearance and two-occasion",
    "between-occasion variability on bioavailability and mean transit time;",
    "residual error is combined proportional plus additive."
  )
  reference <- paste(
    "Denti P, Jeremiah K, Chigutsa E, Faurholt-Jepsen D, PrayGod G, Range N,",
    "Castel S, Wiesner L, Hagen CM, Christiansen M, Changalucha J,",
    "McIlleron H, Friis H, Andersen AB. Pharmacokinetics of Isoniazid,",
    "Pyrazinamide, and Ethambutol in Newly Diagnosed Pulmonary TB Patients in",
    "Tanzania. PLoS One. 2015;10(10):e0141002.",
    "doi:10.1371/journal.pone.0141002.",
    sep = " "
  )
  vignette <- "Denti_2015_first_line_tb_drugs"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(
      analyte = "isoniazid",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "isoniazid",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "isoniazid",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    FFM = list(
      description = "Fat-free mass (kg), the allometric size descriptor for CL, Vc, Q and Vp",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Fat-free mass fitted better than total body weight (Results).",
        "Typical values refer to the cohort-median fat-free mass of 43 kg",
        "(Table 3 footnote a). The paper does not state the fat-free-mass",
        "formula; the Janmahasatian (2005) formula, used throughout this",
        "group's tuberculosis models, is assumed when deriving it from sex,",
        "weight and height."
      ),
      source_name = "FFM"
    ),
    NAT2_SLOW = list(
      description = "NAT2 slow-acetylator indicator: 1 = slow, 0 = intermediate or rapid",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (intermediate or rapid acetylator); each group has its own typical clearance",
      notes = paste(
        "Acetylator phenotype inferred from six NAT2 SNPs with NAT2PRED",
        "(Methods). Cohort: 48 slow, 48 intermediate, 2 rapid, 2 unknown",
        "(Table 2). The two subjects of unknown status were assigned by a",
        "mixture model during estimation; that device is not part of this",
        "model."
      ),
      source_name = "NAT2"
    ),
    OCC = list(
      description = "PK occasion: 1 = the visit one week after starting treatment, 2 = the visit two months after starting treatment",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Selects the between-occasion etas on bioavailability and mean",
        "transit time. Any other value switches the between-occasion",
        "variability off."
      ),
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    HIV_POS = list(
      description = "HIV co-infection indicator (1 = HIV-positive)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (HIV-negative)",
      notes = "Tested on clearance and bioavailability; no significant effect (Results). Nutritional supplementation (the randomised intervention) was likewise tested and not retained."
    ),
    AGE = list(
      description = "Age (years)",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (Methods covariate list); not retained."
    ),
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened (Methods covariate list); not retained."
    ),
    CD4_ABS = list(
      description = "CD4+ lymphocyte count",
      units = "cells/uL",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (Methods covariate list); not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 100L,
    n_studies = 1L,
    n_observations = 574L,
    age_range = "15 years or older; median 35 years (IQR 29-40)",
    weight_range = "median 51.9 kg (IQR 48.3-57.3)",
    ffm_range = "median 43 kg (Table 3 footnote a)",
    sex_female_pct = 42,
    race_ethnicity = "Not reported; participants enrolled in Mwanza, Tanzania",
    disease_state = paste(
      "Newly diagnosed sputum smear-positive pulmonary tuberculosis; 50% HIV",
      "co-infected and not on antiretroviral therapy; median BMI 18.8 kg/m^2"
    ),
    dose_range = paste(
      "Fixed-dose combination tablets (isoniazid 75 mg, rifampicin 150 mg,",
      "pyrazinamide 400 mg, ethambutol 275 mg) once daily: 3 tablets up to",
      "50 kg, 4 tablets above 50 kg (225 or 300 mg isoniazid)."
    ),
    regions = "Tanzania (Mwanza)",
    notes = paste(
      "Open-label randomised trial of nutritional supplementation",
      "(ISRCTN 16552219). Samples at 2, 4 and 6 h post-dose after an",
      "overnight fast, at one week and two months after starting treatment:",
      "192 isoniazid PK profiles, 3 of 574 concentrations BLQ. NAT2: 48 slow,",
      "48 intermediate, 2 rapid, 2 unknown."
    )
  )

  ini({
    # Structural values: Denti 2015 Table 3. Allometric typical values refer
    # to the cohort-median fat-free mass of 43 kg (Table 3 footnote a).
    lcl_nonslow <- log(26.1)
    label("Oral clearance in NAT2 rapid or intermediate acetylators at FFM 43 kg (L/h)") # Table 3 'Clearance for rapid/intermediate NAT2 acetylators' = 26.1 (90% CI 23.6-29.5)
    lcl_slow <- log(15.5)
    label("Oral clearance in NAT2 slow acetylators at FFM 43 kg (L/h)") # Table 3 'Clearance for slow NAT2 acetylators' = 15.5 (90% CI 14.3-16.7)
    lvc <- log(48.2)
    label("Central volume of distribution at FFM 43 kg (L)") # Table 3 'Central volume of distribution - Vc' = 48.2 (90% CI 18.7-56.4)
    lq <- log(16.1)
    label("Intercompartmental clearance at FFM 43 kg (L/h)") # Table 3 'Inter-compartmental clearance Q' = 16.1 (90% CI 7.5-61.6)
    lvp <- log(16.5)
    label("Peripheral volume of distribution at FFM 43 kg (L)") # Table 3 'Peripheral volume Vp' = 16.5 (90% CI 12.4-45.4)
    lmtt <- log(0.924)
    label("Absorption mean transit time (h)") # Table 3 'Mean transit time MTT' = 0.924 (90% CI 0.78-1.33)
    lntr <- log(2.73)
    label("Number of absorption transit compartments (unitless)") # Table 3 'Number of transit compartment NN' = 2.73 (90% CI 1.15-5.49)
    lfdepot <- fixed(log(1))
    label("Oral bioavailability (fraction)") # Table 3 'Bioavailability F' = 1 FIXED

    # Allometric exponents: Methods cite Anderson and Holford for the
    # allometric scaling of all clearances and volumes; no exponent is
    # reported as estimated, so the theoretical values are fixed.
    cov_ffm_cl <- fixed(0.75)
    label("Allometric exponent of fat-free mass on CL and Q (unitless)") # Methods 'Allometric scaling ... as advocated by Anderson and Holford'
    cov_ffm_vc <- fixed(1)
    label("Allometric exponent of fat-free mass on Vc and Vp (unitless)") # Methods 'Allometric scaling ... as advocated by Anderson and Holford'

    # Table 3 reports 'approximate %CV' of log-normal etas; following this
    # group's convention (the percentage is the omega standard deviation on
    # the log scale), each variance is (CV/100)^2.
    etalcl ~ 0.094249 # Table 3 'Between subject variability of clearance' = 30.7% (shrinkage 6%); 0.307^2
    etaiov_mtt_1 ~ 0.139876 # Table 3 'Between occasion variability of mean transit time' = 37.4% (shrinkage 29%); 0.374^2
    etaiov_mtt_2 ~ fixed(0.139876) # second occasion shares the occasion-1 variance (NONMEM BLOCK(1) SAME)
    etaiov_fdepot_1 ~ 0.016384 # Table 3 'Between occasion variability of bioavailability' = 12.8% (shrinkage 79%); 0.128^2
    etaiov_fdepot_2 ~ fixed(0.016384) # second occasion shares the occasion-1 variance (NONMEM BLOCK(1) SAME)

    propSd <- 0.133
    label("Proportional residual error (fraction)") # Table 3 'Proportional error (%)' = 13.3 (90% CI 11.7-14.4)
    addSd <- fixed(0.0224)
    label("Additive residual error (mg/L)") # Table 3 'Additive error (mg/L)' = 0.0224 FIXED; 20% of the 0.112 mg/L LLOQ (Methods)
  })
  model({
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_mtt <- oc1 * etaiov_mtt_1 + oc2 * etaiov_mtt_2
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2

    lcl_typ <- NAT2_SLOW * lcl_slow + (1 - NAT2_SLOW) * lcl_nonslow
    cl <- exp(lcl_typ + etalcl) * (FFM / 43)^cov_ffm_cl
    vc <- exp(lvc) * (FFM / 43)^cov_ffm_vc
    q <- exp(lq) * (FFM / 43)^cov_ffm_cl
    vp <- exp(lvp) * (FFM / 43)^cov_ffm_vc
    mtt <- exp(lmtt + iov_mtt)
    ntr <- exp(lntr)
    fdepot <- exp(lfdepot + iov_fdepot)

    # Savic transit chain with KTR = (NN + 1) / MTT; the absorption rate
    # constant is not estimated separately (ka = ktr, Results).
    ktr <- (ntr + 1) / mtt
    ka <- ktr
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Savic closed-form input into the absorption compartment for the most
    # recent dose, written on the log scale so a non-integer NN needs only
    # lgamma(). The whole dose enters through this density, hence f(depot) = 0.
    tdos <- tad(depot)
    trin <- 0
    if (tdos > 0) {
      trin <- exp(log(fdepot * podo(depot)) + log(ktr) + ntr * log(ktr * tdos) -
        ktr * tdos - lgamma(ntr + 1))
    }

    d/dt(depot) <- trin - ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    f(depot) <- 0

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
