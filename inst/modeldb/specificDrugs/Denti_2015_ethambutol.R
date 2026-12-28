Denti_2015_ethambutol <- function() {
  description <- paste(
    "Two-compartment population PK model for oral ethambutol in Tanzanian",
    "adults with newly diagnosed sputum smear-positive pulmonary tuberculosis",
    "with or without HIV (Denti 2015). Absorption is a Savic transit-compartment",
    "chain (mean transit time 2.54 h, 11.1 transit compartments) whose rate",
    "constant also serves as the absorption rate constant (ka = ktr).",
    "Clearance (40.7 L/h) falls by 1.41% per year of age from a 35-year",
    "reference. Clearances and volumes are allometrically scaled on total",
    "body weight (exponents 0.75 / 1, reference 52 kg); Q and Vp were",
    "estimated with weakly informative priors. Random effects are",
    "between-subject variability on bioavailability and two-occasion",
    "between-occasion variability on mean transit time; residual error is",
    "combined proportional plus additive."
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
      analyte = "ethambutol",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "ethambutol",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "ethambutol",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight (kg), the allometric size descriptor for CL, Vc, Q and Vp",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Total body weight was the best size descriptor for all clearances and volumes (Results); typical values refer to the cohort-median weight of 52 kg (Table 5 footnote a).",
      source_name = "WT"
    ),
    AGE = list(
      description = "Age (years)",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Clearance decreases by 1.41% per year of age (Results; Table 5),",
        "centred on the cohort-median age of 35 years (Table 5 footnote b).",
        "The functional form is not printed; a linear relationship",
        "CL * (1 + cov_age_cl * (AGE - 35)) is assumed."
      ),
      source_name = "AGE"
    ),
    OCC = list(
      description = "PK occasion: 1 = the visit one week after starting treatment, 2 = the visit two months after starting treatment",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "Selects the between-occasion eta on mean transit time. Any other value switches the between-occasion variability off.",
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    HIV_POS = list(
      description = "HIV co-infection indicator (1 = HIV-positive)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (HIV-negative)",
      notes = "Tested; no significant effect (Results). Nutritional supplementation (the randomised intervention) and time on treatment were likewise tested and not retained."
    ),
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Tested; no significant effect (Results)."
    ),
    CD4_ABS = list(
      description = "CD4+ lymphocyte count",
      units = "cells/uL",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested; no significant effect (Results)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 98L,
    n_studies = 1L,
    n_observations = 346L,
    age_range = "15 years or older; median 35 years (IQR 29-40)",
    weight_range = "median 51.9 kg (IQR 48.3-57.3)",
    sex_female_pct = 42,
    race_ethnicity = "Not reported; participants enrolled in Mwanza, Tanzania",
    disease_state = paste(
      "Newly diagnosed sputum smear-positive pulmonary tuberculosis; 50% HIV",
      "co-infected and not on antiretroviral therapy; median BMI 18.8 kg/m^2"
    ),
    dose_range = paste(
      "Fixed-dose combination tablets (ethambutol 275 mg, isoniazid 75 mg,",
      "rifampicin 150 mg, pyrazinamide 400 mg) once daily: 3 tablets up to",
      "50 kg, 4 tablets above 50 kg (825 or 1100 mg ethambutol, entered as",
      "the labelled tablet strength)."
    ),
    regions = "Tanzania (Mwanza)",
    notes = paste(
      "Baseline characteristics (Table 2) are for all 100 enrolled patients.",
      "116 ethambutol PK profiles from 98 patients (346 concentrations, none",
      "BLQ); only 18 profiles came from the two-month visit."
    )
  )

  ini({
    # Structural values: Denti 2015 Table 5; typical values refer to the
    # median weight of 52 kg (footnote a) and clearance to the median age of
    # 35 years (footnote b).
    lcl <- log(40.7)
    label("Oral clearance at WT 52 kg and age 35 years (L/h)") # Table 5 'Clearance - CL' = 40.7 (90% CI 35.7-45.2)
    lvc <- log(266)
    label("Central volume of distribution at WT 52 kg (L)") # Table 5 'Central volume of distribution - Vc' = 266 (90% CI 207-326)
    lq <- log(109)
    label("Intercompartmental clearance at WT 52 kg (L/h)") # Table 5 'Inter-compartmental clearance - Q' = 109 (90% CI 82-136); estimated with a Gaussian prior centred on 64.4 L/h, 50% uncertainty (footnote c)
    lvp <- log(687)
    label("Peripheral volume of distribution at WT 52 kg (L)") # Table 5 'Peripheral volume of distribution - Vp' = 687 (90% CI 493-850); estimated with a Gaussian prior centred on 420.7 L, 50% uncertainty (footnote c)
    lmtt <- log(2.54)
    label("Absorption mean transit time (h)") # Table 5 'Absorption mean transit time MTT' = 2.54 (90% CI 2.32-2.78)
    lntr <- log(11.1)
    label("Number of absorption transit compartments (unitless)") # Table 5 'Number of absorption transit compartments NN' = 11.1 (90% CI 6.0-30.2)
    lfdepot <- fixed(log(1))
    label("Oral bioavailability (fraction)") # Table 5 'Bioavailability F' = 1 FIXED
    cov_age_cl <- -0.0141
    label("Linear fractional change in clearance per year of age from 35 years (1/year)") # Table 5 'Effect of age on Clearance (% change per year)' = -1.41 (90% CI -1.76 to -1.09)

    # Allometric exponents: Anderson and Holford theoretical values (Methods);
    # no exponent is reported as estimated.
    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of total body weight on CL and Q (unitless)") # Methods 'Allometric scaling ... as advocated by Anderson and Holford'
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of total body weight on Vc and Vp (unitless)") # Methods 'Allometric scaling ... as advocated by Anderson and Holford'

    # Approximate %CV read as the omega standard deviation on the log scale;
    # each variance is (CV/100)^2.
    etalfdepot ~ 0.046225 # Table 5 'Between-subject variability in bioavailability' = 21.5% (shrinkage 14%); 0.215^2
    etaiov_mtt_1 ~ 0.068121 # Table 5 'Between-occasion variability in mean transit time' = 26.1% (shrinkage 14%); 0.261^2
    etaiov_mtt_2 ~ fixed(0.068121) # second occasion shares the occasion-1 variance (NONMEM BLOCK(1) SAME)

    propSd <- 0.225
    label("Proportional residual error (fraction)") # Table 5 'Proportional error (%)' = 22.5 (90% CI 19.1-24.5)
    addSd <- fixed(0.0162)
    label("Additive residual error (mg/L)") # Table 5 'Additive error (mg/L)' = 0.0162 FIXED; 20% of the 0.081 mg/L LLOQ (Methods)
  })
  model({
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_mtt <- oc1 * etaiov_mtt_1 + oc2 * etaiov_mtt_2

    cl <- exp(lcl) * (WT / 52)^cov_wt_cl * (1 + cov_age_cl * (AGE - 35))
    vc <- exp(lvc) * (WT / 52)^cov_wt_vc
    q <- exp(lq) * (WT / 52)^cov_wt_cl
    vp <- exp(lvp) * (WT / 52)^cov_wt_vc
    mtt <- exp(lmtt + iov_mtt)
    ntr <- exp(lntr)
    fdepot <- exp(lfdepot + etalfdepot)

    # Savic transit chain with KTR = (NN + 1) / MTT; ka = ktr (Results).
    ktr <- (ntr + 1) / mtt
    ka <- ktr
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Savic closed-form input for the most recent dose; the whole dose enters
    # through this density, hence f(depot) = 0.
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
