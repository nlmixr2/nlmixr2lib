Denti_2015_pyrazinamide <- function() {
  description <- paste(
    "One-compartment population PK model for oral pyrazinamide in Tanzanian",
    "adults with newly diagnosed sputum smear-positive pulmonary tuberculosis",
    "with or without HIV (Denti 2015). Absorption is a Savic transit-compartment",
    "chain (mean transit time 0.84 h, 2.6 transit compartments) whose rate",
    "constant also serves as the absorption rate constant (ka = ktr).",
    "Clearance (3.32 L/h) is allometrically scaled on total body weight",
    "(exponent 0.75, reference 52 kg) and volume (40.1 L) on fat-free mass",
    "(exponent 1, reference 43 kg); clearance is 16.3% higher after more than",
    "18 days of treatment. Random effects are between-subject variability on",
    "clearance and two-occasion between-occasion variability on clearance,",
    "bioavailability and mean transit time; residual error is combined",
    "proportional plus additive."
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
      analyte = "pyrazinamide",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "pyrazinamide",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight (kg), the allometric size descriptor for clearance",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Total body weight was the best size descriptor for clearance (Results); typical clearance refers to the cohort-median weight of 52 kg (Table 4 footnote a).",
      source_name = "WT"
    ),
    FFM = list(
      description = "Fat-free mass (kg), the allometric size descriptor for volume of distribution",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Fat-free mass was the better size descriptor for volume (Results);",
        "typical volume refers to the cohort-median fat-free mass of 43 kg",
        "(Table 4 footnote a). The paper does not state the fat-free-mass",
        "formula; the Janmahasatian (2005) formula is assumed."
      ),
      source_name = "FFM"
    ),
    T_FIRSTDOSE = list(
      description = "Time since the first dose of tuberculosis treatment (h)",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Clearance is 16.3% higher on records more than 18 days (432 h) into",
        "treatment (Results; Table 4 footnote b). The cut-off separates the",
        "two-month visit, plus two first-visit late-comers sampled on days 19",
        "and 26, from the one-week visit. For a course starting at time 0,",
        "T_FIRSTDOSE equals time."
      ),
      source_name = "time on TB treatment"
    ),
    OCC = list(
      description = "PK occasion: 1 = the visit one week after starting treatment, 2 = the visit two months after starting treatment",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Selects the between-occasion etas on clearance, bioavailability and",
        "mean transit time. Any other value switches the between-occasion",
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
      notes = "Tested; no significant effect (Results). Nutritional supplementation (the randomised intervention) and weight-adjusted dose were likewise tested and not retained."
    ),
    AGE = list(
      description = "Age (years)",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested; no significant effect (Results)."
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
    ffm_range = "median 43 kg (Table 4 footnote a)",
    sex_female_pct = 42,
    race_ethnicity = "Not reported; participants enrolled in Mwanza, Tanzania",
    disease_state = paste(
      "Newly diagnosed sputum smear-positive pulmonary tuberculosis; 50% HIV",
      "co-infected and not on antiretroviral therapy; median BMI 18.8 kg/m^2"
    ),
    dose_range = paste(
      "Fixed-dose combination tablets (pyrazinamide 400 mg, isoniazid 75 mg,",
      "rifampicin 150 mg, ethambutol 275 mg) once daily: 3 tablets up to",
      "50 kg, 4 tablets above 50 kg (1200 or 1600 mg pyrazinamide)."
    ),
    regions = "Tanzania (Mwanza)",
    notes = paste(
      "Baseline characteristics (Table 2) are for all 100 enrolled patients.",
      "116 pyrazinamide PK profiles from 98 patients (346 concentrations, none",
      "BLQ); only 18 profiles came from the two-month visit because most",
      "patients had moved to the continuation phase without pyrazinamide."
    )
  )

  ini({
    # Structural values: Denti 2015 Table 4. Clearance refers to the median
    # weight of 52 kg and volume to the median fat-free mass of 43 kg
    # (Table 4 footnote a).
    lcl <- log(3.32)
    label("Oral clearance in the first 18 days of treatment at WT 52 kg (L/h)") # Table 4 'Clearance - CL' = 3.32 (90% CI 3.10-3.53)
    lvc <- log(40.1)
    label("Volume of distribution at FFM 43 kg (L)") # Table 4 'Volume of distribution - Vd' = 40.1 (90% CI 38.4-42.1)
    lmtt <- log(0.84)
    label("Absorption mean transit time (h)") # Table 4 'Absorption mean transit time MTT' = 0.84 (90% CI 0.42-1.08)
    lntr <- log(2.6)
    label("Number of absorption transit compartments (unitless)") # Table 4 'Number of absorption transit compartments NN' = 2.6 (90% CI 0.2-7.3)
    lfdepot <- fixed(log(1))
    label("Oral bioavailability (fraction)") # Table 4 'Bioavailability F' = 1 FIXED
    cov_t_firstdose_cl <- 0.163
    label("Fractional increase in clearance after more than 18 days of treatment (fraction)") # Table 4 'Clearance change after 2 months of treatment (+%)' = 16.3 (90% CI 2.6-29.2); cut-off 18 days per footnote b

    # Allometric exponents: Anderson and Holford theoretical values (Methods);
    # no exponent is reported as estimated.
    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of total body weight on CL (unitless)") # Methods 'Allometric scaling ... as advocated by Anderson and Holford'
    cov_ffm_vc <- fixed(1)
    label("Allometric exponent of fat-free mass on V (unitless)") # Methods 'Allometric scaling ... as advocated by Anderson and Holford'

    # Approximate %CV read as the omega standard deviation on the log scale;
    # each variance is (CV/100)^2.
    etalcl ~ 0.051076 # Table 4 'Between-subject variability in clearance' = 22.6% (shrinkage 28%); 0.226^2
    etaiov_cl_1 ~ 0.037249 # Table 4 'Between-occasion variability in clearance' = 19.3% (shrinkage 40%); 0.193^2
    etaiov_cl_2 ~ fixed(0.037249) # second occasion shares the occasion-1 variance (NONMEM BLOCK(1) SAME)
    etaiov_mtt_1 ~ 0.219961 # Table 4 'Between-occasion variability in mean transit time' = 46.9% (shrinkage 38%); 0.469^2
    etaiov_mtt_2 ~ fixed(0.219961) # second occasion shares the occasion-1 variance (NONMEM BLOCK(1) SAME)
    etaiov_fdepot_1 ~ 0.010201 # Table 4 'Between-occasion variability in bioavailability' = 10.1% (shrinkage 39%); 0.101^2
    etaiov_fdepot_2 ~ fixed(0.010201) # second occasion shares the occasion-1 variance (NONMEM BLOCK(1) SAME)

    propSd <- 0.072
    label("Proportional residual error (fraction)") # Table 4 'Proportional error (%)' = 7.2 (90% CI 6.0-8.1)
    addSd <- fixed(0.041)
    label("Additive residual error (mg/L)") # Table 4 'Additive error (mg/L)' = 0.041 FIXED; 20% of the 0.203 mg/L LLOQ (Methods)
  })
  model({
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_cl <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2
    iov_mtt <- oc1 * etaiov_mtt_1 + oc2 * etaiov_mtt_2
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2

    # Step increase in clearance beyond 18 days of treatment (Table 4
    # footnote b).
    late_tx <- (T_FIRSTDOSE > 18 * 24)
    cl <- exp(lcl + etalcl + iov_cl) * (WT / 52)^cov_wt_cl *
      (1 + cov_t_firstdose_cl * late_tx)
    vc <- exp(lvc) * (FFM / 43)^cov_ffm_vc
    mtt <- exp(lmtt + iov_mtt)
    ntr <- exp(lntr)
    fdepot <- exp(lfdepot + iov_fdepot)

    # Savic transit chain with KTR = (NN + 1) / MTT; ka = ktr (Results).
    ktr <- (ntr + 1) / mtt
    ka <- ktr
    kel <- cl / vc

    # Savic closed-form input for the most recent dose; the whole dose enters
    # through this density, hence f(depot) = 0.
    tdos <- tad(depot)
    trin <- 0
    if (tdos > 0) {
      trin <- exp(log(fdepot * podo(depot)) + log(ktr) + ntr * log(ktr * tdos) -
        ktr * tdos - lgamma(ntr + 1))
    }

    d/dt(depot) <- trin - ka * depot
    d/dt(central) <- ka * depot - kel * central
    f(depot) <- 0

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
