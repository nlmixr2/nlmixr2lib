Khosravan_2016_sunitinib <- function() {
  description <- "Two-compartment population PK model with first-order absorption and lag time for oral sunitinib (parent drug) in adults with advanced renal cell carcinoma (RCC) or gastrointestinal stromal tumor (GIST), with age, Asian race, female sex and GIST tumor type on apparent clearance and body weight, female sex and GIST tumor type on apparent central volume (Khosravan 2016). The active metabolite SU12662 was fitted as a separate model (see Khosravan_2016_sunitinib_su12662)."
  reference <- paste(
    "Khosravan R, Motzer RJ, Fumagalli E, Rini BI.",
    "Population Pharmacokinetic/Pharmacodynamic Modeling of Sunitinib by Dosing",
    "Schedule in Patients with Advanced Renal Cell Carcinoma or Gastrointestinal",
    "Stromal Tumor.",
    "Clin Pharmacokinet. 2016;55(10):1251-1269.",
    "doi:10.1007/s40262-016-0404-5.",
    sep = " "
  )
  vignette <- "Khosravan_2016_sunitinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear effect on CL/F centered at 58 years: CL/F x (1 - 0.00702 x (AGE - 58)) (Eq. 1).",
      source_name = "AGE"
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator (1 = Asian, 0 = non-Asian)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Asian)",
      notes = "Paper indicator RAC (1 = Asian, 0 = otherwise; ESM 1 Section 1.1). CL/F x (1 - 0.152 x RAC) (Eq. 1).",
      source_name = "RAC"
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Paper indicator SEX (1 = female, 0 = male; ESM 1 Section 1.1). CL/F x (1 - 0.193 x SEX) (Eq. 1) and Vc/F x (1 - 0.213 x SEX) (Eq. 2).",
      source_name = "SEX"
    ),
    TUMTP_GIST = list(
      description = "Gastrointestinal stromal tumor (GIST) indicator (1 = GIST, 0 = RCC)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (RCC)",
      notes = "Paper indicator TUMR (1 = GIST, 0 = RCC; ESM 1 Section 1.1). CL/F x (1 + 0.293 x TUMR) (Eq. 1) and Vc/F x (1 + 0.420 x TUMR) (Eq. 2).",
      source_name = "TUMR"
    ),
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Paper covariate BWT; reference 77.4 kg in Eq. 2. Power effect on Vc/F: (BWT / 77.4)^0.281 (Eq. 2).",
      source_name = "BWT"
    )
  )

  covariatesDataExcluded <- list(
    ECOG_GE1 = list(
      description = "Baseline ECOG performance status >= 1 indicator (1 = ECOG PS >= 1, 0 = ECOG PS 0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECOG PS 0)",
      notes = "Screened on CL/F by forward selection (alpha = 0.01) and backward elimination (alpha = 0.001) (ESM 1 Section 1.1); not retained in the final sunitinib PK model.",
      source_name = "BEC"
    ),
    CRCL = list(
      description = "Baseline creatinine clearance",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL/F (ESM 1 Section 1.1); not retained in the final sunitinib PK model.",
      source_name = "BCrCl"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "sunitinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "sunitinib", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "sunitinib", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 647L,
    n_studies = 10L,
    age_range = "23-84 years (mean 57.6, SD 11.2, median 58)",
    weight_range = "39.1-154 kg (mean 77.4, SD 19.3, median 77.2; n = 641)",
    bsa_range = "1.24-2.6 m^2 (mean 1.87, SD 0.255, median 1.87; n = 629)",
    sex_female_pct = 34.2,
    race_ethnicity = c(White = 73.0, Black = 3.2, Asian = 15.9, Hispanic = 4.5, Unknown = 3.4),
    disease_state = "Adults with advanced renal cell carcinoma (RCC; 395 patients, 61.1%; 6 studies) or imatinib-resistant/intolerant gastrointestinal stromal tumor (GIST; 252 patients, 38.9%; 4 studies).",
    dose_range = "Sunitinib 25-75 mg orally once daily (RCC: Schedule 4/2 at 50 mg or CDD at 37.5 mg; GIST: Schedule 4/2 or 2/2 at 25-75 mg, Schedule 2/1 at 50 mg, or CDD at 37.5 mg). Schedules: 4/2 (63.4%), CDD (32.8%), 2/2 (3.1%), 2/1 (0.8%).",
    regions = "Multinational (pooled Pfizer phase I-III clinical studies).",
    ecog_ps = "0: 45.9% (297), 1: 33.4% (216), 2: 20.4% (132), unknown: 0.3% (2)",
    notes = "Baseline demographics from Khosravan 2016 Table 1 (working PK dataset, N = 647 patients with at least one measurable PK sample, representing the 70% training split of 10 pooled phase I-III studies; 30% reserved for external validation)."
  )

  ini({
    # Structural parameters: Khosravan 2016 Table 2, sunitinib final model
    # (typical 58-year-old non-Asian male RCC patient weighing 77.4 kg)
    lka <- log(0.126); label("Sunitinib absorption rate constant ka (1/h)") # Table 2 sunitinib 'Ka, h-1' = 0.126 (0.106-0.146)
    ltlag <- log(0.527); label("Sunitinib absorption lag time tlag (h)") # Table 2 sunitinib 'tlag, h' = 0.527 (0.508-0.546)
    lcl <- log(34.1); label("Sunitinib apparent clearance CL/F, typical value (L/h)") # Table 2 sunitinib 'CL/F, L/h' = 34.1 (32.7-35.5); Eq. 1
    lvc <- log(2700); label("Sunitinib apparent central volume Vc/F, typical value (L)") # Table 2 sunitinib 'Vc/F, L' = 2700 (2543-2857); Eq. 2
    lvp <- log(774); label("Sunitinib apparent peripheral volume Vp/F (L)") # Table 2 sunitinib 'Vp/F, L' = 774 (713-835)
    lq <- log(0.688); label("Sunitinib apparent intercompartmental clearance Q/F (L/h)") # Table 2 sunitinib 'Q/F, L/h' = 0.688 (0.651-0.725)

    # Covariate effects: Table 2 and Eqs. 1-2
    cov_age_cl <- -0.00702; label("Linear coefficient of (AGE - 58) on sunitinib CL/F (1/year)") # Table 2 'AGE on CL/F' = -0.00702 (-0.00916 to -0.00488); Eq. 1
    cov_race_asian_cl <- -0.152; label("Fractional change in sunitinib CL/F for Asian race (unitless)") # Table 2 'RAC on CL/F' = -0.152 (-0.209 to -0.0954); Eq. 1
    cov_sexf_cl <- -0.193; label("Fractional change in sunitinib CL/F for females (unitless)") # Table 2 'SEX on CL/F' = -0.193 (-0.232 to -0.154); Eq. 1
    cov_tumtp_gist_cl <- 0.293; label("Fractional change in sunitinib CL/F for GIST vs RCC (unitless)") # Table 2 'TUMR on CL/F' = 0.293 (0.230-0.356); Eq. 1
    cov_wt_vc <- 0.281; label("Power exponent of WT/77.4 on sunitinib Vc/F (unitless)") # Table 2 'BWT on Vc/F' = 0.281 (0.128-0.434); Eq. 2
    cov_sexf_vc <- -0.213; label("Fractional change in sunitinib Vc/F for females (unitless)") # Table 2 'SEX on Vc/F' = -0.213 (-0.275 to -0.151); Eq. 2
    cov_tumtp_gist_vc <- 0.420; label("Fractional change in sunitinib Vc/F for GIST vs RCC (unitless)") # Table 2 'TUMR on Vc/F' = 0.420 (0.316-0.524); Eq. 2

    # IIV: Table 2 reports interpatient variability as %CV; omega^2 = log(1 + CV^2)
    etalcl ~ 0.058756 # Table 2 sunitinib interpatient variability 'CL/F' = 24.6% (22.8-26.3%)
    etalvc ~ 0.051548 # Table 2 sunitinib interpatient variability 'Vc/F' = 23.0% (20.4-25.4%)
    etalka ~ 1.3232 # Table 2 sunitinib interpatient variability 'Ka' = 166% (146-183%)

    # Residual error: Table 2 'Residual variability %CV'
    propSd <- 0.417; label("Proportional residual error on sunitinib (fraction)") # Table 2 sunitinib residual variability = 41.7% (41.4-42.0%)
  })

  model({
    # Two-compartment PK with first-order absorption and lag time (Eqs. 1-2)
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag)
    cl <- exp(lcl + etalcl) *
      (1 + cov_age_cl * (AGE - 58)) *
      (1 + cov_race_asian_cl * RACE_ASIAN) *
      (1 + cov_sexf_cl * SEXF) *
      (1 + cov_tumtp_gist_cl * TUMTP_GIST)
    vc <- exp(lvc + etalvc) *
      (WT / 77.4)^cov_wt_vc *
      (1 + cov_sexf_vc * SEXF) *
      (1 + cov_tumtp_gist_vc * TUMTP_GIST)
    vp <- exp(lvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    alag(depot) <- tlag

    # Sunitinib plasma concentration (mg / L * 1000 = ng/mL)
    Cc <- central / vc * 1000

    Cc ~ prop(propSd)
  })
}
