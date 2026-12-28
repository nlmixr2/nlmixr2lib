Darlow_2022_flomoxef <- function() {
  description <- paste(
    "Two-compartment IV population PK model of flomoxef in Japanese neonates and young",
    "infants (Darlow 2022), fitted with Pmetrics NPAG to individual concentration-time",
    "profiles collated from ten published 1991-1993 Japanese clinical studies. Clearance",
    "scales with body weight as (WT/70)^(0.75 + B) and with postnatal age as",
    "(PNA_days + 1)^A; central volume scales linearly with weight. Typical values are the",
    "weighted means of the non-parametric joint density (Table 2). Inter-individual",
    "variability on ClStd, VStd, KCP and KPC is a log-normal approximation built from the",
    "reported SD/mean; the exponents A and B are carried as typical values only. The",
    "residual (assay-error) model is not reported. Valid for neonates only: the total",
    "weight exponent of about 1.4 does not extrapolate to older or heavier patients.",
    sep = " "
  )
  reference <- paste(
    "Darlow CA, Hope W.",
    "Flomoxef for neonates: extending options for treatment of neonatal sepsis caused by",
    "ESBL-producing Enterobacterales.",
    "J Antimicrob Chemother. 2022;77(3):711-718.",
    "doi:10.1093/jac/dkab468. PMID: 34969066. PMCID: PMC8864998.",
    "Correction: J Antimicrob Chemother. 2022;77(7):2049. doi:10.1093/jac/dkac153.",
    "PMID: 35640879. PMCID: PMC9244209 (the exponents A and B were switched in the",
    "originally printed Table 2; the corrected values are used).",
    sep = " "
  )
  vignette <- "Darlow_2022_flomoxef"

  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "flomoxef", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "flomoxef", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight at the time of administration",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Methods Eqns 1-3: clearance scales with (WT/70)^(0.75 + B) and central volume with",
        "(WT/70). The 70 kg standard is the paper's adult normalisation, far outside the",
        "1.1-5 kg modelled range (Table S3: median 2.9 kg, range 1.112-5 kg, n = 137). For",
        "31 of the 40 infants aged <= 3 days without a recorded current weight, the birth",
        "weight was used as the current weight."
      ),
      source_name = "Weight"
    ),
    PNA = list(
      description = "Postnatal age",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The paper uses postnatal age in DAYS as (Age + 1)^A, with the +1 day added to avoid",
        "zero values and no reference normalisation (Methods Eqn 2). The canonical PNA column",
        "is in months, so model() recovers days with PNA * 30.4375. Table S3: median 7 days,",
        "range 0-138 days."
      ),
      source_name = "Age"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 137L,
    n_studies = 10L,
    age_range = "Postnatal age 0-138 days (Table S3)",
    age_median = "7 days",
    weight_range = "1.112-5 kg",
    weight_median = "2.9 kg",
    gestational_age = "Median 38 weeks, range 25-43 weeks (available for 77/146)",
    birth_weight = "Median 2702.5 g, range 800-4100 g (available for 82/146)",
    sex_female_pct = 41.2,
    race_ethnicity = c(Japanese = 100),
    disease_state = paste(
      "Neonates and young infants (< 6 months) treated with flomoxef for suspected or",
      "confirmed bacterial infection or prophylaxis in Japanese clinical studies."
    ),
    dose_range = paste(
      "Flomoxef IV, 9.82-40 mg/kg per dose (median 20 mg/kg) in the pharmacokinetic",
      "cohort; schedules q6-12h."
    ),
    regions = "Japan (Kobe, Asahikawa, Meitetsu, Kurume, Mie, Nagasaki, Yamato, Keio, Tokyo, Juntendo)",
    n_observations = paste(
      "Serial flomoxef serum concentrations extracted from the published individual-level",
      "tables of ten studies (Table S1); microbiological assay, LLOQ 0.2 mg/L, no value below",
      "it."
    ),
    notes = paste(
      "146 infants had individual PK data; the 137 with both age and body weight were",
      "modelled. Sex recorded for 102 (60 male : 42 female). Pmetrics NPAG non-parametric",
      "fit; covariates added stepwise (Methods Eqns 1-3)."
    )
  )

  ini({
    # Pmetrics NPAG final-model estimates, Darlow 2022 Table 2 as corrected
    # by the erratum doi:10.1093/jac/dkac153, which swaps A and B back (columns
    # 'Median (95% credibility interval)', 'Mean', 'SD'). The paper does not
    # say which column is the typical value. The weighted MEANS are used: a
    # typical-value solve at the cohort median covariates traces the observed
    # median of the Figure S1 pcVPC more closely with the means than with the
    # medians, and a re-simulation of the paper's own Figure 2 PTA curves
    # agrees better with the means, as does the authors' Monte Carlo figure in
    # their reply to correspondence (doi:10.1093/jac/dkac072; all shown in the
    # vignette).
    lcl <- log(23.759); label("Clearance ClStd at WT = 70 kg and (PNA_days + 1) = 1 (L/h)") # Table 2 ClStd mean 23.759 (median 24.059, 95% CrI 21.667-30.842, SD 10.483)
    lvc <- log(22.499); label("Central volume VStd at WT = 70 kg (L)") # Table 2 VStd mean 22.499 (median 19.595, 95% CrI 18.23-21.585, SD 13.361)
    lk12 <- log(5.890); label("Central to peripheral rate constant KCP (1/h)") # Table 2 KCP mean 5.890 (median 2.770, 95% CrI 1.709-4.696, SD 6.516)
    lk21 <- log(11.443); label("Peripheral to central rate constant KPC (1/h)") # Table 2 KPC mean 11.443 (median 7.007, 95% CrI 2.438-13.201, SD 10.764)
    cov_pna_cl <- 0.400; label("Exponent A of (PNA_days + 1) on clearance (unitless)") # Erratum Table 2 A mean 0.400 (median 0.350, 95% CrI 0.299-0.458, SD 0.233)
    cov_wt_cl <- 0.75 + 0.693; label("Allometric exponent 0.75 + B of (WT/70) on clearance (unitless)") # Methods: 0.75 fixed; Erratum Table 2 B mean 0.693 (median 0.744, 95% CrI 0.695-0.790, SD 0.260)

    # Inter-individual variability. NPAG estimates a discrete joint density,
    # not an omega; Table 2 gives the SD of each parameter's marginal.
    # ClStd, VStd, KCP and KPC are carried as log-normal etas with
    # CV = SD/mean and omega^2 = log(1 + CV^2). No correlations are reported,
    # so the etas are independent.
    #
    # Table 2 also gives marginal SDs for the exponents A (0.233) and B
    # (0.260). They are NOT encoded as etas: with WT/70 near 0.04, an
    # independent eta on B alone adds a log-scale clearance variance of about
    # 0.6, so the simulated terminal half-life spread (97.5th percentile about
    # 45 h) is far outside the observed Table S3 range (0.68-6.6 h) and the
    # Figure 2 PTA re-simulation misses by about 10 percentage points. In the
    # NPAG joint density these exponents must co-vary with ClStd, which the
    # paper does not report.
    etalcl ~ log(1 + (10.483 / 23.759)^2) # Table 2 ClStd SD 10.483 / mean 23.759 (CV 44.1%)
    etalvc ~ log(1 + (13.361 / 22.499)^2) # Table 2 VStd SD 13.361 / mean 22.499 (CV 59.4%)
    etalk12 ~ log(1 + (6.516 / 5.890)^2) # Table 2 KCP SD 6.516 / mean 5.890 (CV 110.6%)
    etalk21 ~ log(1 + (10.764 / 11.443)^2) # Table 2 KPC SD 10.764 / mean 11.443 (CV 94.1%)

    # Residual error. Pmetrics weights each observation by an assay-error
    # polynomial SD = C0 + C1*C scaled by gamma or lambda; neither the
    # polynomial coefficients nor gamma/lambda are reported in the paper or
    # its supplement. Carried as fixed(0) rather than invented.
    addSd <- fixed(0); label("Additive residual SD; not reported in the source (mg/L)")
    propSd <- fixed(0); label("Proportional residual SD; not reported in the source (fraction)")
  })

  model({
    # Postnatal age in days, from the canonical PNA in months.
    pna_days <- PNA * 30.4375

    # Methods Eqn 3 (final model):
    #   Cl = ClStd * (Weight/70)^(0.75 + B) * (Age + 1)^A
    #   V  = VStd  * (Weight/70)
    # 0.75 is the standard allometric exponent the paper fixes (Methods,
    # 'A standard allometric scaling exponent of 0.75 was included'); B is the
    # estimated addition to it, and cov_wt_cl is the whole exponent 0.75 + B.
    # Age is postnatal age in days.
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * (pna_days + 1)^cov_pna_cl
    vc <- exp(lvc + etalvc) * (WT / 70)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)
    kel <- cl / vc

    # Methods structural model: X(1) central, X(2) peripheral, IV input to X(1).
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
