Naidoo_2025_dolutegravir <- function() {
  description <- paste(
    "One-compartment population PK model for oral dolutegravir (50 mg",
    "film-coated tablet) in South African children weighing 20-35 kg with",
    "HIV and tuberculosis, given twice daily during rifampicin-based",
    "tuberculosis treatment and once daily after it (ORCHID; Naidoo 2025).",
    "First-order absorption (ka 1.34 1/h) after an absorption lag (0.442 h)",
    "and first-order elimination. Apparent clearance (0.584 L/h) and volume",
    "(6.98 L) are allometrically scaled on fat-free mass referenced to",
    "20 kg with fixed exponents 0.75 and 1. Rifampicin coadministration",
    "increases clearance by 99.1%. Between-subject variability on clearance;",
    "between-occasion variability on ka, bioavailability and lag time, the",
    "bioavailability component inflated 2.13-fold for concentrations that",
    "follow a dose taken without observation. Combined proportional (9.12%)",
    "plus additive (0.161 mg/L) residual error."
  )
  reference <- paste(
    "Naidoo A, Waalewijn H, Naidoo K, Letsoalo M, Cromhout G, Sewnarain L,",
    "Mosia NR, Osuala EC, Wiesner L, Wasmann RE, Denti P, Dooley KE,",
    "Archary M (2025). Pharmacokinetics and safety of dolutegravir in",
    "children receiving rifampicin tuberculosis treatment in South Africa",
    "(ORCHID): a prospective cohort study. Lancet HIV 12(4):e273-e282.",
    "doi:10.1016/S2352-3018(24)00312-6"
  )
  vignette <- "Naidoo_2025_dolutegravir"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  dosing <- "depot"

  compartmentData <- list(
    depot = list(
      analyte = "dolutegravir",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "dolutegravir",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    FFM = list(
      description = "Fat-free mass",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric size descriptor on clearance (exponent 0.75, fixed) and",
        "volume (exponent 1, fixed) with a 20 kg reference (Naidoo 2025",
        "Results 'Allometric scaling using fat-free mass improved the model",
        "fit'; appendix p 4 fixed exponents; appendix Supplemental Table 2",
        "footnote b reference fat-free mass 20 kg; Supplemental Figure 5",
        "'typical individual with 20 kg fat-free mass'). The paper does not",
        "state which fat-free-mass equation produced the data column; for",
        "children the University of Cape Town group conventionally uses the",
        "Al-Sallami et al. 2015 age-adjusted form of the Janmahasatian",
        "equation."
      ),
      source_name = "FFM"
    ),
    CONMED_RIFAMPICIN = list(
      description = "Concomitant rifampicin coadministration indicator (1 = on rifampicin-based tuberculosis treatment, 0 = no rifampicin)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no rifampicin; once-daily dolutegravir after tuberculosis treatment)",
      notes = paste(
        "Multiplicative effect on clearance, CL x (1 + 0.991) (Naidoo 2025",
        "Results; appendix Supplemental Table 2). Intensive sampling with",
        "rifampicin was at week 8 of tuberculosis treatment, so the effect",
        "describes chronic, full induction; samples without rifampicin were",
        "drawn at least two weeks after stopping it. Rifampicin was dosed by",
        "South African weight bands (75 mg x 4 dispersible tablets daily at",
        "20-24.9 kg; 150 mg x 2 tablets daily at 25-35 kg; appendix p 2).",
        "No rifampicin effect on bioavailability or absorption rate was",
        "retained (appendix Supplemental Table 1)."
      ),
      source_name = "rifampicin"
    ),
    OCC = list(
      description = "Integer dosing-occasion index (1-5) multiplexing the between-occasion random effects",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Naidoo 2025 appendix p 4: occasions were defined 'to separate",
        "samples from different doses'. The paper does not state the number",
        "of occasions; five are carried, matching the sampling design: the",
        "home dose behind the week-8 pre-dose sample, the observed week-8",
        "dose, the home dose behind the week-24 sparse samples, the home dose",
        "behind the week-32 pre-dose sample and the observed week-32 dose.",
        "Records with OCC outside 1-5 carry no between-occasion deviation.",
        "For simulation, assign OCC per dosing interval, or OCC = 1",
        "throughout to make the occasion deviations act as subject-level",
        "variability."
      ),
      source_name = "OCC"
    ),
    SELFADMIN = list(
      description = "Self-administered (not directly observed) dosing-occasion indicator (1 = concentration follows a dose taken unobserved, 0 = directly observed dose)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (directly observed dose)",
      notes = paste(
        "Variance-model role: multiplies the between-occasion eta of",
        "bioavailability by 2.13 (Naidoo 2025 appendix Supplemental Table 2",
        "'Scaling factor for increased variability of pre-dose",
        "bioavailability (folds)'). Results: 'Samples from unobserved doses,",
        "pre-dose samples from visits 1 and 3, and sparse visit samples, were",
        "allowed larger between-occasion variability in bioavailability'.",
        "Set SELFADMIN = 0 to simulate supervised dosing."
      ),
      source_name = "unobserved dose / pre-dose / sparse visit"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Tested as the alternative allometric size descriptor; fat-free mass",
        "fitted better (dOFV = -5.15) and was retained (Naidoo 2025 Results)."
      )
    ),
    FORM_DOLUTEGRAVIR_CRUSHED = list(
      description = "Crushed dolutegravir tablet indicator",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Effect on bioavailability -16.9% (95% CI -65.5% to 33.1%), not",
        "significant (dOFV = -0.639, four recorded doses with crushed",
        "tablets); not retained (appendix Supplemental Table 1)."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 13L,
    n_studies = 1L,
    n_observations = 212L,
    age_range = "5.9-13 years (median 10)",
    age_median = "10 years",
    weight_range = "20.6-33.3 kg (median 23.8)",
    weight_median = "23.8 kg",
    height_range = "109-136 cm (median 125)",
    sex_female_pct = 46,
    race_ethnicity = "Black 100%",
    disease_state = paste(
      "Children with HIV and tuberculosis (all WHO clinical stage 4) on a",
      "rifampicin-based tuberculosis regimen and dolutegravir-based",
      "antiretroviral therapy."
    ),
    dose_range = paste(
      "Dolutegravir 50 mg film-coated tablet twice daily during and for two",
      "weeks after rifampicin-based tuberculosis treatment, then 50 mg once",
      "daily."
    ),
    regions = "South Africa (Durban, KwaZulu-Natal)",
    notes = paste(
      "ORCHID (NCT04746547), first phase, 20-35 kg weight band, enrolled",
      "August 2021 to August 2023. Intensive sampling (pre-dose, 1, 2, 3, 4,",
      "6 and 12 h) at week 8 on twice-daily dolutegravir with rifampicin and",
      "at week 32 on once-daily dolutegravir without rifampicin; sparse",
      "samples at 11 and 12 h post-dose at week 24. 212 concentrations",
      "analysed (one pre-dose sample below the 0.03 mg/L LLOQ, M6 method);",
      "one participant's week-8 profile was excluded as entirely below the",
      "LLOQ. Baseline characteristics are Naidoo 2025 Table 1."
    )
  )

  ini({
    # Final estimates, Naidoo 2025 appendix Supplemental Table 2, with 95% CIs
    # from sampling importance resampling. Disposition values are for a child
    # with 20 kg fat-free mass not on rifampicin; F is fixed to 1, so CL and
    # V are apparent oral values.
    lcl <- log(0.584)
    label("Apparent clearance CL/F at 20 kg FFM without rifampicin (L/h)") # Supplemental Table 2 clearance 0.584 (0.492-0.724)
    lvc <- log(6.98)
    label("Apparent central volume V/F at 20 kg FFM (L)") # Supplemental Table 2 central distribution volume 6.98 (5.99-7.97)
    lka <- log(1.34)
    label("First-order absorption rate constant (1/h)") # Supplemental Table 2 absorption rate constant 1.34 (0.826-1.46)
    lfdepot <- fixed(log(1))
    label("Relative oral bioavailability (fraction)") # Supplemental Table 2 relative bioavailability 1 fix
    ltlag <- log(0.442)
    label("Absorption lag time (h)") # Supplemental Table 2 absorption lag time 0.442 (0.278-0.580)

    cov_rifampicin_cl <- 0.991
    label("Fractional increase in CL/F with rifampicin (fraction)") # Supplemental Table 2 effect of rifampicin on clearance +99.1% (+73.2% to +120%)

    cov_selfadmin_iov <- 2.13
    label("Multiplier on the between-occasion eta of F after an unobserved dose (unitless)") # Supplemental Table 2 scaling factor for increased variability of pre-dose bioavailability 2.13 (1.70-3.03)

    cov_ffm_cl <- fixed(0.75)
    label("Allometric exponent of fat-free mass on CL/F (unitless)") # appendix p 4 'exponent for clearance fixed to 0.75'
    cov_ffm_vc <- fixed(1)
    label("Allometric exponent of fat-free mass on V/F (unitless)") # appendix p 4 'for volume to 1'

    # Supplemental Table 2 footnote c: %CV = sqrt(omega^2) x 100, so
    # omega^2 = (CV/100)^2.
    etalcl ~ 0.0529 # Supplemental Table 2 BSV clearance 23.0% CV; 0.230^2

    # Between-occasion variability: one shared variance per parameter across
    # the five occasion slots; slots 2-5 repeat slot 1 (NONMEM SAME).
    etaiov_ka_1 ~ 0.724201 # Supplemental Table 2 BOV absorption rate constant 85.1% CV; 0.851^2
    etaiov_ka_2 ~ fixed(0.724201)
    etaiov_ka_3 ~ fixed(0.724201)
    etaiov_ka_4 ~ fixed(0.724201)
    etaiov_ka_5 ~ fixed(0.724201)
    etaiov_fdepot_1 ~ 0.180625 # Supplemental Table 2 BOV bioavailability 42.5% CV; 0.425^2
    etaiov_fdepot_2 ~ fixed(0.180625)
    etaiov_fdepot_3 ~ fixed(0.180625)
    etaiov_fdepot_4 ~ fixed(0.180625)
    etaiov_fdepot_5 ~ fixed(0.180625)
    etaiov_tlag_1 ~ 0.394384 # Supplemental Table 2 BOV absorption lag time 62.8% CV; 0.628^2
    etaiov_tlag_2 ~ fixed(0.394384)
    etaiov_tlag_3 ~ fixed(0.394384)
    etaiov_tlag_4 ~ fixed(0.394384)
    etaiov_tlag_5 ~ fixed(0.394384)

    propSd <- 0.0912
    label("Proportional residual error (fraction)") # Supplemental Table 2 proportional error 9.12% (7.59-10.3)
    addSd <- 0.161
    label("Additive residual error (mg/L)") # Supplemental Table 2 additive error 0.161 (0.0594-0.200)
  })

  model({
    # Occasion multiplexing of the between-occasion etas.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    oc5 <- (OCC == 5)
    iov_ka <- oc1 * etaiov_ka_1 + oc2 * etaiov_ka_2 + oc3 * etaiov_ka_3 +
      oc4 * etaiov_ka_4 + oc5 * etaiov_ka_5
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2 +
      oc3 * etaiov_fdepot_3 + oc4 * etaiov_fdepot_4 + oc5 * etaiov_fdepot_5
    iov_tlag <- oc1 * etaiov_tlag_1 + oc2 * etaiov_tlag_2 + oc3 * etaiov_tlag_3 +
      oc4 * etaiov_tlag_4 + oc5 * etaiov_tlag_5

    # An unobserved dose inflates only the bioavailability occasion eta.
    iov_scale_f <- 1 + (cov_selfadmin_iov - 1) * SELFADMIN

    cl <- exp(lcl + etalcl) * (FFM / 20)^cov_ffm_cl *
      (1 + cov_rifampicin_cl * CONMED_RIFAMPICIN)
    vc <- exp(lvc) * (FFM / 20)^cov_ffm_vc
    ka <- exp(lka + iov_ka)
    tlag <- exp(ltlag + iov_tlag)
    fdepot <- exp(lfdepot + iov_fdepot * iov_scale_f)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    alag(depot) <- tlag
    f(depot) <- fdepot

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
