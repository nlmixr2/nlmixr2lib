Huang_2023_vrc01 <- function() {
  description <- "Two-compartment population PK model for VRC01 (HIV-1 broadly neutralizing IgG1 monoclonal antibody) after repeated IV infusion in HIV-uninfected adults (men and transgender persons who have sex with men) in the AMP trial HVTN 704/HPTN 085, with a time-varying effect of oral tenofovir disoproxil fumarate-emtricitabine pre-exposure prophylaxis on clearance (Huang 2023)"
  reference <- paste(
    "Huang Y, Zhang L, Karuna S, Andrew P, Juraska M, Weiner JA, Angier H,",
    "Morgan E, Azzam Y, Swann E, Edupuganti S, Mgodi NM, Ackerman ME,",
    "Donnell D, Gama L, Anderson PL, Koup RA, Hural J, Cohen MS, Corey L,",
    "McElrath MJ, Gilbert PB, Lemos MP.",
    "Adults on pre-exposure prophylaxis (tenofovir-emtricitabine)",
    "have faster clearance of anti-HIV monoclonal antibody VRC01.",
    "Nat Commun. 2023;14:7813. doi:10.1038/s41467-023-43399-5.",
    sep = " "
  )
  vignette <- "Huang_2023_vrc01"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "vrc01", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "vrc01", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    CONMED_TENOFOVIR_DISOPROXIL = list(
      description = "Time-varying indicator of current oral pre-exposure prophylaxis with emtricitabine/tenofovir disoproxil fumarate (FTC/TDF)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "1 = PrEP use at this visit, 0 = no PrEP use. Huang 2023 Methods",
        "('Population pharmacokinetics (PopPK) modeling') defines the",
        "time-varying PrEP use indicator at each infusion and mid-infusion",
        "visit as 'yes' when the dried-blood-spot tenofovir-diphosphate",
        "concentration was detectable AND the participant self-reported PrEP",
        "use, and 'no' otherwise. DBS was sampled at infusion visits only;",
        "mid-infusion visits carried the last value forward. Hold the value",
        "of each visit until the next visit (last observation carried forward)."
      ),
      source_name = "PrEP (time-varying PrEP status)"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Used only to compute the mg/kg dose. A body-weight effect on Ln(CL)",
        "(0.01, RSE 42.66%) appears only in the sensitivity model of",
        "Supplementary Table 7, not in the final time-varying PrEP model",
        "(Supplementary Table 6) packaged here."
      ),
      source_name = "Weight"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 48L,
    n_studies = 1L,
    age_range = "19-50 years",
    age_median = "31 years (non-PrEP users); 27 years (PrEP users)",
    weight_range = "55.7-130.2 kg",
    weight_median = "75.2 kg (non-PrEP users); 80.8 kg (PrEP users)",
    sex_female_pct = 2.1,
    race_ethnicity = c(Black = 27.1, Other = 72.9),
    disease_state = "HIV-1-uninfected adults (cisgender men and transgender persons who have sex with men) at risk of HIV-1 acquisition; 24 oral FTC/TDF PrEP users and 24 non-PrEP users",
    dose_range = "10 or 30 mg/kg VRC01 IV every 8 weeks, up to 10 infusions (24 participants per dose level)",
    regions = "United States (US sites of HVTN 704/HPTN 085, NCT02716675)",
    notes = paste(
      "Baseline characteristics from Huang 2023 Table 1 (one participant",
      "assigned female sex at birth). 94% of participants received all 10",
      "infusions (Supplementary Table 2). VRC01 serum concentrations by",
      "ELISA about every 4 weeks, plus Day 61 (5 days after the 2nd infusion)",
      "and Week 88 (16 weeks after the 10th infusion); LLOQ 1.0 ug/mL, values",
      "below it set to 0.5 ug/mL. Fitted with SAEM in Monolix 2019R1."
    )
  )

  ini({
    # Final time-varying PrEP popPK model: Huang 2023 Supplementary Table 6
    # (Supplementary Fig. 7 calls it 'the final time-dependent PrEP popPK model').
    # Typical values are for a visit without PrEP (CONMED_TENOFOVIR_DISOPROXIL = 0).
    lcl <- log(0.52); label("Clearance from the central compartment without PrEP (L/day)") # Suppl. Table 6 'CL (L/day)' 0.52 (0.49, 0.56), RSE 3.45%
    lvc <- log(4.81); label("Central volume of distribution (L)") # Suppl. Table 6 'Vc (L)' 4.81 (4.75, 4.86), RSE 0.58%
    lq <- log(0.56); label("Intercompartmental clearance (L/day)") # Suppl. Table 6 'Q (L/day)' 0.56 (0.56, 0.57), RSE 0.43%
    lvp <- log(4.94); label("Peripheral volume of distribution (L)") # Suppl. Table 6 'Vp (L)' 4.94 (4.57, 5.31), RSE 3.82%

    # Monolix categorical covariate on the log scale:
    # log(CL) = log(CLpop) + beta * PrEP, i.e. CL is exp(0.02) = 1.02-fold higher
    # at visits with PrEP (Results: '1.02 (95% CI: 1.02, 1.03) fold higher').
    cov_conmed_tenofovir_disoproxil_cl <- 0.02; label("PrEP (FTC/TDF) effect on log(CL) (unitless)") # Suppl. Table 6 'PrEP effect on Ln(CL) (PrEP vs. non-PrEP)' 0.02 (0.02, 0.03), RSE 12.90%

    # Monolix reports omega as the SD of the log-normal random effect; the
    # variance is omega^2. IIV on CL and Vp only (Methods).
    etalcl ~ 0.0576 # Suppl. Table 6 'SD, clearance' 0.24 -> 0.24^2
    etalvp ~ 0.0576 # Suppl. Table 6 'SD, peripheral volume' 0.24 -> 0.24^2

    # Monolix proportional error model y = f + b * f * e.
    propSd <- 0.24; label("Proportional residual error (fraction)") # Suppl. Table 6 'Proportional error' 0.24 (0.23, 0.26), RSE 2.40%
  })
  model({
    cl <- exp(lcl + etalcl + cov_conmed_tenofovir_disoproxil_cl * CONMED_TENOFOVIR_DISOPROXIL)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg, volume in L -> mg/L = ug/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
