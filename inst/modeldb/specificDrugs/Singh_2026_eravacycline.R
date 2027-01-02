Singh_2026_eravacycline <- function() {
  description <- paste(
    "Three-compartment intravenous population PK model for eravacycline used as",
    "the ADAPT 5 Monte Carlo prior for virtual adults with Mycobacterium",
    "abscessus pulmonary disease (Singh 2026). Typical values are those of the",
    "Ji 2025 healthy-volunteer model (see Ji_2025_eravacycline) without its",
    "weight scaling; Singh 2026 added 40% between-subject variability on the",
    "two intercompartmental clearances and the second peripheral volume. The",
    "epithelial lining fluid (ELF) concentration is 8.26 times the total plasma",
    "concentration, the scaling that reproduces the paper's Figure 3 profiles",
    "and target-attainment results. No residual error (simulation-only prior).",
    "The companion models Singh_2026_eravacycline_hfs and",
    "Singh_2026_eravacycline_static carry the hollow-fiber and static",
    "exposure-response fits that define the AUC0-24/MIC target."
  )
  reference <- paste(
    "Singh S, Shrivastava A, Boorgula GD, Long MC, Robbins B, Gumbo T, Srivastava S.",
    "Eravacycline pharmacokinetics/pharmacodynamics in the hollow fiber system",
    "model of Mycobacterium abscessus lung disease.",
    "Microbiol Spectr. 2026;14(1):e03432-25. doi:10.1128/spectrum.03432-25.",
    "PMID 41369235. PMCID PMC12772275. PK prior from Table 4 (values of",
    "Ji 2025, doi:10.1128/aac.01065-24)."
  )
  vignette <- "Singh_2026_eravacycline"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "eravacycline", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "eravacycline", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "eravacycline", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Singh 2026 doses in mg/kg (0.5-4 mg/kg once or twice daily) but",
        "Table 4 carries the Ji 2025 typical values with no weight",
        "relationship, so the parameters are those of the Ji 2025 reference",
        "weight (81.4 kg) applied to every virtual patient. The weight used",
        "to convert mg/kg to mg is not stated; 70 kg reproduces Figure 3C-E",
        "(see the vignette)."
      ),
      source_name = "mg/kg dosing (Methods, 'MCEs for in silico dose finding')"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 10000L,
    n_studies = NA_integer_,
    disease_state = "Mycobacterium abscessus pulmonary disease (virtual patients)",
    dose_range = "Intravenous eravacycline 0.5, 1, 2, 3 and 4 mg/kg once or twice daily, dosed for over a week to steady state",
    regions = "Virtual population",
    notes = paste(
      "Not a fitted cohort. Singh 2026 entered the eravacycline population PK",
      "estimates and lung-penetration ratio of Ji 2025 (its reference 18; a",
      "healthy-volunteer plasma and bronchoalveolar-lavage study) into the",
      "subroutine PRIOR of ADAPT 5 and simulated 10,000 virtual patients per",
      "regimen, assuming linear PK. Table 4 compares the input values with",
      "the estimates recovered from the simulated population."
    )
  )

  ini({
    # Singh 2026 Table 4, 'Published by Ji et al. (18), used in the domain of
    # input'. These equal Ji 2025 Table 1 typical values.
    lcl <- log(16.3)
    label("Clearance CL (L/h)") # Table 4, 'Clearance in L/h' = 16.3 (IIV 13.6%)
    lvc <- log(3.88)
    label("Central volume of distribution Vc (L)") # Table 4, 'Central volume in L' = 3.88 (IIV 116%)
    lq <- log(33.9)
    label("Intercompartmental clearance to peripheral1 Q (L/h)") # Table 4, 'Intercompartmental clearance (first compartment) in L/h' = 33.9 (IIV 40%)
    lvp <- log(39)
    label("First peripheral volume of distribution Vp (L)") # Table 4, 'Peripheral volume one in L' = 39 (IIV 55%)
    lq2 <- log(23.5)
    label("Intercompartmental clearance to peripheral2 Q2 (L/h)") # Table 4, 'Intercompartmental clearance (second compartment) in L/h' = 23.5 (IIV 40%)
    lvp2 <- log(122)
    label("Second peripheral volume of distribution Vp2 (L)") # Table 4, 'Peripheral volume two in L' = 122 (IIV 40%)

    # ELF penetration: Table 4 'ELF-to-plasma ratio' = 8.26 (no IIV). Applied
    # to the TOTAL plasma concentration, which reproduces Figure 3A-E; see the
    # vignette Assumptions and deviations.
    lratio_elf_plasma <- log(8.26)
    label("ELF to total plasma concentration ratio (unitless)") # Table 4, 'ELF-to-plasma ratio' = 8.26

    # Between-subject variability. Table 4 prints percentages; they are read
    # as log-normal CVs, omega^2 = log(1 + CV^2).
    etalcl ~ 0.01832703 # Table 4, CL IIV 13.6%: log(1 + 0.136^2)
    etalvc ~ 0.8525412 # Table 4, Vc IIV 116%: log(1 + 1.16^2)
    etalq ~ 0.1484200 # Table 4, Q IIV 40%: log(1 + 0.40^2)
    etalvp ~ 0.2642855 # Table 4, Vp IIV 55%: log(1 + 0.55^2)
    etalq2 ~ 0.1484200 # Table 4, Q2 IIV 40%: log(1 + 0.40^2)
    etalvp2 ~ 0.1484200 # Table 4, Vp2 IIV 40%: log(1 + 0.40^2)

    # The Monte Carlo experiments simulate true concentrations; no residual
    # error is reported for the prior.
    propSd <- fixed(0)
    label("Proportional residual SD, plasma; 0; not reported (fraction)") # Singh 2026 reports no residual error for the Monte Carlo prior
    propSd_Celf <- fixed(0)
    label("Proportional residual SD, ELF; 0; not reported (fraction)") # Singh 2026 reports no residual error for the Monte Carlo prior
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)
    q2 <- exp(lq2 + etalq2)
    vp2 <- exp(lvp2 + etalvp2)
    ratio_elf_plasma <- exp(lratio_elf_plasma)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1 - k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # Total plasma concentration (mg/L)
    Cc <- central / vc
    # ELF concentration (mg/L), direct proportional link to total plasma
    Celf <- ratio_elf_plasma * Cc

    Cc ~ prop(propSd)
    Celf ~ prop(propSd_Celf)
  })
}
