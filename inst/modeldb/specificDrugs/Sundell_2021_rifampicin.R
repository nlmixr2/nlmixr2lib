Sundell_2021_rifampicin <- function() {
  description <- paste(
    "Joint parent-metabolite population PK model for oral rifampicin and",
    "25-desacetylrifampicin after the first dose of weight-banded",
    "rifampicin-based fixed-dose combination TB therapy in Rwandan adults",
    "coinfected with TB and HIV, with or without concomitant",
    "efavirenz-based ART (Sundell 2021). One-compartment disposition for",
    "each analyte; absorption through one transit compartment with the",
    "absorption rate constant equal to the transit rate (ktr = 2 / MTT).",
    "A fraction Fm (0.71) of rifampicin clearance forms",
    "25-desacetylrifampicin. Clearances and volumes are apparent and",
    "allometrically scaled to 50 kg (exponents fixed at 0.75 and 1).",
    "Efavirenz-based ART raises rifampicin CL/F 2.44-fold and",
    "25-desacetylrifampicin CL 2.09-fold and lowers relative",
    "bioavailability by 42 percent. Inter-individual variability on",
    "rifampicin CL, V, MTT and relative F; combined proportional and",
    "(fixed) additive residual error for each analyte."
  )
  reference <- paste(
    "Sundell J, Bienvenu E, Abelo A, Ashton M. (2021). Effect of efavirenz-based ART on the pharmacokinetics of",
    "rifampicin and its primary metabolite in patients coinfected with TB",
    "and HIV. J Antimicrob Chemother 76(11):2950-2957.",
    "doi:10.1093/jac/dkab258."
  )
  vignette <- "Sundell_2021_rifampicin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "rifampicin", units = "mg", specimen = "plasma", verified = TRUE),
    central_desacetylrif = list(
      analyte = "25-desacetylrifampicin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight, used for a priori allometric scaling of clearances and volumes.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Exponents 0.75 on clearances and 1 on volumes fixed a priori",
        "(Methods, Pharmacokinetic analysis). The reference weight is not",
        "printed; 50 kg is the dataset median weight (Results: 'a typical",
        "individual weighing 50 kg (the median weight in the dataset)'), and",
        "Methods centre continuous covariates on their medians. A 50 kg",
        "reference reproduces the Table 4 typical-individual AUC0-24 values,",
        "a 70 kg reference overpredicts them by about 30 percent (see the",
        "vignette)."
      ),
      source_name = "WT"
    ),
    CONMED_EFV = list(
      description = "Concomitant efavirenz-based ART indicator, 1 = on efavirenz-based ART when TB therapy started (study arm B), 0 = HIV-treatment naive (arm A).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (HIV-treatment naive, no ART)",
      notes = paste(
        "Sundell 2021 Table 3 'Effect of ART on CLRIF' = +1.44, 'Effect of",
        "ART on CLDERIF' = +1.09 and 'Effect of ART on F' = -0.42, entered",
        "as (1 + theta * ART) (Results: oral clearance '2.4-fold higher',",
        "metabolite clearance '2.1-fold increase'). ART was efavirenz,",
        "lamivudine and zidovudine or tenofovir (Table 1 footnote); the",
        "paper attributes the induction to efavirenz. The model describes",
        "the first rifampicin dose (before rifampicin autoinduction)."
      ),
      source_name = "ART (study arm)"
    )
  )

  covariatesDataExcluded <- list(
    SNP_SLCO1B3_RS4149117 = list(
      description = "SLCO1B3 334 T>G genotype (wild-type T/T versus T/G or G/G carriers).",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Results: wild-type carriers had a lower relative bioavailability",
        "(-0.33, dOFV -7.8; missing genotypes assigned to wild type by a",
        "mixture model) but the effect was excluded from the final model for",
        "inadequate statistical significance at the backward-elimination",
        "level of 0.001."
      )
    ),
    SLCO1B1 = list(
      description = "SLCO1B1 genotypes 463 C>A, 388 A>G, 11187 G>A, rs4149032, 521 T>C and 1436 G>C.",
      units = "(categorical)",
      type = "categorical",
      notes = "Screened (Methods; Table 2 frequencies); not retained."
    ),
    AGE = list(
      description = "Age.",
      units = "years",
      type = "continuous",
      notes = "Screened (Methods); not retained."
    ),
    ALT = list(
      description = "Alanine aminotransferase.",
      units = "U/L",
      type = "continuous",
      notes = "Screened (Methods); not retained."
    ),
    AST = list(
      description = "Aspartate aminotransferase.",
      units = "U/L",
      type = "continuous",
      notes = "Screened (Methods); not retained."
    ),
    CREAT = list(
      description = "Serum creatinine.",
      units = "umol/L",
      type = "continuous",
      notes = "Screened (Methods); not retained."
    ),
    CRCL = list(
      description = "Creatinine clearance by Cockcroft-Gault.",
      units = "mL/min",
      type = "continuous",
      notes = "Screened (Methods); not retained."
    ),
    CD4_ABS = list(
      description = "CD4 cell count.",
      units = "cells/mm^3",
      type = "continuous",
      notes = "Screened (Methods); not retained."
    ),
    SEXF = list(
      description = "Sex.",
      units = "(binary)",
      type = "binary",
      notes = "Screened (Methods); not retained."
    ),
    SITE = list(
      description = "Study site (four Rwandan clinics).",
      units = "(categorical)",
      type = "categorical",
      notes = "Screened (Methods); not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 63L,
    n_studies = 1L,
    age_range = "21-57 years (median 40 on ART, 38 ART-naive)",
    weight_range = "30-68 kg (median 48 kg on ART, 50 kg ART-naive; dataset median 50 kg)",
    sex_female_pct = 41.3,
    race_ethnicity = "Rwandan (race not tabulated)",
    disease_state = paste(
      "Adults coinfected with TB (clinical diagnosis, TB-drug naive) and HIV,",
      "either on efavirenz-based ART when TB therapy started (n = 23) or",
      "HIV-treatment naive (n = 40)."
    ),
    dose_range = paste(
      "First dose of rifampicin/isoniazid/pyrazinamide/ethambutol",
      "150/75/400/275 mg fixed-dose combination tablets by weight band",
      "(about 10 mg/kg rifampicin): 300 mg (n = 5), 450 mg (n = 35) or",
      "600 mg (n = 23)."
    ),
    regions = "Rwanda (four clinics).",
    n_observations = "874 rifampicin and 25-desacetylrifampicin plasma concentrations (24 BLQ observations ignored).",
    co_medication = "Efavirenz, lamivudine and zidovudine or tenofovir (on-ART arm); streptomycin in 8 patients.",
    notes = paste(
      "Sundell 2021 Table 1 and Methods. Samples pre-dose and 1, 2, 3, 4, 6",
      "and 8 h after the first rifampicin dose; LC-MS/MS assay; NONMEM 7.4.3,",
      "FOCE-I. 56 of 63 patients genotyped (Table 2)."
    )
  )

  ini({
    # Sundell 2021 Table 3, final model. Typical values for a 50 kg
    # ART-naive patient.
    lcl <- log(5.80)
    label("Apparent rifampicin clearance CL/F at 50 kg, ART-naive (L/h)") # Table 3 'CLRIF (L/h)' = 5.80 (RSE 12.9%)
    lvc <- log(48.0)
    label("Apparent rifampicin volume V/F at 50 kg (L)") # Table 3 'V RIF (L)' = 48.0 (RSE 11.0%)
    lmtt <- log(1.65)
    label("Mean transit time MTT (h)") # Table 3 'MTT (h)' = 1.65 (RSE 18.0%)
    lcl_desacetylrif <- log(29.6)
    label("Apparent 25-desacetylrifampicin clearance at 50 kg, ART-naive (L/h)") # Table 3 'CLDERIF (L/h)' = 29.6 (RSE 15.2%)
    fm_desacetylrif <- 0.71
    label("Fraction of rifampicin clearance forming 25-desacetylrifampicin (fraction)") # Table 3 'F m' = 0.71 (RSE 16.5%)
    lfdepot <- fixed(log(1))
    label("Relative bioavailability, ART-naive reference (fraction)") # Table 3 'Relative F' = 1 fix

    cov_conmed_efv_cl <- 1.44
    label("Fractional change in rifampicin CL/F with efavirenz-based ART (fraction)") # Table 3 'Effect of ART on CLRIF' = +1.44 (RSE 39.6%)
    cov_conmed_efv_cl_desacetylrif <- 1.09
    label("Fractional change in 25-desacetylrifampicin clearance with efavirenz-based ART (fraction)") # Table 3 'Effect of ART on CLDERIF' = +1.09 (RSE 44.3%)
    cov_conmed_efv_fdepot <- -0.42
    label("Fractional change in relative bioavailability with efavirenz-based ART (fraction)") # Table 3 'Effect of ART on F' = -0.42 (RSE 42.7%)

    # Table 3 prints IIV as %CV; variance = log(1 + CV^2) for the
    # exponential random effects of Methods.
    etalcl ~ 0.078623 # Table 3 'CLRIF' IIV = 28.6% (RSE 34.5%); log(1 + 0.286^2)
    etalvc ~ 0.25005 # Table 3 'V RIF' IIV = 53.3% (RSE 41.0%); log(1 + 0.533^2)
    etalmtt ~ 1.080457 # Table 3 'MTT' IIV = 139.5% (RSE 25.5%); log(1 + 1.395^2)
    etalfdepot ~ 0.503487 # Table 3 'Relative F' IIV = 80.9% (RSE 23.1%); log(1 + 0.809^2)

    propSd <- 0.417
    label("Proportional residual error SD, rifampicin (fraction)") # Table 3 'proportional, RIF (%)' = 41.7 (RSE 7.69%)
    addSd <- fixed(0.00082294)
    label("Additive residual error SD, rifampicin (mg/L)") # Table 3 'additive, RIF' = 0.001 umol/L fix; x 822.94 g/mol = 0.00082294 mg/L
    propSd_desacetylrif <- 0.365
    label("Proportional residual error SD, 25-desacetylrifampicin (fraction)") # Table 3 'proportional, DERIF (%)' = 36.5 (RSE 7.83%)
    addSd_desacetylrif <- fixed(0.00078092)
    label("Additive residual error SD, 25-desacetylrifampicin (mg/L)") # Table 3 'additive, DERIF' = 0.001 umol/L fix; x 780.92 g/mol = 0.00078092 mg/L
  })
  model({
    # Molecular weights (g/mol): rifampicin C43H58N4O12 and
    # 25-desacetylrifampicin C41H56N4O11. The source fitted molar
    # concentrations (umol/L); the packaged model carries mass, so the
    # metabolite formation flux is converted by the molecular-weight ratio.
    mw_rif <- 822.94
    mw_desacetylrif <- 780.92

    cl <- exp(lcl + etalcl) * (WT / 50)^0.75 *
      (1 + cov_conmed_efv_cl * CONMED_EFV)
    vc <- exp(lvc + etalvc) * (WT / 50)
    mtt <- exp(lmtt + etalmtt)
    cl_desacetylrif <- exp(lcl_desacetylrif) * (WT / 50)^0.75 *
      (1 + cov_conmed_efv_cl_desacetylrif * CONMED_EFV)
    # Table 3 prints no 25-desacetylrifampicin volume. The metabolite volume
    # is set equal to the individual rifampicin volume; this reproduces the
    # Results NCA AUC0-8 metabolite/parent ratio (0.11 ART-naive) for a
    # typical patient (see the vignette).
    vc_desacetylrif <- vc
    fdepot <- exp(lfdepot + etalfdepot) *
      (1 + cov_conmed_efv_fdepot * CONMED_EFV)

    # One transit compartment with ka equal to the transit rate, so the
    # dose passes two first-order steps at ktr before central and the mean
    # absorption delay is 2 / ktr = MTT.
    ktr <- 2 / mtt
    kel <- cl / vc
    kel_desacetylrif <- cl_desacetylrif / vc_desacetylrif

    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(central) <- ktr * transit1 - kel * central
    d/dt(central_desacetylrif) <- fm_desacetylrif * kel * central * mw_desacetylrif / mw_rif -
      kel_desacetylrif * central_desacetylrif
    f(depot) <- fdepot

    Cc <- central / vc
    Cc_desacetylrif <- central_desacetylrif / vc_desacetylrif

    Cc ~ add(addSd) + prop(propSd)
    Cc_desacetylrif ~ add(addSd_desacetylrif) + prop(propSd_desacetylrif)
  })
}
