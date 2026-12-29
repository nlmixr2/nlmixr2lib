Tsamandouras_2017_lidocaine <- function() {
  description <- paste(
    "In vitro (human hepatocyte liver microphysiological system).",
    "One-compartment metabolic-depletion model for lidocaine in a perfused",
    "3D human liver microphysiological system (LiverChip) seeded with primary",
    "cryopreserved hepatocytes (Tsamandouras 2017). Drug added to the medium",
    "at a nominal 1 uM declines monoexponentially as the hepatocytes clear it;",
    "the first-order medium elimination rate constant is",
    "kel = fu_med * CLint(u) * Ncell / V_med, where CLint(u) is the unbound",
    "intrinsic clearance (the estimated quantity), fu_med the measured fraction",
    "unbound in medium, Ncell the per-well cell number and V_med the medium",
    "volume. Clearance carries two nested levels of log-normal random effect:",
    "interdonor variability (IDV, subject-level) and interwell variability",
    "(IWV, occasion-level), plus a log-scale additive residual error.",
    sep = " "
  )
  reference <- paste(
    "Tsamandouras N, Kostrzewski T, Stokes CL, Griffith LG, Hughes DJ,",
    "Cirit M. Quantitative Assessment of Population Variability in Hepatic",
    "Drug Metabolism Using a Perfused Three-Dimensional Human Liver",
    "Microphysiological System. J Pharmacol Exp Ther. 2017;360(1):95-105.",
    "doi:10.1124/jpet.116.237495. PMCID: PMC5193075.",
    sep = " "
  )
  vignette <- "Tsamandouras_2017_liver_mps"
  dosing <- "central"
  units <- list(
    time = "h",
    dosing = "uM (nominal initial substrate concentration, 1 uM, added to the medium)",
    concentration = "uM (lidocaine concentration in the culture medium)"
  )

  covariateData <- list(
    OCC = list(
      description = paste(
        "Integer-valued well (replicate) index used only as the nesting level",
        "for the interwell random effect. Each donor contributed 3 replicate",
        "wells; a distinct OCC value identifies each well within a donor."
      ),
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Consumed by the ini() nesting syntax 'etalclintiw ~ ... | OCC', not",
        "by any model() expression. The donor is the subject (solve id) and",
        "carries the interdonor random effect; the well is the occasion and",
        "carries the interwell random effect (NONMEM SAME option: one shared",
        "interwell variance). rxode2 draws the interwell effect per subject",
        "and occasion only when at least one subject has two or more OCC",
        "levels; give each well a distinct OCC value so every well receives",
        "an independent interwell draw. The parallel in-vitro wells are",
        "statistically an occasion level even though they are physically",
        "independent incubations rather than sequential periods."
      ),
      source_name = "well (replicate) index"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "lidocaine",
      units = "uM",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  population <- list(
    species = paste(
      "in vitro (human primary cryopreserved hepatocytes from 5 donors",
      "cultured in a perfused 3D liver microphysiological system, LiverChip)"
    ),
    n_subjects = 5L,
    age_range = "21-72 years",
    sex_female_pct = 40,
    race_ethnicity = "Caucasian (all 5 donors)",
    disease_state = "in vitro hepatic metabolic-depletion assay",
    dose_range = "Single bolus to a nominal 1 uM in a 1.8 mL medium volume per well",
    notes = paste(
      "Five donor hepatocyte lots (Hu1601, Hu1604, Hu1624, Hu8150, Hu8181),",
      "3 males and 2 females, seeded at 6e5 cells per scaffold (= 0.6 * 10^6",
      "cells per well) into the LiverChip, with 3 replicate wells per donor.",
      "Supernatant (medium) samples for lidocaine taken at 0, 1, 4, 24 and 48 h postdose.",
      "Fit with NONMEM 7.3 (FOCE-I). This file encodes the individual-donor",
      "model (interdonor + interwell variability); the pooled-hepatocytes fit",
      "(interwell variability only; CLint(u) = 4.24 uL/min/10^6 cell) is",
      "reported in the vignette for comparison. Lidocaine is also the subject of the paper's population PBPK in-vitro-to-in-vivo translation (not packaged here; see the vignette)."
    )
  )

  ini({
    # Individual-donor model, Tsamandouras 2017 Table 1 (lidocaine column),
    # eqs. 1-3. CLint(u) is the typical unbound intrinsic clearance; its
    # log-normal variability has two nested levels (interdonor and interwell,
    # eq. 2) and the residual is additive on the log scale (eq. 3). Variances
    # are back-calculated from the tabulated CV% via the paper's own
    # definition CV% = sqrt(exp(variance) - 1) * 100 (Table 1 footnote),
    # i.e. variance = log((CV/100)^2 + 1).
    lclint <- log(4.38); label("Typical unbound intrinsic clearance CLint(u) (uL/min/10^6 cell)") # Table 1 individual-donor lidocaine CLint(u) = 4.38 (RSE 12.9%)
    fu <- fixed(0.88); label("Fraction unbound in the culture medium, fu_med (unitless)") # Results 'Drug Binding': lidocaine fu in media = 0.88 (9% CV), measured by equilibrium dialysis

    etalclint ~ 0.078095 # Table 1 lidocaine IDV = 28.5% CV (RSE 38.1%); interdonor (subject-level); variance = log(1 + 0.285^2)
    etalclintiw ~ 0.012688 | OCC # Table 1 lidocaine IWV = 11.3% CV (RSE 26.5%); interwell (occasion-level, NONMEM SAME); variance = log(1 + 0.113^2)
    expSd <- 0.083852; label("Log-scale additive residual SD (unitless)") # Table 1 lidocaine RV = 8.4% CV (RSE 34%); SD = sqrt(log(1 + 0.084^2))
  })
  model({
    # Unbound intrinsic clearance for this donor/well (uL/min/10^6 cell).
    clint <- exp(lclint + etalclint + etalclintiw)

    # In vitro system constants (Methods; eq. 1). Ncell is the per-well cell
    # number in units of 10^6 cells (6e5 cells/well); V_med is the medium
    # volume. kel converts CLint(u) to a first-order medium elimination rate:
    # mL -> uL via *1000 and min -> h via *60.
    ncell <- 0.6
    vmed <- 1.8
    cl_well <- fu * clint * ncell
    kel <- cl_well / (vmed * 1000) * 60

    # Monoexponential depletion of the medium concentration (eq. 1).
    d/dt(central) <- -kel * central
    Cc <- central
    Cc ~ lnorm(expSd)
  })
}
