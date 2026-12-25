Tsamandouras_2017_phenacetin <- function() {
  description <- paste(
    "In vitro (human hepatocyte liver microphysiological system).",
    "One-compartment metabolic-depletion model for phenacetin in a perfused",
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
    concentration = "uM (phenacetin concentration in the culture medium)"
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
      analyte = "phenacetin",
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
      "Supernatant (medium) samples for phenacetin taken at 0, 1, 4, 6 and 24 h postdose.",
      "Fit with NONMEM 7.3 (FOCE-I). This file encodes the individual-donor",
      "model (interdonor + interwell variability); the pooled-hepatocytes fit",
      "(interwell variability only; CLint(u) = 9.67 uL/min/10^6 cell) is",
      "reported in the vignette for comparison. Phenacetin is the only compound whose interwell variability marginally exceeded its interdonor variability."
    )
  )

  ini({
    # Individual-donor model, Tsamandouras 2017 Table 1 (phenacetin column),
    # eqs. 1-3. CLint(u) is the typical unbound intrinsic clearance; its
    # log-normal variability has two nested levels (interdonor and interwell,
    # eq. 2) and the residual is additive on the log scale (eq. 3). Variances
    # are back-calculated from the tabulated CV% via the paper's own
    # definition CV% = sqrt(exp(variance) - 1) * 100 (Table 1 footnote),
    # i.e. variance = log((CV/100)^2 + 1).
    lclint <- log(8.91); label("Typical unbound intrinsic clearance CLint(u) (uL/min/10^6 cell)") # Table 1 individual-donor phenacetin CLint(u) = 8.91 (RSE 12.7%)
    fu <- fixed(0.98); label("Fraction unbound in the culture medium, fu_med (unitless)") # Results 'Drug Binding': phenacetin fu in media = 0.98 (1% CV), measured by equilibrium dialysis

    etalclint ~ 0.056457 # Table 1 phenacetin IDV = 24.1% CV (RSE 80.4%); interdonor (subject-level); variance = log(1 + 0.241^2)
    etalclintiw ~ 0.065901 | OCC # Table 1 phenacetin IWV = 26.1% CV (RSE 65.2%); interwell (occasion-level, NONMEM SAME); variance = log(1 + 0.261^2)
    expSd <- 0.141292; label("Log-scale additive residual SD (unitless)") # Table 1 phenacetin RV = 14.2% CV (RSE 69.8%); SD = sqrt(log(1 + 0.142^2))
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
