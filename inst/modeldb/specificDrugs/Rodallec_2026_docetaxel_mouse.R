Rodallec_2026_docetaxel_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, MDA-MB-231 orthotopic breast xenograft).",
    "Free-drug comparator PD model of docetaxel (plus free trastuzumab) in",
    "tumor-bearing nude mice (Rodallec 2026), the reference arm for the",
    "docetaxel-trastuzumab antibody-nanoconjugate model",
    "Rodallec_2026_docetaxelAnc_mouse. Free-docetaxel exposure is the plasma",
    "amount from a one-compartment model whose elimination rate kc is fixed",
    "to the literature value (Eq. 4); that amount drives the same",
    "reduced-Gompertz tumor-growth model with a Simeoni damaged-cell transit",
    "chain and an exponentially-decaying (acquired-resistance) drug effect as",
    "the ANC model, with the free-drug parameter estimates of Table S3.",
    "Time in days, doses in mg/kg docetaxel into central and tumor volume in",
    "mm^3.",
    sep = " "
  )
  reference <- paste(
    "Rodallec A, Vaghi C, Ciccolini J, Fanciullino R, Benzekry S.",
    "Preclinical Pharmacokinetic-Pharmacodynamic Modeling of Antibody",
    "Nanoconjugates for Breast Cancer Treatment. CPT Pharmacometrics Syst",
    "Pharmacol. 2026. doi:10.1002/psp4.70348. Parameters from Table S3 (free",
    "drugs column); equations 3-4. The plasma docetaxel elimination rate kc",
    "= 2.24 1/day is fixed from the literature (paper reference [21]).",
    "Simeoni damaged-cell chain from Simeoni M, et al. Cancer Res.",
    "2004;64(3):1094-1101. Reduced Gompertz growth from Vaghi C, et al.",
    "PLoS Comput Biol. 2020;16(2):e1007178.",
    sep = " "
  )
  vignette <- "Rodallec_2026_docetaxel_anc"
  units <- list(
    time = "day",
    dosing = "mg/kg",
    concentration = "mg/kg (plasma docetaxel amount); tumor volume in mm^3"
  )
  dosing <- c("central")

  covariateData <- list()

  paper_specific_parameters <- c("gomp_ceiling", "t0adm")

  compartmentData <- list(
    central = list(
      analyte = "docetaxel",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    cycling_cells = list(
      analyte = "proliferating tumor cells x1",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells1 = list(
      analyte = "damaged tumor cells x2",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells2 = list(
      analyte = "damaged tumor cells x3",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells3 = list(
      analyte = "damaged tumor cells x4",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (female BALB/c nude, MDA-MB-231 orthotopic xenograft)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    sex_female_pct = 100,
    age_range = "6 weeks at grafting",
    disease_state = "orthotopic (mammary fat pad) MDA-MB-231 triple-negative breast xenograft (80,000 cells in 60% Matrigel)",
    dose_range = "free docetaxel + free trastuzumab intravenously (retro-orbital) once weekly for 6 weeks; docetaxel 3.3, 5, 5, 5, 5, 3 mg/kg on days 18, 25, 32, 39, 46, 53 (Table S1)",
    regions = "preclinical (Aix Marseille / Inria, France)",
    notes = paste(
      "Free-drug arm used to compare PD against the ANC. Only tumor growth",
      "is modelled; the plasma docetaxel amount is a one-compartment",
      "exposure surrogate (kc fixed from the literature), not fitted to PK",
      "data. Tumor inoculation is day 0; first treatment day 18.",
      "Experimental detail in Rodallec et al. (reference [6] of the paper)."
    )
  )

  ini({
    # One-compartment plasma docetaxel exposure (Eq. 4). kc fixed from the
    # literature (paper reference [21]); no PK data were fitted here.
    lkel <- fixed(log(2.24)); label("Plasma docetaxel elimination rate kc (1/day)") # Eq. 4: kc = 2.24 1/day, fixed from ref [21]

    # Reduced-Gompertz + Simeoni-resistance PD (Rodallec 2026 Table S3,
    # free drugs). Structural parameters lognormal (Eq. 6).
    lkgrow <- log(0.0705); label("Reduced-Gompertz growth rate beta (1/day)") # Table S3 free drugs: beta = 0.0705 (RSE 5.37%)
    ldrug_slope <- log(0.196); label("Linear drug potency e0 on plasma docetaxel amount (1/(day*mg/kg))") # Table S3 free drugs: e0 = 0.196 (RSE 0.726%), no random effect
    lkdecay_drug_effect <- log(1 / 4.71); label("Resistance decay rate 1/lambda of the drug effect (1/day)") # Table S3 free drugs: lambda = 4.71 day (RSE 61%); res = 1 / lambda
    gomp_ceiling <- fixed(10.4); label("Reduced-Gompertz ceiling k = log(K/Vinj) (unitless)") # Results: k = log(2600/0.08) ~ 10.4, fixed
    lrbase_cycling_cells <- fixed(log(0.08)); label("Injected-cell volume Vinj, the proliferating-pool initial volume (mm^3)") # Results: Vinj = 0.08 mm^3, fixed
    ldamage_transit <- fixed(log(0.523)); label("Damaged-cell transit rate constant k1 (1/day)") # Results: k1 = 0.523 1/day, fixed from ref [26]
    t0adm <- fixed(18); label("Day of the first administration t0,adm (day)") # Results: first injection on day 18, fixed

    # Between-animal variability: Monolix omega is the random-effect SD, so
    # the nlmixr2 variance is its square.
    etalkgrow ~ 0.0229^2 # Table S3 free drugs: omega beta = 0.0229 (SD)
    etalkdecay_drug_effect ~ 0.0009^2 # Table S3 free drugs: omega lambda = 0.0009 (SD); same variance on 1/lambda
    etaldamage_transit ~ fixed(0.141^2) # Results: omega k1 = 0.141 (SD), from ref [26]

    propSd_tumor_vol <- 0.282; label("Proportional residual error on tumor volume (fraction)") # Table S3 free drugs: sigma_v = 0.282 (RSE 9.57%)
  })
  model({
    kel <- exp(lkel)
    kgrow <- exp(lkgrow + etalkgrow)
    drugSlope <- exp(ldrug_slope)
    kdecay_drug_effect <- exp(lkdecay_drug_effect + etalkdecay_drug_effect)
    rbase_cycling_cells <- exp(lrbase_cycling_cells)
    damageTransit <- exp(ldamage_transit + etaldamage_transit)

    # One-compartment plasma docetaxel amount in mg/kg (Eq. 4); the dose
    # enters central and the amount is the free-drug exposure.
    d/dt(central) <- -kel * central

    # Reduced-Gompertz growth with a Simeoni damaged-cell transit chain and
    # an exponentially decaying drug effect (Eqs. 3a-3e), driven by the
    # plasma docetaxel amount. The resistance multiplier is active from the
    # first injection; the indicator keeps it at 1 before then, where the
    # plasma amount is 0.
    drugEffect <- drugSlope * exp(-kdecay_drug_effect * (t - t0adm) * (t > t0adm)) * central * cycling_cells
    tumor_vol <- cycling_cells + damaged_cells1 + damaged_cells2 + damaged_cells3
    cycling_cells(0) <- rbase_cycling_cells
    d/dt(cycling_cells) <- kgrow * (gomp_ceiling - log(cycling_cells / rbase_cycling_cells)) * cycling_cells - drugEffect
    d/dt(damaged_cells1) <- drugEffect - damageTransit * damaged_cells1
    d/dt(damaged_cells2) <- damageTransit * (damaged_cells1 - damaged_cells2)
    d/dt(damaged_cells3) <- damageTransit * (damaged_cells2 - damaged_cells3)

    tumor_vol ~ prop(propSd_tumor_vol)
  })
}
