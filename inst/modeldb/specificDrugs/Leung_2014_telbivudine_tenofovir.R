Leung_2014_telbivudine_tenofovir <- function() {
  description <- paste(
    "Biphasic hepatitis B viral-kinetic model of serum HBV DNA during 12 weeks",
    "of telbivudine 600 mg plus tenofovir disoproxil fumarate 300 mg once-daily",
    "combination therapy in treatment-naive, immunotolerant adults with",
    "HBeAg-positive chronic hepatitis B (Leung 2014, combination arm).",
    "Target-cell model of free virions (`virus`) and",
    "productively infected hepatocytes (`infected`) started at the",
    "pre-treatment steady state, with the virion production rate p and the",
    "infection rate beta eliminated by that steady state and the infected-cell",
    "pool scaled to its pre-treatment level. The source equation's target-cell",
    "term (Tg - I) is taken in its constant-target-cell limit because the",
    "baseline infected fraction I0/Tg is not reported. The combination blocks",
    "virion production with efficiency eps and de novo infection with",
    "efficiency eta = 0.5 (fixed), both constant from the start of treatment.",
    "Typical values are the arm medians of the individual least-squares fits",
    "(Table 2) and the arm-mean baseline HBV DNA (Table 1); the source reports",
    "no population variability and no residual-error model."
  )
  reference <- paste(
    "Leung NWY, Herrmann E, Lau GKK, Chan HLY, So TMK, Zeuzem S, Dong Y,",
    "Trylesinski A, Naoumov NV. Early viral kinetics with telbivudine,",
    "tenofovir or combination of both in immunotolerant patients with",
    "hepatitis B e antigen-positive chronic hepatitis B. Infect Dis Ther.",
    "2014;3(2):191-202. doi:10.1007/s40121-014-0039-5"
  )
  vignette <- "Leung_2014_telbivudine_tenofovir"

  units <- list(
    time = "day",
    dosing = "not applicable (the drug effect is a constant efficiency from the start of treatment at time 0)",
    concentration = "HBV DNA copies/mL (virus; log10_viral_load in log10 copies/mL); infected as a fraction of its pre-treatment level"
  )

  covariateData <- list()

  compartmentData <- list(
    infected = list(
      analyte = "productively HBV-infected hepatocytes, relative to the pre-treatment level",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    virus = list(
      analyte = "HBV DNA (free virions)",
      units = "copies/mL",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 16L,
    n_studies = 1L,
    age_mean = "28.9 years (SD 5.6); trial enrolled ages 18-40 years",
    sex_female_pct = 63,
    race_ethnicity = "Asian (Chinese) 100%",
    disease_state = "Treatment-naive, immunotolerant HBeAg-positive chronic hepatitis B with HBV DNA >= 7 log10 copies/mL and ALT <= 1 x ULN; mean baseline HBV DNA 8.89 (SD 0.60) log10 copies/mL and ALT 33.3 (SD 21.2) IU/L.",
    dose_range = "Telbivudine 600 mg plus tenofovir disoproxil fumarate 300 mg, each orally once daily, for 12 weeks.",
    regions = "Hong Kong",
    notes = "Combination arm of a randomised (1:1:1), open-label study (ClinicalTrials.gov NCT00804622) of 46 patients (Leung 2014 Table 1). HBV DNA by COBAS TaqMan on Days 1 (baseline), 2, 4, 6, 8, 11, 15, 22, 29, 43, 57 and 85. Sibling models: Leung_2014_telbivudine and Leung_2014_tenofovir."
  )

  ini({
    lkel_virus <- log(0.88)
    label("Free-virion clearance rate c (1/day)") # Table 2, combination: c median 0.88/day (range 0.51-3.75)
    lkdeath_infected <- log(0.05)
    label("Loss rate of productively infected cells delta (1/day)") # Table 2, combination: delta median 0.05/day (range 0.01-0.10)
    efficacy_production <- 0.995
    label("Efficiency of blocking virion production epsilon (fraction)") # Table 2, combination: epsilon median 99.5% (range 97.6-99.95)
    efficacy_infection <- fixed(0.5)
    label("Efficiency of blocking de novo infection eta (fraction)") # Methods, Viral Kinetics: 'eta = 0.5 was used as in previous analyses'
    lrbase <- log(10^8.89)
    label("Pre-treatment serum HBV DNA V0 (copies/mL)") # Table 1, combination: baseline HBV DNA mean 8.89 (SD 0.60) log10 copies/mL
  })

  model({
    kel_virus <- exp(lkel_virus)
    kdeath_infected <- exp(lkdeath_infected)
    v0 <- exp(lrbase)

    # Leung 2014 Methods: V' = (1 - eps) p I - c V; I' = (1 - eta) beta (Tg - I) V - delta I.
    # The untreated steady state (eps = eta = 0) gives p = c V0 / I0 and
    # beta (Tg - I0) = delta I0 / V0; `infected` is I / I0, and (Tg - I) is
    # held at (Tg - I0), the constant-target-cell limit.
    d/dt(virus) <- (1 - efficacy_production) * kel_virus * v0 * infected - kel_virus * virus
    d/dt(infected) <- (1 - efficacy_infection) * kdeath_infected * virus / v0 - kdeath_infected * infected

    virus(0) <- v0
    infected(0) <- 1

    log10_viral_load <- log10(virus)
  })
}
