Agyeman_2022_covid19_tcl_neant <- function() {
  description <- paste(
    "Target-cell-limited (TCL) viral dynamic model of SARS-CoV-2",
    "upper-respiratory viral load, fitted by Agyeman et al. (2022) to dataset",
    "B: 321 hospitalised COVID-19 patients (563 nasopharyngeal samples within",
    "14 days of symptom onset) of the French COVID cohort analysed by Neant et",
    "al. (2021).",
    "Three ODE states: uninfected target cells 'target' (T, cells/mL) are",
    "infected by free virus at rate beta and become productively infected",
    "cells 'infected' (I, cells/mL) that die at rate delta and produce free",
    "virus 'virus' (V, copies/mL) at rate rho; free virus is cleared at rate",
    "c. Time is days since INFECTION (T(0) = 1e8 cells/mL, I(0) = 0,",
    "V(0) = 1 copies/mL); symptom onset occurs at the fixed incubation period",
    "tinc = 1 day, so an observation at s days after symptom onset is",
    "simulated at time s + tinc (output tsymptom = time - tinc). Typical",
    "values only: the paper estimated log-normal IIV on each estimated",
    "parameter and an additive residual error on the natural-log viral load",
    "but did not report their magnitudes, so the etas and residual SD are",
    "carried as fixed(0)."
  )
  reference <- paste(
    "Agyeman AA, You T, Chan PLS, Lonsdale DO, Hadjichrysanthou C, Mahungu T,",
    "Wey EQ, Lowe DM, Lipman MCI, Breuer J, Kloprogge F, Standing JF.",
    "Comparative assessment of viral dynamic models for SARS-CoV-2 for",
    "pharmacodynamic assessment in early treatment trials.",
    "Br J Clin Pharmacol. 2022;88(12):5428-5433. doi:10.1111/bcp.15518"
  )
  vignette <- "Agyeman_2022_covid19_viral_dynamics"

  units <- list(
    time = "day",
    dosing = "no dosing (untreated natural-history viral dynamics)",
    concentration = "copies/mL (observed as log10 copies/mL); cells/mL for target and infected cells"
  )

  covariateData <- list()

  paper_specific_parameters <- c("lk_production_virus")

  compartmentData <- list(
    target = list(
      analyte = "uninfected respiratory epithelial target cells",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    infected = list(
      analyte = "productively infected respiratory epithelial cells",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    virus = list(
      analyte = "SARS-CoV-2 viral RNA (free virus)",
      units = "copies/mL",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 321L,
    n_observations = 563L,
    n_studies = NA_integer_,
    age_range = "Not reported in Agyeman 2022 (see Neant et al. 2021).",
    weight_range = "Not reported.",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not reported.",
    disease_state = "COVID-19 (SARS-CoV-2 infection) requiring hospitalisation in conventional wards or intensive care units; 78 deaths during follow-up.",
    dose_range = "No study drug; patients received routine care including antiviral, antibiotic, antifungal or corticosteroid treatment, which the model does not represent.",
    regions = "France (French COVID cohort).",
    notes = paste(
      "Dataset B of Agyeman 2022 (Section 2.1): nasopharyngeal viral load",
      "data from the prospective French COVID cohort of hospitalised patients",
      "analysed by Neant et al. (Proc Natl Acad Sci U S A 2021;118(8)).",
      "Restricted to 0-14 days after symptom onset. Viral loads below the",
      "limit of detection were censored in the fit. Patient demographics are",
      "given in the Neant 2021 source publication, not in Agyeman 2022."
    )
  )

  ini({
    lkinfect <- log(1.54e-3)
    label("Rate constant for virus infection beta ((copies/mL)^-1*day^-1)") # Table S3, TCL column: beta = 1.54 x 10^-3 (RSE 17.1%)
    lkdeath_infected <- log(0.74)
    label("Death rate of infected cells delta (1/day)") # Table S3, TCL column: delta = 0.74 1/day (RSE 25.3%)
    lk_production_virus <- log(0.29)
    label("Viral production rate rho; copies/mL per infected cell/mL per day (copies/(cell*day))") # Table S3, TCL column: rho = 0.29 copies/ml.day^-1 (RSE 21.4%)
    lkel_virus <- log(0.93)
    label("Viral clearance rate c (1/day)") # Table S3, TCL column: c = 0.93 1/day (RSE 130%)

    ltarget0 <- fixed(log(1e8))
    label("Target cells at infection T(0) (cells/mL)") # Table S3 footnote: T(0) = 1 x 10^8 cells/ml (for TCL)
    lvirus0 <- fixed(log(1))
    label("Free virus at infection V(0) (copies/mL)") # Table S3 footnote: V(0) = 1 copies/ml (for TCL)
    tdelay_symptom_onset <- fixed(1)
    label("Incubation period from infection to symptom onset (day)") # Results and Figure S2: 1 day gave the lowest BIC for TCL with dataset B

    # Section 2.3: log-normal IIV on every estimated parameter; variances not
    # reported in the paper or Supporting Information, so held at zero.
    etalkinfect ~ fixed(0)
    etalkdeath_infected ~ fixed(0)
    etalk_production_virus ~ fixed(0)
    etalkel_virus ~ fixed(0)

    # Section 2.3: additive (normal) residual error on the log-transformed viral
    # load; magnitude not reported, so held at zero.
    addSd <- fixed(0)
    label("Additive residual SD on log10 viral load; not reported (log10 copies/mL)")
  })

  model({
    kinfect <- exp(lkinfect + etalkinfect)
    kdeath_infected <- exp(lkdeath_infected + etalkdeath_infected)
    k_production_virus <- exp(lk_production_virus + etalk_production_virus)
    kel_virus <- exp(lkel_virus + etalkel_virus)
    T0 <- exp(ltarget0)
    V0 <- exp(lvirus0)

    # Equation 3. The printed dI/dt carries a leading minus on beta*T*V; the
    # infection flux is a gain for I (Figure 1C, and Equation 6 reproduces the
    # tabulated R0 only with this sign).
    d/dt(target) <- -kinfect * target * virus
    d/dt(infected) <- kinfect * target * virus - kdeath_infected * infected
    d/dt(virus) <- k_production_virus * infected - kel_virus * virus
    target(0) <- T0
    infected(0) <- 0
    virus(0) <- V0

    tsymptom <- t - tdelay_symptom_onset

    log10_viral_load <- log10(virus)
    log10_viral_load ~ add(addSd)
  })
}
