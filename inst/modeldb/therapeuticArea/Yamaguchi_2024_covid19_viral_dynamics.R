Yamaguchi_2024_covid19_viral_dynamics <- function() {
  description <- paste(
    "QSP (within-host viral dynamics). Target-cell-limited model with an",
    "eclipse phase and an immune-effector compartment, extended to describe",
    "SARS-CoV-2 viral RNA (viral load) and infectious viral titer",
    "simultaneously, fitted by Yamaguchi et al. (2024) to 5212 viral-load and",
    "5216 viral-titer measurements from the 720 placebo patients of the phase",
    "II/III ensitrelvir programme (jRCT2031210350; Omicron-dominant, mostly",
    "vaccinated). Six ODE states: uninfected upper-respiratory-tract target",
    "cells 'target' (T, cells/mL) are infected by infectious virus at rate",
    "beta and enter the eclipse phase 'eclipse' (I1, cells/mL); eclipse cells",
    "convert at rate k to productively infected cells 'infected' (I2) that are",
    "lost at rate delta promoted by the immune effector through a power",
    "function delta*(1 + immune^immpow); infected cells produce only infectious",
    "virus 'virus_inf' (Vi, virus/mL) at rate p; infectious virus loses its",
    "infectivity at rate kia, becoming non-infectious virus 'virus_noninf'",
    "(Vni); both virus species are cleared at the same rate c; the immune",
    "effector 'immune' (F) is stimulated by infected cells and lost at rate dF.",
    "Viral load is log10(Vi + Vni) and viral titer is log10(Vi). Time is days",
    "since infection; the time from infection to symptom onset 'tinf' is",
    "estimated per patient and exposed as a model variable so simulations can",
    "align the solution to a symptom-onset reference. Vaccination status",
    "(SARS_VACCINATED) is the only retained covariate, acting on tinf and on",
    "the immune power exponent immpow. k and dF are fixed to literature values",
    "and T0, I2(0) to assumed initial conditions, as in the paper. The",
    "alternative immune-response structures tested in the paper (Figure S2)",
    "were rejected by BIC (Table S1)."
  )
  reference <- paste(
    "Yamaguchi D, Shimizu R, Kubota R.",
    "Development of a SARS-CoV-2 viral dynamic model for patients with",
    "COVID-19 based on the amount of viral RNA and viral titer.",
    "CPT Pharmacometrics Syst Pharmacol. 2024;13(8):1354-1365.",
    "doi:10.1002/psp4.13164"
  )
  vignette <- "Yamaguchi_2024_covid19_viral_dynamics"

  # target and infected are canonical; eclipse, immune and the two virus
  # species are paper-specific (canonical 'virus' is split here into
  # infectious and non-infectious pools).
  paper_specific_compartments <- c(
    "eclipse",
    "virus_inf",
    "virus_noninf",
    "immune"
  )
  paper_specific_parameters <- c(
    "limmpow",
    "limmpow_vaccinated",
    "lkinactivate_virus",
    "ltime_infection_to_symptom_onset",
    "ltinf_vaccinated"
  )

  paper_specific_etas <- c("etaltime_infection_to_symptom_onset", "etalprod_virus", "etalimmpow")

  units <- list(
    time = "day",
    dosing = "no dosing (placebo cohort; viral dynamics from infection)",
    concentration = paste(
      "cells/mL for target, eclipse and infected cells; virus/mL for the two",
      "virus species (observed as log10 copies/mL for viral load and log10",
      "TCID50/mL for viral titer); arbitrary units for the immune effector"
    )
  )

  covariateData <- list(
    SARS_VACCINATED = list(
      description = paste(
        "SARS-CoV-2 vaccination status: 1 = vaccinated, 0 = unvaccinated.",
        "654 (90.8%) vaccinated, 66 (9.2%) unvaccinated; 98.5% of vaccinated",
        "patients received two or three doses of an mRNA SARS-CoV-2 vaccine",
        "(Table 1). Strictly vaccination history, not baseline antibody",
        "seropositivity: the Discussion notes that prior SARS-CoV-2 infection",
        "history could not be evaluated."
      ),
      units = "(binary)",
      type = "binary",
      source_name = "VAC"
    )
  )

  compartmentData <- list(
    target = list(
      analyte = "uninfected upper-respiratory-tract epithelial target cells",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    eclipse = list(
      analyte = "eclipse-phase (non-productively infected) epithelial cells",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    infected = list(
      analyte = "productively infected epithelial cells",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    virus_inf = list(
      analyte = "infectious SARS-CoV-2 virus (viral titer)",
      units = "virus/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    virus_noninf = list(
      analyte = "non-infectious SARS-CoV-2 virus",
      units = "virus/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    immune = list(
      analyte = "immune effector promoting loss of productively infected cells (latent, unitless level)",
      units = "arbitrary units",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 720L,
    n_observations = 10428L,
    n_studies = 1L,
    age_range = "12.0-69.0 years (median 34.0); only 7 patients (1.0%) over 65 (Table 1).",
    weight_range = "36.7-140.0 kg (median 62.0).",
    sex_female_pct = 45.7,
    race_ethnicity = "Asian 717 (99.6%), Other 3 (0.4%).",
    disease_state = paste(
      "Mild-to-moderate COVID-19 (placebo arms of the phase IIa, IIb and III",
      "parts of the ensitrelvir programme). Variants: 1.5% Delta, 89.0%",
      "Omicron (BA.1 31.3%, BA.2 56.1%). Vaccinated 654 (90.8%),",
      "unvaccinated 66 (9.2%)."
    ),
    dose_range = "No antiviral treatment (placebo).",
    regions = "Japan (61.1%), Vietnam (23.1%), South Korea (6.8%); late 2021 to end 2022.",
    notes = paste(
      "Viral load measured by RT-PCR (log10 copies/mL) and viral titer as",
      "log10 TCID50/mL, both from nasopharyngeal/nasal swabs or saliva; data",
      "below the part-specific LLOQ (22.7% of viral load, 85.8% of viral",
      "titer) were excluded from the fit. At randomization viral load was 7.01",
      "(2.71-8.33) log10 copies/mL and viral titer 2.10 (1.25-5.50) log10",
      "TCID50/mL. Fitted with NONMEM 7.4.4 (SAEM). The authors' NONMEM control",
      "stream and an example dataset are Data S1."
    )
  )

  ini({
    # tinf = time from infection to symptom onset. Table 2: 73 h unvaccinated,
    # 86 h vaccinated (3.04 and 3.58 days in the Discussion); stored in days.
    # The NONMEM code estimates it as a model-event time (MTIME) and reports
    # tinf = 240 h - MTIME; the IIV CV below is the reported tinf IIV.
    ltime_infection_to_symptom_onset <- log(3.0416667)
    label("Time from infection to symptom onset, unvaccinated (day)") # Table 2: t inf_unvaccinated = 73 h
    ltinf_vaccinated <- log(3.5833333)
    label("Time from infection to symptom onset, vaccinated (day)") # Table 2: t inf_vaccinated = 86 h

    lkinfect <- log(1.78e-3)
    label("Infection rate of target cells by infectious virus beta (mL/virion/day)") # Table 2: beta = 1.78 x 10^-3 /day (NONMEM THETA(2)*10^-3)
    lprod_virus <- log(2.89e3)
    label("Production rate of infectious virus per productively infected cell p (virions/cell/day)") # Table 2: p = 2.89 x 10^3 /day (NONMEM THETA(3)*10^4)
    lkdeath_infected <- log(0.0266)
    label("Loss rate of productively infected cells delta (1/day)") # Table 2: delta = 0.0266 /day
    lkinactivate_virus <- log(9.32e4)
    label("In-activation rate of infectious virus kia (1/day)") # Table 2 prints 0.0932 but NONMEM MU_7 = LOG(THETA(7)*10^6) => 0.0932e6 = 9.32e4 /day; see Errata
    lkel_virus <- log(3.92)
    label("Clearance rate of infectious and non-infectious virus c (1/day)") # Table 2: c = 3.92 /day
    limmpow <- log(0.295)
    label("Immune-effect power exponent, unvaccinated (unitless)") # Table 2: theta_unvaccinated = 0.295
    limmpow_vaccinated <- log(0.318)
    label("Immune-effect power exponent, vaccinated (unitless)") # Table 2: theta_vaccinated = 0.318

    lktr_eclipse <- fixed(log(3))
    label("Eclipse-to-productive transition rate k (1/day)") # Table 2: k = 3 /day (fixed)
    lkdeath_effector <- fixed(log(0.4))
    label("Loss rate of the immune effector dF (1/day)") # Table 2: d f = 0.4 /day (fixed)
    ltarget0 <- fixed(log(1.33e5))
    label("Target cells at infection T(0) (cells/mL)") # Methods: T0 = 1.33 x 10^5 cells/mL (fixed)

    # Inter-individual variability, reported as CV% in Table 2 and converted to
    # log-normal variance omega^2 = log(1 + CV^2). tinf 19.3%, p 15.9%,
    # theta 9.5%.
    etaltime_infection_to_symptom_onset ~ 0.03657202
    etalprod_virus ~ 0.02496672
    etalimmpow ~ 0.008984518

    addSd_viral_load <- 0.676
    label("Additive residual SD on log10 viral load (log10 copies/mL)") # Table 2: viral load RUV = 0.676
    addSd_viral_titer <- 0.902
    label("Additive residual SD on log10 viral titer (log10 TCID50/mL)") # Table 2: viral titer RUV = 0.902
  })

  model({
    # Vaccination selects between the unvaccinated and vaccinated typical values
    # of tinf and the immune power exponent (NONMEM $PK IF(VAC.EQ.1) switches).
    time_infection_to_symptom_onset <- exp(
      ltime_infection_to_symptom_onset * (1 - SARS_VACCINATED) + ltinf_vaccinated * SARS_VACCINATED +
        etaltime_infection_to_symptom_onset
    )
    immpow <- exp(
      limmpow * (1 - SARS_VACCINATED) + limmpow_vaccinated * SARS_VACCINATED +
        etalimmpow
    )

    kinfect <- exp(lkinfect)
    prod_virus <- exp(lprod_virus + etalprod_virus)
    kdeath_infected <- exp(lkdeath_infected)
    kinactivate_virus <- exp(lkinactivate_virus)
    kel_virus <- exp(lkel_virus)
    ktr_eclipse <- exp(lktr_eclipse)
    dF <- exp(lkdeath_effector)
    T0 <- exp(ltarget0)

    # Equations 1-6 (per day). The immune-effector production term keeps the
    # coefficient 1/h that the NONMEM code (DADT(9) = LOCK*PINC - DF*IMMU)
    # applies to I2 while dividing every other rate by 24, i.e. 24/day here;
    # all other rate constants are the per-day Table 2 values directly. See
    # the vignette Assumptions and deviations.
    d/dt(target) <- -kinfect * virus_inf * target
    d/dt(eclipse) <- kinfect * virus_inf * target - ktr_eclipse * eclipse
    d/dt(infected) <- ktr_eclipse * eclipse - kdeath_infected * (1 + immune^immpow) * infected
    d/dt(virus_inf) <- prod_virus * infected - kinactivate_virus * virus_inf - kel_virus * virus_inf
    d/dt(virus_noninf) <- kinactivate_virus * virus_inf - kel_virus * virus_noninf
    d/dt(immune) <- 24 * infected - dF * immune

    # Methods: at infection T = T0, I1 = 0, I2 = 1/30 cells/mL, Vi = Vni = 0.
    target(0) <- T0
    eclipse(0) <- 0
    infected(0) <- 1 / 30
    virus_inf(0) <- 0
    virus_noninf(0) <- 0
    immune(0) <- 0

    # Eq. 7-8: viral load is log10(Vi + Vni), viral titer is log10(Vi). The
    # 1e-10 guard mirrors the NONMEM DEL constant for log10(0) at t = 0.
    viral_load <- log10(virus_inf + virus_noninf + 1e-10)
    viral_titer <- log10(virus_inf + 1e-10)
    viral_load ~ add(addSd_viral_load)
    viral_titer ~ add(addSd_viral_titer)
  })
}
