Shityakov_2013_nicardipine_shortrange <- function() {
  description <- "Preclinical (rabbit). Illustrative simulation model, not fitted to data: Shityakov 2013 short-range first-order irreversible series GI -> plasma -> metabolite for nicardipine liver biotransformation to its pyridine metabolite, from a single unit initial GI concentration. Refined rate constants default to nicardipine alone; the hydroxypropyl-beta-cyclodextrin and triacetyl-beta-cyclodextrin complexes are reproduced by overriding ka, kel and the initial GI amount (see vignette)."
  reference <- "Shityakov S, Forster C. Pharmacokinetic delivery and metabolizing rate of nicardipine incorporated in hydrophilic and hydrophobic cyclodextrins using two-compartment mathematical model. ScientificWorldJournal. 2013;2013:131358. doi:10.1155/2013/131358"
  vignette <- "Shityakov_2013_nicardipine_cyclodextrin"
  units <- list(
    time = "min",
    dosing = "ng/mL",
    concentration = "ng/mL"
  )
  covariateData <- list()
  compartmentData <- list(
    depot = list(
      analyte = "nicardipine",
      units = "ng/mL",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "nicardipine",
      units = "ng/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    central_metab = list(
      analyte = "nicardipine pyridine metabolite",
      units = "ng/mL",
      specimen = "plasma",
      verified = TRUE
    )
  )
  population <- list(
    species = "rabbit",
    n_subjects = 6L,
    n_studies = 1L,
    disease_state = "healthy",
    dose_range = "Single unit initial GI concentration C_A(0) = 1.0 ng/mL for nicardipine and nicardipine/HPbetaCD; C_A(0) = 1/4.38 ng/mL for nicardipine/TAbetaCD (Shityakov 2013 Results; set via the event table in the vignette). No repeated dosing.",
    notes = "No data were fitted. The refined rate constants k_GI* and k_Plasma* are from Shityakov 2013 Table 2 (k* = k / Fold, Fold = Tmax*Cmax_pre / (Tmax_pre*Cmax)), tuned so the model peak approaches the experimental plasma Cmax of Marques Fernandes et al. 2003. Concentrations are nominal (initial GI concentration = 1 unit). The pyridine metabolite is the N-benzyl-side-chain oxidation product the paper references but does not name with an INN."
  )
  ini({
    lka <- fixed(log(3.18))
    label("GI-to-plasma refined first-order rate constant k_GI* (1/min)") # Shityakov 2013 Table 2, nicardipine k_GI* = 3.18
    lkel <- fixed(log(0.99))
    label("Plasma-to-metabolite refined first-order rate constant k_Plasma* (1/min)") # Shityakov 2013 Table 2, nicardipine k_Plasma* = 0.99
  })
  model({
    ka <- exp(lka)
    kel <- exp(lkel)

    # Shityakov 2013 Eqs (5)-(7): first-order irreversible series A -> B -> C.
    #   Eq (5): dC_A/dt = -k_GI * C_A        (nicardipine in GI; depot)
    #   Eq (6): dC_B/dt =  k_GI * C_A - k_Plasma * C_B  (nicardipine in plasma; central)
    #   Eq (7): C_C = C_A(0) - C_A - C_B      (metabolite, by mass balance)
    # The metabolite C_C is carried here as an accumulating state (d/dt = k_Plasma*C_B),
    # which equals C_A(0) - C_A - C_B exactly by conservation and generalises Eq (7)
    # (printed for C_A(0) = 1) to the C_A(0) = 1/4.38 initial condition used for the
    # TAbetaCD complex. The initial C_A is set by the dosing/event table in the vignette.
    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central
    d / dt(central_metab) <- kel * central

    Cc <- central
  })
}
