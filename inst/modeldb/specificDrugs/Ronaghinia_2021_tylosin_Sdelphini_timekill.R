Ronaghinia_2021_tylosin_Sdelphini_timekill <- function() {
  description <- paste(
    "In vitro (Staphylococcus delphini, mink clinical isolates, static time-kill",
    "in Mueller-Hinton broth). Semi-mechanistic two-state bacterial time-kill model",
    "for tylosin, fitted in Phoenix NLME 8.3 to two wild-type isolates",
    "(16-12727-1 and 16-12403-3, MIC 0.25 mg/L) exposed to 0.25-8 x MIC plus",
    "drug-free controls over 24 h. A growing drug-susceptible state (bact_s)",
    "transfers irreversibly to a resting non-growing, drug-insusceptible state",
    "(bact_r) at kSP = (kgrowth - kdeath) * (S + P) / Bmax; both states die at",
    "kdeath (fixed at 0.17 1/h), and tylosin adds a sigmoid Emax kill rate on the",
    "growing state only. The applied tylosin concentration is the covariate",
    "CONC_TYLOSIN_MGL; in vitro drug degradation (Kel) was fixed at 0. Between-curve",
    "variability is on Bmax only (878% CV). The observation is the natural",
    "logarithm of the total count with an additive (exponential-model) residual SD",
    "of 1.16. Sibling models from the same paper: Ronaghinia_2021_tylosin_mink (PK),",
    "Ronaghinia_2021_tylosin_mink_pkpd (the mink PK driving this model),",
    "Ronaghinia_2021_tylosin_faucmic and Ronaghinia_2021_tylosin_ftmic."
  )
  reference <- paste(
    "Ronaghinia AA, Birch JM, Frandsen HL, Toutain PL, Damborg P, Struve T. (2021).",
    "Evaluating a tylosin dosage regimen for treatment of Staphylococcus delphini",
    "infection in mink (Neovison vison): a pharmacokinetic-pharmacodynamic approach.",
    "Veterinary Research 52:34. doi:10.1186/s13567-021-00906-0. PMCID: PMC7913401.",
    "Model equations: Eqs. 1-4 ('PD modeling of in vitro antimicrobial growth curves')",
    "and Figure 1. Parameter estimates: Table 1.",
    sep = " "
  )
  vignette <- "Ronaghinia_2021_tylosin"

  units <- list(
    time = "h",
    dosing = "none (tylosin enters as the applied concentration CONC_TYLOSIN_MGL)",
    concentration = "natural log CFU/mL (log_cfu observation)"
  )

  # Growing (S) and resting (P) bacterial states of Ronaghinia 2021 Figure 1,
  # named as in the other Nielsen-lineage models (Khan_2015_ciprofloxacin.R,
  # Mi_2022_ceftiofur_semimech.R).
  paper_specific_compartments <- c("bact_s", "bact_r")

  compartmentData <- list(
    bact_s = list(
      analyte = "Staphylococcus delphini, growing drug-susceptible subpopulation (S)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_r = list(
      analyte = "Staphylococcus delphini, resting drug-insusceptible subpopulation (P)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CONC_TYLOSIN_MGL = list(
      description = "Static tylosin concentration applied to the Mueller-Hinton broth of the in vitro time-kill experiment",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The fitted curves (Ronaghinia 2021 Figure 3) are labelled 0.125, 0.25, 0.5, 1, 2 and 4 mg/L",
        "plus a drug-free control (0), and those concentrations reproduce the Figure 3 IPRED slopes",
        "with the Table 1 estimates. The text and Figure 2 describe the same six levels as 0.25-8 x",
        "the MIC of 0.25 mg/L (0.0625-2 mg/L), which does not; supply the Figure 3 values. Held",
        "constant over the 24 h incubation: the in vitro degradation constant kel was fixed at 0",
        "(Table 1).",
        sep = " "
      ),
      source_name = "C(t) (Ronaghinia 2021 Eq. 4)"
    )
  )

  population <- list(
    species = "in vitro (Staphylococcus delphini, mink clinical isolates)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Staphylococcus delphini wild-type clinical isolates 16-12727-1 and 16-12403-3 of mink origin; tylosin MIC 0.25 mg/L for both (CLSI broth microdilution)",
    system = "Static time-kill in 1 mL Mueller-Hinton broth at 37 C with shaking; inoculum about 10^6 CFU/mL (10 uL of a ~10^8 CFU/mL suspension); counts at 0, 1, 2, 4, 8 and 24 h; LLOQ 200 CFU/mL (BQL handled with the M3 method)",
    dose_range = "drug-free control and 0.125, 0.25, 0.5, 1, 2 and 4 mg/L (Figure 3 labels; described in the text as 0.25-8 x MIC)",
    disease_state = "not applicable (in vitro)",
    regions = "Denmark",
    notes = "Each isolate was tested in duplicate at each concentration (the mean count was modelled) and the controls in triplicate. The model-derived MIC and MBC (Eqs. 5-6) are 0.36 and 1.45 mg/L."
  )

  ini({
    lkgrow <- log(0.63)
    label("Bacterial growth rate constant of the susceptible state kgrowth (1/h)") # Table 1: Kgrowthmax = 0.63 1/h (SE 0.017)
    lkdeath <- fixed(log(0.17))
    label("Natural bacterial death rate constant kdeath (1/h)") # Table 1: Kdeath = 0.17 1/h (fixed)
    lbmax <- log(4.8e9)
    label("Maximum total bacterial concentration Bmax (CFU/mL)") # Table 1: Bmax = 4.8 x 10^9 CFU/mL (SE 4.2 x 10^8)
    lemax <- log(0.75)
    label("Maximum tylosin kill rate Emax (1/h)") # Table 1: Emax = 0.75 1/h (SE 0.022)
    lec50 <- log(0.55)
    label("Tylosin concentration producing half the maximum kill rate EC50 (mg/L)") # Table 1: EC50 = 0.55 mg/L (SE 0.026)
    lhill <- log(2.73)
    label("Sigmoidicity coefficient gamma (unitless)") # Table 1: Gamma = 2.73 (SE 0.275)
    # Table 1 also lists an in vitro degradation constant Kel fixed at 0 (no
    # decay over 24 h), so the applied concentration is constant and Kel is
    # not carried.
    linoculum <- fixed(log(1e6))
    label("Nominal starting inoculum, all in the susceptible state (CFU/mL)") # Methods 'In vitro antimicrobial growth': ~10^8 CFU/mL, 10 uL into 1 mL broth = ~10^6 CFU/mL

    # Table 1: IIV Bmax = 878 CV%; Eq. 7 gives omega^2 = log(1 + 8.78^2) = 4.358
    etalbmax ~ 4.358

    addSd <- 1.16
    label("Additive residual SD on the natural-log count (ln CFU/mL)") # Table 1: SD = 1.16 (SE 0.079), exponential residual model
  })

  model({
    kgrow <- exp(lkgrow)
    kdeath <- exp(lkdeath)
    bmax <- exp(lbmax + etalbmax)
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # Static applied concentration (Table 1: Kel fixed at 0)
    conc <- CONC_TYLOSIN_MGL

    # Eq. 4: KDRUG = Emax * C^gamma / (EC50^gamma + C^gamma)
    kdrug <- emax * conc^hill / (ec50^hill + conc^hill)

    # Eq. 2: KSP = (kgrowth - kdeath) / Bmax * (S + P)
    bact_total <- bact_s + bact_r
    ksp <- (kgrow - kdeath) / bmax * bact_total

    # Eq. 1 and Eq. 3
    d/dt(bact_s) <- kgrow * bact_s - (kdeath + kdrug) * bact_s - ksp * bact_s
    d/dt(bact_r) <- ksp * bact_s - kdeath * bact_r
    bact_s(0) <- exp(linoculum)

    # Figure 3: IPRED is the natural log of the bacterial concentration
    log_cfu <- log(bact_total)
    log_cfu ~ add(addSd)
  })
}
