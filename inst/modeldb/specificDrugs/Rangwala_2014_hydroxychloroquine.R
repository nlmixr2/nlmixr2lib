Rangwala_2014_hydroxychloroquine <- function() {
  description <- "Two-compartment population PK model with first-order absorption and no lag time for oral hydroxychloroquine (HCQ) whole-blood concentrations in 35 adults with advanced solid tumors (73% metastatic melanoma) receiving HCQ 200-1200 mg/day with dose-intense temozolomide in a phase I trial (Rangwala 2014). No covariates were retained. Log-normal IIV was estimated on all five structural parameters with a diagonal omega, but the variances were not published and are fixed to zero here, so the model reproduces typical-value predictions only. Additive residual error."
  reference <- paste(
    "Rangwala R, Leone R, Chang YC, Fecher LA, Schuchter LM, Kramer A, Tan KS,",
    "Heitjan DF, Rodgers G, Gallagher M, Piao S, Troxel AB, Evans TL,",
    "DeMichele AM, Nathanson KL, O'Dwyer PJ, Kaiser J, Pontiggia L, Davis LE,",
    "Amaravadi RK. Phase I trial of hydroxychloroquine with dose-intense",
    "temozolomide in patients with advanced solid tumors and melanoma.",
    "Autophagy. 2014;10(8):1369-1379. doi:10.4161/auto.29118.",
    "PMID 24991839. PMCID PMC4203514.",
    sep = " "
  )
  vignette <- "Rangwala_2014_hydroxychloroquine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # What each ODE state holds. The assay is HPLC-MS/MS on whole blood
  # (Methods 'Pharmacokinetic and pharmacodynamic sampling and assays'); the
  # dose is the administered HCQ (sulfate salt) amount in mg.
  compartmentData <- list(
    depot = list(analyte = "hydroxychloroquine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "hydroxychloroquine", units = "mg", specimen = "whole blood", verified = TRUE),
    peripheral1 = list(analyte = "hydroxychloroquine", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened by eta scatter plots and stepwise covariate selection (Methods 'Pharmacokinetics'); not retained ('No covariate interactions were identified that significantly improved the model', Results 'Pharmacokinetics')."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened (Methods 'Pharmacokinetics'); not retained in the final model."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened as a categorical covariate (Methods 'Pharmacokinetics'); not retained in the final model."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 35L,
    n_observations = 127L,
    n_enrolled = 40L,
    age_range = "26-84 years (melanoma subset, median 61; Table S1)",
    sex_female_pct = 31,
    race_ethnicity = "not reported",
    disease_state = "Adults with advanced solid tumors; 73% metastatic melanoma (25 of the 40 enrolled patients had melanoma).",
    dose_range = "Oral HCQ 200 mg once daily, or 400, 800, 1000 or 1200 mg/day in two divided doses about 12 h apart, for a 14-day HCQ run-in, then combined with dose-intense oral temozolomide 150 mg/m^2 daily for 7 of every 14 days.",
    regions = "United States (single institution, University of Pennsylvania Abramson Cancer Center).",
    co_medication = "Temozolomide (dose-intense, 150 mg/m^2 daily 7 days on / 7 days off) after the 2-week HCQ run-in.",
    notes = "127 non-baseline whole-blood HCQ concentrations from 35 patients collected over up to 196 days (pre-dose, 2, 4, 8, 12 weeks and 6 months; Methods). Phoenix NLME 1.2, first-order conditional estimation (Lindstrom-Bates). Demographics are reported only for the 25-patient melanoma subset (Table S1: median age 61, range 26-84 years; 69% male); weight was not reported. HCQ dose reductions were common after 3 months and above 400 mg twice daily."
  )

  ini({
    # Table 4 'Model estimate' column (final Phoenix NLME estimates). The
    # 'CV%' column of Table 4 is bootstrap precision of the estimate, not
    # inter-individual variability (see vignette).
    lka <- log(0.998)
    label("First-order absorption rate constant Ka (1/h)") # Table 4: Ka = 0.998 1/h
    lvc <- log(485.747)
    label("Apparent central volume of distribution Vc/F (L)") # Table 4: Vc/F = 485.747 L
    lvp <- log(1406.52)
    label("Apparent peripheral volume of distribution Vp/F (L)") # Table 4: Vp/F = 1406.52 L
    lcl <- log(9.975)
    label("Apparent oral clearance CL/F (L/h)") # Table 4: Cl/F = 9.975 L/h
    lq <- log(49.043)
    label("Apparent intercompartmental clearance Q/F (L/h)") # Table 4: Q = 49.043 L/h

    # Results 'Pharmacokinetics': each parameter = tv * exp(eta) with a
    # diagonal omega; the omega estimates are not reported anywhere in the
    # paper or supplement, so they are fixed to zero.
    etalka ~ fixed(0) # Results 'Pharmacokinetics': Ka = tvKa * exp(nKa); variance not reported
    etalvc ~ fixed(0) # Results 'Pharmacokinetics': V = tvV * exp(nV)/F; variance not reported
    etalvp ~ fixed(0) # Results 'Pharmacokinetics': V2 = tvV2 * exp(nV2)/F; variance not reported
    etalcl ~ fixed(0) # Results 'Pharmacokinetics': Cl = tvCl * exp(nCl)/F; variance not reported
    etalq ~ fixed(0) # Results 'Pharmacokinetics': Q = tvQ * exp(nQ); variance not reported

    # Results 'Pharmacokinetics': Cobs = C + CEps (additive error).
    addSd <- 413.159
    label("Additive residual error SD (ng/mL)") # Table 4: Stdev = 413.159
  })
  model({
    ka <- exp(lka + etalka)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp)
    cl <- exp(lcl + etalcl)
    q <- exp(lq + etalq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg / L = ug/mL; x 1000 gives ng/mL whole blood.
    Cc <- 1000 * central / vc
    Cc ~ add(addSd)
  })
}
