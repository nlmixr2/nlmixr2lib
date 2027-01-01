Vitkova_2021_sulfathiazole_mls_rat <- function() {
  description <- paste0(
    "Preclinical (rat, Wistar). Two-compartment linear state-space PK model (GIT depot and whole-blood ",
    "central) for sulfathiazole administered per-orally as a 5% aqueous suspension WITH 0.001% monolaurin ",
    "of sucrose (MLS) tenside (single 50 mg dose to 200 g Wistar rats; Vitkova 2021, Model 6, Equation 15). ",
    "The sibling file Vitkova_2021_sulfathiazole_rat carries the identical structure identified for ",
    "sulfathiazole suspension WITHOUT tenside (Equation 13). Drug leaves the GIT depot (x1, mg) via ",
    "first-order absorption into blood (ka) and competing first-order pre-systemic GIT elimination ",
    "(kfec, paper ke1), and is eliminated from blood (x2, mg) via first-order systemic elimination ",
    "(kel, paper ke2). Adding 0.001% MLS increases ka by 51.34% (from 0.030272 to 0.045815 1/h) and ",
    "approximately doubles absorbed bioavailability. Whole-blood concentration Cc (mg/mL) is derived ",
    "using the paper's fixed total blood volume for a 200 g rat (vc = 12.77 mL, from TBV = 0.06 * BW[g] ",
    "+ 0.77). Because the transfer function G(s) = ka / ((s + ka + ke1)(s + ke2)) is symmetric in ",
    "(ka + ke1) and ke2, Equation 15 yields two parameter triplets that produce identical blood amount ",
    "x2(t) and blood concentration Cc(t) profiles. This file encodes Triplet 2 (ka = 0.045815 1/h, ",
    "ke1 = 0.197097 1/h, ke2 = 1.004856 1/h), which reproduces the paper's Section 3.4.2 0-12 h absorbed ",
    "amount and bioavailability to 7 significant digits (8.919177 mg and 17.83835% vs printed 8.919179 mg ",
    "and 17.83835%; Triplet 1 yields 2.28 mg and 4.56% with no doubling over control). Deterministic ",
    "transfer-function identification on pooled mean blood amounts (n = 6 rats per time point): no IIV ",
    "etas are present and addSd is fixed at 0 for typical-value simulation."
  )
  reference <- paste(
    "Vitkova Z, Tarnik M, Pavlovicova J, Murgas J, Babinec A, Vitko A (2021).",
    "In-Vivo Analysis and Model-Based Prediction of Tensides' Influence on Drug Absorption.",
    "Molecules 26(18):5602. doi:10.3390/molecules26185602. PMID: 34577073. PMCID: PMC8470045.",
    sep = " "
  )
  vignette <- "Vitkova_2021_sulfathiazole_rat"
  dosing <- c("depot")
  paper_specific_parameters <- c(
    "lkel_depot"
  )

  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/mL"
  )

  compartmentData <- list(
    depot = list(analyte = "sulfathiazole", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "sulfathiazole", units = "mg", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species = "rat (Wistar)",
    n_subjects = 36L,
    n_studies = 1L,
    weight_median = "200 g (average body weight; Section 2)",
    disease_state = "Healthy laboratory rats",
    dose_range = "Single 50 mg per-oral dose as a 5% aqueous suspension of sulfathiazole with 0.001% monolaurin of sucrose (MLS) tenside (0.5 mL per 100 g body weight; sibling file is without tenside)",
    co_medication = "Monolaurin of sucrose (MLS, C24H44O12, MW 524.6 g/mol) surfactant at 0.001% (~1.91e-3 mol/L, near approximate CMC at 38 C; Section 4 and Figure 2)",
    design = "Destructive sparse sampling: 36 Wistar rats divided into 6 groups of 6 animals each; one group sampled per hourly time point (1, 2, 3, 4, 5, and 6 h post-dose) under anaesthesia via heparinized syringe with cannula; group-mean profiles fitted",
    assay = "Bratton-Marshall spectrophotometric method at 545 nm for free-amino-group (non-acetylated) sulfathiazole; acetylated fraction (~8% of dose) also assessed in the separate MLS concentration screen (Figure 2)",
    blood_volume = "Total blood volume TBV = 0.06 * BW[g] + 0.77 = 12.77 mL for a 200 g rat (Lee and Blaufox 1985, cited as ref. 5 in Section 2), used to convert blood concentrations to blood drug amounts M [mg] (Table 1)",
    regions = "Slovakia (Faculty of Pharmacy in Bratislava)",
    notes = paste(
      "Section 2, Section 3.4, and Table 1 of Vitkova 2021. Age, sex, and individual body weights were not reported.",
      "Model (6) was identified deterministically from the 6 hourly group-mean blood amounts (Table 1, row M)",
      "without inter-individual variability or residual error estimates."
    )
  )

  ini({
    # =================================================================
    # Structural rate constants -- Vitkova 2021 Section 3.4, Equation (15), Triplet 2
    # =================================================================
    # Identified transfer function (Eq 14): b0 = 0.045815, a0 = 0.244092, a1 = 1.247769.
    # Structural non-identifiability yields two triplets with identical blood x2(t):
    #   Triplet 1: ka = 0.045815, ke1 = 0.959041, ke2 = 0.242913 1/h (F_inf = 4.56%)
    #   Triplet 2: ka = 0.045815, ke1 = 0.197097, ke2 = 1.004856 1/h (F_0-12 = 17.83835%, F_inf = 18.86%)
    # Triplet 2 is encoded because it uniquely reproduces Section 3.4.2 absorbed amount
    # (8.919177 mg vs printed 8.919179 mg; F = 17.83835% vs printed 17.83835%).
    lka <- log(0.045815)
    label("First-order oral absorption rate constant ka from GIT to blood with 0.001% MLS (1/h)") # Vitkova 2021 Section 3.4, Eq (14)-(15): ka = b0 = 0.045815 1/h (+51.34% vs control)
    lkel_depot <- log(0.197097)
    label("First-order pre-systemic GIT elimination rate constant ke1 with 0.001% MLS (1/h)") # Vitkova 2021 Section 3.4, Eq (15), Triplet 2: ke1 = 0.197097 1/h
    lkel <- log(1.004856)
    label("First-order systemic blood elimination rate constant ke2 with 0.001% MLS (1/h)") # Vitkova 2021 Section 3.4, Eq (15), Triplet 2: ke2 = 1.004856 1/h

    # =================================================================
    # Total blood volume conversion constant -- Vitkova 2021 Section 2
    # =================================================================
    lvc <- fixed(log(12.77))
    label("Total blood volume for a 200 g Wistar rat, TBV (mL)") # Vitkova 2021 Section 2: TBV = 0.06 * BW[g] + 0.77 = 12.77 mL (Lee and Blaufox 1985)

    # =================================================================
    # Residual error -- not reported
    # =================================================================
    addSd <- fixed(0)
    label("Additive residual SD on blood sulfathiazole concentration; not reported (mg/mL)") # Not reported in Vitkova 2021; deterministic mean-profile transfer-function fit
  })

  model({
    ka <- exp(lka)
    kel_depot <- exp(lkel_depot)
    kel <- exp(lkel)
    vc <- exp(lvc)

    # Vitkova 2021 Section 3.3-3.4, Equation (6) and Figure 5:
    # depot = x1(t) (drug amount in GIT, mg); central = x2(t) (drug amount in blood, mg)
    d/dt(depot) <- -(ka + kel_depot) * depot
    d/dt(central) <- ka * depot - kel * central

    # Whole-blood concentration (mg/mL) from blood amount central (mg; Table 1 row M)
    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
