Courlet_2021_rosuvastatin_boostedpi <- function() {
  description <- "Population PK model for oral rosuvastatin in adults living with HIV with a boosted-protease-inhibitor effect on the apparent central volume (Courlet 2021, ESM 5). Two-compartment PK with sequential zero-order (fixed duration D1) then first-order absorption, between-subject variability on CL/F and Vc/F, log-scale additive residual error; boosted protease inhibitors lower Vc/F by 65%. The authors used this model, not the covariate-free final PK/PD model, for the drug-drug-interaction simulations of Fig. 4."
  reference <- "Courlet P, Guidi M, Alves Saldanha S, Stader F, Traytel A, Cavassini M, Stoeckle M, Buclin T, Marzolini C, Decosterd LA, Csajka C; Swiss HIV Cohort Study. Pharmacokinetic/Pharmacodynamic Modelling to Describe the Cholesterol Lowering Effect of Rosuvastatin in People Living with HIV. Clin Pharmacokinet. 2021;60(3):379-390. doi:10.1007/s40262-020-00946-3"
  vignette <- "Courlet_2021_rosuvastatin"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- "depot"

  compartmentData <- list(
    depot = list(analyte = "rosuvastatin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "rosuvastatin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "rosuvastatin", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    CONMED_BOOSTED_PROTEASE_INHIBITOR = list(
      description = "Concomitant boosted HIV protease inhibitor (1 = ritonavir- or cobicistat-boosted darunavir or atazanavir; 0 = none)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ARVs devoid of interaction potential with rosuvastatin)",
      notes = "Linear multiplicative effect on Vc/F: (1 - 0.65 * CONMED_BOOSTED_PROTEASE_INHIBITOR), Courlet 2021 ESM 5 footnote 'Vc = 275 x (1 - 0.65 x boosted PIs)'. Table 1 footnote b lists the four regimens counted as boosted PIs; cobicistat-boosted elvitegravir is NOT counted (it is not a protease inhibitor). Ritonavir-boosted darunavir dominates (70 of 154 PK samples).",
      source_name = "boosted PIs"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 65L,
    n_studies = 2L,
    n_observations = 154L,
    age_median = "55 years (IQR 49-64)",
    weight_median = "75 kg (IQR 66-85)",
    sex_female_pct = 12,
    disease_state = "People living with HIV on antiretroviral therapy and taking rosuvastatin for hypercholesterolaemia",
    dose_range = "Rosuvastatin 5-20 mg orally once daily (median 10 mg)",
    regions = "Switzerland (Lausanne and Basel)",
    co_medication = "Boosted protease inhibitors in 77 of 154 PK samples (ritonavir-boosted darunavir 70, cobicistat-boosted darunavir 4, cobicistat-boosted atazanavir 2, ritonavir-boosted atazanavir 1; Table 1); 22 subjects received boosted PIs, 20 of them male (Results)",
    notes = "Same 65-subject Swiss HIV Cohort Study PK dataset as Courlet_2021_rosuvastatin. The boosted-PI effect on Vc/F was significant in the univariate step only (Delta OFV -3.88, p = 0.05) and was not retained in the final model; the authors refitted it for the Fig. 4 simulations and printed the estimates in ESM 5."
  )

  ini({
    lka <- fixed(log(0.306)); label("First-order absorption rate constant ka (1/h)") # ESM 5, 'ka (h-1)' = 0.306 FIX
    ld1 <- fixed(log(0.461)); label("Duration of the zero-order input into the depot D1 (h)") # ESM 5, 'D1 (h)' = 0.461 FIX
    lcl <- log(124); label("Apparent clearance CL/F (L/h)") # ESM 5, 'Cl (L.h-1)' = 124 (RSE 8%)
    lvc <- log(275); label("Apparent central volume Vc/F without boosted PIs (L)") # ESM 5, 'Vc (L)' = 275 (RSE 23%)
    lvp <- log(1680); label("Apparent peripheral volume Vp/F (L)") # ESM 5, 'Vp (L)' = 1680 (RSE 28%)
    lq <- log(67); label("Apparent inter-compartmental clearance Q/F (L/h)") # ESM 5, 'Q (L.h-1)' = 67 (RSE 18%)

    e_conmed_boosted_protease_inhibitor_vc <- -0.65; label("Fractional change in Vc/F with a boosted protease inhibitor (unitless)") # ESM 5, 'boosted PIs' = -0.65 (RSE 22%)

    # Between-subject variability, CV% converted with omega^2 = log(1 + CV^2)
    etalcl ~ 0.231191 # ESM 5, 'omega Cl (CV%)' = 51
    etalvc ~ 0.215192 # ESM 5, 'omega Vc (CV%)' = 49

    expSd <- 0.30; label("Additive residual error on log-transformed rosuvastatin concentrations (SD, log scale)") # ESM 5, 'Additive residual error' = 0.30, footnote a: log scale, SD
  })

  model({
    ka <- exp(lka)
    d1 <- exp(ld1)
    cl <- exp(lcl + etalcl)
    # ESM 5 footnote: Vc = 275 x (1 - 0.65 x boosted PIs)
    vc <- exp(lvc + etalvc) *
      (1 + e_conmed_boosted_protease_inhibitor_vc * CONMED_BOOSTED_PROTEASE_INHIBITOR)
    vp <- exp(lvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Sequential absorption (NONMEM ADVAN4 with D1): dose records need rate = -2.
    d/dt(depot) <- -ka * depot
    dur(depot) <- d1
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # central in mg, vc in L -> mg/L; x 1000 -> ng/mL
    Cc <- 1000 * central / vc
    Cc ~ lnorm(expSd)
  })
}
