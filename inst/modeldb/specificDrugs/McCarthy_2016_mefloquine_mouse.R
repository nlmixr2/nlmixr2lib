McCarthy_2016_mefloquine_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). Population PK / PD model of the antimalarial",
    "mefloquine in NOD-SCID-IL2Rgamma-/- (NSG) mice engrafted with human",
    "erythrocytes and infected with Plasmodium falciparum (humanized-mouse",
    "induced blood-stage malaria model; McCarthy 2016). PK is two-compartment",
    "with first-order oral absorption and an absolute bioavailability of 0.56.",
    "PD is a parasite growth-and-kill model: parasitaemia grows at a fixed",
    "first-order rate G and is killed by a sigmoid-Emax term driven by the",
    "blood mefloquine concentration, whose maximum kill rate ramps up from",
    "zero with a first-order onset (1 - exp(-kkill_lag * t)) that reproduces the",
    "characteristic ~24 h delay in onset of parasite killing. The companion",
    "human induced-blood-stage-malaria PK model from the same paper is not",
    "packaged because its structural parameters are not reported; see the",
    "vignette Errata. Residual errors are the reported proportional SIGMA",
    "variances, taken as SDs via their square roots."
  )
  reference <- paste(
    "McCarthy JS, Marquart L, Sekuloski S, Trenholme K, Elliott S, Griffin P,",
    "Rockett R, O'Rourke P, Sloots T, Angulo-Barturen I, Ferrer S, Jimenez-Diaz",
    "MB, Martinez MS, Duparc S, Leroy D, Wells TNC, Baker M, Moehrle JJ. Linking",
    "Murine and Human Plasmodium falciparum Challenge Models in a Translational",
    "Path for Antimalarial Drug Development. Antimicrob Agents Chemother.",
    "2016;60(6):3669-3675. doi:10.1128/AAC.02883-15."
  )
  vignette <- "McCarthy_2016_mefloquine"

  # Doses in mg/kg and volumes in L/kg (the paper's mL/kg / 1000), so
  # amount / volume is mg/L = ug/mL, the unit of the Table 2 IC50.
  paper_specific_parameters <- c("lkkill_lag")
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")
  dosing <- c("depot")

  # No covariate analysis was performed (small humanized-mouse study).
  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "mefloquine", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "mefloquine", units = "mg/kg", specimen = "whole blood", verified = TRUE),
    peripheral1 = list(analyte = "mefloquine", units = "mg/kg", specimen = "tissue", verified = TRUE),
    parasites = list(
      analyte = "Plasmodium falciparum-infected human erythrocytes (flow cytometry)",
      units = "% parasitaemia",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (NOD-SCID-IL2Rgamma-/- engrafted with human erythrocytes, Plasmodium falciparum 3D70087/N9-infected)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = paste(
      "Plasmodium falciparum blood-stage malaria after i.v. inoculation of",
      "2e7 infected human erythrocytes into humanized NSG mice."
    ),
    dose_range = paste(
      "Oral (p.o.) once daily for 4 days at 0.2, 1, 2.5, 3, 5, 10, 20, 30, 40,",
      "50, 60 and 70 mg/kg across studies; single i.v. 1 mg/kg and single p.o.",
      "20 mg/kg arms were also run (n = 1 to 3 mice per dose level)."
    ),
    regions = "Spain (GlaxoSmithKline, Tres Cantos)",
    notes = paste(
      "Mefloquine in whole blood sampled at 0.25, 0.5, 1, 2, 3, 6, 8 and 23 h",
      "after the first dose (lower limit of quantification 2.5 ng/mL).",
      "Parasitaemia measured every 24 h from day 3 to day 7 by flow cytometry",
      "(detection limit 0.01%). PK and parasite-clearance data were fitted",
      "simultaneously by nonlinear mixed effects (NONMEM 7.2, FOCE-I). Mefloquine",
      "whole-blood exposure is directly comparable between mouse and human",
      "because plasma protein binding is ~97% in rodents and 95-96% in humans."
    )
  )

  ini({
    # ---- PK: Table 1 (whole-blood mefloquine; volumes/clearances per kg, the
    #         paper's mL/(kg) and mL/(h.kg) values divided by 1000) ----------
    lka <- log(0.34) # Table 1 'Ka = 0.34/h' (RSE 26%, 95% CI 0.17-0.51)
    label("First-order absorption rate constant ka (1/h)")
    lcl <- log(0.162) # Table 1 'CL = 162 ml/h/kg' (RSE 14%, 95% CI 117-207)
    label("Clearance CL (L/h/kg)")
    lvc <- log(2.810) # Table 1 'V = 2,810 ml/kg' (RSE 37%, 95% CI 772-4,580)
    label("Central volume Vc (L/kg)")
    lvp <- log(5.110) # Table 1 'V2 = 5,110 ml/kg' (RSE 15%, 95% CI 3,640-6,580); unit misprinted 'ml/h/kg'
    label("Peripheral volume Vp (L/kg)")
    lq <- log(2.730) # Table 1 'Q = 2,730 ml/h/kg' (RSE 2.8%, 95% CI 2,580-2,880)
    label("Intercompartmental clearance Q (L/h/kg)")
    lfdepot <- log(0.56) # Table 1 'F = 0.56' (RSE 16%, 95% CI 0.39-0.73); '%' in the row is a label artefact, the CI confirms a fraction
    label("Oral bioavailability F (fraction)")

    # ---- PD: Table 2 -----------------------------------------------------
    lkgrow <- log(0.0312) # Table 2 'G = 0.0312/h' (RSE 4.5%); derived log10 growth 0.65 per 48 h
    label("First-order parasite growth rate G (1/h)")
    lemax <- log(0.189) # Table 2 'Dmax = 0.189/h' (RSE 22%); derived log10 death 3.94 per 48 h
    label("Maximum first-order parasite kill rate Dmax (1/h)")
    lkkill_lag <- log(0.00892) # Table 2 'k = 0.00892/h' (RSE 30%, 95% CI 0.0036-0.014); onset of the kill lag phase
    label("First-order onset rate constant of the parasite kill lag phase kkill_lag (1/h)")
    lic50 <- log(0.768) # Table 2 'IC50 = 0.768 ug/ml' (RSE 8.3%, 95% CI 0.64-0.89); 2 uM
    label("Blood mefloquine concentration for half-maximal parasite kill IC50 (ug/mL)")
    lhill <- log(1.81) # Table 2 'H = 1.81' (RSE 25%, 95% CI 0.94-2.68)
    label("Hill coefficient H of the concentration-kill relationship (unitless)")
    lrbase <- log(0.376) # Table 2 'BL = 0.376% parasitemia' (RSE 1%, 95% CI 0.369-0.383)
    label("Baseline parasitaemia at the start of treatment BL (%)")

    # ---- IIV: random-effect variances (Tables 1 and 2 'Eta' rows) --------
    etalka ~ 0.28 # Table 1 'Eta Ka = 0.28' (variance; RSE 39%)
    etalvc ~ 0.61 # Table 1 'Eta V = 0.61' (variance; RSE 50%)
    etalcl ~ 0.065 # Table 1 'Eta CL = 0.065' (variance; RSE 31%)
    etalkgrow ~ 0.15 # Table 2 'Eta G = 0.15' (variance; RSE 40%)
    etalrbase ~ 0.046 # Table 2 'Eta BL = 0.046' (variance; RSE 26%)

    # ---- Residual error: proportional SIGMA variances, taken as SDs via
    #      their square roots (supplement: residual variability multiplicative)
    propSd <- 0.1786 # Table 1 'Sigma PK = 0.0319' (variance); sqrt(0.0319) = 0.1786
    label("Proportional residual error on blood mefloquine (fraction)")
    propSd_parasites <- 0.1908 # Table 2 'Sigma PD = 0.0364' (variance); sqrt(0.0364) = 0.1908
    label("Proportional residual error on parasitaemia (fraction)")
  })
  model({
    # ---- Individual PK parameters ----------------------------------------
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp)
    q <- exp(lq)
    fdepot <- exp(lfdepot)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # ---- Individual PD parameters ----------------------------------------
    kgrow <- exp(lkgrow + etalkgrow)
    emax <- exp(lemax)
    kkill_lag <- exp(lkkill_lag)
    ic50 <- exp(lic50)
    hill <- exp(lhill)
    rbase <- exp(lrbase + etalrbase)

    # ---- Two-compartment PK with first-order oral absorption -------------
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    f(depot) <- fdepot

    # Amount (mg/kg) / volume (L/kg) = mg/L = ug/mL, matching the IC50 unit.
    Cc <- central / vc

    # Parasite growth-and-kill (Results equation and supplement Equations 2-3):
    #   dP/dt = P * (G - Dmax * (1 - exp(-kkill_lag * t)) * Cc^H / (IC50^H + Cc^H))
    # The maximum kill rate ramps up from zero with first-order onset kkill_lag,
    # giving the observed lag before parasitaemia falls. t is the time since
    # the first dose, which must sit at t = 0. The Results-section equation
    # prints the sigmoid denominator as 'IC50 + Cc^H'; the standard Hill form
    # 'IC50^H + Cc^H' is used (reproduces Figures 1B and 1C). See vignette
    # Errata.
    kkill <- emax * (1 - exp(-kkill_lag * t)) * Cc^hill / (ic50^hill + Cc^hill)
    d/dt(parasites) <- parasites * (kgrow - kkill)
    parasites(0) <- rbase

    Cc ~ prop(propSd)
    parasites ~ prop(propSd_parasites)
  })
}
