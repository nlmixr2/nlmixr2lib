Ernest_2026_rifampicin_rabbit <- function() {
  description <- "Preclinical (rabbit, New Zealand White, Mycobacterium tuberculosis HN878-infected). Rifampicin (RIF) plasma-to-lesion site-of-disease PK: a two-compartment oral plasma model (transit-compartment absorption with two transit compartments, linear clearance with Emax enzyme autoinduction) driving three site-of-disease effect compartments -- uninvolved lung, cellular lesion, and caseum. Each tissue state holds a concentration and equilibrates with plasma by Ernest 2026 Eq. 1, d/dt(C_tissue) = ke0_tissue * (kp_tissue * Cc - C_tissue), so the steady-state tissue:plasma ratio is the partition coefficient kp_tissue. Part of a rabbit-to-human translational framework for predicting anti-TB site-of-disease exposure."
  reference <- paste(
    "Ernest JP, Goh JX, Strydom N, Wang Q, van Wijk RC, Zhang N, Deitchman A, Sarathy JP, Dartois V, Savic RM.",
    "Lesion penetration predicts tuberculosis treatment shortening through a validated translational tool to de-risk development.",
    "Nat Commun. 2026. doi:10.1038/s41467-026-78502-z. PMCID: PMC13812089.",
    "Rabbit plasma PK structure and site-of-disease parameters: Supplementary Table 6. Plasma-to-tissue model: Methods, Eq. 1 and Supplementary Fig. 4.",
    sep = " "
  )
  vignette <- "Ernest_2026_tuberculosis_lesion_penetration"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "rifampicin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "rifampicin", units = "mg", specimen = "plasma", verified = TRUE),
    enzyme = list(
      analyte = "cytochrome P450 enzyme pool (relative)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    lung = list(analyte = "rifampicin", units = "mg/L", specimen = "tissue", verified = TRUE),
    lesion = list(analyte = "rifampicin", units = "mg/L", specimen = "tissue", verified = TRUE),
    caseum = list(analyte = "rifampicin", units = "mg/L", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "rabbit (New Zealand White, female)",
    n_subjects = 69L,
    n_studies = 1L,
    age_range = "12-14 weeks",
    weight_range = "2.2-2.6 kg",
    sex_female_pct = 100,
    disease_state = "Pulmonary tuberculosis after nose-only aerosol infection with Mycobacterium tuberculosis HN878; mature cellular and necrotic (caseous) lung lesions at PK sampling (16-20 weeks post-infection)",
    dose_range = "Oral. Plasma PK: 25 mg/kg; lesion PK study: 30 mg/kg.",
    regions = "Center for Discovery and Innovation, Hackensack Meridian Health, Nutley, NJ, USA",
    notes = "Plasma PK modeled first in NONMEM 7.5.1 (PsN 5.3.0) with Emax enzyme autoinduction (clearance rises to steady state over days); plasma parameters then fixed and a site-of-disease effect compartment added per tissue. Bioavailability fixed to 1. Rabbit AUCss0-24h at 30 mg/kg = 41.3 mg*h/L (Supplementary Table 5). Two transit compartments are modeled as depot -(ktr)-> transit1 -(ktr)-> transit2 -(ka)-> central with ktr = 3/MTT (interpretation; AUC is invariant to it)."
  )

  ini({
    lka <- log(6.67); label("Absorption rate constant, last-transit-to-central (1/h)") # Supp Table 6: Ka 6.67 (49)
    lmtt <- log(0.30); label("Mean transit time (h)") # Supp Table 6: MTT 0.30 (21)
    lcl <- log(0.153); label("Plasma clearance CL/F, pre-induction (L/h)") # Supp Table 6: CL 0.153 (20)
    lvc <- log(12.5); label("Central volume of distribution Vc/F (L)") # Supp Table 6: Vc 12.5 (16)
    lq <- log(0.791); label("Intercompartmental clearance Q/F (L/h)") # Supp Table 6: Q 0.791 (25)
    lvp <- log(13.67); label("Peripheral volume of distribution Vp/F (L)") # Supp Table 6: Vp 13.67 (25)
    lkenz <- log(0.019); label("Enzyme turnover rate constant (1/h)") # Supp Table 6: Kenz 0.019 (49)
    lemax <- log(88.46); label("Maximum fractional increase in enzyme production (unitless)") # Supp Table 6: Emax 88.46 (64)
    lec50 <- log(11.3); label("Concentration for half-maximal enzyme induction (mg/L)") # Supp Table 6: EC50 11.3 (68)

    lke0_lung <- log(0.155); label("Plasma-to-uninvolved-lung equilibration rate (1/h)") # Supp Table 6: Lung Kpl 0.155 (21)
    lkp_lung <- log(2.71); label("Uninvolved-lung:plasma partition coefficient (unitless)") # Supp Table 6: Lung PC 2.71 (20)
    lke0_lesion <- fixed(log(10)); label("Plasma-to-cellular-lesion equilibration rate (1/h)") # Supp Table 6: Cellular Kpl 10 FIX
    lkp_lesion <- log(2.91); label("Cellular-lesion:plasma partition coefficient (unitless)") # Supp Table 6: Cellular PC 2.91 (22)
    lke0_caseum <- log(0.036); label("Plasma-to-caseum equilibration rate (1/h)") # Supp Table 6: Caseum Kpl 0.036 (52)
    lkp_caseum <- log(3.90); label("Caseum:plasma partition coefficient (unitless)") # Supp Table 6: Caseum PC 3.90 (30)

    propSd <- 0.926; label("Plasma proportional residual error (fraction)") # Supp Table 6: Prop Error 92.6%
    propSd_Clung <- 1.05; label("Uninvolved-lung proportional residual error (fraction)") # Supp Table 6: Lung Prop 105%
    propSd_Clesion <- 1.38; label("Cellular-lesion proportional residual error (fraction)") # Supp Table 6: Cellular Prop 138%
    propSd_Ccaseum <- 0.571; label("Caseum proportional residual error (fraction)") # Supp Table 6: Caseum Prop 57.1%
  })

  model({
    ka <- exp(lka)
    mtt <- exp(lmtt)
    ktr <- 3 / mtt # (n+1)/MTT with n = 2 transit compartments
    cl0 <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    kenz <- exp(lkenz)
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    ke0_lung <- exp(lke0_lung)
    kp_lung <- exp(lkp_lung)
    ke0_lesion <- exp(lke0_lesion)
    kp_lesion <- exp(lkp_lesion)
    ke0_caseum <- exp(lke0_caseum)
    kp_caseum <- exp(lkp_caseum)

    cl <- cl0 * enzyme
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ka * transit2
    d/dt(central) <- ka * transit2 - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    Cc <- central / vc

    # Relative enzyme pool with Emax autoinduction; baseline activity = 1.
    enzyme(0) <- 1
    d/dt(enzyme) <- kenz * (1 + emax * Cc / (ec50 + Cc) - enzyme)

    d/dt(lung) <- ke0_lung * (kp_lung * Cc - lung)
    d/dt(lesion) <- ke0_lesion * (kp_lesion * Cc - lesion)
    d/dt(caseum) <- ke0_caseum * (kp_caseum * Cc - caseum)

    Clung <- lung
    Clesion <- lesion
    Ccaseum <- caseum

    Cc ~ prop(propSd)
    Clung ~ prop(propSd_Clung)
    Clesion ~ prop(propSd_Clesion)
    Ccaseum ~ prop(propSd_Ccaseum)
  })
}
