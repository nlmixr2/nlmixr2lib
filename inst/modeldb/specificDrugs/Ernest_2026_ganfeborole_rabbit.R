Ernest_2026_ganfeborole_rabbit <- function() {
  description <- "Preclinical (rabbit, New Zealand White, Mycobacterium tuberculosis HN878-infected). Ganfeborole (GSK3036656) plasma-to-lesion site-of-disease PK: a one-compartment oral plasma model (first-order absorption, linear clearance) driving three site-of-disease effect compartments -- uninvolved lung, cellular lesion, and caseum. Each tissue state holds a concentration and equilibrates with plasma by Ernest 2026 Eq. 1, d/dt(C_tissue) = ke0_tissue * (kp_tissue * Cc - C_tissue), so the steady-state tissue:plasma ratio is the partition coefficient kp_tissue. Part of a rabbit-to-human translational framework for predicting anti-TB site-of-disease exposure."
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
    depot = list(analyte = "ganfeborole", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "ganfeborole", units = "mg", specimen = "plasma", verified = TRUE),
    lung = list(analyte = "ganfeborole", units = "mg/L", specimen = "tissue", verified = TRUE),
    lesion = list(analyte = "ganfeborole", units = "mg/L", specimen = "tissue", verified = TRUE),
    caseum = list(analyte = "ganfeborole", units = "mg/L", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "rabbit (New Zealand White, female)",
    n_subjects = 15L,
    n_studies = 1L,
    age_range = "12-14 weeks",
    weight_range = "2.2-2.6 kg",
    sex_female_pct = 100,
    disease_state = "Pulmonary tuberculosis after nose-only aerosol infection with Mycobacterium tuberculosis HN878; mature cellular and necrotic (caseous) lung lesions at PK sampling (16-20 weeks post-infection)",
    dose_range = "Oral. Plasma PK: 0.3 mg/kg; lesion PK study: 1 mg.",
    regions = "Center for Discovery and Innovation, Hackensack Meridian Health, Nutley, NJ, USA",
    notes = "Plasma PK modeled first in NONMEM 7.5.1 (PsN 5.3.0); plasma parameters then fixed and a site-of-disease effect compartment added per tissue. Bioavailability fixed to 1. Rabbit AUCss0-24h at 1 mg = 4.2 mg*h/L (Supplementary Table 5)."
  )

  ini({
    lka <- log(0.41); label("Absorption rate constant (1/h)") # Supp Table 6: Ka 0.41 (31)
    lcl <- log(0.24); label("Plasma clearance CL/F (L/h)") # Supp Table 6: CL 0.24 (17)
    lvc <- log(7.22); label("Central volume of distribution Vc/F (L)") # Supp Table 6: Vc 7.22 (16)

    lke0_lung <- fixed(log(10)); label("Plasma-to-uninvolved-lung equilibration rate (1/h)") # Supp Table 6: Lung Kpl 10 FIX
    lkp_lung <- log(1.10); label("Uninvolved-lung:plasma partition coefficient (unitless)") # Supp Table 6: Lung PC 1.10 (15)
    lke0_lesion <- fixed(log(10)); label("Plasma-to-cellular-lesion equilibration rate (1/h)") # Supp Table 6: Cellular Kpl 10 FIX
    lkp_lesion <- log(1.88); label("Cellular-lesion:plasma partition coefficient (unitless)") # Supp Table 6: Cellular PC 1.88 (22)
    lke0_caseum <- fixed(log(10)); label("Plasma-to-caseum equilibration rate (1/h)") # Supp Table 6: Caseum Kpl 10 FIX
    lkp_caseum <- log(0.77); label("Caseum:plasma partition coefficient (unitless)") # Supp Table 6: Caseum PC 0.77 (28)

    lfdepot <- fixed(log(1)); label("Bioavailability F (unitless)") # Supp Table 6 footnote: F fixed to 1
    etalfdepot ~ 0.262598 # Supp Table 6: F IIV 54.8% CV -> log(1 + 0.548^2)

    propSd <- 0.367; label("Plasma proportional residual error (fraction)") # Supp Table 6: Prop Error 36.7%
    propSd_Clung <- 0.523; label("Uninvolved-lung proportional residual error (fraction)") # Supp Table 6: Lung Prop 52.3%
    propSd_Clesion <- 0.680; label("Cellular-lesion proportional residual error (fraction)") # Supp Table 6: Cellular Prop 68.0%
    propSd_Ccaseum <- 0.600; label("Caseum proportional residual error (fraction)") # Supp Table 6: Caseum Prop 60.0%
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    ke0_lung <- exp(lke0_lung)
    kp_lung <- exp(lkp_lung)
    ke0_lesion <- exp(lke0_lesion)
    kp_lesion <- exp(lkp_lesion)
    ke0_caseum <- exp(lke0_caseum)
    kp_caseum <- exp(lkp_caseum)

    kel <- cl / vc
    f(depot) <- exp(lfdepot + etalfdepot)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    Cc <- central / vc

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
