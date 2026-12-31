Ernest_2026_pyrazinamide_rabbit <- function() {
  description <- "Preclinical (rabbit, New Zealand White, Mycobacterium tuberculosis HN878-infected). Pyrazinamide plasma-to-lesion site-of-disease PK: a one-compartment oral plasma model (first-order absorption, linear clearance) driving three site-of-disease effect compartments -- uninvolved lung, cellular lesion, and caseum. Each tissue state holds a concentration and equilibrates with plasma by Ernest 2026 Eq. 1, d/dt(C_tissue) = ke0_tissue * (kp_tissue * Cc - C_tissue), so the steady-state tissue:plasma ratio is the partition coefficient kp_tissue. Part of a rabbit-to-human translational framework for predicting anti-TB site-of-disease exposure."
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
    depot = list(analyte = "pyrazinamide", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "pyrazinamide", units = "mg", specimen = "plasma", verified = TRUE),
    lung = list(analyte = "pyrazinamide", units = "mg/L", specimen = "tissue", verified = TRUE),
    lesion = list(analyte = "pyrazinamide", units = "mg/L", specimen = "tissue", verified = TRUE),
    caseum = list(analyte = "pyrazinamide", units = "mg/L", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "rabbit (New Zealand White, female)",
    n_subjects = 19L,
    n_studies = 1L,
    age_range = "12-14 weeks",
    weight_range = "2.2-2.6 kg",
    sex_female_pct = 100,
    disease_state = "Pulmonary tuberculosis after nose-only aerosol infection with Mycobacterium tuberculosis HN878; mature cellular and necrotic (caseous) lung lesions at PK sampling (16-20 weeks post-infection)",
    dose_range = "Oral. Plasma PK: 150-300 mg/kg; lesion PK study: 125 or 250 mg/kg. Plasma PK fit pooled naive and infected rabbits.",
    regions = "Center for Discovery and Innovation, Hackensack Meridian Health, Nutley, NJ, USA",
    notes = "Plasma PK modeled first in NONMEM 7.5.1 (PsN 5.3.0); plasma parameters then fixed and a site-of-disease effect compartment added per tissue. Bioavailability fixed to 1. Rabbit AUCss0-24h at 125 mg/kg = 104 and at 250 mg/kg = 208 mg*h/L (Supplementary Table 5)."
  )

  ini({
    # ---- Plasma PK (Supplementary Table 6, PZA row: '1-compartment, linear elimination') ----
    lka <- log(0.363); label("Absorption rate constant (1/h)") # Supp Table 6: Ka 0.363 (12% RSE)
    lcl <- log(3); label("Plasma clearance CL/F (L/h)") # Supp Table 6: CL 3 (5.3% RSE)
    lvc <- log(1.07); label("Central volume of distribution Vc/F (L)") # Supp Table 6: Vc 1.07 (0.5% RSE)

    # ---- Site-of-disease partition coefficients and plasma-to-tissue equilibration rates
    #      (Supplementary Table 6, PZA 'Lesion PK parameters'). ke0 is the paper's Kpl
    #      (plasma-to-tissue delay rate); kp is the paper's PC (partition coefficient). ----
    lke0_lung <- log(0.54); label("Plasma-to-uninvolved-lung equilibration rate (1/h)") # Supp Table 6: Lung Kpl 0.54 (8.5)
    lkp_lung <- log(1.10); label("Uninvolved-lung:plasma partition coefficient (unitless)") # Supp Table 6: Lung PC 1.10 (9.8)
    lke0_lesion <- log(0.88); label("Plasma-to-cellular-lesion equilibration rate (1/h)") # Supp Table 6: Cellular Kpl 0.88 (0.01)
    lkp_lesion <- log(0.859); label("Cellular-lesion:plasma partition coefficient (unitless)") # Supp Table 6: Cellular PC 0.859 (0.26)
    lke0_caseum <- log(0.61); label("Plasma-to-caseum equilibration rate (1/h)") # Supp Table 6: Caseum Kpl 0.61 (19)
    lkp_caseum <- log(0.852); label("Caseum:plasma partition coefficient (unitless)") # Supp Table 6: Caseum PC 0.852 (11)

    # ---- Bioavailability (fixed to 1) with between-animal variability on F
    #      (lognormal, omega^2 = log(1 + CV^2)). ----
    lfdepot <- fixed(log(1)); label("Bioavailability F (unitless)") # Supp Table 6 footnote: F fixed to 1
    etalfdepot ~ 0.078108 # Supp Table 6: F IIV 28.5% CV -> log(1 + 0.285^2)

    # ---- Residual error (proportional, %CV reported as fraction) ----
    propSd <- 0.596; label("Plasma proportional residual error (fraction)") # Supp Table 6: Prop Error 59.6% CV
    propSd_Clung <- 0.787; label("Uninvolved-lung proportional residual error (fraction)") # Supp Table 6: Lung Prop Error 78.7%
    propSd_Clesion <- 0.605; label("Cellular-lesion proportional residual error (fraction)") # Supp Table 6: Cellular Prop Error 60.5%
    propSd_Ccaseum <- 0.445; label("Caseum proportional residual error (fraction)") # Supp Table 6: Caseum Prop Error 44.5%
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

    # Bioavailability fixed to 1 (Supplementary Table 6 footnote); between-animal
    # variability was estimated on F.
    f(depot) <- exp(lfdepot + etalfdepot)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    Cc <- central / vc

    # Site-of-disease effect compartments (Ernest 2026 Eq. 1). States hold
    # concentrations (mg/L) and do not return mass to plasma.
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
