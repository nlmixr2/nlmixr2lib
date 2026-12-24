Ernest_2026_rifalazil_rabbit <- function() {
  description <- "Preclinical (rabbit, New Zealand White, Mycobacterium tuberculosis HN878-infected). Rifalazil (RZL) plasma-to-lesion site-of-disease PK: a one-compartment oral plasma model (first-order absorption with an absorption lag, linear clearance) driving three site-of-disease effect compartments -- uninvolved lung, cellular lesion, and caseum. Each tissue state holds a concentration and equilibrates with plasma by Ernest 2026 Eq. 1, d/dt(C_tissue) = ke0_tissue * (kp_tissue * Cc - C_tissue), so the steady-state tissue:plasma ratio is the partition coefficient kp_tissue. Part of a rabbit-to-human translational framework for predicting anti-TB site-of-disease exposure."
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
    depot = list(analyte = "rifalazil", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "rifalazil", units = "mg", specimen = "plasma", verified = TRUE),
    lung = list(analyte = "rifalazil", units = "mg/L", specimen = "tissue", verified = TRUE),
    lesion = list(analyte = "rifalazil", units = "mg/L", specimen = "tissue", verified = TRUE),
    caseum = list(analyte = "rifalazil", units = "mg/L", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "rabbit (New Zealand White, female)",
    n_subjects = 31L,
    n_studies = 1L,
    age_range = "12-14 weeks",
    weight_range = "2.2-2.6 kg",
    sex_female_pct = 100,
    disease_state = "Pulmonary tuberculosis after nose-only aerosol infection with Mycobacterium tuberculosis HN878; mature cellular and necrotic (caseous) lung lesions at PK sampling (16-20 weeks post-infection)",
    dose_range = "Oral. Plasma PK: 10 mg/kg; lesion PK study: 10 mg/kg. No clinical population PK model is available for rifalazil.",
    regions = "Center for Discovery and Innovation, Hackensack Meridian Health, Nutley, NJ, USA",
    notes = "Plasma PK modeled first in NONMEM 7.5.1 (PsN 5.3.0); plasma parameters then fixed and a site-of-disease effect compartment added per tissue. Bioavailability fixed to 1. Vc and Ka are infected-rabbit-only estimates (Supplementary Table 6 footnote). Rabbit AUCss0-24h at 10 mg/kg = 0.36 mg*h/L (Supplementary Table 5)."
  )

  ini({
    lka <- log(1.15); label("Absorption rate constant, infected rabbits (1/h)") # Supp Table 6: Ka 1.15 (15), infected only
    lcl <- log(69.5); label("Plasma clearance CL/F (L/h)") # Supp Table 6: CL 69.5 (9.0)
    lvc <- log(3330); label("Central volume of distribution Vc/F, infected rabbits (L)") # Supp Table 6: Vc 3330 (10.3), infected only
    lalag <- log(0.729); label("Absorption lag time (h)") # Supp Table 6: ALAG 0.729 (10)

    lke0_lung <- fixed(log(10)); label("Plasma-to-uninvolved-lung equilibration rate (1/h)") # Supp Table 6: Lung Kpl 10 FIX
    lkp_lung <- log(9.38); label("Uninvolved-lung:plasma partition coefficient (unitless)") # Supp Table 6: Lung PC 9.38 (32)
    lke0_lesion <- fixed(log(10)); label("Plasma-to-cellular-lesion equilibration rate (1/h)") # Supp Table 6: Cellular Kpl 10 FIX
    lkp_lesion <- log(23.1); label("Cellular-lesion:plasma partition coefficient (unitless)") # Supp Table 6: Cellular PC 23.1 (14.1)
    lke0_caseum <- fixed(log(10)); label("Plasma-to-caseum equilibration rate (1/h)") # Supp Table 6: Caseum Kpl 10 FIX
    lkp_caseum <- log(4.99); label("Caseum:plasma partition coefficient (unitless)") # Supp Table 6: Caseum PC 4.99 (20)

    etalcl ~ 0.100999 # Supp Table 6: CL IIV 32.6% CV
    etalka ~ 0.689147 # Supp Table 6: Ka IIV 99.6% CV

    propSd <- 0.280; label("Plasma proportional residual error (fraction)") # Supp Table 6: Prop Error 28.0%
    addSd <- 0.00142; label("Plasma additive residual error (mg/L)") # Supp Table 6: Add Error 0.00142 (19)
    propSd_Clung <- 0.434; label("Uninvolved-lung proportional residual error (fraction)") # Supp Table 6: Lung Prop 43.4%
    propSd_Clesion <- 0.382; label("Cellular-lesion proportional residual error (fraction)") # Supp Table 6: Cellular Prop 38.2%
    propSd_Ccaseum <- 0.552; label("Caseum proportional residual error (fraction)") # Supp Table 6: Caseum Prop 55.2%
  })

  model({
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc)
    ke0_lung <- exp(lke0_lung)
    kp_lung <- exp(lkp_lung)
    ke0_lesion <- exp(lke0_lesion)
    kp_lesion <- exp(lkp_lesion)
    ke0_caseum <- exp(lke0_caseum)
    kp_caseum <- exp(lkp_caseum)

    kel <- cl / vc
    alag(depot) <- exp(lalag)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    Cc <- central / vc

    d/dt(lung) <- ke0_lung * (kp_lung * Cc - lung)
    d/dt(lesion) <- ke0_lesion * (kp_lesion * Cc - lesion)
    d/dt(caseum) <- ke0_caseum * (kp_caseum * Cc - caseum)

    Clung <- lung
    Clesion <- lesion
    Ccaseum <- caseum

    Cc ~ prop(propSd) + add(addSd)
    Clung ~ prop(propSd_Clung)
    Clesion ~ prop(propSd_Clesion)
    Ccaseum ~ prop(propSd_Ccaseum)
  })
}
