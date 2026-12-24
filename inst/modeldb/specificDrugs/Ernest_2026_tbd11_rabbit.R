Ernest_2026_tbd11_rabbit <- function() {
  description <- "Preclinical (rabbit, New Zealand White, Mycobacterium tuberculosis HN878-infected). TBD-11 plasma-to-lesion site-of-disease PK: a two-compartment oral plasma model (first-order absorption with an absorption lag, linear clearance, estimated bioavailability) driving three site-of-disease effect compartments -- uninvolved lung, cellular lesion, and caseum. Each tissue state holds a concentration and equilibrates with plasma by Ernest 2026 Eq. 1, d/dt(C_tissue) = ke0_tissue * (kp_tissue * Cc - C_tissue), so the steady-state tissue:plasma ratio is the partition coefficient kp_tissue. Part of a rabbit-to-human translational framework for predicting anti-TB site-of-disease exposure."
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
    depot = list(analyte = "TBD-11", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "TBD-11", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "TBD-11", units = "mg", specimen = "plasma", verified = TRUE),
    lung = list(analyte = "TBD-11", units = "mg/L", specimen = "tissue", verified = TRUE),
    lesion = list(analyte = "TBD-11", units = "mg/L", specimen = "tissue", verified = TRUE),
    caseum = list(analyte = "TBD-11", units = "mg/L", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "rabbit (New Zealand White, female)",
    n_subjects = 32L,
    n_studies = 1L,
    age_range = "12-14 weeks",
    weight_range = "2.2-2.6 kg",
    sex_female_pct = 100,
    disease_state = "Pulmonary tuberculosis after nose-only aerosol infection with Mycobacterium tuberculosis HN878; mature cellular and necrotic (caseous) lung lesions at PK sampling (16-20 weeks post-infection)",
    dose_range = "Oral. Plasma PK: 1 mg/kg IV and 10 mg/kg oral; lesion PK study: 10 mg/kg oral.",
    regions = "Center for Discovery and Innovation, Hackensack Meridian Health, Nutley, NJ, USA",
    notes = "Plasma PK modeled first in NONMEM 7.5.1 (PsN 5.3.0); plasma parameters then fixed and a site-of-disease effect compartment added per tissue. CL, F and some parameters are infected-rabbit-only estimates (Supplementary Table 6 footnote). Rabbit AUCss0-24h at 10 mg/kg oral = 45.7 mg*h/L (Supplementary Table 5). Clinical lesion PK was projected by allometric scaling."
  )

  ini({
    lka <- log(0.29); label("Absorption rate constant (1/h)") # Supp Table 6: Ka 0.29 (14)
    lcl <- log(0.29); label("Plasma clearance CL, infected rabbits (L/h)") # Supp Table 6: CL 0.29 (12), infected only
    lvc <- log(1.66); label("Central volume of distribution Vc (L)") # Supp Table 6: Vc 1.66 (7.3)
    lq <- log(0.03); label("Intercompartmental clearance Q (L/h)") # Supp Table 6: Q 0.03 (40)
    lvp <- log(5.45); label("Peripheral volume of distribution Vp (L)") # Supp Table 6: Vp 5.45 (38)
    lfdepot <- log(0.54); label("Bioavailability F, infected rabbits (unitless)") # Supp Table 6: F 0.54 (9.7), infected only
    lalag <- log(0.12); label("Absorption lag time (h)") # Supp Table 6: ALAG 0.12 (25)

    lke0_lung <- log(11.2); label("Plasma-to-uninvolved-lung equilibration rate (1/h)") # Supp Table 6: Lung Kpl 11.2 (261)
    lkp_lung <- log(1.86); label("Uninvolved-lung:plasma partition coefficient (unitless)") # Supp Table 6: Lung PC 1.86 (2.9)
    lke0_lesion <- log(2.05); label("Plasma-to-cellular-lesion equilibration rate (1/h)") # Supp Table 6: Cellular Kpl 2.05 (61)
    lkp_lesion <- log(1.55); label("Cellular-lesion:plasma partition coefficient (unitless)") # Supp Table 6: Cellular PC 1.55 (3.7)
    lke0_caseum <- log(0.19); label("Plasma-to-caseum equilibration rate (1/h)") # Supp Table 6: Caseum Kpl 0.19 (8.8)
    lkp_caseum <- log(2.08); label("Caseum:plasma partition coefficient (unitless)") # Supp Table 6: Caseum PC 2.08 (6.5)

    etalcl ~ 0.032940 # Supp Table 6: CL IIV 18.3% CV
    etalka ~ 0.174034 # Supp Table 6: Ka IIV 43.6% CV
    etalalag ~ 0.273624 # Supp Table 6: ALAG IIV 56.1% CV

    propSd <- 0.319; label("Plasma proportional residual error (fraction)") # Supp Table 6: Prop Error 31.9%
    addSd_Clung <- 2.14; label("Uninvolved-lung additive residual error (mg/L)") # Supp Table 6: Lung Add Error 2.14 (23) mg/kg
    addSd_Clesion <- 2.33; label("Cellular-lesion additive residual error (mg/L)") # Supp Table 6: Cellular Add Error 2.33 (19) mg/kg
    propSd_Ccaseum <- 0.365; label("Caseum proportional residual error (fraction)") # Supp Table 6: Caseum Prop 36.5%
  })

  model({
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    ke0_lung <- exp(lke0_lung)
    kp_lung <- exp(lkp_lung)
    ke0_lesion <- exp(lke0_lesion)
    kp_lesion <- exp(lkp_lesion)
    ke0_caseum <- exp(lke0_caseum)
    kp_caseum <- exp(lkp_caseum)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    f(depot) <- exp(lfdepot)
    alag(depot) <- exp(lalag + etalalag)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    Cc <- central / vc

    d/dt(lung) <- ke0_lung * (kp_lung * Cc - lung)
    d/dt(lesion) <- ke0_lesion * (kp_lesion * Cc - lesion)
    d/dt(caseum) <- ke0_caseum * (kp_caseum * Cc - caseum)

    Clung <- lung
    Clesion <- lesion
    Ccaseum <- caseum

    Cc ~ prop(propSd)
    Clung ~ add(addSd_Clung)
    Clesion ~ add(addSd_Clesion)
    Ccaseum ~ prop(propSd_Ccaseum)
  })
}
