Ernest_2026_isoniazid_rabbit <- function() {
  description <- "Preclinical (rabbit, New Zealand White, Mycobacterium tuberculosis HN878-infected). Isoniazid (INH) plasma-to-lesion site-of-disease PK: a two-compartment oral plasma model (first-order absorption, linear clearance) driving three site-of-disease effect compartments -- uninvolved lung, cellular lesion, and caseum. Each tissue state holds a concentration and equilibrates with plasma by Ernest 2026 Eq. 1, d/dt(C_tissue) = ke0_tissue * (kp_tissue * Cc - C_tissue), so the steady-state tissue:plasma ratio is the partition coefficient kp_tissue. Part of a rabbit-to-human translational framework for predicting anti-TB site-of-disease exposure."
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
    depot = list(analyte = "isoniazid", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "isoniazid", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "isoniazid", units = "mg", specimen = "plasma", verified = TRUE),
    lung = list(analyte = "isoniazid", units = "mg/L", specimen = "tissue", verified = TRUE),
    lesion = list(analyte = "isoniazid", units = "mg/L", specimen = "tissue", verified = TRUE),
    caseum = list(analyte = "isoniazid", units = "mg/L", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "rabbit (New Zealand White, female)",
    n_subjects = 20L,
    n_studies = 1L,
    age_range = "12-14 weeks",
    weight_range = "2.2-2.6 kg",
    sex_female_pct = 100,
    disease_state = "Pulmonary tuberculosis after nose-only aerosol infection with Mycobacterium tuberculosis HN878; mature cellular and necrotic (caseous) lung lesions at PK sampling (16-20 weeks post-infection)",
    dose_range = "Oral. Plasma PK: 10-50 mg/kg; lesion PK study: 30 mg/kg.",
    regions = "Center for Discovery and Innovation, Hackensack Meridian Health, Nutley, NJ, USA",
    notes = "Plasma PK modeled first in NONMEM 7.5.1 (PsN 5.3.0); plasma parameters then fixed and a site-of-disease effect compartment added per tissue. Bioavailability fixed to 1. Rabbit AUCss0-24h at 30 mg/kg = 31 mg*h/L (Supplementary Table 5)."
  )

  ini({
    lka <- log(2.40); label("Absorption rate constant (1/h)") # Supp Table 6: Ka 2.40 (32)
    lcl <- log(2.42); label("Plasma clearance CL/F (L/h)") # Supp Table 6: CL 2.42 (9.9)
    lvc <- log(6.75); label("Central volume of distribution Vc/F (L)") # Supp Table 6: Vc 6.75 (17)
    lq <- log(0.48); label("Intercompartmental clearance Q/F (L/h)") # Supp Table 6: Q 0.48 (35)
    lvp <- log(4.25); label("Peripheral volume of distribution Vp/F (L)") # Supp Table 6: Vp 4.25 (29)

    lke0_lung <- log(0.29); label("Plasma-to-uninvolved-lung equilibration rate (1/h)") # Supp Table 6: Lung Kpl 0.29 (10)
    lkp_lung <- log(1.32); label("Uninvolved-lung:plasma partition coefficient (unitless)") # Supp Table 6: Lung PC 1.32 (9.1)
    lke0_lesion <- log(0.06); label("Plasma-to-cellular-lesion equilibration rate (1/h)") # Supp Table 6: Cellular Kpl 0.06 (11)
    lkp_lesion <- log(1.15); label("Cellular-lesion:plasma partition coefficient (unitless)") # Supp Table 6: Cellular PC 1.15 (34)
    lke0_caseum <- log(0.470); label("Plasma-to-caseum equilibration rate (1/h)") # Supp Table 6: Caseum Kpl 0.470 (14)
    lkp_caseum <- log(1.09); label("Caseum:plasma partition coefficient (unitless)") # Supp Table 6: Caseum PC 1.09 (11)

    lfdepot <- fixed(log(1)); label("Bioavailability F (unitless)") # Supp Table 6 footnote: F fixed to 1
    etalfdepot ~ 0.116808 # Supp Table 6: F IIV 35.2% CV

    propSd <- 0.508; label("Plasma proportional residual error (fraction)") # Supp Table 6: Prop Error 50.8%
    propSd_Clung <- 0.355; label("Uninvolved-lung proportional residual error (fraction)") # Supp Table 6: Lung Prop 35.5%
    propSd_Clesion <- 1.17; label("Cellular-lesion proportional residual error (fraction)") # Supp Table 6: Cellular Prop 117%
    addSd_Ccaseum <- 0.25; label("Caseum additive residual error (mg/L)") # Supp Table 6: Caseum Add Error 0.25 (29) mg/kg
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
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
    f(depot) <- exp(lfdepot + etalfdepot)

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
    Clung ~ prop(propSd_Clung)
    Clesion ~ prop(propSd_Clesion)
    Ccaseum ~ add(addSd_Ccaseum)
  })
}
