Ernest_2026_gatifloxacin_rabbit <- function() {
  description <- "Preclinical (rabbit, New Zealand White, Mycobacterium tuberculosis HN878-infected). Gatifloxacin (GTX) plasma-to-lesion site-of-disease PK: a two-compartment oral plasma model (first-order absorption, Michaelis-Menten saturable elimination) driving three site-of-disease effect compartments -- uninvolved lung, cellular lesion, and caseum. Each tissue state holds a concentration and equilibrates with plasma by Ernest 2026 Eq. 1, d/dt(C_tissue) = ke0_tissue * (kp_tissue * Cc - C_tissue), so the steady-state tissue:plasma ratio is the partition coefficient kp_tissue. Part of a rabbit-to-human translational framework for predicting anti-TB site-of-disease exposure."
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
    depot = list(analyte = "gatifloxacin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "gatifloxacin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "gatifloxacin", units = "mg", specimen = "plasma", verified = TRUE),
    lung = list(analyte = "gatifloxacin", units = "mg/L", specimen = "tissue", verified = TRUE),
    lesion = list(analyte = "gatifloxacin", units = "mg/L", specimen = "tissue", verified = TRUE),
    caseum = list(analyte = "gatifloxacin", units = "mg/L", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "rabbit (New Zealand White, female)",
    n_subjects = 28L,
    n_studies = 1L,
    age_range = "12-14 weeks",
    weight_range = "2.2-2.6 kg",
    sex_female_pct = 100,
    disease_state = "Pulmonary tuberculosis after nose-only aerosol infection with Mycobacterium tuberculosis HN878; mature cellular and necrotic (caseous) lung lesions at PK sampling (16-20 weeks post-infection)",
    dose_range = "Oral. Plasma PK: 30-90 mg/kg; lesion PK study: 40 or 100 mg/kg.",
    regions = "Center for Discovery and Innovation, Hackensack Meridian Health, Nutley, NJ, USA",
    notes = "Plasma PK modeled first in NONMEM 7.5.1 (PsN 5.3.0) with saturable (Michaelis-Menten) elimination; plasma parameters then fixed and a site-of-disease effect compartment added per tissue. Bioavailability fixed to 1. CLint is an infected-rabbit-only estimate (Supplementary Table 6 footnote). Rabbit AUCss0-24h at 40/100 mg/kg = 270/1440 mg*h/L (Supplementary Table 5)."
  )

  ini({
    lka <- log(0.22); label("Absorption rate constant (1/h)") # Supp Table 6: Ka 0.22 (22)
    lclint <- log(25.1); label("Intrinsic clearance CLint/F, infected rabbits (L/h)") # Supp Table 6: CLint 25.1 (87), infected only
    lkm <- log(0.26); label("Michaelis-Menten concentration Km (mg/L)") # Supp Table 6: Km 0.26 (114)
    lvc <- log(7.65); label("Central volume of distribution Vc/F (L)") # Supp Table 6: Vc 7.65 (37)
    lq <- log(8.78); label("Intercompartmental clearance Q/F (L/h)") # Supp Table 6: Q 8.78 (19)
    lvp <- log(333); label("Peripheral volume of distribution Vp/F (L)") # Supp Table 6: Vp 333 (15)

    lke0_lung <- log(0.70); label("Plasma-to-uninvolved-lung equilibration rate (1/h)") # Supp Table 6: Lung Kpl 0.70 (63)
    lkp_lung <- log(7.22); label("Uninvolved-lung:plasma partition coefficient (unitless)") # Supp Table 6: Lung PC 7.22 (16)
    lke0_lesion <- log(1.02); label("Plasma-to-cellular-lesion equilibration rate (1/h)") # Supp Table 6: Cellular Kpl 1.02 (29)
    lkp_lesion <- log(8.70); label("Cellular-lesion:plasma partition coefficient (unitless)") # Supp Table 6: Cellular PC 8.70 (14)
    lke0_caseum <- fixed(log(10)); label("Plasma-to-caseum equilibration rate (1/h)") # Supp Table 6: Caseum Kpl 10 FIX
    lkp_caseum <- log(4.35); label("Caseum:plasma partition coefficient (unitless)") # Supp Table 6: Caseum PC 4.35 (20)

    lfdepot <- fixed(log(1)); label("Bioavailability F (unitless)") # Supp Table 6 footnote: F fixed to 1
    etalfdepot ~ 0.040773 # Supp Table 6: F IIV 20.4% CV
    etalka ~ 0.260914 # Supp Table 6: Ka IIV 54.6% CV

    propSd <- 0.373; label("Plasma proportional residual error (fraction)") # Supp Table 6: Prop Error 37.3%
    addSd <- 0.000447; label("Plasma additive residual error (mg/L)") # Supp Table 6: Add Error 0.000447 (26)
    propSd_Clung <- 0.432; label("Uninvolved-lung proportional residual error (fraction)") # Supp Table 6: Lung Prop 43.2%
    propSd_Clesion <- 0.423; label("Cellular-lesion proportional residual error (fraction)") # Supp Table 6: Cellular Prop 42.3%
    propSd_Ccaseum <- 0.467; label("Caseum proportional residual error (fraction)") # Supp Table 6: Caseum Prop 46.7%
  })

  model({
    ka <- exp(lka + etalka)
    clint <- exp(lclint)
    km <- exp(lkm)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    ke0_lung <- exp(lke0_lung)
    kp_lung <- exp(lkp_lung)
    ke0_lesion <- exp(lke0_lesion)
    kp_lesion <- exp(lkp_lesion)
    ke0_caseum <- exp(lke0_caseum)
    kp_caseum <- exp(lkp_caseum)

    k12 <- q / vc
    k21 <- q / vp
    f(depot) <- exp(lfdepot + etalfdepot)

    Cc <- central / vc
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - clint * Cc / (1 + Cc / km) - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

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
