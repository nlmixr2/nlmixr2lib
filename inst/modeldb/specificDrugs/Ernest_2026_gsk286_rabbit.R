Ernest_2026_gsk286_rabbit <- function() {
  description <- "Preclinical (rabbit, New Zealand White, Mycobacterium tuberculosis HN878-infected). GSK2556286 (GSK-286) plasma-to-lesion site-of-disease PK: a two-compartment oral plasma model (transit-compartment absorption with one transit compartment, Michaelis-Menten saturable elimination) driving three site-of-disease effect compartments -- uninvolved lung, cellular lesion, and caseum. Each tissue state holds a concentration and equilibrates with plasma by Ernest 2026 Eq. 1, d/dt(C_tissue) = ke0_tissue * (kp_tissue * Cc - C_tissue), so the steady-state tissue:plasma ratio is the partition coefficient kp_tissue. Part of a rabbit-to-human translational framework for predicting anti-TB site-of-disease exposure."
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
    depot = list(analyte = "GSK-286", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "GSK-286", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "GSK-286", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "GSK-286", units = "mg", specimen = "plasma", verified = TRUE),
    lung = list(analyte = "GSK-286", units = "mg/L", specimen = "tissue", verified = TRUE),
    lesion = list(analyte = "GSK-286", units = "mg/L", specimen = "tissue", verified = TRUE),
    caseum = list(analyte = "GSK-286", units = "mg/L", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "rabbit (New Zealand White, female)",
    n_subjects = 13L,
    n_studies = 1L,
    age_range = "12-14 weeks",
    weight_range = "2.2-2.6 kg",
    sex_female_pct = 100,
    disease_state = "Pulmonary tuberculosis after nose-only aerosol infection with Mycobacterium tuberculosis HN878; mature cellular and necrotic (caseous) lung lesions at PK sampling (16-20 weeks post-infection)",
    dose_range = "Oral (plus 2.5 mg/kg IV). Plasma PK: 50 mg/kg; lesion PK study: 2.5 mg/kg IV and 100 mg/kg oral. No clinical population PK model is available for GSK-286.",
    regions = "Center for Discovery and Innovation, Hackensack Meridian Health, Nutley, NJ, USA",
    notes = "Plasma PK modeled first in NONMEM 7.5.1 (PsN 5.3.0) with saturable (Michaelis-Menten) elimination; plasma parameters then fixed and a site-of-disease effect compartment added per tissue. Rabbit AUCss0-24h at 2.5/100 mg/kg = 0.01/2.6 mg*h/L (Supplementary Table 5). The single transit compartment is modeled as depot -(ktr)-> transit1 -(ka)-> central with ktr = 2/MTT (interpretation)."
  )

  ini({
    lka <- log(6.38); label("Absorption rate constant, transit-to-central (1/h)") # Supp Table 6: Ka 6.38 (89)
    lmtt <- log(2.81); label("Mean transit time (h)") # Supp Table 6: MTT 2.81 (19)
    lclint <- log(76.9); label("Intrinsic clearance CLint/F (L/h)") # Supp Table 6: CL 76.9 (35)
    lkm <- log(0.05); label("Michaelis-Menten concentration Km (mg/L)") # Supp Table 6: Km 0.05 (45)
    lvc <- log(16.6); label("Central volume of distribution Vc/F (L)") # Supp Table 6: Vc 16.6 (42)
    lq <- log(1.64); label("Intercompartmental clearance Q/F (L/h)") # Supp Table 6: Q 1.64 (18)
    lvp <- log(1.05e5); label("Peripheral volume of distribution Vp/F (L)") # Supp Table 6: Vp 1.05E5 (37)
    lfdepot <- log(0.12); label("Bioavailability F (unitless)") # Supp Table 6: F 0.12 (19)

    lke0_lung <- log(0.39); label("Plasma-to-uninvolved-lung equilibration rate (1/h)") # Supp Table 6: Lung Kpl 0.39 (6.2)
    lkp_lung <- log(1.62); label("Uninvolved-lung:plasma partition coefficient (unitless)") # Supp Table 6: Lung PC 1.62 (15)
    lke0_lesion <- log(0.30); label("Plasma-to-cellular-lesion equilibration rate (1/h)") # Supp Table 6: Cellular Kpl 0.30 (3.6)
    lkp_lesion <- log(1.31); label("Cellular-lesion:plasma partition coefficient (unitless)") # Supp Table 6: Cellular PC 1.31 (11)
    lke0_caseum <- log(0.11); label("Plasma-to-caseum equilibration rate (1/h)") # Supp Table 6: Caseum Kpl 0.11 (11)
    lkp_caseum <- log(1.99); label("Caseum:plasma partition coefficient (unitless)") # Supp Table 6: Caseum PC 1.99 (9.8)

    etalfdepot ~ 0.027183 # Supp Table 6: F IIV 16.6% CV
    etalvc ~ 1.215387 # Supp Table 6: Vc IIV 154% CV
    etalmtt ~ 0.024967 # Supp Table 6: MTT IIV 15.9% CV

    propSd <- 0.740; label("Plasma proportional residual error (fraction)") # Supp Table 6: Prop Error 74.0%
    propSd_Clung <- 1.14; label("Uninvolved-lung proportional residual error (fraction)") # Supp Table 6: Lung Prop 114%
    propSd_Clesion <- 1.14; label("Cellular-lesion proportional residual error (fraction)") # Supp Table 6: Cellular Prop 114%
    propSd_Ccaseum <- 0.445; label("Caseum proportional residual error (fraction)") # Supp Table 6: Caseum Prop 44.5%
  })

  model({
    ka <- exp(lka)
    mtt <- exp(lmtt + etalmtt)
    ktr <- 2 / mtt # (n+1)/MTT with n = 1 transit compartment
    clint <- exp(lclint)
    km <- exp(lkm)
    vc <- exp(lvc + etalvc)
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
    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ka * transit1
    d/dt(central) <- ka * transit1 - clint * Cc / (1 + Cc / km) - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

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
