Ernest_2026_delamanid_rabbit <- function() {
  description <- "Preclinical (rabbit, New Zealand White, Mycobacterium tuberculosis HN878-infected). Delamanid (DLM) plasma-to-lesion site-of-disease PK: a two-compartment oral plasma model (first-order absorption with an absorption lag, linear clearance) driving three site-of-disease effect compartments -- uninvolved lung, cellular lesion, and caseum. Each tissue state holds a concentration and equilibrates with plasma by Ernest 2026 Eq. 1, d/dt(C_tissue) = ke0_tissue * (kp_tissue * Cc - C_tissue), so the steady-state tissue:plasma ratio is the partition coefficient kp_tissue. Part of a rabbit-to-human translational framework for predicting anti-TB site-of-disease exposure."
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
    depot = list(analyte = "delamanid", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "delamanid", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "delamanid", units = "mg", specimen = "plasma", verified = TRUE),
    lung = list(analyte = "delamanid", units = "mg/L", specimen = "tissue", verified = TRUE),
    lesion = list(analyte = "delamanid", units = "mg/L", specimen = "tissue", verified = TRUE),
    caseum = list(analyte = "delamanid", units = "mg/L", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "rabbit (New Zealand White, female)",
    n_subjects = 26L,
    n_studies = 1L,
    age_range = "12-14 weeks",
    weight_range = "2.2-2.6 kg",
    sex_female_pct = 100,
    disease_state = "Pulmonary tuberculosis after nose-only aerosol infection with Mycobacterium tuberculosis HN878; mature cellular and necrotic (caseous) lung lesions at PK sampling (16-20 weeks post-infection)",
    dose_range = "Oral. Plasma PK: 5 mg/kg; lesion PK study: 5 mg/kg.",
    regions = "Center for Discovery and Innovation, Hackensack Meridian Health, Nutley, NJ, USA",
    notes = "Plasma PK modeled first in NONMEM 7.5.1 (PsN 5.3.0); plasma parameters then fixed and a site-of-disease effect compartment added per tissue. Bioavailability fixed to 1. Rabbit AUCss0-24h at 5 mg/kg = 7.4 mg*h/L (Supplementary Table 5). Clinically DLM is dosed twice daily."
  )

  ini({
    lka <- log(0.10); label("Absorption rate constant (1/h)") # Supp Table 6: Ka 0.10 (20)
    lcl <- log(1.68); label("Plasma clearance CL/F (L/h)") # Supp Table 6: CL 1.68 (12)
    lvc <- log(31.0); label("Central volume of distribution Vc/F (L)") # Supp Table 6: Vc 31.0 (13)
    lq <- log(2.06); label("Intercompartmental clearance Q/F (L/h)") # Supp Table 6: Q 2.06 (28)
    lvp <- log(183.6); label("Peripheral volume of distribution Vp/F (L)") # Supp Table 6: Vp 183.6 (5.5)
    lalag <- log(0.34); label("Absorption lag time (h)") # Supp Table 6: ALAG 0.34 (15)

    lke0_lung <- log(2.63); label("Plasma-to-uninvolved-lung equilibration rate (1/h)") # Supp Table 6: Lung Kpl 2.63 (79)
    lkp_lung <- log(8.11); label("Uninvolved-lung:plasma partition coefficient (unitless)") # Supp Table 6: Lung PC 8.11 (7.9)
    lke0_lesion <- fixed(log(10)); label("Plasma-to-cellular-lesion equilibration rate (1/h)") # Supp Table 6: Cellular Kpl 10 FIX
    lkp_lesion <- log(9.18); label("Cellular-lesion:plasma partition coefficient (unitless)") # Supp Table 6: Cellular PC 9.18 (8.6)
    lke0_caseum <- fixed(log(10)); label("Plasma-to-caseum equilibration rate (1/h)") # Supp Table 6: Caseum Kpl 10 FIX
    lkp_caseum <- log(1.14); label("Caseum:plasma partition coefficient (unitless)") # Supp Table 6: Caseum PC 1.14 (14)

    etalcl ~ 0.158196 # Supp Table 6: CL IIV 41.4% CV
    etalvc ~ 0.319904 # Supp Table 6: Vc IIV 61.4% CV
    etalalag ~ 0.094033 # Supp Table 6: ALAG IIV 31.4% CV

    propSd <- 0.273; label("Plasma proportional residual error (fraction)") # Supp Table 6: Prop Error 27.3%
    addSd <- 0.0011; label("Plasma additive residual error (mg/L)") # Supp Table 6: Add Error 0.0011 (8.9)
    propSd_Clung <- 0.512; label("Uninvolved-lung proportional residual error (fraction)") # Supp Table 6: Lung Prop 51.2%
    propSd_Clesion <- 0.540; label("Cellular-lesion proportional residual error (fraction)") # Supp Table 6: Cellular Prop 54.0%
    propSd_Ccaseum <- 0.570; label("Caseum proportional residual error (fraction)") # Supp Table 6: Caseum Prop 57.0%
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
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

    Cc ~ prop(propSd) + add(addSd)
    Clung ~ prop(propSd_Clung)
    Clesion ~ prop(propSd_Clesion)
    Ccaseum ~ prop(propSd_Ccaseum)
  })
}
