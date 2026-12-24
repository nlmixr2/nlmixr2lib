Ernest_2026_sutezolid_rabbit <- function() {
  description <- "Preclinical (rabbit, New Zealand White, Mycobacterium tuberculosis HN878-infected). Sutezolid (SZD, PNU-100480) parent plasma-to-lesion site-of-disease PK: a three-compartment oral plasma model (first-order absorption, linear clearance) driving three site-of-disease effect compartments -- uninvolved lung, cellular lesion, and caseum. Each tissue state holds a concentration and equilibrates with plasma by Ernest 2026 Eq. 1, d/dt(C_tissue) = ke0_tissue * (kp_tissue * Cc - C_tissue), so the steady-state tissue:plasma ratio is the partition coefficient kp_tissue. The paper additionally reports an M1 metabolite sub-model; see the vignette for why it is not packaged. Part of a rabbit-to-human translational framework for predicting anti-TB site-of-disease exposure."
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
    depot = list(analyte = "sutezolid", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "sutezolid", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "sutezolid", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "sutezolid", units = "mg", specimen = "plasma", verified = TRUE),
    lung = list(analyte = "sutezolid", units = "mg/L", specimen = "tissue", verified = TRUE),
    lesion = list(analyte = "sutezolid", units = "mg/L", specimen = "tissue", verified = TRUE),
    caseum = list(analyte = "sutezolid", units = "mg/L", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "rabbit (New Zealand White, female)",
    n_subjects = 43L,
    n_studies = 1L,
    age_range = "12-14 weeks",
    weight_range = "2.2-2.6 kg",
    sex_female_pct = 100,
    disease_state = "Pulmonary tuberculosis after nose-only aerosol infection with Mycobacterium tuberculosis HN878; mature cellular and necrotic (caseous) lung lesions at PK sampling (16-20 weeks post-infection)",
    dose_range = "Oral (plus 5 mg/kg IV). Plasma PK: 50-500 mg; lesion PK study: 65 mg/kg, 100 mg or 500 mg.",
    regions = "Center for Discovery and Innovation, Hackensack Meridian Health, Nutley, NJ, USA",
    notes = "Plasma PK modeled first in NONMEM 7.5.1 (PsN 5.3.0); plasma parameters then fixed and a site-of-disease effect compartment added per tissue. Rabbit AUCss0-24h at 65 mg/kg / 100 mg / 500 mg = 5.5 / 3.4 / 16.8 mg*h/L (Supplementary Table 5). The reported between-occasion variability on F (45.6% CV) is carried on the eta for F and behaves as between-animal variability without an occasion column (see vignette)."
  )

  ini({
    lka <- log(0.24); label("Absorption rate constant (1/h)") # Supp Table 6: Ka 0.24 (8.3)
    lcl <- log(15.35); label("Plasma clearance CL/F (L/h)") # Supp Table 6: CL 15.35 (24)
    lvc <- log(1.61); label("Central volume of distribution Vc/F (L)") # Supp Table 6: Vc 1.61 (35)
    lq <- log(26.5); label("Intercompartmental clearance Q1/F to peripheral1 (L/h)") # Supp Table 6: Q1 26.5 (40)
    lvp <- log(3.63); label("Peripheral1 volume of distribution Vp1/F (L)") # Supp Table 6: Vp1 3.63 (51)
    lq2 <- log(4.13); label("Intercompartmental clearance Q2/F to peripheral2 (L/h)") # Supp Table 6: Q2 4.13 (30)
    lvp2 <- log(272.3); label("Peripheral2 volume of distribution Vp2/F (L)") # Supp Table 6: Vp2 272.3 (65)
    lfdepot <- log(0.52); label("Bioavailability F (unitless)") # Supp Table 6: F 0.52 (25)

    lke0_lung <- log(0.13); label("Plasma-to-uninvolved-lung equilibration rate (1/h)") # Supp Table 6: Lung Kpl 0.13 (31)
    lkp_lung <- log(0.44); label("Uninvolved-lung:plasma partition coefficient (unitless)") # Supp Table 6: Lung PC 0.44 (21)
    lke0_lesion <- log(0.24); label("Plasma-to-cellular-lesion equilibration rate (1/h)") # Supp Table 6: Cellular Kpl 0.24 (20)
    lkp_lesion <- log(0.51); label("Cellular-lesion:plasma partition coefficient (unitless)") # Supp Table 6: Cellular PC 0.51 (22)
    lke0_caseum <- log(0.53); label("Plasma-to-caseum equilibration rate (1/h)") # Supp Table 6: Caseum Kpl 0.53 (53)
    lkp_caseum <- log(0.66); label("Caseum:plasma partition coefficient (unitless)") # Supp Table 6: Caseum PC 0.66 (26)

    etalcl ~ 0.272771 # Supp Table 6: CL IIV 56.0% CV
    etalfdepot ~ 0.188913 # Supp Table 6: F IOV 45.6% CV (carried as eta on F; see vignette)

    propSd <- 0.978; label("Plasma proportional residual error (fraction)") # Supp Table 6: Parent Prop Error 97.8%
    propSd_Clung <- 1.03; label("Uninvolved-lung proportional residual error (fraction)") # Supp Table 6: Lung Prop 103%
    propSd_Clesion <- 1.12; label("Cellular-lesion proportional residual error (fraction)") # Supp Table 6: Cellular Prop 112%
    propSd_Ccaseum <- 0.734; label("Caseum proportional residual error (fraction)") # Supp Table 6: Caseum Prop 73.4%
    addSd_Ccaseum <- 0.046; label("Caseum additive residual error (mg/L)") # Supp Table 6: Caseum Add Error 0.046 (34) mg/kg
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    q2 <- exp(lq2)
    vp2 <- exp(lvp2)
    ke0_lung <- exp(lke0_lung)
    kp_lung <- exp(lkp_lung)
    ke0_lesion <- exp(lke0_lesion)
    kp_lesion <- exp(lkp_lesion)
    ke0_caseum <- exp(lke0_caseum)
    kp_caseum <- exp(lkp_caseum)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2
    f(depot) <- exp(lfdepot + etalfdepot)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1 - k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2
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
    Ccaseum ~ prop(propSd_Ccaseum) + add(addSd_Ccaseum)
  })
}
