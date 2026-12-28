Ernest_2026_clofazimine_rabbit <- function() {
  description <- "Preclinical (rabbit, New Zealand White, Mycobacterium tuberculosis HN878-infected). Clofazimine (CFZ) plasma-to-lesion site-of-disease PK: a one-compartment oral plasma model (transit-compartment absorption with one transit compartment, linear clearance) driving three site-of-disease effect compartments -- uninvolved lung, cellular lesion, and caseum. Each tissue state holds a concentration and equilibrates with plasma by Ernest 2026 Eq. 1, d/dt(C_tissue) = ke0_tissue * (kp_tissue * Cc - C_tissue), so the steady-state tissue:plasma ratio is the partition coefficient kp_tissue. Part of a rabbit-to-human translational framework for predicting anti-TB site-of-disease exposure."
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
    depot = list(analyte = "clofazimine", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "clofazimine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "clofazimine", units = "mg", specimen = "plasma", verified = TRUE),
    lung = list(analyte = "clofazimine", units = "mg/L", specimen = "tissue", verified = TRUE),
    lesion = list(analyte = "clofazimine", units = "mg/L", specimen = "tissue", verified = TRUE),
    caseum = list(analyte = "clofazimine", units = "mg/L", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "rabbit (New Zealand White, female)",
    n_subjects = 14L,
    n_studies = 1L,
    age_range = "12-14 weeks",
    weight_range = "2.2-2.6 kg",
    sex_female_pct = 100,
    disease_state = "Pulmonary tuberculosis after nose-only aerosol infection with Mycobacterium tuberculosis HN878; mature cellular and necrotic (caseous) lung lesions at PK sampling (16-20 weeks post-infection)",
    dose_range = "Oral. Plasma PK: 5-20 mg/kg; lesion PK study: 120 mg.",
    regions = "Center for Discovery and Innovation, Hackensack Meridian Health, Nutley, NJ, USA",
    notes = "Plasma PK modeled first in NONMEM 7.5.1 (PsN 5.3.0); plasma parameters then fixed and a site-of-disease effect compartment added per tissue. Bioavailability fixed to 1. Rabbit AUCss0-24h at 120 mg = 7.8 mg*h/L (Supplementary Table 5). The single transit compartment is modeled as depot -(ktr)-> transit1 -(ka)-> central; the summary table reports Ka and Ktr separately without specifying the wiring, so this topology is an interpretation (AUC is invariant to it for linear PK)."
  )

  ini({
    lka <- log(0.37); label("Absorption rate constant, transit-to-central (1/h)") # Supp Table 6: Ka 0.37 (24)
    lktr <- log(0.37); label("Transit rate constant, depot-to-transit (1/h)") # Supp Table 6: Ktr 0.37 (25)
    lcl <- log(15.4); label("Plasma clearance CL/F (L/h)") # Supp Table 6: CL 15.4 (26)
    lvc <- log(647); label("Central volume of distribution Vc/F (L)") # Supp Table 6: Vc 647 (11)

    lke0_lung <- fixed(log(20)); label("Plasma-to-uninvolved-lung equilibration rate (1/h)") # Supp Table 6: Lung Kpl 20 FIX
    lkp_lung <- log(130.4); label("Uninvolved-lung:plasma partition coefficient (unitless)") # Supp Table 6: Lung PC 130.4 (18)
    lke0_lesion <- fixed(log(20)); label("Plasma-to-cellular-lesion equilibration rate (1/h)") # Supp Table 6: Cellular Kpl 20 FIX
    lkp_lesion <- log(235.6); label("Cellular-lesion:plasma partition coefficient (unitless)") # Supp Table 6: Cellular PC 235.6 (19)
    lke0_caseum <- fixed(log(10)); label("Plasma-to-caseum equilibration rate (1/h)") # Supp Table 6: Caseum Kpl 10 FIX
    lkp_caseum <- log(2.07); label("Caseum:plasma partition coefficient (unitless)") # Supp Table 6: Caseum PC 2.07 (48)

    etalcl ~ 0.439576 # Supp Table 6: CL IIV 74.3% CV
    etalvc ~ 0.130264 # Supp Table 6: Vc IIV 37.3% CV

    propSd <- 0.423; label("Plasma proportional residual error (fraction)") # Supp Table 6: Prop Error 42.3%
    propSd_Clung <- 0.762; label("Uninvolved-lung proportional residual error (fraction)") # Supp Table 6: Lung Prop 76.2%
    propSd_Clesion <- 0.695; label("Cellular-lesion proportional residual error (fraction)") # Supp Table 6: Cellular Prop 69.5%
    propSd_Ccaseum <- 2.26; label("Caseum proportional residual error (fraction)") # Supp Table 6: Caseum Prop 226%
  })

  model({
    ka <- exp(lka)
    ktr <- exp(lktr)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    ke0_lung <- exp(lke0_lung)
    kp_lung <- exp(lkp_lung)
    ke0_lesion <- exp(lke0_lesion)
    kp_lesion <- exp(lkp_lesion)
    ke0_caseum <- exp(lke0_caseum)
    kp_caseum <- exp(lkp_caseum)

    kel <- cl / vc

    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ka * transit1
    d/dt(central) <- ka * transit1 - kel * central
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
