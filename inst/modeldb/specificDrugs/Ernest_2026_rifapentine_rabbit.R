Ernest_2026_rifapentine_rabbit <- function() {
  description <- "Preclinical (rabbit, New Zealand White, Mycobacterium tuberculosis HN878-infected). Rifapentine (RPT) plasma-to-lesion site-of-disease PK: a one-compartment oral plasma model (transit-compartment absorption with two transit compartments, linear clearance) driving three site-of-disease effect compartments -- uninvolved lung, cellular lesion, and caseum. Each tissue state holds a concentration and equilibrates with plasma by Ernest 2026 Eq. 1, d/dt(C_tissue) = ke0_tissue * (kp_tissue * Cc - C_tissue), so the steady-state tissue:plasma ratio is the partition coefficient kp_tissue. Part of a rabbit-to-human translational framework for predicting anti-TB site-of-disease exposure."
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
    depot = list(analyte = "rifapentine", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "rifapentine", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "rifapentine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "rifapentine", units = "mg", specimen = "plasma", verified = TRUE),
    lung = list(analyte = "rifapentine", units = "mg/L", specimen = "tissue", verified = TRUE),
    lesion = list(analyte = "rifapentine", units = "mg/L", specimen = "tissue", verified = TRUE),
    caseum = list(analyte = "rifapentine", units = "mg/L", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "rabbit (New Zealand White, female)",
    n_subjects = 17L,
    n_studies = 1L,
    age_range = "12-14 weeks",
    weight_range = "2.2-2.6 kg",
    sex_female_pct = 100,
    disease_state = "Pulmonary tuberculosis after nose-only aerosol infection with Mycobacterium tuberculosis HN878; mature cellular and necrotic (caseous) lung lesions at PK sampling (16-20 weeks post-infection)",
    dose_range = "Oral. Plasma PK: 4-100 mg/kg; lesion PK study: 100 mg/kg.",
    regions = "Center for Discovery and Innovation, Hackensack Meridian Health, Nutley, NJ, USA",
    notes = "Plasma PK modeled first in NONMEM 7.5.1 (PsN 5.3.0); plasma parameters then fixed and a site-of-disease effect compartment added per tissue. Bioavailability fixed to 1. Rabbit AUCss0-24h at 100 mg/kg = 364 mg*h/L (Supplementary Table 5). Two transit compartments are modeled as depot -(ktr)-> transit1 -(ktr)-> transit2 -(ka)-> central with ktr = 3/MTT; the summary table reports Ka and MTT separately without specifying the wiring, so this topology is an interpretation (AUC is invariant to it for linear PK)."
  )

  ini({
    lka <- log(0.33); label("Absorption rate constant, last-transit-to-central (1/h)") # Supp Table 6: Ka 0.33 (92)
    lmtt <- log(0.699); label("Mean transit time (h)") # Supp Table 6: MTT 0.699 (56)
    lcl <- log(0.69); label("Plasma clearance CL/F (L/h)") # Supp Table 6: CL 0.69 (13)
    lvc <- log(10.1); label("Central volume of distribution Vc/F (L)") # Supp Table 6: Vc 10.1 (34)

    lke0_lung <- log(0.53); label("Plasma-to-uninvolved-lung equilibration rate (1/h)") # Supp Table 6: Lung Kpl 0.53 (2744)
    lkp_lung <- log(1.33); label("Uninvolved-lung:plasma partition coefficient (unitless)") # Supp Table 6: Lung PC 1.33 (286)
    lke0_lesion <- log(0.82); label("Plasma-to-cellular-lesion equilibration rate (1/h)") # Supp Table 6: Cellular Kpl 0.82 (188)
    lkp_lesion <- log(1.99); label("Cellular-lesion:plasma partition coefficient (unitless)") # Supp Table 6: Cellular PC 1.99 (16)
    lke0_caseum <- log(0.134); label("Plasma-to-caseum equilibration rate (1/h)") # Supp Table 6: Caseum Kpl 0.134 (122)
    lkp_caseum <- log(0.536); label("Caseum:plasma partition coefficient (unitless)") # Supp Table 6: Caseum PC 0.536 (40)

    etalcl ~ 0.104562 # Supp Table 6: CL IIV 33.2% CV
    etalvc ~ 0.179191 # Supp Table 6: Vc IIV 44.3% CV

    propSd <- 0.236; label("Plasma proportional residual error (fraction)") # Supp Table 6: Prop Error 23.6%
    propSd_Clung <- 0.411; label("Uninvolved-lung proportional residual error (fraction)") # Supp Table 6: Lung Prop 41.1%
    propSd_Clesion <- 0.214; label("Cellular-lesion proportional residual error (fraction)") # Supp Table 6: Cellular Prop 21.4%
    propSd_Ccaseum <- 0.377; label("Caseum proportional residual error (fraction)") # Supp Table 6: Caseum Prop 37.7%
  })

  model({
    ka <- exp(lka)
    mtt <- exp(lmtt)
    ktr <- 3 / mtt # (n+1)/MTT with n = 2 transit compartments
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
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ka * transit2
    d/dt(central) <- ka * transit2 - kel * central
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
