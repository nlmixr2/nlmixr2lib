Ernest_2026_tbaj587_rabbit <- function() {
  description <- "Preclinical (rabbit, New Zealand White, Mycobacterium tuberculosis HN878-infected). TBAJ-587 parent plasma-to-lesion site-of-disease PK: a two-compartment oral plasma model (transit-compartment absorption with one transit compartment, linear clearance) driving three site-of-disease effect compartments -- uninvolved lung, cellular lesion, and caseum. Each tissue state holds a concentration and equilibrates with plasma by Ernest 2026 Eq. 1, d/dt(C_tissue) = ke0_tissue * (kp_tissue * Cc - C_tissue), so the steady-state tissue:plasma ratio is the partition coefficient kp_tissue. The paper additionally reports an M3 metabolite sub-model; see the vignette for why it is not packaged. Part of a rabbit-to-human translational framework for predicting anti-TB site-of-disease exposure."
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
    depot = list(analyte = "TBAJ-587", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "TBAJ-587", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "TBAJ-587", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "TBAJ-587", units = "mg", specimen = "plasma", verified = TRUE),
    lung = list(analyte = "TBAJ-587", units = "mg/L", specimen = "tissue", verified = TRUE),
    lesion = list(analyte = "TBAJ-587", units = "mg/L", specimen = "tissue", verified = TRUE),
    caseum = list(analyte = "TBAJ-587", units = "mg/L", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "rabbit (New Zealand White, female)",
    n_subjects = 23L,
    n_studies = 1L,
    age_range = "12-14 weeks",
    weight_range = "2.2-2.6 kg",
    sex_female_pct = 100,
    disease_state = "Pulmonary tuberculosis after nose-only aerosol infection with Mycobacterium tuberculosis HN878; mature cellular and necrotic (caseous) lung lesions at PK sampling (16-20 weeks post-infection)",
    dose_range = "Oral. Plasma PK: 5-500 mg; lesion PK study: 30 mg or 300 mg. Diarylquinolines accumulate slowly into lesions over months.",
    regions = "Center for Discovery and Innovation, Hackensack Meridian Health, Nutley, NJ, USA",
    notes = "Plasma PK modeled first in NONMEM 7.5.1 (PsN 5.3.0); plasma parameters then fixed and a site-of-disease effect compartment added per tissue. Bioavailability fixed to 1. Rabbit AUCss0-24h at 30 mg / 300 mg = 4.2 / 42.1 mg*h/L (Supplementary Table 5). Absorption is depot -(ktr)-> transit1 -(ktr)-> central (one transit compartment, no separate Ka reported)."
  )

  ini({
    lktr <- log(0.283); label("Transit/absorption rate constant (1/h)") # Supp Table 6: Ktr 0.283 (18)
    lcl <- log(7.12); label("Plasma clearance CL/F (L/h)") # Supp Table 6: CL 7.12 (13)
    lvc <- log(89.4); label("Central volume of distribution Vc/F (L)") # Supp Table 6: Vc 89.4 (12)
    lq <- log(13.46); label("Intercompartmental clearance Q/F (L/h)") # Supp Table 6: Q 13.46 (31)
    lvp <- log(182.3); label("Peripheral volume of distribution Vp/F (L)") # Supp Table 6: Vp 182.3 (30)

    lke0_lung <- log(10.4); label("Plasma-to-uninvolved-lung equilibration rate (1/h)") # Supp Table 6: Lung Kpl 10.4 (<0.1)
    lkp_lung <- log(89.8); label("Uninvolved-lung:plasma partition coefficient (unitless)") # Supp Table 6: Lung PC 89.8 (13)
    lke0_lesion <- log(13.2); label("Plasma-to-cellular-lesion equilibration rate (1/h)") # Supp Table 6: Cellular Kpl 13.2 (0.1)
    lkp_lesion <- log(129); label("Cellular-lesion:plasma partition coefficient (unitless)") # Supp Table 6: Cellular PC 129 (10)
    lke0_caseum <- log(0.016); label("Plasma-to-caseum equilibration rate (1/h)") # Supp Table 6: Caseum Kpl 0.016 (30)
    lkp_caseum <- log(7.58); label("Caseum:plasma partition coefficient (unitless)") # Supp Table 6: Caseum PC 7.58 (19)

    lfdepot <- fixed(log(1)); label("Bioavailability F (unitless)") # Supp Table 6 footnote: F fixed to 1
    etalfdepot ~ 0.340584 # Supp Table 6: F IIV 63.7% CV

    propSd <- 0.473; label("Plasma proportional residual error (fraction)") # Supp Table 6: Parent Prop Error 47.3%
    propSd_Clung <- 1.23; label("Uninvolved-lung proportional residual error (fraction)") # Supp Table 6: Lung Prop 123%
    propSd_Clesion <- 0.349; label("Cellular-lesion proportional residual error (fraction)") # Supp Table 6: Cellular Prop 34.9%
    propSd_Ccaseum <- 1.334; label("Caseum proportional residual error (fraction)") # Supp Table 6: Caseum Prop 133.4%
  })

  model({
    ktr <- exp(lktr)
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

    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(central) <- ktr * transit1 - kel * central - k12 * central + k21 * peripheral1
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
    Ccaseum ~ prop(propSd_Ccaseum)
  })
}
