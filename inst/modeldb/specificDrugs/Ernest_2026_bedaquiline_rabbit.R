Ernest_2026_bedaquiline_rabbit <- function() {
  description <- "Preclinical (rabbit, New Zealand White, Mycobacterium tuberculosis HN878-infected). Bedaquiline (BDQ) parent plasma-to-lesion site-of-disease PK: a two-compartment oral plasma model (transit-compartment absorption with one transit compartment, linear clearance) driving three site-of-disease effect compartments -- uninvolved lung, cellular lesion, and caseum, each with between-animal variability on its partition coefficient. Each tissue state holds a concentration and equilibrates with plasma by Ernest 2026 Eq. 1, d/dt(C_tissue) = ke0_tissue * (kp_tissue * Cc - C_tissue), so the steady-state tissue:plasma ratio is the partition coefficient kp_tissue. The paper additionally reports an M2 metabolite sub-model; see the vignette for why it is not packaged. Part of a rabbit-to-human translational framework for predicting anti-TB site-of-disease exposure."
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
    depot = list(analyte = "bedaquiline", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "bedaquiline", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "bedaquiline", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "bedaquiline", units = "mg", specimen = "plasma", verified = TRUE),
    lung = list(analyte = "bedaquiline", units = "mg/L", specimen = "tissue", verified = TRUE),
    lesion = list(analyte = "bedaquiline", units = "mg/L", specimen = "tissue", verified = TRUE),
    caseum = list(analyte = "bedaquiline", units = "mg/L", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "rabbit (New Zealand White, female)",
    n_subjects = 55L,
    n_studies = 1L,
    age_range = "12-14 weeks",
    weight_range = "2.2-2.6 kg",
    sex_female_pct = 100,
    disease_state = "Pulmonary tuberculosis after nose-only aerosol infection with Mycobacterium tuberculosis HN878; mature cellular and necrotic (caseous) lung lesions at PK sampling (16-20 weeks post-infection)",
    dose_range = "Oral. Plasma PK: 20-160 mg/kg; lesion PK study: 20 mg/kg or 400 mg. Diarylquinolines accumulate slowly into lesions over months.",
    regions = "Center for Discovery and Innovation, Hackensack Meridian Health, Nutley, NJ, USA",
    notes = "Plasma PK modeled first in NONMEM 7.5.1 (PsN 5.3.0); plasma parameters then fixed and a site-of-disease effect compartment added per tissue. Bioavailability fixed to 1. Rabbit AUCss0-24h at 20 mg/kg / 400 mg = 4.5 / 35.8 mg*h/L (Supplementary Table 5). Absorption is depot -(ktr)-> transit1 -(ktr)-> central (one transit compartment, no separate Ka reported)."
  )

  ini({
    lktr <- log(0.41); label("Transit/absorption rate constant (1/h)") # Supp Table 6: Ktr 0.41 (18)
    lcl <- log(11.19); label("Plasma clearance CL/F (L/h)") # Supp Table 6: CL 11.19 (9.8)
    lvc <- log(257.3); label("Central volume of distribution Vc/F (L)") # Supp Table 6: Vc 257.3 (21)
    lq <- log(26.03); label("Intercompartmental clearance Q/F (L/h)") # Supp Table 6: Q 26.03 (62)
    lvp <- log(301.5); label("Peripheral volume of distribution Vp/F (L)") # Supp Table 6: Vp 301.5 (34)

    lke0_lung <- fixed(log(10)); label("Plasma-to-uninvolved-lung equilibration rate (1/h)") # Supp Table 6: Lung Kpl 10 FIX
    lkp_lung <- log(133); label("Uninvolved-lung:plasma partition coefficient (unitless)") # Supp Table 6: Lung PC 133 (14)
    lke0_lesion <- log(0.141); label("Plasma-to-cellular-lesion equilibration rate (1/h)") # Supp Table 6: Cellular Kpl 0.141 (31)
    lkp_lesion <- log(81.3); label("Cellular-lesion:plasma partition coefficient (unitless)") # Supp Table 6: Cellular PC 81.3 (11)
    lke0_caseum <- fixed(log(10)); label("Plasma-to-caseum equilibration rate (1/h)") # Supp Table 6: Caseum Kpl 10 FIX
    lkp_caseum <- log(4.95); label("Caseum:plasma partition coefficient (unitless)") # Supp Table 6: Caseum PC 4.95 (28)

    lfdepot <- fixed(log(1)); label("Bioavailability F (unitless)") # Supp Table 6 footnote: F fixed to 1
    etalfdepot ~ 0.096331 # Supp Table 6: F IIV 31.8% CV
    etalvp ~ 0.283059 # Supp Table 6: Vp IIV 57.2% CV
    etalkp_lung ~ 0.765088 # Supp Table 6: Lung PC IIV 107.2% CV
    etalkp_lesion ~ 0.232812 # Supp Table 6: Cellular PC IIV 51.2% CV
    etalkp_caseum ~ 0.703147 # Supp Table 6: Caseum PC IIV 101% CV

    propSd <- 0.276; label("Plasma proportional residual error (fraction)") # Supp Table 6: Parent Prop Error 27.6%
    propSd_Clung <- 0.577; label("Uninvolved-lung proportional residual error (fraction)") # Supp Table 6: Lung Prop 57.7%
    propSd_Clesion <- 0.402; label("Cellular-lesion proportional residual error (fraction)") # Supp Table 6: Cellular Prop 40.2%
    propSd_Ccaseum <- 0.942; label("Caseum proportional residual error (fraction)") # Supp Table 6: Caseum Prop 94.2%
  })

  model({
    ktr <- exp(lktr)
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp + etalvp)
    ke0_lung <- exp(lke0_lung)
    kp_lung <- exp(lkp_lung + etalkp_lung)
    ke0_lesion <- exp(lke0_lesion)
    kp_lesion <- exp(lkp_lesion + etalkp_lesion)
    ke0_caseum <- exp(lke0_caseum)
    kp_caseum <- exp(lkp_caseum + etalkp_caseum)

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
