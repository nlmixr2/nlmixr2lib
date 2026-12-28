Ernest_2026_tbaj876_rabbit <- function() {
  description <- "Preclinical (rabbit, New Zealand White, Mycobacterium tuberculosis HN878-infected). TBAJ-876 (sorfequiline) parent plasma-to-lesion site-of-disease PK: a two-compartment oral plasma model (transit-compartment absorption with two transit compartments, Michaelis-Menten saturable elimination) driving three site-of-disease effect compartments -- uninvolved lung, cellular lesion, and caseum. Each tissue state holds a concentration and equilibrates with plasma by Ernest 2026 Eq. 1, d/dt(C_tissue) = ke0_tissue * (kp_tissue * Cc - C_tissue), so the steady-state tissue:plasma ratio is the partition coefficient kp_tissue. The paper additionally reports an M3 metabolite sub-model; see the vignette for why it is not packaged. Part of a rabbit-to-human translational framework for predicting anti-TB site-of-disease exposure."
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
    depot = list(analyte = "TBAJ-876", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "TBAJ-876", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "TBAJ-876", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "TBAJ-876", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "TBAJ-876", units = "mg", specimen = "plasma", verified = TRUE),
    lung = list(analyte = "TBAJ-876", units = "mg/L", specimen = "tissue", verified = TRUE),
    lesion = list(analyte = "TBAJ-876", units = "mg/L", specimen = "tissue", verified = TRUE),
    caseum = list(analyte = "TBAJ-876", units = "mg/L", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "rabbit (New Zealand White, female)",
    n_subjects = 42L,
    n_studies = 1L,
    age_range = "12-14 weeks",
    weight_range = "2.2-2.6 kg",
    sex_female_pct = 100,
    disease_state = "Pulmonary tuberculosis after nose-only aerosol infection with Mycobacterium tuberculosis HN878; mature cellular and necrotic (caseous) lung lesions at PK sampling (16-20 weeks post-infection)",
    dose_range = "Oral. Plasma PK: 5-150 mg/kg; lesion PK study: 12.5 mg or 125 mg. Diarylquinolines accumulate slowly into lesions over months.",
    regions = "Center for Discovery and Innovation, Hackensack Meridian Health, Nutley, NJ, USA",
    notes = "Plasma PK modeled first in NONMEM 7.5.1 (PsN 5.3.0) with saturable (Michaelis-Menten) elimination; plasma parameters then fixed and a site-of-disease effect compartment added per tissue. Bioavailability fixed to 1. Rabbit AUCss0-24h at 12.5 mg / 125 mg = 0.37 / 12.2 mg*h/L (Supplementary Table 5). Two transit compartments are modeled as depot -(ktr)-> transit1 -(ktr)-> transit2 -(ka)-> central with ktr = 3/MTT (interpretation)."
  )

  ini({
    lka <- log(1.39); label("Absorption rate constant, last-transit-to-central (1/h)") # Supp Table 6: Ka 1.39 (21)
    lmtt <- log(1.43); label("Mean transit time (h)") # Supp Table 6: MTT 1.43 (10)
    lclint <- log(37.3); label("Intrinsic clearance CLint/F (L/h)") # Supp Table 6: CLint 37.3 (11)
    lkm <- log(0.195); label("Michaelis-Menten concentration Km (mg/L)") # Supp Table 6: Km 0.195 (39)
    lvc <- log(207.2); label("Central volume of distribution Vc/F (L)") # Supp Table 6: Vc 207.2 (18)
    lq <- log(40.4); label("Intercompartmental clearance Q/F (L/h)") # Supp Table 6: Q 40.4 (10)
    lvp <- log(1324); label("Peripheral volume of distribution Vp/F (L)") # Supp Table 6: Vp 1324 (22)

    lke0_lung <- log(0.15); label("Plasma-to-uninvolved-lung equilibration rate (1/h)") # Supp Table 6: Lung Kpl 0.15 (16)
    lkp_lung <- log(106.7); label("Uninvolved-lung:plasma partition coefficient (unitless)") # Supp Table 6: Lung PC 106.7 (4.9)
    lke0_lesion <- log(0.08); label("Plasma-to-cellular-lesion equilibration rate (1/h)") # Supp Table 6: Cellular Kpl 0.08 (9.6)
    lkp_lesion <- log(145.8); label("Cellular-lesion:plasma partition coefficient (unitless)") # Supp Table 6: Cellular PC 145.8 (2.8)
    lke0_caseum <- log(0.03); label("Plasma-to-caseum equilibration rate (1/h)") # Supp Table 6: Caseum Kpl 0.03 (28)
    lkp_caseum <- log(4.82); label("Caseum:plasma partition coefficient (unitless)") # Supp Table 6: Caseum PC 4.82 (19)

    lfdepot <- fixed(log(1)); label("Bioavailability F (unitless)") # Supp Table 6 footnote: F fixed to 1
    etalclint ~ 0.085628 # Supp Table 6: CLint IIV 29.9% CV

    propSd <- 0.515; label("Plasma proportional residual error (fraction)") # Supp Table 6: Parent Prop Error 51.5%
    propSd_Clung <- 0.648; label("Uninvolved-lung proportional residual error (fraction)") # Supp Table 6: Lung Prop 64.8%
    propSd_Clesion <- 0.535; label("Cellular-lesion proportional residual error (fraction)") # Supp Table 6: Cellular Prop 53.5%
    addSd_Ccaseum <- 0.628; label("Caseum additive residual error (mg/L)") # Supp Table 6: Caseum Add Error 0.628 (13) mg/kg
  })

  model({
    ka <- exp(lka)
    mtt <- exp(lmtt)
    ktr <- 3 / mtt # (n+1)/MTT with n = 2 transit compartments
    clint <- exp(lclint + etalclint)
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
    f(depot) <- exp(lfdepot)

    Cc <- central / vc
    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ka * transit2
    d/dt(central) <- ka * transit2 - clint * Cc / (1 + Cc / km) - k12 * central + k21 * peripheral1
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
    Ccaseum ~ add(addSd_Ccaseum)
  })
}
