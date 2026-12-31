Vanhove_2021_thr149_human <- function() {
  description <- paste(
    "Forward-scaled human projection of the three-compartment sequential pharmacokinetic",
    "model for THR-149 (a ~1.7 kDa bicyclic peptide plasma kallikrein inhibitor) following",
    "intravitreal (IVT) or intravenous (IV) administration (Vanhove et al. 2021, J Pharmacokinet",
    "Pharmacodyn). Structure is identical to the preclinical rabbit model (vitreous -> ocular",
    "tissues transit1 -> systemic central), with every parameter projected to human rather",
    "than fitted to human data: vitreal clearance scaled from rabbit by CL_human =",
    "1.41 * CL_rabbit + 0.04 mL/h (Eq. 18), vitreal distribution volume scaled proportionally",
    "to human vitreous volume (4.36 mL vs 1.15 mL rabbit; Eq. 19) giving k1 = 0.014 1/h,",
    "ocular-tissues transfer rate k2 = 0.056 1/h assumed identical to rabbit, systemic",
    "volume VD,syst = 0.51 L/kg assumed identical to rabbit (35.7 L, reported as 36 L, at",
    "70 kg), and systemic elimination k3 = 0.20 1/h calculated from human GFR (120 mL/min",
    "at 70 kg). Typical-value simulator; no IIV or residual error."
  )
  reference <- paste(
    "Vanhove M, Noppen B, Wagner JM, Van Bergen T, Barbeaux P, Stitt AW.",
    "Systemic exposure following intravitreal administration of therapeutic agents:",
    "an integrated pharmacokinetic approach. 1. THR-149.",
    "J Pharmacokinet Pharmacodyn. 2021;48(6):825-836.",
    "doi:10.1007/s10928-021-09773-w. PMID: 34302260. PMCID: PMC8604835.",
    "Rabbit parameters this projection scales from: see modellib('Vanhove_2021_thr149_rabbit')."
  )
  vignette <- "Vanhove_2021_thr149"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- c("vitreous", "central")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear weight scaling of systemic distribution volume: vc = exp(lvc) * WT",
        "(0.51 L/kg). Reference adult weight in Vanhove 2021 ('Extrapolation to human'",
        "and Fig. 8 caption) is 70 kg, giving vc = 35.7 L (rounded to 36 L in Fig. 8",
        "caption) and matching the paper's predicted AUC0-inf of 17.5 ng*h/mL after",
        "125 ug unilateral IVT."
      ),
      source_name = "body weight"
    )
  )

  compartmentData <- list(
    vitreous = list(analyte = "THR-149", units = "mg", specimen = "vitreous", verified = TRUE),
    transit1 = list(analyte = "THR-149", units = "mg", specimen = "tissue", verified = TRUE),
    central = list(analyte = "THR-149", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 0L,
    age_range = "adult (reference 70 kg individual)",
    weight_range = "70 kg reference body weight (Extrapolation to human and Fig. 8 caption)",
    sex_female_pct = NA_real_,
    disease_state = "Diabetic macular edema (forward clinical projection; no human PK data fitted)",
    dose_range = "125 ug (0.125 mg) unilateral IVT injection (highest clinical dose simulated in Fig. 8)",
    regions = NA_character_,
    notes = paste(
      "FORWARD INTERSPECIES PROJECTION, NOT A FIT TO HUMAN DATA. Every parameter in ini()",
      "is wrapped in fixed(). Scaled from the rabbit model (Vanhove_2021_thr149_rabbit)",
      "using the rabbit-to-human vitreal clearance regression (Eq. 18, citing del Amo and",
      "Urtti 2015), vitreous-volume ratio 4.36/1.15 mL (Eq. 19), conserved k2 and VD,syst",
      "(0.51 L/kg), and human renal clearance at GFR = 120 mL/min for a 70 kg adult (Eq. 6).",
      "Predicted plasma exposure after 125 ug unilateral IVT: Cmax = 0.15 ng/mL at Tmax =",
      "39 h, AUC0-inf = 17.5 (ng/mL)*h (Results, Extrapolation to human, Fig. 8)."
    )
  )

  ini({
    # All parameters are interspecies projections or assumed constants (not fitted to human data)
    lkel_vitreous <- fixed(log(0.014)); label("Projected human vitreous-to-ocular-tissues elimination rate constant k1 (1/h)") # Results 'Extrapolation to human' and Fig. 8 caption: k1 = 0.014 h-1 (t1/2 = 51 h; from Eqs. 3, 18, 19)
    lv_vitreous <- fixed(log(6.294)); label("Projected human vitreal apparent volume of distribution VD,VH (mL)") # Results Eq. 19: 1.66 mL * (4.36 mL / 1.15 mL) = 6.2936 mL
    lka <- fixed(log(0.056)); label("Ocular-tissues-to-systemic transfer rate constant k2, assumed equal to rabbit (1/h)") # Results 'Extrapolation to human' and Fig. 8 caption: k2 = 0.056 h-1 (conserved from rabbit Table 1)
    lkel <- fixed(log(0.20)); label("Projected human systemic first-order elimination rate constant k3 (1/h)") # Results 'Extrapolation to human' and Fig. 8 caption: k3 = 0.20 h-1 (from GFR 120 mL/min at 70 kg and VD,syst 0.51 L/kg via Eq. 6)
    lvc <- fixed(log(0.51)); label("Systemic volume of distribution per kg body weight VD,syst, assumed equal to rabbit (L/kg)") # Results 'Extrapolation to human' and Fig. 8 caption: 0.51 L/kg (35.7 L, reported as 36 L, at 70 kg)
  })

  model({
    # 1. Structural parameters (typical-value interspecies projection; no IIV)
    kel_vitreous <- exp(lkel_vitreous)
    v_vitreous <- exp(lv_vitreous)
    ka <- exp(lka)
    kel <- exp(lkel)
    vc <- exp(lvc) * WT

    # 2. ODE system (Vanhove 2021 Eq. syst. 2 and Fig. 4b)
    # Compartments:
    #   vitreous (paper: A, vitreous humor; IVT dosing compartment)
    #   transit1 (paper: B, ocular tissues transit compartment; no defined volume)
    #   central  (paper: C, systemic plasma compartment; IV dosing compartment)
    d/dt(vitreous) <- -kel_vitreous * vitreous
    d/dt(transit1) <- kel_vitreous * vitreous - ka * transit1
    d/dt(central) <- ka * transit1 - kel * central

    # 3. Concentrations (ng/mL)
    # vitreous amount in mg, v_vitreous in mL: (mg / mL) * 1e6 = ng/mL.
    # central amount in mg, vc in L: (mg / L) * 1000 = ng/mL.
    Cvit <- vitreous / v_vitreous * 1e6
    Cc <- central / vc * 1000
  })
}
