Vanhove_2021_thr149_rabbit <- function() {
  description <- paste(
    "Preclinical (rabbit). Three-compartment sequential pharmacokinetic model for THR-149",
    "(a ~1.7 kDa bicyclic peptide plasma kallikrein inhibitor) in New Zealand White rabbits",
    "following intravitreal (IVT) or intravenous (IV) administration (Vanhove et al. 2021,",
    "J Pharmacokinet Pharmacodyn). Drug dosed into the vitreous humor (vitreous, apparent",
    "volume VD,VH) transfers first-order at rate k1 (ktr) into an intermediate ocular-tissues",
    "transit compartment (transit1, no defined volume), then absorbs first-order at rate k2",
    "(ka) into the systemic plasma compartment (central, volume VD,syst = 0.51 L/kg * WT),",
    "from which it is eliminated first-order at rate k3 (kel). IV doses enter central",
    "directly. Parameters were fitted sequentially by nonlinear regression (GraphPad Prism",
    "5.02) to pooled rabbit IVT vitreous PK, IV plasma PK, and bilateral IVT-to-plasma PK",
    "data; no inter-individual variability or residual-error SD was estimated."
  )
  reference <- paste(
    "Vanhove M, Noppen B, Wagner JM, Van Bergen T, Barbeaux P, Stitt AW.",
    "Systemic exposure following intravitreal administration of therapeutic agents:",
    "an integrated pharmacokinetic approach. 1. THR-149.",
    "J Pharmacokinet Pharmacodyn. 2021;48(6):825-836.",
    "doi:10.1007/s10928-021-09773-w. PMID: 34302260. PMCID: PMC8604835.",
    "Human forward-scaled projection from the same paper: see modellib('Vanhove_2021_thr149_human')."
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
        "(Table 1 VD,syst = 0.51 L/kg). Rabbit weights in the source studies were",
        "1.7-2.0 kg (IVT vitreous PK and IV plasma PK) and average 3.1 kg (bilateral",
        "IVT-to-plasma PK; Methods)."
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
    species = "rabbit (New Zealand White)",
    n_subjects = NA_integer_,
    n_studies = 3L,
    age_range = "10 weeks (IVT vitreous PK), 12 weeks (IV plasma PK), 14-16 weeks (IVT plasma PK)",
    weight_range = "1.7-2.0 kg (IVT vitreous PK and IV plasma PK); average 3.1 kg (IVT plasma PK)",
    sex_female_pct = NA_real_,
    disease_state = "Healthy New Zealand White (NZW) rabbits",
    dose_range = paste(
      "IVT vitreous PK: single bilateral 125 ug/eye (0.125 mg/eye; 50 uL of 2.5 mg/mL);",
      "IV plasma PK: single 5 mg/kg via marginal ear vein (n = 8, males and females);",
      "IVT plasma PK: single bilateral 0.125, 0.25, 0.375, 0.5, or 1 mg/eye (0.25-2 mg total/animal)."
    ),
    regions = "Belgium (KU Leuven animal facility); LC-MS/MS plasma bioanalysis in The Netherlands (Charles River Discovery, Groningen)",
    notes = paste(
      "Three separate NZW rabbit studies (Methods): (1) IVT vitreous PK in male rabbits",
      "(n = 3/time point at 1, 4, 8, 24, 48, 96, 168 h, 21 rabbits total, eyes assayed",
      "separately by HPLC); (2) IV plasma PK in n = 8 male/female rabbits (sparse blood",
      "sampling at 0.5, 2, 4 h for 4 rabbits and 1, 3, 6 h for 4 rabbits, LC-MS); (3)",
      "IVT-to-plasma PK in male rabbits across 5 bilateral doses (sampling at 0.5, 1, 4,",
      "8, 24 h, LC-MS/MS; total animal count not stated). Typical-value nonlinear",
      "regression model (GraphPad Prism 5.02); no IIV or residual-error SD reported.",
      "Parameter uncertainty reported as 95% CIs in Table 1."
    )
  )

  ini({
    # Vitreal disposition from single-dose rabbit IVT PK (Eq. 1, Fig. 1, Table 1)
    lkel_vitreous <- log(0.0195); label("Vitreous-to-ocular-tissues elimination rate constant k1 (1/h)") # Table 1 row 'k1 (h-1)' = 0.0195 [95% CI 0.0177-0.0214]
    lv_vitreous <- log(1.66); label("Vitreal apparent volume of distribution VD,VH (mL)") # Table 1 row 'VD,VH (mL)' = 1.66 [95% CI 1.46-1.92]

    # Ocular-tissues transit to systemic circulation from global fit to bilateral IVT plasma PK (Eq. 13, Fig. 5b, Table 1)
    lka <- log(0.056); label("Ocular-tissues-to-systemic transfer rate constant k2 (1/h)") # Table 1 row 'k2 (h-1)' = 0.056 [95% CI 0.049-0.063]

    # Systemic disposition from single-dose rabbit IV PK (Eq. 4, Fig. 2, Table 1)
    lkel <- log(0.64); label("Systemic first-order elimination rate constant k3 (1/h)") # Table 1 row 'k3 (h-1)' = 0.64 [95% CI 0.55-0.73]
    lvc <- log(0.51); label("Systemic volume of distribution per kg body weight VD,syst (L/kg)") # Table 1 row 'VD,syst (L/kg)' = 0.51 [95% CI 0.40-0.73]
  })

  model({
    # 1. Structural parameters (typical-value model; no IIV reported in Vanhove 2021)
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
    # For bilateral IVT dosing, pass the total dose across both eyes into vitreous
    # (assuming identical, additive elimination from each eye per Results).
    d/dt(vitreous) <- -kel_vitreous * vitreous
    d/dt(transit1) <- kel_vitreous * vitreous - ka * transit1
    d/dt(central) <- ka * transit1 - kel * central

    # 3. Concentrations (ng/mL)
    # vitreous amount in mg, v_vitreous in mL: (mg / mL) * 1e6 = ng/mL.
    # Cvit is exact for unilateral IVT dosing (1 eye); for bilateral dosing with total
    # dose in vitreous, per-eye vitreal concentration is Cvit / 2.
    # central amount in mg, vc in L: (mg / L) * 1000 = ng/mL.
    Cvit <- vitreous / v_vitreous * 1e6
    Cc <- central / vc * 1000
  })
}
