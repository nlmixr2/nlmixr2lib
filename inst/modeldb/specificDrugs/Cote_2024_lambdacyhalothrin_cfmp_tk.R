Cote_2024_lambdacyhalothrin_cfmp_tk <- function() {
  description <- paste(
    "Toxicokinetic (multi-compartment, human). Model of the pyrethroid",
    "insecticide lambda-cyhalothrin (LCT) and its LCT-specific urinary",
    "biomarker CFMP (cis-3-(2-chloro-3,3,3-trifluoroprop-1-en-1-yl)-2,2-",
    "dimethylcyclopropanecarboxylic acid), built for biomonitoring",
    "dose-reconstruction in agricultural workers rather than for",
    "target-tissue dosimetry. LCT enters by three routes (oral GI depot,",
    "dermal skin-surface depot, inhaled respiratory-tract depot), distributes",
    "between a lumped blood/tissue pool and a slowly-returning storage pool,",
    "and is biotransformed from blood to CFMP (observed) and to non-monitored",
    "metabolites. A dermal sub-model (skin-surface -> internal skin structures)",
    "lets LCT be metabolised to CFMP within the skin via carboxylesterases.",
    "CFMP is excreted to urine (the biomarker) and feces. Parameters are the",
    "geometric means across the seven orally- and four dermally-exposed",
    "volunteers of Khemiri et al. (2017, 2018), each volunteer fit by 1000-set",
    "Monte-Carlo least-squares; no between-subject or residual variability is",
    "encoded (the model is deterministic and simulated, not estimated). Mass is",
    "conserved on a molar basis. A companion file",
    "Cote_2024_lambdacyhalothrin_3pba_tk carries the same structure for the",
    "non-specific 3-PBA biomarker. See the vignette for the geometric-mean",
    "aggregation, the fixed inhalation rate and the dermal 6 h skin-wash."
  )
  reference <- paste(
    "Cote J, Bossou YM, Bouchard M.",
    "Toxicokinetic model of the pyrethroid pesticide lambda-cyhalothrin, main",
    "exposure route and dose reconstruction predictions in agricultural workers.",
    "PLoS One. 2024;19(10):e0309803. doi:10.1371/journal.pone.0309803.",
    "Parameters fit to Khemiri et al. (2017) Toxicol Lett 276:115-121 (oral) and",
    "Khemiri et al. (2018) Toxicol Lett 296:132-138 (dermal);",
    "evaluated against Bossou et al. (2022) Arch Toxicol 96(9):2465-2486.",
    sep = " "
  )
  vignette <- "Cote_2024_lambdacyhalothrin"
  paper_specific_parameters <- c(
    "fabs_oral",
    "kabs_inh",
    "kabs_oral",
    "k_blood_met_body",
    "k_blood_met_nonmon",
    "k_blood_storage",
    "k_skin_surface_skin_internal",
    "k_skin_internal_blood",
    "k_skin_internal_met_skin",
    "k_skin_internal_met_nonmon",
    "k_met_skin_met_body",
    "k_met_body_feces",
    "k_met_body_urine",
    "k_storage_blood"
  )
  units <- list(
    time = "h",
    dosing = "pmol",
    concentration = paste(
      "molar amounts per kg body weight (the paper works in pmol/kg bw). The",
      "system is linear, so any consistent molar amount unit may be used. The",
      "urine state is the cumulative urinary CFMP excretion and qu is the",
      "urinary CFMP excretion rate (amount/h); the vignette expresses both",
      "relative to the administered molar LCT dose."
    )
  )

  # The user doses the nominal LCT amount into the oral (gi), dermal
  # (skin_surface) and/or inhaled (respiratory) depots; oral bioavailability
  # f() applies the absorbed fraction, dermal absorption emerges from the slow
  # skin-surface -> internal-skin transfer, and inhalation is taken as complete.
  dosing <- c("gi", "skin_surface", "respiratory")

  paper_specific_compartments <- c(
    "skin_surface",
    "skin_internal",
    "gi",
    "respiratory",
    "blood",
    "storage",
    "met_skin",
    "met_body",
    "met_nonmon",
    "urine",
    "feces"
  )

  compartmentData <- list(
    skin_surface = list(
      analyte = "lambda-cyhalothrin (parent) at the skin surface",
      units = "pmol/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    skin_internal = list(
      analyte = "lambda-cyhalothrin (parent) inside skin structures",
      units = "pmol/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    gi = list(
      analyte = "lambda-cyhalothrin (parent) in the gastrointestinal lumen",
      units = "pmol/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    respiratory = list(
      analyte = "lambda-cyhalothrin (parent) in the respiratory tract",
      units = "pmol/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    blood = list(
      analyte = "lambda-cyhalothrin (parent) in blood and tissues in equilibrium with blood",
      units = "pmol/kg",
      specimen = "whole blood",
      verified = TRUE
    ),
    storage = list(
      analyte = "lambda-cyhalothrin (parent) retained in storage tissue",
      units = "pmol/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    met_skin = list(
      analyte = "CFMP formed inside skin structures",
      units = "pmol/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    met_body = list(
      analyte = "CFMP body burden",
      units = "pmol/kg",
      specimen = "whole blood",
      verified = TRUE
    ),
    met_nonmon = list(
      analyte = "non-monitored metabolites derived from the CFMP pathway",
      units = "pmol/kg",
      specimen = "whole blood",
      verified = TRUE
    ),
    urine = list(
      analyte = "CFMP (cumulative urinary excretion)",
      units = "pmol/kg",
      specimen = "urine",
      verified = TRUE
    ),
    feces = list(
      analyte = "CFMP (cumulative fecal excretion)",
      units = "pmol/kg",
      specimen = "faeces",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 7L,
    n_studies = 2L,
    age_range = "20-41 years",
    weight_range = "53-93 kg (mean 70 kg)",
    sex_female_pct = 43,
    disease_state = "healthy adult volunteers (controlled oral and dermal exposure)",
    dose_range = "single oral 0.025 mg/kg bw; single dermal 0.25 mg/kg bw (Matador 120EC applied to 40 cm2 for 6 h)",
    regions = "Canada (Quebec)",
    notes = paste(
      "Structural and transfer parameters were determined by deterministic",
      "1000-set Monte-Carlo least-squares fits to the individual blood and",
      "urinary CFMP and 3-PBA time courses in n=7 volunteers exposed orally",
      "(Khemiri et al. 2017) and n=4 of 6 volunteers exposed dermally (Khemiri",
      "et al. 2018; two volunteers had levels too low to model). Typical values",
      "in this file are the geometric means across those per-volunteer fits",
      "(oral/LCT parameters over 7 volunteers, dermal parameters over 4). The",
      "model was evaluated against urinary CFMP in n=87 strawberry farmworkers",
      "(Bossou et al. 2022)."
    )
  )

  ini({
    # --- LCT absorption ---
    # Oral absorption rate (GI -> blood), Table 2 kabs_oral geometric mean over
    # the 7 volunteers (per-volunteer means 0.89-2.3 1/h).
    kabs_oral <- 1.323
    label("Oral absorption rate constant of LCT (1/h)")
    # Inhalation absorption rate (respiratory tract -> blood). The paper set the
    # lung-to-blood transfer 'very fast ... by default at a half-life of 1 minute':
    # ln(2)/(1/60 h) = 41.6 1/h.
    kabs_inh <- fixed(41.6)
    label("Respiratory absorption rate constant of LCT (1/h)")
    # Dermal absorption into internal skin structures (skin surface -> internal),
    # Table 3 kDDin geometric mean over the 4 dermal volunteers (5E-4 to 9E-4 1/h);
    # very slow, which drives the low dermal absorption fraction.
    k_skin_surface_skin_internal <- 0.00054772
    label("Dermal absorption rate of LCT to internal skin structures (1/h)")
    # Internal skin -> blood, Table 3 kDinB geometric mean (0.03-0.49 1/h).
    k_skin_internal_blood <- 0.10899
    label("Transfer rate of LCT from internal skin structures to blood (1/h)")

    # --- LCT distribution ---
    # Blood -> storage tissue, Table 2 kBS geometric mean (0.05-0.29 1/h).
    k_blood_storage <- 0.10557
    label("Transfer rate of LCT from blood to storage tissue (1/h)")
    # Storage tissue -> blood (slow return; biphasic elimination), Table 2 kSB
    # geometric mean (0.002-0.08 1/h).
    k_storage_blood <- 0.031183
    label("Transfer rate of LCT from storage tissue to blood (1/h)")

    # --- CFMP formation and elimination ---
    # Hybrid biotransformation of blood LCT to CFMP, Table 2 kBM_CFMP geometric
    # mean (0.03-0.50 1/h).
    k_blood_met_body <- 0.1397
    label("Biotransformation rate of LCT to CFMP from blood (1/h)")
    # Biotransformation of blood LCT to non-monitored metabolites of the CFMP
    # pathway, Table 2 kBM_NO_CFMP geometric mean (0.03-1.5 1/h).
    k_blood_met_nonmon <- 0.36835
    label("Biotransformation rate of LCT to non-monitored metabolites (CFMP pathway) (1/h)")
    # Biotransformation of internal-skin LCT to CFMP within the skin, Table 3
    # kDinMD_CFMP geometric mean (0.004-0.10 1/h).
    k_skin_internal_met_skin <- 0.032237
    label("Biotransformation rate of LCT to CFMP in internal skin structures (1/h)")
    # Internal-skin LCT to non-monitored metabolites, Table 3 kDinM_NO_CFMP
    # geometric mean (1E-4 to 3E-4 1/h).
    k_skin_internal_met_nonmon <- 0.00013161
    label("Biotransformation rate of LCT to non-monitored metabolites in skin (CFMP pathway) (1/h)")
    # CFMP formed in skin -> CFMP body burden, Table 3 kMDM_CFMP geometric mean
    # (1E-4 to 0.08 1/h).
    k_met_skin_met_body <- 0.0053963
    label("Transfer rate of CFMP from internal skin structures to the body (1/h)")
    # CFMP body burden -> urine (biomarker), Table 2 kMU_CFMP geometric mean
    # (0.22-0.60 1/h).
    k_met_body_urine <- 0.31655
    label("Transfer rate of CFMP from the body to urine (1/h)")
    # CFMP body burden -> feces, Table 2 kMF_CFMP geometric mean (0.002-0.13 1/h).
    k_met_body_feces <- 0.016462
    label("Transfer rate of CFMP from the body to feces (1/h)")

    # --- Bioavailability ---
    # Oral absorption fraction of LCT, Table 2 fabs_oral geometric mean
    # (0.79-0.96).
    fabs_oral <- 0.89277
    label("Oral absorption fraction of LCT (fraction)")
  })

  model({
    # LCT parent, three input routes feeding a lumped blood/tissue pool.
    # S2 Appendix matrix (homogeneous linear system X' = A X); inputs enter the
    # depot compartments as doses.
    d/dt(skin_surface) <- -k_skin_surface_skin_internal * skin_surface
    d/dt(gi) <- -kabs_oral * gi
    d/dt(respiratory) <- -kabs_inh * respiratory

    # Blood/tissue pool: oral, inhaled and internal-skin absorption in; storage
    # exchange; loss by transfer to storage and biotransformation.
    d/dt(blood) <- kabs_oral * gi + kabs_inh * respiratory +
      k_storage_blood * storage + k_skin_internal_blood * skin_internal -
      (k_blood_storage + k_blood_met_body + k_blood_met_nonmon) * blood

    # Slowly-returning storage tissue (gives the biphasic elimination).
    d/dt(storage) <- k_blood_storage * blood - k_storage_blood * storage

    # Internal skin structures: LCT absorbed from the surface, lost to blood,
    # to in-skin CFMP and to non-monitored metabolites.
    d/dt(skin_internal) <- k_skin_surface_skin_internal * skin_surface -
      (k_skin_internal_blood + k_skin_internal_met_skin + k_skin_internal_met_nonmon) * skin_internal

    # CFMP formed within the skin, transferred to the body burden.
    d/dt(met_skin) <- k_skin_internal_met_skin * skin_internal - k_met_skin_met_body * met_skin

    # CFMP body burden: formed from blood and from in-skin CFMP; excreted to
    # urine and feces.
    d/dt(met_body) <- k_blood_met_body * blood + k_met_skin_met_body * met_skin - (k_met_body_urine + k_met_body_feces) * met_body

    # Non-monitored metabolites (mass-balance sink).
    d/dt(met_nonmon) <- k_blood_met_nonmon * blood + k_skin_internal_met_nonmon * skin_internal

    # Cumulative urinary and fecal CFMP excretion.
    d/dt(urine) <- k_met_body_urine * met_body
    d/dt(feces) <- k_met_body_feces * met_body

    # Oral bioavailability (absorbed fraction of the administered oral dose).
    f(gi) <- fabs_oral

    # Urinary CFMP excretion rate (the modeled biomarker, amount/h).
    qu <- k_met_body_urine * met_body
  })
}
