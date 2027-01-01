Cote_2024_lambdacyhalothrin_3pba_tk <- function() {
  description <- paste(
    "Toxicokinetic (multi-compartment, human). Model of the pyrethroid",
    "insecticide lambda-cyhalothrin (LCT) and its urinary biomarker 3-PBA",
    "(3-phenoxybenzoic acid). 3-PBA is a common metabolite of many pyrethroids",
    "and is NOT specific to LCT, so the companion CFMP model",
    "(Cote_2024_lambdacyhalothrin_cfmp_tk) is the one the paper uses for",
    "dose-reconstruction; this file carries the identical structure with the",
    "3-PBA-specific transfer rates for completeness. LCT enters by three routes",
    "(oral GI depot, dermal skin-surface depot, inhaled respiratory-tract",
    "depot), distributes between a lumped blood/tissue pool and a slowly-",
    "returning storage pool, and is biotransformed from blood to 3-PBA",
    "(observed) and to non-monitored metabolites, with a parallel in-skin",
    "metabolism path. 3-PBA is excreted to urine (the biomarker) and feces.",
    "Parameters are the geometric means across the seven orally- and four",
    "dermally-exposed volunteers of Khemiri et al. (2017, 2018); no between-",
    "subject or residual variability is encoded (the model is deterministic and",
    "simulated, not estimated). Mass is conserved on a molar basis. See the",
    "vignette for the geometric-mean aggregation, the fixed inhalation rate and",
    "the dermal 6 h skin-wash."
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
      "urine state is the cumulative urinary 3-PBA excretion and qu is the",
      "urinary 3-PBA excretion rate (amount/h); the vignette expresses both",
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
      analyte = "3-PBA formed inside skin structures",
      units = "pmol/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    met_body = list(
      analyte = "3-PBA body burden",
      units = "pmol/kg",
      specimen = "whole blood",
      verified = TRUE
    ),
    met_nonmon = list(
      analyte = "non-monitored metabolites derived from the 3-PBA pathway",
      units = "pmol/kg",
      specimen = "whole blood",
      verified = TRUE
    ),
    urine = list(
      analyte = "3-PBA (cumulative urinary excretion)",
      units = "pmol/kg",
      specimen = "urine",
      verified = TRUE
    ),
    feces = list(
      analyte = "3-PBA (cumulative fecal excretion)",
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
      "(oral/LCT parameters over 7 volunteers, dermal parameters over 4). 3-PBA",
      "is not specific to LCT; the paper reconstructed doses from CFMP instead."
    )
  )

  ini({
    # --- LCT absorption (shared with the CFMP model) ---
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
    # Table 3 kDDin geometric mean over the 4 dermal volunteers (5E-4 to 9E-4 1/h).
    k_skin_surface_skin_internal <- 0.00054772
    label("Dermal absorption rate of LCT to internal skin structures (1/h)")
    # Internal skin -> blood, Table 3 kDinB geometric mean (0.03-0.49 1/h).
    k_skin_internal_blood <- 0.10899
    label("Transfer rate of LCT from internal skin structures to blood (1/h)")

    # --- LCT distribution (shared with the CFMP model) ---
    # Blood -> storage tissue, Table 2 kBS geometric mean (0.05-0.29 1/h).
    k_blood_storage <- 0.10557
    label("Transfer rate of LCT from blood to storage tissue (1/h)")
    # Storage tissue -> blood (slow return), Table 2 kSB geometric mean
    # (0.002-0.08 1/h).
    k_storage_blood <- 0.031183
    label("Transfer rate of LCT from storage tissue to blood (1/h)")

    # --- 3-PBA formation and elimination ---
    # Hybrid biotransformation of blood LCT to 3-PBA, Table 2 kBM_3PBA geometric
    # mean (0.09-1.3 1/h).
    k_blood_met_body <- 0.43161
    label("Biotransformation rate of LCT to 3-PBA from blood (1/h)")
    # Biotransformation of blood LCT to non-monitored metabolites of the 3-PBA
    # pathway, Table 2 kBM_NO_3PBA geometric mean (0.13-0.95 1/h).
    k_blood_met_nonmon <- 0.4909
    label("Biotransformation rate of LCT to non-monitored metabolites (3-PBA pathway) (1/h)")
    # Biotransformation of internal-skin LCT to 3-PBA within the skin, Table 3
    # kDinMD_3PBA geometric mean (0.03-0.13 1/h).
    k_skin_internal_met_skin <- 0.056965
    label("Biotransformation rate of LCT to 3-PBA in internal skin structures (1/h)")
    # Internal-skin LCT to non-monitored metabolites, Table 3 kDinM_NO_3PBA
    # geometric mean (1E-4 to 2E-4 1/h).
    k_skin_internal_met_nonmon <- 0.00014142
    label("Biotransformation rate of LCT to non-monitored metabolites in skin (3-PBA pathway) (1/h)")
    # 3-PBA formed in skin -> 3-PBA body burden, Table 3 kMDM_3PBA geometric
    # mean (1E-4 to 0.10 1/h).
    k_met_skin_met_body <- 0.00066874
    label("Transfer rate of 3-PBA from internal skin structures to the body (1/h)")
    # 3-PBA body burden -> urine (biomarker), Table 2 kMU_3PBA geometric mean
    # (0.06-0.13 1/h).
    k_met_body_urine <- 0.094383
    label("Transfer rate of 3-PBA from the body to urine (1/h)")
    # 3-PBA body burden -> feces, Table 2 kMF_3PBA geometric mean (0.01-0.06 1/h).
    k_met_body_feces <- 0.028523
    label("Transfer rate of 3-PBA from the body to feces (1/h)")

    # --- Bioavailability (shared with the CFMP model) ---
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
    # to in-skin 3-PBA and to non-monitored metabolites.
    d/dt(skin_internal) <- k_skin_surface_skin_internal * skin_surface -
      (k_skin_internal_blood + k_skin_internal_met_skin + k_skin_internal_met_nonmon) * skin_internal

    # 3-PBA formed within the skin, transferred to the body burden.
    d/dt(met_skin) <- k_skin_internal_met_skin * skin_internal - k_met_skin_met_body * met_skin

    # 3-PBA body burden: formed from blood and from in-skin 3-PBA; excreted to
    # urine and feces.
    d/dt(met_body) <- k_blood_met_body * blood + k_met_skin_met_body * met_skin - (k_met_body_urine + k_met_body_feces) * met_body

    # Non-monitored metabolites (mass-balance sink).
    d/dt(met_nonmon) <- k_blood_met_nonmon * blood + k_skin_internal_met_nonmon * skin_internal

    # Cumulative urinary and fecal 3-PBA excretion.
    d/dt(urine) <- k_met_body_urine * met_body
    d/dt(feces) <- k_met_body_feces * met_body

    # Oral bioavailability (absorbed fraction of the administered oral dose).
    f(gi) <- fabs_oral

    # Urinary 3-PBA excretion rate (the modeled biomarker, amount/h).
    qu <- k_met_body_urine * met_body
  })
}
