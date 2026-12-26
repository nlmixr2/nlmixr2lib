Cote_2014_cypermethrin_tk <- function() {
  description <- paste(
    "Toxicokinetic (multi-compartment, human). A single shared TK model for",
    "the pyrethroid insecticides cypermethrin and permethrin and their common",
    "urinary biomarkers cis-DCCA, trans-DCCA and 3-PBA, built for biomonitoring",
    "dose-reconstruction rather than for target-tissue dosimetry. The cis- and",
    "trans- isomers of the parent compound are tracked separately: each is",
    "absorbed (oral GI depot and/or dermal skin depot), distributes between a",
    "lumped blood pool and a slowly-returning storage-tissue pool, and is",
    "metabolised from blood. cis-DCCA and trans-DCCA arise from the cis- and",
    "trans- parent respectively; 3-PBA arises in parallel from both isomers.",
    "Parameters were derived by deterministic best-fit (MathCad) to the Woollen",
    "et al. (1992) individual and average urinary-excretion time courses after a",
    "single oral (3.3 mg) and dermal (31 mg) dose of cypermethrin in volunteers,",
    "and the identical set reproduces permethrin urinary data (Tomalik-Scharte",
    "et al. 2005). No between-subject or residual variability: the model is",
    "deterministic and is simulated, not estimated. Mass is conserved on a molar",
    "basis. The metabolite states track the identifiable urinary excretion RATE",
    "(qu_* = kMU * metabolite body burden) and its cumulative integral (urine_*);",
    "the paper's individual kBM / kMU / kMF are not separately identifiable, only",
    "their product omega = kBM*kMU and the sum kelim = kMU+kMF, so the model is",
    "parameterised in those. Inhalation (an input route in the paper's concept",
    "figure) is omitted because no respiratory absorption rate is reported. See",
    "the vignette for the Table 2 dermal-absorption transposition and the omega",
    "derivation."
  )
  reference <- paste(
    "Cote J, Bonvalot Y, Carrier G, Lapointe C, Fuhr U, Tomalik-Scharte D,",
    "Wachall B, Bouchard M.",
    "A novel toxicokinetic modeling of cypermethrin and permethrin and their",
    "metabolites in humans for dose reconstruction from biomarker data.",
    "PLoS One. 2014;9(2):e88517. doi:10.1371/journal.pone.0088517.",
    "Parameters fit to Woollen et al. (1992) Xenobiotica 22(8):983-993;",
    "evaluated against Tomalik-Scharte et al. (2005) Toxicol Lett 162(2-3):119-126.",
    sep = " "
  )
  vignette <- "Cote_2014_cypermethrin_tk"
  paper_specific_parameters <- c(
    "fderm_cis",
    "fderm_trans",
    "kaderm_cis",
    "kaderm_trans",
    "kaoral_cis",
    "kaoral_trans",
    "kbs_cis",
    "kbs_trans",
    "kelim_3pba",
    "kelim_cisdcca",
    "kelim_transdcca",
    "ksb_cis",
    "ksb_trans",
    "w_3pba",
    "w_cisdcca",
    "w_transdcca"
  )
  units <- list(
    time = "h",
    dosing = "umol",
    concentration = paste(
      "molar amounts (umol): urine_* states are cumulative urinary biomarker",
      "excretion and qu_* states are urinary excretion rates (umol/h). The",
      "vignette expresses both as % of the administered molar dose."
    )
  )

  # Dosing compartments: the user doses the nominal parent amount (per isomer)
  # into the oral and/or dermal depots; bioavailability f() applies the
  # absorbed fraction.
  dosing <- c("oral_cis", "oral_trans", "skin_cis", "skin_trans")

  paper_specific_compartments <- c(
    "oral_cis",
    "oral_trans",
    "skin_cis",
    "skin_trans",
    "blood_cis",
    "blood_trans",
    "storage_cis",
    "storage_trans",
    "qu_cisdcca",
    "qu_transdcca",
    "qu_3pba",
    "urine_cisdcca",
    "urine_transdcca",
    "urine_3pba"
  )

  compartmentData <- list(
    oral_cis = list(
      analyte = "cis-cypermethrin or cis-permethrin (parent)",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    oral_trans = list(
      analyte = "trans-cypermethrin or trans-permethrin (parent)",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    skin_cis = list(
      analyte = "cis-cypermethrin or cis-permethrin (parent)",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    skin_trans = list(
      analyte = "trans-cypermethrin or trans-permethrin (parent)",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    blood_cis = list(
      analyte = "cis-cypermethrin or cis-permethrin (parent)",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    blood_trans = list(
      analyte = "trans-cypermethrin or trans-permethrin (parent)",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    storage_cis = list(
      analyte = "cis-cypermethrin or cis-permethrin (parent)",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    storage_trans = list(
      analyte = "trans-cypermethrin or trans-permethrin (parent)",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    qu_cisdcca = list(
      analyte = "cis-DCCA (urinary excretion rate)",
      units = "umol/h",
      specimen = "urine",
      verified = TRUE
    ),
    qu_transdcca = list(
      analyte = "trans-DCCA (urinary excretion rate)",
      units = "umol/h",
      specimen = "urine",
      verified = TRUE
    ),
    qu_3pba = list(analyte = "3-PBA (urinary excretion rate)", units = "umol/h", specimen = "urine", verified = TRUE),
    urine_cisdcca = list(
      analyte = "cis-DCCA (cumulative urinary excretion)",
      units = "umol",
      specimen = "urine",
      verified = TRUE
    ),
    urine_transdcca = list(
      analyte = "trans-DCCA (cumulative urinary excretion)",
      units = "umol",
      specimen = "urine",
      verified = TRUE
    ),
    urine_3pba = list(
      analyte = "3-PBA (cumulative urinary excretion)",
      units = "umol",
      specimen = "urine",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 6L,
    n_studies = 1L,
    disease_state = "healthy adult volunteers (model development); scabies patients included in the external permethrin evaluation",
    dose_range = "single oral 3.3 mg or dermal 31 mg cypermethrin (50:50 cis:trans); the model also supports repeated and multi-route exposure",
    regions = "not stated",
    notes = paste(
      "Structural and transfer parameters were determined by deterministic",
      "best-fit to the individual and average urinary-excretion time courses of",
      "cis-DCCA, trans-DCCA and 3-PBA in n=6 volunteers given a single oral dose",
      "and n=6 given a single dermal dose of cypermethrin (4 overlapping",
      "subjects) reported by Woollen et al. (1992). Model evaluation used the",
      "permethrin dermal data of Tomalik-Scharte et al. (2005) in healthy",
      "volunteers and scabies patients (n=6 per group)."
    )
  )

  ini({
    # Oral absorption rate constants (Woollen oral fit). Table 2:
    # trans faster than cis, consistent with the paper's stated biology.
    kaoral_cis <- 0.317; label("Oral absorption rate constant, cis-isomer (1/h)") # Table 2 'kabs_oral_cis' mean 0.317 (range 0.310-0.473)
    kaoral_trans <- 0.457; label("Oral absorption rate constant, trans-isomer (1/h)") # Table 2 'kabs_oral_trans' mean 0.457 (range 0.320-0.671)

    # Dermal absorption rate constants. The Table 2 rows are transposed: the
    # Model-inferences text gives '0.033/0.047 h-1 (cis/trans)' and the paper's
    # repeated biology has trans absorbing faster, so cis=0.033, trans=0.047.
    # This assignment reproduces the paper's own dermal 12/24 h recovery
    # fractions and 31.2 h half-recovery time (see vignette Errata).
    kaderm_cis <- 0.033; label("Dermal absorption rate constant, cis-isomer (1/h)") # Model-inferences text '0.033' (cis); Table 2 'kabs_dermal_trans' row (transposed)
    kaderm_trans <- 0.047; label("Dermal absorption rate constant, trans-isomer (1/h)") # Model-inferences text '0.047' (trans); Table 2 'kabs_dermal_cis' row (transposed)

    # Blood -> storage-tissue transfer (fast in).
    kbs_cis <- 3.20; label("Blood to storage-tissue transfer rate, cis-isomer (1/h)") # Table 2 'kBS_cis' mean 3.20 (range 0.457-10.4)
    kbs_trans <- 10.4; label("Blood to storage-tissue transfer rate, trans-isomer (1/h)") # Table 2 'kBS_trans' mean 10.4 (range 10.4-20.8)

    # Storage-tissue -> blood release (slow out; slower for the more lipophilic cis).
    ksb_cis <- 0.041; label("Storage-tissue to blood release rate, cis-isomer (1/h)") # Table 2 'kSB_cis' mean 0.041 (range 0.045-0.141)
    ksb_trans <- 0.072; label("Storage-tissue to blood release rate, trans-isomer (1/h)") # Table 2 'kSB_trans' mean 0.072 (range 0.058-0.186)

    # Total metabolism rate from blood (kmetabolism = kBM + kBM_not_observed).
    kmet_cis <- 13.9; label("Total metabolism rate from blood, cis-isomer (1/h)") # Table 2 'kmetabolism_cis' mean 13.9 (range 2.08-6.93)
    kmet_trans <- 20.8; label("Total metabolism rate from blood, trans-isomer (1/h)") # Table 2 'kmetabolism_trans' mean 20.8 (range 8.32-41.6)

    # Total metabolite elimination rate (kelim = kMU + kMF).
    kelim_cisdcca <- 0.184; label("Total elimination rate of cis-DCCA (1/h)") # Table 2 '(kelim_cis)' mean 0.184 (range 0.277-0.462)
    kelim_transdcca <- 0.157; label("Total elimination rate of trans-DCCA (1/h)") # Table 2 '(kelim_trans)' mean 0.157 (range 0.157-0.650)
    kelim_3pba <- 0.095; label("Total elimination rate of 3-PBA (1/h)") # Table 2 '(kelim_3PBA)' mean 0.095 (range 0.095-0.462)

    # omega = kBM*kMU: the product of the blood->metabolite formation rate and
    # the metabolite->urine excretion rate, the amplitude constant of the
    # urinary biomarker curves. kBM and kMU are not separately identifiable;
    # omega is derived from the reported asymptotic urinary fraction via the
    # model's exact mass-balance identity
    #   omega = (urinary fraction of total dose) * kelim * kmet / (absorbed isomer fraction of dose),
    # with oral fabs 0.80 and a 50:50 cis:trans dose (absorbed isomer fraction 0.40).
    w_cisdcca <- 0.6081; label("cis-DCCA formation x excretion product kBM*kMU; derived (1/h^2)") # 0.0951*0.184*13.9/0.4; Table 2 '% related to omega_cis' 9.51%
    w_transdcca <- 1.5022; label("trans-DCCA formation x excretion product kBM*kMU; derived (1/h^2)") # 0.184*0.157*20.8/0.4; Table 2 '% related to omega_trans' 18.4%
    w_3pba <- 0.2553; label("3-PBA formation x excretion product kBM*kMU; derived (1/h^2)") # 0.129*0.095/(0.8*(0.5/13.9+0.5/20.8)); Table 2 '% related to omega_3PBA' 12.9%

    # Bioavailable (absorbed) fractions.
    foral <- fixed(0.80); label("Oral absorption fraction, both isomers (fraction)") # Results text 'average oral absorption fraction was fixed to 0.80'
    fderm_cis <- 0.0125; label("Dermal absorption fraction, cis-isomer (fraction)") # Table 2 'fabs_dermal_cis' 1.25% (range 0.85-1.99%)
    fderm_trans <- 0.0082; label("Dermal absorption fraction, trans-isomer (fraction)") # Table 2 'fabs_dermal_trans' 0.820% (range 0.63-1.23%)
  })

  model({
    # Parent isomers: oral (GI) and dermal (skin) depots feed a lumped blood
    # pool; a storage-tissue pool exchanges with blood and produces the slow
    # terminal phase; blood is cleared by metabolism. Appendix S1 eqs 2-6.
    d/dt(oral_cis) <- -kaoral_cis * oral_cis
    d/dt(oral_trans) <- -kaoral_trans * oral_trans
    d/dt(skin_cis) <- -kaderm_cis * skin_cis
    d/dt(skin_trans) <- -kaderm_trans * skin_trans

    d/dt(blood_cis) <- kaoral_cis * oral_cis + kaderm_cis * skin_cis +
      ksb_cis * storage_cis - (kbs_cis + kmet_cis) * blood_cis
    d/dt(blood_trans) <- kaoral_trans * oral_trans + kaderm_trans * skin_trans +
      ksb_trans * storage_trans - (kbs_trans + kmet_trans) * blood_trans

    d/dt(storage_cis) <- kbs_cis * blood_cis - ksb_cis * storage_cis
    d/dt(storage_trans) <- kbs_trans * blood_trans - ksb_trans * storage_trans

    # Metabolite urinary excretion RATE states (qu = kMU * body burden).
    # Appendix S1 eqs 8-9 recast so the identifiable product omega = kBM*kMU
    # and the sum kelim appear directly. 3-PBA is formed from both isomers.
    d/dt(qu_cisdcca) <- w_cisdcca * blood_cis - kelim_cisdcca * qu_cisdcca
    d/dt(qu_transdcca) <- w_transdcca * blood_trans - kelim_transdcca * qu_transdcca
    d/dt(qu_3pba) <- w_3pba * (blood_cis + blood_trans) - kelim_3pba * qu_3pba

    # Cumulative urinary excretion (Appendix S1 eq 9 integrated).
    d/dt(urine_cisdcca) <- qu_cisdcca
    d/dt(urine_transdcca) <- qu_transdcca
    d/dt(urine_3pba) <- qu_3pba

    # Bioavailable fraction per route and isomer (goral/gdermal carry the
    # absorbed amount into the depot).
    f(oral_cis) <- foral
    f(oral_trans) <- foral
    f(skin_cis) <- fderm_cis
    f(skin_trans) <- fderm_trans
  })
}
