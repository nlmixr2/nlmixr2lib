Ng_2022_encorafenib_mouse_qsp <- function() {
  description <- paste(
    "QSP. Preclinical (mouse). One-dimensional cylindrical Krogh-cylinder spatial PK/PD model of intravenous bolus unlabeled parent encorafenib (10 mg/kg; y1(0) = 160 uM)",
    "penetrating from a tumor capillary (r_capillary = 15 um) into poorly vascularized tumor interstitium (r_krogh = 300 um)",
    "with plasma and interstitial albumin binding, neutral-lipid partitioning, cellular albumin macropinocytosis and catabolism,",
    "and reversible BRAF V600E target engagement (Ng 2022, Fig. 4A and Tables S2-S4).",
    "Encoded with rxode2 native method-of-lines PDE syntax (grid() on normalized radial coordinate u in [0, 1], default nr = 20 shells, 122 ODE states).",
    "Dose by IV bolus into central in uM (160 uM for the 10 mg/kg bolus). Deterministic typical-value model (no IIV, propSd fixed at 0). Requires rxode2 PDE support.",
    sep = " "
  )
  reference <- paste(
    "Ng TSC, Hu H, Kronister S, Lee C, Li R, Gerosa L, Stopka SA, Burgenske DM, Khurana I,",
    "Regan MS, Vallabhaneni S, Putta N, Scott E, Matvey D, Giobbie-Hurder A, Kohler RH,",
    "Sarkaria JN, Parangi S, Sorger PK, Agar NYR, Jacene HA, Sullivan RJ, Buchbinder E,",
    "Mikula H, Weissleder R, Miller MA. (2022). Overcoming differential tumor penetration of",
    "BRAF inhibitors using computationally guided combination therapy.",
    "Sci Adv 8(17):eabl6339. doi:10.1126/sciadv.abl6339.",
    sep = " "
  )
  vignette <- "Ng_2022_braf_inhibitor_tumor_penetration"
  units <- list(time = "min", dosing = "uM", concentration = "uM")
  dosing <- c("central")
  paper_specific_compartment_pattern <- "^(plasma_bound|tumor_unbound_|tumor_lipid_|tumor_albumin_|tumor_cellular_albumin_|tumor_target_|tumor_complex_)"
  paper_specific_parameters <- c(
    "nr",
    "diffusivity_unbound",
    "diffusivity_albumin",
    "permeability_unbound",
    "permeability_albumin",
    "k_lipid_uptake",
    "log_dow",
    "f_neutral_lipid",
    "alb_conc",
    "k_macropinocytosis",
    "k_catabolism"
  )
  compartmentData <- list(
    central = list(analyte = "encorafenib (unbound)", units = "uM", specimen = "plasma", verified = TRUE),
    plasma_bound = list(analyte = "encorafenib (albumin-bound)", units = "uM", specimen = "plasma", verified = TRUE),
    tumor_unbound_1 = list(
      analyte = "encorafenib (unbound interstitial), radial shell 1 (center 22.12 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_unbound_2 = list(
      analyte = "encorafenib (unbound interstitial), radial shell 2 (center 36.38 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_unbound_3 = list(
      analyte = "encorafenib (unbound interstitial), radial shell 3 (center 50.62 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_unbound_4 = list(
      analyte = "encorafenib (unbound interstitial), radial shell 4 (center 64.88 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_unbound_5 = list(
      analyte = "encorafenib (unbound interstitial), radial shell 5 (center 79.12 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_unbound_6 = list(
      analyte = "encorafenib (unbound interstitial), radial shell 6 (center 93.38 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_unbound_7 = list(
      analyte = "encorafenib (unbound interstitial), radial shell 7 (center 107.62 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_unbound_8 = list(
      analyte = "encorafenib (unbound interstitial), radial shell 8 (center 121.88 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_unbound_9 = list(
      analyte = "encorafenib (unbound interstitial), radial shell 9 (center 136.12 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_unbound_10 = list(
      analyte = "encorafenib (unbound interstitial), radial shell 10 (center 150.38 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_unbound_11 = list(
      analyte = "encorafenib (unbound interstitial), radial shell 11 (center 164.62 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_unbound_12 = list(
      analyte = "encorafenib (unbound interstitial), radial shell 12 (center 178.88 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_unbound_13 = list(
      analyte = "encorafenib (unbound interstitial), radial shell 13 (center 193.12 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_unbound_14 = list(
      analyte = "encorafenib (unbound interstitial), radial shell 14 (center 207.38 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_unbound_15 = list(
      analyte = "encorafenib (unbound interstitial), radial shell 15 (center 221.62 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_unbound_16 = list(
      analyte = "encorafenib (unbound interstitial), radial shell 16 (center 235.88 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_unbound_17 = list(
      analyte = "encorafenib (unbound interstitial), radial shell 17 (center 250.12 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_unbound_18 = list(
      analyte = "encorafenib (unbound interstitial), radial shell 18 (center 264.38 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_unbound_19 = list(
      analyte = "encorafenib (unbound interstitial), radial shell 19 (center 278.62 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_unbound_20 = list(
      analyte = "encorafenib (unbound interstitial), radial shell 20 (center 292.88 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_lipid_1 = list(
      analyte = "encorafenib (neutral-lipid phase), radial shell 1 (center 22.12 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_lipid_2 = list(
      analyte = "encorafenib (neutral-lipid phase), radial shell 2 (center 36.38 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_lipid_3 = list(
      analyte = "encorafenib (neutral-lipid phase), radial shell 3 (center 50.62 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_lipid_4 = list(
      analyte = "encorafenib (neutral-lipid phase), radial shell 4 (center 64.88 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_lipid_5 = list(
      analyte = "encorafenib (neutral-lipid phase), radial shell 5 (center 79.12 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_lipid_6 = list(
      analyte = "encorafenib (neutral-lipid phase), radial shell 6 (center 93.38 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_lipid_7 = list(
      analyte = "encorafenib (neutral-lipid phase), radial shell 7 (center 107.62 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_lipid_8 = list(
      analyte = "encorafenib (neutral-lipid phase), radial shell 8 (center 121.88 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_lipid_9 = list(
      analyte = "encorafenib (neutral-lipid phase), radial shell 9 (center 136.12 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_lipid_10 = list(
      analyte = "encorafenib (neutral-lipid phase), radial shell 10 (center 150.38 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_lipid_11 = list(
      analyte = "encorafenib (neutral-lipid phase), radial shell 11 (center 164.62 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_lipid_12 = list(
      analyte = "encorafenib (neutral-lipid phase), radial shell 12 (center 178.88 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_lipid_13 = list(
      analyte = "encorafenib (neutral-lipid phase), radial shell 13 (center 193.12 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_lipid_14 = list(
      analyte = "encorafenib (neutral-lipid phase), radial shell 14 (center 207.38 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_lipid_15 = list(
      analyte = "encorafenib (neutral-lipid phase), radial shell 15 (center 221.62 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_lipid_16 = list(
      analyte = "encorafenib (neutral-lipid phase), radial shell 16 (center 235.88 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_lipid_17 = list(
      analyte = "encorafenib (neutral-lipid phase), radial shell 17 (center 250.12 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_lipid_18 = list(
      analyte = "encorafenib (neutral-lipid phase), radial shell 18 (center 264.38 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_lipid_19 = list(
      analyte = "encorafenib (neutral-lipid phase), radial shell 19 (center 278.62 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_lipid_20 = list(
      analyte = "encorafenib (neutral-lipid phase), radial shell 20 (center 292.88 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_albumin_1 = list(
      analyte = "encorafenib (interstitial albumin-bound), radial shell 1 (center 22.12 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_albumin_2 = list(
      analyte = "encorafenib (interstitial albumin-bound), radial shell 2 (center 36.38 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_albumin_3 = list(
      analyte = "encorafenib (interstitial albumin-bound), radial shell 3 (center 50.62 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_albumin_4 = list(
      analyte = "encorafenib (interstitial albumin-bound), radial shell 4 (center 64.88 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_albumin_5 = list(
      analyte = "encorafenib (interstitial albumin-bound), radial shell 5 (center 79.12 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_albumin_6 = list(
      analyte = "encorafenib (interstitial albumin-bound), radial shell 6 (center 93.38 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_albumin_7 = list(
      analyte = "encorafenib (interstitial albumin-bound), radial shell 7 (center 107.62 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_albumin_8 = list(
      analyte = "encorafenib (interstitial albumin-bound), radial shell 8 (center 121.88 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_albumin_9 = list(
      analyte = "encorafenib (interstitial albumin-bound), radial shell 9 (center 136.12 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_albumin_10 = list(
      analyte = "encorafenib (interstitial albumin-bound), radial shell 10 (center 150.38 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_albumin_11 = list(
      analyte = "encorafenib (interstitial albumin-bound), radial shell 11 (center 164.62 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_albumin_12 = list(
      analyte = "encorafenib (interstitial albumin-bound), radial shell 12 (center 178.88 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_albumin_13 = list(
      analyte = "encorafenib (interstitial albumin-bound), radial shell 13 (center 193.12 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_albumin_14 = list(
      analyte = "encorafenib (interstitial albumin-bound), radial shell 14 (center 207.38 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_albumin_15 = list(
      analyte = "encorafenib (interstitial albumin-bound), radial shell 15 (center 221.62 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_albumin_16 = list(
      analyte = "encorafenib (interstitial albumin-bound), radial shell 16 (center 235.88 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_albumin_17 = list(
      analyte = "encorafenib (interstitial albumin-bound), radial shell 17 (center 250.12 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_albumin_18 = list(
      analyte = "encorafenib (interstitial albumin-bound), radial shell 18 (center 264.38 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_albumin_19 = list(
      analyte = "encorafenib (interstitial albumin-bound), radial shell 19 (center 278.62 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_albumin_20 = list(
      analyte = "encorafenib (interstitial albumin-bound), radial shell 20 (center 292.88 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_cellular_albumin_1 = list(
      analyte = "encorafenib (cellular albumin-bound), radial shell 1 (center 22.12 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_cellular_albumin_2 = list(
      analyte = "encorafenib (cellular albumin-bound), radial shell 2 (center 36.38 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_cellular_albumin_3 = list(
      analyte = "encorafenib (cellular albumin-bound), radial shell 3 (center 50.62 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_cellular_albumin_4 = list(
      analyte = "encorafenib (cellular albumin-bound), radial shell 4 (center 64.88 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_cellular_albumin_5 = list(
      analyte = "encorafenib (cellular albumin-bound), radial shell 5 (center 79.12 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_cellular_albumin_6 = list(
      analyte = "encorafenib (cellular albumin-bound), radial shell 6 (center 93.38 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_cellular_albumin_7 = list(
      analyte = "encorafenib (cellular albumin-bound), radial shell 7 (center 107.62 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_cellular_albumin_8 = list(
      analyte = "encorafenib (cellular albumin-bound), radial shell 8 (center 121.88 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_cellular_albumin_9 = list(
      analyte = "encorafenib (cellular albumin-bound), radial shell 9 (center 136.12 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_cellular_albumin_10 = list(
      analyte = "encorafenib (cellular albumin-bound), radial shell 10 (center 150.38 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_cellular_albumin_11 = list(
      analyte = "encorafenib (cellular albumin-bound), radial shell 11 (center 164.62 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_cellular_albumin_12 = list(
      analyte = "encorafenib (cellular albumin-bound), radial shell 12 (center 178.88 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_cellular_albumin_13 = list(
      analyte = "encorafenib (cellular albumin-bound), radial shell 13 (center 193.12 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_cellular_albumin_14 = list(
      analyte = "encorafenib (cellular albumin-bound), radial shell 14 (center 207.38 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_cellular_albumin_15 = list(
      analyte = "encorafenib (cellular albumin-bound), radial shell 15 (center 221.62 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_cellular_albumin_16 = list(
      analyte = "encorafenib (cellular albumin-bound), radial shell 16 (center 235.88 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_cellular_albumin_17 = list(
      analyte = "encorafenib (cellular albumin-bound), radial shell 17 (center 250.12 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_cellular_albumin_18 = list(
      analyte = "encorafenib (cellular albumin-bound), radial shell 18 (center 264.38 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_cellular_albumin_19 = list(
      analyte = "encorafenib (cellular albumin-bound), radial shell 19 (center 278.62 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_cellular_albumin_20 = list(
      analyte = "encorafenib (cellular albumin-bound), radial shell 20 (center 292.88 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_target_1 = list(
      analyte = "free BRAF V600E target, radial shell 1 (center 22.12 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_target_2 = list(
      analyte = "free BRAF V600E target, radial shell 2 (center 36.38 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_target_3 = list(
      analyte = "free BRAF V600E target, radial shell 3 (center 50.62 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_target_4 = list(
      analyte = "free BRAF V600E target, radial shell 4 (center 64.88 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_target_5 = list(
      analyte = "free BRAF V600E target, radial shell 5 (center 79.12 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_target_6 = list(
      analyte = "free BRAF V600E target, radial shell 6 (center 93.38 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_target_7 = list(
      analyte = "free BRAF V600E target, radial shell 7 (center 107.62 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_target_8 = list(
      analyte = "free BRAF V600E target, radial shell 8 (center 121.88 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_target_9 = list(
      analyte = "free BRAF V600E target, radial shell 9 (center 136.12 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_target_10 = list(
      analyte = "free BRAF V600E target, radial shell 10 (center 150.38 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_target_11 = list(
      analyte = "free BRAF V600E target, radial shell 11 (center 164.62 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_target_12 = list(
      analyte = "free BRAF V600E target, radial shell 12 (center 178.88 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_target_13 = list(
      analyte = "free BRAF V600E target, radial shell 13 (center 193.12 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_target_14 = list(
      analyte = "free BRAF V600E target, radial shell 14 (center 207.38 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_target_15 = list(
      analyte = "free BRAF V600E target, radial shell 15 (center 221.62 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_target_16 = list(
      analyte = "free BRAF V600E target, radial shell 16 (center 235.88 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_target_17 = list(
      analyte = "free BRAF V600E target, radial shell 17 (center 250.12 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_target_18 = list(
      analyte = "free BRAF V600E target, radial shell 18 (center 264.38 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_target_19 = list(
      analyte = "free BRAF V600E target, radial shell 19 (center 278.62 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_target_20 = list(
      analyte = "free BRAF V600E target, radial shell 20 (center 292.88 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_complex_1 = list(
      analyte = "encorafenib-BRAF V600E bound complex, radial shell 1 (center 22.12 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_complex_2 = list(
      analyte = "encorafenib-BRAF V600E bound complex, radial shell 2 (center 36.38 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_complex_3 = list(
      analyte = "encorafenib-BRAF V600E bound complex, radial shell 3 (center 50.62 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_complex_4 = list(
      analyte = "encorafenib-BRAF V600E bound complex, radial shell 4 (center 64.88 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_complex_5 = list(
      analyte = "encorafenib-BRAF V600E bound complex, radial shell 5 (center 79.12 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_complex_6 = list(
      analyte = "encorafenib-BRAF V600E bound complex, radial shell 6 (center 93.38 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_complex_7 = list(
      analyte = "encorafenib-BRAF V600E bound complex, radial shell 7 (center 107.62 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_complex_8 = list(
      analyte = "encorafenib-BRAF V600E bound complex, radial shell 8 (center 121.88 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_complex_9 = list(
      analyte = "encorafenib-BRAF V600E bound complex, radial shell 9 (center 136.12 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_complex_10 = list(
      analyte = "encorafenib-BRAF V600E bound complex, radial shell 10 (center 150.38 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_complex_11 = list(
      analyte = "encorafenib-BRAF V600E bound complex, radial shell 11 (center 164.62 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_complex_12 = list(
      analyte = "encorafenib-BRAF V600E bound complex, radial shell 12 (center 178.88 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_complex_13 = list(
      analyte = "encorafenib-BRAF V600E bound complex, radial shell 13 (center 193.12 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_complex_14 = list(
      analyte = "encorafenib-BRAF V600E bound complex, radial shell 14 (center 207.38 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_complex_15 = list(
      analyte = "encorafenib-BRAF V600E bound complex, radial shell 15 (center 221.62 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_complex_16 = list(
      analyte = "encorafenib-BRAF V600E bound complex, radial shell 16 (center 235.88 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_complex_17 = list(
      analyte = "encorafenib-BRAF V600E bound complex, radial shell 17 (center 250.12 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_complex_18 = list(
      analyte = "encorafenib-BRAF V600E bound complex, radial shell 18 (center 264.38 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_complex_19 = list(
      analyte = "encorafenib-BRAF V600E bound complex, radial shell 19 (center 278.62 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_complex_20 = list(
      analyte = "encorafenib-BRAF V600E bound complex, radial shell 20 (center 292.88 um from capillary axis)",
      units = "uM",
      specimen = "tumor",
      verified = TRUE
    )
  )
  population <- list(
    species = "mouse (BRAF V600E xenograft and allograft models)",
    n_subjects = NA_integer_,
    disease_state = "BRAF V600E-mutant solid tumors (melanoma, ovarian, anaplastic thyroid, and colorectal models)",
    dose_range = "10 mg/kg IV bolus (modeled as y1(0) = 160 uM initial plasma concentration)",
    notes = "Deterministic mechanistic spatial PK/PD (QSP) model calibrated from intravital microscopy, in vitro binding and octanol-water partitioning assays, and literature PK parameters (Supplementary Tables S2-S4 of Ng et al. 2022). No inter-individual variability or residual error."
  )
  ini({
    # Spatial discretization and Krogh-cylinder geometry (Table S3)
    nr <- fixed(20); label("Number of radial Krogh-cylinder shells; numerical grid not printed in source (unitless)") # Method-of-lines shell count (not printed in Ng 2022; converged within ~1% of nr = 50)
    r_capillary <- fixed(15); label("Tumor capillary radius (um)") # Table S3, row R_cap = 15 um
    r_krogh <- fixed(300); label("Krogh cylinder outer radius for poorly vascularized tumor (um)") # Table S3, row R_krogh = 300 um

    # Systemic PK and plasma protein binding (Tables S3 and S4)
    lkel <- fixed(log(0.012)); label("Plasma elimination rate constant (1/min)") # Table S4, col enc (i.v.), row k_el,1 = 0.012 min^-1
    fu <- fixed(0.014); label("Unbound fraction in plasma (fraction)") # Table S4, col enc (i.v.), row f_u = 0.014
    alb_conc <- fixed(500); label("Physiologic albumin concentration (uM)") # Table S3, row k_on,ALB note [ALB] = 500 uM
    kon_albumin <- fixed(1e6); label("Second-order drug-albumin association rate constant (1/(M*s))") # Table S3, row k_on,ALB = 10^6 M^-1 s^-1 * [ALB]

    # Interstitial transport and vascular permeability (Table S3)
    diffusivity_unbound <- fixed(64e-7); label("Effective interstitial diffusivity of unbound drug (cm^2/s)") # Table S3, row D_eff,ub = 64 x 10^-7 cm^2 s^-1
    diffusivity_albumin <- fixed(1e-7); label("Effective interstitial diffusivity of albumin-bound drug (cm^2/s)") # Table S3, row D_eff,ALB = 1 x 10^-7 cm^2 s^-1
    permeability_unbound <- fixed(3e-4); label("Tumor vascular permeability of unbound drug (cm/s)") # Table S3, row P_ub = 3 x 10^-4 cm s^-1
    permeability_albumin <- fixed(2e-7); label("Tumor vascular permeability of albumin-bound drug (cm/s)") # Table S3, row P_ALB = 2 x 10^-7 cm s^-1
    void_frac_unbound <- fixed(0.4); label("Tumor interstitial void fraction for unbound drug (fraction)") # Table S3, row eps_unbound = 0.4
    void_frac_albumin <- fixed(0.2); label("Tumor interstitial void fraction for albumin-bound drug (fraction)") # Table S3, row eps_bound = 0.2

    # Neutral-lipid partitioning and cellular albumin trafficking (Tables S3 and S4)
    k_lipid_uptake <- fixed(10); label("Partitioning rate constant into neutral lipid (1/min)") # Table S3, row k_lu = 10 min^-1
    log_dow <- fixed(2.6); label("Log10 octanol-water distribution coefficient at pH 7.4 (unitless)") # Table S4, col enc (i.v.), row log D_o:w = 2.6
    f_neutral_lipid <- fixed(0.073); label("Neutral-lipid volume fraction in tumor tissue (fraction)") # Table S3, row F_nl = 0.073
    k_macropinocytosis <- fixed(0.001); label("Cellular albumin-drug macropinocytosis rate constant (1/min)") # Table S3, row k_mac = 0.001 min^-1
    k_catabolism <- fixed(0.004); label("Drug release rate constant from cellular albumin-drug complex (1/min)") # Table S3, row k_catab = 0.004 min^-1

    # On-target BRAF V600E binding kinetics (Tables S3 and S4)
    kon_target <- fixed(9.6e5); label("Second-order drug-BRAF association rate constant (1/(M*min))") # Table S4, col enc (i.v.), row k_bind = 9.6 x 10^5 M^-1 min^-1
    koff_target <- fixed(0.0004); label("Drug-BRAF dissociation rate constant (1/min)") # Table S4, col enc (i.v.), row k_off = 0.0004 min^-1
    lrbase_target <- fixed(log(1)); label("Baseline BRAF target concentration in tumor (uM)") # Table S3, row [target] = 1 uM

    # Residual error (deterministic QSP; no residual error reported)
    propSd <- fixed(0); label("Proportional residual error, deterministic QSP (fraction)") # Deterministic QSP model; not reported in Ng 2022
  })
  model({
    # Derived rate constants and unit conversions (all ODEs in uM, um, min)
    kel <- exp(lkel)
    rbase_target <- exp(lrbase_target)
    l_rad <- r_krogh - r_capillary
    d_ub <- diffusivity_unbound * 60 * 1e8
    d_alb <- diffusivity_albumin * 60 * 1e8
    p_ub <- permeability_unbound * 60 * 1e4
    p_alb <- permeability_albumin * 60 * 1e4
    k_on_alb <- kon_albumin * (alb_conc * 1e-6) * 60
    kd_alb <- alb_conc * fu / (1 - fu)
    k_off_alb <- k_on_alb * (kd_alb / alb_conc)
    k_lr <- k_lipid_uptake / (10^log_dow)
    k_on <- kon_target * 1e-6
    # Exact cylindrical inner-face area ratio 2*pi*r_capillary / (2*pi*r_1) for cell 1
    area_ratio <- r_capillary / (r_capillary + 0.5 * l_rad / nr)

    # Normalized radial grid u = (r - r_capillary) / (r_krogh - r_capillary) in [0, 1]
    grid(u, from = 0, to = 1, n = nr)

    # Blood PK compartments (Table S2, y1 = central unbound, y3 = plasma_bound)
    d/dt(central) <- -kel * central - k_on_alb * central + k_off_alb * plasma_bound
    d/dt(plasma_bound) <- k_on_alb * central - k_off_alb * plasma_bound - kel * plasma_bound

    # Cylindrical Krogh-cylinder tumor reaction-diffusion PDEs (Table S2, y5-y10)
    d/dt(tumor_unbound[u]) <- d_ub * (
      d2u(tumor_unbound) / (l_rad^2) +
        (1 / ((r_capillary + l_rad * u) * l_rad)) * du(tumor_unbound, "central")
    ) -
      f_neutral_lipid * (k_lipid_uptake * tumor_unbound[u] - k_lr * tumor_lipid[u]) -
      k_on_alb * tumor_unbound[u] + k_off_alb * tumor_albumin[u] +
      k_catabolism * tumor_cellular_albumin[u] + k_off_alb * tumor_cellular_albumin[u] -
      k_on * tumor_unbound[u] * tumor_target[u] + koff_target * tumor_complex[u]

    d/dt(tumor_lipid[u]) <- k_lipid_uptake * tumor_unbound[u] - k_lr * tumor_lipid[u]

    d/dt(tumor_albumin[u]) <- d_alb * (
      d2u(tumor_albumin) / (l_rad^2) +
        (1 / ((r_capillary + l_rad * u) * l_rad)) * du(tumor_albumin, "central")
    ) +
      k_on_alb * tumor_unbound[u] - k_off_alb * tumor_albumin[u] -
      k_macropinocytosis * tumor_albumin[u]

    d/dt(tumor_cellular_albumin[u]) <- k_macropinocytosis * tumor_albumin[u] -
      k_catabolism * tumor_cellular_albumin[u] - k_off_alb * tumor_cellular_albumin[u]

    d/dt(tumor_target[u]) <- -k_on * tumor_unbound[u] * tumor_target[u] + koff_target * tumor_complex[u]
    d/dt(tumor_complex[u]) <- k_on * tumor_unbound[u] * tumor_target[u] - koff_target * tumor_complex[u]

    tumor_target[u](0) <- rbase_target

    # Capillary-wall Robin boundary conditions at u = 0 (r = r_capillary; Fig. 4A, inward-flux sign)
    # Outer boundary u = 1 (r = r_krogh) defaults to zero flux (dC/dr = 0)
    flux(tumor_unbound, u = 0) <- area_ratio * (p_ub / l_rad) * (central - tumor_unbound[u = 0] / void_frac_unbound)
    flux(tumor_albumin, u = 0) <- area_ratio * (p_alb / l_rad) * (plasma_bound - tumor_albumin[u = 0] / void_frac_albumin)

    # Derived observables: total/unbound plasma, proximal/distal/volume-averaged tumor drug and BRAF occupancy
    Cc <- central + plasma_bound
    Cc_unbound <- central
    Ctumor_prox <- tumor_unbound[u = 0] + f_neutral_lipid * tumor_lipid[u = 0] +
      tumor_albumin[u = 0] + tumor_cellular_albumin[u = 0] + tumor_complex[u = 0]
    Ctumor_dist <- tumor_unbound[u = 1] + f_neutral_lipid * tumor_lipid[u = 1] +
      tumor_albumin[u = 1] + tumor_cellular_albumin[u = 1] + tumor_complex[u = 1]
    Ctumor_mean <- integrate(
      (r_capillary + l_rad * u) * (tumor_unbound + f_neutral_lipid * tumor_lipid +
        tumor_albumin + tumor_cellular_albumin + tumor_complex),
      u
    ) * l_rad / (0.5 * (r_krogh^2 - r_capillary^2))
    occ_prox <- tumor_complex[u = 0] / rbase_target
    occ_dist <- tumor_complex[u = 1] / rbase_target
    occ_mean <- integrate((r_capillary + l_rad * u) * (tumor_complex / rbase_target), u) *
      l_rad / (0.5 * (r_krogh^2 - r_capillary^2))

    Cc ~ prop(propSd)
  })
}
