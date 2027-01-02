Glass_2022_icam1Nanoparticle_branched_mouse <- function() {
  description <- "Preclinical (mouse). Physics-based multiscale PBPK model with branched vasculature (the branched model) of ICAM-1-targeted nanoparticle (NP) biodistribution after an IV bolus into the venous blood. Organs and circuit as in model B (lung, heart, kidney, liver, spleen, gut, other; pulmonary circuit; gut and spleen drain into the liver), but each organ vasculature is a chain of 32 vessel generations of a symmetric bifurcating tree (600 um artery to 15 um capillary and back out), each generation with its own vascular and endothelial-cell (EC) bound pool, plus one tissue pool per organ (457 linear ODEs). Rate constants are scaled per organ by phi, the number of branching elements (organ vascular volume / element volume). Kon and Koff depend on NP diameter (Stokes-Einstein over the glycocalyx; size-dependent EC association constant), which is what the branched model was built to explore. Deterministic typical-value simulator with hand-tuned rate constants; no IIV or residual error."
  reference <- paste(
    "Glass E, Kulkarni S, Eng C, Feng S, Malavia A, Radhakrishnan R.",
    "Multiphysics pharmacokinetic model for targeted nanoparticles.",
    "Front Med Technol. 2022;4:934015. doi:10.3389/fmedt.2022.934015.",
    "Preprint: Physiologically based multiphysics pharmacokinetic model for",
    "determining the temporal biodistribution of targeted nanoparticles.",
    "bioRxiv 2022. doi:10.1101/2022.03.07.483218.",
    "Rate constants and physiological values from the authors' Julia notebook",
    "branched_model_julia.ipynb (GitHub emmamglass/Multiscale-PBPK-Nanoparticle-Biodistribution-Model,",
    "commit dc9736aef4), whose output is Figures 10 and 11 of the journal version;",
    "Kon / Koff relations from Section 2.5 and Supplementary Tables S1-S3.",
    sep = " "
  )
  vignette <- "Glass_2022_icam1Nanoparticle"
  units <- list(
    time = "s",
    dosing = "mol",
    concentration = "mol/L"
  )
  dosing <- "venous"

  compartmentData <- list(
    venous = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    arterial = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_vas_gen1 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_vas_gen2 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_vas_gen3 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_vas_gen4 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_vas_gen5 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_vas_gen6 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_vas_gen7 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_vas_gen8 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_vas_gen9 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_vas_gen10 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_vas_gen11 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_vas_gen12 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_vas_gen13 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_vas_gen14 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_vas_gen15 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_vas_gen16 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_vas_gen17 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_vas_gen18 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_vas_gen19 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_vas_gen20 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_vas_gen21 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_vas_gen22 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_vas_gen23 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_vas_gen24 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_vas_gen25 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_vas_gen26 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_vas_gen27 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_vas_gen28 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_vas_gen29 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_vas_gen30 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_vas_gen31 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_vas_gen32 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    lung_ec_gen1 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_ec_gen2 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_ec_gen3 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_ec_gen4 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_ec_gen5 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_ec_gen6 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_ec_gen7 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_ec_gen8 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_ec_gen9 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_ec_gen10 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_ec_gen11 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_ec_gen12 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_ec_gen13 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_ec_gen14 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_ec_gen15 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_ec_gen16 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_ec_gen17 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_ec_gen18 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_ec_gen19 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_ec_gen20 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_ec_gen21 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_ec_gen22 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_ec_gen23 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_ec_gen24 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_ec_gen25 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_ec_gen26 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_ec_gen27 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_ec_gen28 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_ec_gen29 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_ec_gen30 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_ec_gen31 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_ec_gen32 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    heart_vas_gen1 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    heart_vas_gen2 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    heart_vas_gen3 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    heart_vas_gen4 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    heart_vas_gen5 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    heart_vas_gen6 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    heart_vas_gen7 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    heart_vas_gen8 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    heart_vas_gen9 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    heart_vas_gen10 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    heart_vas_gen11 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    heart_vas_gen12 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    heart_vas_gen13 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    heart_vas_gen14 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    heart_vas_gen15 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    heart_vas_gen16 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    heart_vas_gen17 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    heart_vas_gen18 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    heart_vas_gen19 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    heart_vas_gen20 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    heart_vas_gen21 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    heart_vas_gen22 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    heart_vas_gen23 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    heart_vas_gen24 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    heart_vas_gen25 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    heart_vas_gen26 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    heart_vas_gen27 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    heart_vas_gen28 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    heart_vas_gen29 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    heart_vas_gen30 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    heart_vas_gen31 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    heart_vas_gen32 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    heart_ec_gen1 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    heart_ec_gen2 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    heart_ec_gen3 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    heart_ec_gen4 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    heart_ec_gen5 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    heart_ec_gen6 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    heart_ec_gen7 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    heart_ec_gen8 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    heart_ec_gen9 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    heart_ec_gen10 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    heart_ec_gen11 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    heart_ec_gen12 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    heart_ec_gen13 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    heart_ec_gen14 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    heart_ec_gen15 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    heart_ec_gen16 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    heart_ec_gen17 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    heart_ec_gen18 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    heart_ec_gen19 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    heart_ec_gen20 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    heart_ec_gen21 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    heart_ec_gen22 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    heart_ec_gen23 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    heart_ec_gen24 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    heart_ec_gen25 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    heart_ec_gen26 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    heart_ec_gen27 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    heart_ec_gen28 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    heart_ec_gen29 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    heart_ec_gen30 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    heart_ec_gen31 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    heart_ec_gen32 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_vas_gen1 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    kidney_vas_gen2 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    kidney_vas_gen3 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    kidney_vas_gen4 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    kidney_vas_gen5 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    kidney_vas_gen6 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    kidney_vas_gen7 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    kidney_vas_gen8 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    kidney_vas_gen9 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    kidney_vas_gen10 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    kidney_vas_gen11 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    kidney_vas_gen12 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    kidney_vas_gen13 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    kidney_vas_gen14 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    kidney_vas_gen15 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    kidney_vas_gen16 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    kidney_vas_gen17 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    kidney_vas_gen18 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    kidney_vas_gen19 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    kidney_vas_gen20 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    kidney_vas_gen21 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    kidney_vas_gen22 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    kidney_vas_gen23 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    kidney_vas_gen24 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    kidney_vas_gen25 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    kidney_vas_gen26 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    kidney_vas_gen27 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    kidney_vas_gen28 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    kidney_vas_gen29 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    kidney_vas_gen30 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    kidney_vas_gen31 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    kidney_vas_gen32 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    kidney_ec_gen1 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_ec_gen2 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_ec_gen3 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_ec_gen4 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_ec_gen5 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_ec_gen6 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_ec_gen7 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_ec_gen8 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_ec_gen9 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_ec_gen10 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_ec_gen11 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_ec_gen12 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_ec_gen13 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_ec_gen14 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_ec_gen15 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_ec_gen16 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_ec_gen17 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_ec_gen18 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_ec_gen19 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_ec_gen20 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_ec_gen21 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_ec_gen22 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_ec_gen23 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_ec_gen24 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_ec_gen25 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_ec_gen26 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_ec_gen27 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_ec_gen28 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_ec_gen29 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_ec_gen30 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_ec_gen31 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney_ec_gen32 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_vas_gen1 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    liver_vas_gen2 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    liver_vas_gen3 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    liver_vas_gen4 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    liver_vas_gen5 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    liver_vas_gen6 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    liver_vas_gen7 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    liver_vas_gen8 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    liver_vas_gen9 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    liver_vas_gen10 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    liver_vas_gen11 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    liver_vas_gen12 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    liver_vas_gen13 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    liver_vas_gen14 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    liver_vas_gen15 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    liver_vas_gen16 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    liver_vas_gen17 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    liver_vas_gen18 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    liver_vas_gen19 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    liver_vas_gen20 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    liver_vas_gen21 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    liver_vas_gen22 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    liver_vas_gen23 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    liver_vas_gen24 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    liver_vas_gen25 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    liver_vas_gen26 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    liver_vas_gen27 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    liver_vas_gen28 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    liver_vas_gen29 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    liver_vas_gen30 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    liver_vas_gen31 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    liver_vas_gen32 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    liver_ec_gen1 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_ec_gen2 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_ec_gen3 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_ec_gen4 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_ec_gen5 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_ec_gen6 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_ec_gen7 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_ec_gen8 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_ec_gen9 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_ec_gen10 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_ec_gen11 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_ec_gen12 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_ec_gen13 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_ec_gen14 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_ec_gen15 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_ec_gen16 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_ec_gen17 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_ec_gen18 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_ec_gen19 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_ec_gen20 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_ec_gen21 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_ec_gen22 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_ec_gen23 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_ec_gen24 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_ec_gen25 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_ec_gen26 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_ec_gen27 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_ec_gen28 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_ec_gen29 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_ec_gen30 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_ec_gen31 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_ec_gen32 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen_vas_gen1 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    spleen_vas_gen2 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    spleen_vas_gen3 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    spleen_vas_gen4 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    spleen_vas_gen5 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    spleen_vas_gen6 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    spleen_vas_gen7 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    spleen_vas_gen8 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    spleen_vas_gen9 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    spleen_vas_gen10 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    spleen_vas_gen11 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    spleen_vas_gen12 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    spleen_vas_gen13 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    spleen_vas_gen14 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    spleen_vas_gen15 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    spleen_vas_gen16 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    spleen_vas_gen17 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    spleen_vas_gen18 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    spleen_vas_gen19 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    spleen_vas_gen20 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    spleen_vas_gen21 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    spleen_vas_gen22 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    spleen_vas_gen23 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    spleen_vas_gen24 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    spleen_vas_gen25 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    spleen_vas_gen26 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    spleen_vas_gen27 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    spleen_vas_gen28 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    spleen_vas_gen29 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    spleen_vas_gen30 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    spleen_vas_gen31 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    spleen_vas_gen32 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    spleen_ec_gen1 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen_ec_gen2 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen_ec_gen3 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen_ec_gen4 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen_ec_gen5 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen_ec_gen6 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen_ec_gen7 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen_ec_gen8 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen_ec_gen9 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen_ec_gen10 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen_ec_gen11 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen_ec_gen12 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen_ec_gen13 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen_ec_gen14 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen_ec_gen15 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen_ec_gen16 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen_ec_gen17 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen_ec_gen18 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen_ec_gen19 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen_ec_gen20 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen_ec_gen21 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen_ec_gen22 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen_ec_gen23 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen_ec_gen24 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen_ec_gen25 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen_ec_gen26 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen_ec_gen27 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen_ec_gen28 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen_ec_gen29 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen_ec_gen30 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen_ec_gen31 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen_ec_gen32 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    gut_vas_gen1 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    gut_vas_gen2 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    gut_vas_gen3 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    gut_vas_gen4 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    gut_vas_gen5 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    gut_vas_gen6 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    gut_vas_gen7 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    gut_vas_gen8 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    gut_vas_gen9 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    gut_vas_gen10 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    gut_vas_gen11 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    gut_vas_gen12 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    gut_vas_gen13 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    gut_vas_gen14 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    gut_vas_gen15 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    gut_vas_gen16 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    gut_vas_gen17 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    gut_vas_gen18 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    gut_vas_gen19 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    gut_vas_gen20 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    gut_vas_gen21 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    gut_vas_gen22 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    gut_vas_gen23 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    gut_vas_gen24 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    gut_vas_gen25 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    gut_vas_gen26 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    gut_vas_gen27 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    gut_vas_gen28 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    gut_vas_gen29 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    gut_vas_gen30 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    gut_vas_gen31 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    gut_vas_gen32 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    gut_ec_gen1 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    gut_ec_gen2 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    gut_ec_gen3 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    gut_ec_gen4 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    gut_ec_gen5 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    gut_ec_gen6 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    gut_ec_gen7 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    gut_ec_gen8 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    gut_ec_gen9 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    gut_ec_gen10 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    gut_ec_gen11 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    gut_ec_gen12 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    gut_ec_gen13 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    gut_ec_gen14 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    gut_ec_gen15 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    gut_ec_gen16 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    gut_ec_gen17 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    gut_ec_gen18 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    gut_ec_gen19 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    gut_ec_gen20 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    gut_ec_gen21 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    gut_ec_gen22 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    gut_ec_gen23 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    gut_ec_gen24 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    gut_ec_gen25 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    gut_ec_gen26 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    gut_ec_gen27 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    gut_ec_gen28 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    gut_ec_gen29 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    gut_ec_gen30 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    gut_ec_gen31 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    gut_ec_gen32 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_vas_gen1 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    other_vas_gen2 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    other_vas_gen3 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    other_vas_gen4 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    other_vas_gen5 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    other_vas_gen6 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    other_vas_gen7 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    other_vas_gen8 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    other_vas_gen9 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    other_vas_gen10 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    other_vas_gen11 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    other_vas_gen12 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    other_vas_gen13 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    other_vas_gen14 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    other_vas_gen15 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    other_vas_gen16 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    other_vas_gen17 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    other_vas_gen18 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    other_vas_gen19 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    other_vas_gen20 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    other_vas_gen21 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    other_vas_gen22 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    other_vas_gen23 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    other_vas_gen24 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    other_vas_gen25 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    other_vas_gen26 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    other_vas_gen27 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    other_vas_gen28 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    other_vas_gen29 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    other_vas_gen30 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    other_vas_gen31 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    other_vas_gen32 = list(analyte = "nanoparticle", units = "mol", specimen = "whole blood", verified = TRUE),
    other_ec_gen1 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_ec_gen2 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_ec_gen3 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_ec_gen4 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_ec_gen5 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_ec_gen6 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_ec_gen7 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_ec_gen8 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_ec_gen9 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_ec_gen10 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_ec_gen11 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_ec_gen12 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_ec_gen13 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_ec_gen14 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_ec_gen15 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_ec_gen16 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_ec_gen17 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_ec_gen18 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_ec_gen19 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_ec_gen20 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_ec_gen21 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_ec_gen22 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_ec_gen23 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_ec_gen24 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_ec_gen25 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_ec_gen26 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_ec_gen27 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_ec_gen28 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_ec_gen29 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_ec_gen30 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_ec_gen31 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    other_ec_gen32 = list(
      analyte = "nanoparticle bound to endothelial ICAM-1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung = list(analyte = "nanoparticle", units = "mol", specimen = "tissue", verified = TRUE),
    heart = list(analyte = "nanoparticle", units = "mol", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "nanoparticle", units = "mol", specimen = "tissue", verified = TRUE),
    liver = list(analyte = "nanoparticle", units = "mol", specimen = "tissue", verified = TRUE),
    spleen = list(analyte = "nanoparticle", units = "mol", specimen = "tissue", verified = TRUE),
    gut = list(analyte = "nanoparticle", units = "mol", specimen = "tissue", verified = TRUE),
    other = list(analyte = "nanoparticle", units = "mol", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "mouse",
    n_subjects = NA_integer_,
    n_studies = 1,
    age_range = "not reported",
    weight_range = "not reported (organ weights averaged over male and female mice from Boswell et al.)",
    sex_female_pct = NA_real_,
    disease_state = "Healthy mice (physiological parameters from Diehl and Morse and Boswell et al.); the comparison data set is the Dong 2019 biodistribution of 100 nm PEGylated gold NP.",
    dose_range = "Single IV bolus of 1 mol (relative amount) into the venous blood; outputs are read relative to the initial venous concentration.",
    regions = "Not applicable (in silico model, University of Pennsylvania).",
    notes = "No model was fitted to individual data. Physiological flows and volumes are literature values; Kon / Koff follow from NP diameter (Section 2.5.2); Kdeg, Kup and KNS were hand-tuned by local sensitivity analysis against digitised Dong 2019 %ID per organ (Section 2.5.3).",
    scope_note = "Deterministic typical-value simulator: no inter-individual variability and no residual-error model. Time in seconds; the paper simulates 0-10000 s."
  )

  paper_specific_parameters <- c("np_diam")

  ini({
    # Hand-tuned rate constants (1/s). Section 2.5.3: 'the values of Kdegi,
    # KNSi, Kupi were changed incrementally so the output curve closely
    # resembled that of an experimental data set'; nothing was estimated,
    # hence fixed(). Values are the matrix `p` of branched_model_julia.ipynb (the same
    # values as model B; the blood degradation rate differs). These are the
    # unscaled values: model() multiplies each by the organ's phi as the
    # code does. Supplementary Table S4 prints no branched-model set; its
    # 'Model B' value is quoted after each line for comparison.
    lkdeg_lung <- fixed(log(2e-6)); label("NP degradation rate constant in lung pools Kdeg_lung (1/s)") # branched_model_julia.ipynb p[1,1]; Table S4 = 2e-8
    lkdeg_heart <- fixed(log(2e-6)); label("NP degradation rate constant in heart pools Kdeg_heart (1/s)") # p[2,1]; Table S4 = 2e-6
    lkdeg_kidney <- fixed(log(4e-4)); label("NP degradation rate constant in kidney pools Kdeg_kidney (1/s)") # p[3,1]; Table S4 = 0.002
    lkdeg_liver <- fixed(log(5e-6)); label("NP degradation rate constant in liver pools Kdeg_liver (1/s)") # p[4,1]; Table S4 = 5e-6
    lkdeg_spleen <- fixed(log(2e-5)); label("NP degradation rate constant in spleen pools Kdeg_spleen (1/s)") # p[5,1]; Table S4 = 1e-6
    lkdeg_gut <- fixed(log(3.3e-5)); label("NP degradation rate constant in gut pools Kdeg_gut (1/s)") # p[6,1]; Table S4 = 3.3e-6
    lkdeg_other <- fixed(log(3.3e-5)); label("NP degradation rate constant in other-tissue pools Kdeg_other (1/s)") # p[7,1]; Table S4 = 3.3e-4
    lkdeg_blood <- fixed(log(1 / 1600)); label("NP degradation rate constant in venous and arterial blood Kdeg_vein (1/s)") # branched_model_julia.ipynb K_deg_vein = 1/1600; Table S4 'Model B' = 1.67e-6

    lkup_lung <- fixed(log(1)); label("Receptor-mediated EC-to-tissue uptake rate constant in lung Kup_lung (1/s)") # p[1,2]; Table S4 = 100
    lkup_heart <- fixed(log(0.1)); label("Receptor-mediated EC-to-tissue uptake rate constant in heart Kup_heart (1/s)") # p[2,2]; Table S4 = 0.025
    lkup_kidney <- fixed(log(0.0033)); label("Receptor-mediated EC-to-tissue uptake rate constant in kidney Kup_kidney (1/s)") # p[3,2]; Table S4 = 0.005
    lkup_liver <- fixed(log(0.005)); label("Receptor-mediated EC-to-tissue uptake rate constant in liver Kup_liver (1/s)") # p[4,2]; Table S4 = 100
    lkup_spleen <- fixed(log(0.08)); label("Receptor-mediated EC-to-tissue uptake rate constant in spleen Kup_spleen (1/s)") # p[5,2]; Table S4 = 3
    lkup_gut <- fixed(log(0.01)); label("Receptor-mediated EC-to-tissue uptake rate constant in gut Kup_gut (1/s)") # p[6,2]; Table S4 = 1e-3
    lkup_other <- fixed(log(0.01)); label("Receptor-mediated EC-to-tissue uptake rate constant in other tissue Kup_other (1/s)") # p[7,2]; Table S4 = 1e-3

    lkupns_lung <- fixed(log(1)); label("Non-specific vascular-to-tissue uptake rate constant in lung KNS_lung (1/s)") # p[1,3]; Table S4 = 100
    lkupns_heart <- fixed(log(0.02)); label("Non-specific vascular-to-tissue uptake rate constant in heart KNS_heart (1/s)") # p[2,3]; Table S4 = 0.025
    lkupns_kidney <- fixed(log(0.02)); label("Non-specific vascular-to-tissue uptake rate constant in kidney KNS_kidney (1/s)") # p[3,3]; Table S4 = 0.0014
    lkupns_liver <- fixed(log(0.02)); label("Non-specific vascular-to-tissue uptake rate constant in liver KNS_liver (1/s)") # p[4,3]; Table S4 = 100
    lkupns_spleen <- fixed(log(0.014)); label("Non-specific vascular-to-tissue uptake rate constant in spleen KNS_spleen (1/s)") # p[5,3]; Table S4 = 2.25
    lkupns_gut <- fixed(log(0.02)); label("Non-specific vascular-to-tissue uptake rate constant in gut KNS_gut (1/s)") # p[6,3]; Table S4 = 2e-5
    lkupns_other <- fixed(log(0.02)); label("Non-specific vascular-to-tissue uptake rate constant in other tissue KNS_other (1/s)") # p[7,3]; Table S4 = 2e-5

    # NP diameter that sets Kon and Koff (Section 2.5.2; Supplementary
    # Tables S1-S3 tabulate 4, 15, 50, 79 and 100 nm; Figure 11 sweeps the
    # branched model over the same grid). 100 nm matches models A and B;
    # override it with params to reproduce the other sizes.
    np_diam <- fixed(100); label("Nanoparticle diameter (nm)") # branched_model_julia.ipynb size grid a = [4, 15, 50, 79, 100]; Table S1
  })

  model({
    # Physiological constants from branched_model_julia.ipynb. Section 2.5.1 derives
    # them from Diehl and Morse (flows per gram, vascular and interstitial
    # volumes per gram) and Boswell et al. (organ weights). Flows are given
    # in uL/min and volumes in uL, converted to L/s and L.
    q_lung <- 74.83758415 / 60e6
    q_kidney <- 763.9168803 / 60e6
    q_liver <- 284.6716878 / 60e6
    q_spleen <- 224.48828292 / 60e6
    q_gut <- 333 / 60e6
    q_other <- 1000 / 60e6
    v_lung_vas <- 43.65525742e-6
    v_heart_vas <- 20.04395171e-6
    v_kidney_vas <- 1018.55584e-6
    v_liver_vas <- 127.7673516e-6
    v_spleen_vas <- 2.226207538e-6
    v_gut_vas <- 90e-6
    v_other_vas <- 700e-6
    v_lung <- 33.26114851e-6
    v_heart <- 16.03516137e-6
    v_kidney <- 56.02057122e-6
    v_liver <- 75.3542703e-6
    v_spleen <- 7.91726e-6
    v_gut <- 20e-6
    v_other <- 1000e-6
    # Venous and arterial blood volumes are equal (Section 2.5.1).
    v_venous <- 466.9e-6
    # Eq 8: Qhep = Qliver + Qspleen + Qgut; the venous return is kidney +
    # hepatic + other.
    q_hep <- q_liver + q_spleen + q_gut
    q_venous <- q_kidney + q_hep + q_other
    # The heart chain carries the venous return plus the pulmonary return
    # (the code sets Q[2] = Q_vein + Q[1]).
    q_heart_chain <- q_venous + q_lung

    # Branching element (Section 2.4.1, Eqs 17-21): main vessel d0 = 600 um,
    # symmetric bifurcation with k = 3 so each daughter diameter is
    # 2^(-1/3) of its parent, length = 3 * diameter, 2^n vessels in
    # generation n, 16 generations in and 16 mirrored out (32 in all).
    # D^3 * N is the same in every generation, so every generation of an
    # element has the volume v_gen_element (L) and the element volume is
    # 32 * v_gen_element. phi (number of elements in an organ) = organ
    # vascular volume / element volume; each organ generation therefore
    # holds v_<organ>_vas / 32, the vg_<organ> used for every generation.
    d0_vessel <- 6e-4
    v_gen_element <- pi * 3 * d0_vessel^3 * 1000 / 4
    v_element <- 32 * v_gen_element

    # Kon = D / l^2 with Stokes-Einstein D = kB*T / (6*pi*mu*r) (Section
    # 2.5.2); kB, T, mu and the glycocalyx thickness l as coded by the
    # authors. r = diameter / 2, converted from nm to m.
    k_boltzmann <- 1.36e-23
    temp_body <- 310
    mu_blood <- 0.0037
    l_glycocalyx <- 1e-7
    kon <- k_boltzmann * temp_body / (6 * pi * mu_blood * (np_diam / 2) * 1e-9) / l_glycocalyx^2

    # log(KEC) is linear in NP radius (Section 2.5.2, from McKenzie et al.
    # Figure 9): slope (22 - 4) / (500 - 50) * 3.9 per nm of radius, through
    # the 100 nm value of Ramakrishnan et al. (Supplementary Table S3, a =
    # 100 nm). The heart value does not change with size (Table S3).
    kec_slope <- (22 - 4) / (500 - 50) * 3.9
    lnkec_lung <- log(1.23e42) + kec_slope * (np_diam / 2 - 50)
    lnkec_heart <- log(10.6565662)
    lnkec_kidney <- log(41793.3924) + kec_slope * (np_diam / 2 - 50)
    lnkec_liver <- log(2.28e12) + kec_slope * (np_diam / 2 - 50)
    lnkec_spleen <- log(7.74e21) + kec_slope * (np_diam / 2 - 50)
    lnkec_gut <- log(3.33e15) + kec_slope * (np_diam / 2 - 50)
    lnkec_other <- log(3.33e15) + kec_slope * (np_diam / 2 - 50)
    # Koff = Kon / log(KEC) (Section 2.5.1; Supplementary Table S2), scaled
    # by phi below.

    # Per-organ scaling: the code multiplies Kon, Koff, Kdeg, Kup and KNS
    # by phi and uses phi * (generation volume) as the generation volume.
    phi_lung <- v_lung_vas / v_element
    vg_lung <- phi_lung * v_gen_element
    kon_lung <- kon * phi_lung
    koff_lung <- kon / lnkec_lung * phi_lung
    kdeg_lung <- exp(lkdeg_lung) * phi_lung
    kup_lung <- exp(lkup_lung) * phi_lung
    kupns_lung <- exp(lkupns_lung) * phi_lung
    phi_heart <- v_heart_vas / v_element
    vg_heart <- phi_heart * v_gen_element
    kon_heart <- kon * phi_heart
    koff_heart <- kon / lnkec_heart * phi_heart
    kdeg_heart <- exp(lkdeg_heart) * phi_heart
    kup_heart <- exp(lkup_heart) * phi_heart
    kupns_heart <- exp(lkupns_heart) * phi_heart
    phi_kidney <- v_kidney_vas / v_element
    vg_kidney <- phi_kidney * v_gen_element
    kon_kidney <- kon * phi_kidney
    koff_kidney <- kon / lnkec_kidney * phi_kidney
    kdeg_kidney <- exp(lkdeg_kidney) * phi_kidney
    kup_kidney <- exp(lkup_kidney) * phi_kidney
    kupns_kidney <- exp(lkupns_kidney) * phi_kidney
    phi_liver <- v_liver_vas / v_element
    vg_liver <- phi_liver * v_gen_element
    kon_liver <- kon * phi_liver
    koff_liver <- kon / lnkec_liver * phi_liver
    kdeg_liver <- exp(lkdeg_liver) * phi_liver
    kup_liver <- exp(lkup_liver) * phi_liver
    kupns_liver <- exp(lkupns_liver) * phi_liver
    phi_spleen <- v_spleen_vas / v_element
    vg_spleen <- phi_spleen * v_gen_element
    kon_spleen <- kon * phi_spleen
    koff_spleen <- kon / lnkec_spleen * phi_spleen
    kdeg_spleen <- exp(lkdeg_spleen) * phi_spleen
    kup_spleen <- exp(lkup_spleen) * phi_spleen
    kupns_spleen <- exp(lkupns_spleen) * phi_spleen
    phi_gut <- v_gut_vas / v_element
    vg_gut <- phi_gut * v_gen_element
    kon_gut <- kon * phi_gut
    koff_gut <- kon / lnkec_gut * phi_gut
    kdeg_gut <- exp(lkdeg_gut) * phi_gut
    kup_gut <- exp(lkup_gut) * phi_gut
    kupns_gut <- exp(lkupns_gut) * phi_gut
    phi_other <- v_other_vas / v_element
    vg_other <- phi_other * v_gen_element
    kon_other <- kon * phi_other
    koff_other <- kon / lnkec_other * phi_other
    kdeg_other <- exp(lkdeg_other) * phi_other
    kup_other <- exp(lkup_other) * phi_other
    kupns_other <- exp(lkupns_other) * phi_other
    kdeg_blood <- exp(lkdeg_blood)

    # States are NP amounts (mol), so each flow term is Q * amount / V. The
    # equations follow branched_model_julia.ipynb, the amount form of
    # Equations 8, 9 and 22-33. As coded, the liver generations carry the
    # hepatic-artery flow q_liver while the first liver generation receives
    # q_liver + q_spleen + q_gut and the veins receive q_hep from the last
    # liver generation; this is reproduced unchanged (see the vignette for
    # the resulting mass balance).
    # Venous blood (Eq 8 with the generation-32 outflows): fed by kidney,
    # liver (at the hepatic flow) and other.
    d/dt(venous) <- q_kidney * kidney_vas_gen32 / vg_kidney + q_hep * liver_vas_gen32 / vg_liver +
      q_other * other_vas_gen32 / vg_other - q_venous * venous / v_venous - kdeg_blood * venous
    # Arterial blood (Eq 9): fed by the heart's last generation at the venous
    # return; the authors' code divides the arterial amount by the venous volume.
    d/dt(arterial) <- q_venous * heart_vas_gen32 / vg_heart -
      (q_kidney + q_liver + q_spleen + q_gut + q_other) * arterial / v_venous - kdeg_blood * arterial
    # lung: vascular generations 1-32 (Eqs 22-31), EC generations 1-32 (Eq 32), tissue (Eq 33)
    d/dt(lung_vas_gen1) <- q_lung * heart_vas_gen32 / vg_heart - q_lung * lung_vas_gen1 / vg_lung -
      (kon_lung + kupns_lung + kdeg_lung) * lung_vas_gen1 + koff_lung * lung_ec_gen1
    d/dt(lung_vas_gen2) <- q_lung * lung_vas_gen1 / vg_lung - q_lung * lung_vas_gen2 / vg_lung -
      (kon_lung + kupns_lung + kdeg_lung) * lung_vas_gen2 + koff_lung * lung_ec_gen2
    d/dt(lung_vas_gen3) <- q_lung * lung_vas_gen2 / vg_lung - q_lung * lung_vas_gen3 / vg_lung -
      (kon_lung + kupns_lung + kdeg_lung) * lung_vas_gen3 + koff_lung * lung_ec_gen3
    d/dt(lung_vas_gen4) <- q_lung * lung_vas_gen3 / vg_lung - q_lung * lung_vas_gen4 / vg_lung -
      (kon_lung + kupns_lung + kdeg_lung) * lung_vas_gen4 + koff_lung * lung_ec_gen4
    d/dt(lung_vas_gen5) <- q_lung * lung_vas_gen4 / vg_lung - q_lung * lung_vas_gen5 / vg_lung -
      (kon_lung + kupns_lung + kdeg_lung) * lung_vas_gen5 + koff_lung * lung_ec_gen5
    d/dt(lung_vas_gen6) <- q_lung * lung_vas_gen5 / vg_lung - q_lung * lung_vas_gen6 / vg_lung -
      (kon_lung + kupns_lung + kdeg_lung) * lung_vas_gen6 + koff_lung * lung_ec_gen6
    d/dt(lung_vas_gen7) <- q_lung * lung_vas_gen6 / vg_lung - q_lung * lung_vas_gen7 / vg_lung -
      (kon_lung + kupns_lung + kdeg_lung) * lung_vas_gen7 + koff_lung * lung_ec_gen7
    d/dt(lung_vas_gen8) <- q_lung * lung_vas_gen7 / vg_lung - q_lung * lung_vas_gen8 / vg_lung -
      (kon_lung + kupns_lung + kdeg_lung) * lung_vas_gen8 + koff_lung * lung_ec_gen8
    d/dt(lung_vas_gen9) <- q_lung * lung_vas_gen8 / vg_lung - q_lung * lung_vas_gen9 / vg_lung -
      (kon_lung + kupns_lung + kdeg_lung) * lung_vas_gen9 + koff_lung * lung_ec_gen9
    d/dt(lung_vas_gen10) <- q_lung * lung_vas_gen9 / vg_lung - q_lung * lung_vas_gen10 / vg_lung -
      (kon_lung + kupns_lung + kdeg_lung) * lung_vas_gen10 + koff_lung * lung_ec_gen10
    d/dt(lung_vas_gen11) <- q_lung * lung_vas_gen10 / vg_lung - q_lung * lung_vas_gen11 / vg_lung -
      (kon_lung + kupns_lung + kdeg_lung) * lung_vas_gen11 + koff_lung * lung_ec_gen11
    d/dt(lung_vas_gen12) <- q_lung * lung_vas_gen11 / vg_lung - q_lung * lung_vas_gen12 / vg_lung -
      (kon_lung + kupns_lung + kdeg_lung) * lung_vas_gen12 + koff_lung * lung_ec_gen12
    d/dt(lung_vas_gen13) <- q_lung * lung_vas_gen12 / vg_lung - q_lung * lung_vas_gen13 / vg_lung -
      (kon_lung + kupns_lung + kdeg_lung) * lung_vas_gen13 + koff_lung * lung_ec_gen13
    d/dt(lung_vas_gen14) <- q_lung * lung_vas_gen13 / vg_lung - q_lung * lung_vas_gen14 / vg_lung -
      (kon_lung + kupns_lung + kdeg_lung) * lung_vas_gen14 + koff_lung * lung_ec_gen14
    d/dt(lung_vas_gen15) <- q_lung * lung_vas_gen14 / vg_lung - q_lung * lung_vas_gen15 / vg_lung -
      (kon_lung + kupns_lung + kdeg_lung) * lung_vas_gen15 + koff_lung * lung_ec_gen15
    d/dt(lung_vas_gen16) <- q_lung * lung_vas_gen15 / vg_lung - q_lung * lung_vas_gen16 / vg_lung -
      (kon_lung + kupns_lung + kdeg_lung) * lung_vas_gen16 + koff_lung * lung_ec_gen16
    d/dt(lung_vas_gen17) <- q_lung * lung_vas_gen16 / vg_lung - q_lung * lung_vas_gen17 / vg_lung -
      (kon_lung + kupns_lung + kdeg_lung) * lung_vas_gen17 + koff_lung * lung_ec_gen17
    d/dt(lung_vas_gen18) <- q_lung * lung_vas_gen17 / vg_lung - q_lung * lung_vas_gen18 / vg_lung -
      (kon_lung + kupns_lung + kdeg_lung) * lung_vas_gen18 + koff_lung * lung_ec_gen18
    d/dt(lung_vas_gen19) <- q_lung * lung_vas_gen18 / vg_lung - q_lung * lung_vas_gen19 / vg_lung -
      (kon_lung + kupns_lung + kdeg_lung) * lung_vas_gen19 + koff_lung * lung_ec_gen19
    d/dt(lung_vas_gen20) <- q_lung * lung_vas_gen19 / vg_lung - q_lung * lung_vas_gen20 / vg_lung -
      (kon_lung + kupns_lung + kdeg_lung) * lung_vas_gen20 + koff_lung * lung_ec_gen20
    d/dt(lung_vas_gen21) <- q_lung * lung_vas_gen20 / vg_lung - q_lung * lung_vas_gen21 / vg_lung -
      (kon_lung + kupns_lung + kdeg_lung) * lung_vas_gen21 + koff_lung * lung_ec_gen21
    d/dt(lung_vas_gen22) <- q_lung * lung_vas_gen21 / vg_lung - q_lung * lung_vas_gen22 / vg_lung -
      (kon_lung + kupns_lung + kdeg_lung) * lung_vas_gen22 + koff_lung * lung_ec_gen22
    d/dt(lung_vas_gen23) <- q_lung * lung_vas_gen22 / vg_lung - q_lung * lung_vas_gen23 / vg_lung -
      (kon_lung + kupns_lung + kdeg_lung) * lung_vas_gen23 + koff_lung * lung_ec_gen23
    d/dt(lung_vas_gen24) <- q_lung * lung_vas_gen23 / vg_lung - q_lung * lung_vas_gen24 / vg_lung -
      (kon_lung + kupns_lung + kdeg_lung) * lung_vas_gen24 + koff_lung * lung_ec_gen24
    d/dt(lung_vas_gen25) <- q_lung * lung_vas_gen24 / vg_lung - q_lung * lung_vas_gen25 / vg_lung -
      (kon_lung + kupns_lung + kdeg_lung) * lung_vas_gen25 + koff_lung * lung_ec_gen25
    d/dt(lung_vas_gen26) <- q_lung * lung_vas_gen25 / vg_lung - q_lung * lung_vas_gen26 / vg_lung -
      (kon_lung + kupns_lung + kdeg_lung) * lung_vas_gen26 + koff_lung * lung_ec_gen26
    d/dt(lung_vas_gen27) <- q_lung * lung_vas_gen26 / vg_lung - q_lung * lung_vas_gen27 / vg_lung -
      (kon_lung + kupns_lung + kdeg_lung) * lung_vas_gen27 + koff_lung * lung_ec_gen27
    d/dt(lung_vas_gen28) <- q_lung * lung_vas_gen27 / vg_lung - q_lung * lung_vas_gen28 / vg_lung -
      (kon_lung + kupns_lung + kdeg_lung) * lung_vas_gen28 + koff_lung * lung_ec_gen28
    d/dt(lung_vas_gen29) <- q_lung * lung_vas_gen28 / vg_lung - q_lung * lung_vas_gen29 / vg_lung -
      (kon_lung + kupns_lung + kdeg_lung) * lung_vas_gen29 + koff_lung * lung_ec_gen29
    d/dt(lung_vas_gen30) <- q_lung * lung_vas_gen29 / vg_lung - q_lung * lung_vas_gen30 / vg_lung -
      (kon_lung + kupns_lung + kdeg_lung) * lung_vas_gen30 + koff_lung * lung_ec_gen30
    d/dt(lung_vas_gen31) <- q_lung * lung_vas_gen30 / vg_lung - q_lung * lung_vas_gen31 / vg_lung -
      (kon_lung + kupns_lung + kdeg_lung) * lung_vas_gen31 + koff_lung * lung_ec_gen31
    d/dt(lung_vas_gen32) <- q_lung * lung_vas_gen31 / vg_lung - q_lung * lung_vas_gen32 / vg_lung -
      (kon_lung + kupns_lung + kdeg_lung) * lung_vas_gen32 + koff_lung * lung_ec_gen32
    d/dt(lung_ec_gen1) <- kon_lung * lung_vas_gen1 - (koff_lung + kup_lung + kdeg_lung) * lung_ec_gen1
    d/dt(lung_ec_gen2) <- kon_lung * lung_vas_gen2 - (koff_lung + kup_lung + kdeg_lung) * lung_ec_gen2
    d/dt(lung_ec_gen3) <- kon_lung * lung_vas_gen3 - (koff_lung + kup_lung + kdeg_lung) * lung_ec_gen3
    d/dt(lung_ec_gen4) <- kon_lung * lung_vas_gen4 - (koff_lung + kup_lung + kdeg_lung) * lung_ec_gen4
    d/dt(lung_ec_gen5) <- kon_lung * lung_vas_gen5 - (koff_lung + kup_lung + kdeg_lung) * lung_ec_gen5
    d/dt(lung_ec_gen6) <- kon_lung * lung_vas_gen6 - (koff_lung + kup_lung + kdeg_lung) * lung_ec_gen6
    d/dt(lung_ec_gen7) <- kon_lung * lung_vas_gen7 - (koff_lung + kup_lung + kdeg_lung) * lung_ec_gen7
    d/dt(lung_ec_gen8) <- kon_lung * lung_vas_gen8 - (koff_lung + kup_lung + kdeg_lung) * lung_ec_gen8
    d/dt(lung_ec_gen9) <- kon_lung * lung_vas_gen9 - (koff_lung + kup_lung + kdeg_lung) * lung_ec_gen9
    d/dt(lung_ec_gen10) <- kon_lung * lung_vas_gen10 - (koff_lung + kup_lung + kdeg_lung) * lung_ec_gen10
    d/dt(lung_ec_gen11) <- kon_lung * lung_vas_gen11 - (koff_lung + kup_lung + kdeg_lung) * lung_ec_gen11
    d/dt(lung_ec_gen12) <- kon_lung * lung_vas_gen12 - (koff_lung + kup_lung + kdeg_lung) * lung_ec_gen12
    d/dt(lung_ec_gen13) <- kon_lung * lung_vas_gen13 - (koff_lung + kup_lung + kdeg_lung) * lung_ec_gen13
    d/dt(lung_ec_gen14) <- kon_lung * lung_vas_gen14 - (koff_lung + kup_lung + kdeg_lung) * lung_ec_gen14
    d/dt(lung_ec_gen15) <- kon_lung * lung_vas_gen15 - (koff_lung + kup_lung + kdeg_lung) * lung_ec_gen15
    d/dt(lung_ec_gen16) <- kon_lung * lung_vas_gen16 - (koff_lung + kup_lung + kdeg_lung) * lung_ec_gen16
    d/dt(lung_ec_gen17) <- kon_lung * lung_vas_gen17 - (koff_lung + kup_lung + kdeg_lung) * lung_ec_gen17
    d/dt(lung_ec_gen18) <- kon_lung * lung_vas_gen18 - (koff_lung + kup_lung + kdeg_lung) * lung_ec_gen18
    d/dt(lung_ec_gen19) <- kon_lung * lung_vas_gen19 - (koff_lung + kup_lung + kdeg_lung) * lung_ec_gen19
    d/dt(lung_ec_gen20) <- kon_lung * lung_vas_gen20 - (koff_lung + kup_lung + kdeg_lung) * lung_ec_gen20
    d/dt(lung_ec_gen21) <- kon_lung * lung_vas_gen21 - (koff_lung + kup_lung + kdeg_lung) * lung_ec_gen21
    d/dt(lung_ec_gen22) <- kon_lung * lung_vas_gen22 - (koff_lung + kup_lung + kdeg_lung) * lung_ec_gen22
    d/dt(lung_ec_gen23) <- kon_lung * lung_vas_gen23 - (koff_lung + kup_lung + kdeg_lung) * lung_ec_gen23
    d/dt(lung_ec_gen24) <- kon_lung * lung_vas_gen24 - (koff_lung + kup_lung + kdeg_lung) * lung_ec_gen24
    d/dt(lung_ec_gen25) <- kon_lung * lung_vas_gen25 - (koff_lung + kup_lung + kdeg_lung) * lung_ec_gen25
    d/dt(lung_ec_gen26) <- kon_lung * lung_vas_gen26 - (koff_lung + kup_lung + kdeg_lung) * lung_ec_gen26
    d/dt(lung_ec_gen27) <- kon_lung * lung_vas_gen27 - (koff_lung + kup_lung + kdeg_lung) * lung_ec_gen27
    d/dt(lung_ec_gen28) <- kon_lung * lung_vas_gen28 - (koff_lung + kup_lung + kdeg_lung) * lung_ec_gen28
    d/dt(lung_ec_gen29) <- kon_lung * lung_vas_gen29 - (koff_lung + kup_lung + kdeg_lung) * lung_ec_gen29
    d/dt(lung_ec_gen30) <- kon_lung * lung_vas_gen30 - (koff_lung + kup_lung + kdeg_lung) * lung_ec_gen30
    d/dt(lung_ec_gen31) <- kon_lung * lung_vas_gen31 - (koff_lung + kup_lung + kdeg_lung) * lung_ec_gen31
    d/dt(lung_ec_gen32) <- kon_lung * lung_vas_gen32 - (koff_lung + kup_lung + kdeg_lung) * lung_ec_gen32
    lung_vas_total <- lung_vas_gen1 + lung_vas_gen2 + lung_vas_gen3 + lung_vas_gen4 + lung_vas_gen5 + lung_vas_gen6 + lung_vas_gen7 + lung_vas_gen8 + lung_vas_gen9 + lung_vas_gen10 + lung_vas_gen11 + lung_vas_gen12 + lung_vas_gen13 + lung_vas_gen14 + lung_vas_gen15 + lung_vas_gen16 + lung_vas_gen17 + lung_vas_gen18 + lung_vas_gen19 + lung_vas_gen20 + lung_vas_gen21 + lung_vas_gen22 + lung_vas_gen23 + lung_vas_gen24 + lung_vas_gen25 + lung_vas_gen26 + lung_vas_gen27 + lung_vas_gen28 + lung_vas_gen29 + lung_vas_gen30 + lung_vas_gen31 + lung_vas_gen32
    lung_ec_total <- lung_ec_gen1 + lung_ec_gen2 + lung_ec_gen3 + lung_ec_gen4 + lung_ec_gen5 + lung_ec_gen6 + lung_ec_gen7 + lung_ec_gen8 + lung_ec_gen9 + lung_ec_gen10 + lung_ec_gen11 + lung_ec_gen12 + lung_ec_gen13 + lung_ec_gen14 + lung_ec_gen15 + lung_ec_gen16 + lung_ec_gen17 + lung_ec_gen18 + lung_ec_gen19 + lung_ec_gen20 + lung_ec_gen21 + lung_ec_gen22 + lung_ec_gen23 + lung_ec_gen24 + lung_ec_gen25 + lung_ec_gen26 + lung_ec_gen27 + lung_ec_gen28 + lung_ec_gen29 + lung_ec_gen30 + lung_ec_gen31 + lung_ec_gen32
    d/dt(lung) <- kupns_lung * lung_vas_total + kup_lung * lung_ec_total - kdeg_lung * lung
    # heart: vascular generations 1-32 (Eqs 22-31), EC generations 1-32 (Eq 32), tissue (Eq 33)
    d/dt(heart_vas_gen1) <- q_lung * lung_vas_gen32 / vg_lung + q_venous * venous / v_venous - q_heart_chain * heart_vas_gen1 / vg_heart -
      (kon_heart + kupns_heart + kdeg_heart) * heart_vas_gen1 + koff_heart * heart_ec_gen1
    d/dt(heart_vas_gen2) <- q_heart_chain * heart_vas_gen1 / vg_heart - q_heart_chain * heart_vas_gen2 / vg_heart -
      (kon_heart + kupns_heart + kdeg_heart) * heart_vas_gen2 + koff_heart * heart_ec_gen2
    d/dt(heart_vas_gen3) <- q_heart_chain * heart_vas_gen2 / vg_heart - q_heart_chain * heart_vas_gen3 / vg_heart -
      (kon_heart + kupns_heart + kdeg_heart) * heart_vas_gen3 + koff_heart * heart_ec_gen3
    d/dt(heart_vas_gen4) <- q_heart_chain * heart_vas_gen3 / vg_heart - q_heart_chain * heart_vas_gen4 / vg_heart -
      (kon_heart + kupns_heart + kdeg_heart) * heart_vas_gen4 + koff_heart * heart_ec_gen4
    d/dt(heart_vas_gen5) <- q_heart_chain * heart_vas_gen4 / vg_heart - q_heart_chain * heart_vas_gen5 / vg_heart -
      (kon_heart + kupns_heart + kdeg_heart) * heart_vas_gen5 + koff_heart * heart_ec_gen5
    d/dt(heart_vas_gen6) <- q_heart_chain * heart_vas_gen5 / vg_heart - q_heart_chain * heart_vas_gen6 / vg_heart -
      (kon_heart + kupns_heart + kdeg_heart) * heart_vas_gen6 + koff_heart * heart_ec_gen6
    d/dt(heart_vas_gen7) <- q_heart_chain * heart_vas_gen6 / vg_heart - q_heart_chain * heart_vas_gen7 / vg_heart -
      (kon_heart + kupns_heart + kdeg_heart) * heart_vas_gen7 + koff_heart * heart_ec_gen7
    d/dt(heart_vas_gen8) <- q_heart_chain * heart_vas_gen7 / vg_heart - q_heart_chain * heart_vas_gen8 / vg_heart -
      (kon_heart + kupns_heart + kdeg_heart) * heart_vas_gen8 + koff_heart * heart_ec_gen8
    d/dt(heart_vas_gen9) <- q_heart_chain * heart_vas_gen8 / vg_heart - q_heart_chain * heart_vas_gen9 / vg_heart -
      (kon_heart + kupns_heart + kdeg_heart) * heart_vas_gen9 + koff_heart * heart_ec_gen9
    d/dt(heart_vas_gen10) <- q_heart_chain * heart_vas_gen9 / vg_heart - q_heart_chain * heart_vas_gen10 / vg_heart -
      (kon_heart + kupns_heart + kdeg_heart) * heart_vas_gen10 + koff_heart * heart_ec_gen10
    d/dt(heart_vas_gen11) <- q_heart_chain * heart_vas_gen10 / vg_heart - q_heart_chain * heart_vas_gen11 / vg_heart -
      (kon_heart + kupns_heart + kdeg_heart) * heart_vas_gen11 + koff_heart * heart_ec_gen11
    d/dt(heart_vas_gen12) <- q_heart_chain * heart_vas_gen11 / vg_heart - q_heart_chain * heart_vas_gen12 / vg_heart -
      (kon_heart + kupns_heart + kdeg_heart) * heart_vas_gen12 + koff_heart * heart_ec_gen12
    d/dt(heart_vas_gen13) <- q_heart_chain * heart_vas_gen12 / vg_heart - q_heart_chain * heart_vas_gen13 / vg_heart -
      (kon_heart + kupns_heart + kdeg_heart) * heart_vas_gen13 + koff_heart * heart_ec_gen13
    d/dt(heart_vas_gen14) <- q_heart_chain * heart_vas_gen13 / vg_heart - q_heart_chain * heart_vas_gen14 / vg_heart -
      (kon_heart + kupns_heart + kdeg_heart) * heart_vas_gen14 + koff_heart * heart_ec_gen14
    d/dt(heart_vas_gen15) <- q_heart_chain * heart_vas_gen14 / vg_heart - q_heart_chain * heart_vas_gen15 / vg_heart -
      (kon_heart + kupns_heart + kdeg_heart) * heart_vas_gen15 + koff_heart * heart_ec_gen15
    d/dt(heart_vas_gen16) <- q_heart_chain * heart_vas_gen15 / vg_heart - q_heart_chain * heart_vas_gen16 / vg_heart -
      (kon_heart + kupns_heart + kdeg_heart) * heart_vas_gen16 + koff_heart * heart_ec_gen16
    d/dt(heart_vas_gen17) <- q_heart_chain * heart_vas_gen16 / vg_heart - q_heart_chain * heart_vas_gen17 / vg_heart -
      (kon_heart + kupns_heart + kdeg_heart) * heart_vas_gen17 + koff_heart * heart_ec_gen17
    d/dt(heart_vas_gen18) <- q_heart_chain * heart_vas_gen17 / vg_heart - q_heart_chain * heart_vas_gen18 / vg_heart -
      (kon_heart + kupns_heart + kdeg_heart) * heart_vas_gen18 + koff_heart * heart_ec_gen18
    d/dt(heart_vas_gen19) <- q_heart_chain * heart_vas_gen18 / vg_heart - q_heart_chain * heart_vas_gen19 / vg_heart -
      (kon_heart + kupns_heart + kdeg_heart) * heart_vas_gen19 + koff_heart * heart_ec_gen19
    d/dt(heart_vas_gen20) <- q_heart_chain * heart_vas_gen19 / vg_heart - q_heart_chain * heart_vas_gen20 / vg_heart -
      (kon_heart + kupns_heart + kdeg_heart) * heart_vas_gen20 + koff_heart * heart_ec_gen20
    d/dt(heart_vas_gen21) <- q_heart_chain * heart_vas_gen20 / vg_heart - q_heart_chain * heart_vas_gen21 / vg_heart -
      (kon_heart + kupns_heart + kdeg_heart) * heart_vas_gen21 + koff_heart * heart_ec_gen21
    d/dt(heart_vas_gen22) <- q_heart_chain * heart_vas_gen21 / vg_heart - q_heart_chain * heart_vas_gen22 / vg_heart -
      (kon_heart + kupns_heart + kdeg_heart) * heart_vas_gen22 + koff_heart * heart_ec_gen22
    d/dt(heart_vas_gen23) <- q_heart_chain * heart_vas_gen22 / vg_heart - q_heart_chain * heart_vas_gen23 / vg_heart -
      (kon_heart + kupns_heart + kdeg_heart) * heart_vas_gen23 + koff_heart * heart_ec_gen23
    d/dt(heart_vas_gen24) <- q_heart_chain * heart_vas_gen23 / vg_heart - q_heart_chain * heart_vas_gen24 / vg_heart -
      (kon_heart + kupns_heart + kdeg_heart) * heart_vas_gen24 + koff_heart * heart_ec_gen24
    d/dt(heart_vas_gen25) <- q_heart_chain * heart_vas_gen24 / vg_heart - q_heart_chain * heart_vas_gen25 / vg_heart -
      (kon_heart + kupns_heart + kdeg_heart) * heart_vas_gen25 + koff_heart * heart_ec_gen25
    d/dt(heart_vas_gen26) <- q_heart_chain * heart_vas_gen25 / vg_heart - q_heart_chain * heart_vas_gen26 / vg_heart -
      (kon_heart + kupns_heart + kdeg_heart) * heart_vas_gen26 + koff_heart * heart_ec_gen26
    d/dt(heart_vas_gen27) <- q_heart_chain * heart_vas_gen26 / vg_heart - q_heart_chain * heart_vas_gen27 / vg_heart -
      (kon_heart + kupns_heart + kdeg_heart) * heart_vas_gen27 + koff_heart * heart_ec_gen27
    d/dt(heart_vas_gen28) <- q_heart_chain * heart_vas_gen27 / vg_heart - q_heart_chain * heart_vas_gen28 / vg_heart -
      (kon_heart + kupns_heart + kdeg_heart) * heart_vas_gen28 + koff_heart * heart_ec_gen28
    d/dt(heart_vas_gen29) <- q_heart_chain * heart_vas_gen28 / vg_heart - q_heart_chain * heart_vas_gen29 / vg_heart -
      (kon_heart + kupns_heart + kdeg_heart) * heart_vas_gen29 + koff_heart * heart_ec_gen29
    d/dt(heart_vas_gen30) <- q_heart_chain * heart_vas_gen29 / vg_heart - q_heart_chain * heart_vas_gen30 / vg_heart -
      (kon_heart + kupns_heart + kdeg_heart) * heart_vas_gen30 + koff_heart * heart_ec_gen30
    d/dt(heart_vas_gen31) <- q_heart_chain * heart_vas_gen30 / vg_heart - q_heart_chain * heart_vas_gen31 / vg_heart -
      (kon_heart + kupns_heart + kdeg_heart) * heart_vas_gen31 + koff_heart * heart_ec_gen31
    d/dt(heart_vas_gen32) <- q_heart_chain * heart_vas_gen31 / vg_heart - q_heart_chain * heart_vas_gen32 / vg_heart -
      (kon_heart + kupns_heart + kdeg_heart) * heart_vas_gen32 + koff_heart * heart_ec_gen32
    d/dt(heart_ec_gen1) <- kon_heart * heart_vas_gen1 - (koff_heart + kup_heart + kdeg_heart) * heart_ec_gen1
    d/dt(heart_ec_gen2) <- kon_heart * heart_vas_gen2 - (koff_heart + kup_heart + kdeg_heart) * heart_ec_gen2
    d/dt(heart_ec_gen3) <- kon_heart * heart_vas_gen3 - (koff_heart + kup_heart + kdeg_heart) * heart_ec_gen3
    d/dt(heart_ec_gen4) <- kon_heart * heart_vas_gen4 - (koff_heart + kup_heart + kdeg_heart) * heart_ec_gen4
    d/dt(heart_ec_gen5) <- kon_heart * heart_vas_gen5 - (koff_heart + kup_heart + kdeg_heart) * heart_ec_gen5
    d/dt(heart_ec_gen6) <- kon_heart * heart_vas_gen6 - (koff_heart + kup_heart + kdeg_heart) * heart_ec_gen6
    d/dt(heart_ec_gen7) <- kon_heart * heart_vas_gen7 - (koff_heart + kup_heart + kdeg_heart) * heart_ec_gen7
    d/dt(heart_ec_gen8) <- kon_heart * heart_vas_gen8 - (koff_heart + kup_heart + kdeg_heart) * heart_ec_gen8
    d/dt(heart_ec_gen9) <- kon_heart * heart_vas_gen9 - (koff_heart + kup_heart + kdeg_heart) * heart_ec_gen9
    d/dt(heart_ec_gen10) <- kon_heart * heart_vas_gen10 - (koff_heart + kup_heart + kdeg_heart) * heart_ec_gen10
    d/dt(heart_ec_gen11) <- kon_heart * heart_vas_gen11 - (koff_heart + kup_heart + kdeg_heart) * heart_ec_gen11
    d/dt(heart_ec_gen12) <- kon_heart * heart_vas_gen12 - (koff_heart + kup_heart + kdeg_heart) * heart_ec_gen12
    d/dt(heart_ec_gen13) <- kon_heart * heart_vas_gen13 - (koff_heart + kup_heart + kdeg_heart) * heart_ec_gen13
    d/dt(heart_ec_gen14) <- kon_heart * heart_vas_gen14 - (koff_heart + kup_heart + kdeg_heart) * heart_ec_gen14
    d/dt(heart_ec_gen15) <- kon_heart * heart_vas_gen15 - (koff_heart + kup_heart + kdeg_heart) * heart_ec_gen15
    d/dt(heart_ec_gen16) <- kon_heart * heart_vas_gen16 - (koff_heart + kup_heart + kdeg_heart) * heart_ec_gen16
    d/dt(heart_ec_gen17) <- kon_heart * heart_vas_gen17 - (koff_heart + kup_heart + kdeg_heart) * heart_ec_gen17
    d/dt(heart_ec_gen18) <- kon_heart * heart_vas_gen18 - (koff_heart + kup_heart + kdeg_heart) * heart_ec_gen18
    d/dt(heart_ec_gen19) <- kon_heart * heart_vas_gen19 - (koff_heart + kup_heart + kdeg_heart) * heart_ec_gen19
    d/dt(heart_ec_gen20) <- kon_heart * heart_vas_gen20 - (koff_heart + kup_heart + kdeg_heart) * heart_ec_gen20
    d/dt(heart_ec_gen21) <- kon_heart * heart_vas_gen21 - (koff_heart + kup_heart + kdeg_heart) * heart_ec_gen21
    d/dt(heart_ec_gen22) <- kon_heart * heart_vas_gen22 - (koff_heart + kup_heart + kdeg_heart) * heart_ec_gen22
    d/dt(heart_ec_gen23) <- kon_heart * heart_vas_gen23 - (koff_heart + kup_heart + kdeg_heart) * heart_ec_gen23
    d/dt(heart_ec_gen24) <- kon_heart * heart_vas_gen24 - (koff_heart + kup_heart + kdeg_heart) * heart_ec_gen24
    d/dt(heart_ec_gen25) <- kon_heart * heart_vas_gen25 - (koff_heart + kup_heart + kdeg_heart) * heart_ec_gen25
    d/dt(heart_ec_gen26) <- kon_heart * heart_vas_gen26 - (koff_heart + kup_heart + kdeg_heart) * heart_ec_gen26
    d/dt(heart_ec_gen27) <- kon_heart * heart_vas_gen27 - (koff_heart + kup_heart + kdeg_heart) * heart_ec_gen27
    d/dt(heart_ec_gen28) <- kon_heart * heart_vas_gen28 - (koff_heart + kup_heart + kdeg_heart) * heart_ec_gen28
    d/dt(heart_ec_gen29) <- kon_heart * heart_vas_gen29 - (koff_heart + kup_heart + kdeg_heart) * heart_ec_gen29
    d/dt(heart_ec_gen30) <- kon_heart * heart_vas_gen30 - (koff_heart + kup_heart + kdeg_heart) * heart_ec_gen30
    d/dt(heart_ec_gen31) <- kon_heart * heart_vas_gen31 - (koff_heart + kup_heart + kdeg_heart) * heart_ec_gen31
    d/dt(heart_ec_gen32) <- kon_heart * heart_vas_gen32 - (koff_heart + kup_heart + kdeg_heart) * heart_ec_gen32
    heart_vas_total <- heart_vas_gen1 + heart_vas_gen2 + heart_vas_gen3 + heart_vas_gen4 + heart_vas_gen5 + heart_vas_gen6 + heart_vas_gen7 + heart_vas_gen8 + heart_vas_gen9 + heart_vas_gen10 + heart_vas_gen11 + heart_vas_gen12 + heart_vas_gen13 + heart_vas_gen14 + heart_vas_gen15 + heart_vas_gen16 + heart_vas_gen17 + heart_vas_gen18 + heart_vas_gen19 + heart_vas_gen20 + heart_vas_gen21 + heart_vas_gen22 + heart_vas_gen23 + heart_vas_gen24 + heart_vas_gen25 + heart_vas_gen26 + heart_vas_gen27 + heart_vas_gen28 + heart_vas_gen29 + heart_vas_gen30 + heart_vas_gen31 + heart_vas_gen32
    heart_ec_total <- heart_ec_gen1 + heart_ec_gen2 + heart_ec_gen3 + heart_ec_gen4 + heart_ec_gen5 + heart_ec_gen6 + heart_ec_gen7 + heart_ec_gen8 + heart_ec_gen9 + heart_ec_gen10 + heart_ec_gen11 + heart_ec_gen12 + heart_ec_gen13 + heart_ec_gen14 + heart_ec_gen15 + heart_ec_gen16 + heart_ec_gen17 + heart_ec_gen18 + heart_ec_gen19 + heart_ec_gen20 + heart_ec_gen21 + heart_ec_gen22 + heart_ec_gen23 + heart_ec_gen24 + heart_ec_gen25 + heart_ec_gen26 + heart_ec_gen27 + heart_ec_gen28 + heart_ec_gen29 + heart_ec_gen30 + heart_ec_gen31 + heart_ec_gen32
    d/dt(heart) <- kupns_heart * heart_vas_total + kup_heart * heart_ec_total - kdeg_heart * heart
    # kidney: vascular generations 1-32 (Eqs 22-31), EC generations 1-32 (Eq 32), tissue (Eq 33)
    d/dt(kidney_vas_gen1) <- q_kidney * arterial / v_venous - q_kidney * kidney_vas_gen1 / vg_kidney -
      (kon_kidney + kupns_kidney + kdeg_kidney) * kidney_vas_gen1 + koff_kidney * kidney_ec_gen1
    d/dt(kidney_vas_gen2) <- q_kidney * kidney_vas_gen1 / vg_kidney - q_kidney * kidney_vas_gen2 / vg_kidney -
      (kon_kidney + kupns_kidney + kdeg_kidney) * kidney_vas_gen2 + koff_kidney * kidney_ec_gen2
    d/dt(kidney_vas_gen3) <- q_kidney * kidney_vas_gen2 / vg_kidney - q_kidney * kidney_vas_gen3 / vg_kidney -
      (kon_kidney + kupns_kidney + kdeg_kidney) * kidney_vas_gen3 + koff_kidney * kidney_ec_gen3
    d/dt(kidney_vas_gen4) <- q_kidney * kidney_vas_gen3 / vg_kidney - q_kidney * kidney_vas_gen4 / vg_kidney -
      (kon_kidney + kupns_kidney + kdeg_kidney) * kidney_vas_gen4 + koff_kidney * kidney_ec_gen4
    d/dt(kidney_vas_gen5) <- q_kidney * kidney_vas_gen4 / vg_kidney - q_kidney * kidney_vas_gen5 / vg_kidney -
      (kon_kidney + kupns_kidney + kdeg_kidney) * kidney_vas_gen5 + koff_kidney * kidney_ec_gen5
    d/dt(kidney_vas_gen6) <- q_kidney * kidney_vas_gen5 / vg_kidney - q_kidney * kidney_vas_gen6 / vg_kidney -
      (kon_kidney + kupns_kidney + kdeg_kidney) * kidney_vas_gen6 + koff_kidney * kidney_ec_gen6
    d/dt(kidney_vas_gen7) <- q_kidney * kidney_vas_gen6 / vg_kidney - q_kidney * kidney_vas_gen7 / vg_kidney -
      (kon_kidney + kupns_kidney + kdeg_kidney) * kidney_vas_gen7 + koff_kidney * kidney_ec_gen7
    d/dt(kidney_vas_gen8) <- q_kidney * kidney_vas_gen7 / vg_kidney - q_kidney * kidney_vas_gen8 / vg_kidney -
      (kon_kidney + kupns_kidney + kdeg_kidney) * kidney_vas_gen8 + koff_kidney * kidney_ec_gen8
    d/dt(kidney_vas_gen9) <- q_kidney * kidney_vas_gen8 / vg_kidney - q_kidney * kidney_vas_gen9 / vg_kidney -
      (kon_kidney + kupns_kidney + kdeg_kidney) * kidney_vas_gen9 + koff_kidney * kidney_ec_gen9
    d/dt(kidney_vas_gen10) <- q_kidney * kidney_vas_gen9 / vg_kidney - q_kidney * kidney_vas_gen10 / vg_kidney -
      (kon_kidney + kupns_kidney + kdeg_kidney) * kidney_vas_gen10 + koff_kidney * kidney_ec_gen10
    d/dt(kidney_vas_gen11) <- q_kidney * kidney_vas_gen10 / vg_kidney - q_kidney * kidney_vas_gen11 / vg_kidney -
      (kon_kidney + kupns_kidney + kdeg_kidney) * kidney_vas_gen11 + koff_kidney * kidney_ec_gen11
    d/dt(kidney_vas_gen12) <- q_kidney * kidney_vas_gen11 / vg_kidney - q_kidney * kidney_vas_gen12 / vg_kidney -
      (kon_kidney + kupns_kidney + kdeg_kidney) * kidney_vas_gen12 + koff_kidney * kidney_ec_gen12
    d/dt(kidney_vas_gen13) <- q_kidney * kidney_vas_gen12 / vg_kidney - q_kidney * kidney_vas_gen13 / vg_kidney -
      (kon_kidney + kupns_kidney + kdeg_kidney) * kidney_vas_gen13 + koff_kidney * kidney_ec_gen13
    d/dt(kidney_vas_gen14) <- q_kidney * kidney_vas_gen13 / vg_kidney - q_kidney * kidney_vas_gen14 / vg_kidney -
      (kon_kidney + kupns_kidney + kdeg_kidney) * kidney_vas_gen14 + koff_kidney * kidney_ec_gen14
    d/dt(kidney_vas_gen15) <- q_kidney * kidney_vas_gen14 / vg_kidney - q_kidney * kidney_vas_gen15 / vg_kidney -
      (kon_kidney + kupns_kidney + kdeg_kidney) * kidney_vas_gen15 + koff_kidney * kidney_ec_gen15
    d/dt(kidney_vas_gen16) <- q_kidney * kidney_vas_gen15 / vg_kidney - q_kidney * kidney_vas_gen16 / vg_kidney -
      (kon_kidney + kupns_kidney + kdeg_kidney) * kidney_vas_gen16 + koff_kidney * kidney_ec_gen16
    d/dt(kidney_vas_gen17) <- q_kidney * kidney_vas_gen16 / vg_kidney - q_kidney * kidney_vas_gen17 / vg_kidney -
      (kon_kidney + kupns_kidney + kdeg_kidney) * kidney_vas_gen17 + koff_kidney * kidney_ec_gen17
    d/dt(kidney_vas_gen18) <- q_kidney * kidney_vas_gen17 / vg_kidney - q_kidney * kidney_vas_gen18 / vg_kidney -
      (kon_kidney + kupns_kidney + kdeg_kidney) * kidney_vas_gen18 + koff_kidney * kidney_ec_gen18
    d/dt(kidney_vas_gen19) <- q_kidney * kidney_vas_gen18 / vg_kidney - q_kidney * kidney_vas_gen19 / vg_kidney -
      (kon_kidney + kupns_kidney + kdeg_kidney) * kidney_vas_gen19 + koff_kidney * kidney_ec_gen19
    d/dt(kidney_vas_gen20) <- q_kidney * kidney_vas_gen19 / vg_kidney - q_kidney * kidney_vas_gen20 / vg_kidney -
      (kon_kidney + kupns_kidney + kdeg_kidney) * kidney_vas_gen20 + koff_kidney * kidney_ec_gen20
    d/dt(kidney_vas_gen21) <- q_kidney * kidney_vas_gen20 / vg_kidney - q_kidney * kidney_vas_gen21 / vg_kidney -
      (kon_kidney + kupns_kidney + kdeg_kidney) * kidney_vas_gen21 + koff_kidney * kidney_ec_gen21
    d/dt(kidney_vas_gen22) <- q_kidney * kidney_vas_gen21 / vg_kidney - q_kidney * kidney_vas_gen22 / vg_kidney -
      (kon_kidney + kupns_kidney + kdeg_kidney) * kidney_vas_gen22 + koff_kidney * kidney_ec_gen22
    d/dt(kidney_vas_gen23) <- q_kidney * kidney_vas_gen22 / vg_kidney - q_kidney * kidney_vas_gen23 / vg_kidney -
      (kon_kidney + kupns_kidney + kdeg_kidney) * kidney_vas_gen23 + koff_kidney * kidney_ec_gen23
    d/dt(kidney_vas_gen24) <- q_kidney * kidney_vas_gen23 / vg_kidney - q_kidney * kidney_vas_gen24 / vg_kidney -
      (kon_kidney + kupns_kidney + kdeg_kidney) * kidney_vas_gen24 + koff_kidney * kidney_ec_gen24
    d/dt(kidney_vas_gen25) <- q_kidney * kidney_vas_gen24 / vg_kidney - q_kidney * kidney_vas_gen25 / vg_kidney -
      (kon_kidney + kupns_kidney + kdeg_kidney) * kidney_vas_gen25 + koff_kidney * kidney_ec_gen25
    d/dt(kidney_vas_gen26) <- q_kidney * kidney_vas_gen25 / vg_kidney - q_kidney * kidney_vas_gen26 / vg_kidney -
      (kon_kidney + kupns_kidney + kdeg_kidney) * kidney_vas_gen26 + koff_kidney * kidney_ec_gen26
    d/dt(kidney_vas_gen27) <- q_kidney * kidney_vas_gen26 / vg_kidney - q_kidney * kidney_vas_gen27 / vg_kidney -
      (kon_kidney + kupns_kidney + kdeg_kidney) * kidney_vas_gen27 + koff_kidney * kidney_ec_gen27
    d/dt(kidney_vas_gen28) <- q_kidney * kidney_vas_gen27 / vg_kidney - q_kidney * kidney_vas_gen28 / vg_kidney -
      (kon_kidney + kupns_kidney + kdeg_kidney) * kidney_vas_gen28 + koff_kidney * kidney_ec_gen28
    d/dt(kidney_vas_gen29) <- q_kidney * kidney_vas_gen28 / vg_kidney - q_kidney * kidney_vas_gen29 / vg_kidney -
      (kon_kidney + kupns_kidney + kdeg_kidney) * kidney_vas_gen29 + koff_kidney * kidney_ec_gen29
    d/dt(kidney_vas_gen30) <- q_kidney * kidney_vas_gen29 / vg_kidney - q_kidney * kidney_vas_gen30 / vg_kidney -
      (kon_kidney + kupns_kidney + kdeg_kidney) * kidney_vas_gen30 + koff_kidney * kidney_ec_gen30
    d/dt(kidney_vas_gen31) <- q_kidney * kidney_vas_gen30 / vg_kidney - q_kidney * kidney_vas_gen31 / vg_kidney -
      (kon_kidney + kupns_kidney + kdeg_kidney) * kidney_vas_gen31 + koff_kidney * kidney_ec_gen31
    d/dt(kidney_vas_gen32) <- q_kidney * kidney_vas_gen31 / vg_kidney - q_kidney * kidney_vas_gen32 / vg_kidney -
      (kon_kidney + kupns_kidney + kdeg_kidney) * kidney_vas_gen32 + koff_kidney * kidney_ec_gen32
    d/dt(kidney_ec_gen1) <- kon_kidney * kidney_vas_gen1 - (koff_kidney + kup_kidney + kdeg_kidney) * kidney_ec_gen1
    d/dt(kidney_ec_gen2) <- kon_kidney * kidney_vas_gen2 - (koff_kidney + kup_kidney + kdeg_kidney) * kidney_ec_gen2
    d/dt(kidney_ec_gen3) <- kon_kidney * kidney_vas_gen3 - (koff_kidney + kup_kidney + kdeg_kidney) * kidney_ec_gen3
    d/dt(kidney_ec_gen4) <- kon_kidney * kidney_vas_gen4 - (koff_kidney + kup_kidney + kdeg_kidney) * kidney_ec_gen4
    d/dt(kidney_ec_gen5) <- kon_kidney * kidney_vas_gen5 - (koff_kidney + kup_kidney + kdeg_kidney) * kidney_ec_gen5
    d/dt(kidney_ec_gen6) <- kon_kidney * kidney_vas_gen6 - (koff_kidney + kup_kidney + kdeg_kidney) * kidney_ec_gen6
    d/dt(kidney_ec_gen7) <- kon_kidney * kidney_vas_gen7 - (koff_kidney + kup_kidney + kdeg_kidney) * kidney_ec_gen7
    d/dt(kidney_ec_gen8) <- kon_kidney * kidney_vas_gen8 - (koff_kidney + kup_kidney + kdeg_kidney) * kidney_ec_gen8
    d/dt(kidney_ec_gen9) <- kon_kidney * kidney_vas_gen9 - (koff_kidney + kup_kidney + kdeg_kidney) * kidney_ec_gen9
    d/dt(kidney_ec_gen10) <- kon_kidney * kidney_vas_gen10 - (koff_kidney + kup_kidney + kdeg_kidney) * kidney_ec_gen10
    d/dt(kidney_ec_gen11) <- kon_kidney * kidney_vas_gen11 - (koff_kidney + kup_kidney + kdeg_kidney) * kidney_ec_gen11
    d/dt(kidney_ec_gen12) <- kon_kidney * kidney_vas_gen12 - (koff_kidney + kup_kidney + kdeg_kidney) * kidney_ec_gen12
    d/dt(kidney_ec_gen13) <- kon_kidney * kidney_vas_gen13 - (koff_kidney + kup_kidney + kdeg_kidney) * kidney_ec_gen13
    d/dt(kidney_ec_gen14) <- kon_kidney * kidney_vas_gen14 - (koff_kidney + kup_kidney + kdeg_kidney) * kidney_ec_gen14
    d/dt(kidney_ec_gen15) <- kon_kidney * kidney_vas_gen15 - (koff_kidney + kup_kidney + kdeg_kidney) * kidney_ec_gen15
    d/dt(kidney_ec_gen16) <- kon_kidney * kidney_vas_gen16 - (koff_kidney + kup_kidney + kdeg_kidney) * kidney_ec_gen16
    d/dt(kidney_ec_gen17) <- kon_kidney * kidney_vas_gen17 - (koff_kidney + kup_kidney + kdeg_kidney) * kidney_ec_gen17
    d/dt(kidney_ec_gen18) <- kon_kidney * kidney_vas_gen18 - (koff_kidney + kup_kidney + kdeg_kidney) * kidney_ec_gen18
    d/dt(kidney_ec_gen19) <- kon_kidney * kidney_vas_gen19 - (koff_kidney + kup_kidney + kdeg_kidney) * kidney_ec_gen19
    d/dt(kidney_ec_gen20) <- kon_kidney * kidney_vas_gen20 - (koff_kidney + kup_kidney + kdeg_kidney) * kidney_ec_gen20
    d/dt(kidney_ec_gen21) <- kon_kidney * kidney_vas_gen21 - (koff_kidney + kup_kidney + kdeg_kidney) * kidney_ec_gen21
    d/dt(kidney_ec_gen22) <- kon_kidney * kidney_vas_gen22 - (koff_kidney + kup_kidney + kdeg_kidney) * kidney_ec_gen22
    d/dt(kidney_ec_gen23) <- kon_kidney * kidney_vas_gen23 - (koff_kidney + kup_kidney + kdeg_kidney) * kidney_ec_gen23
    d/dt(kidney_ec_gen24) <- kon_kidney * kidney_vas_gen24 - (koff_kidney + kup_kidney + kdeg_kidney) * kidney_ec_gen24
    d/dt(kidney_ec_gen25) <- kon_kidney * kidney_vas_gen25 - (koff_kidney + kup_kidney + kdeg_kidney) * kidney_ec_gen25
    d/dt(kidney_ec_gen26) <- kon_kidney * kidney_vas_gen26 - (koff_kidney + kup_kidney + kdeg_kidney) * kidney_ec_gen26
    d/dt(kidney_ec_gen27) <- kon_kidney * kidney_vas_gen27 - (koff_kidney + kup_kidney + kdeg_kidney) * kidney_ec_gen27
    d/dt(kidney_ec_gen28) <- kon_kidney * kidney_vas_gen28 - (koff_kidney + kup_kidney + kdeg_kidney) * kidney_ec_gen28
    d/dt(kidney_ec_gen29) <- kon_kidney * kidney_vas_gen29 - (koff_kidney + kup_kidney + kdeg_kidney) * kidney_ec_gen29
    d/dt(kidney_ec_gen30) <- kon_kidney * kidney_vas_gen30 - (koff_kidney + kup_kidney + kdeg_kidney) * kidney_ec_gen30
    d/dt(kidney_ec_gen31) <- kon_kidney * kidney_vas_gen31 - (koff_kidney + kup_kidney + kdeg_kidney) * kidney_ec_gen31
    d/dt(kidney_ec_gen32) <- kon_kidney * kidney_vas_gen32 - (koff_kidney + kup_kidney + kdeg_kidney) * kidney_ec_gen32
    kidney_vas_total <- kidney_vas_gen1 + kidney_vas_gen2 + kidney_vas_gen3 + kidney_vas_gen4 + kidney_vas_gen5 + kidney_vas_gen6 + kidney_vas_gen7 + kidney_vas_gen8 + kidney_vas_gen9 + kidney_vas_gen10 + kidney_vas_gen11 + kidney_vas_gen12 + kidney_vas_gen13 + kidney_vas_gen14 + kidney_vas_gen15 + kidney_vas_gen16 + kidney_vas_gen17 + kidney_vas_gen18 + kidney_vas_gen19 + kidney_vas_gen20 + kidney_vas_gen21 + kidney_vas_gen22 + kidney_vas_gen23 + kidney_vas_gen24 + kidney_vas_gen25 + kidney_vas_gen26 + kidney_vas_gen27 + kidney_vas_gen28 + kidney_vas_gen29 + kidney_vas_gen30 + kidney_vas_gen31 + kidney_vas_gen32
    kidney_ec_total <- kidney_ec_gen1 + kidney_ec_gen2 + kidney_ec_gen3 + kidney_ec_gen4 + kidney_ec_gen5 + kidney_ec_gen6 + kidney_ec_gen7 + kidney_ec_gen8 + kidney_ec_gen9 + kidney_ec_gen10 + kidney_ec_gen11 + kidney_ec_gen12 + kidney_ec_gen13 + kidney_ec_gen14 + kidney_ec_gen15 + kidney_ec_gen16 + kidney_ec_gen17 + kidney_ec_gen18 + kidney_ec_gen19 + kidney_ec_gen20 + kidney_ec_gen21 + kidney_ec_gen22 + kidney_ec_gen23 + kidney_ec_gen24 + kidney_ec_gen25 + kidney_ec_gen26 + kidney_ec_gen27 + kidney_ec_gen28 + kidney_ec_gen29 + kidney_ec_gen30 + kidney_ec_gen31 + kidney_ec_gen32
    d/dt(kidney) <- kupns_kidney * kidney_vas_total + kup_kidney * kidney_ec_total - kdeg_kidney * kidney
    # liver: vascular generations 1-32 (Eqs 22-31), EC generations 1-32 (Eq 32), tissue (Eq 33)
    d/dt(liver_vas_gen1) <- q_liver * arterial / v_venous + q_spleen * spleen_vas_gen32 / vg_spleen + q_gut * gut_vas_gen32 / vg_gut - q_liver * liver_vas_gen1 / vg_liver -
      (kon_liver + kupns_liver + kdeg_liver) * liver_vas_gen1 + koff_liver * liver_ec_gen1
    d/dt(liver_vas_gen2) <- q_liver * liver_vas_gen1 / vg_liver - q_liver * liver_vas_gen2 / vg_liver -
      (kon_liver + kupns_liver + kdeg_liver) * liver_vas_gen2 + koff_liver * liver_ec_gen2
    d/dt(liver_vas_gen3) <- q_liver * liver_vas_gen2 / vg_liver - q_liver * liver_vas_gen3 / vg_liver -
      (kon_liver + kupns_liver + kdeg_liver) * liver_vas_gen3 + koff_liver * liver_ec_gen3
    d/dt(liver_vas_gen4) <- q_liver * liver_vas_gen3 / vg_liver - q_liver * liver_vas_gen4 / vg_liver -
      (kon_liver + kupns_liver + kdeg_liver) * liver_vas_gen4 + koff_liver * liver_ec_gen4
    d/dt(liver_vas_gen5) <- q_liver * liver_vas_gen4 / vg_liver - q_liver * liver_vas_gen5 / vg_liver -
      (kon_liver + kupns_liver + kdeg_liver) * liver_vas_gen5 + koff_liver * liver_ec_gen5
    d/dt(liver_vas_gen6) <- q_liver * liver_vas_gen5 / vg_liver - q_liver * liver_vas_gen6 / vg_liver -
      (kon_liver + kupns_liver + kdeg_liver) * liver_vas_gen6 + koff_liver * liver_ec_gen6
    d/dt(liver_vas_gen7) <- q_liver * liver_vas_gen6 / vg_liver - q_liver * liver_vas_gen7 / vg_liver -
      (kon_liver + kupns_liver + kdeg_liver) * liver_vas_gen7 + koff_liver * liver_ec_gen7
    d/dt(liver_vas_gen8) <- q_liver * liver_vas_gen7 / vg_liver - q_liver * liver_vas_gen8 / vg_liver -
      (kon_liver + kupns_liver + kdeg_liver) * liver_vas_gen8 + koff_liver * liver_ec_gen8
    d/dt(liver_vas_gen9) <- q_liver * liver_vas_gen8 / vg_liver - q_liver * liver_vas_gen9 / vg_liver -
      (kon_liver + kupns_liver + kdeg_liver) * liver_vas_gen9 + koff_liver * liver_ec_gen9
    d/dt(liver_vas_gen10) <- q_liver * liver_vas_gen9 / vg_liver - q_liver * liver_vas_gen10 / vg_liver -
      (kon_liver + kupns_liver + kdeg_liver) * liver_vas_gen10 + koff_liver * liver_ec_gen10
    d/dt(liver_vas_gen11) <- q_liver * liver_vas_gen10 / vg_liver - q_liver * liver_vas_gen11 / vg_liver -
      (kon_liver + kupns_liver + kdeg_liver) * liver_vas_gen11 + koff_liver * liver_ec_gen11
    d/dt(liver_vas_gen12) <- q_liver * liver_vas_gen11 / vg_liver - q_liver * liver_vas_gen12 / vg_liver -
      (kon_liver + kupns_liver + kdeg_liver) * liver_vas_gen12 + koff_liver * liver_ec_gen12
    d/dt(liver_vas_gen13) <- q_liver * liver_vas_gen12 / vg_liver - q_liver * liver_vas_gen13 / vg_liver -
      (kon_liver + kupns_liver + kdeg_liver) * liver_vas_gen13 + koff_liver * liver_ec_gen13
    d/dt(liver_vas_gen14) <- q_liver * liver_vas_gen13 / vg_liver - q_liver * liver_vas_gen14 / vg_liver -
      (kon_liver + kupns_liver + kdeg_liver) * liver_vas_gen14 + koff_liver * liver_ec_gen14
    d/dt(liver_vas_gen15) <- q_liver * liver_vas_gen14 / vg_liver - q_liver * liver_vas_gen15 / vg_liver -
      (kon_liver + kupns_liver + kdeg_liver) * liver_vas_gen15 + koff_liver * liver_ec_gen15
    d/dt(liver_vas_gen16) <- q_liver * liver_vas_gen15 / vg_liver - q_liver * liver_vas_gen16 / vg_liver -
      (kon_liver + kupns_liver + kdeg_liver) * liver_vas_gen16 + koff_liver * liver_ec_gen16
    d/dt(liver_vas_gen17) <- q_liver * liver_vas_gen16 / vg_liver - q_liver * liver_vas_gen17 / vg_liver -
      (kon_liver + kupns_liver + kdeg_liver) * liver_vas_gen17 + koff_liver * liver_ec_gen17
    d/dt(liver_vas_gen18) <- q_liver * liver_vas_gen17 / vg_liver - q_liver * liver_vas_gen18 / vg_liver -
      (kon_liver + kupns_liver + kdeg_liver) * liver_vas_gen18 + koff_liver * liver_ec_gen18
    d/dt(liver_vas_gen19) <- q_liver * liver_vas_gen18 / vg_liver - q_liver * liver_vas_gen19 / vg_liver -
      (kon_liver + kupns_liver + kdeg_liver) * liver_vas_gen19 + koff_liver * liver_ec_gen19
    d/dt(liver_vas_gen20) <- q_liver * liver_vas_gen19 / vg_liver - q_liver * liver_vas_gen20 / vg_liver -
      (kon_liver + kupns_liver + kdeg_liver) * liver_vas_gen20 + koff_liver * liver_ec_gen20
    d/dt(liver_vas_gen21) <- q_liver * liver_vas_gen20 / vg_liver - q_liver * liver_vas_gen21 / vg_liver -
      (kon_liver + kupns_liver + kdeg_liver) * liver_vas_gen21 + koff_liver * liver_ec_gen21
    d/dt(liver_vas_gen22) <- q_liver * liver_vas_gen21 / vg_liver - q_liver * liver_vas_gen22 / vg_liver -
      (kon_liver + kupns_liver + kdeg_liver) * liver_vas_gen22 + koff_liver * liver_ec_gen22
    d/dt(liver_vas_gen23) <- q_liver * liver_vas_gen22 / vg_liver - q_liver * liver_vas_gen23 / vg_liver -
      (kon_liver + kupns_liver + kdeg_liver) * liver_vas_gen23 + koff_liver * liver_ec_gen23
    d/dt(liver_vas_gen24) <- q_liver * liver_vas_gen23 / vg_liver - q_liver * liver_vas_gen24 / vg_liver -
      (kon_liver + kupns_liver + kdeg_liver) * liver_vas_gen24 + koff_liver * liver_ec_gen24
    d/dt(liver_vas_gen25) <- q_liver * liver_vas_gen24 / vg_liver - q_liver * liver_vas_gen25 / vg_liver -
      (kon_liver + kupns_liver + kdeg_liver) * liver_vas_gen25 + koff_liver * liver_ec_gen25
    d/dt(liver_vas_gen26) <- q_liver * liver_vas_gen25 / vg_liver - q_liver * liver_vas_gen26 / vg_liver -
      (kon_liver + kupns_liver + kdeg_liver) * liver_vas_gen26 + koff_liver * liver_ec_gen26
    d/dt(liver_vas_gen27) <- q_liver * liver_vas_gen26 / vg_liver - q_liver * liver_vas_gen27 / vg_liver -
      (kon_liver + kupns_liver + kdeg_liver) * liver_vas_gen27 + koff_liver * liver_ec_gen27
    d/dt(liver_vas_gen28) <- q_liver * liver_vas_gen27 / vg_liver - q_liver * liver_vas_gen28 / vg_liver -
      (kon_liver + kupns_liver + kdeg_liver) * liver_vas_gen28 + koff_liver * liver_ec_gen28
    d/dt(liver_vas_gen29) <- q_liver * liver_vas_gen28 / vg_liver - q_liver * liver_vas_gen29 / vg_liver -
      (kon_liver + kupns_liver + kdeg_liver) * liver_vas_gen29 + koff_liver * liver_ec_gen29
    d/dt(liver_vas_gen30) <- q_liver * liver_vas_gen29 / vg_liver - q_liver * liver_vas_gen30 / vg_liver -
      (kon_liver + kupns_liver + kdeg_liver) * liver_vas_gen30 + koff_liver * liver_ec_gen30
    d/dt(liver_vas_gen31) <- q_liver * liver_vas_gen30 / vg_liver - q_liver * liver_vas_gen31 / vg_liver -
      (kon_liver + kupns_liver + kdeg_liver) * liver_vas_gen31 + koff_liver * liver_ec_gen31
    d/dt(liver_vas_gen32) <- q_liver * liver_vas_gen31 / vg_liver - q_liver * liver_vas_gen32 / vg_liver -
      (kon_liver + kupns_liver + kdeg_liver) * liver_vas_gen32 + koff_liver * liver_ec_gen32
    d/dt(liver_ec_gen1) <- kon_liver * liver_vas_gen1 - (koff_liver + kup_liver + kdeg_liver) * liver_ec_gen1
    d/dt(liver_ec_gen2) <- kon_liver * liver_vas_gen2 - (koff_liver + kup_liver + kdeg_liver) * liver_ec_gen2
    d/dt(liver_ec_gen3) <- kon_liver * liver_vas_gen3 - (koff_liver + kup_liver + kdeg_liver) * liver_ec_gen3
    d/dt(liver_ec_gen4) <- kon_liver * liver_vas_gen4 - (koff_liver + kup_liver + kdeg_liver) * liver_ec_gen4
    d/dt(liver_ec_gen5) <- kon_liver * liver_vas_gen5 - (koff_liver + kup_liver + kdeg_liver) * liver_ec_gen5
    d/dt(liver_ec_gen6) <- kon_liver * liver_vas_gen6 - (koff_liver + kup_liver + kdeg_liver) * liver_ec_gen6
    d/dt(liver_ec_gen7) <- kon_liver * liver_vas_gen7 - (koff_liver + kup_liver + kdeg_liver) * liver_ec_gen7
    d/dt(liver_ec_gen8) <- kon_liver * liver_vas_gen8 - (koff_liver + kup_liver + kdeg_liver) * liver_ec_gen8
    d/dt(liver_ec_gen9) <- kon_liver * liver_vas_gen9 - (koff_liver + kup_liver + kdeg_liver) * liver_ec_gen9
    d/dt(liver_ec_gen10) <- kon_liver * liver_vas_gen10 - (koff_liver + kup_liver + kdeg_liver) * liver_ec_gen10
    d/dt(liver_ec_gen11) <- kon_liver * liver_vas_gen11 - (koff_liver + kup_liver + kdeg_liver) * liver_ec_gen11
    d/dt(liver_ec_gen12) <- kon_liver * liver_vas_gen12 - (koff_liver + kup_liver + kdeg_liver) * liver_ec_gen12
    d/dt(liver_ec_gen13) <- kon_liver * liver_vas_gen13 - (koff_liver + kup_liver + kdeg_liver) * liver_ec_gen13
    d/dt(liver_ec_gen14) <- kon_liver * liver_vas_gen14 - (koff_liver + kup_liver + kdeg_liver) * liver_ec_gen14
    d/dt(liver_ec_gen15) <- kon_liver * liver_vas_gen15 - (koff_liver + kup_liver + kdeg_liver) * liver_ec_gen15
    d/dt(liver_ec_gen16) <- kon_liver * liver_vas_gen16 - (koff_liver + kup_liver + kdeg_liver) * liver_ec_gen16
    d/dt(liver_ec_gen17) <- kon_liver * liver_vas_gen17 - (koff_liver + kup_liver + kdeg_liver) * liver_ec_gen17
    d/dt(liver_ec_gen18) <- kon_liver * liver_vas_gen18 - (koff_liver + kup_liver + kdeg_liver) * liver_ec_gen18
    d/dt(liver_ec_gen19) <- kon_liver * liver_vas_gen19 - (koff_liver + kup_liver + kdeg_liver) * liver_ec_gen19
    d/dt(liver_ec_gen20) <- kon_liver * liver_vas_gen20 - (koff_liver + kup_liver + kdeg_liver) * liver_ec_gen20
    d/dt(liver_ec_gen21) <- kon_liver * liver_vas_gen21 - (koff_liver + kup_liver + kdeg_liver) * liver_ec_gen21
    d/dt(liver_ec_gen22) <- kon_liver * liver_vas_gen22 - (koff_liver + kup_liver + kdeg_liver) * liver_ec_gen22
    d/dt(liver_ec_gen23) <- kon_liver * liver_vas_gen23 - (koff_liver + kup_liver + kdeg_liver) * liver_ec_gen23
    d/dt(liver_ec_gen24) <- kon_liver * liver_vas_gen24 - (koff_liver + kup_liver + kdeg_liver) * liver_ec_gen24
    d/dt(liver_ec_gen25) <- kon_liver * liver_vas_gen25 - (koff_liver + kup_liver + kdeg_liver) * liver_ec_gen25
    d/dt(liver_ec_gen26) <- kon_liver * liver_vas_gen26 - (koff_liver + kup_liver + kdeg_liver) * liver_ec_gen26
    d/dt(liver_ec_gen27) <- kon_liver * liver_vas_gen27 - (koff_liver + kup_liver + kdeg_liver) * liver_ec_gen27
    d/dt(liver_ec_gen28) <- kon_liver * liver_vas_gen28 - (koff_liver + kup_liver + kdeg_liver) * liver_ec_gen28
    d/dt(liver_ec_gen29) <- kon_liver * liver_vas_gen29 - (koff_liver + kup_liver + kdeg_liver) * liver_ec_gen29
    d/dt(liver_ec_gen30) <- kon_liver * liver_vas_gen30 - (koff_liver + kup_liver + kdeg_liver) * liver_ec_gen30
    d/dt(liver_ec_gen31) <- kon_liver * liver_vas_gen31 - (koff_liver + kup_liver + kdeg_liver) * liver_ec_gen31
    d/dt(liver_ec_gen32) <- kon_liver * liver_vas_gen32 - (koff_liver + kup_liver + kdeg_liver) * liver_ec_gen32
    liver_vas_total <- liver_vas_gen1 + liver_vas_gen2 + liver_vas_gen3 + liver_vas_gen4 + liver_vas_gen5 + liver_vas_gen6 + liver_vas_gen7 + liver_vas_gen8 + liver_vas_gen9 + liver_vas_gen10 + liver_vas_gen11 + liver_vas_gen12 + liver_vas_gen13 + liver_vas_gen14 + liver_vas_gen15 + liver_vas_gen16 + liver_vas_gen17 + liver_vas_gen18 + liver_vas_gen19 + liver_vas_gen20 + liver_vas_gen21 + liver_vas_gen22 + liver_vas_gen23 + liver_vas_gen24 + liver_vas_gen25 + liver_vas_gen26 + liver_vas_gen27 + liver_vas_gen28 + liver_vas_gen29 + liver_vas_gen30 + liver_vas_gen31 + liver_vas_gen32
    liver_ec_total <- liver_ec_gen1 + liver_ec_gen2 + liver_ec_gen3 + liver_ec_gen4 + liver_ec_gen5 + liver_ec_gen6 + liver_ec_gen7 + liver_ec_gen8 + liver_ec_gen9 + liver_ec_gen10 + liver_ec_gen11 + liver_ec_gen12 + liver_ec_gen13 + liver_ec_gen14 + liver_ec_gen15 + liver_ec_gen16 + liver_ec_gen17 + liver_ec_gen18 + liver_ec_gen19 + liver_ec_gen20 + liver_ec_gen21 + liver_ec_gen22 + liver_ec_gen23 + liver_ec_gen24 + liver_ec_gen25 + liver_ec_gen26 + liver_ec_gen27 + liver_ec_gen28 + liver_ec_gen29 + liver_ec_gen30 + liver_ec_gen31 + liver_ec_gen32
    d/dt(liver) <- kupns_liver * liver_vas_total + kup_liver * liver_ec_total - kdeg_liver * liver
    # spleen: vascular generations 1-32 (Eqs 22-31), EC generations 1-32 (Eq 32), tissue (Eq 33)
    d/dt(spleen_vas_gen1) <- q_spleen * arterial / v_venous - q_spleen * spleen_vas_gen1 / vg_spleen -
      (kon_spleen + kupns_spleen + kdeg_spleen) * spleen_vas_gen1 + koff_spleen * spleen_ec_gen1
    d/dt(spleen_vas_gen2) <- q_spleen * spleen_vas_gen1 / vg_spleen - q_spleen * spleen_vas_gen2 / vg_spleen -
      (kon_spleen + kupns_spleen + kdeg_spleen) * spleen_vas_gen2 + koff_spleen * spleen_ec_gen2
    d/dt(spleen_vas_gen3) <- q_spleen * spleen_vas_gen2 / vg_spleen - q_spleen * spleen_vas_gen3 / vg_spleen -
      (kon_spleen + kupns_spleen + kdeg_spleen) * spleen_vas_gen3 + koff_spleen * spleen_ec_gen3
    d/dt(spleen_vas_gen4) <- q_spleen * spleen_vas_gen3 / vg_spleen - q_spleen * spleen_vas_gen4 / vg_spleen -
      (kon_spleen + kupns_spleen + kdeg_spleen) * spleen_vas_gen4 + koff_spleen * spleen_ec_gen4
    d/dt(spleen_vas_gen5) <- q_spleen * spleen_vas_gen4 / vg_spleen - q_spleen * spleen_vas_gen5 / vg_spleen -
      (kon_spleen + kupns_spleen + kdeg_spleen) * spleen_vas_gen5 + koff_spleen * spleen_ec_gen5
    d/dt(spleen_vas_gen6) <- q_spleen * spleen_vas_gen5 / vg_spleen - q_spleen * spleen_vas_gen6 / vg_spleen -
      (kon_spleen + kupns_spleen + kdeg_spleen) * spleen_vas_gen6 + koff_spleen * spleen_ec_gen6
    d/dt(spleen_vas_gen7) <- q_spleen * spleen_vas_gen6 / vg_spleen - q_spleen * spleen_vas_gen7 / vg_spleen -
      (kon_spleen + kupns_spleen + kdeg_spleen) * spleen_vas_gen7 + koff_spleen * spleen_ec_gen7
    d/dt(spleen_vas_gen8) <- q_spleen * spleen_vas_gen7 / vg_spleen - q_spleen * spleen_vas_gen8 / vg_spleen -
      (kon_spleen + kupns_spleen + kdeg_spleen) * spleen_vas_gen8 + koff_spleen * spleen_ec_gen8
    d/dt(spleen_vas_gen9) <- q_spleen * spleen_vas_gen8 / vg_spleen - q_spleen * spleen_vas_gen9 / vg_spleen -
      (kon_spleen + kupns_spleen + kdeg_spleen) * spleen_vas_gen9 + koff_spleen * spleen_ec_gen9
    d/dt(spleen_vas_gen10) <- q_spleen * spleen_vas_gen9 / vg_spleen - q_spleen * spleen_vas_gen10 / vg_spleen -
      (kon_spleen + kupns_spleen + kdeg_spleen) * spleen_vas_gen10 + koff_spleen * spleen_ec_gen10
    d/dt(spleen_vas_gen11) <- q_spleen * spleen_vas_gen10 / vg_spleen - q_spleen * spleen_vas_gen11 / vg_spleen -
      (kon_spleen + kupns_spleen + kdeg_spleen) * spleen_vas_gen11 + koff_spleen * spleen_ec_gen11
    d/dt(spleen_vas_gen12) <- q_spleen * spleen_vas_gen11 / vg_spleen - q_spleen * spleen_vas_gen12 / vg_spleen -
      (kon_spleen + kupns_spleen + kdeg_spleen) * spleen_vas_gen12 + koff_spleen * spleen_ec_gen12
    d/dt(spleen_vas_gen13) <- q_spleen * spleen_vas_gen12 / vg_spleen - q_spleen * spleen_vas_gen13 / vg_spleen -
      (kon_spleen + kupns_spleen + kdeg_spleen) * spleen_vas_gen13 + koff_spleen * spleen_ec_gen13
    d/dt(spleen_vas_gen14) <- q_spleen * spleen_vas_gen13 / vg_spleen - q_spleen * spleen_vas_gen14 / vg_spleen -
      (kon_spleen + kupns_spleen + kdeg_spleen) * spleen_vas_gen14 + koff_spleen * spleen_ec_gen14
    d/dt(spleen_vas_gen15) <- q_spleen * spleen_vas_gen14 / vg_spleen - q_spleen * spleen_vas_gen15 / vg_spleen -
      (kon_spleen + kupns_spleen + kdeg_spleen) * spleen_vas_gen15 + koff_spleen * spleen_ec_gen15
    d/dt(spleen_vas_gen16) <- q_spleen * spleen_vas_gen15 / vg_spleen - q_spleen * spleen_vas_gen16 / vg_spleen -
      (kon_spleen + kupns_spleen + kdeg_spleen) * spleen_vas_gen16 + koff_spleen * spleen_ec_gen16
    d/dt(spleen_vas_gen17) <- q_spleen * spleen_vas_gen16 / vg_spleen - q_spleen * spleen_vas_gen17 / vg_spleen -
      (kon_spleen + kupns_spleen + kdeg_spleen) * spleen_vas_gen17 + koff_spleen * spleen_ec_gen17
    d/dt(spleen_vas_gen18) <- q_spleen * spleen_vas_gen17 / vg_spleen - q_spleen * spleen_vas_gen18 / vg_spleen -
      (kon_spleen + kupns_spleen + kdeg_spleen) * spleen_vas_gen18 + koff_spleen * spleen_ec_gen18
    d/dt(spleen_vas_gen19) <- q_spleen * spleen_vas_gen18 / vg_spleen - q_spleen * spleen_vas_gen19 / vg_spleen -
      (kon_spleen + kupns_spleen + kdeg_spleen) * spleen_vas_gen19 + koff_spleen * spleen_ec_gen19
    d/dt(spleen_vas_gen20) <- q_spleen * spleen_vas_gen19 / vg_spleen - q_spleen * spleen_vas_gen20 / vg_spleen -
      (kon_spleen + kupns_spleen + kdeg_spleen) * spleen_vas_gen20 + koff_spleen * spleen_ec_gen20
    d/dt(spleen_vas_gen21) <- q_spleen * spleen_vas_gen20 / vg_spleen - q_spleen * spleen_vas_gen21 / vg_spleen -
      (kon_spleen + kupns_spleen + kdeg_spleen) * spleen_vas_gen21 + koff_spleen * spleen_ec_gen21
    d/dt(spleen_vas_gen22) <- q_spleen * spleen_vas_gen21 / vg_spleen - q_spleen * spleen_vas_gen22 / vg_spleen -
      (kon_spleen + kupns_spleen + kdeg_spleen) * spleen_vas_gen22 + koff_spleen * spleen_ec_gen22
    d/dt(spleen_vas_gen23) <- q_spleen * spleen_vas_gen22 / vg_spleen - q_spleen * spleen_vas_gen23 / vg_spleen -
      (kon_spleen + kupns_spleen + kdeg_spleen) * spleen_vas_gen23 + koff_spleen * spleen_ec_gen23
    d/dt(spleen_vas_gen24) <- q_spleen * spleen_vas_gen23 / vg_spleen - q_spleen * spleen_vas_gen24 / vg_spleen -
      (kon_spleen + kupns_spleen + kdeg_spleen) * spleen_vas_gen24 + koff_spleen * spleen_ec_gen24
    d/dt(spleen_vas_gen25) <- q_spleen * spleen_vas_gen24 / vg_spleen - q_spleen * spleen_vas_gen25 / vg_spleen -
      (kon_spleen + kupns_spleen + kdeg_spleen) * spleen_vas_gen25 + koff_spleen * spleen_ec_gen25
    d/dt(spleen_vas_gen26) <- q_spleen * spleen_vas_gen25 / vg_spleen - q_spleen * spleen_vas_gen26 / vg_spleen -
      (kon_spleen + kupns_spleen + kdeg_spleen) * spleen_vas_gen26 + koff_spleen * spleen_ec_gen26
    d/dt(spleen_vas_gen27) <- q_spleen * spleen_vas_gen26 / vg_spleen - q_spleen * spleen_vas_gen27 / vg_spleen -
      (kon_spleen + kupns_spleen + kdeg_spleen) * spleen_vas_gen27 + koff_spleen * spleen_ec_gen27
    d/dt(spleen_vas_gen28) <- q_spleen * spleen_vas_gen27 / vg_spleen - q_spleen * spleen_vas_gen28 / vg_spleen -
      (kon_spleen + kupns_spleen + kdeg_spleen) * spleen_vas_gen28 + koff_spleen * spleen_ec_gen28
    d/dt(spleen_vas_gen29) <- q_spleen * spleen_vas_gen28 / vg_spleen - q_spleen * spleen_vas_gen29 / vg_spleen -
      (kon_spleen + kupns_spleen + kdeg_spleen) * spleen_vas_gen29 + koff_spleen * spleen_ec_gen29
    d/dt(spleen_vas_gen30) <- q_spleen * spleen_vas_gen29 / vg_spleen - q_spleen * spleen_vas_gen30 / vg_spleen -
      (kon_spleen + kupns_spleen + kdeg_spleen) * spleen_vas_gen30 + koff_spleen * spleen_ec_gen30
    d/dt(spleen_vas_gen31) <- q_spleen * spleen_vas_gen30 / vg_spleen - q_spleen * spleen_vas_gen31 / vg_spleen -
      (kon_spleen + kupns_spleen + kdeg_spleen) * spleen_vas_gen31 + koff_spleen * spleen_ec_gen31
    d/dt(spleen_vas_gen32) <- q_spleen * spleen_vas_gen31 / vg_spleen - q_spleen * spleen_vas_gen32 / vg_spleen -
      (kon_spleen + kupns_spleen + kdeg_spleen) * spleen_vas_gen32 + koff_spleen * spleen_ec_gen32
    d/dt(spleen_ec_gen1) <- kon_spleen * spleen_vas_gen1 - (koff_spleen + kup_spleen + kdeg_spleen) * spleen_ec_gen1
    d/dt(spleen_ec_gen2) <- kon_spleen * spleen_vas_gen2 - (koff_spleen + kup_spleen + kdeg_spleen) * spleen_ec_gen2
    d/dt(spleen_ec_gen3) <- kon_spleen * spleen_vas_gen3 - (koff_spleen + kup_spleen + kdeg_spleen) * spleen_ec_gen3
    d/dt(spleen_ec_gen4) <- kon_spleen * spleen_vas_gen4 - (koff_spleen + kup_spleen + kdeg_spleen) * spleen_ec_gen4
    d/dt(spleen_ec_gen5) <- kon_spleen * spleen_vas_gen5 - (koff_spleen + kup_spleen + kdeg_spleen) * spleen_ec_gen5
    d/dt(spleen_ec_gen6) <- kon_spleen * spleen_vas_gen6 - (koff_spleen + kup_spleen + kdeg_spleen) * spleen_ec_gen6
    d/dt(spleen_ec_gen7) <- kon_spleen * spleen_vas_gen7 - (koff_spleen + kup_spleen + kdeg_spleen) * spleen_ec_gen7
    d/dt(spleen_ec_gen8) <- kon_spleen * spleen_vas_gen8 - (koff_spleen + kup_spleen + kdeg_spleen) * spleen_ec_gen8
    d/dt(spleen_ec_gen9) <- kon_spleen * spleen_vas_gen9 - (koff_spleen + kup_spleen + kdeg_spleen) * spleen_ec_gen9
    d/dt(spleen_ec_gen10) <- kon_spleen * spleen_vas_gen10 - (koff_spleen + kup_spleen + kdeg_spleen) * spleen_ec_gen10
    d/dt(spleen_ec_gen11) <- kon_spleen * spleen_vas_gen11 - (koff_spleen + kup_spleen + kdeg_spleen) * spleen_ec_gen11
    d/dt(spleen_ec_gen12) <- kon_spleen * spleen_vas_gen12 - (koff_spleen + kup_spleen + kdeg_spleen) * spleen_ec_gen12
    d/dt(spleen_ec_gen13) <- kon_spleen * spleen_vas_gen13 - (koff_spleen + kup_spleen + kdeg_spleen) * spleen_ec_gen13
    d/dt(spleen_ec_gen14) <- kon_spleen * spleen_vas_gen14 - (koff_spleen + kup_spleen + kdeg_spleen) * spleen_ec_gen14
    d/dt(spleen_ec_gen15) <- kon_spleen * spleen_vas_gen15 - (koff_spleen + kup_spleen + kdeg_spleen) * spleen_ec_gen15
    d/dt(spleen_ec_gen16) <- kon_spleen * spleen_vas_gen16 - (koff_spleen + kup_spleen + kdeg_spleen) * spleen_ec_gen16
    d/dt(spleen_ec_gen17) <- kon_spleen * spleen_vas_gen17 - (koff_spleen + kup_spleen + kdeg_spleen) * spleen_ec_gen17
    d/dt(spleen_ec_gen18) <- kon_spleen * spleen_vas_gen18 - (koff_spleen + kup_spleen + kdeg_spleen) * spleen_ec_gen18
    d/dt(spleen_ec_gen19) <- kon_spleen * spleen_vas_gen19 - (koff_spleen + kup_spleen + kdeg_spleen) * spleen_ec_gen19
    d/dt(spleen_ec_gen20) <- kon_spleen * spleen_vas_gen20 - (koff_spleen + kup_spleen + kdeg_spleen) * spleen_ec_gen20
    d/dt(spleen_ec_gen21) <- kon_spleen * spleen_vas_gen21 - (koff_spleen + kup_spleen + kdeg_spleen) * spleen_ec_gen21
    d/dt(spleen_ec_gen22) <- kon_spleen * spleen_vas_gen22 - (koff_spleen + kup_spleen + kdeg_spleen) * spleen_ec_gen22
    d/dt(spleen_ec_gen23) <- kon_spleen * spleen_vas_gen23 - (koff_spleen + kup_spleen + kdeg_spleen) * spleen_ec_gen23
    d/dt(spleen_ec_gen24) <- kon_spleen * spleen_vas_gen24 - (koff_spleen + kup_spleen + kdeg_spleen) * spleen_ec_gen24
    d/dt(spleen_ec_gen25) <- kon_spleen * spleen_vas_gen25 - (koff_spleen + kup_spleen + kdeg_spleen) * spleen_ec_gen25
    d/dt(spleen_ec_gen26) <- kon_spleen * spleen_vas_gen26 - (koff_spleen + kup_spleen + kdeg_spleen) * spleen_ec_gen26
    d/dt(spleen_ec_gen27) <- kon_spleen * spleen_vas_gen27 - (koff_spleen + kup_spleen + kdeg_spleen) * spleen_ec_gen27
    d/dt(spleen_ec_gen28) <- kon_spleen * spleen_vas_gen28 - (koff_spleen + kup_spleen + kdeg_spleen) * spleen_ec_gen28
    d/dt(spleen_ec_gen29) <- kon_spleen * spleen_vas_gen29 - (koff_spleen + kup_spleen + kdeg_spleen) * spleen_ec_gen29
    d/dt(spleen_ec_gen30) <- kon_spleen * spleen_vas_gen30 - (koff_spleen + kup_spleen + kdeg_spleen) * spleen_ec_gen30
    d/dt(spleen_ec_gen31) <- kon_spleen * spleen_vas_gen31 - (koff_spleen + kup_spleen + kdeg_spleen) * spleen_ec_gen31
    d/dt(spleen_ec_gen32) <- kon_spleen * spleen_vas_gen32 - (koff_spleen + kup_spleen + kdeg_spleen) * spleen_ec_gen32
    spleen_vas_total <- spleen_vas_gen1 + spleen_vas_gen2 + spleen_vas_gen3 + spleen_vas_gen4 + spleen_vas_gen5 + spleen_vas_gen6 + spleen_vas_gen7 + spleen_vas_gen8 + spleen_vas_gen9 + spleen_vas_gen10 + spleen_vas_gen11 + spleen_vas_gen12 + spleen_vas_gen13 + spleen_vas_gen14 + spleen_vas_gen15 + spleen_vas_gen16 + spleen_vas_gen17 + spleen_vas_gen18 + spleen_vas_gen19 + spleen_vas_gen20 + spleen_vas_gen21 + spleen_vas_gen22 + spleen_vas_gen23 + spleen_vas_gen24 + spleen_vas_gen25 + spleen_vas_gen26 + spleen_vas_gen27 + spleen_vas_gen28 + spleen_vas_gen29 + spleen_vas_gen30 + spleen_vas_gen31 + spleen_vas_gen32
    spleen_ec_total <- spleen_ec_gen1 + spleen_ec_gen2 + spleen_ec_gen3 + spleen_ec_gen4 + spleen_ec_gen5 + spleen_ec_gen6 + spleen_ec_gen7 + spleen_ec_gen8 + spleen_ec_gen9 + spleen_ec_gen10 + spleen_ec_gen11 + spleen_ec_gen12 + spleen_ec_gen13 + spleen_ec_gen14 + spleen_ec_gen15 + spleen_ec_gen16 + spleen_ec_gen17 + spleen_ec_gen18 + spleen_ec_gen19 + spleen_ec_gen20 + spleen_ec_gen21 + spleen_ec_gen22 + spleen_ec_gen23 + spleen_ec_gen24 + spleen_ec_gen25 + spleen_ec_gen26 + spleen_ec_gen27 + spleen_ec_gen28 + spleen_ec_gen29 + spleen_ec_gen30 + spleen_ec_gen31 + spleen_ec_gen32
    d/dt(spleen) <- kupns_spleen * spleen_vas_total + kup_spleen * spleen_ec_total - kdeg_spleen * spleen
    # gut: vascular generations 1-32 (Eqs 22-31), EC generations 1-32 (Eq 32), tissue (Eq 33)
    d/dt(gut_vas_gen1) <- q_gut * arterial / v_venous - q_gut * gut_vas_gen1 / vg_gut -
      (kon_gut + kupns_gut + kdeg_gut) * gut_vas_gen1 + koff_gut * gut_ec_gen1
    d/dt(gut_vas_gen2) <- q_gut * gut_vas_gen1 / vg_gut - q_gut * gut_vas_gen2 / vg_gut -
      (kon_gut + kupns_gut + kdeg_gut) * gut_vas_gen2 + koff_gut * gut_ec_gen2
    d/dt(gut_vas_gen3) <- q_gut * gut_vas_gen2 / vg_gut - q_gut * gut_vas_gen3 / vg_gut -
      (kon_gut + kupns_gut + kdeg_gut) * gut_vas_gen3 + koff_gut * gut_ec_gen3
    d/dt(gut_vas_gen4) <- q_gut * gut_vas_gen3 / vg_gut - q_gut * gut_vas_gen4 / vg_gut -
      (kon_gut + kupns_gut + kdeg_gut) * gut_vas_gen4 + koff_gut * gut_ec_gen4
    d/dt(gut_vas_gen5) <- q_gut * gut_vas_gen4 / vg_gut - q_gut * gut_vas_gen5 / vg_gut -
      (kon_gut + kupns_gut + kdeg_gut) * gut_vas_gen5 + koff_gut * gut_ec_gen5
    d/dt(gut_vas_gen6) <- q_gut * gut_vas_gen5 / vg_gut - q_gut * gut_vas_gen6 / vg_gut -
      (kon_gut + kupns_gut + kdeg_gut) * gut_vas_gen6 + koff_gut * gut_ec_gen6
    d/dt(gut_vas_gen7) <- q_gut * gut_vas_gen6 / vg_gut - q_gut * gut_vas_gen7 / vg_gut -
      (kon_gut + kupns_gut + kdeg_gut) * gut_vas_gen7 + koff_gut * gut_ec_gen7
    d/dt(gut_vas_gen8) <- q_gut * gut_vas_gen7 / vg_gut - q_gut * gut_vas_gen8 / vg_gut -
      (kon_gut + kupns_gut + kdeg_gut) * gut_vas_gen8 + koff_gut * gut_ec_gen8
    d/dt(gut_vas_gen9) <- q_gut * gut_vas_gen8 / vg_gut - q_gut * gut_vas_gen9 / vg_gut -
      (kon_gut + kupns_gut + kdeg_gut) * gut_vas_gen9 + koff_gut * gut_ec_gen9
    d/dt(gut_vas_gen10) <- q_gut * gut_vas_gen9 / vg_gut - q_gut * gut_vas_gen10 / vg_gut -
      (kon_gut + kupns_gut + kdeg_gut) * gut_vas_gen10 + koff_gut * gut_ec_gen10
    d/dt(gut_vas_gen11) <- q_gut * gut_vas_gen10 / vg_gut - q_gut * gut_vas_gen11 / vg_gut -
      (kon_gut + kupns_gut + kdeg_gut) * gut_vas_gen11 + koff_gut * gut_ec_gen11
    d/dt(gut_vas_gen12) <- q_gut * gut_vas_gen11 / vg_gut - q_gut * gut_vas_gen12 / vg_gut -
      (kon_gut + kupns_gut + kdeg_gut) * gut_vas_gen12 + koff_gut * gut_ec_gen12
    d/dt(gut_vas_gen13) <- q_gut * gut_vas_gen12 / vg_gut - q_gut * gut_vas_gen13 / vg_gut -
      (kon_gut + kupns_gut + kdeg_gut) * gut_vas_gen13 + koff_gut * gut_ec_gen13
    d/dt(gut_vas_gen14) <- q_gut * gut_vas_gen13 / vg_gut - q_gut * gut_vas_gen14 / vg_gut -
      (kon_gut + kupns_gut + kdeg_gut) * gut_vas_gen14 + koff_gut * gut_ec_gen14
    d/dt(gut_vas_gen15) <- q_gut * gut_vas_gen14 / vg_gut - q_gut * gut_vas_gen15 / vg_gut -
      (kon_gut + kupns_gut + kdeg_gut) * gut_vas_gen15 + koff_gut * gut_ec_gen15
    d/dt(gut_vas_gen16) <- q_gut * gut_vas_gen15 / vg_gut - q_gut * gut_vas_gen16 / vg_gut -
      (kon_gut + kupns_gut + kdeg_gut) * gut_vas_gen16 + koff_gut * gut_ec_gen16
    d/dt(gut_vas_gen17) <- q_gut * gut_vas_gen16 / vg_gut - q_gut * gut_vas_gen17 / vg_gut -
      (kon_gut + kupns_gut + kdeg_gut) * gut_vas_gen17 + koff_gut * gut_ec_gen17
    d/dt(gut_vas_gen18) <- q_gut * gut_vas_gen17 / vg_gut - q_gut * gut_vas_gen18 / vg_gut -
      (kon_gut + kupns_gut + kdeg_gut) * gut_vas_gen18 + koff_gut * gut_ec_gen18
    d/dt(gut_vas_gen19) <- q_gut * gut_vas_gen18 / vg_gut - q_gut * gut_vas_gen19 / vg_gut -
      (kon_gut + kupns_gut + kdeg_gut) * gut_vas_gen19 + koff_gut * gut_ec_gen19
    d/dt(gut_vas_gen20) <- q_gut * gut_vas_gen19 / vg_gut - q_gut * gut_vas_gen20 / vg_gut -
      (kon_gut + kupns_gut + kdeg_gut) * gut_vas_gen20 + koff_gut * gut_ec_gen20
    d/dt(gut_vas_gen21) <- q_gut * gut_vas_gen20 / vg_gut - q_gut * gut_vas_gen21 / vg_gut -
      (kon_gut + kupns_gut + kdeg_gut) * gut_vas_gen21 + koff_gut * gut_ec_gen21
    d/dt(gut_vas_gen22) <- q_gut * gut_vas_gen21 / vg_gut - q_gut * gut_vas_gen22 / vg_gut -
      (kon_gut + kupns_gut + kdeg_gut) * gut_vas_gen22 + koff_gut * gut_ec_gen22
    d/dt(gut_vas_gen23) <- q_gut * gut_vas_gen22 / vg_gut - q_gut * gut_vas_gen23 / vg_gut -
      (kon_gut + kupns_gut + kdeg_gut) * gut_vas_gen23 + koff_gut * gut_ec_gen23
    d/dt(gut_vas_gen24) <- q_gut * gut_vas_gen23 / vg_gut - q_gut * gut_vas_gen24 / vg_gut -
      (kon_gut + kupns_gut + kdeg_gut) * gut_vas_gen24 + koff_gut * gut_ec_gen24
    d/dt(gut_vas_gen25) <- q_gut * gut_vas_gen24 / vg_gut - q_gut * gut_vas_gen25 / vg_gut -
      (kon_gut + kupns_gut + kdeg_gut) * gut_vas_gen25 + koff_gut * gut_ec_gen25
    d/dt(gut_vas_gen26) <- q_gut * gut_vas_gen25 / vg_gut - q_gut * gut_vas_gen26 / vg_gut -
      (kon_gut + kupns_gut + kdeg_gut) * gut_vas_gen26 + koff_gut * gut_ec_gen26
    d/dt(gut_vas_gen27) <- q_gut * gut_vas_gen26 / vg_gut - q_gut * gut_vas_gen27 / vg_gut -
      (kon_gut + kupns_gut + kdeg_gut) * gut_vas_gen27 + koff_gut * gut_ec_gen27
    d/dt(gut_vas_gen28) <- q_gut * gut_vas_gen27 / vg_gut - q_gut * gut_vas_gen28 / vg_gut -
      (kon_gut + kupns_gut + kdeg_gut) * gut_vas_gen28 + koff_gut * gut_ec_gen28
    d/dt(gut_vas_gen29) <- q_gut * gut_vas_gen28 / vg_gut - q_gut * gut_vas_gen29 / vg_gut -
      (kon_gut + kupns_gut + kdeg_gut) * gut_vas_gen29 + koff_gut * gut_ec_gen29
    d/dt(gut_vas_gen30) <- q_gut * gut_vas_gen29 / vg_gut - q_gut * gut_vas_gen30 / vg_gut -
      (kon_gut + kupns_gut + kdeg_gut) * gut_vas_gen30 + koff_gut * gut_ec_gen30
    d/dt(gut_vas_gen31) <- q_gut * gut_vas_gen30 / vg_gut - q_gut * gut_vas_gen31 / vg_gut -
      (kon_gut + kupns_gut + kdeg_gut) * gut_vas_gen31 + koff_gut * gut_ec_gen31
    d/dt(gut_vas_gen32) <- q_gut * gut_vas_gen31 / vg_gut - q_gut * gut_vas_gen32 / vg_gut -
      (kon_gut + kupns_gut + kdeg_gut) * gut_vas_gen32 + koff_gut * gut_ec_gen32
    d/dt(gut_ec_gen1) <- kon_gut * gut_vas_gen1 - (koff_gut + kup_gut + kdeg_gut) * gut_ec_gen1
    d/dt(gut_ec_gen2) <- kon_gut * gut_vas_gen2 - (koff_gut + kup_gut + kdeg_gut) * gut_ec_gen2
    d/dt(gut_ec_gen3) <- kon_gut * gut_vas_gen3 - (koff_gut + kup_gut + kdeg_gut) * gut_ec_gen3
    d/dt(gut_ec_gen4) <- kon_gut * gut_vas_gen4 - (koff_gut + kup_gut + kdeg_gut) * gut_ec_gen4
    d/dt(gut_ec_gen5) <- kon_gut * gut_vas_gen5 - (koff_gut + kup_gut + kdeg_gut) * gut_ec_gen5
    d/dt(gut_ec_gen6) <- kon_gut * gut_vas_gen6 - (koff_gut + kup_gut + kdeg_gut) * gut_ec_gen6
    d/dt(gut_ec_gen7) <- kon_gut * gut_vas_gen7 - (koff_gut + kup_gut + kdeg_gut) * gut_ec_gen7
    d/dt(gut_ec_gen8) <- kon_gut * gut_vas_gen8 - (koff_gut + kup_gut + kdeg_gut) * gut_ec_gen8
    d/dt(gut_ec_gen9) <- kon_gut * gut_vas_gen9 - (koff_gut + kup_gut + kdeg_gut) * gut_ec_gen9
    d/dt(gut_ec_gen10) <- kon_gut * gut_vas_gen10 - (koff_gut + kup_gut + kdeg_gut) * gut_ec_gen10
    d/dt(gut_ec_gen11) <- kon_gut * gut_vas_gen11 - (koff_gut + kup_gut + kdeg_gut) * gut_ec_gen11
    d/dt(gut_ec_gen12) <- kon_gut * gut_vas_gen12 - (koff_gut + kup_gut + kdeg_gut) * gut_ec_gen12
    d/dt(gut_ec_gen13) <- kon_gut * gut_vas_gen13 - (koff_gut + kup_gut + kdeg_gut) * gut_ec_gen13
    d/dt(gut_ec_gen14) <- kon_gut * gut_vas_gen14 - (koff_gut + kup_gut + kdeg_gut) * gut_ec_gen14
    d/dt(gut_ec_gen15) <- kon_gut * gut_vas_gen15 - (koff_gut + kup_gut + kdeg_gut) * gut_ec_gen15
    d/dt(gut_ec_gen16) <- kon_gut * gut_vas_gen16 - (koff_gut + kup_gut + kdeg_gut) * gut_ec_gen16
    d/dt(gut_ec_gen17) <- kon_gut * gut_vas_gen17 - (koff_gut + kup_gut + kdeg_gut) * gut_ec_gen17
    d/dt(gut_ec_gen18) <- kon_gut * gut_vas_gen18 - (koff_gut + kup_gut + kdeg_gut) * gut_ec_gen18
    d/dt(gut_ec_gen19) <- kon_gut * gut_vas_gen19 - (koff_gut + kup_gut + kdeg_gut) * gut_ec_gen19
    d/dt(gut_ec_gen20) <- kon_gut * gut_vas_gen20 - (koff_gut + kup_gut + kdeg_gut) * gut_ec_gen20
    d/dt(gut_ec_gen21) <- kon_gut * gut_vas_gen21 - (koff_gut + kup_gut + kdeg_gut) * gut_ec_gen21
    d/dt(gut_ec_gen22) <- kon_gut * gut_vas_gen22 - (koff_gut + kup_gut + kdeg_gut) * gut_ec_gen22
    d/dt(gut_ec_gen23) <- kon_gut * gut_vas_gen23 - (koff_gut + kup_gut + kdeg_gut) * gut_ec_gen23
    d/dt(gut_ec_gen24) <- kon_gut * gut_vas_gen24 - (koff_gut + kup_gut + kdeg_gut) * gut_ec_gen24
    d/dt(gut_ec_gen25) <- kon_gut * gut_vas_gen25 - (koff_gut + kup_gut + kdeg_gut) * gut_ec_gen25
    d/dt(gut_ec_gen26) <- kon_gut * gut_vas_gen26 - (koff_gut + kup_gut + kdeg_gut) * gut_ec_gen26
    d/dt(gut_ec_gen27) <- kon_gut * gut_vas_gen27 - (koff_gut + kup_gut + kdeg_gut) * gut_ec_gen27
    d/dt(gut_ec_gen28) <- kon_gut * gut_vas_gen28 - (koff_gut + kup_gut + kdeg_gut) * gut_ec_gen28
    d/dt(gut_ec_gen29) <- kon_gut * gut_vas_gen29 - (koff_gut + kup_gut + kdeg_gut) * gut_ec_gen29
    d/dt(gut_ec_gen30) <- kon_gut * gut_vas_gen30 - (koff_gut + kup_gut + kdeg_gut) * gut_ec_gen30
    d/dt(gut_ec_gen31) <- kon_gut * gut_vas_gen31 - (koff_gut + kup_gut + kdeg_gut) * gut_ec_gen31
    d/dt(gut_ec_gen32) <- kon_gut * gut_vas_gen32 - (koff_gut + kup_gut + kdeg_gut) * gut_ec_gen32
    gut_vas_total <- gut_vas_gen1 + gut_vas_gen2 + gut_vas_gen3 + gut_vas_gen4 + gut_vas_gen5 + gut_vas_gen6 + gut_vas_gen7 + gut_vas_gen8 + gut_vas_gen9 + gut_vas_gen10 + gut_vas_gen11 + gut_vas_gen12 + gut_vas_gen13 + gut_vas_gen14 + gut_vas_gen15 + gut_vas_gen16 + gut_vas_gen17 + gut_vas_gen18 + gut_vas_gen19 + gut_vas_gen20 + gut_vas_gen21 + gut_vas_gen22 + gut_vas_gen23 + gut_vas_gen24 + gut_vas_gen25 + gut_vas_gen26 + gut_vas_gen27 + gut_vas_gen28 + gut_vas_gen29 + gut_vas_gen30 + gut_vas_gen31 + gut_vas_gen32
    gut_ec_total <- gut_ec_gen1 + gut_ec_gen2 + gut_ec_gen3 + gut_ec_gen4 + gut_ec_gen5 + gut_ec_gen6 + gut_ec_gen7 + gut_ec_gen8 + gut_ec_gen9 + gut_ec_gen10 + gut_ec_gen11 + gut_ec_gen12 + gut_ec_gen13 + gut_ec_gen14 + gut_ec_gen15 + gut_ec_gen16 + gut_ec_gen17 + gut_ec_gen18 + gut_ec_gen19 + gut_ec_gen20 + gut_ec_gen21 + gut_ec_gen22 + gut_ec_gen23 + gut_ec_gen24 + gut_ec_gen25 + gut_ec_gen26 + gut_ec_gen27 + gut_ec_gen28 + gut_ec_gen29 + gut_ec_gen30 + gut_ec_gen31 + gut_ec_gen32
    d/dt(gut) <- kupns_gut * gut_vas_total + kup_gut * gut_ec_total - kdeg_gut * gut
    # other: vascular generations 1-32 (Eqs 22-31), EC generations 1-32 (Eq 32), tissue (Eq 33)
    d/dt(other_vas_gen1) <- q_other * arterial / v_venous - q_other * other_vas_gen1 / vg_other -
      (kon_other + kupns_other + kdeg_other) * other_vas_gen1 + koff_other * other_ec_gen1
    d/dt(other_vas_gen2) <- q_other * other_vas_gen1 / vg_other - q_other * other_vas_gen2 / vg_other -
      (kon_other + kupns_other + kdeg_other) * other_vas_gen2 + koff_other * other_ec_gen2
    d/dt(other_vas_gen3) <- q_other * other_vas_gen2 / vg_other - q_other * other_vas_gen3 / vg_other -
      (kon_other + kupns_other + kdeg_other) * other_vas_gen3 + koff_other * other_ec_gen3
    d/dt(other_vas_gen4) <- q_other * other_vas_gen3 / vg_other - q_other * other_vas_gen4 / vg_other -
      (kon_other + kupns_other + kdeg_other) * other_vas_gen4 + koff_other * other_ec_gen4
    d/dt(other_vas_gen5) <- q_other * other_vas_gen4 / vg_other - q_other * other_vas_gen5 / vg_other -
      (kon_other + kupns_other + kdeg_other) * other_vas_gen5 + koff_other * other_ec_gen5
    d/dt(other_vas_gen6) <- q_other * other_vas_gen5 / vg_other - q_other * other_vas_gen6 / vg_other -
      (kon_other + kupns_other + kdeg_other) * other_vas_gen6 + koff_other * other_ec_gen6
    d/dt(other_vas_gen7) <- q_other * other_vas_gen6 / vg_other - q_other * other_vas_gen7 / vg_other -
      (kon_other + kupns_other + kdeg_other) * other_vas_gen7 + koff_other * other_ec_gen7
    d/dt(other_vas_gen8) <- q_other * other_vas_gen7 / vg_other - q_other * other_vas_gen8 / vg_other -
      (kon_other + kupns_other + kdeg_other) * other_vas_gen8 + koff_other * other_ec_gen8
    d/dt(other_vas_gen9) <- q_other * other_vas_gen8 / vg_other - q_other * other_vas_gen9 / vg_other -
      (kon_other + kupns_other + kdeg_other) * other_vas_gen9 + koff_other * other_ec_gen9
    d/dt(other_vas_gen10) <- q_other * other_vas_gen9 / vg_other - q_other * other_vas_gen10 / vg_other -
      (kon_other + kupns_other + kdeg_other) * other_vas_gen10 + koff_other * other_ec_gen10
    d/dt(other_vas_gen11) <- q_other * other_vas_gen10 / vg_other - q_other * other_vas_gen11 / vg_other -
      (kon_other + kupns_other + kdeg_other) * other_vas_gen11 + koff_other * other_ec_gen11
    d/dt(other_vas_gen12) <- q_other * other_vas_gen11 / vg_other - q_other * other_vas_gen12 / vg_other -
      (kon_other + kupns_other + kdeg_other) * other_vas_gen12 + koff_other * other_ec_gen12
    d/dt(other_vas_gen13) <- q_other * other_vas_gen12 / vg_other - q_other * other_vas_gen13 / vg_other -
      (kon_other + kupns_other + kdeg_other) * other_vas_gen13 + koff_other * other_ec_gen13
    d/dt(other_vas_gen14) <- q_other * other_vas_gen13 / vg_other - q_other * other_vas_gen14 / vg_other -
      (kon_other + kupns_other + kdeg_other) * other_vas_gen14 + koff_other * other_ec_gen14
    d/dt(other_vas_gen15) <- q_other * other_vas_gen14 / vg_other - q_other * other_vas_gen15 / vg_other -
      (kon_other + kupns_other + kdeg_other) * other_vas_gen15 + koff_other * other_ec_gen15
    d/dt(other_vas_gen16) <- q_other * other_vas_gen15 / vg_other - q_other * other_vas_gen16 / vg_other -
      (kon_other + kupns_other + kdeg_other) * other_vas_gen16 + koff_other * other_ec_gen16
    d/dt(other_vas_gen17) <- q_other * other_vas_gen16 / vg_other - q_other * other_vas_gen17 / vg_other -
      (kon_other + kupns_other + kdeg_other) * other_vas_gen17 + koff_other * other_ec_gen17
    d/dt(other_vas_gen18) <- q_other * other_vas_gen17 / vg_other - q_other * other_vas_gen18 / vg_other -
      (kon_other + kupns_other + kdeg_other) * other_vas_gen18 + koff_other * other_ec_gen18
    d/dt(other_vas_gen19) <- q_other * other_vas_gen18 / vg_other - q_other * other_vas_gen19 / vg_other -
      (kon_other + kupns_other + kdeg_other) * other_vas_gen19 + koff_other * other_ec_gen19
    d/dt(other_vas_gen20) <- q_other * other_vas_gen19 / vg_other - q_other * other_vas_gen20 / vg_other -
      (kon_other + kupns_other + kdeg_other) * other_vas_gen20 + koff_other * other_ec_gen20
    d/dt(other_vas_gen21) <- q_other * other_vas_gen20 / vg_other - q_other * other_vas_gen21 / vg_other -
      (kon_other + kupns_other + kdeg_other) * other_vas_gen21 + koff_other * other_ec_gen21
    d/dt(other_vas_gen22) <- q_other * other_vas_gen21 / vg_other - q_other * other_vas_gen22 / vg_other -
      (kon_other + kupns_other + kdeg_other) * other_vas_gen22 + koff_other * other_ec_gen22
    d/dt(other_vas_gen23) <- q_other * other_vas_gen22 / vg_other - q_other * other_vas_gen23 / vg_other -
      (kon_other + kupns_other + kdeg_other) * other_vas_gen23 + koff_other * other_ec_gen23
    d/dt(other_vas_gen24) <- q_other * other_vas_gen23 / vg_other - q_other * other_vas_gen24 / vg_other -
      (kon_other + kupns_other + kdeg_other) * other_vas_gen24 + koff_other * other_ec_gen24
    d/dt(other_vas_gen25) <- q_other * other_vas_gen24 / vg_other - q_other * other_vas_gen25 / vg_other -
      (kon_other + kupns_other + kdeg_other) * other_vas_gen25 + koff_other * other_ec_gen25
    d/dt(other_vas_gen26) <- q_other * other_vas_gen25 / vg_other - q_other * other_vas_gen26 / vg_other -
      (kon_other + kupns_other + kdeg_other) * other_vas_gen26 + koff_other * other_ec_gen26
    d/dt(other_vas_gen27) <- q_other * other_vas_gen26 / vg_other - q_other * other_vas_gen27 / vg_other -
      (kon_other + kupns_other + kdeg_other) * other_vas_gen27 + koff_other * other_ec_gen27
    d/dt(other_vas_gen28) <- q_other * other_vas_gen27 / vg_other - q_other * other_vas_gen28 / vg_other -
      (kon_other + kupns_other + kdeg_other) * other_vas_gen28 + koff_other * other_ec_gen28
    d/dt(other_vas_gen29) <- q_other * other_vas_gen28 / vg_other - q_other * other_vas_gen29 / vg_other -
      (kon_other + kupns_other + kdeg_other) * other_vas_gen29 + koff_other * other_ec_gen29
    d/dt(other_vas_gen30) <- q_other * other_vas_gen29 / vg_other - q_other * other_vas_gen30 / vg_other -
      (kon_other + kupns_other + kdeg_other) * other_vas_gen30 + koff_other * other_ec_gen30
    d/dt(other_vas_gen31) <- q_other * other_vas_gen30 / vg_other - q_other * other_vas_gen31 / vg_other -
      (kon_other + kupns_other + kdeg_other) * other_vas_gen31 + koff_other * other_ec_gen31
    d/dt(other_vas_gen32) <- q_other * other_vas_gen31 / vg_other - q_other * other_vas_gen32 / vg_other -
      (kon_other + kupns_other + kdeg_other) * other_vas_gen32 + koff_other * other_ec_gen32
    d/dt(other_ec_gen1) <- kon_other * other_vas_gen1 - (koff_other + kup_other + kdeg_other) * other_ec_gen1
    d/dt(other_ec_gen2) <- kon_other * other_vas_gen2 - (koff_other + kup_other + kdeg_other) * other_ec_gen2
    d/dt(other_ec_gen3) <- kon_other * other_vas_gen3 - (koff_other + kup_other + kdeg_other) * other_ec_gen3
    d/dt(other_ec_gen4) <- kon_other * other_vas_gen4 - (koff_other + kup_other + kdeg_other) * other_ec_gen4
    d/dt(other_ec_gen5) <- kon_other * other_vas_gen5 - (koff_other + kup_other + kdeg_other) * other_ec_gen5
    d/dt(other_ec_gen6) <- kon_other * other_vas_gen6 - (koff_other + kup_other + kdeg_other) * other_ec_gen6
    d/dt(other_ec_gen7) <- kon_other * other_vas_gen7 - (koff_other + kup_other + kdeg_other) * other_ec_gen7
    d/dt(other_ec_gen8) <- kon_other * other_vas_gen8 - (koff_other + kup_other + kdeg_other) * other_ec_gen8
    d/dt(other_ec_gen9) <- kon_other * other_vas_gen9 - (koff_other + kup_other + kdeg_other) * other_ec_gen9
    d/dt(other_ec_gen10) <- kon_other * other_vas_gen10 - (koff_other + kup_other + kdeg_other) * other_ec_gen10
    d/dt(other_ec_gen11) <- kon_other * other_vas_gen11 - (koff_other + kup_other + kdeg_other) * other_ec_gen11
    d/dt(other_ec_gen12) <- kon_other * other_vas_gen12 - (koff_other + kup_other + kdeg_other) * other_ec_gen12
    d/dt(other_ec_gen13) <- kon_other * other_vas_gen13 - (koff_other + kup_other + kdeg_other) * other_ec_gen13
    d/dt(other_ec_gen14) <- kon_other * other_vas_gen14 - (koff_other + kup_other + kdeg_other) * other_ec_gen14
    d/dt(other_ec_gen15) <- kon_other * other_vas_gen15 - (koff_other + kup_other + kdeg_other) * other_ec_gen15
    d/dt(other_ec_gen16) <- kon_other * other_vas_gen16 - (koff_other + kup_other + kdeg_other) * other_ec_gen16
    d/dt(other_ec_gen17) <- kon_other * other_vas_gen17 - (koff_other + kup_other + kdeg_other) * other_ec_gen17
    d/dt(other_ec_gen18) <- kon_other * other_vas_gen18 - (koff_other + kup_other + kdeg_other) * other_ec_gen18
    d/dt(other_ec_gen19) <- kon_other * other_vas_gen19 - (koff_other + kup_other + kdeg_other) * other_ec_gen19
    d/dt(other_ec_gen20) <- kon_other * other_vas_gen20 - (koff_other + kup_other + kdeg_other) * other_ec_gen20
    d/dt(other_ec_gen21) <- kon_other * other_vas_gen21 - (koff_other + kup_other + kdeg_other) * other_ec_gen21
    d/dt(other_ec_gen22) <- kon_other * other_vas_gen22 - (koff_other + kup_other + kdeg_other) * other_ec_gen22
    d/dt(other_ec_gen23) <- kon_other * other_vas_gen23 - (koff_other + kup_other + kdeg_other) * other_ec_gen23
    d/dt(other_ec_gen24) <- kon_other * other_vas_gen24 - (koff_other + kup_other + kdeg_other) * other_ec_gen24
    d/dt(other_ec_gen25) <- kon_other * other_vas_gen25 - (koff_other + kup_other + kdeg_other) * other_ec_gen25
    d/dt(other_ec_gen26) <- kon_other * other_vas_gen26 - (koff_other + kup_other + kdeg_other) * other_ec_gen26
    d/dt(other_ec_gen27) <- kon_other * other_vas_gen27 - (koff_other + kup_other + kdeg_other) * other_ec_gen27
    d/dt(other_ec_gen28) <- kon_other * other_vas_gen28 - (koff_other + kup_other + kdeg_other) * other_ec_gen28
    d/dt(other_ec_gen29) <- kon_other * other_vas_gen29 - (koff_other + kup_other + kdeg_other) * other_ec_gen29
    d/dt(other_ec_gen30) <- kon_other * other_vas_gen30 - (koff_other + kup_other + kdeg_other) * other_ec_gen30
    d/dt(other_ec_gen31) <- kon_other * other_vas_gen31 - (koff_other + kup_other + kdeg_other) * other_ec_gen31
    d/dt(other_ec_gen32) <- kon_other * other_vas_gen32 - (koff_other + kup_other + kdeg_other) * other_ec_gen32
    other_vas_total <- other_vas_gen1 + other_vas_gen2 + other_vas_gen3 + other_vas_gen4 + other_vas_gen5 + other_vas_gen6 + other_vas_gen7 + other_vas_gen8 + other_vas_gen9 + other_vas_gen10 + other_vas_gen11 + other_vas_gen12 + other_vas_gen13 + other_vas_gen14 + other_vas_gen15 + other_vas_gen16 + other_vas_gen17 + other_vas_gen18 + other_vas_gen19 + other_vas_gen20 + other_vas_gen21 + other_vas_gen22 + other_vas_gen23 + other_vas_gen24 + other_vas_gen25 + other_vas_gen26 + other_vas_gen27 + other_vas_gen28 + other_vas_gen29 + other_vas_gen30 + other_vas_gen31 + other_vas_gen32
    other_ec_total <- other_ec_gen1 + other_ec_gen2 + other_ec_gen3 + other_ec_gen4 + other_ec_gen5 + other_ec_gen6 + other_ec_gen7 + other_ec_gen8 + other_ec_gen9 + other_ec_gen10 + other_ec_gen11 + other_ec_gen12 + other_ec_gen13 + other_ec_gen14 + other_ec_gen15 + other_ec_gen16 + other_ec_gen17 + other_ec_gen18 + other_ec_gen19 + other_ec_gen20 + other_ec_gen21 + other_ec_gen22 + other_ec_gen23 + other_ec_gen24 + other_ec_gen25 + other_ec_gen26 + other_ec_gen27 + other_ec_gen28 + other_ec_gen29 + other_ec_gen30 + other_ec_gen31 + other_ec_gen32
    d/dt(other) <- kupns_other * other_vas_total + kup_other * other_ec_total - kdeg_other * other

    # Venous blood NP concentration, and tissue concentrations (mol/L).
    # Figures 10 and 11 plot tissue amounts (mol per mol injected).
    Cc <- venous / v_venous
    Clung <- lung / v_lung
    Cheart <- heart / v_heart
    Ckidney <- kidney / v_kidney
    Cliver <- liver / v_liver
    Cspleen <- spleen / v_spleen
    Cgut <- gut / v_gut
    Cother <- other / v_other
  })
}
