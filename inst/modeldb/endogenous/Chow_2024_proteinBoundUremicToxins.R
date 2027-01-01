Chow_2024_proteinBoundUremicToxins <- function() {
  description <- paste(
    "QSP (method-of-lines discretised PDE). Removal of the protein-bound uremic toxins",
    "indoxyl sulfate (IS) and p-cresyl sulfate (pCS) during a hemodialysis session",
    "(Chow 2024). A counter-current dialyzer model resolved along the membrane is",
    "connected to a three-compartment body model (intracellular, interstitial, plasma).",
    "Both toxins bind competitively to one accessible albumin pool by second-order",
    "association and first-order dissociation, and only free toxin crosses the membrane,",
    "by diffusion (overall permeance) and by convection with the ultrafiltrate; albumin",
    "and the complexes are retained. Toxins are generated at a constant rate in the",
    "intracellular compartment, move to the interstitium and then to plasma down their",
    "concentration gradients, and plasma is pumped through the dialyzer and back.",
    "Ultrafiltration shrinks the plasma and interstitial volumes in proportion. Each",
    "dialyzer channel is discretised into 40 cells (the authors used 101; the article",
    "records the grid-refinement check), giving 400 channel states, 11 body states",
    "and 2 cumulative-removal states. Albumin may be added to the dialysate inlet as",
    "an adsorbent. Deterministic simulator assembled from literature parameters: no",
    "inter-individual and no residual variability.",
    sep = " "
  )
  reference <- paste(
    "Chow CM, Persson M, Qu Z, Dong Z, Jain P, Zhang X, Karnik R.",
    "Effect of Membrane Permeance and System Parameters on the Removal of",
    "Protein-Bound Uremic Toxins in Hemodialysis.",
    "Ann Biomed Eng. 2024;52(4):1006-1024. doi:10.1007/s10439-023-03397-6.",
    "Main-text Equations 1-11 and Tables 1-2; Supplementary Material S1 (device",
    "derivation), S3 (parameter determination and pre-dialysis concentrations) and",
    "S5 (compartment model).",
    sep = " "
  )
  vignette <- "Chow_2024_hemodialysis_toxin_removal"

  # The dialyzer channel cells use the registered <tissue>_slab<n> method-of-lines
  # family on the registered circuit_plasma / circuit_dialysate stems. The body
  # states and the cumulative-removal states are this paper's own
  # species-by-location lattice.
  paper_specific_compartments <- c(
    "intracellular_pcresylsulfate",
    "intracellular_indoxylsulfate",
    "interstitial_pcresylsulfate",
    "interstitial_indoxylsulfate",
    "interstitial_albumin_pcresylsulfate",
    "interstitial_albumin_indoxylsulfate",
    "plasma_pcresylsulfate",
    "plasma_indoxylsulfate",
    "plasma_albumin",
    "plasma_albumin_pcresylsulfate",
    "plasma_albumin_indoxylsulfate",
    "dialysate_pcresylsulfate",
    "dialysate_indoxylsulfate"
  )

  # Constants of this paper's own mechanism: the two toxin-albumin
  # equilibrium association constants, and the albumin adsorbent
  # concentration of the Figure 3 experiment.
  paper_specific_parameters <- c(
    "keq_albumin_pcresylsulfate",
    "keq_albumin_indoxylsulfate",
    "conc_albumin_dialysate",
    "area_filter",
    "permfilter"
  )

  units <- list(time = "min", dosing = "umol", concentration = "umol/L")

  covariateData <- list()

  compartmentData <- list(
    circuit_plasma_pcresylsulfate_slab1 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab2 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab3 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab4 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab5 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab6 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab7 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab8 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab9 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab10 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab11 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab12 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab13 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab14 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab15 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab16 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab17 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab18 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab19 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab20 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab21 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab22 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab23 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab24 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab25 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab26 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab27 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab28 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab29 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab30 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab31 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab32 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab33 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab34 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab35 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab36 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab37 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab38 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab39 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_pcresylsulfate_slab40 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab1 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab2 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab3 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab4 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab5 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab6 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab7 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab8 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab9 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab10 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab11 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab12 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab13 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab14 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab15 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab16 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab17 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab18 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab19 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab20 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab21 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab22 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab23 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab24 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab25 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab26 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab27 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab28 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab29 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab30 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab31 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab32 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab33 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab34 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab35 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab36 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab37 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab38 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab39 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_indoxylsulfate_slab40 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab1 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab2 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab3 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab4 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab5 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab6 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab7 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab8 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab9 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab10 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab11 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab12 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab13 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab14 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab15 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab16 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab17 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab18 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab19 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab20 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab21 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab22 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab23 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab24 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab25 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab26 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab27 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab28 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab29 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab30 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab31 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab32 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab33 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab34 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab35 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab36 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab37 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab38 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab39 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_slab40 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab1 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab2 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab3 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab4 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab5 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab6 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab7 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab8 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab9 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab10 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab11 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab12 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab13 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab14 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab15 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab16 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab17 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab18 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab19 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab20 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab21 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab22 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab23 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab24 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab25 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab26 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab27 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab28 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab29 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab30 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab31 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab32 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab33 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab34 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab35 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab36 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab37 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab38 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab39 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_pcresylsulfate_slab40 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab1 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab2 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab3 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab4 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab5 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab6 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab7 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab8 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab9 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab10 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab11 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab12 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab13 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab14 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab15 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab16 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab17 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab18 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab19 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab20 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab21 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab22 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab23 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab24 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab25 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab26 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab27 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab28 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab29 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab30 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab31 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab32 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab33 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab34 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab35 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab36 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab37 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab38 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab39 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_plasma_albumin_indoxylsulfate_slab40 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab1 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab2 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab3 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab4 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab5 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab6 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab7 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab8 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab9 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab10 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab11 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab12 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab13 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab14 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab15 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab16 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab17 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab18 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab19 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab20 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab21 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab22 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab23 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab24 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab25 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab26 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab27 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab28 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab29 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab30 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab31 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab32 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab33 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab34 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab35 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab36 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab37 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab38 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab39 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_pcresylsulfate_slab40 = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab1 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab2 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab3 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab4 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab5 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab6 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab7 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab8 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab9 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab10 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab11 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab12 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab13 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab14 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab15 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab16 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab17 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab18 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab19 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab20 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab21 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab22 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab23 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab24 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab25 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab26 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab27 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab28 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab29 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab30 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab31 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab32 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab33 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab34 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab35 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab36 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab37 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab38 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab39 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_indoxylsulfate_slab40 = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab1 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab2 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab3 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab4 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab5 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab6 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab7 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab8 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab9 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab10 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab11 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab12 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab13 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab14 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab15 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab16 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab17 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab18 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab19 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab20 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab21 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab22 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab23 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab24 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab25 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab26 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab27 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab28 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab29 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab30 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab31 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab32 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab33 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab34 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab35 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab36 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab37 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab38 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab39 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_slab40 = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab1 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab2 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab3 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab4 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab5 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab6 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab7 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab8 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab9 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab10 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab11 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab12 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab13 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab14 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab15 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab16 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab17 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab18 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab19 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab20 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab21 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab22 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab23 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab24 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab25 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab26 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab27 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab28 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab29 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab30 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab31 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab32 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab33 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab34 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab35 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab36 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab37 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab38 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab39 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_pcresylsulfate_slab40 = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab1 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab2 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab3 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab4 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab5 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab6 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab7 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab8 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab9 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab10 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab11 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab12 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab13 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab14 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab15 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab16 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab17 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab18 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab19 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab20 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab21 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab22 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab23 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab24 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab25 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab26 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab27 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab28 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab29 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab30 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab31 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab32 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab33 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab34 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab35 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab36 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab37 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab38 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab39 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    circuit_dialysate_albumin_indoxylsulfate_slab40 = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol/L",
      specimen = "dialysate",
      verified = TRUE
    ),
    intracellular_pcresylsulfate = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    intracellular_indoxylsulfate = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    interstitial_pcresylsulfate = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    interstitial_indoxylsulfate = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    interstitial_albumin_pcresylsulfate = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    interstitial_albumin_indoxylsulfate = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    plasma_pcresylsulfate = list(
      analyte = "p-cresyl sulfate (free)",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    plasma_indoxylsulfate = list(
      analyte = "indoxyl sulfate (free)",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    plasma_albumin = list(
      analyte = "albumin (unoccupied accessible sites)",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    plasma_albumin_pcresylsulfate = list(
      analyte = "albumin-p-cresyl sulfate complex",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    plasma_albumin_indoxylsulfate = list(
      analyte = "albumin-indoxyl sulfate complex",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    dialysate_pcresylsulfate = list(
      analyte = "p-cresyl sulfate (free plus albumin-bound, cumulative)",
      units = "umol",
      specimen = "dialysate",
      verified = TRUE
    ),
    dialysate_indoxylsulfate = list(
      analyte = "indoxyl sulfate (free plus albumin-bound, cumulative)",
      units = "umol",
      specimen = "dialysate",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = "End-stage kidney disease on maintenance hemodialysis (in-silico reference patient)",
    dose_range = "No drug administered; endogenous toxin generation. One 4-h session at blood flow 300 mL/min (plasma 195 mL/min at 35% hematocrit), dialysate 800 mL/min and ultrafiltration 10 mL/min.",
    notes = paste(
      "Not fitted to a patient cohort. The reference patient is assembled from",
      "literature values: dialyzer geometry and flows as tabulated by Maheshwari et al.",
      "(Table 2), body-fluid volumes of 28, 12 and 3.5 L with inter-compartment",
      "mass-transfer coefficients of 100 and 1135 mL/min from the same source, and",
      "pre-dialysis free and albumin-bound toxin concentrations from the European",
      "Uremic Toxin (EUTox) database as reconciled in Supplementary Material S3b.",
      "The body starts with about 0.66 g of indoxyl sulfate (Figure 4a)."
    )
  )

  ini({
    # --- Dialyzer operating conditions (Table 2) ---
    q_blood_circuit <- fixed(300); label("Blood flow rate into the dialyzer (mL/min)") # Table 2 Q_p,in row: blood inlet flow of 300 mL/min
    hct <- fixed(0.35); label("Hematocrit, used to turn the blood flow into a plasma flow (fraction)") # Table 2 Q_p,in row: 300 mL/min blood with 35% hematocrit gives the tabulated plasma flow of 195 mL/min
    q_dialysate <- fixed(800); label("Counter-current dialysate inlet flow rate (mL/min)") # Table 2 Q_d,in = 800 mL/min
    q_fluid_removal <- fixed(10); label("Total ultrafiltration flow rate (mL/min)") # Table 2 Q_uf = 10 mL/min; uniform ultrafiltration along the channel (Supplement S1a case i)

    # --- Dialyzer membrane and channels (Table 2) ---
    area_filter <- fixed(1.87); label("Membrane surface area (m^2)") # Table 2 A_m = 1.87 m^2
    v_filter <- fixed(98.2); label("Plasma-side channel volume of the dialyzer (mL)") # Table 2 h_p = 52.5 um x A_m 1.87 m^2 = 98.2 mL; reproduces the tabulated u_p,in of 0.763 cm/s as Q_p,in x L / v_filter
    v_dialysate <- fixed(115.0); label("Dialysate-side channel volume of the dialyzer (mL)") # Table 2 h_d = 61.5 um x A_m 1.87 m^2 = 115.0 mL; reproduces the tabulated u_d,in of 2.67 cm/s
    permfilter <- fixed(3e-6); label("Overall toxin permeance across the membrane (m/s)") # Table 2 P_df,i = 3e-6 m/s, the representative base value selected in Supplement S3c; albumin and the complexes have P_df = 0 and sieving 0, which is why no membrane term appears in their ODEs
    sieving <- fixed(1); label("Membrane sieving coefficient of the free toxins (fraction)") # Table 2 S_inf = 1 for pCS and IS (Supplement S3a: measured values are about 0.99-1)

    # --- Toxin-albumin binding (Table 2) ---
    kon_albumin <- fixed(1.67e6); label("Toxin-albumin association rate constant, both toxins (1/(M*s))") # Table 2 k_A,B = 1.67e6 1/(M*s)
    keq_albumin_pcresylsulfate <- fixed(1.00e5); label("p-cresyl sulfate-albumin equilibrium association constant (1/M)") # Table 2 K_A (pCS) = 1.00e5 1/M
    keq_albumin_indoxylsulfate <- fixed(0.98e5); label("Indoxyl sulfate-albumin equilibrium association constant (1/M)") # Table 2 K_B (IS) = 0.98e5 1/M

    # --- Molar masses, used only to convert the printed generation rates ---
    mw_pcresylsulfate <- fixed(188.2); label("p-cresyl sulfate molar mass (g/mol)") # Supplement S3b prints 2.6 mg/L = 13.8 umol/L, i.e. 188.4 g/mol; p-cresyl sulfate C7H8O4S = 188.20 g/mol
    mw_indoxylsulfate <- fixed(213.2); label("Indoxyl sulfate molar mass (g/mol)") # Supplement S3b prints 3.83 mg/L = 18.0 umol/L, i.e. 212.8 g/mol; indoxyl sulfate C8H7NO4S = 213.21 g/mol

    # --- Body compartments (Table 2, Supplement S5) ---
    v_intracellular <- fixed(28); label("Intracellular volume (L)") # Table 2 V_ic = 28 L; held constant (Supplement S5)
    v_interstitial <- fixed(12); label("Interstitial volume at the start of the session (L)") # Table 2 V_is = 12 L
    v_plasma <- fixed(3.5); label("Plasma volume at the start of the session (L)") # Table 2 V_p = 3.5 L
    q_intracellular_interstitial <- fixed(100); label("Intracellular-to-interstitial free-toxin mass-transfer coefficient (mL/min)") # Table 2 k_ic = 100 mL/min, the same for pCS and IS
    q_interstitial_plasma <- fixed(1135); label("Interstitial-to-plasma free-toxin mass-transfer coefficient (mL/min)") # Table 2 k_is = 1135 mL/min, the same for pCS and IS
    ksyn_pcresylsulfate <- fixed(0.02557); label("p-cresyl sulfate generation rate (mg/min)") # Table 2 G_i = 0.02557 mg/min (pCS)
    ksyn_indoxylsulfate <- fixed(0.02477); label("Indoxyl sulfate generation rate (mg/min)") # Table 2 G_i = 0.02477 mg/min (IS)

    # --- Pre-dialysis concentrations (Supplement S3b) ---
    rbase_pcresylsulfate <- fixed(13.8); label("Pre-dialysis free p-cresyl sulfate concentration (umol/L)") # Supplement S3b: free-pCS 13.8 umol/L, from the EUTox value of 2.6 mg/L
    rbase_indoxylsulfate <- fixed(18.0); label("Pre-dialysis free indoxyl sulfate concentration (umol/L)") # Supplement S3b: free-IS 18.0 umol/L, from the EUTox value of 3.83 mg/L
    rbase_albumin <- fixed(350.9); label("Total accessible albumin concentration (umol/L)") # Supplement S3b: total accessible albumin 350.9 umol/L, about 23 g/L of the 35-45 g/L total, the rest having its sites occupied by other toxins
    conc_albumin_dialysate <- fixed(0); label("Albumin adsorbent concentration at the dialysate inlet (umol/L)") # Supplement S3a: no protein in the dialysate in the base case; Figure 3 sweeps this inlet concentration up to about 600 umol/L
  })

  model({
    # Internal units: time min, volume L, concentration umol/L. The dialyzer is
    # written as flow rates through the channel cells rather than as velocities,
    # which is the same system: the channel length cancels between the advection
    # velocity Q L / V and the cell width L / 40.
    qp <- q_blood_circuit * (1 - hct) / 1000
    qd <- q_dialysate / 1000
    quf <- q_fluid_removal / 1000
    vfil <- v_filter / 1000
    vdia <- v_dialysate / 1000
    # Dialyzer mass transfer area coefficient K_oA = P_df * A_m (Equation 34),
    # converted from m^3/s to L/min.
    koa <- permfilter * area_filter * 60000
    kic <- q_intracellular_interstitial / 1000
    kis <- q_interstitial_plasma / 1000
    kon <- kon_albumin * 60 / 1e6
    kassoca <- keq_albumin_pcresylsulfate / 1e6
    kassocb <- keq_albumin_indoxylsulfate / 1e6
    # Equation 30: k_-Z = k_Z / K_Z.
    koffa <- kon / kassoca
    koffb <- kon / kassocb
    gena <- ksyn_pcresylsulfate / mw_pcresylsulfate * 1000
    genb <- ksyn_indoxylsulfate / mw_indoxylsulfate * 1000

    # Face flow rates divided by the cell volume (1/min). Plasma runs from
    # face 0 (the body inlet, x = 0) to face 40 (x = L), losing Q_uf/40 per
    # cell to ultrafiltration; dialysate runs counter-currently from face 40 to
    # face 0, gaining it. Equations 6i and 7i of Supplement S1a, divided by the
    # cell volumes v_filter/40 and v_dialysate/40.
    qpf0 <- (40 * qp - 0 * quf) / vfil
    qpf1 <- (40 * qp - 1 * quf) / vfil
    qpf2 <- (40 * qp - 2 * quf) / vfil
    qpf3 <- (40 * qp - 3 * quf) / vfil
    qpf4 <- (40 * qp - 4 * quf) / vfil
    qpf5 <- (40 * qp - 5 * quf) / vfil
    qpf6 <- (40 * qp - 6 * quf) / vfil
    qpf7 <- (40 * qp - 7 * quf) / vfil
    qpf8 <- (40 * qp - 8 * quf) / vfil
    qpf9 <- (40 * qp - 9 * quf) / vfil
    qpf10 <- (40 * qp - 10 * quf) / vfil
    qpf11 <- (40 * qp - 11 * quf) / vfil
    qpf12 <- (40 * qp - 12 * quf) / vfil
    qpf13 <- (40 * qp - 13 * quf) / vfil
    qpf14 <- (40 * qp - 14 * quf) / vfil
    qpf15 <- (40 * qp - 15 * quf) / vfil
    qpf16 <- (40 * qp - 16 * quf) / vfil
    qpf17 <- (40 * qp - 17 * quf) / vfil
    qpf18 <- (40 * qp - 18 * quf) / vfil
    qpf19 <- (40 * qp - 19 * quf) / vfil
    qpf20 <- (40 * qp - 20 * quf) / vfil
    qpf21 <- (40 * qp - 21 * quf) / vfil
    qpf22 <- (40 * qp - 22 * quf) / vfil
    qpf23 <- (40 * qp - 23 * quf) / vfil
    qpf24 <- (40 * qp - 24 * quf) / vfil
    qpf25 <- (40 * qp - 25 * quf) / vfil
    qpf26 <- (40 * qp - 26 * quf) / vfil
    qpf27 <- (40 * qp - 27 * quf) / vfil
    qpf28 <- (40 * qp - 28 * quf) / vfil
    qpf29 <- (40 * qp - 29 * quf) / vfil
    qpf30 <- (40 * qp - 30 * quf) / vfil
    qpf31 <- (40 * qp - 31 * quf) / vfil
    qpf32 <- (40 * qp - 32 * quf) / vfil
    qpf33 <- (40 * qp - 33 * quf) / vfil
    qpf34 <- (40 * qp - 34 * quf) / vfil
    qpf35 <- (40 * qp - 35 * quf) / vfil
    qpf36 <- (40 * qp - 36 * quf) / vfil
    qpf37 <- (40 * qp - 37 * quf) / vfil
    qpf38 <- (40 * qp - 38 * quf) / vfil
    qpf39 <- (40 * qp - 39 * quf) / vfil
    qpf40 <- (40 * qp - 40 * quf) / vfil
    qdf0 <- (40 * qd + 40 * quf) / vdia
    qdf1 <- (40 * qd + 39 * quf) / vdia
    qdf2 <- (40 * qd + 38 * quf) / vdia
    qdf3 <- (40 * qd + 37 * quf) / vdia
    qdf4 <- (40 * qd + 36 * quf) / vdia
    qdf5 <- (40 * qd + 35 * quf) / vdia
    qdf6 <- (40 * qd + 34 * quf) / vdia
    qdf7 <- (40 * qd + 33 * quf) / vdia
    qdf8 <- (40 * qd + 32 * quf) / vdia
    qdf9 <- (40 * qd + 31 * quf) / vdia
    qdf10 <- (40 * qd + 30 * quf) / vdia
    qdf11 <- (40 * qd + 29 * quf) / vdia
    qdf12 <- (40 * qd + 28 * quf) / vdia
    qdf13 <- (40 * qd + 27 * quf) / vdia
    qdf14 <- (40 * qd + 26 * quf) / vdia
    qdf15 <- (40 * qd + 25 * quf) / vdia
    qdf16 <- (40 * qd + 24 * quf) / vdia
    qdf17 <- (40 * qd + 23 * quf) / vdia
    qdf18 <- (40 * qd + 22 * quf) / vdia
    qdf19 <- (40 * qd + 21 * quf) / vdia
    qdf20 <- (40 * qd + 20 * quf) / vdia
    qdf21 <- (40 * qd + 19 * quf) / vdia
    qdf22 <- (40 * qd + 18 * quf) / vdia
    qdf23 <- (40 * qd + 17 * quf) / vdia
    qdf24 <- (40 * qd + 16 * quf) / vdia
    qdf25 <- (40 * qd + 15 * quf) / vdia
    qdf26 <- (40 * qd + 14 * quf) / vdia
    qdf27 <- (40 * qd + 13 * quf) / vdia
    qdf28 <- (40 * qd + 12 * quf) / vdia
    qdf29 <- (40 * qd + 11 * quf) / vdia
    qdf30 <- (40 * qd + 10 * quf) / vdia
    qdf31 <- (40 * qd + 9 * quf) / vdia
    qdf32 <- (40 * qd + 8 * quf) / vdia
    qdf33 <- (40 * qd + 7 * quf) / vdia
    qdf34 <- (40 * qd + 6 * quf) / vdia
    qdf35 <- (40 * qd + 5 * quf) / vdia
    qdf36 <- (40 * qd + 4 * quf) / vdia
    qdf37 <- (40 * qd + 3 * quf) / vdia
    qdf38 <- (40 * qd + 2 * quf) / vdia
    qdf39 <- (40 * qd + 1 * quf) / vdia
    qdf40 <- (40 * qd + 0 * quf) / vdia

    # Equations 44-45: ultrafiltration takes fluid from the plasma and
    # interstitial compartments in proportion to their volumes, so both shrink
    # linearly. The solve must stay below (V_pl,0 + V_is,0) / Q_uf = 1550 min.
    vpl <- v_plasma * (1 - quf * t / (v_plasma + v_interstitial))
    vis <- v_interstitial * (1 - quf * t / (v_plasma + v_interstitial))

    cpla <- plasma_pcresylsulfate / vpl
    cplb <- plasma_indoxylsulfate / vpl
    cplp <- plasma_albumin / vpl
    cplpa <- plasma_albumin_pcresylsulfate / vpl
    cplpb <- plasma_albumin_indoxylsulfate / vpl
    cisa <- interstitial_pcresylsulfate / vis
    cisb <- interstitial_indoxylsulfate / vis
    cispa <- interstitial_albumin_pcresylsulfate / vis
    cispb <- interstitial_albumin_indoxylsulfate / vis
    # Equation 48: the albumin MASS in the interstitium is conserved, so the
    # unoccupied-site concentration rises as ultrafiltration shrinks V_is.
    cisp <- (v_interstitial * rbase_albumin - interstitial_albumin_pcresylsulfate - interstitial_albumin_indoxylsulfate) / vis
    cica <- intracellular_pcresylsulfate / v_intracellular
    cicb <- intracellular_indoxylsulfate / v_intracellular

    # Membrane transfer, Equation 25: diffusion across the membrane and
    # convection with the ultrafiltrate, driven by the FREE solute on each
    # side, with Pe_m = S_inf * Q_uf / K_oA (Equation 37). Equation 25 is
    # written here as gfac * (c_p - cdfac * c_d), which is algebraically the
    # same and stays finite in both limits the equation names: the first
    # branch below is the diffusion-dominated Pe_m << 1 case (Equation 23,
    # gfac = K_oA, cdfac = 1) and the third is the general case, which also
    # gives the convection-dominated Pe_m >> 1 case (Equation 24,
    # gfac = S_inf * Q_uf, cdfac = 0) without overflowing exp(Pe_m). An
    # impermeable membrane with no ultrafiltration makes Pe_m NaN, which the
    # comparison in the third branch sends to the closed-membrane case left
    # by the second.
    pem <- sieving * quf / koa
    gfac <- koa
    cdfac <- 1
    if (koa <= 0) {
      gfac <- sieving * quf
      cdfac <- 0
    }
    if (pem > 1e-6) {
      gfac <- sieving * quf / (1 - exp(-pem))
      cdfac <- exp(-pem)
    }
    # Per-cell rates (1/min); independent of the number of cells.
    mtp <- gfac / vfil
    mtd <- gfac / vdia
    fluxa1 <- circuit_plasma_pcresylsulfate_slab1 - cdfac * circuit_dialysate_pcresylsulfate_slab1
    fluxb1 <- circuit_plasma_indoxylsulfate_slab1 - cdfac * circuit_dialysate_indoxylsulfate_slab1
    fluxa2 <- circuit_plasma_pcresylsulfate_slab2 - cdfac * circuit_dialysate_pcresylsulfate_slab2
    fluxb2 <- circuit_plasma_indoxylsulfate_slab2 - cdfac * circuit_dialysate_indoxylsulfate_slab2
    fluxa3 <- circuit_plasma_pcresylsulfate_slab3 - cdfac * circuit_dialysate_pcresylsulfate_slab3
    fluxb3 <- circuit_plasma_indoxylsulfate_slab3 - cdfac * circuit_dialysate_indoxylsulfate_slab3
    fluxa4 <- circuit_plasma_pcresylsulfate_slab4 - cdfac * circuit_dialysate_pcresylsulfate_slab4
    fluxb4 <- circuit_plasma_indoxylsulfate_slab4 - cdfac * circuit_dialysate_indoxylsulfate_slab4
    fluxa5 <- circuit_plasma_pcresylsulfate_slab5 - cdfac * circuit_dialysate_pcresylsulfate_slab5
    fluxb5 <- circuit_plasma_indoxylsulfate_slab5 - cdfac * circuit_dialysate_indoxylsulfate_slab5
    fluxa6 <- circuit_plasma_pcresylsulfate_slab6 - cdfac * circuit_dialysate_pcresylsulfate_slab6
    fluxb6 <- circuit_plasma_indoxylsulfate_slab6 - cdfac * circuit_dialysate_indoxylsulfate_slab6
    fluxa7 <- circuit_plasma_pcresylsulfate_slab7 - cdfac * circuit_dialysate_pcresylsulfate_slab7
    fluxb7 <- circuit_plasma_indoxylsulfate_slab7 - cdfac * circuit_dialysate_indoxylsulfate_slab7
    fluxa8 <- circuit_plasma_pcresylsulfate_slab8 - cdfac * circuit_dialysate_pcresylsulfate_slab8
    fluxb8 <- circuit_plasma_indoxylsulfate_slab8 - cdfac * circuit_dialysate_indoxylsulfate_slab8
    fluxa9 <- circuit_plasma_pcresylsulfate_slab9 - cdfac * circuit_dialysate_pcresylsulfate_slab9
    fluxb9 <- circuit_plasma_indoxylsulfate_slab9 - cdfac * circuit_dialysate_indoxylsulfate_slab9
    fluxa10 <- circuit_plasma_pcresylsulfate_slab10 - cdfac * circuit_dialysate_pcresylsulfate_slab10
    fluxb10 <- circuit_plasma_indoxylsulfate_slab10 - cdfac * circuit_dialysate_indoxylsulfate_slab10
    fluxa11 <- circuit_plasma_pcresylsulfate_slab11 - cdfac * circuit_dialysate_pcresylsulfate_slab11
    fluxb11 <- circuit_plasma_indoxylsulfate_slab11 - cdfac * circuit_dialysate_indoxylsulfate_slab11
    fluxa12 <- circuit_plasma_pcresylsulfate_slab12 - cdfac * circuit_dialysate_pcresylsulfate_slab12
    fluxb12 <- circuit_plasma_indoxylsulfate_slab12 - cdfac * circuit_dialysate_indoxylsulfate_slab12
    fluxa13 <- circuit_plasma_pcresylsulfate_slab13 - cdfac * circuit_dialysate_pcresylsulfate_slab13
    fluxb13 <- circuit_plasma_indoxylsulfate_slab13 - cdfac * circuit_dialysate_indoxylsulfate_slab13
    fluxa14 <- circuit_plasma_pcresylsulfate_slab14 - cdfac * circuit_dialysate_pcresylsulfate_slab14
    fluxb14 <- circuit_plasma_indoxylsulfate_slab14 - cdfac * circuit_dialysate_indoxylsulfate_slab14
    fluxa15 <- circuit_plasma_pcresylsulfate_slab15 - cdfac * circuit_dialysate_pcresylsulfate_slab15
    fluxb15 <- circuit_plasma_indoxylsulfate_slab15 - cdfac * circuit_dialysate_indoxylsulfate_slab15
    fluxa16 <- circuit_plasma_pcresylsulfate_slab16 - cdfac * circuit_dialysate_pcresylsulfate_slab16
    fluxb16 <- circuit_plasma_indoxylsulfate_slab16 - cdfac * circuit_dialysate_indoxylsulfate_slab16
    fluxa17 <- circuit_plasma_pcresylsulfate_slab17 - cdfac * circuit_dialysate_pcresylsulfate_slab17
    fluxb17 <- circuit_plasma_indoxylsulfate_slab17 - cdfac * circuit_dialysate_indoxylsulfate_slab17
    fluxa18 <- circuit_plasma_pcresylsulfate_slab18 - cdfac * circuit_dialysate_pcresylsulfate_slab18
    fluxb18 <- circuit_plasma_indoxylsulfate_slab18 - cdfac * circuit_dialysate_indoxylsulfate_slab18
    fluxa19 <- circuit_plasma_pcresylsulfate_slab19 - cdfac * circuit_dialysate_pcresylsulfate_slab19
    fluxb19 <- circuit_plasma_indoxylsulfate_slab19 - cdfac * circuit_dialysate_indoxylsulfate_slab19
    fluxa20 <- circuit_plasma_pcresylsulfate_slab20 - cdfac * circuit_dialysate_pcresylsulfate_slab20
    fluxb20 <- circuit_plasma_indoxylsulfate_slab20 - cdfac * circuit_dialysate_indoxylsulfate_slab20
    fluxa21 <- circuit_plasma_pcresylsulfate_slab21 - cdfac * circuit_dialysate_pcresylsulfate_slab21
    fluxb21 <- circuit_plasma_indoxylsulfate_slab21 - cdfac * circuit_dialysate_indoxylsulfate_slab21
    fluxa22 <- circuit_plasma_pcresylsulfate_slab22 - cdfac * circuit_dialysate_pcresylsulfate_slab22
    fluxb22 <- circuit_plasma_indoxylsulfate_slab22 - cdfac * circuit_dialysate_indoxylsulfate_slab22
    fluxa23 <- circuit_plasma_pcresylsulfate_slab23 - cdfac * circuit_dialysate_pcresylsulfate_slab23
    fluxb23 <- circuit_plasma_indoxylsulfate_slab23 - cdfac * circuit_dialysate_indoxylsulfate_slab23
    fluxa24 <- circuit_plasma_pcresylsulfate_slab24 - cdfac * circuit_dialysate_pcresylsulfate_slab24
    fluxb24 <- circuit_plasma_indoxylsulfate_slab24 - cdfac * circuit_dialysate_indoxylsulfate_slab24
    fluxa25 <- circuit_plasma_pcresylsulfate_slab25 - cdfac * circuit_dialysate_pcresylsulfate_slab25
    fluxb25 <- circuit_plasma_indoxylsulfate_slab25 - cdfac * circuit_dialysate_indoxylsulfate_slab25
    fluxa26 <- circuit_plasma_pcresylsulfate_slab26 - cdfac * circuit_dialysate_pcresylsulfate_slab26
    fluxb26 <- circuit_plasma_indoxylsulfate_slab26 - cdfac * circuit_dialysate_indoxylsulfate_slab26
    fluxa27 <- circuit_plasma_pcresylsulfate_slab27 - cdfac * circuit_dialysate_pcresylsulfate_slab27
    fluxb27 <- circuit_plasma_indoxylsulfate_slab27 - cdfac * circuit_dialysate_indoxylsulfate_slab27
    fluxa28 <- circuit_plasma_pcresylsulfate_slab28 - cdfac * circuit_dialysate_pcresylsulfate_slab28
    fluxb28 <- circuit_plasma_indoxylsulfate_slab28 - cdfac * circuit_dialysate_indoxylsulfate_slab28
    fluxa29 <- circuit_plasma_pcresylsulfate_slab29 - cdfac * circuit_dialysate_pcresylsulfate_slab29
    fluxb29 <- circuit_plasma_indoxylsulfate_slab29 - cdfac * circuit_dialysate_indoxylsulfate_slab29
    fluxa30 <- circuit_plasma_pcresylsulfate_slab30 - cdfac * circuit_dialysate_pcresylsulfate_slab30
    fluxb30 <- circuit_plasma_indoxylsulfate_slab30 - cdfac * circuit_dialysate_indoxylsulfate_slab30
    fluxa31 <- circuit_plasma_pcresylsulfate_slab31 - cdfac * circuit_dialysate_pcresylsulfate_slab31
    fluxb31 <- circuit_plasma_indoxylsulfate_slab31 - cdfac * circuit_dialysate_indoxylsulfate_slab31
    fluxa32 <- circuit_plasma_pcresylsulfate_slab32 - cdfac * circuit_dialysate_pcresylsulfate_slab32
    fluxb32 <- circuit_plasma_indoxylsulfate_slab32 - cdfac * circuit_dialysate_indoxylsulfate_slab32
    fluxa33 <- circuit_plasma_pcresylsulfate_slab33 - cdfac * circuit_dialysate_pcresylsulfate_slab33
    fluxb33 <- circuit_plasma_indoxylsulfate_slab33 - cdfac * circuit_dialysate_indoxylsulfate_slab33
    fluxa34 <- circuit_plasma_pcresylsulfate_slab34 - cdfac * circuit_dialysate_pcresylsulfate_slab34
    fluxb34 <- circuit_plasma_indoxylsulfate_slab34 - cdfac * circuit_dialysate_indoxylsulfate_slab34
    fluxa35 <- circuit_plasma_pcresylsulfate_slab35 - cdfac * circuit_dialysate_pcresylsulfate_slab35
    fluxb35 <- circuit_plasma_indoxylsulfate_slab35 - cdfac * circuit_dialysate_indoxylsulfate_slab35
    fluxa36 <- circuit_plasma_pcresylsulfate_slab36 - cdfac * circuit_dialysate_pcresylsulfate_slab36
    fluxb36 <- circuit_plasma_indoxylsulfate_slab36 - cdfac * circuit_dialysate_indoxylsulfate_slab36
    fluxa37 <- circuit_plasma_pcresylsulfate_slab37 - cdfac * circuit_dialysate_pcresylsulfate_slab37
    fluxb37 <- circuit_plasma_indoxylsulfate_slab37 - cdfac * circuit_dialysate_indoxylsulfate_slab37
    fluxa38 <- circuit_plasma_pcresylsulfate_slab38 - cdfac * circuit_dialysate_pcresylsulfate_slab38
    fluxb38 <- circuit_plasma_indoxylsulfate_slab38 - cdfac * circuit_dialysate_indoxylsulfate_slab38
    fluxa39 <- circuit_plasma_pcresylsulfate_slab39 - cdfac * circuit_dialysate_pcresylsulfate_slab39
    fluxb39 <- circuit_plasma_indoxylsulfate_slab39 - cdfac * circuit_dialysate_indoxylsulfate_slab39
    fluxa40 <- circuit_plasma_pcresylsulfate_slab40 - cdfac * circuit_dialysate_pcresylsulfate_slab40
    fluxb40 <- circuit_plasma_indoxylsulfate_slab40 - cdfac * circuit_dialysate_indoxylsulfate_slab40

    # Net association rate in each channel cell, Equation 26.
    rxnpa1 <- kon * circuit_plasma_pcresylsulfate_slab1 * circuit_plasma_albumin_slab1 - koffa * circuit_plasma_albumin_pcresylsulfate_slab1
    rxnpb1 <- kon * circuit_plasma_indoxylsulfate_slab1 * circuit_plasma_albumin_slab1 - koffb * circuit_plasma_albumin_indoxylsulfate_slab1
    rxnpa2 <- kon * circuit_plasma_pcresylsulfate_slab2 * circuit_plasma_albumin_slab2 - koffa * circuit_plasma_albumin_pcresylsulfate_slab2
    rxnpb2 <- kon * circuit_plasma_indoxylsulfate_slab2 * circuit_plasma_albumin_slab2 - koffb * circuit_plasma_albumin_indoxylsulfate_slab2
    rxnpa3 <- kon * circuit_plasma_pcresylsulfate_slab3 * circuit_plasma_albumin_slab3 - koffa * circuit_plasma_albumin_pcresylsulfate_slab3
    rxnpb3 <- kon * circuit_plasma_indoxylsulfate_slab3 * circuit_plasma_albumin_slab3 - koffb * circuit_plasma_albumin_indoxylsulfate_slab3
    rxnpa4 <- kon * circuit_plasma_pcresylsulfate_slab4 * circuit_plasma_albumin_slab4 - koffa * circuit_plasma_albumin_pcresylsulfate_slab4
    rxnpb4 <- kon * circuit_plasma_indoxylsulfate_slab4 * circuit_plasma_albumin_slab4 - koffb * circuit_plasma_albumin_indoxylsulfate_slab4
    rxnpa5 <- kon * circuit_plasma_pcresylsulfate_slab5 * circuit_plasma_albumin_slab5 - koffa * circuit_plasma_albumin_pcresylsulfate_slab5
    rxnpb5 <- kon * circuit_plasma_indoxylsulfate_slab5 * circuit_plasma_albumin_slab5 - koffb * circuit_plasma_albumin_indoxylsulfate_slab5
    rxnpa6 <- kon * circuit_plasma_pcresylsulfate_slab6 * circuit_plasma_albumin_slab6 - koffa * circuit_plasma_albumin_pcresylsulfate_slab6
    rxnpb6 <- kon * circuit_plasma_indoxylsulfate_slab6 * circuit_plasma_albumin_slab6 - koffb * circuit_plasma_albumin_indoxylsulfate_slab6
    rxnpa7 <- kon * circuit_plasma_pcresylsulfate_slab7 * circuit_plasma_albumin_slab7 - koffa * circuit_plasma_albumin_pcresylsulfate_slab7
    rxnpb7 <- kon * circuit_plasma_indoxylsulfate_slab7 * circuit_plasma_albumin_slab7 - koffb * circuit_plasma_albumin_indoxylsulfate_slab7
    rxnpa8 <- kon * circuit_plasma_pcresylsulfate_slab8 * circuit_plasma_albumin_slab8 - koffa * circuit_plasma_albumin_pcresylsulfate_slab8
    rxnpb8 <- kon * circuit_plasma_indoxylsulfate_slab8 * circuit_plasma_albumin_slab8 - koffb * circuit_plasma_albumin_indoxylsulfate_slab8
    rxnpa9 <- kon * circuit_plasma_pcresylsulfate_slab9 * circuit_plasma_albumin_slab9 - koffa * circuit_plasma_albumin_pcresylsulfate_slab9
    rxnpb9 <- kon * circuit_plasma_indoxylsulfate_slab9 * circuit_plasma_albumin_slab9 - koffb * circuit_plasma_albumin_indoxylsulfate_slab9
    rxnpa10 <- kon * circuit_plasma_pcresylsulfate_slab10 * circuit_plasma_albumin_slab10 - koffa * circuit_plasma_albumin_pcresylsulfate_slab10
    rxnpb10 <- kon * circuit_plasma_indoxylsulfate_slab10 * circuit_plasma_albumin_slab10 - koffb * circuit_plasma_albumin_indoxylsulfate_slab10
    rxnpa11 <- kon * circuit_plasma_pcresylsulfate_slab11 * circuit_plasma_albumin_slab11 - koffa * circuit_plasma_albumin_pcresylsulfate_slab11
    rxnpb11 <- kon * circuit_plasma_indoxylsulfate_slab11 * circuit_plasma_albumin_slab11 - koffb * circuit_plasma_albumin_indoxylsulfate_slab11
    rxnpa12 <- kon * circuit_plasma_pcresylsulfate_slab12 * circuit_plasma_albumin_slab12 - koffa * circuit_plasma_albumin_pcresylsulfate_slab12
    rxnpb12 <- kon * circuit_plasma_indoxylsulfate_slab12 * circuit_plasma_albumin_slab12 - koffb * circuit_plasma_albumin_indoxylsulfate_slab12
    rxnpa13 <- kon * circuit_plasma_pcresylsulfate_slab13 * circuit_plasma_albumin_slab13 - koffa * circuit_plasma_albumin_pcresylsulfate_slab13
    rxnpb13 <- kon * circuit_plasma_indoxylsulfate_slab13 * circuit_plasma_albumin_slab13 - koffb * circuit_plasma_albumin_indoxylsulfate_slab13
    rxnpa14 <- kon * circuit_plasma_pcresylsulfate_slab14 * circuit_plasma_albumin_slab14 - koffa * circuit_plasma_albumin_pcresylsulfate_slab14
    rxnpb14 <- kon * circuit_plasma_indoxylsulfate_slab14 * circuit_plasma_albumin_slab14 - koffb * circuit_plasma_albumin_indoxylsulfate_slab14
    rxnpa15 <- kon * circuit_plasma_pcresylsulfate_slab15 * circuit_plasma_albumin_slab15 - koffa * circuit_plasma_albumin_pcresylsulfate_slab15
    rxnpb15 <- kon * circuit_plasma_indoxylsulfate_slab15 * circuit_plasma_albumin_slab15 - koffb * circuit_plasma_albumin_indoxylsulfate_slab15
    rxnpa16 <- kon * circuit_plasma_pcresylsulfate_slab16 * circuit_plasma_albumin_slab16 - koffa * circuit_plasma_albumin_pcresylsulfate_slab16
    rxnpb16 <- kon * circuit_plasma_indoxylsulfate_slab16 * circuit_plasma_albumin_slab16 - koffb * circuit_plasma_albumin_indoxylsulfate_slab16
    rxnpa17 <- kon * circuit_plasma_pcresylsulfate_slab17 * circuit_plasma_albumin_slab17 - koffa * circuit_plasma_albumin_pcresylsulfate_slab17
    rxnpb17 <- kon * circuit_plasma_indoxylsulfate_slab17 * circuit_plasma_albumin_slab17 - koffb * circuit_plasma_albumin_indoxylsulfate_slab17
    rxnpa18 <- kon * circuit_plasma_pcresylsulfate_slab18 * circuit_plasma_albumin_slab18 - koffa * circuit_plasma_albumin_pcresylsulfate_slab18
    rxnpb18 <- kon * circuit_plasma_indoxylsulfate_slab18 * circuit_plasma_albumin_slab18 - koffb * circuit_plasma_albumin_indoxylsulfate_slab18
    rxnpa19 <- kon * circuit_plasma_pcresylsulfate_slab19 * circuit_plasma_albumin_slab19 - koffa * circuit_plasma_albumin_pcresylsulfate_slab19
    rxnpb19 <- kon * circuit_plasma_indoxylsulfate_slab19 * circuit_plasma_albumin_slab19 - koffb * circuit_plasma_albumin_indoxylsulfate_slab19
    rxnpa20 <- kon * circuit_plasma_pcresylsulfate_slab20 * circuit_plasma_albumin_slab20 - koffa * circuit_plasma_albumin_pcresylsulfate_slab20
    rxnpb20 <- kon * circuit_plasma_indoxylsulfate_slab20 * circuit_plasma_albumin_slab20 - koffb * circuit_plasma_albumin_indoxylsulfate_slab20
    rxnpa21 <- kon * circuit_plasma_pcresylsulfate_slab21 * circuit_plasma_albumin_slab21 - koffa * circuit_plasma_albumin_pcresylsulfate_slab21
    rxnpb21 <- kon * circuit_plasma_indoxylsulfate_slab21 * circuit_plasma_albumin_slab21 - koffb * circuit_plasma_albumin_indoxylsulfate_slab21
    rxnpa22 <- kon * circuit_plasma_pcresylsulfate_slab22 * circuit_plasma_albumin_slab22 - koffa * circuit_plasma_albumin_pcresylsulfate_slab22
    rxnpb22 <- kon * circuit_plasma_indoxylsulfate_slab22 * circuit_plasma_albumin_slab22 - koffb * circuit_plasma_albumin_indoxylsulfate_slab22
    rxnpa23 <- kon * circuit_plasma_pcresylsulfate_slab23 * circuit_plasma_albumin_slab23 - koffa * circuit_plasma_albumin_pcresylsulfate_slab23
    rxnpb23 <- kon * circuit_plasma_indoxylsulfate_slab23 * circuit_plasma_albumin_slab23 - koffb * circuit_plasma_albumin_indoxylsulfate_slab23
    rxnpa24 <- kon * circuit_plasma_pcresylsulfate_slab24 * circuit_plasma_albumin_slab24 - koffa * circuit_plasma_albumin_pcresylsulfate_slab24
    rxnpb24 <- kon * circuit_plasma_indoxylsulfate_slab24 * circuit_plasma_albumin_slab24 - koffb * circuit_plasma_albumin_indoxylsulfate_slab24
    rxnpa25 <- kon * circuit_plasma_pcresylsulfate_slab25 * circuit_plasma_albumin_slab25 - koffa * circuit_plasma_albumin_pcresylsulfate_slab25
    rxnpb25 <- kon * circuit_plasma_indoxylsulfate_slab25 * circuit_plasma_albumin_slab25 - koffb * circuit_plasma_albumin_indoxylsulfate_slab25
    rxnpa26 <- kon * circuit_plasma_pcresylsulfate_slab26 * circuit_plasma_albumin_slab26 - koffa * circuit_plasma_albumin_pcresylsulfate_slab26
    rxnpb26 <- kon * circuit_plasma_indoxylsulfate_slab26 * circuit_plasma_albumin_slab26 - koffb * circuit_plasma_albumin_indoxylsulfate_slab26
    rxnpa27 <- kon * circuit_plasma_pcresylsulfate_slab27 * circuit_plasma_albumin_slab27 - koffa * circuit_plasma_albumin_pcresylsulfate_slab27
    rxnpb27 <- kon * circuit_plasma_indoxylsulfate_slab27 * circuit_plasma_albumin_slab27 - koffb * circuit_plasma_albumin_indoxylsulfate_slab27
    rxnpa28 <- kon * circuit_plasma_pcresylsulfate_slab28 * circuit_plasma_albumin_slab28 - koffa * circuit_plasma_albumin_pcresylsulfate_slab28
    rxnpb28 <- kon * circuit_plasma_indoxylsulfate_slab28 * circuit_plasma_albumin_slab28 - koffb * circuit_plasma_albumin_indoxylsulfate_slab28
    rxnpa29 <- kon * circuit_plasma_pcresylsulfate_slab29 * circuit_plasma_albumin_slab29 - koffa * circuit_plasma_albumin_pcresylsulfate_slab29
    rxnpb29 <- kon * circuit_plasma_indoxylsulfate_slab29 * circuit_plasma_albumin_slab29 - koffb * circuit_plasma_albumin_indoxylsulfate_slab29
    rxnpa30 <- kon * circuit_plasma_pcresylsulfate_slab30 * circuit_plasma_albumin_slab30 - koffa * circuit_plasma_albumin_pcresylsulfate_slab30
    rxnpb30 <- kon * circuit_plasma_indoxylsulfate_slab30 * circuit_plasma_albumin_slab30 - koffb * circuit_plasma_albumin_indoxylsulfate_slab30
    rxnpa31 <- kon * circuit_plasma_pcresylsulfate_slab31 * circuit_plasma_albumin_slab31 - koffa * circuit_plasma_albumin_pcresylsulfate_slab31
    rxnpb31 <- kon * circuit_plasma_indoxylsulfate_slab31 * circuit_plasma_albumin_slab31 - koffb * circuit_plasma_albumin_indoxylsulfate_slab31
    rxnpa32 <- kon * circuit_plasma_pcresylsulfate_slab32 * circuit_plasma_albumin_slab32 - koffa * circuit_plasma_albumin_pcresylsulfate_slab32
    rxnpb32 <- kon * circuit_plasma_indoxylsulfate_slab32 * circuit_plasma_albumin_slab32 - koffb * circuit_plasma_albumin_indoxylsulfate_slab32
    rxnpa33 <- kon * circuit_plasma_pcresylsulfate_slab33 * circuit_plasma_albumin_slab33 - koffa * circuit_plasma_albumin_pcresylsulfate_slab33
    rxnpb33 <- kon * circuit_plasma_indoxylsulfate_slab33 * circuit_plasma_albumin_slab33 - koffb * circuit_plasma_albumin_indoxylsulfate_slab33
    rxnpa34 <- kon * circuit_plasma_pcresylsulfate_slab34 * circuit_plasma_albumin_slab34 - koffa * circuit_plasma_albumin_pcresylsulfate_slab34
    rxnpb34 <- kon * circuit_plasma_indoxylsulfate_slab34 * circuit_plasma_albumin_slab34 - koffb * circuit_plasma_albumin_indoxylsulfate_slab34
    rxnpa35 <- kon * circuit_plasma_pcresylsulfate_slab35 * circuit_plasma_albumin_slab35 - koffa * circuit_plasma_albumin_pcresylsulfate_slab35
    rxnpb35 <- kon * circuit_plasma_indoxylsulfate_slab35 * circuit_plasma_albumin_slab35 - koffb * circuit_plasma_albumin_indoxylsulfate_slab35
    rxnpa36 <- kon * circuit_plasma_pcresylsulfate_slab36 * circuit_plasma_albumin_slab36 - koffa * circuit_plasma_albumin_pcresylsulfate_slab36
    rxnpb36 <- kon * circuit_plasma_indoxylsulfate_slab36 * circuit_plasma_albumin_slab36 - koffb * circuit_plasma_albumin_indoxylsulfate_slab36
    rxnpa37 <- kon * circuit_plasma_pcresylsulfate_slab37 * circuit_plasma_albumin_slab37 - koffa * circuit_plasma_albumin_pcresylsulfate_slab37
    rxnpb37 <- kon * circuit_plasma_indoxylsulfate_slab37 * circuit_plasma_albumin_slab37 - koffb * circuit_plasma_albumin_indoxylsulfate_slab37
    rxnpa38 <- kon * circuit_plasma_pcresylsulfate_slab38 * circuit_plasma_albumin_slab38 - koffa * circuit_plasma_albumin_pcresylsulfate_slab38
    rxnpb38 <- kon * circuit_plasma_indoxylsulfate_slab38 * circuit_plasma_albumin_slab38 - koffb * circuit_plasma_albumin_indoxylsulfate_slab38
    rxnpa39 <- kon * circuit_plasma_pcresylsulfate_slab39 * circuit_plasma_albumin_slab39 - koffa * circuit_plasma_albumin_pcresylsulfate_slab39
    rxnpb39 <- kon * circuit_plasma_indoxylsulfate_slab39 * circuit_plasma_albumin_slab39 - koffb * circuit_plasma_albumin_indoxylsulfate_slab39
    rxnpa40 <- kon * circuit_plasma_pcresylsulfate_slab40 * circuit_plasma_albumin_slab40 - koffa * circuit_plasma_albumin_pcresylsulfate_slab40
    rxnpb40 <- kon * circuit_plasma_indoxylsulfate_slab40 * circuit_plasma_albumin_slab40 - koffb * circuit_plasma_albumin_indoxylsulfate_slab40
    rxnda1 <- kon * circuit_dialysate_pcresylsulfate_slab1 * circuit_dialysate_albumin_slab1 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab1
    rxndb1 <- kon * circuit_dialysate_indoxylsulfate_slab1 * circuit_dialysate_albumin_slab1 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab1
    rxnda2 <- kon * circuit_dialysate_pcresylsulfate_slab2 * circuit_dialysate_albumin_slab2 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab2
    rxndb2 <- kon * circuit_dialysate_indoxylsulfate_slab2 * circuit_dialysate_albumin_slab2 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab2
    rxnda3 <- kon * circuit_dialysate_pcresylsulfate_slab3 * circuit_dialysate_albumin_slab3 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab3
    rxndb3 <- kon * circuit_dialysate_indoxylsulfate_slab3 * circuit_dialysate_albumin_slab3 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab3
    rxnda4 <- kon * circuit_dialysate_pcresylsulfate_slab4 * circuit_dialysate_albumin_slab4 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab4
    rxndb4 <- kon * circuit_dialysate_indoxylsulfate_slab4 * circuit_dialysate_albumin_slab4 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab4
    rxnda5 <- kon * circuit_dialysate_pcresylsulfate_slab5 * circuit_dialysate_albumin_slab5 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab5
    rxndb5 <- kon * circuit_dialysate_indoxylsulfate_slab5 * circuit_dialysate_albumin_slab5 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab5
    rxnda6 <- kon * circuit_dialysate_pcresylsulfate_slab6 * circuit_dialysate_albumin_slab6 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab6
    rxndb6 <- kon * circuit_dialysate_indoxylsulfate_slab6 * circuit_dialysate_albumin_slab6 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab6
    rxnda7 <- kon * circuit_dialysate_pcresylsulfate_slab7 * circuit_dialysate_albumin_slab7 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab7
    rxndb7 <- kon * circuit_dialysate_indoxylsulfate_slab7 * circuit_dialysate_albumin_slab7 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab7
    rxnda8 <- kon * circuit_dialysate_pcresylsulfate_slab8 * circuit_dialysate_albumin_slab8 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab8
    rxndb8 <- kon * circuit_dialysate_indoxylsulfate_slab8 * circuit_dialysate_albumin_slab8 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab8
    rxnda9 <- kon * circuit_dialysate_pcresylsulfate_slab9 * circuit_dialysate_albumin_slab9 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab9
    rxndb9 <- kon * circuit_dialysate_indoxylsulfate_slab9 * circuit_dialysate_albumin_slab9 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab9
    rxnda10 <- kon * circuit_dialysate_pcresylsulfate_slab10 * circuit_dialysate_albumin_slab10 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab10
    rxndb10 <- kon * circuit_dialysate_indoxylsulfate_slab10 * circuit_dialysate_albumin_slab10 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab10
    rxnda11 <- kon * circuit_dialysate_pcresylsulfate_slab11 * circuit_dialysate_albumin_slab11 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab11
    rxndb11 <- kon * circuit_dialysate_indoxylsulfate_slab11 * circuit_dialysate_albumin_slab11 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab11
    rxnda12 <- kon * circuit_dialysate_pcresylsulfate_slab12 * circuit_dialysate_albumin_slab12 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab12
    rxndb12 <- kon * circuit_dialysate_indoxylsulfate_slab12 * circuit_dialysate_albumin_slab12 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab12
    rxnda13 <- kon * circuit_dialysate_pcresylsulfate_slab13 * circuit_dialysate_albumin_slab13 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab13
    rxndb13 <- kon * circuit_dialysate_indoxylsulfate_slab13 * circuit_dialysate_albumin_slab13 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab13
    rxnda14 <- kon * circuit_dialysate_pcresylsulfate_slab14 * circuit_dialysate_albumin_slab14 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab14
    rxndb14 <- kon * circuit_dialysate_indoxylsulfate_slab14 * circuit_dialysate_albumin_slab14 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab14
    rxnda15 <- kon * circuit_dialysate_pcresylsulfate_slab15 * circuit_dialysate_albumin_slab15 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab15
    rxndb15 <- kon * circuit_dialysate_indoxylsulfate_slab15 * circuit_dialysate_albumin_slab15 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab15
    rxnda16 <- kon * circuit_dialysate_pcresylsulfate_slab16 * circuit_dialysate_albumin_slab16 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab16
    rxndb16 <- kon * circuit_dialysate_indoxylsulfate_slab16 * circuit_dialysate_albumin_slab16 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab16
    rxnda17 <- kon * circuit_dialysate_pcresylsulfate_slab17 * circuit_dialysate_albumin_slab17 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab17
    rxndb17 <- kon * circuit_dialysate_indoxylsulfate_slab17 * circuit_dialysate_albumin_slab17 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab17
    rxnda18 <- kon * circuit_dialysate_pcresylsulfate_slab18 * circuit_dialysate_albumin_slab18 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab18
    rxndb18 <- kon * circuit_dialysate_indoxylsulfate_slab18 * circuit_dialysate_albumin_slab18 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab18
    rxnda19 <- kon * circuit_dialysate_pcresylsulfate_slab19 * circuit_dialysate_albumin_slab19 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab19
    rxndb19 <- kon * circuit_dialysate_indoxylsulfate_slab19 * circuit_dialysate_albumin_slab19 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab19
    rxnda20 <- kon * circuit_dialysate_pcresylsulfate_slab20 * circuit_dialysate_albumin_slab20 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab20
    rxndb20 <- kon * circuit_dialysate_indoxylsulfate_slab20 * circuit_dialysate_albumin_slab20 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab20
    rxnda21 <- kon * circuit_dialysate_pcresylsulfate_slab21 * circuit_dialysate_albumin_slab21 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab21
    rxndb21 <- kon * circuit_dialysate_indoxylsulfate_slab21 * circuit_dialysate_albumin_slab21 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab21
    rxnda22 <- kon * circuit_dialysate_pcresylsulfate_slab22 * circuit_dialysate_albumin_slab22 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab22
    rxndb22 <- kon * circuit_dialysate_indoxylsulfate_slab22 * circuit_dialysate_albumin_slab22 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab22
    rxnda23 <- kon * circuit_dialysate_pcresylsulfate_slab23 * circuit_dialysate_albumin_slab23 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab23
    rxndb23 <- kon * circuit_dialysate_indoxylsulfate_slab23 * circuit_dialysate_albumin_slab23 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab23
    rxnda24 <- kon * circuit_dialysate_pcresylsulfate_slab24 * circuit_dialysate_albumin_slab24 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab24
    rxndb24 <- kon * circuit_dialysate_indoxylsulfate_slab24 * circuit_dialysate_albumin_slab24 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab24
    rxnda25 <- kon * circuit_dialysate_pcresylsulfate_slab25 * circuit_dialysate_albumin_slab25 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab25
    rxndb25 <- kon * circuit_dialysate_indoxylsulfate_slab25 * circuit_dialysate_albumin_slab25 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab25
    rxnda26 <- kon * circuit_dialysate_pcresylsulfate_slab26 * circuit_dialysate_albumin_slab26 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab26
    rxndb26 <- kon * circuit_dialysate_indoxylsulfate_slab26 * circuit_dialysate_albumin_slab26 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab26
    rxnda27 <- kon * circuit_dialysate_pcresylsulfate_slab27 * circuit_dialysate_albumin_slab27 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab27
    rxndb27 <- kon * circuit_dialysate_indoxylsulfate_slab27 * circuit_dialysate_albumin_slab27 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab27
    rxnda28 <- kon * circuit_dialysate_pcresylsulfate_slab28 * circuit_dialysate_albumin_slab28 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab28
    rxndb28 <- kon * circuit_dialysate_indoxylsulfate_slab28 * circuit_dialysate_albumin_slab28 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab28
    rxnda29 <- kon * circuit_dialysate_pcresylsulfate_slab29 * circuit_dialysate_albumin_slab29 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab29
    rxndb29 <- kon * circuit_dialysate_indoxylsulfate_slab29 * circuit_dialysate_albumin_slab29 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab29
    rxnda30 <- kon * circuit_dialysate_pcresylsulfate_slab30 * circuit_dialysate_albumin_slab30 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab30
    rxndb30 <- kon * circuit_dialysate_indoxylsulfate_slab30 * circuit_dialysate_albumin_slab30 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab30
    rxnda31 <- kon * circuit_dialysate_pcresylsulfate_slab31 * circuit_dialysate_albumin_slab31 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab31
    rxndb31 <- kon * circuit_dialysate_indoxylsulfate_slab31 * circuit_dialysate_albumin_slab31 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab31
    rxnda32 <- kon * circuit_dialysate_pcresylsulfate_slab32 * circuit_dialysate_albumin_slab32 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab32
    rxndb32 <- kon * circuit_dialysate_indoxylsulfate_slab32 * circuit_dialysate_albumin_slab32 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab32
    rxnda33 <- kon * circuit_dialysate_pcresylsulfate_slab33 * circuit_dialysate_albumin_slab33 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab33
    rxndb33 <- kon * circuit_dialysate_indoxylsulfate_slab33 * circuit_dialysate_albumin_slab33 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab33
    rxnda34 <- kon * circuit_dialysate_pcresylsulfate_slab34 * circuit_dialysate_albumin_slab34 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab34
    rxndb34 <- kon * circuit_dialysate_indoxylsulfate_slab34 * circuit_dialysate_albumin_slab34 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab34
    rxnda35 <- kon * circuit_dialysate_pcresylsulfate_slab35 * circuit_dialysate_albumin_slab35 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab35
    rxndb35 <- kon * circuit_dialysate_indoxylsulfate_slab35 * circuit_dialysate_albumin_slab35 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab35
    rxnda36 <- kon * circuit_dialysate_pcresylsulfate_slab36 * circuit_dialysate_albumin_slab36 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab36
    rxndb36 <- kon * circuit_dialysate_indoxylsulfate_slab36 * circuit_dialysate_albumin_slab36 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab36
    rxnda37 <- kon * circuit_dialysate_pcresylsulfate_slab37 * circuit_dialysate_albumin_slab37 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab37
    rxndb37 <- kon * circuit_dialysate_indoxylsulfate_slab37 * circuit_dialysate_albumin_slab37 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab37
    rxnda38 <- kon * circuit_dialysate_pcresylsulfate_slab38 * circuit_dialysate_albumin_slab38 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab38
    rxndb38 <- kon * circuit_dialysate_indoxylsulfate_slab38 * circuit_dialysate_albumin_slab38 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab38
    rxnda39 <- kon * circuit_dialysate_pcresylsulfate_slab39 * circuit_dialysate_albumin_slab39 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab39
    rxndb39 <- kon * circuit_dialysate_indoxylsulfate_slab39 * circuit_dialysate_albumin_slab39 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab39
    rxnda40 <- kon * circuit_dialysate_pcresylsulfate_slab40 * circuit_dialysate_albumin_slab40 - koffa * circuit_dialysate_albumin_pcresylsulfate_slab40
    rxndb40 <- kon * circuit_dialysate_indoxylsulfate_slab40 * circuit_dialysate_albumin_slab40 - koffb * circuit_dialysate_albumin_indoxylsulfate_slab40

    # Plasma channel, Equation 28 discretised upwind by finite volumes. Cell 1
    # draws its inlet from the plasma compartment (Equation 41).
    d/dt(circuit_plasma_pcresylsulfate_slab1) <- qpf0 * cpla - qpf1 * circuit_plasma_pcresylsulfate_slab1 - mtp * fluxa1 - rxnpa1
    d/dt(circuit_plasma_pcresylsulfate_slab2) <- qpf1 * circuit_plasma_pcresylsulfate_slab1 - qpf2 * circuit_plasma_pcresylsulfate_slab2 - mtp * fluxa2 - rxnpa2
    d/dt(circuit_plasma_pcresylsulfate_slab3) <- qpf2 * circuit_plasma_pcresylsulfate_slab2 - qpf3 * circuit_plasma_pcresylsulfate_slab3 - mtp * fluxa3 - rxnpa3
    d/dt(circuit_plasma_pcresylsulfate_slab4) <- qpf3 * circuit_plasma_pcresylsulfate_slab3 - qpf4 * circuit_plasma_pcresylsulfate_slab4 - mtp * fluxa4 - rxnpa4
    d/dt(circuit_plasma_pcresylsulfate_slab5) <- qpf4 * circuit_plasma_pcresylsulfate_slab4 - qpf5 * circuit_plasma_pcresylsulfate_slab5 - mtp * fluxa5 - rxnpa5
    d/dt(circuit_plasma_pcresylsulfate_slab6) <- qpf5 * circuit_plasma_pcresylsulfate_slab5 - qpf6 * circuit_plasma_pcresylsulfate_slab6 - mtp * fluxa6 - rxnpa6
    d/dt(circuit_plasma_pcresylsulfate_slab7) <- qpf6 * circuit_plasma_pcresylsulfate_slab6 - qpf7 * circuit_plasma_pcresylsulfate_slab7 - mtp * fluxa7 - rxnpa7
    d/dt(circuit_plasma_pcresylsulfate_slab8) <- qpf7 * circuit_plasma_pcresylsulfate_slab7 - qpf8 * circuit_plasma_pcresylsulfate_slab8 - mtp * fluxa8 - rxnpa8
    d/dt(circuit_plasma_pcresylsulfate_slab9) <- qpf8 * circuit_plasma_pcresylsulfate_slab8 - qpf9 * circuit_plasma_pcresylsulfate_slab9 - mtp * fluxa9 - rxnpa9
    d/dt(circuit_plasma_pcresylsulfate_slab10) <- qpf9 * circuit_plasma_pcresylsulfate_slab9 - qpf10 * circuit_plasma_pcresylsulfate_slab10 - mtp * fluxa10 - rxnpa10
    d/dt(circuit_plasma_pcresylsulfate_slab11) <- qpf10 * circuit_plasma_pcresylsulfate_slab10 - qpf11 * circuit_plasma_pcresylsulfate_slab11 - mtp * fluxa11 - rxnpa11
    d/dt(circuit_plasma_pcresylsulfate_slab12) <- qpf11 * circuit_plasma_pcresylsulfate_slab11 - qpf12 * circuit_plasma_pcresylsulfate_slab12 - mtp * fluxa12 - rxnpa12
    d/dt(circuit_plasma_pcresylsulfate_slab13) <- qpf12 * circuit_plasma_pcresylsulfate_slab12 - qpf13 * circuit_plasma_pcresylsulfate_slab13 - mtp * fluxa13 - rxnpa13
    d/dt(circuit_plasma_pcresylsulfate_slab14) <- qpf13 * circuit_plasma_pcresylsulfate_slab13 - qpf14 * circuit_plasma_pcresylsulfate_slab14 - mtp * fluxa14 - rxnpa14
    d/dt(circuit_plasma_pcresylsulfate_slab15) <- qpf14 * circuit_plasma_pcresylsulfate_slab14 - qpf15 * circuit_plasma_pcresylsulfate_slab15 - mtp * fluxa15 - rxnpa15
    d/dt(circuit_plasma_pcresylsulfate_slab16) <- qpf15 * circuit_plasma_pcresylsulfate_slab15 - qpf16 * circuit_plasma_pcresylsulfate_slab16 - mtp * fluxa16 - rxnpa16
    d/dt(circuit_plasma_pcresylsulfate_slab17) <- qpf16 * circuit_plasma_pcresylsulfate_slab16 - qpf17 * circuit_plasma_pcresylsulfate_slab17 - mtp * fluxa17 - rxnpa17
    d/dt(circuit_plasma_pcresylsulfate_slab18) <- qpf17 * circuit_plasma_pcresylsulfate_slab17 - qpf18 * circuit_plasma_pcresylsulfate_slab18 - mtp * fluxa18 - rxnpa18
    d/dt(circuit_plasma_pcresylsulfate_slab19) <- qpf18 * circuit_plasma_pcresylsulfate_slab18 - qpf19 * circuit_plasma_pcresylsulfate_slab19 - mtp * fluxa19 - rxnpa19
    d/dt(circuit_plasma_pcresylsulfate_slab20) <- qpf19 * circuit_plasma_pcresylsulfate_slab19 - qpf20 * circuit_plasma_pcresylsulfate_slab20 - mtp * fluxa20 - rxnpa20
    d/dt(circuit_plasma_pcresylsulfate_slab21) <- qpf20 * circuit_plasma_pcresylsulfate_slab20 - qpf21 * circuit_plasma_pcresylsulfate_slab21 - mtp * fluxa21 - rxnpa21
    d/dt(circuit_plasma_pcresylsulfate_slab22) <- qpf21 * circuit_plasma_pcresylsulfate_slab21 - qpf22 * circuit_plasma_pcresylsulfate_slab22 - mtp * fluxa22 - rxnpa22
    d/dt(circuit_plasma_pcresylsulfate_slab23) <- qpf22 * circuit_plasma_pcresylsulfate_slab22 - qpf23 * circuit_plasma_pcresylsulfate_slab23 - mtp * fluxa23 - rxnpa23
    d/dt(circuit_plasma_pcresylsulfate_slab24) <- qpf23 * circuit_plasma_pcresylsulfate_slab23 - qpf24 * circuit_plasma_pcresylsulfate_slab24 - mtp * fluxa24 - rxnpa24
    d/dt(circuit_plasma_pcresylsulfate_slab25) <- qpf24 * circuit_plasma_pcresylsulfate_slab24 - qpf25 * circuit_plasma_pcresylsulfate_slab25 - mtp * fluxa25 - rxnpa25
    d/dt(circuit_plasma_pcresylsulfate_slab26) <- qpf25 * circuit_plasma_pcresylsulfate_slab25 - qpf26 * circuit_plasma_pcresylsulfate_slab26 - mtp * fluxa26 - rxnpa26
    d/dt(circuit_plasma_pcresylsulfate_slab27) <- qpf26 * circuit_plasma_pcresylsulfate_slab26 - qpf27 * circuit_plasma_pcresylsulfate_slab27 - mtp * fluxa27 - rxnpa27
    d/dt(circuit_plasma_pcresylsulfate_slab28) <- qpf27 * circuit_plasma_pcresylsulfate_slab27 - qpf28 * circuit_plasma_pcresylsulfate_slab28 - mtp * fluxa28 - rxnpa28
    d/dt(circuit_plasma_pcresylsulfate_slab29) <- qpf28 * circuit_plasma_pcresylsulfate_slab28 - qpf29 * circuit_plasma_pcresylsulfate_slab29 - mtp * fluxa29 - rxnpa29
    d/dt(circuit_plasma_pcresylsulfate_slab30) <- qpf29 * circuit_plasma_pcresylsulfate_slab29 - qpf30 * circuit_plasma_pcresylsulfate_slab30 - mtp * fluxa30 - rxnpa30
    d/dt(circuit_plasma_pcresylsulfate_slab31) <- qpf30 * circuit_plasma_pcresylsulfate_slab30 - qpf31 * circuit_plasma_pcresylsulfate_slab31 - mtp * fluxa31 - rxnpa31
    d/dt(circuit_plasma_pcresylsulfate_slab32) <- qpf31 * circuit_plasma_pcresylsulfate_slab31 - qpf32 * circuit_plasma_pcresylsulfate_slab32 - mtp * fluxa32 - rxnpa32
    d/dt(circuit_plasma_pcresylsulfate_slab33) <- qpf32 * circuit_plasma_pcresylsulfate_slab32 - qpf33 * circuit_plasma_pcresylsulfate_slab33 - mtp * fluxa33 - rxnpa33
    d/dt(circuit_plasma_pcresylsulfate_slab34) <- qpf33 * circuit_plasma_pcresylsulfate_slab33 - qpf34 * circuit_plasma_pcresylsulfate_slab34 - mtp * fluxa34 - rxnpa34
    d/dt(circuit_plasma_pcresylsulfate_slab35) <- qpf34 * circuit_plasma_pcresylsulfate_slab34 - qpf35 * circuit_plasma_pcresylsulfate_slab35 - mtp * fluxa35 - rxnpa35
    d/dt(circuit_plasma_pcresylsulfate_slab36) <- qpf35 * circuit_plasma_pcresylsulfate_slab35 - qpf36 * circuit_plasma_pcresylsulfate_slab36 - mtp * fluxa36 - rxnpa36
    d/dt(circuit_plasma_pcresylsulfate_slab37) <- qpf36 * circuit_plasma_pcresylsulfate_slab36 - qpf37 * circuit_plasma_pcresylsulfate_slab37 - mtp * fluxa37 - rxnpa37
    d/dt(circuit_plasma_pcresylsulfate_slab38) <- qpf37 * circuit_plasma_pcresylsulfate_slab37 - qpf38 * circuit_plasma_pcresylsulfate_slab38 - mtp * fluxa38 - rxnpa38
    d/dt(circuit_plasma_pcresylsulfate_slab39) <- qpf38 * circuit_plasma_pcresylsulfate_slab38 - qpf39 * circuit_plasma_pcresylsulfate_slab39 - mtp * fluxa39 - rxnpa39
    d/dt(circuit_plasma_pcresylsulfate_slab40) <- qpf39 * circuit_plasma_pcresylsulfate_slab39 - qpf40 * circuit_plasma_pcresylsulfate_slab40 - mtp * fluxa40 - rxnpa40
    d/dt(circuit_plasma_indoxylsulfate_slab1) <- qpf0 * cplb - qpf1 * circuit_plasma_indoxylsulfate_slab1 - mtp * fluxb1 - rxnpb1
    d/dt(circuit_plasma_indoxylsulfate_slab2) <- qpf1 * circuit_plasma_indoxylsulfate_slab1 - qpf2 * circuit_plasma_indoxylsulfate_slab2 - mtp * fluxb2 - rxnpb2
    d/dt(circuit_plasma_indoxylsulfate_slab3) <- qpf2 * circuit_plasma_indoxylsulfate_slab2 - qpf3 * circuit_plasma_indoxylsulfate_slab3 - mtp * fluxb3 - rxnpb3
    d/dt(circuit_plasma_indoxylsulfate_slab4) <- qpf3 * circuit_plasma_indoxylsulfate_slab3 - qpf4 * circuit_plasma_indoxylsulfate_slab4 - mtp * fluxb4 - rxnpb4
    d/dt(circuit_plasma_indoxylsulfate_slab5) <- qpf4 * circuit_plasma_indoxylsulfate_slab4 - qpf5 * circuit_plasma_indoxylsulfate_slab5 - mtp * fluxb5 - rxnpb5
    d/dt(circuit_plasma_indoxylsulfate_slab6) <- qpf5 * circuit_plasma_indoxylsulfate_slab5 - qpf6 * circuit_plasma_indoxylsulfate_slab6 - mtp * fluxb6 - rxnpb6
    d/dt(circuit_plasma_indoxylsulfate_slab7) <- qpf6 * circuit_plasma_indoxylsulfate_slab6 - qpf7 * circuit_plasma_indoxylsulfate_slab7 - mtp * fluxb7 - rxnpb7
    d/dt(circuit_plasma_indoxylsulfate_slab8) <- qpf7 * circuit_plasma_indoxylsulfate_slab7 - qpf8 * circuit_plasma_indoxylsulfate_slab8 - mtp * fluxb8 - rxnpb8
    d/dt(circuit_plasma_indoxylsulfate_slab9) <- qpf8 * circuit_plasma_indoxylsulfate_slab8 - qpf9 * circuit_plasma_indoxylsulfate_slab9 - mtp * fluxb9 - rxnpb9
    d/dt(circuit_plasma_indoxylsulfate_slab10) <- qpf9 * circuit_plasma_indoxylsulfate_slab9 - qpf10 * circuit_plasma_indoxylsulfate_slab10 - mtp * fluxb10 - rxnpb10
    d/dt(circuit_plasma_indoxylsulfate_slab11) <- qpf10 * circuit_plasma_indoxylsulfate_slab10 - qpf11 * circuit_plasma_indoxylsulfate_slab11 - mtp * fluxb11 - rxnpb11
    d/dt(circuit_plasma_indoxylsulfate_slab12) <- qpf11 * circuit_plasma_indoxylsulfate_slab11 - qpf12 * circuit_plasma_indoxylsulfate_slab12 - mtp * fluxb12 - rxnpb12
    d/dt(circuit_plasma_indoxylsulfate_slab13) <- qpf12 * circuit_plasma_indoxylsulfate_slab12 - qpf13 * circuit_plasma_indoxylsulfate_slab13 - mtp * fluxb13 - rxnpb13
    d/dt(circuit_plasma_indoxylsulfate_slab14) <- qpf13 * circuit_plasma_indoxylsulfate_slab13 - qpf14 * circuit_plasma_indoxylsulfate_slab14 - mtp * fluxb14 - rxnpb14
    d/dt(circuit_plasma_indoxylsulfate_slab15) <- qpf14 * circuit_plasma_indoxylsulfate_slab14 - qpf15 * circuit_plasma_indoxylsulfate_slab15 - mtp * fluxb15 - rxnpb15
    d/dt(circuit_plasma_indoxylsulfate_slab16) <- qpf15 * circuit_plasma_indoxylsulfate_slab15 - qpf16 * circuit_plasma_indoxylsulfate_slab16 - mtp * fluxb16 - rxnpb16
    d/dt(circuit_plasma_indoxylsulfate_slab17) <- qpf16 * circuit_plasma_indoxylsulfate_slab16 - qpf17 * circuit_plasma_indoxylsulfate_slab17 - mtp * fluxb17 - rxnpb17
    d/dt(circuit_plasma_indoxylsulfate_slab18) <- qpf17 * circuit_plasma_indoxylsulfate_slab17 - qpf18 * circuit_plasma_indoxylsulfate_slab18 - mtp * fluxb18 - rxnpb18
    d/dt(circuit_plasma_indoxylsulfate_slab19) <- qpf18 * circuit_plasma_indoxylsulfate_slab18 - qpf19 * circuit_plasma_indoxylsulfate_slab19 - mtp * fluxb19 - rxnpb19
    d/dt(circuit_plasma_indoxylsulfate_slab20) <- qpf19 * circuit_plasma_indoxylsulfate_slab19 - qpf20 * circuit_plasma_indoxylsulfate_slab20 - mtp * fluxb20 - rxnpb20
    d/dt(circuit_plasma_indoxylsulfate_slab21) <- qpf20 * circuit_plasma_indoxylsulfate_slab20 - qpf21 * circuit_plasma_indoxylsulfate_slab21 - mtp * fluxb21 - rxnpb21
    d/dt(circuit_plasma_indoxylsulfate_slab22) <- qpf21 * circuit_plasma_indoxylsulfate_slab21 - qpf22 * circuit_plasma_indoxylsulfate_slab22 - mtp * fluxb22 - rxnpb22
    d/dt(circuit_plasma_indoxylsulfate_slab23) <- qpf22 * circuit_plasma_indoxylsulfate_slab22 - qpf23 * circuit_plasma_indoxylsulfate_slab23 - mtp * fluxb23 - rxnpb23
    d/dt(circuit_plasma_indoxylsulfate_slab24) <- qpf23 * circuit_plasma_indoxylsulfate_slab23 - qpf24 * circuit_plasma_indoxylsulfate_slab24 - mtp * fluxb24 - rxnpb24
    d/dt(circuit_plasma_indoxylsulfate_slab25) <- qpf24 * circuit_plasma_indoxylsulfate_slab24 - qpf25 * circuit_plasma_indoxylsulfate_slab25 - mtp * fluxb25 - rxnpb25
    d/dt(circuit_plasma_indoxylsulfate_slab26) <- qpf25 * circuit_plasma_indoxylsulfate_slab25 - qpf26 * circuit_plasma_indoxylsulfate_slab26 - mtp * fluxb26 - rxnpb26
    d/dt(circuit_plasma_indoxylsulfate_slab27) <- qpf26 * circuit_plasma_indoxylsulfate_slab26 - qpf27 * circuit_plasma_indoxylsulfate_slab27 - mtp * fluxb27 - rxnpb27
    d/dt(circuit_plasma_indoxylsulfate_slab28) <- qpf27 * circuit_plasma_indoxylsulfate_slab27 - qpf28 * circuit_plasma_indoxylsulfate_slab28 - mtp * fluxb28 - rxnpb28
    d/dt(circuit_plasma_indoxylsulfate_slab29) <- qpf28 * circuit_plasma_indoxylsulfate_slab28 - qpf29 * circuit_plasma_indoxylsulfate_slab29 - mtp * fluxb29 - rxnpb29
    d/dt(circuit_plasma_indoxylsulfate_slab30) <- qpf29 * circuit_plasma_indoxylsulfate_slab29 - qpf30 * circuit_plasma_indoxylsulfate_slab30 - mtp * fluxb30 - rxnpb30
    d/dt(circuit_plasma_indoxylsulfate_slab31) <- qpf30 * circuit_plasma_indoxylsulfate_slab30 - qpf31 * circuit_plasma_indoxylsulfate_slab31 - mtp * fluxb31 - rxnpb31
    d/dt(circuit_plasma_indoxylsulfate_slab32) <- qpf31 * circuit_plasma_indoxylsulfate_slab31 - qpf32 * circuit_plasma_indoxylsulfate_slab32 - mtp * fluxb32 - rxnpb32
    d/dt(circuit_plasma_indoxylsulfate_slab33) <- qpf32 * circuit_plasma_indoxylsulfate_slab32 - qpf33 * circuit_plasma_indoxylsulfate_slab33 - mtp * fluxb33 - rxnpb33
    d/dt(circuit_plasma_indoxylsulfate_slab34) <- qpf33 * circuit_plasma_indoxylsulfate_slab33 - qpf34 * circuit_plasma_indoxylsulfate_slab34 - mtp * fluxb34 - rxnpb34
    d/dt(circuit_plasma_indoxylsulfate_slab35) <- qpf34 * circuit_plasma_indoxylsulfate_slab34 - qpf35 * circuit_plasma_indoxylsulfate_slab35 - mtp * fluxb35 - rxnpb35
    d/dt(circuit_plasma_indoxylsulfate_slab36) <- qpf35 * circuit_plasma_indoxylsulfate_slab35 - qpf36 * circuit_plasma_indoxylsulfate_slab36 - mtp * fluxb36 - rxnpb36
    d/dt(circuit_plasma_indoxylsulfate_slab37) <- qpf36 * circuit_plasma_indoxylsulfate_slab36 - qpf37 * circuit_plasma_indoxylsulfate_slab37 - mtp * fluxb37 - rxnpb37
    d/dt(circuit_plasma_indoxylsulfate_slab38) <- qpf37 * circuit_plasma_indoxylsulfate_slab37 - qpf38 * circuit_plasma_indoxylsulfate_slab38 - mtp * fluxb38 - rxnpb38
    d/dt(circuit_plasma_indoxylsulfate_slab39) <- qpf38 * circuit_plasma_indoxylsulfate_slab38 - qpf39 * circuit_plasma_indoxylsulfate_slab39 - mtp * fluxb39 - rxnpb39
    d/dt(circuit_plasma_indoxylsulfate_slab40) <- qpf39 * circuit_plasma_indoxylsulfate_slab39 - qpf40 * circuit_plasma_indoxylsulfate_slab40 - mtp * fluxb40 - rxnpb40
    d/dt(circuit_plasma_albumin_slab1) <- qpf0 * cplp - qpf1 * circuit_plasma_albumin_slab1 - rxnpa1 - rxnpb1
    d/dt(circuit_plasma_albumin_slab2) <- qpf1 * circuit_plasma_albumin_slab1 - qpf2 * circuit_plasma_albumin_slab2 - rxnpa2 - rxnpb2
    d/dt(circuit_plasma_albumin_slab3) <- qpf2 * circuit_plasma_albumin_slab2 - qpf3 * circuit_plasma_albumin_slab3 - rxnpa3 - rxnpb3
    d/dt(circuit_plasma_albumin_slab4) <- qpf3 * circuit_plasma_albumin_slab3 - qpf4 * circuit_plasma_albumin_slab4 - rxnpa4 - rxnpb4
    d/dt(circuit_plasma_albumin_slab5) <- qpf4 * circuit_plasma_albumin_slab4 - qpf5 * circuit_plasma_albumin_slab5 - rxnpa5 - rxnpb5
    d/dt(circuit_plasma_albumin_slab6) <- qpf5 * circuit_plasma_albumin_slab5 - qpf6 * circuit_plasma_albumin_slab6 - rxnpa6 - rxnpb6
    d/dt(circuit_plasma_albumin_slab7) <- qpf6 * circuit_plasma_albumin_slab6 - qpf7 * circuit_plasma_albumin_slab7 - rxnpa7 - rxnpb7
    d/dt(circuit_plasma_albumin_slab8) <- qpf7 * circuit_plasma_albumin_slab7 - qpf8 * circuit_plasma_albumin_slab8 - rxnpa8 - rxnpb8
    d/dt(circuit_plasma_albumin_slab9) <- qpf8 * circuit_plasma_albumin_slab8 - qpf9 * circuit_plasma_albumin_slab9 - rxnpa9 - rxnpb9
    d/dt(circuit_plasma_albumin_slab10) <- qpf9 * circuit_plasma_albumin_slab9 - qpf10 * circuit_plasma_albumin_slab10 - rxnpa10 - rxnpb10
    d/dt(circuit_plasma_albumin_slab11) <- qpf10 * circuit_plasma_albumin_slab10 - qpf11 * circuit_plasma_albumin_slab11 - rxnpa11 - rxnpb11
    d/dt(circuit_plasma_albumin_slab12) <- qpf11 * circuit_plasma_albumin_slab11 - qpf12 * circuit_plasma_albumin_slab12 - rxnpa12 - rxnpb12
    d/dt(circuit_plasma_albumin_slab13) <- qpf12 * circuit_plasma_albumin_slab12 - qpf13 * circuit_plasma_albumin_slab13 - rxnpa13 - rxnpb13
    d/dt(circuit_plasma_albumin_slab14) <- qpf13 * circuit_plasma_albumin_slab13 - qpf14 * circuit_plasma_albumin_slab14 - rxnpa14 - rxnpb14
    d/dt(circuit_plasma_albumin_slab15) <- qpf14 * circuit_plasma_albumin_slab14 - qpf15 * circuit_plasma_albumin_slab15 - rxnpa15 - rxnpb15
    d/dt(circuit_plasma_albumin_slab16) <- qpf15 * circuit_plasma_albumin_slab15 - qpf16 * circuit_plasma_albumin_slab16 - rxnpa16 - rxnpb16
    d/dt(circuit_plasma_albumin_slab17) <- qpf16 * circuit_plasma_albumin_slab16 - qpf17 * circuit_plasma_albumin_slab17 - rxnpa17 - rxnpb17
    d/dt(circuit_plasma_albumin_slab18) <- qpf17 * circuit_plasma_albumin_slab17 - qpf18 * circuit_plasma_albumin_slab18 - rxnpa18 - rxnpb18
    d/dt(circuit_plasma_albumin_slab19) <- qpf18 * circuit_plasma_albumin_slab18 - qpf19 * circuit_plasma_albumin_slab19 - rxnpa19 - rxnpb19
    d/dt(circuit_plasma_albumin_slab20) <- qpf19 * circuit_plasma_albumin_slab19 - qpf20 * circuit_plasma_albumin_slab20 - rxnpa20 - rxnpb20
    d/dt(circuit_plasma_albumin_slab21) <- qpf20 * circuit_plasma_albumin_slab20 - qpf21 * circuit_plasma_albumin_slab21 - rxnpa21 - rxnpb21
    d/dt(circuit_plasma_albumin_slab22) <- qpf21 * circuit_plasma_albumin_slab21 - qpf22 * circuit_plasma_albumin_slab22 - rxnpa22 - rxnpb22
    d/dt(circuit_plasma_albumin_slab23) <- qpf22 * circuit_plasma_albumin_slab22 - qpf23 * circuit_plasma_albumin_slab23 - rxnpa23 - rxnpb23
    d/dt(circuit_plasma_albumin_slab24) <- qpf23 * circuit_plasma_albumin_slab23 - qpf24 * circuit_plasma_albumin_slab24 - rxnpa24 - rxnpb24
    d/dt(circuit_plasma_albumin_slab25) <- qpf24 * circuit_plasma_albumin_slab24 - qpf25 * circuit_plasma_albumin_slab25 - rxnpa25 - rxnpb25
    d/dt(circuit_plasma_albumin_slab26) <- qpf25 * circuit_plasma_albumin_slab25 - qpf26 * circuit_plasma_albumin_slab26 - rxnpa26 - rxnpb26
    d/dt(circuit_plasma_albumin_slab27) <- qpf26 * circuit_plasma_albumin_slab26 - qpf27 * circuit_plasma_albumin_slab27 - rxnpa27 - rxnpb27
    d/dt(circuit_plasma_albumin_slab28) <- qpf27 * circuit_plasma_albumin_slab27 - qpf28 * circuit_plasma_albumin_slab28 - rxnpa28 - rxnpb28
    d/dt(circuit_plasma_albumin_slab29) <- qpf28 * circuit_plasma_albumin_slab28 - qpf29 * circuit_plasma_albumin_slab29 - rxnpa29 - rxnpb29
    d/dt(circuit_plasma_albumin_slab30) <- qpf29 * circuit_plasma_albumin_slab29 - qpf30 * circuit_plasma_albumin_slab30 - rxnpa30 - rxnpb30
    d/dt(circuit_plasma_albumin_slab31) <- qpf30 * circuit_plasma_albumin_slab30 - qpf31 * circuit_plasma_albumin_slab31 - rxnpa31 - rxnpb31
    d/dt(circuit_plasma_albumin_slab32) <- qpf31 * circuit_plasma_albumin_slab31 - qpf32 * circuit_plasma_albumin_slab32 - rxnpa32 - rxnpb32
    d/dt(circuit_plasma_albumin_slab33) <- qpf32 * circuit_plasma_albumin_slab32 - qpf33 * circuit_plasma_albumin_slab33 - rxnpa33 - rxnpb33
    d/dt(circuit_plasma_albumin_slab34) <- qpf33 * circuit_plasma_albumin_slab33 - qpf34 * circuit_plasma_albumin_slab34 - rxnpa34 - rxnpb34
    d/dt(circuit_plasma_albumin_slab35) <- qpf34 * circuit_plasma_albumin_slab34 - qpf35 * circuit_plasma_albumin_slab35 - rxnpa35 - rxnpb35
    d/dt(circuit_plasma_albumin_slab36) <- qpf35 * circuit_plasma_albumin_slab35 - qpf36 * circuit_plasma_albumin_slab36 - rxnpa36 - rxnpb36
    d/dt(circuit_plasma_albumin_slab37) <- qpf36 * circuit_plasma_albumin_slab36 - qpf37 * circuit_plasma_albumin_slab37 - rxnpa37 - rxnpb37
    d/dt(circuit_plasma_albumin_slab38) <- qpf37 * circuit_plasma_albumin_slab37 - qpf38 * circuit_plasma_albumin_slab38 - rxnpa38 - rxnpb38
    d/dt(circuit_plasma_albumin_slab39) <- qpf38 * circuit_plasma_albumin_slab38 - qpf39 * circuit_plasma_albumin_slab39 - rxnpa39 - rxnpb39
    d/dt(circuit_plasma_albumin_slab40) <- qpf39 * circuit_plasma_albumin_slab39 - qpf40 * circuit_plasma_albumin_slab40 - rxnpa40 - rxnpb40
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab1) <- qpf0 * cplpa - qpf1 * circuit_plasma_albumin_pcresylsulfate_slab1 + rxnpa1
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab2) <- qpf1 * circuit_plasma_albumin_pcresylsulfate_slab1 - qpf2 * circuit_plasma_albumin_pcresylsulfate_slab2 + rxnpa2
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab3) <- qpf2 * circuit_plasma_albumin_pcresylsulfate_slab2 - qpf3 * circuit_plasma_albumin_pcresylsulfate_slab3 + rxnpa3
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab4) <- qpf3 * circuit_plasma_albumin_pcresylsulfate_slab3 - qpf4 * circuit_plasma_albumin_pcresylsulfate_slab4 + rxnpa4
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab5) <- qpf4 * circuit_plasma_albumin_pcresylsulfate_slab4 - qpf5 * circuit_plasma_albumin_pcresylsulfate_slab5 + rxnpa5
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab6) <- qpf5 * circuit_plasma_albumin_pcresylsulfate_slab5 - qpf6 * circuit_plasma_albumin_pcresylsulfate_slab6 + rxnpa6
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab7) <- qpf6 * circuit_plasma_albumin_pcresylsulfate_slab6 - qpf7 * circuit_plasma_albumin_pcresylsulfate_slab7 + rxnpa7
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab8) <- qpf7 * circuit_plasma_albumin_pcresylsulfate_slab7 - qpf8 * circuit_plasma_albumin_pcresylsulfate_slab8 + rxnpa8
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab9) <- qpf8 * circuit_plasma_albumin_pcresylsulfate_slab8 - qpf9 * circuit_plasma_albumin_pcresylsulfate_slab9 + rxnpa9
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab10) <- qpf9 * circuit_plasma_albumin_pcresylsulfate_slab9 - qpf10 * circuit_plasma_albumin_pcresylsulfate_slab10 + rxnpa10
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab11) <- qpf10 * circuit_plasma_albumin_pcresylsulfate_slab10 - qpf11 * circuit_plasma_albumin_pcresylsulfate_slab11 + rxnpa11
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab12) <- qpf11 * circuit_plasma_albumin_pcresylsulfate_slab11 - qpf12 * circuit_plasma_albumin_pcresylsulfate_slab12 + rxnpa12
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab13) <- qpf12 * circuit_plasma_albumin_pcresylsulfate_slab12 - qpf13 * circuit_plasma_albumin_pcresylsulfate_slab13 + rxnpa13
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab14) <- qpf13 * circuit_plasma_albumin_pcresylsulfate_slab13 - qpf14 * circuit_plasma_albumin_pcresylsulfate_slab14 + rxnpa14
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab15) <- qpf14 * circuit_plasma_albumin_pcresylsulfate_slab14 - qpf15 * circuit_plasma_albumin_pcresylsulfate_slab15 + rxnpa15
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab16) <- qpf15 * circuit_plasma_albumin_pcresylsulfate_slab15 - qpf16 * circuit_plasma_albumin_pcresylsulfate_slab16 + rxnpa16
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab17) <- qpf16 * circuit_plasma_albumin_pcresylsulfate_slab16 - qpf17 * circuit_plasma_albumin_pcresylsulfate_slab17 + rxnpa17
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab18) <- qpf17 * circuit_plasma_albumin_pcresylsulfate_slab17 - qpf18 * circuit_plasma_albumin_pcresylsulfate_slab18 + rxnpa18
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab19) <- qpf18 * circuit_plasma_albumin_pcresylsulfate_slab18 - qpf19 * circuit_plasma_albumin_pcresylsulfate_slab19 + rxnpa19
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab20) <- qpf19 * circuit_plasma_albumin_pcresylsulfate_slab19 - qpf20 * circuit_plasma_albumin_pcresylsulfate_slab20 + rxnpa20
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab21) <- qpf20 * circuit_plasma_albumin_pcresylsulfate_slab20 - qpf21 * circuit_plasma_albumin_pcresylsulfate_slab21 + rxnpa21
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab22) <- qpf21 * circuit_plasma_albumin_pcresylsulfate_slab21 - qpf22 * circuit_plasma_albumin_pcresylsulfate_slab22 + rxnpa22
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab23) <- qpf22 * circuit_plasma_albumin_pcresylsulfate_slab22 - qpf23 * circuit_plasma_albumin_pcresylsulfate_slab23 + rxnpa23
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab24) <- qpf23 * circuit_plasma_albumin_pcresylsulfate_slab23 - qpf24 * circuit_plasma_albumin_pcresylsulfate_slab24 + rxnpa24
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab25) <- qpf24 * circuit_plasma_albumin_pcresylsulfate_slab24 - qpf25 * circuit_plasma_albumin_pcresylsulfate_slab25 + rxnpa25
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab26) <- qpf25 * circuit_plasma_albumin_pcresylsulfate_slab25 - qpf26 * circuit_plasma_albumin_pcresylsulfate_slab26 + rxnpa26
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab27) <- qpf26 * circuit_plasma_albumin_pcresylsulfate_slab26 - qpf27 * circuit_plasma_albumin_pcresylsulfate_slab27 + rxnpa27
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab28) <- qpf27 * circuit_plasma_albumin_pcresylsulfate_slab27 - qpf28 * circuit_plasma_albumin_pcresylsulfate_slab28 + rxnpa28
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab29) <- qpf28 * circuit_plasma_albumin_pcresylsulfate_slab28 - qpf29 * circuit_plasma_albumin_pcresylsulfate_slab29 + rxnpa29
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab30) <- qpf29 * circuit_plasma_albumin_pcresylsulfate_slab29 - qpf30 * circuit_plasma_albumin_pcresylsulfate_slab30 + rxnpa30
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab31) <- qpf30 * circuit_plasma_albumin_pcresylsulfate_slab30 - qpf31 * circuit_plasma_albumin_pcresylsulfate_slab31 + rxnpa31
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab32) <- qpf31 * circuit_plasma_albumin_pcresylsulfate_slab31 - qpf32 * circuit_plasma_albumin_pcresylsulfate_slab32 + rxnpa32
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab33) <- qpf32 * circuit_plasma_albumin_pcresylsulfate_slab32 - qpf33 * circuit_plasma_albumin_pcresylsulfate_slab33 + rxnpa33
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab34) <- qpf33 * circuit_plasma_albumin_pcresylsulfate_slab33 - qpf34 * circuit_plasma_albumin_pcresylsulfate_slab34 + rxnpa34
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab35) <- qpf34 * circuit_plasma_albumin_pcresylsulfate_slab34 - qpf35 * circuit_plasma_albumin_pcresylsulfate_slab35 + rxnpa35
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab36) <- qpf35 * circuit_plasma_albumin_pcresylsulfate_slab35 - qpf36 * circuit_plasma_albumin_pcresylsulfate_slab36 + rxnpa36
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab37) <- qpf36 * circuit_plasma_albumin_pcresylsulfate_slab36 - qpf37 * circuit_plasma_albumin_pcresylsulfate_slab37 + rxnpa37
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab38) <- qpf37 * circuit_plasma_albumin_pcresylsulfate_slab37 - qpf38 * circuit_plasma_albumin_pcresylsulfate_slab38 + rxnpa38
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab39) <- qpf38 * circuit_plasma_albumin_pcresylsulfate_slab38 - qpf39 * circuit_plasma_albumin_pcresylsulfate_slab39 + rxnpa39
    d/dt(circuit_plasma_albumin_pcresylsulfate_slab40) <- qpf39 * circuit_plasma_albumin_pcresylsulfate_slab39 - qpf40 * circuit_plasma_albumin_pcresylsulfate_slab40 + rxnpa40
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab1) <- qpf0 * cplpb - qpf1 * circuit_plasma_albumin_indoxylsulfate_slab1 + rxnpb1
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab2) <- qpf1 * circuit_plasma_albumin_indoxylsulfate_slab1 - qpf2 * circuit_plasma_albumin_indoxylsulfate_slab2 + rxnpb2
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab3) <- qpf2 * circuit_plasma_albumin_indoxylsulfate_slab2 - qpf3 * circuit_plasma_albumin_indoxylsulfate_slab3 + rxnpb3
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab4) <- qpf3 * circuit_plasma_albumin_indoxylsulfate_slab3 - qpf4 * circuit_plasma_albumin_indoxylsulfate_slab4 + rxnpb4
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab5) <- qpf4 * circuit_plasma_albumin_indoxylsulfate_slab4 - qpf5 * circuit_plasma_albumin_indoxylsulfate_slab5 + rxnpb5
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab6) <- qpf5 * circuit_plasma_albumin_indoxylsulfate_slab5 - qpf6 * circuit_plasma_albumin_indoxylsulfate_slab6 + rxnpb6
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab7) <- qpf6 * circuit_plasma_albumin_indoxylsulfate_slab6 - qpf7 * circuit_plasma_albumin_indoxylsulfate_slab7 + rxnpb7
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab8) <- qpf7 * circuit_plasma_albumin_indoxylsulfate_slab7 - qpf8 * circuit_plasma_albumin_indoxylsulfate_slab8 + rxnpb8
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab9) <- qpf8 * circuit_plasma_albumin_indoxylsulfate_slab8 - qpf9 * circuit_plasma_albumin_indoxylsulfate_slab9 + rxnpb9
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab10) <- qpf9 * circuit_plasma_albumin_indoxylsulfate_slab9 - qpf10 * circuit_plasma_albumin_indoxylsulfate_slab10 + rxnpb10
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab11) <- qpf10 * circuit_plasma_albumin_indoxylsulfate_slab10 - qpf11 * circuit_plasma_albumin_indoxylsulfate_slab11 + rxnpb11
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab12) <- qpf11 * circuit_plasma_albumin_indoxylsulfate_slab11 - qpf12 * circuit_plasma_albumin_indoxylsulfate_slab12 + rxnpb12
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab13) <- qpf12 * circuit_plasma_albumin_indoxylsulfate_slab12 - qpf13 * circuit_plasma_albumin_indoxylsulfate_slab13 + rxnpb13
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab14) <- qpf13 * circuit_plasma_albumin_indoxylsulfate_slab13 - qpf14 * circuit_plasma_albumin_indoxylsulfate_slab14 + rxnpb14
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab15) <- qpf14 * circuit_plasma_albumin_indoxylsulfate_slab14 - qpf15 * circuit_plasma_albumin_indoxylsulfate_slab15 + rxnpb15
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab16) <- qpf15 * circuit_plasma_albumin_indoxylsulfate_slab15 - qpf16 * circuit_plasma_albumin_indoxylsulfate_slab16 + rxnpb16
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab17) <- qpf16 * circuit_plasma_albumin_indoxylsulfate_slab16 - qpf17 * circuit_plasma_albumin_indoxylsulfate_slab17 + rxnpb17
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab18) <- qpf17 * circuit_plasma_albumin_indoxylsulfate_slab17 - qpf18 * circuit_plasma_albumin_indoxylsulfate_slab18 + rxnpb18
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab19) <- qpf18 * circuit_plasma_albumin_indoxylsulfate_slab18 - qpf19 * circuit_plasma_albumin_indoxylsulfate_slab19 + rxnpb19
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab20) <- qpf19 * circuit_plasma_albumin_indoxylsulfate_slab19 - qpf20 * circuit_plasma_albumin_indoxylsulfate_slab20 + rxnpb20
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab21) <- qpf20 * circuit_plasma_albumin_indoxylsulfate_slab20 - qpf21 * circuit_plasma_albumin_indoxylsulfate_slab21 + rxnpb21
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab22) <- qpf21 * circuit_plasma_albumin_indoxylsulfate_slab21 - qpf22 * circuit_plasma_albumin_indoxylsulfate_slab22 + rxnpb22
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab23) <- qpf22 * circuit_plasma_albumin_indoxylsulfate_slab22 - qpf23 * circuit_plasma_albumin_indoxylsulfate_slab23 + rxnpb23
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab24) <- qpf23 * circuit_plasma_albumin_indoxylsulfate_slab23 - qpf24 * circuit_plasma_albumin_indoxylsulfate_slab24 + rxnpb24
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab25) <- qpf24 * circuit_plasma_albumin_indoxylsulfate_slab24 - qpf25 * circuit_plasma_albumin_indoxylsulfate_slab25 + rxnpb25
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab26) <- qpf25 * circuit_plasma_albumin_indoxylsulfate_slab25 - qpf26 * circuit_plasma_albumin_indoxylsulfate_slab26 + rxnpb26
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab27) <- qpf26 * circuit_plasma_albumin_indoxylsulfate_slab26 - qpf27 * circuit_plasma_albumin_indoxylsulfate_slab27 + rxnpb27
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab28) <- qpf27 * circuit_plasma_albumin_indoxylsulfate_slab27 - qpf28 * circuit_plasma_albumin_indoxylsulfate_slab28 + rxnpb28
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab29) <- qpf28 * circuit_plasma_albumin_indoxylsulfate_slab28 - qpf29 * circuit_plasma_albumin_indoxylsulfate_slab29 + rxnpb29
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab30) <- qpf29 * circuit_plasma_albumin_indoxylsulfate_slab29 - qpf30 * circuit_plasma_albumin_indoxylsulfate_slab30 + rxnpb30
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab31) <- qpf30 * circuit_plasma_albumin_indoxylsulfate_slab30 - qpf31 * circuit_plasma_albumin_indoxylsulfate_slab31 + rxnpb31
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab32) <- qpf31 * circuit_plasma_albumin_indoxylsulfate_slab31 - qpf32 * circuit_plasma_albumin_indoxylsulfate_slab32 + rxnpb32
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab33) <- qpf32 * circuit_plasma_albumin_indoxylsulfate_slab32 - qpf33 * circuit_plasma_albumin_indoxylsulfate_slab33 + rxnpb33
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab34) <- qpf33 * circuit_plasma_albumin_indoxylsulfate_slab33 - qpf34 * circuit_plasma_albumin_indoxylsulfate_slab34 + rxnpb34
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab35) <- qpf34 * circuit_plasma_albumin_indoxylsulfate_slab34 - qpf35 * circuit_plasma_albumin_indoxylsulfate_slab35 + rxnpb35
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab36) <- qpf35 * circuit_plasma_albumin_indoxylsulfate_slab35 - qpf36 * circuit_plasma_albumin_indoxylsulfate_slab36 + rxnpb36
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab37) <- qpf36 * circuit_plasma_albumin_indoxylsulfate_slab36 - qpf37 * circuit_plasma_albumin_indoxylsulfate_slab37 + rxnpb37
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab38) <- qpf37 * circuit_plasma_albumin_indoxylsulfate_slab37 - qpf38 * circuit_plasma_albumin_indoxylsulfate_slab38 + rxnpb38
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab39) <- qpf38 * circuit_plasma_albumin_indoxylsulfate_slab38 - qpf39 * circuit_plasma_albumin_indoxylsulfate_slab39 + rxnpb39
    d/dt(circuit_plasma_albumin_indoxylsulfate_slab40) <- qpf39 * circuit_plasma_albumin_indoxylsulfate_slab39 - qpf40 * circuit_plasma_albumin_indoxylsulfate_slab40 + rxnpb40

    # Dialysate channel, Equation 29. Flow runs from cell 40 to cell 1, so the
    # inlet boundary condition sits at cell 40: toxin-free, and albumin-free
    # unless an adsorbent is added (Figure 3).
    d/dt(circuit_dialysate_pcresylsulfate_slab1) <- qdf1 * circuit_dialysate_pcresylsulfate_slab2 - qdf0 * circuit_dialysate_pcresylsulfate_slab1 + mtd * fluxa1 - rxnda1
    d/dt(circuit_dialysate_pcresylsulfate_slab2) <- qdf2 * circuit_dialysate_pcresylsulfate_slab3 - qdf1 * circuit_dialysate_pcresylsulfate_slab2 + mtd * fluxa2 - rxnda2
    d/dt(circuit_dialysate_pcresylsulfate_slab3) <- qdf3 * circuit_dialysate_pcresylsulfate_slab4 - qdf2 * circuit_dialysate_pcresylsulfate_slab3 + mtd * fluxa3 - rxnda3
    d/dt(circuit_dialysate_pcresylsulfate_slab4) <- qdf4 * circuit_dialysate_pcresylsulfate_slab5 - qdf3 * circuit_dialysate_pcresylsulfate_slab4 + mtd * fluxa4 - rxnda4
    d/dt(circuit_dialysate_pcresylsulfate_slab5) <- qdf5 * circuit_dialysate_pcresylsulfate_slab6 - qdf4 * circuit_dialysate_pcresylsulfate_slab5 + mtd * fluxa5 - rxnda5
    d/dt(circuit_dialysate_pcresylsulfate_slab6) <- qdf6 * circuit_dialysate_pcresylsulfate_slab7 - qdf5 * circuit_dialysate_pcresylsulfate_slab6 + mtd * fluxa6 - rxnda6
    d/dt(circuit_dialysate_pcresylsulfate_slab7) <- qdf7 * circuit_dialysate_pcresylsulfate_slab8 - qdf6 * circuit_dialysate_pcresylsulfate_slab7 + mtd * fluxa7 - rxnda7
    d/dt(circuit_dialysate_pcresylsulfate_slab8) <- qdf8 * circuit_dialysate_pcresylsulfate_slab9 - qdf7 * circuit_dialysate_pcresylsulfate_slab8 + mtd * fluxa8 - rxnda8
    d/dt(circuit_dialysate_pcresylsulfate_slab9) <- qdf9 * circuit_dialysate_pcresylsulfate_slab10 - qdf8 * circuit_dialysate_pcresylsulfate_slab9 + mtd * fluxa9 - rxnda9
    d/dt(circuit_dialysate_pcresylsulfate_slab10) <- qdf10 * circuit_dialysate_pcresylsulfate_slab11 - qdf9 * circuit_dialysate_pcresylsulfate_slab10 + mtd * fluxa10 - rxnda10
    d/dt(circuit_dialysate_pcresylsulfate_slab11) <- qdf11 * circuit_dialysate_pcresylsulfate_slab12 - qdf10 * circuit_dialysate_pcresylsulfate_slab11 + mtd * fluxa11 - rxnda11
    d/dt(circuit_dialysate_pcresylsulfate_slab12) <- qdf12 * circuit_dialysate_pcresylsulfate_slab13 - qdf11 * circuit_dialysate_pcresylsulfate_slab12 + mtd * fluxa12 - rxnda12
    d/dt(circuit_dialysate_pcresylsulfate_slab13) <- qdf13 * circuit_dialysate_pcresylsulfate_slab14 - qdf12 * circuit_dialysate_pcresylsulfate_slab13 + mtd * fluxa13 - rxnda13
    d/dt(circuit_dialysate_pcresylsulfate_slab14) <- qdf14 * circuit_dialysate_pcresylsulfate_slab15 - qdf13 * circuit_dialysate_pcresylsulfate_slab14 + mtd * fluxa14 - rxnda14
    d/dt(circuit_dialysate_pcresylsulfate_slab15) <- qdf15 * circuit_dialysate_pcresylsulfate_slab16 - qdf14 * circuit_dialysate_pcresylsulfate_slab15 + mtd * fluxa15 - rxnda15
    d/dt(circuit_dialysate_pcresylsulfate_slab16) <- qdf16 * circuit_dialysate_pcresylsulfate_slab17 - qdf15 * circuit_dialysate_pcresylsulfate_slab16 + mtd * fluxa16 - rxnda16
    d/dt(circuit_dialysate_pcresylsulfate_slab17) <- qdf17 * circuit_dialysate_pcresylsulfate_slab18 - qdf16 * circuit_dialysate_pcresylsulfate_slab17 + mtd * fluxa17 - rxnda17
    d/dt(circuit_dialysate_pcresylsulfate_slab18) <- qdf18 * circuit_dialysate_pcresylsulfate_slab19 - qdf17 * circuit_dialysate_pcresylsulfate_slab18 + mtd * fluxa18 - rxnda18
    d/dt(circuit_dialysate_pcresylsulfate_slab19) <- qdf19 * circuit_dialysate_pcresylsulfate_slab20 - qdf18 * circuit_dialysate_pcresylsulfate_slab19 + mtd * fluxa19 - rxnda19
    d/dt(circuit_dialysate_pcresylsulfate_slab20) <- qdf20 * circuit_dialysate_pcresylsulfate_slab21 - qdf19 * circuit_dialysate_pcresylsulfate_slab20 + mtd * fluxa20 - rxnda20
    d/dt(circuit_dialysate_pcresylsulfate_slab21) <- qdf21 * circuit_dialysate_pcresylsulfate_slab22 - qdf20 * circuit_dialysate_pcresylsulfate_slab21 + mtd * fluxa21 - rxnda21
    d/dt(circuit_dialysate_pcresylsulfate_slab22) <- qdf22 * circuit_dialysate_pcresylsulfate_slab23 - qdf21 * circuit_dialysate_pcresylsulfate_slab22 + mtd * fluxa22 - rxnda22
    d/dt(circuit_dialysate_pcresylsulfate_slab23) <- qdf23 * circuit_dialysate_pcresylsulfate_slab24 - qdf22 * circuit_dialysate_pcresylsulfate_slab23 + mtd * fluxa23 - rxnda23
    d/dt(circuit_dialysate_pcresylsulfate_slab24) <- qdf24 * circuit_dialysate_pcresylsulfate_slab25 - qdf23 * circuit_dialysate_pcresylsulfate_slab24 + mtd * fluxa24 - rxnda24
    d/dt(circuit_dialysate_pcresylsulfate_slab25) <- qdf25 * circuit_dialysate_pcresylsulfate_slab26 - qdf24 * circuit_dialysate_pcresylsulfate_slab25 + mtd * fluxa25 - rxnda25
    d/dt(circuit_dialysate_pcresylsulfate_slab26) <- qdf26 * circuit_dialysate_pcresylsulfate_slab27 - qdf25 * circuit_dialysate_pcresylsulfate_slab26 + mtd * fluxa26 - rxnda26
    d/dt(circuit_dialysate_pcresylsulfate_slab27) <- qdf27 * circuit_dialysate_pcresylsulfate_slab28 - qdf26 * circuit_dialysate_pcresylsulfate_slab27 + mtd * fluxa27 - rxnda27
    d/dt(circuit_dialysate_pcresylsulfate_slab28) <- qdf28 * circuit_dialysate_pcresylsulfate_slab29 - qdf27 * circuit_dialysate_pcresylsulfate_slab28 + mtd * fluxa28 - rxnda28
    d/dt(circuit_dialysate_pcresylsulfate_slab29) <- qdf29 * circuit_dialysate_pcresylsulfate_slab30 - qdf28 * circuit_dialysate_pcresylsulfate_slab29 + mtd * fluxa29 - rxnda29
    d/dt(circuit_dialysate_pcresylsulfate_slab30) <- qdf30 * circuit_dialysate_pcresylsulfate_slab31 - qdf29 * circuit_dialysate_pcresylsulfate_slab30 + mtd * fluxa30 - rxnda30
    d/dt(circuit_dialysate_pcresylsulfate_slab31) <- qdf31 * circuit_dialysate_pcresylsulfate_slab32 - qdf30 * circuit_dialysate_pcresylsulfate_slab31 + mtd * fluxa31 - rxnda31
    d/dt(circuit_dialysate_pcresylsulfate_slab32) <- qdf32 * circuit_dialysate_pcresylsulfate_slab33 - qdf31 * circuit_dialysate_pcresylsulfate_slab32 + mtd * fluxa32 - rxnda32
    d/dt(circuit_dialysate_pcresylsulfate_slab33) <- qdf33 * circuit_dialysate_pcresylsulfate_slab34 - qdf32 * circuit_dialysate_pcresylsulfate_slab33 + mtd * fluxa33 - rxnda33
    d/dt(circuit_dialysate_pcresylsulfate_slab34) <- qdf34 * circuit_dialysate_pcresylsulfate_slab35 - qdf33 * circuit_dialysate_pcresylsulfate_slab34 + mtd * fluxa34 - rxnda34
    d/dt(circuit_dialysate_pcresylsulfate_slab35) <- qdf35 * circuit_dialysate_pcresylsulfate_slab36 - qdf34 * circuit_dialysate_pcresylsulfate_slab35 + mtd * fluxa35 - rxnda35
    d/dt(circuit_dialysate_pcresylsulfate_slab36) <- qdf36 * circuit_dialysate_pcresylsulfate_slab37 - qdf35 * circuit_dialysate_pcresylsulfate_slab36 + mtd * fluxa36 - rxnda36
    d/dt(circuit_dialysate_pcresylsulfate_slab37) <- qdf37 * circuit_dialysate_pcresylsulfate_slab38 - qdf36 * circuit_dialysate_pcresylsulfate_slab37 + mtd * fluxa37 - rxnda37
    d/dt(circuit_dialysate_pcresylsulfate_slab38) <- qdf38 * circuit_dialysate_pcresylsulfate_slab39 - qdf37 * circuit_dialysate_pcresylsulfate_slab38 + mtd * fluxa38 - rxnda38
    d/dt(circuit_dialysate_pcresylsulfate_slab39) <- qdf39 * circuit_dialysate_pcresylsulfate_slab40 - qdf38 * circuit_dialysate_pcresylsulfate_slab39 + mtd * fluxa39 - rxnda39
    d/dt(circuit_dialysate_pcresylsulfate_slab40) <- qdf40 * 0 - qdf39 * circuit_dialysate_pcresylsulfate_slab40 + mtd * fluxa40 - rxnda40
    d/dt(circuit_dialysate_indoxylsulfate_slab1) <- qdf1 * circuit_dialysate_indoxylsulfate_slab2 - qdf0 * circuit_dialysate_indoxylsulfate_slab1 + mtd * fluxb1 - rxndb1
    d/dt(circuit_dialysate_indoxylsulfate_slab2) <- qdf2 * circuit_dialysate_indoxylsulfate_slab3 - qdf1 * circuit_dialysate_indoxylsulfate_slab2 + mtd * fluxb2 - rxndb2
    d/dt(circuit_dialysate_indoxylsulfate_slab3) <- qdf3 * circuit_dialysate_indoxylsulfate_slab4 - qdf2 * circuit_dialysate_indoxylsulfate_slab3 + mtd * fluxb3 - rxndb3
    d/dt(circuit_dialysate_indoxylsulfate_slab4) <- qdf4 * circuit_dialysate_indoxylsulfate_slab5 - qdf3 * circuit_dialysate_indoxylsulfate_slab4 + mtd * fluxb4 - rxndb4
    d/dt(circuit_dialysate_indoxylsulfate_slab5) <- qdf5 * circuit_dialysate_indoxylsulfate_slab6 - qdf4 * circuit_dialysate_indoxylsulfate_slab5 + mtd * fluxb5 - rxndb5
    d/dt(circuit_dialysate_indoxylsulfate_slab6) <- qdf6 * circuit_dialysate_indoxylsulfate_slab7 - qdf5 * circuit_dialysate_indoxylsulfate_slab6 + mtd * fluxb6 - rxndb6
    d/dt(circuit_dialysate_indoxylsulfate_slab7) <- qdf7 * circuit_dialysate_indoxylsulfate_slab8 - qdf6 * circuit_dialysate_indoxylsulfate_slab7 + mtd * fluxb7 - rxndb7
    d/dt(circuit_dialysate_indoxylsulfate_slab8) <- qdf8 * circuit_dialysate_indoxylsulfate_slab9 - qdf7 * circuit_dialysate_indoxylsulfate_slab8 + mtd * fluxb8 - rxndb8
    d/dt(circuit_dialysate_indoxylsulfate_slab9) <- qdf9 * circuit_dialysate_indoxylsulfate_slab10 - qdf8 * circuit_dialysate_indoxylsulfate_slab9 + mtd * fluxb9 - rxndb9
    d/dt(circuit_dialysate_indoxylsulfate_slab10) <- qdf10 * circuit_dialysate_indoxylsulfate_slab11 - qdf9 * circuit_dialysate_indoxylsulfate_slab10 + mtd * fluxb10 - rxndb10
    d/dt(circuit_dialysate_indoxylsulfate_slab11) <- qdf11 * circuit_dialysate_indoxylsulfate_slab12 - qdf10 * circuit_dialysate_indoxylsulfate_slab11 + mtd * fluxb11 - rxndb11
    d/dt(circuit_dialysate_indoxylsulfate_slab12) <- qdf12 * circuit_dialysate_indoxylsulfate_slab13 - qdf11 * circuit_dialysate_indoxylsulfate_slab12 + mtd * fluxb12 - rxndb12
    d/dt(circuit_dialysate_indoxylsulfate_slab13) <- qdf13 * circuit_dialysate_indoxylsulfate_slab14 - qdf12 * circuit_dialysate_indoxylsulfate_slab13 + mtd * fluxb13 - rxndb13
    d/dt(circuit_dialysate_indoxylsulfate_slab14) <- qdf14 * circuit_dialysate_indoxylsulfate_slab15 - qdf13 * circuit_dialysate_indoxylsulfate_slab14 + mtd * fluxb14 - rxndb14
    d/dt(circuit_dialysate_indoxylsulfate_slab15) <- qdf15 * circuit_dialysate_indoxylsulfate_slab16 - qdf14 * circuit_dialysate_indoxylsulfate_slab15 + mtd * fluxb15 - rxndb15
    d/dt(circuit_dialysate_indoxylsulfate_slab16) <- qdf16 * circuit_dialysate_indoxylsulfate_slab17 - qdf15 * circuit_dialysate_indoxylsulfate_slab16 + mtd * fluxb16 - rxndb16
    d/dt(circuit_dialysate_indoxylsulfate_slab17) <- qdf17 * circuit_dialysate_indoxylsulfate_slab18 - qdf16 * circuit_dialysate_indoxylsulfate_slab17 + mtd * fluxb17 - rxndb17
    d/dt(circuit_dialysate_indoxylsulfate_slab18) <- qdf18 * circuit_dialysate_indoxylsulfate_slab19 - qdf17 * circuit_dialysate_indoxylsulfate_slab18 + mtd * fluxb18 - rxndb18
    d/dt(circuit_dialysate_indoxylsulfate_slab19) <- qdf19 * circuit_dialysate_indoxylsulfate_slab20 - qdf18 * circuit_dialysate_indoxylsulfate_slab19 + mtd * fluxb19 - rxndb19
    d/dt(circuit_dialysate_indoxylsulfate_slab20) <- qdf20 * circuit_dialysate_indoxylsulfate_slab21 - qdf19 * circuit_dialysate_indoxylsulfate_slab20 + mtd * fluxb20 - rxndb20
    d/dt(circuit_dialysate_indoxylsulfate_slab21) <- qdf21 * circuit_dialysate_indoxylsulfate_slab22 - qdf20 * circuit_dialysate_indoxylsulfate_slab21 + mtd * fluxb21 - rxndb21
    d/dt(circuit_dialysate_indoxylsulfate_slab22) <- qdf22 * circuit_dialysate_indoxylsulfate_slab23 - qdf21 * circuit_dialysate_indoxylsulfate_slab22 + mtd * fluxb22 - rxndb22
    d/dt(circuit_dialysate_indoxylsulfate_slab23) <- qdf23 * circuit_dialysate_indoxylsulfate_slab24 - qdf22 * circuit_dialysate_indoxylsulfate_slab23 + mtd * fluxb23 - rxndb23
    d/dt(circuit_dialysate_indoxylsulfate_slab24) <- qdf24 * circuit_dialysate_indoxylsulfate_slab25 - qdf23 * circuit_dialysate_indoxylsulfate_slab24 + mtd * fluxb24 - rxndb24
    d/dt(circuit_dialysate_indoxylsulfate_slab25) <- qdf25 * circuit_dialysate_indoxylsulfate_slab26 - qdf24 * circuit_dialysate_indoxylsulfate_slab25 + mtd * fluxb25 - rxndb25
    d/dt(circuit_dialysate_indoxylsulfate_slab26) <- qdf26 * circuit_dialysate_indoxylsulfate_slab27 - qdf25 * circuit_dialysate_indoxylsulfate_slab26 + mtd * fluxb26 - rxndb26
    d/dt(circuit_dialysate_indoxylsulfate_slab27) <- qdf27 * circuit_dialysate_indoxylsulfate_slab28 - qdf26 * circuit_dialysate_indoxylsulfate_slab27 + mtd * fluxb27 - rxndb27
    d/dt(circuit_dialysate_indoxylsulfate_slab28) <- qdf28 * circuit_dialysate_indoxylsulfate_slab29 - qdf27 * circuit_dialysate_indoxylsulfate_slab28 + mtd * fluxb28 - rxndb28
    d/dt(circuit_dialysate_indoxylsulfate_slab29) <- qdf29 * circuit_dialysate_indoxylsulfate_slab30 - qdf28 * circuit_dialysate_indoxylsulfate_slab29 + mtd * fluxb29 - rxndb29
    d/dt(circuit_dialysate_indoxylsulfate_slab30) <- qdf30 * circuit_dialysate_indoxylsulfate_slab31 - qdf29 * circuit_dialysate_indoxylsulfate_slab30 + mtd * fluxb30 - rxndb30
    d/dt(circuit_dialysate_indoxylsulfate_slab31) <- qdf31 * circuit_dialysate_indoxylsulfate_slab32 - qdf30 * circuit_dialysate_indoxylsulfate_slab31 + mtd * fluxb31 - rxndb31
    d/dt(circuit_dialysate_indoxylsulfate_slab32) <- qdf32 * circuit_dialysate_indoxylsulfate_slab33 - qdf31 * circuit_dialysate_indoxylsulfate_slab32 + mtd * fluxb32 - rxndb32
    d/dt(circuit_dialysate_indoxylsulfate_slab33) <- qdf33 * circuit_dialysate_indoxylsulfate_slab34 - qdf32 * circuit_dialysate_indoxylsulfate_slab33 + mtd * fluxb33 - rxndb33
    d/dt(circuit_dialysate_indoxylsulfate_slab34) <- qdf34 * circuit_dialysate_indoxylsulfate_slab35 - qdf33 * circuit_dialysate_indoxylsulfate_slab34 + mtd * fluxb34 - rxndb34
    d/dt(circuit_dialysate_indoxylsulfate_slab35) <- qdf35 * circuit_dialysate_indoxylsulfate_slab36 - qdf34 * circuit_dialysate_indoxylsulfate_slab35 + mtd * fluxb35 - rxndb35
    d/dt(circuit_dialysate_indoxylsulfate_slab36) <- qdf36 * circuit_dialysate_indoxylsulfate_slab37 - qdf35 * circuit_dialysate_indoxylsulfate_slab36 + mtd * fluxb36 - rxndb36
    d/dt(circuit_dialysate_indoxylsulfate_slab37) <- qdf37 * circuit_dialysate_indoxylsulfate_slab38 - qdf36 * circuit_dialysate_indoxylsulfate_slab37 + mtd * fluxb37 - rxndb37
    d/dt(circuit_dialysate_indoxylsulfate_slab38) <- qdf38 * circuit_dialysate_indoxylsulfate_slab39 - qdf37 * circuit_dialysate_indoxylsulfate_slab38 + mtd * fluxb38 - rxndb38
    d/dt(circuit_dialysate_indoxylsulfate_slab39) <- qdf39 * circuit_dialysate_indoxylsulfate_slab40 - qdf38 * circuit_dialysate_indoxylsulfate_slab39 + mtd * fluxb39 - rxndb39
    d/dt(circuit_dialysate_indoxylsulfate_slab40) <- qdf40 * 0 - qdf39 * circuit_dialysate_indoxylsulfate_slab40 + mtd * fluxb40 - rxndb40
    d/dt(circuit_dialysate_albumin_slab1) <- qdf1 * circuit_dialysate_albumin_slab2 - qdf0 * circuit_dialysate_albumin_slab1 - rxnda1 - rxndb1
    d/dt(circuit_dialysate_albumin_slab2) <- qdf2 * circuit_dialysate_albumin_slab3 - qdf1 * circuit_dialysate_albumin_slab2 - rxnda2 - rxndb2
    d/dt(circuit_dialysate_albumin_slab3) <- qdf3 * circuit_dialysate_albumin_slab4 - qdf2 * circuit_dialysate_albumin_slab3 - rxnda3 - rxndb3
    d/dt(circuit_dialysate_albumin_slab4) <- qdf4 * circuit_dialysate_albumin_slab5 - qdf3 * circuit_dialysate_albumin_slab4 - rxnda4 - rxndb4
    d/dt(circuit_dialysate_albumin_slab5) <- qdf5 * circuit_dialysate_albumin_slab6 - qdf4 * circuit_dialysate_albumin_slab5 - rxnda5 - rxndb5
    d/dt(circuit_dialysate_albumin_slab6) <- qdf6 * circuit_dialysate_albumin_slab7 - qdf5 * circuit_dialysate_albumin_slab6 - rxnda6 - rxndb6
    d/dt(circuit_dialysate_albumin_slab7) <- qdf7 * circuit_dialysate_albumin_slab8 - qdf6 * circuit_dialysate_albumin_slab7 - rxnda7 - rxndb7
    d/dt(circuit_dialysate_albumin_slab8) <- qdf8 * circuit_dialysate_albumin_slab9 - qdf7 * circuit_dialysate_albumin_slab8 - rxnda8 - rxndb8
    d/dt(circuit_dialysate_albumin_slab9) <- qdf9 * circuit_dialysate_albumin_slab10 - qdf8 * circuit_dialysate_albumin_slab9 - rxnda9 - rxndb9
    d/dt(circuit_dialysate_albumin_slab10) <- qdf10 * circuit_dialysate_albumin_slab11 - qdf9 * circuit_dialysate_albumin_slab10 - rxnda10 - rxndb10
    d/dt(circuit_dialysate_albumin_slab11) <- qdf11 * circuit_dialysate_albumin_slab12 - qdf10 * circuit_dialysate_albumin_slab11 - rxnda11 - rxndb11
    d/dt(circuit_dialysate_albumin_slab12) <- qdf12 * circuit_dialysate_albumin_slab13 - qdf11 * circuit_dialysate_albumin_slab12 - rxnda12 - rxndb12
    d/dt(circuit_dialysate_albumin_slab13) <- qdf13 * circuit_dialysate_albumin_slab14 - qdf12 * circuit_dialysate_albumin_slab13 - rxnda13 - rxndb13
    d/dt(circuit_dialysate_albumin_slab14) <- qdf14 * circuit_dialysate_albumin_slab15 - qdf13 * circuit_dialysate_albumin_slab14 - rxnda14 - rxndb14
    d/dt(circuit_dialysate_albumin_slab15) <- qdf15 * circuit_dialysate_albumin_slab16 - qdf14 * circuit_dialysate_albumin_slab15 - rxnda15 - rxndb15
    d/dt(circuit_dialysate_albumin_slab16) <- qdf16 * circuit_dialysate_albumin_slab17 - qdf15 * circuit_dialysate_albumin_slab16 - rxnda16 - rxndb16
    d/dt(circuit_dialysate_albumin_slab17) <- qdf17 * circuit_dialysate_albumin_slab18 - qdf16 * circuit_dialysate_albumin_slab17 - rxnda17 - rxndb17
    d/dt(circuit_dialysate_albumin_slab18) <- qdf18 * circuit_dialysate_albumin_slab19 - qdf17 * circuit_dialysate_albumin_slab18 - rxnda18 - rxndb18
    d/dt(circuit_dialysate_albumin_slab19) <- qdf19 * circuit_dialysate_albumin_slab20 - qdf18 * circuit_dialysate_albumin_slab19 - rxnda19 - rxndb19
    d/dt(circuit_dialysate_albumin_slab20) <- qdf20 * circuit_dialysate_albumin_slab21 - qdf19 * circuit_dialysate_albumin_slab20 - rxnda20 - rxndb20
    d/dt(circuit_dialysate_albumin_slab21) <- qdf21 * circuit_dialysate_albumin_slab22 - qdf20 * circuit_dialysate_albumin_slab21 - rxnda21 - rxndb21
    d/dt(circuit_dialysate_albumin_slab22) <- qdf22 * circuit_dialysate_albumin_slab23 - qdf21 * circuit_dialysate_albumin_slab22 - rxnda22 - rxndb22
    d/dt(circuit_dialysate_albumin_slab23) <- qdf23 * circuit_dialysate_albumin_slab24 - qdf22 * circuit_dialysate_albumin_slab23 - rxnda23 - rxndb23
    d/dt(circuit_dialysate_albumin_slab24) <- qdf24 * circuit_dialysate_albumin_slab25 - qdf23 * circuit_dialysate_albumin_slab24 - rxnda24 - rxndb24
    d/dt(circuit_dialysate_albumin_slab25) <- qdf25 * circuit_dialysate_albumin_slab26 - qdf24 * circuit_dialysate_albumin_slab25 - rxnda25 - rxndb25
    d/dt(circuit_dialysate_albumin_slab26) <- qdf26 * circuit_dialysate_albumin_slab27 - qdf25 * circuit_dialysate_albumin_slab26 - rxnda26 - rxndb26
    d/dt(circuit_dialysate_albumin_slab27) <- qdf27 * circuit_dialysate_albumin_slab28 - qdf26 * circuit_dialysate_albumin_slab27 - rxnda27 - rxndb27
    d/dt(circuit_dialysate_albumin_slab28) <- qdf28 * circuit_dialysate_albumin_slab29 - qdf27 * circuit_dialysate_albumin_slab28 - rxnda28 - rxndb28
    d/dt(circuit_dialysate_albumin_slab29) <- qdf29 * circuit_dialysate_albumin_slab30 - qdf28 * circuit_dialysate_albumin_slab29 - rxnda29 - rxndb29
    d/dt(circuit_dialysate_albumin_slab30) <- qdf30 * circuit_dialysate_albumin_slab31 - qdf29 * circuit_dialysate_albumin_slab30 - rxnda30 - rxndb30
    d/dt(circuit_dialysate_albumin_slab31) <- qdf31 * circuit_dialysate_albumin_slab32 - qdf30 * circuit_dialysate_albumin_slab31 - rxnda31 - rxndb31
    d/dt(circuit_dialysate_albumin_slab32) <- qdf32 * circuit_dialysate_albumin_slab33 - qdf31 * circuit_dialysate_albumin_slab32 - rxnda32 - rxndb32
    d/dt(circuit_dialysate_albumin_slab33) <- qdf33 * circuit_dialysate_albumin_slab34 - qdf32 * circuit_dialysate_albumin_slab33 - rxnda33 - rxndb33
    d/dt(circuit_dialysate_albumin_slab34) <- qdf34 * circuit_dialysate_albumin_slab35 - qdf33 * circuit_dialysate_albumin_slab34 - rxnda34 - rxndb34
    d/dt(circuit_dialysate_albumin_slab35) <- qdf35 * circuit_dialysate_albumin_slab36 - qdf34 * circuit_dialysate_albumin_slab35 - rxnda35 - rxndb35
    d/dt(circuit_dialysate_albumin_slab36) <- qdf36 * circuit_dialysate_albumin_slab37 - qdf35 * circuit_dialysate_albumin_slab36 - rxnda36 - rxndb36
    d/dt(circuit_dialysate_albumin_slab37) <- qdf37 * circuit_dialysate_albumin_slab38 - qdf36 * circuit_dialysate_albumin_slab37 - rxnda37 - rxndb37
    d/dt(circuit_dialysate_albumin_slab38) <- qdf38 * circuit_dialysate_albumin_slab39 - qdf37 * circuit_dialysate_albumin_slab38 - rxnda38 - rxndb38
    d/dt(circuit_dialysate_albumin_slab39) <- qdf39 * circuit_dialysate_albumin_slab40 - qdf38 * circuit_dialysate_albumin_slab39 - rxnda39 - rxndb39
    d/dt(circuit_dialysate_albumin_slab40) <- qdf40 * conc_albumin_dialysate - qdf39 * circuit_dialysate_albumin_slab40 - rxnda40 - rxndb40
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab1) <- qdf1 * circuit_dialysate_albumin_pcresylsulfate_slab2 - qdf0 * circuit_dialysate_albumin_pcresylsulfate_slab1 + rxnda1
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab2) <- qdf2 * circuit_dialysate_albumin_pcresylsulfate_slab3 - qdf1 * circuit_dialysate_albumin_pcresylsulfate_slab2 + rxnda2
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab3) <- qdf3 * circuit_dialysate_albumin_pcresylsulfate_slab4 - qdf2 * circuit_dialysate_albumin_pcresylsulfate_slab3 + rxnda3
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab4) <- qdf4 * circuit_dialysate_albumin_pcresylsulfate_slab5 - qdf3 * circuit_dialysate_albumin_pcresylsulfate_slab4 + rxnda4
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab5) <- qdf5 * circuit_dialysate_albumin_pcresylsulfate_slab6 - qdf4 * circuit_dialysate_albumin_pcresylsulfate_slab5 + rxnda5
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab6) <- qdf6 * circuit_dialysate_albumin_pcresylsulfate_slab7 - qdf5 * circuit_dialysate_albumin_pcresylsulfate_slab6 + rxnda6
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab7) <- qdf7 * circuit_dialysate_albumin_pcresylsulfate_slab8 - qdf6 * circuit_dialysate_albumin_pcresylsulfate_slab7 + rxnda7
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab8) <- qdf8 * circuit_dialysate_albumin_pcresylsulfate_slab9 - qdf7 * circuit_dialysate_albumin_pcresylsulfate_slab8 + rxnda8
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab9) <- qdf9 * circuit_dialysate_albumin_pcresylsulfate_slab10 - qdf8 * circuit_dialysate_albumin_pcresylsulfate_slab9 + rxnda9
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab10) <- qdf10 * circuit_dialysate_albumin_pcresylsulfate_slab11 - qdf9 * circuit_dialysate_albumin_pcresylsulfate_slab10 + rxnda10
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab11) <- qdf11 * circuit_dialysate_albumin_pcresylsulfate_slab12 - qdf10 * circuit_dialysate_albumin_pcresylsulfate_slab11 + rxnda11
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab12) <- qdf12 * circuit_dialysate_albumin_pcresylsulfate_slab13 - qdf11 * circuit_dialysate_albumin_pcresylsulfate_slab12 + rxnda12
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab13) <- qdf13 * circuit_dialysate_albumin_pcresylsulfate_slab14 - qdf12 * circuit_dialysate_albumin_pcresylsulfate_slab13 + rxnda13
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab14) <- qdf14 * circuit_dialysate_albumin_pcresylsulfate_slab15 - qdf13 * circuit_dialysate_albumin_pcresylsulfate_slab14 + rxnda14
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab15) <- qdf15 * circuit_dialysate_albumin_pcresylsulfate_slab16 - qdf14 * circuit_dialysate_albumin_pcresylsulfate_slab15 + rxnda15
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab16) <- qdf16 * circuit_dialysate_albumin_pcresylsulfate_slab17 - qdf15 * circuit_dialysate_albumin_pcresylsulfate_slab16 + rxnda16
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab17) <- qdf17 * circuit_dialysate_albumin_pcresylsulfate_slab18 - qdf16 * circuit_dialysate_albumin_pcresylsulfate_slab17 + rxnda17
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab18) <- qdf18 * circuit_dialysate_albumin_pcresylsulfate_slab19 - qdf17 * circuit_dialysate_albumin_pcresylsulfate_slab18 + rxnda18
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab19) <- qdf19 * circuit_dialysate_albumin_pcresylsulfate_slab20 - qdf18 * circuit_dialysate_albumin_pcresylsulfate_slab19 + rxnda19
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab20) <- qdf20 * circuit_dialysate_albumin_pcresylsulfate_slab21 - qdf19 * circuit_dialysate_albumin_pcresylsulfate_slab20 + rxnda20
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab21) <- qdf21 * circuit_dialysate_albumin_pcresylsulfate_slab22 - qdf20 * circuit_dialysate_albumin_pcresylsulfate_slab21 + rxnda21
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab22) <- qdf22 * circuit_dialysate_albumin_pcresylsulfate_slab23 - qdf21 * circuit_dialysate_albumin_pcresylsulfate_slab22 + rxnda22
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab23) <- qdf23 * circuit_dialysate_albumin_pcresylsulfate_slab24 - qdf22 * circuit_dialysate_albumin_pcresylsulfate_slab23 + rxnda23
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab24) <- qdf24 * circuit_dialysate_albumin_pcresylsulfate_slab25 - qdf23 * circuit_dialysate_albumin_pcresylsulfate_slab24 + rxnda24
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab25) <- qdf25 * circuit_dialysate_albumin_pcresylsulfate_slab26 - qdf24 * circuit_dialysate_albumin_pcresylsulfate_slab25 + rxnda25
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab26) <- qdf26 * circuit_dialysate_albumin_pcresylsulfate_slab27 - qdf25 * circuit_dialysate_albumin_pcresylsulfate_slab26 + rxnda26
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab27) <- qdf27 * circuit_dialysate_albumin_pcresylsulfate_slab28 - qdf26 * circuit_dialysate_albumin_pcresylsulfate_slab27 + rxnda27
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab28) <- qdf28 * circuit_dialysate_albumin_pcresylsulfate_slab29 - qdf27 * circuit_dialysate_albumin_pcresylsulfate_slab28 + rxnda28
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab29) <- qdf29 * circuit_dialysate_albumin_pcresylsulfate_slab30 - qdf28 * circuit_dialysate_albumin_pcresylsulfate_slab29 + rxnda29
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab30) <- qdf30 * circuit_dialysate_albumin_pcresylsulfate_slab31 - qdf29 * circuit_dialysate_albumin_pcresylsulfate_slab30 + rxnda30
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab31) <- qdf31 * circuit_dialysate_albumin_pcresylsulfate_slab32 - qdf30 * circuit_dialysate_albumin_pcresylsulfate_slab31 + rxnda31
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab32) <- qdf32 * circuit_dialysate_albumin_pcresylsulfate_slab33 - qdf31 * circuit_dialysate_albumin_pcresylsulfate_slab32 + rxnda32
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab33) <- qdf33 * circuit_dialysate_albumin_pcresylsulfate_slab34 - qdf32 * circuit_dialysate_albumin_pcresylsulfate_slab33 + rxnda33
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab34) <- qdf34 * circuit_dialysate_albumin_pcresylsulfate_slab35 - qdf33 * circuit_dialysate_albumin_pcresylsulfate_slab34 + rxnda34
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab35) <- qdf35 * circuit_dialysate_albumin_pcresylsulfate_slab36 - qdf34 * circuit_dialysate_albumin_pcresylsulfate_slab35 + rxnda35
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab36) <- qdf36 * circuit_dialysate_albumin_pcresylsulfate_slab37 - qdf35 * circuit_dialysate_albumin_pcresylsulfate_slab36 + rxnda36
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab37) <- qdf37 * circuit_dialysate_albumin_pcresylsulfate_slab38 - qdf36 * circuit_dialysate_albumin_pcresylsulfate_slab37 + rxnda37
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab38) <- qdf38 * circuit_dialysate_albumin_pcresylsulfate_slab39 - qdf37 * circuit_dialysate_albumin_pcresylsulfate_slab38 + rxnda38
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab39) <- qdf39 * circuit_dialysate_albumin_pcresylsulfate_slab40 - qdf38 * circuit_dialysate_albumin_pcresylsulfate_slab39 + rxnda39
    d/dt(circuit_dialysate_albumin_pcresylsulfate_slab40) <- qdf40 * 0 - qdf39 * circuit_dialysate_albumin_pcresylsulfate_slab40 + rxnda40
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab1) <- qdf1 * circuit_dialysate_albumin_indoxylsulfate_slab2 - qdf0 * circuit_dialysate_albumin_indoxylsulfate_slab1 + rxndb1
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab2) <- qdf2 * circuit_dialysate_albumin_indoxylsulfate_slab3 - qdf1 * circuit_dialysate_albumin_indoxylsulfate_slab2 + rxndb2
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab3) <- qdf3 * circuit_dialysate_albumin_indoxylsulfate_slab4 - qdf2 * circuit_dialysate_albumin_indoxylsulfate_slab3 + rxndb3
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab4) <- qdf4 * circuit_dialysate_albumin_indoxylsulfate_slab5 - qdf3 * circuit_dialysate_albumin_indoxylsulfate_slab4 + rxndb4
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab5) <- qdf5 * circuit_dialysate_albumin_indoxylsulfate_slab6 - qdf4 * circuit_dialysate_albumin_indoxylsulfate_slab5 + rxndb5
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab6) <- qdf6 * circuit_dialysate_albumin_indoxylsulfate_slab7 - qdf5 * circuit_dialysate_albumin_indoxylsulfate_slab6 + rxndb6
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab7) <- qdf7 * circuit_dialysate_albumin_indoxylsulfate_slab8 - qdf6 * circuit_dialysate_albumin_indoxylsulfate_slab7 + rxndb7
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab8) <- qdf8 * circuit_dialysate_albumin_indoxylsulfate_slab9 - qdf7 * circuit_dialysate_albumin_indoxylsulfate_slab8 + rxndb8
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab9) <- qdf9 * circuit_dialysate_albumin_indoxylsulfate_slab10 - qdf8 * circuit_dialysate_albumin_indoxylsulfate_slab9 + rxndb9
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab10) <- qdf10 * circuit_dialysate_albumin_indoxylsulfate_slab11 - qdf9 * circuit_dialysate_albumin_indoxylsulfate_slab10 + rxndb10
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab11) <- qdf11 * circuit_dialysate_albumin_indoxylsulfate_slab12 - qdf10 * circuit_dialysate_albumin_indoxylsulfate_slab11 + rxndb11
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab12) <- qdf12 * circuit_dialysate_albumin_indoxylsulfate_slab13 - qdf11 * circuit_dialysate_albumin_indoxylsulfate_slab12 + rxndb12
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab13) <- qdf13 * circuit_dialysate_albumin_indoxylsulfate_slab14 - qdf12 * circuit_dialysate_albumin_indoxylsulfate_slab13 + rxndb13
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab14) <- qdf14 * circuit_dialysate_albumin_indoxylsulfate_slab15 - qdf13 * circuit_dialysate_albumin_indoxylsulfate_slab14 + rxndb14
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab15) <- qdf15 * circuit_dialysate_albumin_indoxylsulfate_slab16 - qdf14 * circuit_dialysate_albumin_indoxylsulfate_slab15 + rxndb15
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab16) <- qdf16 * circuit_dialysate_albumin_indoxylsulfate_slab17 - qdf15 * circuit_dialysate_albumin_indoxylsulfate_slab16 + rxndb16
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab17) <- qdf17 * circuit_dialysate_albumin_indoxylsulfate_slab18 - qdf16 * circuit_dialysate_albumin_indoxylsulfate_slab17 + rxndb17
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab18) <- qdf18 * circuit_dialysate_albumin_indoxylsulfate_slab19 - qdf17 * circuit_dialysate_albumin_indoxylsulfate_slab18 + rxndb18
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab19) <- qdf19 * circuit_dialysate_albumin_indoxylsulfate_slab20 - qdf18 * circuit_dialysate_albumin_indoxylsulfate_slab19 + rxndb19
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab20) <- qdf20 * circuit_dialysate_albumin_indoxylsulfate_slab21 - qdf19 * circuit_dialysate_albumin_indoxylsulfate_slab20 + rxndb20
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab21) <- qdf21 * circuit_dialysate_albumin_indoxylsulfate_slab22 - qdf20 * circuit_dialysate_albumin_indoxylsulfate_slab21 + rxndb21
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab22) <- qdf22 * circuit_dialysate_albumin_indoxylsulfate_slab23 - qdf21 * circuit_dialysate_albumin_indoxylsulfate_slab22 + rxndb22
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab23) <- qdf23 * circuit_dialysate_albumin_indoxylsulfate_slab24 - qdf22 * circuit_dialysate_albumin_indoxylsulfate_slab23 + rxndb23
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab24) <- qdf24 * circuit_dialysate_albumin_indoxylsulfate_slab25 - qdf23 * circuit_dialysate_albumin_indoxylsulfate_slab24 + rxndb24
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab25) <- qdf25 * circuit_dialysate_albumin_indoxylsulfate_slab26 - qdf24 * circuit_dialysate_albumin_indoxylsulfate_slab25 + rxndb25
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab26) <- qdf26 * circuit_dialysate_albumin_indoxylsulfate_slab27 - qdf25 * circuit_dialysate_albumin_indoxylsulfate_slab26 + rxndb26
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab27) <- qdf27 * circuit_dialysate_albumin_indoxylsulfate_slab28 - qdf26 * circuit_dialysate_albumin_indoxylsulfate_slab27 + rxndb27
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab28) <- qdf28 * circuit_dialysate_albumin_indoxylsulfate_slab29 - qdf27 * circuit_dialysate_albumin_indoxylsulfate_slab28 + rxndb28
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab29) <- qdf29 * circuit_dialysate_albumin_indoxylsulfate_slab30 - qdf28 * circuit_dialysate_albumin_indoxylsulfate_slab29 + rxndb29
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab30) <- qdf30 * circuit_dialysate_albumin_indoxylsulfate_slab31 - qdf29 * circuit_dialysate_albumin_indoxylsulfate_slab30 + rxndb30
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab31) <- qdf31 * circuit_dialysate_albumin_indoxylsulfate_slab32 - qdf30 * circuit_dialysate_albumin_indoxylsulfate_slab31 + rxndb31
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab32) <- qdf32 * circuit_dialysate_albumin_indoxylsulfate_slab33 - qdf31 * circuit_dialysate_albumin_indoxylsulfate_slab32 + rxndb32
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab33) <- qdf33 * circuit_dialysate_albumin_indoxylsulfate_slab34 - qdf32 * circuit_dialysate_albumin_indoxylsulfate_slab33 + rxndb33
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab34) <- qdf34 * circuit_dialysate_albumin_indoxylsulfate_slab35 - qdf33 * circuit_dialysate_albumin_indoxylsulfate_slab34 + rxndb34
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab35) <- qdf35 * circuit_dialysate_albumin_indoxylsulfate_slab36 - qdf34 * circuit_dialysate_albumin_indoxylsulfate_slab35 + rxndb35
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab36) <- qdf36 * circuit_dialysate_albumin_indoxylsulfate_slab37 - qdf35 * circuit_dialysate_albumin_indoxylsulfate_slab36 + rxndb36
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab37) <- qdf37 * circuit_dialysate_albumin_indoxylsulfate_slab38 - qdf36 * circuit_dialysate_albumin_indoxylsulfate_slab37 + rxndb37
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab38) <- qdf38 * circuit_dialysate_albumin_indoxylsulfate_slab39 - qdf37 * circuit_dialysate_albumin_indoxylsulfate_slab38 + rxndb38
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab39) <- qdf39 * circuit_dialysate_albumin_indoxylsulfate_slab40 - qdf38 * circuit_dialysate_albumin_indoxylsulfate_slab39 + rxndb39
    d/dt(circuit_dialysate_albumin_indoxylsulfate_slab40) <- qdf40 * 0 - qdf39 * circuit_dialysate_albumin_indoxylsulfate_slab40 + rxndb40

    # Body compartments, Equations 38-41 in mass form (states are umol).
    rxnisa <- kon * cisa * cisp - koffa * cispa
    rxnisb <- kon * cisb * cisp - koffb * cispb
    rxnpla <- kon * cpla * cplp - koffa * cplpa
    rxnplb <- kon * cplb * cplp - koffb * cplpb
    d/dt(intracellular_pcresylsulfate) <- gena - kic * (cica - cisa)
    d/dt(intracellular_indoxylsulfate) <- genb - kic * (cicb - cisb)
    d/dt(interstitial_pcresylsulfate) <- -rxnisa * vis + kic * (cica - cisa) - kis * (cisa - cpla) - quf / (vpl + vis) * interstitial_pcresylsulfate
    d/dt(interstitial_indoxylsulfate) <- -rxnisb * vis + kic * (cicb - cisb) - kis * (cisb - cplb) - quf / (vpl + vis) * interstitial_indoxylsulfate
    d/dt(interstitial_albumin_pcresylsulfate) <- rxnisa * vis
    d/dt(interstitial_albumin_indoxylsulfate) <- rxnisb * vis
    d/dt(plasma_pcresylsulfate) <- -rxnpla * vpl - qp * cpla + (qp - quf) * circuit_plasma_pcresylsulfate_slab40 + kis * (cisa - cpla) + quf / (vpl + vis) * interstitial_pcresylsulfate
    d/dt(plasma_indoxylsulfate) <- -rxnplb * vpl - qp * cplb + (qp - quf) * circuit_plasma_indoxylsulfate_slab40 + kis * (cisb - cplb) + quf / (vpl + vis) * interstitial_indoxylsulfate
    d/dt(plasma_albumin) <- -(rxnpla + rxnplb) * vpl - qp * cplp + (qp - quf) * circuit_plasma_albumin_slab40
    d/dt(plasma_albumin_pcresylsulfate) <- rxnpla * vpl - qp * cplpa + (qp - quf) * circuit_plasma_albumin_pcresylsulfate_slab40
    d/dt(plasma_albumin_indoxylsulfate) <- rxnplb * vpl - qp * cplpb + (qp - quf) * circuit_plasma_albumin_indoxylsulfate_slab40

    # Cumulative total (free plus bound) toxin the dialyzer takes out of the
    # body: the net removal of Equation 10, counted on the plasma side.
    d/dt(dialysate_pcresylsulfate) <- qp * (cpla + cplpa) - (qp - quf) * (circuit_plasma_pcresylsulfate_slab40 + circuit_plasma_albumin_pcresylsulfate_slab40)
    d/dt(dialysate_indoxylsulfate) <- qp * (cplb + cplpb) - (qp - quf) * (circuit_plasma_indoxylsulfate_slab40 + circuit_plasma_albumin_indoxylsulfate_slab40)

    # Reported quantities.
    Cplasma_pcresylsulfate <- cpla + cplpa
    Cplasma_indoxylsulfate <- cplb + cplpb
    # Equation 31: the free fraction of each toxin in plasma.
    fu_plasma_pcresylsulfate <- cpla / (cpla + cplpa)
    fu_plasma_indoxylsulfate <- cplb / (cplb + cplpb)
    mass_body_pcresylsulfate <- intracellular_pcresylsulfate + interstitial_pcresylsulfate + interstitial_albumin_pcresylsulfate + plasma_pcresylsulfate + plasma_albumin_pcresylsulfate
    mass_body_indoxylsulfate <- intracellular_indoxylsulfate + interstitial_indoxylsulfate + interstitial_albumin_indoxylsulfate + plasma_indoxylsulfate + plasma_albumin_indoxylsulfate
    # Device removal ratio, Equation 9: the single-pass fraction of the total
    # toxin entering the dialyzer that does not return to the body.
    drr_pcresylsulfate <- 1 - (qp - quf) / qp * (circuit_plasma_pcresylsulfate_slab40 + circuit_plasma_albumin_pcresylsulfate_slab40) / (cpla + cplpa)
    drr_indoxylsulfate <- 1 - (qp - quf) / qp * (circuit_plasma_indoxylsulfate_slab40 + circuit_plasma_albumin_indoxylsulfate_slab40) / (cplb + cplpb)

    # Initial state, Supplement S3b. Free toxin is at the same concentration in
    # all three body compartments and in the dialyzer plasma channel; plasma and
    # interstitium carry the same accessible albumin in binding equilibrium
    # (Equations 32-33) and the intracellular compartment has none. This
    # reproduces the paper's "body initially contains about 0.66 g of IS"
    # (Figure 4a). The dialysate side starts toxin-free (Supplement S5).
    calb <- rbase_albumin / (1 + kassoca * rbase_pcresylsulfate + kassocb * rbase_indoxylsulfate)
    cpa0 <- kassoca * rbase_pcresylsulfate * calb
    cpb0 <- kassocb * rbase_indoxylsulfate * calb
    circuit_plasma_pcresylsulfate_slab1(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab1(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab1(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab1(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab1(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab2(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab2(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab2(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab2(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab2(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab3(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab3(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab3(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab3(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab3(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab4(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab4(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab4(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab4(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab4(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab5(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab5(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab5(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab5(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab5(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab6(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab6(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab6(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab6(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab6(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab7(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab7(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab7(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab7(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab7(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab8(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab8(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab8(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab8(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab8(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab9(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab9(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab9(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab9(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab9(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab10(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab10(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab10(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab10(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab10(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab11(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab11(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab11(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab11(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab11(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab12(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab12(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab12(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab12(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab12(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab13(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab13(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab13(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab13(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab13(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab14(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab14(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab14(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab14(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab14(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab15(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab15(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab15(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab15(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab15(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab16(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab16(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab16(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab16(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab16(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab17(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab17(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab17(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab17(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab17(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab18(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab18(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab18(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab18(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab18(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab19(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab19(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab19(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab19(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab19(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab20(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab20(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab20(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab20(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab20(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab21(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab21(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab21(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab21(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab21(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab22(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab22(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab22(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab22(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab22(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab23(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab23(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab23(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab23(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab23(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab24(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab24(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab24(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab24(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab24(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab25(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab25(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab25(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab25(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab25(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab26(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab26(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab26(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab26(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab26(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab27(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab27(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab27(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab27(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab27(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab28(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab28(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab28(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab28(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab28(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab29(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab29(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab29(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab29(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab29(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab30(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab30(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab30(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab30(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab30(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab31(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab31(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab31(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab31(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab31(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab32(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab32(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab32(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab32(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab32(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab33(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab33(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab33(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab33(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab33(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab34(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab34(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab34(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab34(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab34(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab35(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab35(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab35(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab35(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab35(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab36(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab36(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab36(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab36(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab36(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab37(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab37(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab37(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab37(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab37(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab38(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab38(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab38(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab38(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab38(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab39(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab39(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab39(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab39(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab39(0) <- cpb0
    circuit_plasma_pcresylsulfate_slab40(0) <- rbase_pcresylsulfate
    circuit_plasma_indoxylsulfate_slab40(0) <- rbase_indoxylsulfate
    circuit_plasma_albumin_slab40(0) <- calb
    circuit_plasma_albumin_pcresylsulfate_slab40(0) <- cpa0
    circuit_plasma_albumin_indoxylsulfate_slab40(0) <- cpb0
    circuit_dialysate_albumin_slab1(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab2(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab3(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab4(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab5(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab6(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab7(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab8(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab9(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab10(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab11(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab12(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab13(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab14(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab15(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab16(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab17(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab18(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab19(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab20(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab21(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab22(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab23(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab24(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab25(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab26(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab27(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab28(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab29(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab30(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab31(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab32(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab33(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab34(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab35(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab36(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab37(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab38(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab39(0) <- conc_albumin_dialysate
    circuit_dialysate_albumin_slab40(0) <- conc_albumin_dialysate
    intracellular_pcresylsulfate(0) <- rbase_pcresylsulfate * v_intracellular
    intracellular_indoxylsulfate(0) <- rbase_indoxylsulfate * v_intracellular
    interstitial_pcresylsulfate(0) <- rbase_pcresylsulfate * v_interstitial
    interstitial_indoxylsulfate(0) <- rbase_indoxylsulfate * v_interstitial
    interstitial_albumin_pcresylsulfate(0) <- cpa0 * v_interstitial
    interstitial_albumin_indoxylsulfate(0) <- cpb0 * v_interstitial
    plasma_pcresylsulfate(0) <- rbase_pcresylsulfate * v_plasma
    plasma_indoxylsulfate(0) <- rbase_indoxylsulfate * v_plasma
    plasma_albumin(0) <- calb * v_plasma
    plasma_albumin_pcresylsulfate(0) <- cpa0 * v_plasma
    plasma_albumin_indoxylsulfate(0) <- cpb0 * v_plasma
  })
}
