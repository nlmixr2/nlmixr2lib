Weddell_2021_trastuzumabEmtansine_qsp <- function() {
  description <- paste(
    "QSP. RECORD OF THE DEPOSITED MODEL CODE; DOES NOT REPRODUCE THE PUBLISHED EFFICACY RESULTS.",
    "Human minimal PBPK + 14-point Krogh cylinder + radial Simeoni tumour growth inhibition model for",
    "ado-trastuzumab emtansine (T-DM1) in HER2-positive metastatic breast cancer (Weddell 2021).",
    "Plasma, tight tissue, leaky tissue, lymph and tumour-vascular amounts (minimal PBPK, Michaelis-Menten",
    "plasma elimination) feed a Krogh cylinder discretised radially into 14 points 5 um apart between the",
    "capillary wall and the Krogh radius; at each point free ADC diffuses, binds HER2, is internalised and",
    "releases DM1, which kills proliferating cells through a three-stage transit chain, and the HER2",
    "synthesis rate scales with the local tumour mass.",
    "Structure is a one-to-one port of the authors' SBML export (Supplementary Material, ADCKrogh.xml);",
    "parameter values are Table S1 where Table S1 prints them and the SBML file elsewhere.",
    "The deposited structure has no linker-deconjugation clearance and no unconjugated-antibody species,",
    "both described in the paper, and with any parameter set tried it predicts a near-100% response rate",
    "at 3.6 mg/kg Q3W (published 41.6%) and a reversed dose-fractionation ordering; see the vignette."
  )
  reference <- paste(
    "Weddell J, Chiney MS, Bhatnagar S, Gibbs JP, Shebley M. Mechanistic Modeling of Intra-Tumor",
    "Spatial Distribution of Antibody-Drug Conjugates: Insights into Dosing Strategies in Oncology.",
    "Clin Transl Sci. 2021;14(1):395-404. doi:10.1111/cts.12892."
  )
  vignette <- "Weddell_2021_trastuzumabEmtansine"
  units <- list(
    time = "h",
    dosing = "nmol (T-DM1 antibody)",
    concentration = "nM (plasma ADC, Cc); tumour species in nM per radial point; tumour mass in g"
  )
  dosing <- "central"

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    disease_state = "HER2-positive metastatic breast cancer (virtual patients)",
    dose_range = "T-DM1 0.3-4.8 mg/kg IV Q3W (PK calibration, TDM3569g); 3.6 mg/kg Q3W (efficacy calibration, EMILIA; verification, MARIANNE); generalised ADC 40 mg per 4 weeks fractionated QW-Q4W (sensitivity analyses)",
    regions = "multinational clinical trials (TDM3569g, EMILIA, MARIANNE)",
    notes = "Simulation model, not fitted to individual data. PK clearance parameters were fitted to the mean Cmax and AUC of the TDM3569g dose-escalation study (Girish 2012; 15 patients at 3.6 mg/kg) and Emax to the EMILIA overall response rate; virtual patients vary parameters per Table S1 (Population Simulation Variability column) or per the Supplementary Methods (Model verification)."
  )

  paper_specific_parameters <- c(
    "diffusivity_adc",
    "step_radial",
    "lymph_ratio",
    "n_radial_points",
    "tumor_mass0",
    "vleaky",
    "vtight",
    "perm_capillary_adc"
  )

  compartmentData <- list(
    central = list(
      analyte = "T-DM1 (conjugated antibody) in plasma",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    tight = list(
      analyte = "T-DM1 in lumped tight tissues (muscle, skin, adipose, bone, brain)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    leaky = list(
      analyte = "T-DM1 in lumped leaky tissues (heart, kidney, liver, intestines, pancreas, spleen, other)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    lymph = list(analyte = "T-DM1 in lymph", units = "nmol", specimen = "lymph", verified = TRUE),
    vp_tumor = list(
      analyte = "T-DM1 in the tumour vascular space",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_slab0_unbound = list(
      analyte = "T-DM1 that has permeated the capillary wall (SBML boundary species ADC_Capillary_BC; integrates the permeation flux)",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_slab1_unbound = list(
      analyte = "free T-DM1 in tumour interstitium, radial point 1",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_slab1_unbound = list(
      analyte = "free cell-surface HER2, radial point 1",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_slab1_bound = list(
      analyte = "HER2-bound T-DM1, radial point 1",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_slab1 = list(
      analyte = "internalised T-DM1 (source of intracellular DM1), radial point 1",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    cycling_cells_slab1 = list(
      analyte = "proliferating tumour cells, radial point 1",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells_slab1 = list(
      analyte = "damaged tumour cells (transit stage 1), radial point 1",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    dying_cells_slab1 = list(
      analyte = "dying tumour cells (transit stage 2), radial point 1",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    nearly_dead_cells_slab1 = list(
      analyte = "nearly dead tumour cells (transit stage 3), radial point 1",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_slab2_unbound = list(
      analyte = "free T-DM1 in tumour interstitium, radial point 2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_slab2_unbound = list(
      analyte = "free cell-surface HER2, radial point 2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_slab2_bound = list(
      analyte = "HER2-bound T-DM1, radial point 2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_slab2 = list(
      analyte = "internalised T-DM1 (source of intracellular DM1), radial point 2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    cycling_cells_slab2 = list(
      analyte = "proliferating tumour cells, radial point 2",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells_slab2 = list(
      analyte = "damaged tumour cells (transit stage 1), radial point 2",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    dying_cells_slab2 = list(
      analyte = "dying tumour cells (transit stage 2), radial point 2",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    nearly_dead_cells_slab2 = list(
      analyte = "nearly dead tumour cells (transit stage 3), radial point 2",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_slab3_unbound = list(
      analyte = "free T-DM1 in tumour interstitium, radial point 3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_slab3_unbound = list(
      analyte = "free cell-surface HER2, radial point 3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_slab3_bound = list(
      analyte = "HER2-bound T-DM1, radial point 3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_slab3 = list(
      analyte = "internalised T-DM1 (source of intracellular DM1), radial point 3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    cycling_cells_slab3 = list(
      analyte = "proliferating tumour cells, radial point 3",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells_slab3 = list(
      analyte = "damaged tumour cells (transit stage 1), radial point 3",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    dying_cells_slab3 = list(
      analyte = "dying tumour cells (transit stage 2), radial point 3",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    nearly_dead_cells_slab3 = list(
      analyte = "nearly dead tumour cells (transit stage 3), radial point 3",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_slab4_unbound = list(
      analyte = "free T-DM1 in tumour interstitium, radial point 4",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_slab4_unbound = list(
      analyte = "free cell-surface HER2, radial point 4",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_slab4_bound = list(
      analyte = "HER2-bound T-DM1, radial point 4",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_slab4 = list(
      analyte = "internalised T-DM1 (source of intracellular DM1), radial point 4",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    cycling_cells_slab4 = list(
      analyte = "proliferating tumour cells, radial point 4",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells_slab4 = list(
      analyte = "damaged tumour cells (transit stage 1), radial point 4",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    dying_cells_slab4 = list(
      analyte = "dying tumour cells (transit stage 2), radial point 4",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    nearly_dead_cells_slab4 = list(
      analyte = "nearly dead tumour cells (transit stage 3), radial point 4",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_slab5_unbound = list(
      analyte = "free T-DM1 in tumour interstitium, radial point 5",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_slab5_unbound = list(
      analyte = "free cell-surface HER2, radial point 5",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_slab5_bound = list(
      analyte = "HER2-bound T-DM1, radial point 5",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_slab5 = list(
      analyte = "internalised T-DM1 (source of intracellular DM1), radial point 5",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    cycling_cells_slab5 = list(
      analyte = "proliferating tumour cells, radial point 5",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells_slab5 = list(
      analyte = "damaged tumour cells (transit stage 1), radial point 5",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    dying_cells_slab5 = list(
      analyte = "dying tumour cells (transit stage 2), radial point 5",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    nearly_dead_cells_slab5 = list(
      analyte = "nearly dead tumour cells (transit stage 3), radial point 5",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_slab6_unbound = list(
      analyte = "free T-DM1 in tumour interstitium, radial point 6",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_slab6_unbound = list(
      analyte = "free cell-surface HER2, radial point 6",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_slab6_bound = list(
      analyte = "HER2-bound T-DM1, radial point 6",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_slab6 = list(
      analyte = "internalised T-DM1 (source of intracellular DM1), radial point 6",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    cycling_cells_slab6 = list(
      analyte = "proliferating tumour cells, radial point 6",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells_slab6 = list(
      analyte = "damaged tumour cells (transit stage 1), radial point 6",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    dying_cells_slab6 = list(
      analyte = "dying tumour cells (transit stage 2), radial point 6",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    nearly_dead_cells_slab6 = list(
      analyte = "nearly dead tumour cells (transit stage 3), radial point 6",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_slab7_unbound = list(
      analyte = "free T-DM1 in tumour interstitium, radial point 7",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_slab7_unbound = list(
      analyte = "free cell-surface HER2, radial point 7",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_slab7_bound = list(
      analyte = "HER2-bound T-DM1, radial point 7",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_slab7 = list(
      analyte = "internalised T-DM1 (source of intracellular DM1), radial point 7",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    cycling_cells_slab7 = list(
      analyte = "proliferating tumour cells, radial point 7",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells_slab7 = list(
      analyte = "damaged tumour cells (transit stage 1), radial point 7",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    dying_cells_slab7 = list(
      analyte = "dying tumour cells (transit stage 2), radial point 7",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    nearly_dead_cells_slab7 = list(
      analyte = "nearly dead tumour cells (transit stage 3), radial point 7",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_slab8_unbound = list(
      analyte = "free T-DM1 in tumour interstitium, radial point 8",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_slab8_unbound = list(
      analyte = "free cell-surface HER2, radial point 8",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_slab8_bound = list(
      analyte = "HER2-bound T-DM1, radial point 8",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_slab8 = list(
      analyte = "internalised T-DM1 (source of intracellular DM1), radial point 8",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    cycling_cells_slab8 = list(
      analyte = "proliferating tumour cells, radial point 8",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells_slab8 = list(
      analyte = "damaged tumour cells (transit stage 1), radial point 8",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    dying_cells_slab8 = list(
      analyte = "dying tumour cells (transit stage 2), radial point 8",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    nearly_dead_cells_slab8 = list(
      analyte = "nearly dead tumour cells (transit stage 3), radial point 8",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_slab9_unbound = list(
      analyte = "free T-DM1 in tumour interstitium, radial point 9",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_slab9_unbound = list(
      analyte = "free cell-surface HER2, radial point 9",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_slab9_bound = list(
      analyte = "HER2-bound T-DM1, radial point 9",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_slab9 = list(
      analyte = "internalised T-DM1 (source of intracellular DM1), radial point 9",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    cycling_cells_slab9 = list(
      analyte = "proliferating tumour cells, radial point 9",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells_slab9 = list(
      analyte = "damaged tumour cells (transit stage 1), radial point 9",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    dying_cells_slab9 = list(
      analyte = "dying tumour cells (transit stage 2), radial point 9",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    nearly_dead_cells_slab9 = list(
      analyte = "nearly dead tumour cells (transit stage 3), radial point 9",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_slab10_unbound = list(
      analyte = "free T-DM1 in tumour interstitium, radial point 10",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_slab10_unbound = list(
      analyte = "free cell-surface HER2, radial point 10",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_slab10_bound = list(
      analyte = "HER2-bound T-DM1, radial point 10",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_slab10 = list(
      analyte = "internalised T-DM1 (source of intracellular DM1), radial point 10",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    cycling_cells_slab10 = list(
      analyte = "proliferating tumour cells, radial point 10",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells_slab10 = list(
      analyte = "damaged tumour cells (transit stage 1), radial point 10",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    dying_cells_slab10 = list(
      analyte = "dying tumour cells (transit stage 2), radial point 10",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    nearly_dead_cells_slab10 = list(
      analyte = "nearly dead tumour cells (transit stage 3), radial point 10",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_slab11_unbound = list(
      analyte = "free T-DM1 in tumour interstitium, radial point 11",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_slab11_unbound = list(
      analyte = "free cell-surface HER2, radial point 11",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_slab11_bound = list(
      analyte = "HER2-bound T-DM1, radial point 11",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_slab11 = list(
      analyte = "internalised T-DM1 (source of intracellular DM1), radial point 11",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    cycling_cells_slab11 = list(
      analyte = "proliferating tumour cells, radial point 11",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells_slab11 = list(
      analyte = "damaged tumour cells (transit stage 1), radial point 11",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    dying_cells_slab11 = list(
      analyte = "dying tumour cells (transit stage 2), radial point 11",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    nearly_dead_cells_slab11 = list(
      analyte = "nearly dead tumour cells (transit stage 3), radial point 11",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_slab12_unbound = list(
      analyte = "free T-DM1 in tumour interstitium, radial point 12",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_slab12_unbound = list(
      analyte = "free cell-surface HER2, radial point 12",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_slab12_bound = list(
      analyte = "HER2-bound T-DM1, radial point 12",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_slab12 = list(
      analyte = "internalised T-DM1 (source of intracellular DM1), radial point 12",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    cycling_cells_slab12 = list(
      analyte = "proliferating tumour cells, radial point 12",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells_slab12 = list(
      analyte = "damaged tumour cells (transit stage 1), radial point 12",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    dying_cells_slab12 = list(
      analyte = "dying tumour cells (transit stage 2), radial point 12",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    nearly_dead_cells_slab12 = list(
      analyte = "nearly dead tumour cells (transit stage 3), radial point 12",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_slab13_unbound = list(
      analyte = "free T-DM1 in tumour interstitium, radial point 13",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_slab13_unbound = list(
      analyte = "free cell-surface HER2, radial point 13",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_slab13_bound = list(
      analyte = "HER2-bound T-DM1, radial point 13",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_slab13 = list(
      analyte = "internalised T-DM1 (source of intracellular DM1), radial point 13",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    cycling_cells_slab13 = list(
      analyte = "proliferating tumour cells, radial point 13",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells_slab13 = list(
      analyte = "damaged tumour cells (transit stage 1), radial point 13",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    dying_cells_slab13 = list(
      analyte = "dying tumour cells (transit stage 2), radial point 13",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    nearly_dead_cells_slab13 = list(
      analyte = "nearly dead tumour cells (transit stage 3), radial point 13",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_slab14_unbound = list(
      analyte = "free T-DM1 in tumour interstitium, radial point 14",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_slab14_unbound = list(
      analyte = "free cell-surface HER2, radial point 14",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_slab14_bound = list(
      analyte = "HER2-bound T-DM1, radial point 14",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_slab14 = list(
      analyte = "internalised T-DM1 (source of intracellular DM1), radial point 14",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    cycling_cells_slab14 = list(
      analyte = "proliferating tumour cells, radial point 14",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells_slab14 = list(
      analyte = "damaged tumour cells (transit stage 1), radial point 14",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    dying_cells_slab14 = list(
      analyte = "dying tumour cells (transit stage 2), radial point 14",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    nearly_dead_cells_slab14 = list(
      analyte = "nearly dead tumour cells (transit stage 3), radial point 14",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    )
  )

  ini({
    # Minimal PBPK (Table S1 where printed; volumes, flows and the lymph
    # flow ratio appear only in the SBML file).
    q_tumor <- fixed(0.0035); label("Tumour blood flow per gram of tumour Q (mL/g/s)") # Table S1 'Q' = 0.0035 mL/g/s, Fixed
    reflection_vascular_tight <- fixed(0.95); label("Tight-tissue vascular reflection coefficient Zt (unitless)") # Table S1 'Zt' = 0.95
    reflection_vascular_leaky <- fixed(0.90); label("Leaky-tissue vascular reflection coefficient Zl (unitless)") # Table S1 'Zl' = 0.90
    reflection_lymph <- fixed(0.20); label("Lymphatic reflection coefficient Zlm (unitless)") # Table S1 'Zlm' = 0.20
    v_plasma <- fixed(3.126); label("Plasma volume (L)") # SBML compartment 'Plasma' = 3.126 L
    vtight <- fixed(58.566); label("Tight-tissue volume (L)") # SBML compartment 'Tight' = 58.566 L
    vleaky <- fixed(8.926); label("Leaky-tissue volume (L)") # SBML compartment 'Leaky' = 8.926 L
    v_lymph <- fixed(0.274); label("Lymph volume (L)") # SBML compartment 'Lymph' = 0.274 L
    q_tight0 <- fixed(80.372); label("Tight-tissue plasma flow before tumour-flow correction (L/h)") # SBML rule 'Qt = 80.372 - 0.5*(Qtm - Qtm_initial)'
    q_leaky0 <- fixed(97.519); label("Leaky-tissue plasma flow before tumour-flow correction (L/h)") # SBML rule 'Ql = 97.519 - 0.5*(Qtm - Qtm_initial)'
    q_tumor0 <- fixed(0.063); label("Tumour plasma flow at the baseline tumour mass (L/h)") # SBML parameter 'Qtm_initial' = 0.063 L/h
    lymph_ratio <- fixed(500); label("Ratio of plasma flow to lymph flow for every tissue (unitless)") # SBML rules 'Qtlm = Qt/500', 'Qllm = Ql/500', 'Qtmlm = Qtm/500'
    fvasc_tumor <- fixed(0.07); label("Tumour vascular volume per gram of tumour (mL/g)") # SBML rule 'Tumor_Vascular = 0.07*wt/1000'
    # Plasma elimination. The paper fitted Vmax and Km to the TDM3569g mean
    # Cmax / AUC but prints neither value; these are the SBML values.
    lvmax <- log(7.0); label("Maximum Michaelis-Menten plasma elimination rate of T-DM1 (nmol/h)") # SBML parameter 'Vmax' = 7 nmol/h (not printed in the paper)
    lkm <- log(50.0); label("Plasma T-DM1 concentration at half-maximal elimination (nM)") # SBML parameter 'Km' = 50 nM (not printed in the paper)

    # ADC and HER2 (Table S1).
    mdar <- fixed(3.5); label("Drug-to-antibody ratio, DM1 molecules per antibody (unitless)") # Table S1 'DAR' = 3.5
    kon <- fixed(2.56); label("T-DM1-HER2 association rate constant (1/nM/h)") # Table S1 'k_on' = 2.56 nM-1 h-1
    koff <- fixed(1.28); label("T-DM1-HER2 dissociation rate constant (1/h)") # Table S1 'k_off' = 1.28 h-1 (KD = 0.5 nM)
    rbase_target <- fixed(17000); label("Baseline total HER2 concentration per radial point (nM)") # SBML parameter 'Ag_initial' = 17000 nM; Table S1 'Ag_initial' = 10^6 receptors/cell (conversion not stated)
    kint <- fixed(0.1188); label("Internalisation rate constant of HER2-bound T-DM1 (1/h)") # Table S1 'k_int' = 0.1188 h-1 (SBML 0.12)
    kdeg <- fixed(0.1188); label("Degradation rate constant of free HER2 (1/h)") # Table S1 'k_deg' = 0.1188 h-1, 'Same as internalization rate' (SBML 0.12)
    kdeg_adc_internal <- fixed(0.033); label("Degradation rate constant of internalised T-DM1, releasing DM1 (1/h)") # Table S1 'k_loss' = 0.033 h-1

    # Krogh cylinder (Table S1; SI units as in the SBML file).
    diffusivity_adc <- fixed(3.6e-8); label("T-DM1 diffusivity in tumour interstitium (m^2/h)") # Table S1 'D' = 3.6e-8 m2 h-1
    perm_capillary_adc <- fixed(7.2e-5); label("T-DM1 capillary permeability (m/h)") # Table S1 'P' = 7.2e-5 m h-1
    void_frac <- fixed(0.24); label("Tumour void volume fraction available to T-DM1 (unitless)") # Table S1 'epsilon' = 0.24
    r_krogh <- fixed(7.8e-5); label("Krogh cylinder radius (m)") # Table S1 'R_Krogh' = 78 um
    r_capillary <- fixed(8e-6); label("Capillary radius (m)") # Table S1 'R_capillary' = 8 um
    step_radial <- fixed(5e-6); label("Distance between radial points (m)") # Table S1 'dR' = 5 um
    n_radial_points <- fixed(14); label("Number of radial points; normalises the per-point tumour mass (unitless)") # Table S1 'Nr' = 14

    # Radial Simeoni tumour growth inhibition (Table S1).
    tumor_mass0 <- fixed(5); label("Baseline tumour mass, spread evenly over the radial points (g)") # Table S1 'Tumormass' = 5 g
    kgrow <- fixed(1.8e-4); label("Tumour exponential growth rate L0 (1/h)") # Table S1 'L0' = 1.8e-4 h-1 (SBML 0.00117)
    kgrow_linear <- fixed(4.583e-5); label("Tumour linear growth rate L1 per radial point (g/h)") # Table S1 'L1' = 4.583e-5 g h-1 (SBML 4.58e-5)
    pow_growth_switch <- fixed(20); label("Exponential-to-linear growth switch exponent (unitless)") # Table S1 'psi' = 20
    kkill <- fixed(2.08e-5); label("DM1 tumour-cell kill rate scale (1/h)") # Table S1 'k_kill' = 2.08e-5 (printed nM-1 h-1; 1/h in the SBML and dimensionally)
    emax <- 50; label("Maximal DM1 kill multiplier Emax (unitless)") # Table S1 'Emax' = 50, fit to clinical ORR (SBML 75)
    ic50 <- fixed(1.6); label("Intracellular DM1 concentration at half-maximal kill IC50 (nM)") # Table S1 'IC50' = 1.6 nM (SBML 'EC50' = 1.12)
    ktr <- fixed(0.003542); label("Damaged-cell transit rate constant (1/h)") # Table S1 'k_transit' = 0.003542 h-1 (SBML 0.00354)
  })
  model({
    vmax <- exp(lvmax)
    km <- exp(lkm)

    # Radial tumour mass w_i (SBML rules w_1..w_14) and total tumour mass.
    w_slab1 <- cycling_cells_slab1 + damaged_cells_slab1 + dying_cells_slab1 + nearly_dead_cells_slab1
    w_slab2 <- cycling_cells_slab2 + damaged_cells_slab2 + dying_cells_slab2 + nearly_dead_cells_slab2
    w_slab3 <- cycling_cells_slab3 + damaged_cells_slab3 + dying_cells_slab3 + nearly_dead_cells_slab3
    w_slab4 <- cycling_cells_slab4 + damaged_cells_slab4 + dying_cells_slab4 + nearly_dead_cells_slab4
    w_slab5 <- cycling_cells_slab5 + damaged_cells_slab5 + dying_cells_slab5 + nearly_dead_cells_slab5
    w_slab6 <- cycling_cells_slab6 + damaged_cells_slab6 + dying_cells_slab6 + nearly_dead_cells_slab6
    w_slab7 <- cycling_cells_slab7 + damaged_cells_slab7 + dying_cells_slab7 + nearly_dead_cells_slab7
    w_slab8 <- cycling_cells_slab8 + damaged_cells_slab8 + dying_cells_slab8 + nearly_dead_cells_slab8
    w_slab9 <- cycling_cells_slab9 + damaged_cells_slab9 + dying_cells_slab9 + nearly_dead_cells_slab9
    w_slab10 <- cycling_cells_slab10 + damaged_cells_slab10 + dying_cells_slab10 + nearly_dead_cells_slab10
    w_slab11 <- cycling_cells_slab11 + damaged_cells_slab11 + dying_cells_slab11 + nearly_dead_cells_slab11
    w_slab12 <- cycling_cells_slab12 + damaged_cells_slab12 + dying_cells_slab12 + nearly_dead_cells_slab12
    w_slab13 <- cycling_cells_slab13 + damaged_cells_slab13 + dying_cells_slab13 + nearly_dead_cells_slab13
    w_slab14 <- cycling_cells_slab14 + damaged_cells_slab14 + dying_cells_slab14 + nearly_dead_cells_slab14
    tumor_vol <- w_slab1 + w_slab2 + w_slab3 + w_slab4 + w_slab5 + w_slab6 + w_slab7 + w_slab8 + w_slab9 + w_slab10 + w_slab11 + w_slab12 + w_slab13 + w_slab14

    # Tumour-dependent flows and volume (SBML rules). Tumour plasma flow is
    # taken equally from tight and leaky tissue; every lymph flow is the
    # tissue plasma flow divided by lymph_ratio.
    vtv <- fvasc_tumor * tumor_vol / 1000
    qtm <- q_tumor * tumor_vol * 3600 / 1000
    qtmlm <- qtm / lymph_ratio
    qt <- q_tight0 - 0.5 * (qtm - q_tumor0)
    ql <- q_leaky0 - 0.5 * (qtm - q_tumor0)
    qtlm <- qt / lymph_ratio
    qllm <- ql / lymph_ratio
    qlm <- qtlm + qllm + qtmlm
    kperm <- 2 * perm_capillary_adc * r_capillary / r_krogh^2

    c_plasma <- central / v_plasma
    c_tight <- tight / vtight
    c_leaky <- leaky / vleaky
    c_lymph <- lymph / v_lymph
    c_vtumor <- vp_tumor / vtv
    # The capillary-wall boundary species lives in a compartment whose size
    # equals the tumour vascular volume.
    c_capwall <- adc_slab0_unbound / vtv

    # Minimal PBPK (SBML reactions 1-12). The printed plasma equation also has
    # a CL_deconj term and tissue deconjugation; the SBML file has neither.
    d/dt(central) <- -(1 - reflection_vascular_leaky) * ql * c_plasma + (ql - qllm) * c_leaky -
      (1 - reflection_vascular_tight) * qt * c_plasma + (qt - qtlm) * c_tight + qlm * c_lymph -
      qtm * c_plasma + (qtm - qtmlm) * c_vtumor - vmax * c_plasma / (km + c_plasma)
    d/dt(tight) <- (1 - reflection_vascular_tight) * qt * c_plasma - (1 - reflection_lymph) * qtlm * c_tight - (qt - qtlm) * c_tight
    d/dt(leaky) <- (1 - reflection_vascular_leaky) * ql * c_plasma - (1 - reflection_lymph) * qllm * c_leaky - (ql - qllm) * c_leaky
    d/dt(lymph) <- (1 - reflection_lymph) * (qtlm * c_tight + qllm * c_leaky) - qlm * c_lymph
    # Capillary permeation (Eq S1 as coded): flux into the boundary species,
    # which then feeds radial point 1 without being depleted by it.
    d/dt(vp_tumor) <- qtm * c_plasma - (qtm - qtmlm) * c_vtumor - kperm * (c_vtumor - adc_slab1_unbound / void_frac) * vtv
    d/dt(adc_slab0_unbound) <- kperm * (c_vtumor - adc_slab1_unbound / void_frac) * vtv

    # Every tumour species except the proliferating cells starts at zero, as
    # in the SBML file; free HER2 therefore rises to ag0 over the first hours.

    # Radial point 1: r = rcap + 1 * dr; diffusion scaled by the boundary compartment volume as in SBML reaction 13
    diff_slab1 <- vtv * diffusivity_adc * ((c_capwall - 2 * adc_slab1_unbound + adc_slab2_unbound) / step_radial^2 + (adc_slab2_unbound - c_capwall) / (2 * step_radial * (r_capillary + 1 * step_radial)))
    bind_slab1 <- kon * adc_slab1_unbound * target_slab1_unbound / void_frac - koff * adc_slab1_bound
    kill_slab1 <- kkill * (emax * mdar * adc_internal_slab1 / (ic50 + mdar * adc_internal_slab1)) * cycling_cells_slab1
    d/dt(adc_slab1_unbound) <- diff_slab1 - bind_slab1
    d/dt(target_slab1_unbound) <- kint * rbase_target * w_slab1 / (tumor_mass0 / n_radial_points) - kdeg * target_slab1_unbound - bind_slab1
    d/dt(adc_slab1_bound) <- bind_slab1 - kint * adc_slab1_bound
    d/dt(adc_internal_slab1) <- kint * adc_slab1_bound - kdeg_adc_internal * adc_internal_slab1
    d/dt(cycling_cells_slab1) <- kgrow * cycling_cells_slab1 / (1 + (kgrow / kgrow_linear * w_slab1)^pow_growth_switch)^(1 / pow_growth_switch) - kill_slab1
    d/dt(damaged_cells_slab1) <- kill_slab1 - ktr * damaged_cells_slab1
    d/dt(dying_cells_slab1) <- ktr * (damaged_cells_slab1 - dying_cells_slab1)
    d/dt(nearly_dead_cells_slab1) <- ktr * (dying_cells_slab1 - nearly_dead_cells_slab1)
    cycling_cells_slab1(0) <- tumor_mass0 / n_radial_points

    # Radial point 2: r = rcap + 2 * dr
    diff_slab2 <- diffusivity_adc * ((adc_slab1_unbound - 2 * adc_slab2_unbound + adc_slab3_unbound) / step_radial^2 + (adc_slab3_unbound - adc_slab1_unbound) / (2 * step_radial * (r_capillary + 2 * step_radial)))
    bind_slab2 <- kon * adc_slab2_unbound * target_slab2_unbound / void_frac - koff * adc_slab2_bound
    kill_slab2 <- kkill * (emax * mdar * adc_internal_slab2 / (ic50 + mdar * adc_internal_slab2)) * cycling_cells_slab2
    d/dt(adc_slab2_unbound) <- diff_slab2 - bind_slab2
    d/dt(target_slab2_unbound) <- kint * rbase_target * w_slab2 / (tumor_mass0 / n_radial_points) - kdeg * target_slab2_unbound - bind_slab2
    d/dt(adc_slab2_bound) <- bind_slab2 - kint * adc_slab2_bound
    d/dt(adc_internal_slab2) <- kint * adc_slab2_bound - kdeg_adc_internal * adc_internal_slab2
    d/dt(cycling_cells_slab2) <- kgrow * cycling_cells_slab2 / (1 + (kgrow / kgrow_linear * w_slab2)^pow_growth_switch)^(1 / pow_growth_switch) - kill_slab2
    d/dt(damaged_cells_slab2) <- kill_slab2 - ktr * damaged_cells_slab2
    d/dt(dying_cells_slab2) <- ktr * (damaged_cells_slab2 - dying_cells_slab2)
    d/dt(nearly_dead_cells_slab2) <- ktr * (dying_cells_slab2 - nearly_dead_cells_slab2)
    cycling_cells_slab2(0) <- tumor_mass0 / n_radial_points

    # Radial point 3: r = rcap + 3 * dr
    diff_slab3 <- diffusivity_adc * ((adc_slab2_unbound - 2 * adc_slab3_unbound + adc_slab4_unbound) / step_radial^2 + (adc_slab4_unbound - adc_slab2_unbound) / (2 * step_radial * (r_capillary + 3 * step_radial)))
    bind_slab3 <- kon * adc_slab3_unbound * target_slab3_unbound / void_frac - koff * adc_slab3_bound
    kill_slab3 <- kkill * (emax * mdar * adc_internal_slab3 / (ic50 + mdar * adc_internal_slab3)) * cycling_cells_slab3
    d/dt(adc_slab3_unbound) <- diff_slab3 - bind_slab3
    d/dt(target_slab3_unbound) <- kint * rbase_target * w_slab3 / (tumor_mass0 / n_radial_points) - kdeg * target_slab3_unbound - bind_slab3
    d/dt(adc_slab3_bound) <- bind_slab3 - kint * adc_slab3_bound
    d/dt(adc_internal_slab3) <- kint * adc_slab3_bound - kdeg_adc_internal * adc_internal_slab3
    d/dt(cycling_cells_slab3) <- kgrow * cycling_cells_slab3 / (1 + (kgrow / kgrow_linear * w_slab3)^pow_growth_switch)^(1 / pow_growth_switch) - kill_slab3
    d/dt(damaged_cells_slab3) <- kill_slab3 - ktr * damaged_cells_slab3
    d/dt(dying_cells_slab3) <- ktr * (damaged_cells_slab3 - dying_cells_slab3)
    d/dt(nearly_dead_cells_slab3) <- ktr * (dying_cells_slab3 - nearly_dead_cells_slab3)
    cycling_cells_slab3(0) <- tumor_mass0 / n_radial_points

    # Radial point 4: r = rcap + 4 * dr
    diff_slab4 <- diffusivity_adc * ((adc_slab3_unbound - 2 * adc_slab4_unbound + adc_slab5_unbound) / step_radial^2 + (adc_slab5_unbound - adc_slab3_unbound) / (2 * step_radial * (r_capillary + 4 * step_radial)))
    bind_slab4 <- kon * adc_slab4_unbound * target_slab4_unbound / void_frac - koff * adc_slab4_bound
    kill_slab4 <- kkill * (emax * mdar * adc_internal_slab4 / (ic50 + mdar * adc_internal_slab4)) * cycling_cells_slab4
    d/dt(adc_slab4_unbound) <- diff_slab4 - bind_slab4
    d/dt(target_slab4_unbound) <- kint * rbase_target * w_slab4 / (tumor_mass0 / n_radial_points) - kdeg * target_slab4_unbound - bind_slab4
    d/dt(adc_slab4_bound) <- bind_slab4 - kint * adc_slab4_bound
    d/dt(adc_internal_slab4) <- kint * adc_slab4_bound - kdeg_adc_internal * adc_internal_slab4
    d/dt(cycling_cells_slab4) <- kgrow * cycling_cells_slab4 / (1 + (kgrow / kgrow_linear * w_slab4)^pow_growth_switch)^(1 / pow_growth_switch) - kill_slab4
    d/dt(damaged_cells_slab4) <- kill_slab4 - ktr * damaged_cells_slab4
    d/dt(dying_cells_slab4) <- ktr * (damaged_cells_slab4 - dying_cells_slab4)
    d/dt(nearly_dead_cells_slab4) <- ktr * (dying_cells_slab4 - nearly_dead_cells_slab4)
    cycling_cells_slab4(0) <- tumor_mass0 / n_radial_points

    # Radial point 5: r = rcap + 5 * dr
    diff_slab5 <- diffusivity_adc * ((adc_slab4_unbound - 2 * adc_slab5_unbound + adc_slab6_unbound) / step_radial^2 + (adc_slab6_unbound - adc_slab4_unbound) / (2 * step_radial * (r_capillary + 5 * step_radial)))
    bind_slab5 <- kon * adc_slab5_unbound * target_slab5_unbound / void_frac - koff * adc_slab5_bound
    kill_slab5 <- kkill * (emax * mdar * adc_internal_slab5 / (ic50 + mdar * adc_internal_slab5)) * cycling_cells_slab5
    d/dt(adc_slab5_unbound) <- diff_slab5 - bind_slab5
    d/dt(target_slab5_unbound) <- kint * rbase_target * w_slab5 / (tumor_mass0 / n_radial_points) - kdeg * target_slab5_unbound - bind_slab5
    d/dt(adc_slab5_bound) <- bind_slab5 - kint * adc_slab5_bound
    d/dt(adc_internal_slab5) <- kint * adc_slab5_bound - kdeg_adc_internal * adc_internal_slab5
    d/dt(cycling_cells_slab5) <- kgrow * cycling_cells_slab5 / (1 + (kgrow / kgrow_linear * w_slab5)^pow_growth_switch)^(1 / pow_growth_switch) - kill_slab5
    d/dt(damaged_cells_slab5) <- kill_slab5 - ktr * damaged_cells_slab5
    d/dt(dying_cells_slab5) <- ktr * (damaged_cells_slab5 - dying_cells_slab5)
    d/dt(nearly_dead_cells_slab5) <- ktr * (dying_cells_slab5 - nearly_dead_cells_slab5)
    cycling_cells_slab5(0) <- tumor_mass0 / n_radial_points

    # Radial point 6: r = rcap + 6 * dr
    diff_slab6 <- diffusivity_adc * ((adc_slab5_unbound - 2 * adc_slab6_unbound + adc_slab7_unbound) / step_radial^2 + (adc_slab7_unbound - adc_slab5_unbound) / (2 * step_radial * (r_capillary + 6 * step_radial)))
    bind_slab6 <- kon * adc_slab6_unbound * target_slab6_unbound / void_frac - koff * adc_slab6_bound
    kill_slab6 <- kkill * (emax * mdar * adc_internal_slab6 / (ic50 + mdar * adc_internal_slab6)) * cycling_cells_slab6
    d/dt(adc_slab6_unbound) <- diff_slab6 - bind_slab6
    d/dt(target_slab6_unbound) <- kint * rbase_target * w_slab6 / (tumor_mass0 / n_radial_points) - kdeg * target_slab6_unbound - bind_slab6
    d/dt(adc_slab6_bound) <- bind_slab6 - kint * adc_slab6_bound
    d/dt(adc_internal_slab6) <- kint * adc_slab6_bound - kdeg_adc_internal * adc_internal_slab6
    d/dt(cycling_cells_slab6) <- kgrow * cycling_cells_slab6 / (1 + (kgrow / kgrow_linear * w_slab6)^pow_growth_switch)^(1 / pow_growth_switch) - kill_slab6
    d/dt(damaged_cells_slab6) <- kill_slab6 - ktr * damaged_cells_slab6
    d/dt(dying_cells_slab6) <- ktr * (damaged_cells_slab6 - dying_cells_slab6)
    d/dt(nearly_dead_cells_slab6) <- ktr * (dying_cells_slab6 - nearly_dead_cells_slab6)
    cycling_cells_slab6(0) <- tumor_mass0 / n_radial_points

    # Radial point 7: r = rcap + 7 * dr
    diff_slab7 <- diffusivity_adc * ((adc_slab6_unbound - 2 * adc_slab7_unbound + adc_slab8_unbound) / step_radial^2 + (adc_slab8_unbound - adc_slab6_unbound) / (2 * step_radial * (r_capillary + 7 * step_radial)))
    bind_slab7 <- kon * adc_slab7_unbound * target_slab7_unbound / void_frac - koff * adc_slab7_bound
    kill_slab7 <- kkill * (emax * mdar * adc_internal_slab7 / (ic50 + mdar * adc_internal_slab7)) * cycling_cells_slab7
    d/dt(adc_slab7_unbound) <- diff_slab7 - bind_slab7
    d/dt(target_slab7_unbound) <- kint * rbase_target * w_slab7 / (tumor_mass0 / n_radial_points) - kdeg * target_slab7_unbound - bind_slab7
    d/dt(adc_slab7_bound) <- bind_slab7 - kint * adc_slab7_bound
    d/dt(adc_internal_slab7) <- kint * adc_slab7_bound - kdeg_adc_internal * adc_internal_slab7
    d/dt(cycling_cells_slab7) <- kgrow * cycling_cells_slab7 / (1 + (kgrow / kgrow_linear * w_slab7)^pow_growth_switch)^(1 / pow_growth_switch) - kill_slab7
    d/dt(damaged_cells_slab7) <- kill_slab7 - ktr * damaged_cells_slab7
    d/dt(dying_cells_slab7) <- ktr * (damaged_cells_slab7 - dying_cells_slab7)
    d/dt(nearly_dead_cells_slab7) <- ktr * (dying_cells_slab7 - nearly_dead_cells_slab7)
    cycling_cells_slab7(0) <- tumor_mass0 / n_radial_points

    # Radial point 8: r = rcap + 8 * dr
    diff_slab8 <- diffusivity_adc * ((adc_slab7_unbound - 2 * adc_slab8_unbound + adc_slab9_unbound) / step_radial^2 + (adc_slab9_unbound - adc_slab7_unbound) / (2 * step_radial * (r_capillary + 8 * step_radial)))
    bind_slab8 <- kon * adc_slab8_unbound * target_slab8_unbound / void_frac - koff * adc_slab8_bound
    kill_slab8 <- kkill * (emax * mdar * adc_internal_slab8 / (ic50 + mdar * adc_internal_slab8)) * cycling_cells_slab8
    d/dt(adc_slab8_unbound) <- diff_slab8 - bind_slab8
    d/dt(target_slab8_unbound) <- kint * rbase_target * w_slab8 / (tumor_mass0 / n_radial_points) - kdeg * target_slab8_unbound - bind_slab8
    d/dt(adc_slab8_bound) <- bind_slab8 - kint * adc_slab8_bound
    d/dt(adc_internal_slab8) <- kint * adc_slab8_bound - kdeg_adc_internal * adc_internal_slab8
    d/dt(cycling_cells_slab8) <- kgrow * cycling_cells_slab8 / (1 + (kgrow / kgrow_linear * w_slab8)^pow_growth_switch)^(1 / pow_growth_switch) - kill_slab8
    d/dt(damaged_cells_slab8) <- kill_slab8 - ktr * damaged_cells_slab8
    d/dt(dying_cells_slab8) <- ktr * (damaged_cells_slab8 - dying_cells_slab8)
    d/dt(nearly_dead_cells_slab8) <- ktr * (dying_cells_slab8 - nearly_dead_cells_slab8)
    cycling_cells_slab8(0) <- tumor_mass0 / n_radial_points

    # Radial point 9: r = rcap + 9 * dr
    diff_slab9 <- diffusivity_adc * ((adc_slab8_unbound - 2 * adc_slab9_unbound + adc_slab10_unbound) / step_radial^2 + (adc_slab10_unbound - adc_slab8_unbound) / (2 * step_radial * (r_capillary + 9 * step_radial)))
    bind_slab9 <- kon * adc_slab9_unbound * target_slab9_unbound / void_frac - koff * adc_slab9_bound
    kill_slab9 <- kkill * (emax * mdar * adc_internal_slab9 / (ic50 + mdar * adc_internal_slab9)) * cycling_cells_slab9
    d/dt(adc_slab9_unbound) <- diff_slab9 - bind_slab9
    d/dt(target_slab9_unbound) <- kint * rbase_target * w_slab9 / (tumor_mass0 / n_radial_points) - kdeg * target_slab9_unbound - bind_slab9
    d/dt(adc_slab9_bound) <- bind_slab9 - kint * adc_slab9_bound
    d/dt(adc_internal_slab9) <- kint * adc_slab9_bound - kdeg_adc_internal * adc_internal_slab9
    d/dt(cycling_cells_slab9) <- kgrow * cycling_cells_slab9 / (1 + (kgrow / kgrow_linear * w_slab9)^pow_growth_switch)^(1 / pow_growth_switch) - kill_slab9
    d/dt(damaged_cells_slab9) <- kill_slab9 - ktr * damaged_cells_slab9
    d/dt(dying_cells_slab9) <- ktr * (damaged_cells_slab9 - dying_cells_slab9)
    d/dt(nearly_dead_cells_slab9) <- ktr * (dying_cells_slab9 - nearly_dead_cells_slab9)
    cycling_cells_slab9(0) <- tumor_mass0 / n_radial_points

    # Radial point 10: r = rcap + 10 * dr
    diff_slab10 <- diffusivity_adc * ((adc_slab9_unbound - 2 * adc_slab10_unbound + adc_slab11_unbound) / step_radial^2 + (adc_slab11_unbound - adc_slab9_unbound) / (2 * step_radial * (r_capillary + 10 * step_radial)))
    bind_slab10 <- kon * adc_slab10_unbound * target_slab10_unbound / void_frac - koff * adc_slab10_bound
    kill_slab10 <- kkill * (emax * mdar * adc_internal_slab10 / (ic50 + mdar * adc_internal_slab10)) * cycling_cells_slab10
    d/dt(adc_slab10_unbound) <- diff_slab10 - bind_slab10
    d/dt(target_slab10_unbound) <- kint * rbase_target * w_slab10 / (tumor_mass0 / n_radial_points) - kdeg * target_slab10_unbound - bind_slab10
    d/dt(adc_slab10_bound) <- bind_slab10 - kint * adc_slab10_bound
    d/dt(adc_internal_slab10) <- kint * adc_slab10_bound - kdeg_adc_internal * adc_internal_slab10
    d/dt(cycling_cells_slab10) <- kgrow * cycling_cells_slab10 / (1 + (kgrow / kgrow_linear * w_slab10)^pow_growth_switch)^(1 / pow_growth_switch) - kill_slab10
    d/dt(damaged_cells_slab10) <- kill_slab10 - ktr * damaged_cells_slab10
    d/dt(dying_cells_slab10) <- ktr * (damaged_cells_slab10 - dying_cells_slab10)
    d/dt(nearly_dead_cells_slab10) <- ktr * (dying_cells_slab10 - nearly_dead_cells_slab10)
    cycling_cells_slab10(0) <- tumor_mass0 / n_radial_points

    # Radial point 11: r = rcap + 11 * dr
    diff_slab11 <- diffusivity_adc * ((adc_slab10_unbound - 2 * adc_slab11_unbound + adc_slab12_unbound) / step_radial^2 + (adc_slab12_unbound - adc_slab10_unbound) / (2 * step_radial * (r_capillary + 11 * step_radial)))
    bind_slab11 <- kon * adc_slab11_unbound * target_slab11_unbound / void_frac - koff * adc_slab11_bound
    kill_slab11 <- kkill * (emax * mdar * adc_internal_slab11 / (ic50 + mdar * adc_internal_slab11)) * cycling_cells_slab11
    d/dt(adc_slab11_unbound) <- diff_slab11 - bind_slab11
    d/dt(target_slab11_unbound) <- kint * rbase_target * w_slab11 / (tumor_mass0 / n_radial_points) - kdeg * target_slab11_unbound - bind_slab11
    d/dt(adc_slab11_bound) <- bind_slab11 - kint * adc_slab11_bound
    d/dt(adc_internal_slab11) <- kint * adc_slab11_bound - kdeg_adc_internal * adc_internal_slab11
    d/dt(cycling_cells_slab11) <- kgrow * cycling_cells_slab11 / (1 + (kgrow / kgrow_linear * w_slab11)^pow_growth_switch)^(1 / pow_growth_switch) - kill_slab11
    d/dt(damaged_cells_slab11) <- kill_slab11 - ktr * damaged_cells_slab11
    d/dt(dying_cells_slab11) <- ktr * (damaged_cells_slab11 - dying_cells_slab11)
    d/dt(nearly_dead_cells_slab11) <- ktr * (dying_cells_slab11 - nearly_dead_cells_slab11)
    cycling_cells_slab11(0) <- tumor_mass0 / n_radial_points

    # Radial point 12: r = rcap + 12 * dr
    diff_slab12 <- diffusivity_adc * ((adc_slab11_unbound - 2 * adc_slab12_unbound + adc_slab13_unbound) / step_radial^2 + (adc_slab13_unbound - adc_slab11_unbound) / (2 * step_radial * (r_capillary + 12 * step_radial)))
    bind_slab12 <- kon * adc_slab12_unbound * target_slab12_unbound / void_frac - koff * adc_slab12_bound
    kill_slab12 <- kkill * (emax * mdar * adc_internal_slab12 / (ic50 + mdar * adc_internal_slab12)) * cycling_cells_slab12
    d/dt(adc_slab12_unbound) <- diff_slab12 - bind_slab12
    d/dt(target_slab12_unbound) <- kint * rbase_target * w_slab12 / (tumor_mass0 / n_radial_points) - kdeg * target_slab12_unbound - bind_slab12
    d/dt(adc_slab12_bound) <- bind_slab12 - kint * adc_slab12_bound
    d/dt(adc_internal_slab12) <- kint * adc_slab12_bound - kdeg_adc_internal * adc_internal_slab12
    d/dt(cycling_cells_slab12) <- kgrow * cycling_cells_slab12 / (1 + (kgrow / kgrow_linear * w_slab12)^pow_growth_switch)^(1 / pow_growth_switch) - kill_slab12
    d/dt(damaged_cells_slab12) <- kill_slab12 - ktr * damaged_cells_slab12
    d/dt(dying_cells_slab12) <- ktr * (damaged_cells_slab12 - dying_cells_slab12)
    d/dt(nearly_dead_cells_slab12) <- ktr * (dying_cells_slab12 - nearly_dead_cells_slab12)
    cycling_cells_slab12(0) <- tumor_mass0 / n_radial_points

    # Radial point 13: r = rcap + 13 * dr
    diff_slab13 <- diffusivity_adc * ((adc_slab12_unbound - 2 * adc_slab13_unbound + adc_slab14_unbound) / step_radial^2 + (adc_slab14_unbound - adc_slab12_unbound) / (2 * step_radial * (r_capillary + 13 * step_radial)))
    bind_slab13 <- kon * adc_slab13_unbound * target_slab13_unbound / void_frac - koff * adc_slab13_bound
    kill_slab13 <- kkill * (emax * mdar * adc_internal_slab13 / (ic50 + mdar * adc_internal_slab13)) * cycling_cells_slab13
    d/dt(adc_slab13_unbound) <- diff_slab13 - bind_slab13
    d/dt(target_slab13_unbound) <- kint * rbase_target * w_slab13 / (tumor_mass0 / n_radial_points) - kdeg * target_slab13_unbound - bind_slab13
    d/dt(adc_slab13_bound) <- bind_slab13 - kint * adc_slab13_bound
    d/dt(adc_internal_slab13) <- kint * adc_slab13_bound - kdeg_adc_internal * adc_internal_slab13
    d/dt(cycling_cells_slab13) <- kgrow * cycling_cells_slab13 / (1 + (kgrow / kgrow_linear * w_slab13)^pow_growth_switch)^(1 / pow_growth_switch) - kill_slab13
    d/dt(damaged_cells_slab13) <- kill_slab13 - ktr * damaged_cells_slab13
    d/dt(dying_cells_slab13) <- ktr * (damaged_cells_slab13 - dying_cells_slab13)
    d/dt(nearly_dead_cells_slab13) <- ktr * (dying_cells_slab13 - nearly_dead_cells_slab13)
    cycling_cells_slab13(0) <- tumor_mass0 / n_radial_points

    # Radial point 14: r = rcap + 14 * dr; the Krogh-wall boundary is held at zero (SBML ADC_Krogh_BC)
    diff_slab14 <- diffusivity_adc * ((adc_slab13_unbound - 2 * adc_slab14_unbound + 0) / step_radial^2 + (0 - adc_slab13_unbound) / (2 * step_radial * (r_capillary + 14 * step_radial)))
    bind_slab14 <- kon * adc_slab14_unbound * target_slab14_unbound / void_frac - koff * adc_slab14_bound
    kill_slab14 <- kkill * (emax * mdar * adc_internal_slab14 / (ic50 + mdar * adc_internal_slab14)) * cycling_cells_slab14
    d/dt(adc_slab14_unbound) <- diff_slab14 - bind_slab14
    d/dt(target_slab14_unbound) <- kint * rbase_target * w_slab14 / (tumor_mass0 / n_radial_points) - kdeg * target_slab14_unbound - bind_slab14
    d/dt(adc_slab14_bound) <- bind_slab14 - kint * adc_slab14_bound
    d/dt(adc_internal_slab14) <- kint * adc_slab14_bound - kdeg_adc_internal * adc_internal_slab14
    d/dt(cycling_cells_slab14) <- kgrow * cycling_cells_slab14 / (1 + (kgrow / kgrow_linear * w_slab14)^pow_growth_switch)^(1 / pow_growth_switch) - kill_slab14
    d/dt(damaged_cells_slab14) <- kill_slab14 - ktr * damaged_cells_slab14
    d/dt(dying_cells_slab14) <- ktr * (damaged_cells_slab14 - dying_cells_slab14)
    d/dt(nearly_dead_cells_slab14) <- ktr * (dying_cells_slab14 - nearly_dead_cells_slab14)
    cycling_cells_slab14(0) <- tumor_mass0 / n_radial_points

    # Plasma T-DM1 concentration (nM).
    Cc <- c_plasma
  })
}
