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
    "d_ab",
    "dr",
    "kdeg_adc_internal",
    "kgrow",
    "lymph_ratio",
    "nr",
    "tumor_mass0",
    "vleaky",
    "vtight"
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
    adc_free_slab0 = list(
      analyte = "T-DM1 that has permeated the capillary wall (SBML boundary species ADC_Capillary_BC; integrates the permeation flux)",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_free_slab1 = list(
      analyte = "free T-DM1 in tumour interstitium, radial point 1",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_free_slab1 = list(
      analyte = "free cell-surface HER2, radial point 1",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_bound_slab1 = list(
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
    adc_free_slab2 = list(
      analyte = "free T-DM1 in tumour interstitium, radial point 2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_free_slab2 = list(
      analyte = "free cell-surface HER2, radial point 2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_bound_slab2 = list(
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
    adc_free_slab3 = list(
      analyte = "free T-DM1 in tumour interstitium, radial point 3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_free_slab3 = list(
      analyte = "free cell-surface HER2, radial point 3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_bound_slab3 = list(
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
    adc_free_slab4 = list(
      analyte = "free T-DM1 in tumour interstitium, radial point 4",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_free_slab4 = list(
      analyte = "free cell-surface HER2, radial point 4",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_bound_slab4 = list(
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
    adc_free_slab5 = list(
      analyte = "free T-DM1 in tumour interstitium, radial point 5",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_free_slab5 = list(
      analyte = "free cell-surface HER2, radial point 5",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_bound_slab5 = list(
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
    adc_free_slab6 = list(
      analyte = "free T-DM1 in tumour interstitium, radial point 6",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_free_slab6 = list(
      analyte = "free cell-surface HER2, radial point 6",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_bound_slab6 = list(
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
    adc_free_slab7 = list(
      analyte = "free T-DM1 in tumour interstitium, radial point 7",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_free_slab7 = list(
      analyte = "free cell-surface HER2, radial point 7",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_bound_slab7 = list(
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
    adc_free_slab8 = list(
      analyte = "free T-DM1 in tumour interstitium, radial point 8",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_free_slab8 = list(
      analyte = "free cell-surface HER2, radial point 8",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_bound_slab8 = list(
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
    adc_free_slab9 = list(
      analyte = "free T-DM1 in tumour interstitium, radial point 9",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_free_slab9 = list(
      analyte = "free cell-surface HER2, radial point 9",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_bound_slab9 = list(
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
    adc_free_slab10 = list(
      analyte = "free T-DM1 in tumour interstitium, radial point 10",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_free_slab10 = list(
      analyte = "free cell-surface HER2, radial point 10",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_bound_slab10 = list(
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
    adc_free_slab11 = list(
      analyte = "free T-DM1 in tumour interstitium, radial point 11",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_free_slab11 = list(
      analyte = "free cell-surface HER2, radial point 11",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_bound_slab11 = list(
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
    adc_free_slab12 = list(
      analyte = "free T-DM1 in tumour interstitium, radial point 12",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_free_slab12 = list(
      analyte = "free cell-surface HER2, radial point 12",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_bound_slab12 = list(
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
    adc_free_slab13 = list(
      analyte = "free T-DM1 in tumour interstitium, radial point 13",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_free_slab13 = list(
      analyte = "free cell-surface HER2, radial point 13",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_bound_slab13 = list(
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
    adc_free_slab14 = list(
      analyte = "free T-DM1 in tumour interstitium, radial point 14",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_free_slab14 = list(
      analyte = "free cell-surface HER2, radial point 14",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_bound_slab14 = list(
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
    sigma_tight <- fixed(0.95); label("Tight-tissue vascular reflection coefficient Zt (unitless)") # Table S1 'Zt' = 0.95
    sigma_leaky <- fixed(0.90); label("Leaky-tissue vascular reflection coefficient Zl (unitless)") # Table S1 'Zl' = 0.90
    sigma_l <- fixed(0.20); label("Lymphatic reflection coefficient Zlm (unitless)") # Table S1 'Zlm' = 0.20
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
    d_ab <- fixed(3.6e-8); label("T-DM1 diffusivity in tumour interstitium (m^2/h)") # Table S1 'D' = 3.6e-8 m2 h-1
    p_ab <- fixed(7.2e-5); label("T-DM1 capillary permeability (m/h)") # Table S1 'P' = 7.2e-5 m h-1
    void_frac <- fixed(0.24); label("Tumour void volume fraction available to T-DM1 (unitless)") # Table S1 'epsilon' = 0.24
    r_krogh <- fixed(7.8e-5); label("Krogh cylinder radius (m)") # Table S1 'R_Krogh' = 78 um
    r_capillary <- fixed(8e-6); label("Capillary radius (m)") # Table S1 'R_capillary' = 8 um
    dr <- fixed(5e-6); label("Distance between radial points (m)") # Table S1 'dR' = 5 um
    nr <- fixed(14); label("Number of radial points; normalises the per-point tumour mass (unitless)") # Table S1 'Nr' = 14

    # Radial Simeoni tumour growth inhibition (Table S1).
    tumor_mass0 <- fixed(5); label("Baseline tumour mass, spread evenly over the radial points (g)") # Table S1 'Tumormass' = 5 g
    kgrow <- fixed(1.8e-4); label("Tumour exponential growth rate L0 (1/h)") # Table S1 'L0' = 1.8e-4 h-1 (SBML 0.00117)
    lambda1 <- fixed(4.583e-5); label("Tumour linear growth rate L1 per radial point (g/h)") # Table S1 'L1' = 4.583e-5 g h-1 (SBML 4.58e-5)
    psi <- fixed(20); label("Exponential-to-linear growth switch exponent (unitless)") # Table S1 'psi' = 20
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
    kperm <- 2 * p_ab * r_capillary / r_krogh^2

    c_plasma <- central / v_plasma
    c_tight <- tight / vtight
    c_leaky <- leaky / vleaky
    c_lymph <- lymph / v_lymph
    c_vtumor <- vp_tumor / vtv
    # The capillary-wall boundary species lives in a compartment whose size
    # equals the tumour vascular volume.
    c_capwall <- adc_free_slab0 / vtv

    # Minimal PBPK (SBML reactions 1-12). The printed plasma equation also has
    # a CL_deconj term and tissue deconjugation; the SBML file has neither.
    d/dt(central) <- -(1 - sigma_leaky) * ql * c_plasma + (ql - qllm) * c_leaky -
      (1 - sigma_tight) * qt * c_plasma + (qt - qtlm) * c_tight + qlm * c_lymph -
      qtm * c_plasma + (qtm - qtmlm) * c_vtumor - vmax * c_plasma / (km + c_plasma)
    d/dt(tight) <- (1 - sigma_tight) * qt * c_plasma - (1 - sigma_l) * qtlm * c_tight - (qt - qtlm) * c_tight
    d/dt(leaky) <- (1 - sigma_leaky) * ql * c_plasma - (1 - sigma_l) * qllm * c_leaky - (ql - qllm) * c_leaky
    d/dt(lymph) <- (1 - sigma_l) * (qtlm * c_tight + qllm * c_leaky) - qlm * c_lymph
    # Capillary permeation (Eq S1 as coded): flux into the boundary species,
    # which then feeds radial point 1 without being depleted by it.
    d/dt(vp_tumor) <- qtm * c_plasma - (qtm - qtmlm) * c_vtumor - kperm * (c_vtumor - adc_free_slab1 / void_frac) * vtv
    d/dt(adc_free_slab0) <- kperm * (c_vtumor - adc_free_slab1 / void_frac) * vtv

    # Every tumour species except the proliferating cells starts at zero, as
    # in the SBML file; free HER2 therefore rises to ag0 over the first hours.

    # Radial point 1: r = rcap + 1 * dr; diffusion scaled by the boundary compartment volume as in SBML reaction 13
    diff_slab1 <- vtv * d_ab * ((c_capwall - 2 * adc_free_slab1 + adc_free_slab2) / dr^2 + (adc_free_slab2 - c_capwall) / (2 * dr * (r_capillary + 1 * dr)))
    bind_slab1 <- kon * adc_free_slab1 * target_free_slab1 / void_frac - koff * adc_bound_slab1
    kill_slab1 <- kkill * (emax * mdar * adc_internal_slab1 / (ic50 + mdar * adc_internal_slab1)) * cycling_cells_slab1
    d/dt(adc_free_slab1) <- diff_slab1 - bind_slab1
    d/dt(target_free_slab1) <- kint * rbase_target * w_slab1 / (tumor_mass0 / nr) - kdeg * target_free_slab1 - bind_slab1
    d/dt(adc_bound_slab1) <- bind_slab1 - kint * adc_bound_slab1
    d/dt(adc_internal_slab1) <- kint * adc_bound_slab1 - kdeg_adc_internal * adc_internal_slab1
    d/dt(cycling_cells_slab1) <- kgrow * cycling_cells_slab1 / (1 + (kgrow / lambda1 * w_slab1)^psi)^(1 / psi) - kill_slab1
    d/dt(damaged_cells_slab1) <- kill_slab1 - ktr * damaged_cells_slab1
    d/dt(dying_cells_slab1) <- ktr * (damaged_cells_slab1 - dying_cells_slab1)
    d/dt(nearly_dead_cells_slab1) <- ktr * (dying_cells_slab1 - nearly_dead_cells_slab1)
    cycling_cells_slab1(0) <- tumor_mass0 / nr

    # Radial point 2: r = rcap + 2 * dr
    diff_slab2 <- d_ab * ((adc_free_slab1 - 2 * adc_free_slab2 + adc_free_slab3) / dr^2 + (adc_free_slab3 - adc_free_slab1) / (2 * dr * (r_capillary + 2 * dr)))
    bind_slab2 <- kon * adc_free_slab2 * target_free_slab2 / void_frac - koff * adc_bound_slab2
    kill_slab2 <- kkill * (emax * mdar * adc_internal_slab2 / (ic50 + mdar * adc_internal_slab2)) * cycling_cells_slab2
    d/dt(adc_free_slab2) <- diff_slab2 - bind_slab2
    d/dt(target_free_slab2) <- kint * rbase_target * w_slab2 / (tumor_mass0 / nr) - kdeg * target_free_slab2 - bind_slab2
    d/dt(adc_bound_slab2) <- bind_slab2 - kint * adc_bound_slab2
    d/dt(adc_internal_slab2) <- kint * adc_bound_slab2 - kdeg_adc_internal * adc_internal_slab2
    d/dt(cycling_cells_slab2) <- kgrow * cycling_cells_slab2 / (1 + (kgrow / lambda1 * w_slab2)^psi)^(1 / psi) - kill_slab2
    d/dt(damaged_cells_slab2) <- kill_slab2 - ktr * damaged_cells_slab2
    d/dt(dying_cells_slab2) <- ktr * (damaged_cells_slab2 - dying_cells_slab2)
    d/dt(nearly_dead_cells_slab2) <- ktr * (dying_cells_slab2 - nearly_dead_cells_slab2)
    cycling_cells_slab2(0) <- tumor_mass0 / nr

    # Radial point 3: r = rcap + 3 * dr
    diff_slab3 <- d_ab * ((adc_free_slab2 - 2 * adc_free_slab3 + adc_free_slab4) / dr^2 + (adc_free_slab4 - adc_free_slab2) / (2 * dr * (r_capillary + 3 * dr)))
    bind_slab3 <- kon * adc_free_slab3 * target_free_slab3 / void_frac - koff * adc_bound_slab3
    kill_slab3 <- kkill * (emax * mdar * adc_internal_slab3 / (ic50 + mdar * adc_internal_slab3)) * cycling_cells_slab3
    d/dt(adc_free_slab3) <- diff_slab3 - bind_slab3
    d/dt(target_free_slab3) <- kint * rbase_target * w_slab3 / (tumor_mass0 / nr) - kdeg * target_free_slab3 - bind_slab3
    d/dt(adc_bound_slab3) <- bind_slab3 - kint * adc_bound_slab3
    d/dt(adc_internal_slab3) <- kint * adc_bound_slab3 - kdeg_adc_internal * adc_internal_slab3
    d/dt(cycling_cells_slab3) <- kgrow * cycling_cells_slab3 / (1 + (kgrow / lambda1 * w_slab3)^psi)^(1 / psi) - kill_slab3
    d/dt(damaged_cells_slab3) <- kill_slab3 - ktr * damaged_cells_slab3
    d/dt(dying_cells_slab3) <- ktr * (damaged_cells_slab3 - dying_cells_slab3)
    d/dt(nearly_dead_cells_slab3) <- ktr * (dying_cells_slab3 - nearly_dead_cells_slab3)
    cycling_cells_slab3(0) <- tumor_mass0 / nr

    # Radial point 4: r = rcap + 4 * dr
    diff_slab4 <- d_ab * ((adc_free_slab3 - 2 * adc_free_slab4 + adc_free_slab5) / dr^2 + (adc_free_slab5 - adc_free_slab3) / (2 * dr * (r_capillary + 4 * dr)))
    bind_slab4 <- kon * adc_free_slab4 * target_free_slab4 / void_frac - koff * adc_bound_slab4
    kill_slab4 <- kkill * (emax * mdar * adc_internal_slab4 / (ic50 + mdar * adc_internal_slab4)) * cycling_cells_slab4
    d/dt(adc_free_slab4) <- diff_slab4 - bind_slab4
    d/dt(target_free_slab4) <- kint * rbase_target * w_slab4 / (tumor_mass0 / nr) - kdeg * target_free_slab4 - bind_slab4
    d/dt(adc_bound_slab4) <- bind_slab4 - kint * adc_bound_slab4
    d/dt(adc_internal_slab4) <- kint * adc_bound_slab4 - kdeg_adc_internal * adc_internal_slab4
    d/dt(cycling_cells_slab4) <- kgrow * cycling_cells_slab4 / (1 + (kgrow / lambda1 * w_slab4)^psi)^(1 / psi) - kill_slab4
    d/dt(damaged_cells_slab4) <- kill_slab4 - ktr * damaged_cells_slab4
    d/dt(dying_cells_slab4) <- ktr * (damaged_cells_slab4 - dying_cells_slab4)
    d/dt(nearly_dead_cells_slab4) <- ktr * (dying_cells_slab4 - nearly_dead_cells_slab4)
    cycling_cells_slab4(0) <- tumor_mass0 / nr

    # Radial point 5: r = rcap + 5 * dr
    diff_slab5 <- d_ab * ((adc_free_slab4 - 2 * adc_free_slab5 + adc_free_slab6) / dr^2 + (adc_free_slab6 - adc_free_slab4) / (2 * dr * (r_capillary + 5 * dr)))
    bind_slab5 <- kon * adc_free_slab5 * target_free_slab5 / void_frac - koff * adc_bound_slab5
    kill_slab5 <- kkill * (emax * mdar * adc_internal_slab5 / (ic50 + mdar * adc_internal_slab5)) * cycling_cells_slab5
    d/dt(adc_free_slab5) <- diff_slab5 - bind_slab5
    d/dt(target_free_slab5) <- kint * rbase_target * w_slab5 / (tumor_mass0 / nr) - kdeg * target_free_slab5 - bind_slab5
    d/dt(adc_bound_slab5) <- bind_slab5 - kint * adc_bound_slab5
    d/dt(adc_internal_slab5) <- kint * adc_bound_slab5 - kdeg_adc_internal * adc_internal_slab5
    d/dt(cycling_cells_slab5) <- kgrow * cycling_cells_slab5 / (1 + (kgrow / lambda1 * w_slab5)^psi)^(1 / psi) - kill_slab5
    d/dt(damaged_cells_slab5) <- kill_slab5 - ktr * damaged_cells_slab5
    d/dt(dying_cells_slab5) <- ktr * (damaged_cells_slab5 - dying_cells_slab5)
    d/dt(nearly_dead_cells_slab5) <- ktr * (dying_cells_slab5 - nearly_dead_cells_slab5)
    cycling_cells_slab5(0) <- tumor_mass0 / nr

    # Radial point 6: r = rcap + 6 * dr
    diff_slab6 <- d_ab * ((adc_free_slab5 - 2 * adc_free_slab6 + adc_free_slab7) / dr^2 + (adc_free_slab7 - adc_free_slab5) / (2 * dr * (r_capillary + 6 * dr)))
    bind_slab6 <- kon * adc_free_slab6 * target_free_slab6 / void_frac - koff * adc_bound_slab6
    kill_slab6 <- kkill * (emax * mdar * adc_internal_slab6 / (ic50 + mdar * adc_internal_slab6)) * cycling_cells_slab6
    d/dt(adc_free_slab6) <- diff_slab6 - bind_slab6
    d/dt(target_free_slab6) <- kint * rbase_target * w_slab6 / (tumor_mass0 / nr) - kdeg * target_free_slab6 - bind_slab6
    d/dt(adc_bound_slab6) <- bind_slab6 - kint * adc_bound_slab6
    d/dt(adc_internal_slab6) <- kint * adc_bound_slab6 - kdeg_adc_internal * adc_internal_slab6
    d/dt(cycling_cells_slab6) <- kgrow * cycling_cells_slab6 / (1 + (kgrow / lambda1 * w_slab6)^psi)^(1 / psi) - kill_slab6
    d/dt(damaged_cells_slab6) <- kill_slab6 - ktr * damaged_cells_slab6
    d/dt(dying_cells_slab6) <- ktr * (damaged_cells_slab6 - dying_cells_slab6)
    d/dt(nearly_dead_cells_slab6) <- ktr * (dying_cells_slab6 - nearly_dead_cells_slab6)
    cycling_cells_slab6(0) <- tumor_mass0 / nr

    # Radial point 7: r = rcap + 7 * dr
    diff_slab7 <- d_ab * ((adc_free_slab6 - 2 * adc_free_slab7 + adc_free_slab8) / dr^2 + (adc_free_slab8 - adc_free_slab6) / (2 * dr * (r_capillary + 7 * dr)))
    bind_slab7 <- kon * adc_free_slab7 * target_free_slab7 / void_frac - koff * adc_bound_slab7
    kill_slab7 <- kkill * (emax * mdar * adc_internal_slab7 / (ic50 + mdar * adc_internal_slab7)) * cycling_cells_slab7
    d/dt(adc_free_slab7) <- diff_slab7 - bind_slab7
    d/dt(target_free_slab7) <- kint * rbase_target * w_slab7 / (tumor_mass0 / nr) - kdeg * target_free_slab7 - bind_slab7
    d/dt(adc_bound_slab7) <- bind_slab7 - kint * adc_bound_slab7
    d/dt(adc_internal_slab7) <- kint * adc_bound_slab7 - kdeg_adc_internal * adc_internal_slab7
    d/dt(cycling_cells_slab7) <- kgrow * cycling_cells_slab7 / (1 + (kgrow / lambda1 * w_slab7)^psi)^(1 / psi) - kill_slab7
    d/dt(damaged_cells_slab7) <- kill_slab7 - ktr * damaged_cells_slab7
    d/dt(dying_cells_slab7) <- ktr * (damaged_cells_slab7 - dying_cells_slab7)
    d/dt(nearly_dead_cells_slab7) <- ktr * (dying_cells_slab7 - nearly_dead_cells_slab7)
    cycling_cells_slab7(0) <- tumor_mass0 / nr

    # Radial point 8: r = rcap + 8 * dr
    diff_slab8 <- d_ab * ((adc_free_slab7 - 2 * adc_free_slab8 + adc_free_slab9) / dr^2 + (adc_free_slab9 - adc_free_slab7) / (2 * dr * (r_capillary + 8 * dr)))
    bind_slab8 <- kon * adc_free_slab8 * target_free_slab8 / void_frac - koff * adc_bound_slab8
    kill_slab8 <- kkill * (emax * mdar * adc_internal_slab8 / (ic50 + mdar * adc_internal_slab8)) * cycling_cells_slab8
    d/dt(adc_free_slab8) <- diff_slab8 - bind_slab8
    d/dt(target_free_slab8) <- kint * rbase_target * w_slab8 / (tumor_mass0 / nr) - kdeg * target_free_slab8 - bind_slab8
    d/dt(adc_bound_slab8) <- bind_slab8 - kint * adc_bound_slab8
    d/dt(adc_internal_slab8) <- kint * adc_bound_slab8 - kdeg_adc_internal * adc_internal_slab8
    d/dt(cycling_cells_slab8) <- kgrow * cycling_cells_slab8 / (1 + (kgrow / lambda1 * w_slab8)^psi)^(1 / psi) - kill_slab8
    d/dt(damaged_cells_slab8) <- kill_slab8 - ktr * damaged_cells_slab8
    d/dt(dying_cells_slab8) <- ktr * (damaged_cells_slab8 - dying_cells_slab8)
    d/dt(nearly_dead_cells_slab8) <- ktr * (dying_cells_slab8 - nearly_dead_cells_slab8)
    cycling_cells_slab8(0) <- tumor_mass0 / nr

    # Radial point 9: r = rcap + 9 * dr
    diff_slab9 <- d_ab * ((adc_free_slab8 - 2 * adc_free_slab9 + adc_free_slab10) / dr^2 + (adc_free_slab10 - adc_free_slab8) / (2 * dr * (r_capillary + 9 * dr)))
    bind_slab9 <- kon * adc_free_slab9 * target_free_slab9 / void_frac - koff * adc_bound_slab9
    kill_slab9 <- kkill * (emax * mdar * adc_internal_slab9 / (ic50 + mdar * adc_internal_slab9)) * cycling_cells_slab9
    d/dt(adc_free_slab9) <- diff_slab9 - bind_slab9
    d/dt(target_free_slab9) <- kint * rbase_target * w_slab9 / (tumor_mass0 / nr) - kdeg * target_free_slab9 - bind_slab9
    d/dt(adc_bound_slab9) <- bind_slab9 - kint * adc_bound_slab9
    d/dt(adc_internal_slab9) <- kint * adc_bound_slab9 - kdeg_adc_internal * adc_internal_slab9
    d/dt(cycling_cells_slab9) <- kgrow * cycling_cells_slab9 / (1 + (kgrow / lambda1 * w_slab9)^psi)^(1 / psi) - kill_slab9
    d/dt(damaged_cells_slab9) <- kill_slab9 - ktr * damaged_cells_slab9
    d/dt(dying_cells_slab9) <- ktr * (damaged_cells_slab9 - dying_cells_slab9)
    d/dt(nearly_dead_cells_slab9) <- ktr * (dying_cells_slab9 - nearly_dead_cells_slab9)
    cycling_cells_slab9(0) <- tumor_mass0 / nr

    # Radial point 10: r = rcap + 10 * dr
    diff_slab10 <- d_ab * ((adc_free_slab9 - 2 * adc_free_slab10 + adc_free_slab11) / dr^2 + (adc_free_slab11 - adc_free_slab9) / (2 * dr * (r_capillary + 10 * dr)))
    bind_slab10 <- kon * adc_free_slab10 * target_free_slab10 / void_frac - koff * adc_bound_slab10
    kill_slab10 <- kkill * (emax * mdar * adc_internal_slab10 / (ic50 + mdar * adc_internal_slab10)) * cycling_cells_slab10
    d/dt(adc_free_slab10) <- diff_slab10 - bind_slab10
    d/dt(target_free_slab10) <- kint * rbase_target * w_slab10 / (tumor_mass0 / nr) - kdeg * target_free_slab10 - bind_slab10
    d/dt(adc_bound_slab10) <- bind_slab10 - kint * adc_bound_slab10
    d/dt(adc_internal_slab10) <- kint * adc_bound_slab10 - kdeg_adc_internal * adc_internal_slab10
    d/dt(cycling_cells_slab10) <- kgrow * cycling_cells_slab10 / (1 + (kgrow / lambda1 * w_slab10)^psi)^(1 / psi) - kill_slab10
    d/dt(damaged_cells_slab10) <- kill_slab10 - ktr * damaged_cells_slab10
    d/dt(dying_cells_slab10) <- ktr * (damaged_cells_slab10 - dying_cells_slab10)
    d/dt(nearly_dead_cells_slab10) <- ktr * (dying_cells_slab10 - nearly_dead_cells_slab10)
    cycling_cells_slab10(0) <- tumor_mass0 / nr

    # Radial point 11: r = rcap + 11 * dr
    diff_slab11 <- d_ab * ((adc_free_slab10 - 2 * adc_free_slab11 + adc_free_slab12) / dr^2 + (adc_free_slab12 - adc_free_slab10) / (2 * dr * (r_capillary + 11 * dr)))
    bind_slab11 <- kon * adc_free_slab11 * target_free_slab11 / void_frac - koff * adc_bound_slab11
    kill_slab11 <- kkill * (emax * mdar * adc_internal_slab11 / (ic50 + mdar * adc_internal_slab11)) * cycling_cells_slab11
    d/dt(adc_free_slab11) <- diff_slab11 - bind_slab11
    d/dt(target_free_slab11) <- kint * rbase_target * w_slab11 / (tumor_mass0 / nr) - kdeg * target_free_slab11 - bind_slab11
    d/dt(adc_bound_slab11) <- bind_slab11 - kint * adc_bound_slab11
    d/dt(adc_internal_slab11) <- kint * adc_bound_slab11 - kdeg_adc_internal * adc_internal_slab11
    d/dt(cycling_cells_slab11) <- kgrow * cycling_cells_slab11 / (1 + (kgrow / lambda1 * w_slab11)^psi)^(1 / psi) - kill_slab11
    d/dt(damaged_cells_slab11) <- kill_slab11 - ktr * damaged_cells_slab11
    d/dt(dying_cells_slab11) <- ktr * (damaged_cells_slab11 - dying_cells_slab11)
    d/dt(nearly_dead_cells_slab11) <- ktr * (dying_cells_slab11 - nearly_dead_cells_slab11)
    cycling_cells_slab11(0) <- tumor_mass0 / nr

    # Radial point 12: r = rcap + 12 * dr
    diff_slab12 <- d_ab * ((adc_free_slab11 - 2 * adc_free_slab12 + adc_free_slab13) / dr^2 + (adc_free_slab13 - adc_free_slab11) / (2 * dr * (r_capillary + 12 * dr)))
    bind_slab12 <- kon * adc_free_slab12 * target_free_slab12 / void_frac - koff * adc_bound_slab12
    kill_slab12 <- kkill * (emax * mdar * adc_internal_slab12 / (ic50 + mdar * adc_internal_slab12)) * cycling_cells_slab12
    d/dt(adc_free_slab12) <- diff_slab12 - bind_slab12
    d/dt(target_free_slab12) <- kint * rbase_target * w_slab12 / (tumor_mass0 / nr) - kdeg * target_free_slab12 - bind_slab12
    d/dt(adc_bound_slab12) <- bind_slab12 - kint * adc_bound_slab12
    d/dt(adc_internal_slab12) <- kint * adc_bound_slab12 - kdeg_adc_internal * adc_internal_slab12
    d/dt(cycling_cells_slab12) <- kgrow * cycling_cells_slab12 / (1 + (kgrow / lambda1 * w_slab12)^psi)^(1 / psi) - kill_slab12
    d/dt(damaged_cells_slab12) <- kill_slab12 - ktr * damaged_cells_slab12
    d/dt(dying_cells_slab12) <- ktr * (damaged_cells_slab12 - dying_cells_slab12)
    d/dt(nearly_dead_cells_slab12) <- ktr * (dying_cells_slab12 - nearly_dead_cells_slab12)
    cycling_cells_slab12(0) <- tumor_mass0 / nr

    # Radial point 13: r = rcap + 13 * dr
    diff_slab13 <- d_ab * ((adc_free_slab12 - 2 * adc_free_slab13 + adc_free_slab14) / dr^2 + (adc_free_slab14 - adc_free_slab12) / (2 * dr * (r_capillary + 13 * dr)))
    bind_slab13 <- kon * adc_free_slab13 * target_free_slab13 / void_frac - koff * adc_bound_slab13
    kill_slab13 <- kkill * (emax * mdar * adc_internal_slab13 / (ic50 + mdar * adc_internal_slab13)) * cycling_cells_slab13
    d/dt(adc_free_slab13) <- diff_slab13 - bind_slab13
    d/dt(target_free_slab13) <- kint * rbase_target * w_slab13 / (tumor_mass0 / nr) - kdeg * target_free_slab13 - bind_slab13
    d/dt(adc_bound_slab13) <- bind_slab13 - kint * adc_bound_slab13
    d/dt(adc_internal_slab13) <- kint * adc_bound_slab13 - kdeg_adc_internal * adc_internal_slab13
    d/dt(cycling_cells_slab13) <- kgrow * cycling_cells_slab13 / (1 + (kgrow / lambda1 * w_slab13)^psi)^(1 / psi) - kill_slab13
    d/dt(damaged_cells_slab13) <- kill_slab13 - ktr * damaged_cells_slab13
    d/dt(dying_cells_slab13) <- ktr * (damaged_cells_slab13 - dying_cells_slab13)
    d/dt(nearly_dead_cells_slab13) <- ktr * (dying_cells_slab13 - nearly_dead_cells_slab13)
    cycling_cells_slab13(0) <- tumor_mass0 / nr

    # Radial point 14: r = rcap + 14 * dr; the Krogh-wall boundary is held at zero (SBML ADC_Krogh_BC)
    diff_slab14 <- d_ab * ((adc_free_slab13 - 2 * adc_free_slab14 + 0) / dr^2 + (0 - adc_free_slab13) / (2 * dr * (r_capillary + 14 * dr)))
    bind_slab14 <- kon * adc_free_slab14 * target_free_slab14 / void_frac - koff * adc_bound_slab14
    kill_slab14 <- kkill * (emax * mdar * adc_internal_slab14 / (ic50 + mdar * adc_internal_slab14)) * cycling_cells_slab14
    d/dt(adc_free_slab14) <- diff_slab14 - bind_slab14
    d/dt(target_free_slab14) <- kint * rbase_target * w_slab14 / (tumor_mass0 / nr) - kdeg * target_free_slab14 - bind_slab14
    d/dt(adc_bound_slab14) <- bind_slab14 - kint * adc_bound_slab14
    d/dt(adc_internal_slab14) <- kint * adc_bound_slab14 - kdeg_adc_internal * adc_internal_slab14
    d/dt(cycling_cells_slab14) <- kgrow * cycling_cells_slab14 / (1 + (kgrow / lambda1 * w_slab14)^psi)^(1 / psi) - kill_slab14
    d/dt(damaged_cells_slab14) <- kill_slab14 - ktr * damaged_cells_slab14
    d/dt(dying_cells_slab14) <- ktr * (damaged_cells_slab14 - dying_cells_slab14)
    d/dt(nearly_dead_cells_slab14) <- ktr * (dying_cells_slab14 - nearly_dead_cells_slab14)
    cycling_cells_slab14(0) <- tumor_mass0 / nr

    # Plasma T-DM1 concentration (nM).
    Cc <- c_plasma
  })
}
