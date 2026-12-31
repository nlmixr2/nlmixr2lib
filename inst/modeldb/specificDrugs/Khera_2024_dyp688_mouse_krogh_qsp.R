Khera_2024_dyp688_mouse_krogh_qsp <- function() {
  description <- "QSP. Preclinical (mouse, 92.1 uveal melanoma xenograft). Mechanistic Krogh cylinder model of tumour delivery and intracellular target engagement of DYP688, a PMEL17-targeted antibody-drug conjugate carrying two FR900359 (Galpha-q/11 inhibitor) payloads that inactivate while still attached to the antibody (Khera 2024, Supplementary Data 'Krogh cylinder model equations' and Supplementary Table 1). The typical-value DYP688 mouse PK model (three ADC species by number of active payloads: dar2 / dar1 / dar0) supplies the plasma concentration of each species. Each species extravasates across the capillary wall (Robin boundary condition), diffuses radially through the tumour interstitium, binds competitively to cell-surface PMEL17, and is internalised; in the lysosome linker cleavage and antibody degradation release active FR900359 in proportion to each species' active-payload count. Released payload escapes to the cytoplasm, binds Galpha-q/11 reversibly (with Galpha-q/11 turnover), and can leave and re-enter cells and wash out through the capillary (plasma payload = 0). Inactive payload is inert and does not inactivate in the tumour. The authors solved the radial partial differential equations in MATLAB; here they are discretised by the method of lines into 10 equal-width annular shells from the capillary wall (8 um) to the Krogh radius (100 um), one ODE state per species per shell (states <species>_slab1 ... _slab10, shell 1 at the capillary). gq_free_frac is the radial average of free Galpha-q/11 as a fraction of baseline (Khera 2024 Figure 4B). No variability: the model is fully predictive and was not fitted to tumour data. Dosing: give the SAME nmol amount as three simultaneous records into dar2_central, dar1_central and dar0_central; f() splits it into 1 - fr, (1 - xfr) * fr and xfr * fr."
  reference <- paste(
    "Khera E, Dharmarajan L, Hainzl D, Engelhardt V, Vostiarova H, Davis J,",
    "Ebel N, Wuersch K, Romanet V, Sharaby S, Kearns JD. (2024). QSP modeling",
    "of a transiently inactivating antibody-drug conjugate highlights benefit",
    "of short antibody half life. J Pharmacokinet Pharmacodyn 52(1):7.",
    "doi:10.1007/s10928-024-09956-1."
  )
  vignette <- "Khera_2024_dyp688"
  units <- list(
    time = "h",
    dosing = "nmol (antibody; one record per ADC species, see description)",
    concentration = "nM for plasma ADC and for every tumour species (concentration per tumour volume as written in the Krogh equations)"
  )
  dosing <- c("dar0_central", "dar1_central", "dar2_central")

  paper_specific_parameters <- c(
    "diffusivity_antibody",
    "f_inactive_adc",
    "f_dar0_inactive_adc",
    "ke_ag",
    "diffusivity_payload",
    "part_pl",
    "f_void_pl",
    "permeability_vascular_antibody",
    "permeability_vascular_payload"
  )

  compartmentData <- list(
    dar2_central = list(
      analyte = "DYP688 with two active FR900359 payloads",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    dar1_central = list(
      analyte = "DYP688 with one active FR900359 payload",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    dar0_central = list(
      analyte = "DYP688 with no active FR900359 payload",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    dar2_peripheral1 = list(
      analyte = "DYP688 with two active FR900359 payloads",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    dar1_peripheral1 = list(
      analyte = "DYP688 with one active FR900359 payload",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    dar0_peripheral1 = list(
      analyte = "DYP688 with no active FR900359 payload",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    adc_twoactive_slab1_unbound = list(
      analyte = "free DYP688 with two active FR900359 payloads (tissue concentration), radial shell 1",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_oneactive_slab1_unbound = list(
      analyte = "free DYP688 with one active FR900359 payload (tissue concentration), radial shell 1",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_noactive_slab1_unbound = list(
      analyte = "free DYP688 with no active FR900359 payload (tissue concentration), radial shell 1",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_slab1_unbound = list(
      analyte = "free cell-surface PMEL17, radial shell 1",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_twoactive_slab1_bound = list(
      analyte = "PMEL17-bound DYP688 with two active payloads, radial shell 1",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_oneactive_slab1_bound = list(
      analyte = "PMEL17-bound DYP688 with one active payload, radial shell 1",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_noactive_slab1_bound = list(
      analyte = "PMEL17-bound DYP688 with no active payload, radial shell 1",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_twoactive_slab1 = list(
      analyte = "internalised (lysosomal) DYP688 with two active payloads, radial shell 1",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_oneactive_slab1 = list(
      analyte = "internalised (lysosomal) DYP688 with one active payload, radial shell 1",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_noactive_slab1 = list(
      analyte = "internalised (lysosomal) DYP688 with no active payload, radial shell 1",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_lyso_slab1 = list(
      analyte = "released active FR900359 in the lysosome, radial shell 1",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_ext_slab1 = list(
      analyte = "extracellular active FR900359, radial shell 1",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_int_slab1 = list(
      analyte = "free intracellular (cytoplasmic) active FR900359, radial shell 1",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_slab1_bound = list(
      analyte = "intracellular FR900359 bound to Galpha-q/11, radial shell 1",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    gq_slab1_unbound = list(
      analyte = "free intracellular Galpha-q/11, radial shell 1",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_twoactive_slab2_unbound = list(
      analyte = "free DYP688 with two active FR900359 payloads (tissue concentration), radial shell 2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_oneactive_slab2_unbound = list(
      analyte = "free DYP688 with one active FR900359 payload (tissue concentration), radial shell 2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_noactive_slab2_unbound = list(
      analyte = "free DYP688 with no active FR900359 payload (tissue concentration), radial shell 2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_slab2_unbound = list(
      analyte = "free cell-surface PMEL17, radial shell 2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_twoactive_slab2_bound = list(
      analyte = "PMEL17-bound DYP688 with two active payloads, radial shell 2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_oneactive_slab2_bound = list(
      analyte = "PMEL17-bound DYP688 with one active payload, radial shell 2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_noactive_slab2_bound = list(
      analyte = "PMEL17-bound DYP688 with no active payload, radial shell 2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_twoactive_slab2 = list(
      analyte = "internalised (lysosomal) DYP688 with two active payloads, radial shell 2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_oneactive_slab2 = list(
      analyte = "internalised (lysosomal) DYP688 with one active payload, radial shell 2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_noactive_slab2 = list(
      analyte = "internalised (lysosomal) DYP688 with no active payload, radial shell 2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_lyso_slab2 = list(
      analyte = "released active FR900359 in the lysosome, radial shell 2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_ext_slab2 = list(
      analyte = "extracellular active FR900359, radial shell 2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_int_slab2 = list(
      analyte = "free intracellular (cytoplasmic) active FR900359, radial shell 2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_slab2_bound = list(
      analyte = "intracellular FR900359 bound to Galpha-q/11, radial shell 2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    gq_slab2_unbound = list(
      analyte = "free intracellular Galpha-q/11, radial shell 2",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_twoactive_slab3_unbound = list(
      analyte = "free DYP688 with two active FR900359 payloads (tissue concentration), radial shell 3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_oneactive_slab3_unbound = list(
      analyte = "free DYP688 with one active FR900359 payload (tissue concentration), radial shell 3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_noactive_slab3_unbound = list(
      analyte = "free DYP688 with no active FR900359 payload (tissue concentration), radial shell 3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_slab3_unbound = list(
      analyte = "free cell-surface PMEL17, radial shell 3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_twoactive_slab3_bound = list(
      analyte = "PMEL17-bound DYP688 with two active payloads, radial shell 3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_oneactive_slab3_bound = list(
      analyte = "PMEL17-bound DYP688 with one active payload, radial shell 3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_noactive_slab3_bound = list(
      analyte = "PMEL17-bound DYP688 with no active payload, radial shell 3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_twoactive_slab3 = list(
      analyte = "internalised (lysosomal) DYP688 with two active payloads, radial shell 3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_oneactive_slab3 = list(
      analyte = "internalised (lysosomal) DYP688 with one active payload, radial shell 3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_noactive_slab3 = list(
      analyte = "internalised (lysosomal) DYP688 with no active payload, radial shell 3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_lyso_slab3 = list(
      analyte = "released active FR900359 in the lysosome, radial shell 3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_ext_slab3 = list(
      analyte = "extracellular active FR900359, radial shell 3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_int_slab3 = list(
      analyte = "free intracellular (cytoplasmic) active FR900359, radial shell 3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_slab3_bound = list(
      analyte = "intracellular FR900359 bound to Galpha-q/11, radial shell 3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    gq_slab3_unbound = list(
      analyte = "free intracellular Galpha-q/11, radial shell 3",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_twoactive_slab4_unbound = list(
      analyte = "free DYP688 with two active FR900359 payloads (tissue concentration), radial shell 4",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_oneactive_slab4_unbound = list(
      analyte = "free DYP688 with one active FR900359 payload (tissue concentration), radial shell 4",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_noactive_slab4_unbound = list(
      analyte = "free DYP688 with no active FR900359 payload (tissue concentration), radial shell 4",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_slab4_unbound = list(
      analyte = "free cell-surface PMEL17, radial shell 4",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_twoactive_slab4_bound = list(
      analyte = "PMEL17-bound DYP688 with two active payloads, radial shell 4",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_oneactive_slab4_bound = list(
      analyte = "PMEL17-bound DYP688 with one active payload, radial shell 4",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_noactive_slab4_bound = list(
      analyte = "PMEL17-bound DYP688 with no active payload, radial shell 4",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_twoactive_slab4 = list(
      analyte = "internalised (lysosomal) DYP688 with two active payloads, radial shell 4",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_oneactive_slab4 = list(
      analyte = "internalised (lysosomal) DYP688 with one active payload, radial shell 4",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_noactive_slab4 = list(
      analyte = "internalised (lysosomal) DYP688 with no active payload, radial shell 4",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_lyso_slab4 = list(
      analyte = "released active FR900359 in the lysosome, radial shell 4",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_ext_slab4 = list(
      analyte = "extracellular active FR900359, radial shell 4",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_int_slab4 = list(
      analyte = "free intracellular (cytoplasmic) active FR900359, radial shell 4",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_slab4_bound = list(
      analyte = "intracellular FR900359 bound to Galpha-q/11, radial shell 4",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    gq_slab4_unbound = list(
      analyte = "free intracellular Galpha-q/11, radial shell 4",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_twoactive_slab5_unbound = list(
      analyte = "free DYP688 with two active FR900359 payloads (tissue concentration), radial shell 5",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_oneactive_slab5_unbound = list(
      analyte = "free DYP688 with one active FR900359 payload (tissue concentration), radial shell 5",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_noactive_slab5_unbound = list(
      analyte = "free DYP688 with no active FR900359 payload (tissue concentration), radial shell 5",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_slab5_unbound = list(
      analyte = "free cell-surface PMEL17, radial shell 5",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_twoactive_slab5_bound = list(
      analyte = "PMEL17-bound DYP688 with two active payloads, radial shell 5",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_oneactive_slab5_bound = list(
      analyte = "PMEL17-bound DYP688 with one active payload, radial shell 5",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_noactive_slab5_bound = list(
      analyte = "PMEL17-bound DYP688 with no active payload, radial shell 5",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_twoactive_slab5 = list(
      analyte = "internalised (lysosomal) DYP688 with two active payloads, radial shell 5",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_oneactive_slab5 = list(
      analyte = "internalised (lysosomal) DYP688 with one active payload, radial shell 5",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_noactive_slab5 = list(
      analyte = "internalised (lysosomal) DYP688 with no active payload, radial shell 5",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_lyso_slab5 = list(
      analyte = "released active FR900359 in the lysosome, radial shell 5",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_ext_slab5 = list(
      analyte = "extracellular active FR900359, radial shell 5",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_int_slab5 = list(
      analyte = "free intracellular (cytoplasmic) active FR900359, radial shell 5",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_slab5_bound = list(
      analyte = "intracellular FR900359 bound to Galpha-q/11, radial shell 5",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    gq_slab5_unbound = list(
      analyte = "free intracellular Galpha-q/11, radial shell 5",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_twoactive_slab6_unbound = list(
      analyte = "free DYP688 with two active FR900359 payloads (tissue concentration), radial shell 6",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_oneactive_slab6_unbound = list(
      analyte = "free DYP688 with one active FR900359 payload (tissue concentration), radial shell 6",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_noactive_slab6_unbound = list(
      analyte = "free DYP688 with no active FR900359 payload (tissue concentration), radial shell 6",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_slab6_unbound = list(
      analyte = "free cell-surface PMEL17, radial shell 6",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_twoactive_slab6_bound = list(
      analyte = "PMEL17-bound DYP688 with two active payloads, radial shell 6",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_oneactive_slab6_bound = list(
      analyte = "PMEL17-bound DYP688 with one active payload, radial shell 6",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_noactive_slab6_bound = list(
      analyte = "PMEL17-bound DYP688 with no active payload, radial shell 6",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_twoactive_slab6 = list(
      analyte = "internalised (lysosomal) DYP688 with two active payloads, radial shell 6",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_oneactive_slab6 = list(
      analyte = "internalised (lysosomal) DYP688 with one active payload, radial shell 6",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_noactive_slab6 = list(
      analyte = "internalised (lysosomal) DYP688 with no active payload, radial shell 6",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_lyso_slab6 = list(
      analyte = "released active FR900359 in the lysosome, radial shell 6",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_ext_slab6 = list(
      analyte = "extracellular active FR900359, radial shell 6",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_int_slab6 = list(
      analyte = "free intracellular (cytoplasmic) active FR900359, radial shell 6",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_slab6_bound = list(
      analyte = "intracellular FR900359 bound to Galpha-q/11, radial shell 6",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    gq_slab6_unbound = list(
      analyte = "free intracellular Galpha-q/11, radial shell 6",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_twoactive_slab7_unbound = list(
      analyte = "free DYP688 with two active FR900359 payloads (tissue concentration), radial shell 7",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_oneactive_slab7_unbound = list(
      analyte = "free DYP688 with one active FR900359 payload (tissue concentration), radial shell 7",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_noactive_slab7_unbound = list(
      analyte = "free DYP688 with no active FR900359 payload (tissue concentration), radial shell 7",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_slab7_unbound = list(
      analyte = "free cell-surface PMEL17, radial shell 7",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_twoactive_slab7_bound = list(
      analyte = "PMEL17-bound DYP688 with two active payloads, radial shell 7",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_oneactive_slab7_bound = list(
      analyte = "PMEL17-bound DYP688 with one active payload, radial shell 7",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_noactive_slab7_bound = list(
      analyte = "PMEL17-bound DYP688 with no active payload, radial shell 7",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_twoactive_slab7 = list(
      analyte = "internalised (lysosomal) DYP688 with two active payloads, radial shell 7",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_oneactive_slab7 = list(
      analyte = "internalised (lysosomal) DYP688 with one active payload, radial shell 7",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_noactive_slab7 = list(
      analyte = "internalised (lysosomal) DYP688 with no active payload, radial shell 7",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_lyso_slab7 = list(
      analyte = "released active FR900359 in the lysosome, radial shell 7",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_ext_slab7 = list(
      analyte = "extracellular active FR900359, radial shell 7",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_int_slab7 = list(
      analyte = "free intracellular (cytoplasmic) active FR900359, radial shell 7",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_slab7_bound = list(
      analyte = "intracellular FR900359 bound to Galpha-q/11, radial shell 7",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    gq_slab7_unbound = list(
      analyte = "free intracellular Galpha-q/11, radial shell 7",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_twoactive_slab8_unbound = list(
      analyte = "free DYP688 with two active FR900359 payloads (tissue concentration), radial shell 8",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_oneactive_slab8_unbound = list(
      analyte = "free DYP688 with one active FR900359 payload (tissue concentration), radial shell 8",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_noactive_slab8_unbound = list(
      analyte = "free DYP688 with no active FR900359 payload (tissue concentration), radial shell 8",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_slab8_unbound = list(
      analyte = "free cell-surface PMEL17, radial shell 8",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_twoactive_slab8_bound = list(
      analyte = "PMEL17-bound DYP688 with two active payloads, radial shell 8",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_oneactive_slab8_bound = list(
      analyte = "PMEL17-bound DYP688 with one active payload, radial shell 8",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_noactive_slab8_bound = list(
      analyte = "PMEL17-bound DYP688 with no active payload, radial shell 8",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_twoactive_slab8 = list(
      analyte = "internalised (lysosomal) DYP688 with two active payloads, radial shell 8",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_oneactive_slab8 = list(
      analyte = "internalised (lysosomal) DYP688 with one active payload, radial shell 8",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_noactive_slab8 = list(
      analyte = "internalised (lysosomal) DYP688 with no active payload, radial shell 8",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_lyso_slab8 = list(
      analyte = "released active FR900359 in the lysosome, radial shell 8",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_ext_slab8 = list(
      analyte = "extracellular active FR900359, radial shell 8",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_int_slab8 = list(
      analyte = "free intracellular (cytoplasmic) active FR900359, radial shell 8",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_slab8_bound = list(
      analyte = "intracellular FR900359 bound to Galpha-q/11, radial shell 8",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    gq_slab8_unbound = list(
      analyte = "free intracellular Galpha-q/11, radial shell 8",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_twoactive_slab9_unbound = list(
      analyte = "free DYP688 with two active FR900359 payloads (tissue concentration), radial shell 9",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_oneactive_slab9_unbound = list(
      analyte = "free DYP688 with one active FR900359 payload (tissue concentration), radial shell 9",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_noactive_slab9_unbound = list(
      analyte = "free DYP688 with no active FR900359 payload (tissue concentration), radial shell 9",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_slab9_unbound = list(
      analyte = "free cell-surface PMEL17, radial shell 9",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_twoactive_slab9_bound = list(
      analyte = "PMEL17-bound DYP688 with two active payloads, radial shell 9",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_oneactive_slab9_bound = list(
      analyte = "PMEL17-bound DYP688 with one active payload, radial shell 9",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_noactive_slab9_bound = list(
      analyte = "PMEL17-bound DYP688 with no active payload, radial shell 9",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_twoactive_slab9 = list(
      analyte = "internalised (lysosomal) DYP688 with two active payloads, radial shell 9",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_oneactive_slab9 = list(
      analyte = "internalised (lysosomal) DYP688 with one active payload, radial shell 9",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_noactive_slab9 = list(
      analyte = "internalised (lysosomal) DYP688 with no active payload, radial shell 9",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_lyso_slab9 = list(
      analyte = "released active FR900359 in the lysosome, radial shell 9",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_ext_slab9 = list(
      analyte = "extracellular active FR900359, radial shell 9",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_int_slab9 = list(
      analyte = "free intracellular (cytoplasmic) active FR900359, radial shell 9",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_slab9_bound = list(
      analyte = "intracellular FR900359 bound to Galpha-q/11, radial shell 9",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    gq_slab9_unbound = list(
      analyte = "free intracellular Galpha-q/11, radial shell 9",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_twoactive_slab10_unbound = list(
      analyte = "free DYP688 with two active FR900359 payloads (tissue concentration), radial shell 10",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_oneactive_slab10_unbound = list(
      analyte = "free DYP688 with one active FR900359 payload (tissue concentration), radial shell 10",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_noactive_slab10_unbound = list(
      analyte = "free DYP688 with no active FR900359 payload (tissue concentration), radial shell 10",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    target_slab10_unbound = list(
      analyte = "free cell-surface PMEL17, radial shell 10",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_twoactive_slab10_bound = list(
      analyte = "PMEL17-bound DYP688 with two active payloads, radial shell 10",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_oneactive_slab10_bound = list(
      analyte = "PMEL17-bound DYP688 with one active payload, radial shell 10",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_noactive_slab10_bound = list(
      analyte = "PMEL17-bound DYP688 with no active payload, radial shell 10",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_twoactive_slab10 = list(
      analyte = "internalised (lysosomal) DYP688 with two active payloads, radial shell 10",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_oneactive_slab10 = list(
      analyte = "internalised (lysosomal) DYP688 with one active payload, radial shell 10",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    adc_internal_noactive_slab10 = list(
      analyte = "internalised (lysosomal) DYP688 with no active payload, radial shell 10",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_lyso_slab10 = list(
      analyte = "released active FR900359 in the lysosome, radial shell 10",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_ext_slab10 = list(
      analyte = "extracellular active FR900359, radial shell 10",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_int_slab10 = list(
      analyte = "free intracellular (cytoplasmic) active FR900359, radial shell 10",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    payload_slab10_bound = list(
      analyte = "intracellular FR900359 bound to Galpha-q/11, radial shell 10",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    gq_slab10_unbound = list(
      analyte = "free intracellular Galpha-q/11, radial shell 10",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (female nude, 92.1 uveal melanoma xenograft); simulation model",
    n_subjects = NA_integer_,
    disease_state = "Subcutaneous 92.1 uveal melanoma cell-derived xenograft with moderate PMEL17 expression (approximately 100,000 receptors per cell)",
    dose_range = "Simulated at 1.5, 6 and 12.5 mg/kg single IV doses (Figure 4B) and the dose-fractionation regimens of the TGI study (Figure S9)",
    notes = "The Krogh cylinder model is not fitted to data (Khera 2024 Results: 'fully predictive and not fit to any data'). Plasma input is the DYP688 mouse PK model (Table 1). Predicted Galpha-q/11 inhibition was compared qualitatively with tumour pERK immunohistochemistry H-scores (Figure 4B)."
  )

  ini({
    # Plasma PK input: DYP688 mouse PK typical values (Table 1, full
    # precision from the Supplementary Material Monolix output).
    lkel <- log(0.0161)
    label("Antibody / ADC elimination rate constant kel (1/h)") # Supplement Monolix output kel_pop = 0.0161; Table 1 0.016
    lk12 <- log(0.0355)
    label("Central-to-peripheral distribution rate constant k12 (1/h)") # Supplement Monolix output k12_pop = 0.0355; Table 1 0.035
    lk21 <- log(0.0356)
    label("Peripheral-to-central distribution rate constant k21 (1/h)") # Supplement Monolix output k21_pop = 0.0356; Table 1 0.036
    lkdeg_payload <- log(0.0125)
    label("On-antibody inactivation rate constant of each active payload in plasma ki.a. (1/h)") # Supplement Monolix output kia1_pop = 0.0125; Table 1 0.013
    lvc <- log(1.53)
    label("Plasma volume of distribution Vc (mL)") # Supplement Monolix output Vc_pop = 1.53; Table 1 1.53
    f_inactive_adc <- 0.0274
    label("Fraction of inactive ADC in the dose fr (fraction)") # Supplement Monolix output fr_pop = 0.0274; Table 1 0.027
    f_dar0_inactive_adc <- fixed(0.99)
    label("Fraction of the inactive dose fraction carried as ADC with no active payload xfr (fraction)") # Supplement Monolix output xfr_pop = 0.99 (no SE)

    # Krogh cylinder geometry and antibody transport (Supplementary
    # Table 1, printed units; converted to um and h in model()).
    r_krogh <- 100
    label("Krogh cylinder radius, half the intercapillary distance R_Krogh (um)") # Supplementary Table 1, R_Krogh = 100 um
    r_capillary <- 8
    label("Capillary radius R_capillary (um)") # Supplementary Table 1, R_capillary = 8 um
    permeability_vascular_antibody <- 3e-9
    label("Vascular permeability of antibody / ADC P_ADC (m/s)") # Supplementary Table 1, P_ADC = 3 x 10^-9 m/s
    diffusivity_antibody <- 10
    label("Antibody / ADC effective diffusivity in tumour, same for all ADC species D_ADC (um^2/s)") # Supplementary Table 1, D_ADC = 10 um^2/s
    void_frac <- 0.24
    label("Tumour void fraction available to antibody epsilon (fraction)") # Supplementary Table 1, epsilon = 0.24

    # PMEL17 binding and trafficking (Supplementary Table 1).
    rbase_target <- 83.3
    label("Initial cell-surface PMEL17 concentration [Ag]0, 100,000 receptors per cell (nM)") # Supplementary Table 1, [Ag]0 = 83.3 nM (estimated from IHC)
    kon_ab <- 4.07e5
    label("Antibody / ADC association rate constant k_on,Ab (1/(M*s))") # Supplementary Table 1, k_on,Ab = 4.07 x 10^5 M^-1 s^-1 (measured)
    koff_ab <- 9.7e-3
    label("Antibody / ADC dissociation rate constant k_off,Ab (1/s)") # Supplementary Table 1, k_off,Ab = 9.7 x 10^-3 s^-1 (k_on,Ab * K_D, K_D = 23.9 nM)
    ke_ag <- 7.7e-5
    label("Internalisation rate constant of free PMEL17 k_e (1/s)") # Supplementary Table 1, k_e = 7.7 x 10^-5 s^-1
    kint <- 7.7e-5
    label("Internalisation rate constant of PMEL17-bound ADC k_int (1/s)") # Supplementary Table 1, k_int = 7.7 x 10^-5 s^-1 (assumed = k_e)
    krel <- 1.925e-5
    label("Lysosomal valine-citrulline linker hydrolysis rate constant per payload k_rel (1/s)") # Supplementary Table 1, k_rel = 1.925 x 10^-5 s^-1
    kdeg_lyso <- 8.0e-6
    label("Lysosomal ADC (antibody) degradation rate constant k_deg (1/s)") # Supplementary Table 1, k_deg = 8.0 x 10^-6 s^-1

    # Active FR900359 payload transport and Galpha-q/11 binding
    # (Supplementary Table 1).
    kin_pl <- 1.44e-4
    label("Payload cell influx (and lysosomal escape) rate constant k_in,P (1/s)") # Supplementary Table 1, k_in,P = 1.44 x 10^-4 s^-1
    kout_pl <- 7.06e-5
    label("Payload cell efflux rate constant k_out,P (1/s)") # Supplementary Table 1, k_out,P = 7.06 x 10^-5 s^-1 (k_in,P / (1 + R))
    diffusivity_payload <- 7.63
    label("Payload effective diffusion coefficient in tumour D_P,eff (um^2/s)") # Supplementary Table 1, D_P,eff = 7.63 um^2/s (D_P,equil / (1 + R))
    permeability_vascular_payload <- 1e-6
    label("Vascular permeability of payload P_P (m/s)") # Supplementary Table 1, P_P = 1 x 10^-6 m/s (estimated)
    part_pl <- 1.03
    label("Payload partition coefficient R (unitless)") # Supplementary Table 1, R = 1.03 (calculated; printed unit 'm/s')
    kon_pl <- 7.25e4
    label("Payload-Galpha-q association rate constant k_on,P (1/(M*s))") # Supplementary Table 1, k_on,P = 7.25 x 10^4 M^-1 s^-1 (k_off,P / K_D,P, K_D,P = 0.59 nM)
    koff_pl <- 4.3e-5
    label("Payload-Galpha-q dissociation rate constant k_off,P (1/s)") # Supplementary Table 1, k_off,P = 4.3 x 10^-5 (printed unit 'M^-1 s^-1')
    f_void_pl <- 0.44
    label("Cell void fraction epsilon_P (fraction)") # Supplementary Table 1, epsilon_P = 0.44 (estimated)
    rbase_gq <- 400
    label("Baseline intracellular Galpha-q/11 concentration Int_Gq (nM)") # Supplementary Table 1, Int_Gq = 400 nM (assumed)
    kdeg_gq <- 8.0e-6
    label("Galpha-q/11 turnover rate constant k_deg,Gq (1/s)") # Supplementary Table 1, k_deg,Gq = 8.0 x 10^-6 s^-1 (assumed)
  })

  model({
    # ---- Plasma PK (Supplement 'Mouse PK model structure file') ---------
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    kdeg_payload <- exp(lkdeg_payload)
    vc <- exp(lvc)

    d/dt(dar2_central) <- -k12 * dar2_central + k21 * dar2_peripheral1 - 2 * kdeg_payload * dar2_central - kel * dar2_central
    d/dt(dar1_central) <- -k12 * dar1_central + k21 * dar1_peripheral1 + 2 * kdeg_payload * dar2_central - kdeg_payload * dar1_central - kel * dar1_central
    d/dt(dar0_central) <- -k12 * dar0_central + k21 * dar0_peripheral1 + kdeg_payload * dar1_central - kel * dar0_central
    d/dt(dar2_peripheral1) <- k12 * dar2_central - k21 * dar2_peripheral1 - 2 * kdeg_payload * dar2_peripheral1
    d/dt(dar1_peripheral1) <- k12 * dar1_central - k21 * dar1_peripheral1 + 2 * kdeg_payload * dar2_peripheral1 - kdeg_payload * dar1_peripheral1
    d/dt(dar0_peripheral1) <- k12 * dar0_central - k21 * dar0_peripheral1 + kdeg_payload * dar1_peripheral1

    f(dar2_central) <- 1 - f_inactive_adc
    f(dar1_central) <- (1 - f_dar0_inactive_adc) * f_inactive_adc
    f(dar0_central) <- f_dar0_inactive_adc * f_inactive_adc

    # Plasma concentration of each ADC species, nM (nmol states, vc in mL):
    # C_plasma,ADC in the capillary boundary condition of each species.
    cp_dar2 <- 1000 * dar2_central / vc
    cp_dar1 <- 1000 * dar1_central / vc
    cp_dar0 <- 1000 * dar0_central / vc
    Cc <- cp_dar2 + cp_dar1 + cp_dar0
    Cc_active_payload <- 2 * cp_dar2 + cp_dar1

    # ---- Unit conversions to um, nM and h -------------------------------
    p_ab_h <- permeability_vascular_antibody * 1e6 * 3600
    d_ab_h <- diffusivity_antibody * 3600
    p_pl_h <- permeability_vascular_payload * 1e6 * 3600
    d_pl_h <- diffusivity_payload * 3600
    kon_ab_h <- kon_ab * 1e-9 * 3600
    koff_ab_h <- koff_ab * 3600
    ke_ag_h <- ke_ag * 3600
    kint_h <- kint * 3600
    krel_h <- krel * 3600
    kdeg_lyso_h <- kdeg_lyso * 3600
    kin_pl_h <- kin_pl * 3600
    kout_pl_h <- kout_pl * 3600
    koff_pl_h <- koff_pl * 3600
    kdeg_gq_h <- kdeg_gq * 3600
    # Antigen recycling keeps surface PMEL17 at [Ag]0 (R_s = k_e * [Ag]0)
    # and Galpha-q/11 synthesis keeps it at Int_Gq (k_syn,Gq =
    # k_deg,Gq * Int_Gq) (Supplementary Table 1).
    rs <- ke_ag_h * rbase_target
    ksyn_gq <- kdeg_gq_h * rbase_gq
    # Payload-Galpha-q binding enters as k_on,P / ((1 - epsilon_P) * R).
    kon_gq <- kon_pl * 1e-9 * 3600 / ((1 - f_void_pl) * part_pl)

    # ---- Method-of-lines grid --------------------------------------------
    # Shell i spans r = rcap + (i - 1) * dr to rcap + i * dr; r_face<i> is
    # its outer face and area_slab<i> its area per radian, so the cylindrical
    # diffusion operator (1/r) d/dr (r dC/dr) becomes the net radial flux
    # through the two faces divided by the shell area. At the capillary face
    # the flux is the Robin condition P * (C_plasma - C / epsilon) (ADC) or
    # P_P * (C_plasma,P - C_ext,P / (epsilon * (1 + R))) with C_plasma,P = 0
    # (payload); at the Krogh radius the flux is zero (Neumann).
    #
    # Per shell, following the Supplementary Data equations: free ADC
    # species C_2P, C_1P, C_0P; free target T_free; bound B_2P, B_1P, B_0P;
    # internalised C_int,2P, C_int,1P, C_int,0P; lysosomal C_lyso,P;
    # extracellular C_ext,P; intracellular C_int,P; Galpha-q-bound
    # C_bound,P; free Int_Gq. Lysosomal payload is released at 2 k_rel and
    # k_rel (linker cleavage) and 2 k_deg and k_deg (antibody degradation)
    # from the two- and one-active-payload species and escapes to the
    # cytoplasm at k_in,P.
    dr <- (r_krogh - r_capillary) / 10
    r_face1 <- r_capillary + 1 * dr
    r_face2 <- r_capillary + 2 * dr
    r_face3 <- r_capillary + 3 * dr
    r_face4 <- r_capillary + 4 * dr
    r_face5 <- r_capillary + 5 * dr
    r_face6 <- r_capillary + 6 * dr
    r_face7 <- r_capillary + 7 * dr
    r_face8 <- r_capillary + 8 * dr
    r_face9 <- r_capillary + 9 * dr
    area_slab1 <- ((r_capillary + 1 * dr)^2 - (r_capillary + 0 * dr)^2) / 2
    area_slab2 <- ((r_capillary + 2 * dr)^2 - (r_capillary + 1 * dr)^2) / 2
    area_slab3 <- ((r_capillary + 3 * dr)^2 - (r_capillary + 2 * dr)^2) / 2
    area_slab4 <- ((r_capillary + 4 * dr)^2 - (r_capillary + 3 * dr)^2) / 2
    area_slab5 <- ((r_capillary + 5 * dr)^2 - (r_capillary + 4 * dr)^2) / 2
    area_slab6 <- ((r_capillary + 6 * dr)^2 - (r_capillary + 5 * dr)^2) / 2
    area_slab7 <- ((r_capillary + 7 * dr)^2 - (r_capillary + 6 * dr)^2) / 2
    area_slab8 <- ((r_capillary + 8 * dr)^2 - (r_capillary + 7 * dr)^2) / 2
    area_slab9 <- ((r_capillary + 9 * dr)^2 - (r_capillary + 8 * dr)^2) / 2
    area_slab10 <- ((r_capillary + 10 * dr)^2 - (r_capillary + 9 * dr)^2) / 2
    d/dt(adc_twoactive_slab1_unbound) <- (r_capillary * p_ab_h * (cp_dar2 - adc_twoactive_slab1_unbound / void_frac) - (r_face1 * d_ab_h * (adc_twoactive_slab1_unbound - adc_twoactive_slab2_unbound) / dr)) / area_slab1 - kon_ab_h * adc_twoactive_slab1_unbound / void_frac * target_slab1_unbound + koff_ab_h * adc_twoactive_slab1_bound
    d/dt(adc_oneactive_slab1_unbound) <- (r_capillary * p_ab_h * (cp_dar1 - adc_oneactive_slab1_unbound / void_frac) - (r_face1 * d_ab_h * (adc_oneactive_slab1_unbound - adc_oneactive_slab2_unbound) / dr)) / area_slab1 - kon_ab_h * adc_oneactive_slab1_unbound / void_frac * target_slab1_unbound + koff_ab_h * adc_oneactive_slab1_bound
    d/dt(adc_noactive_slab1_unbound) <- (r_capillary * p_ab_h * (cp_dar0 - adc_noactive_slab1_unbound / void_frac) - (r_face1 * d_ab_h * (adc_noactive_slab1_unbound - adc_noactive_slab2_unbound) / dr)) / area_slab1 - kon_ab_h * adc_noactive_slab1_unbound / void_frac * target_slab1_unbound + koff_ab_h * adc_noactive_slab1_bound
    d/dt(target_slab1_unbound) <- rs - kon_ab_h * (adc_twoactive_slab1_unbound + adc_oneactive_slab1_unbound + adc_noactive_slab1_unbound) / void_frac * target_slab1_unbound + koff_ab_h * (adc_twoactive_slab1_bound + adc_oneactive_slab1_bound + adc_noactive_slab1_bound) - ke_ag_h * target_slab1_unbound
    d/dt(adc_twoactive_slab1_bound) <- kon_ab_h * adc_twoactive_slab1_unbound / void_frac * target_slab1_unbound - koff_ab_h * adc_twoactive_slab1_bound - kint_h * adc_twoactive_slab1_bound
    d/dt(adc_oneactive_slab1_bound) <- kon_ab_h * adc_oneactive_slab1_unbound / void_frac * target_slab1_unbound - koff_ab_h * adc_oneactive_slab1_bound - kint_h * adc_oneactive_slab1_bound
    d/dt(adc_noactive_slab1_bound) <- kon_ab_h * adc_noactive_slab1_unbound / void_frac * target_slab1_unbound - koff_ab_h * adc_noactive_slab1_bound - kint_h * adc_noactive_slab1_bound
    d/dt(adc_internal_twoactive_slab1) <- kint_h * adc_twoactive_slab1_bound - 2 * krel_h * adc_internal_twoactive_slab1 - kdeg_lyso_h * adc_internal_twoactive_slab1
    d/dt(adc_internal_oneactive_slab1) <- kint_h * adc_oneactive_slab1_bound + 2 * krel_h * adc_internal_twoactive_slab1 - krel_h * adc_internal_oneactive_slab1 - kdeg_lyso_h * adc_internal_oneactive_slab1
    d/dt(adc_internal_noactive_slab1) <- kint_h * adc_noactive_slab1_bound + krel_h * adc_internal_oneactive_slab1 - kdeg_lyso_h * adc_internal_noactive_slab1
    d/dt(payload_lyso_slab1) <- 2 * kdeg_lyso_h * adc_internal_twoactive_slab1 + kdeg_lyso_h * adc_internal_oneactive_slab1 + 2 * krel_h * adc_internal_twoactive_slab1 + krel_h * adc_internal_oneactive_slab1 - kin_pl_h * payload_lyso_slab1
    d/dt(payload_ext_slab1) <- (r_capillary * p_pl_h * (0 - payload_ext_slab1 / (void_frac * (1 + part_pl))) - (r_face1 * d_pl_h * (payload_ext_slab1 - payload_ext_slab2) / dr)) / area_slab1 - kin_pl_h * (1 - f_void_pl) / f_void_pl * payload_ext_slab1 + kout_pl_h * payload_int_slab1
    d/dt(payload_int_slab1) <- kin_pl_h * (1 - f_void_pl) / f_void_pl * payload_ext_slab1 - kout_pl_h * payload_int_slab1 - kon_gq * gq_slab1_unbound * payload_int_slab1 + koff_pl_h * payload_slab1_bound + kin_pl_h * payload_lyso_slab1
    d/dt(payload_slab1_bound) <- kon_gq * gq_slab1_unbound * payload_int_slab1 - koff_pl_h * payload_slab1_bound
    d/dt(gq_slab1_unbound) <- ksyn_gq - kdeg_gq_h * gq_slab1_unbound - kon_gq * gq_slab1_unbound * payload_int_slab1 + koff_pl_h * payload_slab1_bound
    target_slab1_unbound(0) <- rbase_target
    gq_slab1_unbound(0) <- rbase_gq
    d/dt(adc_twoactive_slab2_unbound) <- (r_face1 * d_ab_h * (adc_twoactive_slab1_unbound - adc_twoactive_slab2_unbound) / dr - (r_face2 * d_ab_h * (adc_twoactive_slab2_unbound - adc_twoactive_slab3_unbound) / dr)) / area_slab2 - kon_ab_h * adc_twoactive_slab2_unbound / void_frac * target_slab2_unbound + koff_ab_h * adc_twoactive_slab2_bound
    d/dt(adc_oneactive_slab2_unbound) <- (r_face1 * d_ab_h * (adc_oneactive_slab1_unbound - adc_oneactive_slab2_unbound) / dr - (r_face2 * d_ab_h * (adc_oneactive_slab2_unbound - adc_oneactive_slab3_unbound) / dr)) / area_slab2 - kon_ab_h * adc_oneactive_slab2_unbound / void_frac * target_slab2_unbound + koff_ab_h * adc_oneactive_slab2_bound
    d/dt(adc_noactive_slab2_unbound) <- (r_face1 * d_ab_h * (adc_noactive_slab1_unbound - adc_noactive_slab2_unbound) / dr - (r_face2 * d_ab_h * (adc_noactive_slab2_unbound - adc_noactive_slab3_unbound) / dr)) / area_slab2 - kon_ab_h * adc_noactive_slab2_unbound / void_frac * target_slab2_unbound + koff_ab_h * adc_noactive_slab2_bound
    d/dt(target_slab2_unbound) <- rs - kon_ab_h * (adc_twoactive_slab2_unbound + adc_oneactive_slab2_unbound + adc_noactive_slab2_unbound) / void_frac * target_slab2_unbound + koff_ab_h * (adc_twoactive_slab2_bound + adc_oneactive_slab2_bound + adc_noactive_slab2_bound) - ke_ag_h * target_slab2_unbound
    d/dt(adc_twoactive_slab2_bound) <- kon_ab_h * adc_twoactive_slab2_unbound / void_frac * target_slab2_unbound - koff_ab_h * adc_twoactive_slab2_bound - kint_h * adc_twoactive_slab2_bound
    d/dt(adc_oneactive_slab2_bound) <- kon_ab_h * adc_oneactive_slab2_unbound / void_frac * target_slab2_unbound - koff_ab_h * adc_oneactive_slab2_bound - kint_h * adc_oneactive_slab2_bound
    d/dt(adc_noactive_slab2_bound) <- kon_ab_h * adc_noactive_slab2_unbound / void_frac * target_slab2_unbound - koff_ab_h * adc_noactive_slab2_bound - kint_h * adc_noactive_slab2_bound
    d/dt(adc_internal_twoactive_slab2) <- kint_h * adc_twoactive_slab2_bound - 2 * krel_h * adc_internal_twoactive_slab2 - kdeg_lyso_h * adc_internal_twoactive_slab2
    d/dt(adc_internal_oneactive_slab2) <- kint_h * adc_oneactive_slab2_bound + 2 * krel_h * adc_internal_twoactive_slab2 - krel_h * adc_internal_oneactive_slab2 - kdeg_lyso_h * adc_internal_oneactive_slab2
    d/dt(adc_internal_noactive_slab2) <- kint_h * adc_noactive_slab2_bound + krel_h * adc_internal_oneactive_slab2 - kdeg_lyso_h * adc_internal_noactive_slab2
    d/dt(payload_lyso_slab2) <- 2 * kdeg_lyso_h * adc_internal_twoactive_slab2 + kdeg_lyso_h * adc_internal_oneactive_slab2 + 2 * krel_h * adc_internal_twoactive_slab2 + krel_h * adc_internal_oneactive_slab2 - kin_pl_h * payload_lyso_slab2
    d/dt(payload_ext_slab2) <- (r_face1 * d_pl_h * (payload_ext_slab1 - payload_ext_slab2) / dr - (r_face2 * d_pl_h * (payload_ext_slab2 - payload_ext_slab3) / dr)) / area_slab2 - kin_pl_h * (1 - f_void_pl) / f_void_pl * payload_ext_slab2 + kout_pl_h * payload_int_slab2
    d/dt(payload_int_slab2) <- kin_pl_h * (1 - f_void_pl) / f_void_pl * payload_ext_slab2 - kout_pl_h * payload_int_slab2 - kon_gq * gq_slab2_unbound * payload_int_slab2 + koff_pl_h * payload_slab2_bound + kin_pl_h * payload_lyso_slab2
    d/dt(payload_slab2_bound) <- kon_gq * gq_slab2_unbound * payload_int_slab2 - koff_pl_h * payload_slab2_bound
    d/dt(gq_slab2_unbound) <- ksyn_gq - kdeg_gq_h * gq_slab2_unbound - kon_gq * gq_slab2_unbound * payload_int_slab2 + koff_pl_h * payload_slab2_bound
    target_slab2_unbound(0) <- rbase_target
    gq_slab2_unbound(0) <- rbase_gq
    d/dt(adc_twoactive_slab3_unbound) <- (r_face2 * d_ab_h * (adc_twoactive_slab2_unbound - adc_twoactive_slab3_unbound) / dr - (r_face3 * d_ab_h * (adc_twoactive_slab3_unbound - adc_twoactive_slab4_unbound) / dr)) / area_slab3 - kon_ab_h * adc_twoactive_slab3_unbound / void_frac * target_slab3_unbound + koff_ab_h * adc_twoactive_slab3_bound
    d/dt(adc_oneactive_slab3_unbound) <- (r_face2 * d_ab_h * (adc_oneactive_slab2_unbound - adc_oneactive_slab3_unbound) / dr - (r_face3 * d_ab_h * (adc_oneactive_slab3_unbound - adc_oneactive_slab4_unbound) / dr)) / area_slab3 - kon_ab_h * adc_oneactive_slab3_unbound / void_frac * target_slab3_unbound + koff_ab_h * adc_oneactive_slab3_bound
    d/dt(adc_noactive_slab3_unbound) <- (r_face2 * d_ab_h * (adc_noactive_slab2_unbound - adc_noactive_slab3_unbound) / dr - (r_face3 * d_ab_h * (adc_noactive_slab3_unbound - adc_noactive_slab4_unbound) / dr)) / area_slab3 - kon_ab_h * adc_noactive_slab3_unbound / void_frac * target_slab3_unbound + koff_ab_h * adc_noactive_slab3_bound
    d/dt(target_slab3_unbound) <- rs - kon_ab_h * (adc_twoactive_slab3_unbound + adc_oneactive_slab3_unbound + adc_noactive_slab3_unbound) / void_frac * target_slab3_unbound + koff_ab_h * (adc_twoactive_slab3_bound + adc_oneactive_slab3_bound + adc_noactive_slab3_bound) - ke_ag_h * target_slab3_unbound
    d/dt(adc_twoactive_slab3_bound) <- kon_ab_h * adc_twoactive_slab3_unbound / void_frac * target_slab3_unbound - koff_ab_h * adc_twoactive_slab3_bound - kint_h * adc_twoactive_slab3_bound
    d/dt(adc_oneactive_slab3_bound) <- kon_ab_h * adc_oneactive_slab3_unbound / void_frac * target_slab3_unbound - koff_ab_h * adc_oneactive_slab3_bound - kint_h * adc_oneactive_slab3_bound
    d/dt(adc_noactive_slab3_bound) <- kon_ab_h * adc_noactive_slab3_unbound / void_frac * target_slab3_unbound - koff_ab_h * adc_noactive_slab3_bound - kint_h * adc_noactive_slab3_bound
    d/dt(adc_internal_twoactive_slab3) <- kint_h * adc_twoactive_slab3_bound - 2 * krel_h * adc_internal_twoactive_slab3 - kdeg_lyso_h * adc_internal_twoactive_slab3
    d/dt(adc_internal_oneactive_slab3) <- kint_h * adc_oneactive_slab3_bound + 2 * krel_h * adc_internal_twoactive_slab3 - krel_h * adc_internal_oneactive_slab3 - kdeg_lyso_h * adc_internal_oneactive_slab3
    d/dt(adc_internal_noactive_slab3) <- kint_h * adc_noactive_slab3_bound + krel_h * adc_internal_oneactive_slab3 - kdeg_lyso_h * adc_internal_noactive_slab3
    d/dt(payload_lyso_slab3) <- 2 * kdeg_lyso_h * adc_internal_twoactive_slab3 + kdeg_lyso_h * adc_internal_oneactive_slab3 + 2 * krel_h * adc_internal_twoactive_slab3 + krel_h * adc_internal_oneactive_slab3 - kin_pl_h * payload_lyso_slab3
    d/dt(payload_ext_slab3) <- (r_face2 * d_pl_h * (payload_ext_slab2 - payload_ext_slab3) / dr - (r_face3 * d_pl_h * (payload_ext_slab3 - payload_ext_slab4) / dr)) / area_slab3 - kin_pl_h * (1 - f_void_pl) / f_void_pl * payload_ext_slab3 + kout_pl_h * payload_int_slab3
    d/dt(payload_int_slab3) <- kin_pl_h * (1 - f_void_pl) / f_void_pl * payload_ext_slab3 - kout_pl_h * payload_int_slab3 - kon_gq * gq_slab3_unbound * payload_int_slab3 + koff_pl_h * payload_slab3_bound + kin_pl_h * payload_lyso_slab3
    d/dt(payload_slab3_bound) <- kon_gq * gq_slab3_unbound * payload_int_slab3 - koff_pl_h * payload_slab3_bound
    d/dt(gq_slab3_unbound) <- ksyn_gq - kdeg_gq_h * gq_slab3_unbound - kon_gq * gq_slab3_unbound * payload_int_slab3 + koff_pl_h * payload_slab3_bound
    target_slab3_unbound(0) <- rbase_target
    gq_slab3_unbound(0) <- rbase_gq
    d/dt(adc_twoactive_slab4_unbound) <- (r_face3 * d_ab_h * (adc_twoactive_slab3_unbound - adc_twoactive_slab4_unbound) / dr - (r_face4 * d_ab_h * (adc_twoactive_slab4_unbound - adc_twoactive_slab5_unbound) / dr)) / area_slab4 - kon_ab_h * adc_twoactive_slab4_unbound / void_frac * target_slab4_unbound + koff_ab_h * adc_twoactive_slab4_bound
    d/dt(adc_oneactive_slab4_unbound) <- (r_face3 * d_ab_h * (adc_oneactive_slab3_unbound - adc_oneactive_slab4_unbound) / dr - (r_face4 * d_ab_h * (adc_oneactive_slab4_unbound - adc_oneactive_slab5_unbound) / dr)) / area_slab4 - kon_ab_h * adc_oneactive_slab4_unbound / void_frac * target_slab4_unbound + koff_ab_h * adc_oneactive_slab4_bound
    d/dt(adc_noactive_slab4_unbound) <- (r_face3 * d_ab_h * (adc_noactive_slab3_unbound - adc_noactive_slab4_unbound) / dr - (r_face4 * d_ab_h * (adc_noactive_slab4_unbound - adc_noactive_slab5_unbound) / dr)) / area_slab4 - kon_ab_h * adc_noactive_slab4_unbound / void_frac * target_slab4_unbound + koff_ab_h * adc_noactive_slab4_bound
    d/dt(target_slab4_unbound) <- rs - kon_ab_h * (adc_twoactive_slab4_unbound + adc_oneactive_slab4_unbound + adc_noactive_slab4_unbound) / void_frac * target_slab4_unbound + koff_ab_h * (adc_twoactive_slab4_bound + adc_oneactive_slab4_bound + adc_noactive_slab4_bound) - ke_ag_h * target_slab4_unbound
    d/dt(adc_twoactive_slab4_bound) <- kon_ab_h * adc_twoactive_slab4_unbound / void_frac * target_slab4_unbound - koff_ab_h * adc_twoactive_slab4_bound - kint_h * adc_twoactive_slab4_bound
    d/dt(adc_oneactive_slab4_bound) <- kon_ab_h * adc_oneactive_slab4_unbound / void_frac * target_slab4_unbound - koff_ab_h * adc_oneactive_slab4_bound - kint_h * adc_oneactive_slab4_bound
    d/dt(adc_noactive_slab4_bound) <- kon_ab_h * adc_noactive_slab4_unbound / void_frac * target_slab4_unbound - koff_ab_h * adc_noactive_slab4_bound - kint_h * adc_noactive_slab4_bound
    d/dt(adc_internal_twoactive_slab4) <- kint_h * adc_twoactive_slab4_bound - 2 * krel_h * adc_internal_twoactive_slab4 - kdeg_lyso_h * adc_internal_twoactive_slab4
    d/dt(adc_internal_oneactive_slab4) <- kint_h * adc_oneactive_slab4_bound + 2 * krel_h * adc_internal_twoactive_slab4 - krel_h * adc_internal_oneactive_slab4 - kdeg_lyso_h * adc_internal_oneactive_slab4
    d/dt(adc_internal_noactive_slab4) <- kint_h * adc_noactive_slab4_bound + krel_h * adc_internal_oneactive_slab4 - kdeg_lyso_h * adc_internal_noactive_slab4
    d/dt(payload_lyso_slab4) <- 2 * kdeg_lyso_h * adc_internal_twoactive_slab4 + kdeg_lyso_h * adc_internal_oneactive_slab4 + 2 * krel_h * adc_internal_twoactive_slab4 + krel_h * adc_internal_oneactive_slab4 - kin_pl_h * payload_lyso_slab4
    d/dt(payload_ext_slab4) <- (r_face3 * d_pl_h * (payload_ext_slab3 - payload_ext_slab4) / dr - (r_face4 * d_pl_h * (payload_ext_slab4 - payload_ext_slab5) / dr)) / area_slab4 - kin_pl_h * (1 - f_void_pl) / f_void_pl * payload_ext_slab4 + kout_pl_h * payload_int_slab4
    d/dt(payload_int_slab4) <- kin_pl_h * (1 - f_void_pl) / f_void_pl * payload_ext_slab4 - kout_pl_h * payload_int_slab4 - kon_gq * gq_slab4_unbound * payload_int_slab4 + koff_pl_h * payload_slab4_bound + kin_pl_h * payload_lyso_slab4
    d/dt(payload_slab4_bound) <- kon_gq * gq_slab4_unbound * payload_int_slab4 - koff_pl_h * payload_slab4_bound
    d/dt(gq_slab4_unbound) <- ksyn_gq - kdeg_gq_h * gq_slab4_unbound - kon_gq * gq_slab4_unbound * payload_int_slab4 + koff_pl_h * payload_slab4_bound
    target_slab4_unbound(0) <- rbase_target
    gq_slab4_unbound(0) <- rbase_gq
    d/dt(adc_twoactive_slab5_unbound) <- (r_face4 * d_ab_h * (adc_twoactive_slab4_unbound - adc_twoactive_slab5_unbound) / dr - (r_face5 * d_ab_h * (adc_twoactive_slab5_unbound - adc_twoactive_slab6_unbound) / dr)) / area_slab5 - kon_ab_h * adc_twoactive_slab5_unbound / void_frac * target_slab5_unbound + koff_ab_h * adc_twoactive_slab5_bound
    d/dt(adc_oneactive_slab5_unbound) <- (r_face4 * d_ab_h * (adc_oneactive_slab4_unbound - adc_oneactive_slab5_unbound) / dr - (r_face5 * d_ab_h * (adc_oneactive_slab5_unbound - adc_oneactive_slab6_unbound) / dr)) / area_slab5 - kon_ab_h * adc_oneactive_slab5_unbound / void_frac * target_slab5_unbound + koff_ab_h * adc_oneactive_slab5_bound
    d/dt(adc_noactive_slab5_unbound) <- (r_face4 * d_ab_h * (adc_noactive_slab4_unbound - adc_noactive_slab5_unbound) / dr - (r_face5 * d_ab_h * (adc_noactive_slab5_unbound - adc_noactive_slab6_unbound) / dr)) / area_slab5 - kon_ab_h * adc_noactive_slab5_unbound / void_frac * target_slab5_unbound + koff_ab_h * adc_noactive_slab5_bound
    d/dt(target_slab5_unbound) <- rs - kon_ab_h * (adc_twoactive_slab5_unbound + adc_oneactive_slab5_unbound + adc_noactive_slab5_unbound) / void_frac * target_slab5_unbound + koff_ab_h * (adc_twoactive_slab5_bound + adc_oneactive_slab5_bound + adc_noactive_slab5_bound) - ke_ag_h * target_slab5_unbound
    d/dt(adc_twoactive_slab5_bound) <- kon_ab_h * adc_twoactive_slab5_unbound / void_frac * target_slab5_unbound - koff_ab_h * adc_twoactive_slab5_bound - kint_h * adc_twoactive_slab5_bound
    d/dt(adc_oneactive_slab5_bound) <- kon_ab_h * adc_oneactive_slab5_unbound / void_frac * target_slab5_unbound - koff_ab_h * adc_oneactive_slab5_bound - kint_h * adc_oneactive_slab5_bound
    d/dt(adc_noactive_slab5_bound) <- kon_ab_h * adc_noactive_slab5_unbound / void_frac * target_slab5_unbound - koff_ab_h * adc_noactive_slab5_bound - kint_h * adc_noactive_slab5_bound
    d/dt(adc_internal_twoactive_slab5) <- kint_h * adc_twoactive_slab5_bound - 2 * krel_h * adc_internal_twoactive_slab5 - kdeg_lyso_h * adc_internal_twoactive_slab5
    d/dt(adc_internal_oneactive_slab5) <- kint_h * adc_oneactive_slab5_bound + 2 * krel_h * adc_internal_twoactive_slab5 - krel_h * adc_internal_oneactive_slab5 - kdeg_lyso_h * adc_internal_oneactive_slab5
    d/dt(adc_internal_noactive_slab5) <- kint_h * adc_noactive_slab5_bound + krel_h * adc_internal_oneactive_slab5 - kdeg_lyso_h * adc_internal_noactive_slab5
    d/dt(payload_lyso_slab5) <- 2 * kdeg_lyso_h * adc_internal_twoactive_slab5 + kdeg_lyso_h * adc_internal_oneactive_slab5 + 2 * krel_h * adc_internal_twoactive_slab5 + krel_h * adc_internal_oneactive_slab5 - kin_pl_h * payload_lyso_slab5
    d/dt(payload_ext_slab5) <- (r_face4 * d_pl_h * (payload_ext_slab4 - payload_ext_slab5) / dr - (r_face5 * d_pl_h * (payload_ext_slab5 - payload_ext_slab6) / dr)) / area_slab5 - kin_pl_h * (1 - f_void_pl) / f_void_pl * payload_ext_slab5 + kout_pl_h * payload_int_slab5
    d/dt(payload_int_slab5) <- kin_pl_h * (1 - f_void_pl) / f_void_pl * payload_ext_slab5 - kout_pl_h * payload_int_slab5 - kon_gq * gq_slab5_unbound * payload_int_slab5 + koff_pl_h * payload_slab5_bound + kin_pl_h * payload_lyso_slab5
    d/dt(payload_slab5_bound) <- kon_gq * gq_slab5_unbound * payload_int_slab5 - koff_pl_h * payload_slab5_bound
    d/dt(gq_slab5_unbound) <- ksyn_gq - kdeg_gq_h * gq_slab5_unbound - kon_gq * gq_slab5_unbound * payload_int_slab5 + koff_pl_h * payload_slab5_bound
    target_slab5_unbound(0) <- rbase_target
    gq_slab5_unbound(0) <- rbase_gq
    d/dt(adc_twoactive_slab6_unbound) <- (r_face5 * d_ab_h * (adc_twoactive_slab5_unbound - adc_twoactive_slab6_unbound) / dr - (r_face6 * d_ab_h * (adc_twoactive_slab6_unbound - adc_twoactive_slab7_unbound) / dr)) / area_slab6 - kon_ab_h * adc_twoactive_slab6_unbound / void_frac * target_slab6_unbound + koff_ab_h * adc_twoactive_slab6_bound
    d/dt(adc_oneactive_slab6_unbound) <- (r_face5 * d_ab_h * (adc_oneactive_slab5_unbound - adc_oneactive_slab6_unbound) / dr - (r_face6 * d_ab_h * (adc_oneactive_slab6_unbound - adc_oneactive_slab7_unbound) / dr)) / area_slab6 - kon_ab_h * adc_oneactive_slab6_unbound / void_frac * target_slab6_unbound + koff_ab_h * adc_oneactive_slab6_bound
    d/dt(adc_noactive_slab6_unbound) <- (r_face5 * d_ab_h * (adc_noactive_slab5_unbound - adc_noactive_slab6_unbound) / dr - (r_face6 * d_ab_h * (adc_noactive_slab6_unbound - adc_noactive_slab7_unbound) / dr)) / area_slab6 - kon_ab_h * adc_noactive_slab6_unbound / void_frac * target_slab6_unbound + koff_ab_h * adc_noactive_slab6_bound
    d/dt(target_slab6_unbound) <- rs - kon_ab_h * (adc_twoactive_slab6_unbound + adc_oneactive_slab6_unbound + adc_noactive_slab6_unbound) / void_frac * target_slab6_unbound + koff_ab_h * (adc_twoactive_slab6_bound + adc_oneactive_slab6_bound + adc_noactive_slab6_bound) - ke_ag_h * target_slab6_unbound
    d/dt(adc_twoactive_slab6_bound) <- kon_ab_h * adc_twoactive_slab6_unbound / void_frac * target_slab6_unbound - koff_ab_h * adc_twoactive_slab6_bound - kint_h * adc_twoactive_slab6_bound
    d/dt(adc_oneactive_slab6_bound) <- kon_ab_h * adc_oneactive_slab6_unbound / void_frac * target_slab6_unbound - koff_ab_h * adc_oneactive_slab6_bound - kint_h * adc_oneactive_slab6_bound
    d/dt(adc_noactive_slab6_bound) <- kon_ab_h * adc_noactive_slab6_unbound / void_frac * target_slab6_unbound - koff_ab_h * adc_noactive_slab6_bound - kint_h * adc_noactive_slab6_bound
    d/dt(adc_internal_twoactive_slab6) <- kint_h * adc_twoactive_slab6_bound - 2 * krel_h * adc_internal_twoactive_slab6 - kdeg_lyso_h * adc_internal_twoactive_slab6
    d/dt(adc_internal_oneactive_slab6) <- kint_h * adc_oneactive_slab6_bound + 2 * krel_h * adc_internal_twoactive_slab6 - krel_h * adc_internal_oneactive_slab6 - kdeg_lyso_h * adc_internal_oneactive_slab6
    d/dt(adc_internal_noactive_slab6) <- kint_h * adc_noactive_slab6_bound + krel_h * adc_internal_oneactive_slab6 - kdeg_lyso_h * adc_internal_noactive_slab6
    d/dt(payload_lyso_slab6) <- 2 * kdeg_lyso_h * adc_internal_twoactive_slab6 + kdeg_lyso_h * adc_internal_oneactive_slab6 + 2 * krel_h * adc_internal_twoactive_slab6 + krel_h * adc_internal_oneactive_slab6 - kin_pl_h * payload_lyso_slab6
    d/dt(payload_ext_slab6) <- (r_face5 * d_pl_h * (payload_ext_slab5 - payload_ext_slab6) / dr - (r_face6 * d_pl_h * (payload_ext_slab6 - payload_ext_slab7) / dr)) / area_slab6 - kin_pl_h * (1 - f_void_pl) / f_void_pl * payload_ext_slab6 + kout_pl_h * payload_int_slab6
    d/dt(payload_int_slab6) <- kin_pl_h * (1 - f_void_pl) / f_void_pl * payload_ext_slab6 - kout_pl_h * payload_int_slab6 - kon_gq * gq_slab6_unbound * payload_int_slab6 + koff_pl_h * payload_slab6_bound + kin_pl_h * payload_lyso_slab6
    d/dt(payload_slab6_bound) <- kon_gq * gq_slab6_unbound * payload_int_slab6 - koff_pl_h * payload_slab6_bound
    d/dt(gq_slab6_unbound) <- ksyn_gq - kdeg_gq_h * gq_slab6_unbound - kon_gq * gq_slab6_unbound * payload_int_slab6 + koff_pl_h * payload_slab6_bound
    target_slab6_unbound(0) <- rbase_target
    gq_slab6_unbound(0) <- rbase_gq
    d/dt(adc_twoactive_slab7_unbound) <- (r_face6 * d_ab_h * (adc_twoactive_slab6_unbound - adc_twoactive_slab7_unbound) / dr - (r_face7 * d_ab_h * (adc_twoactive_slab7_unbound - adc_twoactive_slab8_unbound) / dr)) / area_slab7 - kon_ab_h * adc_twoactive_slab7_unbound / void_frac * target_slab7_unbound + koff_ab_h * adc_twoactive_slab7_bound
    d/dt(adc_oneactive_slab7_unbound) <- (r_face6 * d_ab_h * (adc_oneactive_slab6_unbound - adc_oneactive_slab7_unbound) / dr - (r_face7 * d_ab_h * (adc_oneactive_slab7_unbound - adc_oneactive_slab8_unbound) / dr)) / area_slab7 - kon_ab_h * adc_oneactive_slab7_unbound / void_frac * target_slab7_unbound + koff_ab_h * adc_oneactive_slab7_bound
    d/dt(adc_noactive_slab7_unbound) <- (r_face6 * d_ab_h * (adc_noactive_slab6_unbound - adc_noactive_slab7_unbound) / dr - (r_face7 * d_ab_h * (adc_noactive_slab7_unbound - adc_noactive_slab8_unbound) / dr)) / area_slab7 - kon_ab_h * adc_noactive_slab7_unbound / void_frac * target_slab7_unbound + koff_ab_h * adc_noactive_slab7_bound
    d/dt(target_slab7_unbound) <- rs - kon_ab_h * (adc_twoactive_slab7_unbound + adc_oneactive_slab7_unbound + adc_noactive_slab7_unbound) / void_frac * target_slab7_unbound + koff_ab_h * (adc_twoactive_slab7_bound + adc_oneactive_slab7_bound + adc_noactive_slab7_bound) - ke_ag_h * target_slab7_unbound
    d/dt(adc_twoactive_slab7_bound) <- kon_ab_h * adc_twoactive_slab7_unbound / void_frac * target_slab7_unbound - koff_ab_h * adc_twoactive_slab7_bound - kint_h * adc_twoactive_slab7_bound
    d/dt(adc_oneactive_slab7_bound) <- kon_ab_h * adc_oneactive_slab7_unbound / void_frac * target_slab7_unbound - koff_ab_h * adc_oneactive_slab7_bound - kint_h * adc_oneactive_slab7_bound
    d/dt(adc_noactive_slab7_bound) <- kon_ab_h * adc_noactive_slab7_unbound / void_frac * target_slab7_unbound - koff_ab_h * adc_noactive_slab7_bound - kint_h * adc_noactive_slab7_bound
    d/dt(adc_internal_twoactive_slab7) <- kint_h * adc_twoactive_slab7_bound - 2 * krel_h * adc_internal_twoactive_slab7 - kdeg_lyso_h * adc_internal_twoactive_slab7
    d/dt(adc_internal_oneactive_slab7) <- kint_h * adc_oneactive_slab7_bound + 2 * krel_h * adc_internal_twoactive_slab7 - krel_h * adc_internal_oneactive_slab7 - kdeg_lyso_h * adc_internal_oneactive_slab7
    d/dt(adc_internal_noactive_slab7) <- kint_h * adc_noactive_slab7_bound + krel_h * adc_internal_oneactive_slab7 - kdeg_lyso_h * adc_internal_noactive_slab7
    d/dt(payload_lyso_slab7) <- 2 * kdeg_lyso_h * adc_internal_twoactive_slab7 + kdeg_lyso_h * adc_internal_oneactive_slab7 + 2 * krel_h * adc_internal_twoactive_slab7 + krel_h * adc_internal_oneactive_slab7 - kin_pl_h * payload_lyso_slab7
    d/dt(payload_ext_slab7) <- (r_face6 * d_pl_h * (payload_ext_slab6 - payload_ext_slab7) / dr - (r_face7 * d_pl_h * (payload_ext_slab7 - payload_ext_slab8) / dr)) / area_slab7 - kin_pl_h * (1 - f_void_pl) / f_void_pl * payload_ext_slab7 + kout_pl_h * payload_int_slab7
    d/dt(payload_int_slab7) <- kin_pl_h * (1 - f_void_pl) / f_void_pl * payload_ext_slab7 - kout_pl_h * payload_int_slab7 - kon_gq * gq_slab7_unbound * payload_int_slab7 + koff_pl_h * payload_slab7_bound + kin_pl_h * payload_lyso_slab7
    d/dt(payload_slab7_bound) <- kon_gq * gq_slab7_unbound * payload_int_slab7 - koff_pl_h * payload_slab7_bound
    d/dt(gq_slab7_unbound) <- ksyn_gq - kdeg_gq_h * gq_slab7_unbound - kon_gq * gq_slab7_unbound * payload_int_slab7 + koff_pl_h * payload_slab7_bound
    target_slab7_unbound(0) <- rbase_target
    gq_slab7_unbound(0) <- rbase_gq
    d/dt(adc_twoactive_slab8_unbound) <- (r_face7 * d_ab_h * (adc_twoactive_slab7_unbound - adc_twoactive_slab8_unbound) / dr - (r_face8 * d_ab_h * (adc_twoactive_slab8_unbound - adc_twoactive_slab9_unbound) / dr)) / area_slab8 - kon_ab_h * adc_twoactive_slab8_unbound / void_frac * target_slab8_unbound + koff_ab_h * adc_twoactive_slab8_bound
    d/dt(adc_oneactive_slab8_unbound) <- (r_face7 * d_ab_h * (adc_oneactive_slab7_unbound - adc_oneactive_slab8_unbound) / dr - (r_face8 * d_ab_h * (adc_oneactive_slab8_unbound - adc_oneactive_slab9_unbound) / dr)) / area_slab8 - kon_ab_h * adc_oneactive_slab8_unbound / void_frac * target_slab8_unbound + koff_ab_h * adc_oneactive_slab8_bound
    d/dt(adc_noactive_slab8_unbound) <- (r_face7 * d_ab_h * (adc_noactive_slab7_unbound - adc_noactive_slab8_unbound) / dr - (r_face8 * d_ab_h * (adc_noactive_slab8_unbound - adc_noactive_slab9_unbound) / dr)) / area_slab8 - kon_ab_h * adc_noactive_slab8_unbound / void_frac * target_slab8_unbound + koff_ab_h * adc_noactive_slab8_bound
    d/dt(target_slab8_unbound) <- rs - kon_ab_h * (adc_twoactive_slab8_unbound + adc_oneactive_slab8_unbound + adc_noactive_slab8_unbound) / void_frac * target_slab8_unbound + koff_ab_h * (adc_twoactive_slab8_bound + adc_oneactive_slab8_bound + adc_noactive_slab8_bound) - ke_ag_h * target_slab8_unbound
    d/dt(adc_twoactive_slab8_bound) <- kon_ab_h * adc_twoactive_slab8_unbound / void_frac * target_slab8_unbound - koff_ab_h * adc_twoactive_slab8_bound - kint_h * adc_twoactive_slab8_bound
    d/dt(adc_oneactive_slab8_bound) <- kon_ab_h * adc_oneactive_slab8_unbound / void_frac * target_slab8_unbound - koff_ab_h * adc_oneactive_slab8_bound - kint_h * adc_oneactive_slab8_bound
    d/dt(adc_noactive_slab8_bound) <- kon_ab_h * adc_noactive_slab8_unbound / void_frac * target_slab8_unbound - koff_ab_h * adc_noactive_slab8_bound - kint_h * adc_noactive_slab8_bound
    d/dt(adc_internal_twoactive_slab8) <- kint_h * adc_twoactive_slab8_bound - 2 * krel_h * adc_internal_twoactive_slab8 - kdeg_lyso_h * adc_internal_twoactive_slab8
    d/dt(adc_internal_oneactive_slab8) <- kint_h * adc_oneactive_slab8_bound + 2 * krel_h * adc_internal_twoactive_slab8 - krel_h * adc_internal_oneactive_slab8 - kdeg_lyso_h * adc_internal_oneactive_slab8
    d/dt(adc_internal_noactive_slab8) <- kint_h * adc_noactive_slab8_bound + krel_h * adc_internal_oneactive_slab8 - kdeg_lyso_h * adc_internal_noactive_slab8
    d/dt(payload_lyso_slab8) <- 2 * kdeg_lyso_h * adc_internal_twoactive_slab8 + kdeg_lyso_h * adc_internal_oneactive_slab8 + 2 * krel_h * adc_internal_twoactive_slab8 + krel_h * adc_internal_oneactive_slab8 - kin_pl_h * payload_lyso_slab8
    d/dt(payload_ext_slab8) <- (r_face7 * d_pl_h * (payload_ext_slab7 - payload_ext_slab8) / dr - (r_face8 * d_pl_h * (payload_ext_slab8 - payload_ext_slab9) / dr)) / area_slab8 - kin_pl_h * (1 - f_void_pl) / f_void_pl * payload_ext_slab8 + kout_pl_h * payload_int_slab8
    d/dt(payload_int_slab8) <- kin_pl_h * (1 - f_void_pl) / f_void_pl * payload_ext_slab8 - kout_pl_h * payload_int_slab8 - kon_gq * gq_slab8_unbound * payload_int_slab8 + koff_pl_h * payload_slab8_bound + kin_pl_h * payload_lyso_slab8
    d/dt(payload_slab8_bound) <- kon_gq * gq_slab8_unbound * payload_int_slab8 - koff_pl_h * payload_slab8_bound
    d/dt(gq_slab8_unbound) <- ksyn_gq - kdeg_gq_h * gq_slab8_unbound - kon_gq * gq_slab8_unbound * payload_int_slab8 + koff_pl_h * payload_slab8_bound
    target_slab8_unbound(0) <- rbase_target
    gq_slab8_unbound(0) <- rbase_gq
    d/dt(adc_twoactive_slab9_unbound) <- (r_face8 * d_ab_h * (adc_twoactive_slab8_unbound - adc_twoactive_slab9_unbound) / dr - (r_face9 * d_ab_h * (adc_twoactive_slab9_unbound - adc_twoactive_slab10_unbound) / dr)) / area_slab9 - kon_ab_h * adc_twoactive_slab9_unbound / void_frac * target_slab9_unbound + koff_ab_h * adc_twoactive_slab9_bound
    d/dt(adc_oneactive_slab9_unbound) <- (r_face8 * d_ab_h * (adc_oneactive_slab8_unbound - adc_oneactive_slab9_unbound) / dr - (r_face9 * d_ab_h * (adc_oneactive_slab9_unbound - adc_oneactive_slab10_unbound) / dr)) / area_slab9 - kon_ab_h * adc_oneactive_slab9_unbound / void_frac * target_slab9_unbound + koff_ab_h * adc_oneactive_slab9_bound
    d/dt(adc_noactive_slab9_unbound) <- (r_face8 * d_ab_h * (adc_noactive_slab8_unbound - adc_noactive_slab9_unbound) / dr - (r_face9 * d_ab_h * (adc_noactive_slab9_unbound - adc_noactive_slab10_unbound) / dr)) / area_slab9 - kon_ab_h * adc_noactive_slab9_unbound / void_frac * target_slab9_unbound + koff_ab_h * adc_noactive_slab9_bound
    d/dt(target_slab9_unbound) <- rs - kon_ab_h * (adc_twoactive_slab9_unbound + adc_oneactive_slab9_unbound + adc_noactive_slab9_unbound) / void_frac * target_slab9_unbound + koff_ab_h * (adc_twoactive_slab9_bound + adc_oneactive_slab9_bound + adc_noactive_slab9_bound) - ke_ag_h * target_slab9_unbound
    d/dt(adc_twoactive_slab9_bound) <- kon_ab_h * adc_twoactive_slab9_unbound / void_frac * target_slab9_unbound - koff_ab_h * adc_twoactive_slab9_bound - kint_h * adc_twoactive_slab9_bound
    d/dt(adc_oneactive_slab9_bound) <- kon_ab_h * adc_oneactive_slab9_unbound / void_frac * target_slab9_unbound - koff_ab_h * adc_oneactive_slab9_bound - kint_h * adc_oneactive_slab9_bound
    d/dt(adc_noactive_slab9_bound) <- kon_ab_h * adc_noactive_slab9_unbound / void_frac * target_slab9_unbound - koff_ab_h * adc_noactive_slab9_bound - kint_h * adc_noactive_slab9_bound
    d/dt(adc_internal_twoactive_slab9) <- kint_h * adc_twoactive_slab9_bound - 2 * krel_h * adc_internal_twoactive_slab9 - kdeg_lyso_h * adc_internal_twoactive_slab9
    d/dt(adc_internal_oneactive_slab9) <- kint_h * adc_oneactive_slab9_bound + 2 * krel_h * adc_internal_twoactive_slab9 - krel_h * adc_internal_oneactive_slab9 - kdeg_lyso_h * adc_internal_oneactive_slab9
    d/dt(adc_internal_noactive_slab9) <- kint_h * adc_noactive_slab9_bound + krel_h * adc_internal_oneactive_slab9 - kdeg_lyso_h * adc_internal_noactive_slab9
    d/dt(payload_lyso_slab9) <- 2 * kdeg_lyso_h * adc_internal_twoactive_slab9 + kdeg_lyso_h * adc_internal_oneactive_slab9 + 2 * krel_h * adc_internal_twoactive_slab9 + krel_h * adc_internal_oneactive_slab9 - kin_pl_h * payload_lyso_slab9
    d/dt(payload_ext_slab9) <- (r_face8 * d_pl_h * (payload_ext_slab8 - payload_ext_slab9) / dr - (r_face9 * d_pl_h * (payload_ext_slab9 - payload_ext_slab10) / dr)) / area_slab9 - kin_pl_h * (1 - f_void_pl) / f_void_pl * payload_ext_slab9 + kout_pl_h * payload_int_slab9
    d/dt(payload_int_slab9) <- kin_pl_h * (1 - f_void_pl) / f_void_pl * payload_ext_slab9 - kout_pl_h * payload_int_slab9 - kon_gq * gq_slab9_unbound * payload_int_slab9 + koff_pl_h * payload_slab9_bound + kin_pl_h * payload_lyso_slab9
    d/dt(payload_slab9_bound) <- kon_gq * gq_slab9_unbound * payload_int_slab9 - koff_pl_h * payload_slab9_bound
    d/dt(gq_slab9_unbound) <- ksyn_gq - kdeg_gq_h * gq_slab9_unbound - kon_gq * gq_slab9_unbound * payload_int_slab9 + koff_pl_h * payload_slab9_bound
    target_slab9_unbound(0) <- rbase_target
    gq_slab9_unbound(0) <- rbase_gq
    d/dt(adc_twoactive_slab10_unbound) <- (r_face9 * d_ab_h * (adc_twoactive_slab9_unbound - adc_twoactive_slab10_unbound) / dr - (0)) / area_slab10 - kon_ab_h * adc_twoactive_slab10_unbound / void_frac * target_slab10_unbound + koff_ab_h * adc_twoactive_slab10_bound
    d/dt(adc_oneactive_slab10_unbound) <- (r_face9 * d_ab_h * (adc_oneactive_slab9_unbound - adc_oneactive_slab10_unbound) / dr - (0)) / area_slab10 - kon_ab_h * adc_oneactive_slab10_unbound / void_frac * target_slab10_unbound + koff_ab_h * adc_oneactive_slab10_bound
    d/dt(adc_noactive_slab10_unbound) <- (r_face9 * d_ab_h * (adc_noactive_slab9_unbound - adc_noactive_slab10_unbound) / dr - (0)) / area_slab10 - kon_ab_h * adc_noactive_slab10_unbound / void_frac * target_slab10_unbound + koff_ab_h * adc_noactive_slab10_bound
    d/dt(target_slab10_unbound) <- rs - kon_ab_h * (adc_twoactive_slab10_unbound + adc_oneactive_slab10_unbound + adc_noactive_slab10_unbound) / void_frac * target_slab10_unbound + koff_ab_h * (adc_twoactive_slab10_bound + adc_oneactive_slab10_bound + adc_noactive_slab10_bound) - ke_ag_h * target_slab10_unbound
    d/dt(adc_twoactive_slab10_bound) <- kon_ab_h * adc_twoactive_slab10_unbound / void_frac * target_slab10_unbound - koff_ab_h * adc_twoactive_slab10_bound - kint_h * adc_twoactive_slab10_bound
    d/dt(adc_oneactive_slab10_bound) <- kon_ab_h * adc_oneactive_slab10_unbound / void_frac * target_slab10_unbound - koff_ab_h * adc_oneactive_slab10_bound - kint_h * adc_oneactive_slab10_bound
    d/dt(adc_noactive_slab10_bound) <- kon_ab_h * adc_noactive_slab10_unbound / void_frac * target_slab10_unbound - koff_ab_h * adc_noactive_slab10_bound - kint_h * adc_noactive_slab10_bound
    d/dt(adc_internal_twoactive_slab10) <- kint_h * adc_twoactive_slab10_bound - 2 * krel_h * adc_internal_twoactive_slab10 - kdeg_lyso_h * adc_internal_twoactive_slab10
    d/dt(adc_internal_oneactive_slab10) <- kint_h * adc_oneactive_slab10_bound + 2 * krel_h * adc_internal_twoactive_slab10 - krel_h * adc_internal_oneactive_slab10 - kdeg_lyso_h * adc_internal_oneactive_slab10
    d/dt(adc_internal_noactive_slab10) <- kint_h * adc_noactive_slab10_bound + krel_h * adc_internal_oneactive_slab10 - kdeg_lyso_h * adc_internal_noactive_slab10
    d/dt(payload_lyso_slab10) <- 2 * kdeg_lyso_h * adc_internal_twoactive_slab10 + kdeg_lyso_h * adc_internal_oneactive_slab10 + 2 * krel_h * adc_internal_twoactive_slab10 + krel_h * adc_internal_oneactive_slab10 - kin_pl_h * payload_lyso_slab10
    d/dt(payload_ext_slab10) <- (r_face9 * d_pl_h * (payload_ext_slab9 - payload_ext_slab10) / dr - (0)) / area_slab10 - kin_pl_h * (1 - f_void_pl) / f_void_pl * payload_ext_slab10 + kout_pl_h * payload_int_slab10
    d/dt(payload_int_slab10) <- kin_pl_h * (1 - f_void_pl) / f_void_pl * payload_ext_slab10 - kout_pl_h * payload_int_slab10 - kon_gq * gq_slab10_unbound * payload_int_slab10 + koff_pl_h * payload_slab10_bound + kin_pl_h * payload_lyso_slab10
    d/dt(payload_slab10_bound) <- kon_gq * gq_slab10_unbound * payload_int_slab10 - koff_pl_h * payload_slab10_bound
    d/dt(gq_slab10_unbound) <- ksyn_gq - kdeg_gq_h * gq_slab10_unbound - kon_gq * gq_slab10_unbound * payload_int_slab10 + koff_pl_h * payload_slab10_bound
    target_slab10_unbound(0) <- rbase_target
    gq_slab10_unbound(0) <- rbase_gq

    # ---- Outputs ------------------------------------------------------------
    # Radial averages over the equal-width shells: free Galpha-q/11 as a
    # fraction of baseline (Figure 4B, 'Predicted Galpha-q/11 free'),
    # PMEL17 occupancy by all ADC species as a fraction of [Ag]0, and total
    # intracellular active payload (free + Galpha-q-bound + lysosomal), nM.
    gq_frac_unbound <- (gq_slab1_unbound + gq_slab2_unbound + gq_slab3_unbound + gq_slab4_unbound + gq_slab5_unbound + gq_slab6_unbound + gq_slab7_unbound + gq_slab8_unbound + gq_slab9_unbound + gq_slab10_unbound) / (10 * rbase_gq)
    pmel17_occupancy <- (adc_twoactive_slab1_bound + adc_twoactive_slab2_bound + adc_twoactive_slab3_bound + adc_twoactive_slab4_bound + adc_twoactive_slab5_bound + adc_twoactive_slab6_bound + adc_twoactive_slab7_bound + adc_twoactive_slab8_bound + adc_twoactive_slab9_bound + adc_twoactive_slab10_bound + adc_oneactive_slab1_bound + adc_oneactive_slab2_bound + adc_oneactive_slab3_bound + adc_oneactive_slab4_bound + adc_oneactive_slab5_bound + adc_oneactive_slab6_bound + adc_oneactive_slab7_bound + adc_oneactive_slab8_bound + adc_oneactive_slab9_bound + adc_oneactive_slab10_bound + adc_noactive_slab1_bound + adc_noactive_slab2_bound + adc_noactive_slab3_bound + adc_noactive_slab4_bound + adc_noactive_slab5_bound + adc_noactive_slab6_bound + adc_noactive_slab7_bound + adc_noactive_slab8_bound + adc_noactive_slab9_bound + adc_noactive_slab10_bound) / (10 * rbase_target)
    payload_cell <- (payload_int_slab1 + payload_int_slab2 + payload_int_slab3 + payload_int_slab4 + payload_int_slab5 + payload_int_slab6 + payload_int_slab7 + payload_int_slab8 + payload_int_slab9 + payload_int_slab10 + payload_slab1_bound + payload_slab2_bound + payload_slab3_bound + payload_slab4_bound + payload_slab5_bound + payload_slab6_bound + payload_slab7_bound + payload_slab8_bound + payload_slab9_bound + payload_slab10_bound + payload_lyso_slab1 + payload_lyso_slab2 + payload_lyso_slab3 + payload_lyso_slab4 + payload_lyso_slab5 + payload_lyso_slab6 + payload_lyso_slab7 + payload_lyso_slab8 + payload_lyso_slab9 + payload_lyso_slab10) / 10
  })
}
