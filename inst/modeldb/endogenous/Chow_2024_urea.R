Chow_2024_urea <- function() {
  description <- paste(
    "QSP (method-of-lines discretised PDE). Removal of urea during a hemodialysis",
    "session (Chow 2024): the non-protein-bound benchmark for the same paper's",
    "protein-bound uremic toxin model. A counter-current dialyzer model resolved along",
    "the membrane is connected to a two-compartment body model (intracellular,",
    "extracellular). Urea does not bind albumin, so all of it crosses the membrane, by",
    "diffusion (overall permeance) and by convection with the ultrafiltrate. Urea is",
    "generated at a constant rate in the intracellular compartment, exchanges with the",
    "extracellular compartment down its concentration gradient, and the ultrafiltrate",
    "is taken from the extracellular compartment. Each dialyzer channel is discretised",
    "into 40 cells (the authors used 101; the article records the grid-refinement",
    "check). Deterministic simulator assembled from literature parameters: no",
    "inter-individual and no residual variability.",
    sep = " "
  )
  reference <- paste(
    "Chow CM, Persson M, Qu Z, Dong Z, Jain P, Zhang X, Karnik R.",
    "Effect of Membrane Permeance and System Parameters on the Removal of",
    "Protein-Bound Uremic Toxins in Hemodialysis.",
    "Ann Biomed Eng. 2024;52(4):1006-1024. doi:10.1007/s10439-023-03397-6.",
    "Main-text Equations 1-4, 6-11 and Table 2; Supplementary Material S1 (device",
    "derivation) and S8 (urea compartment model).",
    sep = " "
  )
  vignette <- "Chow_2024_hemodialysis_toxin_removal"

  # The dialyzer channel cells use the registered <tissue>_slab<n> method-of-lines
  # family on the registered circuit_plasma / circuit_dialysate stems.
  paper_specific_compartments <- c(
    "intracellular_urea",
    "extracellular_urea",
    "dialysate_urea"
  )

  units <- list(time = "min", dosing = "umol", concentration = "umol/L")

  covariateData <- list()

  compartmentData <- list(
    circuit_plasma_urea_slab1 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab2 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab3 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab4 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab5 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab6 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab7 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab8 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab9 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab10 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab11 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab12 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab13 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab14 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab15 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab16 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab17 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab18 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab19 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab20 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab21 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab22 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab23 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab24 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab25 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab26 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab27 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab28 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab29 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab30 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab31 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab32 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab33 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab34 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab35 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab36 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab37 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab38 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab39 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_plasma_urea_slab40 = list(analyte = "urea", units = "umol/L", specimen = "plasma", verified = TRUE),
    circuit_dialysate_urea_slab1 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab2 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab3 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab4 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab5 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab6 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab7 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab8 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab9 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab10 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab11 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab12 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab13 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab14 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab15 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab16 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab17 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab18 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab19 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab20 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab21 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab22 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab23 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab24 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab25 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab26 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab27 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab28 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab29 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab30 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab31 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab32 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab33 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab34 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab35 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab36 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab37 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab38 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab39 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    circuit_dialysate_urea_slab40 = list(analyte = "urea", units = "umol/L", specimen = "dialysate", verified = TRUE),
    intracellular_urea = list(analyte = "urea", units = "umol", specimen = "tissue", verified = TRUE),
    extracellular_urea = list(analyte = "urea", units = "umol", specimen = "plasma", verified = TRUE),
    dialysate_urea = list(analyte = "urea (cumulative)", units = "umol", specimen = "dialysate", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = "End-stage kidney disease on maintenance hemodialysis (in-silico reference patient)",
    dose_range = "No drug administered; endogenous urea generation. One 4-h session at blood flow 300 mL/min (plasma 195 mL/min at 35% hematocrit), dialysate 800 mL/min and ultrafiltration 10 mL/min.",
    notes = paste(
      "Not fitted to a patient cohort. Supplement S8 adapts the paper's",
      "protein-bound-toxin compartment model to urea: distribution volumes of 26.7 L",
      "intracellular and 13.3 L extracellular (40 L total body water), an",
      "inter-compartment mass-transfer coefficient of 600 mL/min, generation at",
      "5 mg/min, pre-dialysis urea of 1.5 g/L (urea nitrogen about 68 mg/dL), and no",
      "residual renal clearance. The authors note that the base case reproduces",
      "literature urea reduction ratios of 0.6-0.7 and clearances of 160-200 mL/min."
    )
  )

  paper_specific_parameters <- c("area_filter", "permfilter")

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
    permfilter <- fixed(6e-6); label("Overall urea permeance across the membrane (m/s)") # Supplement S8: P_df,urea = 2 x P_df,IS = 6e-6 m/s, from the urea : indoxyl sulfate diffusivity ratio (1.2e-9 vs about 5e-10 m^2/s), cross-checked against a clinical K_oA of about 750 mL/min for a 1.96 m^2 dialyzer
    sieving <- fixed(1); label("Membrane sieving coefficient of urea (fraction)") # Table 2 S_inf = 1 for the freely filtered solutes; urea is not protein bound

    # --- Body compartments (Supplement S8) ---
    v_intracellular <- fixed(26.7); label("Intracellular urea distribution volume (L)") # Supplement S8: 26.7 L intracellular of 40 L total body water
    v_extracellular <- fixed(13.3); label("Extracellular urea distribution volume at the start of the session (L)") # Supplement S8: 13.3 L extracellular of 40 L total body water, merging the plasma and interstitial compartments of the PBUT model
    q_intracellular_extracellular <- fixed(600); label("Intracellular-to-extracellular urea mass-transfer coefficient (mL/min)") # Supplement S8: k_ic = 600 mL/min
    ksyn_urea <- fixed(5); label("Urea generation rate (mg/min)") # Supplement S8: generation rate adjusted to 5 mg/min
    mw_urea <- fixed(60.06); label("Urea molar mass (g/mol)") # CH4N2O = 60.06 g/mol; reproduces the Supplement S8 statement that 1.5 g/L urea is a urea nitrogen of about 68 mg/dL

    # --- Pre-dialysis concentration (Supplement S8) ---
    rbase_urea <- fixed(1.5); label("Pre-dialysis urea concentration (g/L)") # Supplement S8: initial urea concentration 1.5 g/L, equivalent to a urea nitrogen of 68 mg/dL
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
    kic <- q_intracellular_extracellular / 1000
    gen <- ksyn_urea / mw_urea * 1000
    cbase <- rbase_urea / mw_urea * 1e6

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

    # Supplement S8: the ultrafiltrate is drawn from the extracellular
    # compartment. That is what reproduces the published pair of reduction
    # ratios, for which (1 - MRR) / (1 - RR) = V_ec(4 h) / V_ec(0) = 0.82.
    vec <- v_extracellular - quf * t
    cec <- extracellular_urea / vec
    cic <- intracellular_urea / v_intracellular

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
    flux1 <- circuit_plasma_urea_slab1 - cdfac * circuit_dialysate_urea_slab1
    flux2 <- circuit_plasma_urea_slab2 - cdfac * circuit_dialysate_urea_slab2
    flux3 <- circuit_plasma_urea_slab3 - cdfac * circuit_dialysate_urea_slab3
    flux4 <- circuit_plasma_urea_slab4 - cdfac * circuit_dialysate_urea_slab4
    flux5 <- circuit_plasma_urea_slab5 - cdfac * circuit_dialysate_urea_slab5
    flux6 <- circuit_plasma_urea_slab6 - cdfac * circuit_dialysate_urea_slab6
    flux7 <- circuit_plasma_urea_slab7 - cdfac * circuit_dialysate_urea_slab7
    flux8 <- circuit_plasma_urea_slab8 - cdfac * circuit_dialysate_urea_slab8
    flux9 <- circuit_plasma_urea_slab9 - cdfac * circuit_dialysate_urea_slab9
    flux10 <- circuit_plasma_urea_slab10 - cdfac * circuit_dialysate_urea_slab10
    flux11 <- circuit_plasma_urea_slab11 - cdfac * circuit_dialysate_urea_slab11
    flux12 <- circuit_plasma_urea_slab12 - cdfac * circuit_dialysate_urea_slab12
    flux13 <- circuit_plasma_urea_slab13 - cdfac * circuit_dialysate_urea_slab13
    flux14 <- circuit_plasma_urea_slab14 - cdfac * circuit_dialysate_urea_slab14
    flux15 <- circuit_plasma_urea_slab15 - cdfac * circuit_dialysate_urea_slab15
    flux16 <- circuit_plasma_urea_slab16 - cdfac * circuit_dialysate_urea_slab16
    flux17 <- circuit_plasma_urea_slab17 - cdfac * circuit_dialysate_urea_slab17
    flux18 <- circuit_plasma_urea_slab18 - cdfac * circuit_dialysate_urea_slab18
    flux19 <- circuit_plasma_urea_slab19 - cdfac * circuit_dialysate_urea_slab19
    flux20 <- circuit_plasma_urea_slab20 - cdfac * circuit_dialysate_urea_slab20
    flux21 <- circuit_plasma_urea_slab21 - cdfac * circuit_dialysate_urea_slab21
    flux22 <- circuit_plasma_urea_slab22 - cdfac * circuit_dialysate_urea_slab22
    flux23 <- circuit_plasma_urea_slab23 - cdfac * circuit_dialysate_urea_slab23
    flux24 <- circuit_plasma_urea_slab24 - cdfac * circuit_dialysate_urea_slab24
    flux25 <- circuit_plasma_urea_slab25 - cdfac * circuit_dialysate_urea_slab25
    flux26 <- circuit_plasma_urea_slab26 - cdfac * circuit_dialysate_urea_slab26
    flux27 <- circuit_plasma_urea_slab27 - cdfac * circuit_dialysate_urea_slab27
    flux28 <- circuit_plasma_urea_slab28 - cdfac * circuit_dialysate_urea_slab28
    flux29 <- circuit_plasma_urea_slab29 - cdfac * circuit_dialysate_urea_slab29
    flux30 <- circuit_plasma_urea_slab30 - cdfac * circuit_dialysate_urea_slab30
    flux31 <- circuit_plasma_urea_slab31 - cdfac * circuit_dialysate_urea_slab31
    flux32 <- circuit_plasma_urea_slab32 - cdfac * circuit_dialysate_urea_slab32
    flux33 <- circuit_plasma_urea_slab33 - cdfac * circuit_dialysate_urea_slab33
    flux34 <- circuit_plasma_urea_slab34 - cdfac * circuit_dialysate_urea_slab34
    flux35 <- circuit_plasma_urea_slab35 - cdfac * circuit_dialysate_urea_slab35
    flux36 <- circuit_plasma_urea_slab36 - cdfac * circuit_dialysate_urea_slab36
    flux37 <- circuit_plasma_urea_slab37 - cdfac * circuit_dialysate_urea_slab37
    flux38 <- circuit_plasma_urea_slab38 - cdfac * circuit_dialysate_urea_slab38
    flux39 <- circuit_plasma_urea_slab39 - cdfac * circuit_dialysate_urea_slab39
    flux40 <- circuit_plasma_urea_slab40 - cdfac * circuit_dialysate_urea_slab40

    # Plasma channel, Equation 28 without the reaction term; cell 1 draws its
    # inlet from the extracellular compartment.
    d/dt(circuit_plasma_urea_slab1) <- qpf0 * cec - qpf1 * circuit_plasma_urea_slab1 - mtp * flux1
    d/dt(circuit_plasma_urea_slab2) <- qpf1 * circuit_plasma_urea_slab1 - qpf2 * circuit_plasma_urea_slab2 - mtp * flux2
    d/dt(circuit_plasma_urea_slab3) <- qpf2 * circuit_plasma_urea_slab2 - qpf3 * circuit_plasma_urea_slab3 - mtp * flux3
    d/dt(circuit_plasma_urea_slab4) <- qpf3 * circuit_plasma_urea_slab3 - qpf4 * circuit_plasma_urea_slab4 - mtp * flux4
    d/dt(circuit_plasma_urea_slab5) <- qpf4 * circuit_plasma_urea_slab4 - qpf5 * circuit_plasma_urea_slab5 - mtp * flux5
    d/dt(circuit_plasma_urea_slab6) <- qpf5 * circuit_plasma_urea_slab5 - qpf6 * circuit_plasma_urea_slab6 - mtp * flux6
    d/dt(circuit_plasma_urea_slab7) <- qpf6 * circuit_plasma_urea_slab6 - qpf7 * circuit_plasma_urea_slab7 - mtp * flux7
    d/dt(circuit_plasma_urea_slab8) <- qpf7 * circuit_plasma_urea_slab7 - qpf8 * circuit_plasma_urea_slab8 - mtp * flux8
    d/dt(circuit_plasma_urea_slab9) <- qpf8 * circuit_plasma_urea_slab8 - qpf9 * circuit_plasma_urea_slab9 - mtp * flux9
    d/dt(circuit_plasma_urea_slab10) <- qpf9 * circuit_plasma_urea_slab9 - qpf10 * circuit_plasma_urea_slab10 - mtp * flux10
    d/dt(circuit_plasma_urea_slab11) <- qpf10 * circuit_plasma_urea_slab10 - qpf11 * circuit_plasma_urea_slab11 - mtp * flux11
    d/dt(circuit_plasma_urea_slab12) <- qpf11 * circuit_plasma_urea_slab11 - qpf12 * circuit_plasma_urea_slab12 - mtp * flux12
    d/dt(circuit_plasma_urea_slab13) <- qpf12 * circuit_plasma_urea_slab12 - qpf13 * circuit_plasma_urea_slab13 - mtp * flux13
    d/dt(circuit_plasma_urea_slab14) <- qpf13 * circuit_plasma_urea_slab13 - qpf14 * circuit_plasma_urea_slab14 - mtp * flux14
    d/dt(circuit_plasma_urea_slab15) <- qpf14 * circuit_plasma_urea_slab14 - qpf15 * circuit_plasma_urea_slab15 - mtp * flux15
    d/dt(circuit_plasma_urea_slab16) <- qpf15 * circuit_plasma_urea_slab15 - qpf16 * circuit_plasma_urea_slab16 - mtp * flux16
    d/dt(circuit_plasma_urea_slab17) <- qpf16 * circuit_plasma_urea_slab16 - qpf17 * circuit_plasma_urea_slab17 - mtp * flux17
    d/dt(circuit_plasma_urea_slab18) <- qpf17 * circuit_plasma_urea_slab17 - qpf18 * circuit_plasma_urea_slab18 - mtp * flux18
    d/dt(circuit_plasma_urea_slab19) <- qpf18 * circuit_plasma_urea_slab18 - qpf19 * circuit_plasma_urea_slab19 - mtp * flux19
    d/dt(circuit_plasma_urea_slab20) <- qpf19 * circuit_plasma_urea_slab19 - qpf20 * circuit_plasma_urea_slab20 - mtp * flux20
    d/dt(circuit_plasma_urea_slab21) <- qpf20 * circuit_plasma_urea_slab20 - qpf21 * circuit_plasma_urea_slab21 - mtp * flux21
    d/dt(circuit_plasma_urea_slab22) <- qpf21 * circuit_plasma_urea_slab21 - qpf22 * circuit_plasma_urea_slab22 - mtp * flux22
    d/dt(circuit_plasma_urea_slab23) <- qpf22 * circuit_plasma_urea_slab22 - qpf23 * circuit_plasma_urea_slab23 - mtp * flux23
    d/dt(circuit_plasma_urea_slab24) <- qpf23 * circuit_plasma_urea_slab23 - qpf24 * circuit_plasma_urea_slab24 - mtp * flux24
    d/dt(circuit_plasma_urea_slab25) <- qpf24 * circuit_plasma_urea_slab24 - qpf25 * circuit_plasma_urea_slab25 - mtp * flux25
    d/dt(circuit_plasma_urea_slab26) <- qpf25 * circuit_plasma_urea_slab25 - qpf26 * circuit_plasma_urea_slab26 - mtp * flux26
    d/dt(circuit_plasma_urea_slab27) <- qpf26 * circuit_plasma_urea_slab26 - qpf27 * circuit_plasma_urea_slab27 - mtp * flux27
    d/dt(circuit_plasma_urea_slab28) <- qpf27 * circuit_plasma_urea_slab27 - qpf28 * circuit_plasma_urea_slab28 - mtp * flux28
    d/dt(circuit_plasma_urea_slab29) <- qpf28 * circuit_plasma_urea_slab28 - qpf29 * circuit_plasma_urea_slab29 - mtp * flux29
    d/dt(circuit_plasma_urea_slab30) <- qpf29 * circuit_plasma_urea_slab29 - qpf30 * circuit_plasma_urea_slab30 - mtp * flux30
    d/dt(circuit_plasma_urea_slab31) <- qpf30 * circuit_plasma_urea_slab30 - qpf31 * circuit_plasma_urea_slab31 - mtp * flux31
    d/dt(circuit_plasma_urea_slab32) <- qpf31 * circuit_plasma_urea_slab31 - qpf32 * circuit_plasma_urea_slab32 - mtp * flux32
    d/dt(circuit_plasma_urea_slab33) <- qpf32 * circuit_plasma_urea_slab32 - qpf33 * circuit_plasma_urea_slab33 - mtp * flux33
    d/dt(circuit_plasma_urea_slab34) <- qpf33 * circuit_plasma_urea_slab33 - qpf34 * circuit_plasma_urea_slab34 - mtp * flux34
    d/dt(circuit_plasma_urea_slab35) <- qpf34 * circuit_plasma_urea_slab34 - qpf35 * circuit_plasma_urea_slab35 - mtp * flux35
    d/dt(circuit_plasma_urea_slab36) <- qpf35 * circuit_plasma_urea_slab35 - qpf36 * circuit_plasma_urea_slab36 - mtp * flux36
    d/dt(circuit_plasma_urea_slab37) <- qpf36 * circuit_plasma_urea_slab36 - qpf37 * circuit_plasma_urea_slab37 - mtp * flux37
    d/dt(circuit_plasma_urea_slab38) <- qpf37 * circuit_plasma_urea_slab37 - qpf38 * circuit_plasma_urea_slab38 - mtp * flux38
    d/dt(circuit_plasma_urea_slab39) <- qpf38 * circuit_plasma_urea_slab38 - qpf39 * circuit_plasma_urea_slab39 - mtp * flux39
    d/dt(circuit_plasma_urea_slab40) <- qpf39 * circuit_plasma_urea_slab39 - qpf40 * circuit_plasma_urea_slab40 - mtp * flux40

    # Dialysate channel, Equation 29; the inlet at cell 40 is urea-free.
    d/dt(circuit_dialysate_urea_slab1) <- qdf1 * circuit_dialysate_urea_slab2 - qdf0 * circuit_dialysate_urea_slab1 + mtd * flux1
    d/dt(circuit_dialysate_urea_slab2) <- qdf2 * circuit_dialysate_urea_slab3 - qdf1 * circuit_dialysate_urea_slab2 + mtd * flux2
    d/dt(circuit_dialysate_urea_slab3) <- qdf3 * circuit_dialysate_urea_slab4 - qdf2 * circuit_dialysate_urea_slab3 + mtd * flux3
    d/dt(circuit_dialysate_urea_slab4) <- qdf4 * circuit_dialysate_urea_slab5 - qdf3 * circuit_dialysate_urea_slab4 + mtd * flux4
    d/dt(circuit_dialysate_urea_slab5) <- qdf5 * circuit_dialysate_urea_slab6 - qdf4 * circuit_dialysate_urea_slab5 + mtd * flux5
    d/dt(circuit_dialysate_urea_slab6) <- qdf6 * circuit_dialysate_urea_slab7 - qdf5 * circuit_dialysate_urea_slab6 + mtd * flux6
    d/dt(circuit_dialysate_urea_slab7) <- qdf7 * circuit_dialysate_urea_slab8 - qdf6 * circuit_dialysate_urea_slab7 + mtd * flux7
    d/dt(circuit_dialysate_urea_slab8) <- qdf8 * circuit_dialysate_urea_slab9 - qdf7 * circuit_dialysate_urea_slab8 + mtd * flux8
    d/dt(circuit_dialysate_urea_slab9) <- qdf9 * circuit_dialysate_urea_slab10 - qdf8 * circuit_dialysate_urea_slab9 + mtd * flux9
    d/dt(circuit_dialysate_urea_slab10) <- qdf10 * circuit_dialysate_urea_slab11 - qdf9 * circuit_dialysate_urea_slab10 + mtd * flux10
    d/dt(circuit_dialysate_urea_slab11) <- qdf11 * circuit_dialysate_urea_slab12 - qdf10 * circuit_dialysate_urea_slab11 + mtd * flux11
    d/dt(circuit_dialysate_urea_slab12) <- qdf12 * circuit_dialysate_urea_slab13 - qdf11 * circuit_dialysate_urea_slab12 + mtd * flux12
    d/dt(circuit_dialysate_urea_slab13) <- qdf13 * circuit_dialysate_urea_slab14 - qdf12 * circuit_dialysate_urea_slab13 + mtd * flux13
    d/dt(circuit_dialysate_urea_slab14) <- qdf14 * circuit_dialysate_urea_slab15 - qdf13 * circuit_dialysate_urea_slab14 + mtd * flux14
    d/dt(circuit_dialysate_urea_slab15) <- qdf15 * circuit_dialysate_urea_slab16 - qdf14 * circuit_dialysate_urea_slab15 + mtd * flux15
    d/dt(circuit_dialysate_urea_slab16) <- qdf16 * circuit_dialysate_urea_slab17 - qdf15 * circuit_dialysate_urea_slab16 + mtd * flux16
    d/dt(circuit_dialysate_urea_slab17) <- qdf17 * circuit_dialysate_urea_slab18 - qdf16 * circuit_dialysate_urea_slab17 + mtd * flux17
    d/dt(circuit_dialysate_urea_slab18) <- qdf18 * circuit_dialysate_urea_slab19 - qdf17 * circuit_dialysate_urea_slab18 + mtd * flux18
    d/dt(circuit_dialysate_urea_slab19) <- qdf19 * circuit_dialysate_urea_slab20 - qdf18 * circuit_dialysate_urea_slab19 + mtd * flux19
    d/dt(circuit_dialysate_urea_slab20) <- qdf20 * circuit_dialysate_urea_slab21 - qdf19 * circuit_dialysate_urea_slab20 + mtd * flux20
    d/dt(circuit_dialysate_urea_slab21) <- qdf21 * circuit_dialysate_urea_slab22 - qdf20 * circuit_dialysate_urea_slab21 + mtd * flux21
    d/dt(circuit_dialysate_urea_slab22) <- qdf22 * circuit_dialysate_urea_slab23 - qdf21 * circuit_dialysate_urea_slab22 + mtd * flux22
    d/dt(circuit_dialysate_urea_slab23) <- qdf23 * circuit_dialysate_urea_slab24 - qdf22 * circuit_dialysate_urea_slab23 + mtd * flux23
    d/dt(circuit_dialysate_urea_slab24) <- qdf24 * circuit_dialysate_urea_slab25 - qdf23 * circuit_dialysate_urea_slab24 + mtd * flux24
    d/dt(circuit_dialysate_urea_slab25) <- qdf25 * circuit_dialysate_urea_slab26 - qdf24 * circuit_dialysate_urea_slab25 + mtd * flux25
    d/dt(circuit_dialysate_urea_slab26) <- qdf26 * circuit_dialysate_urea_slab27 - qdf25 * circuit_dialysate_urea_slab26 + mtd * flux26
    d/dt(circuit_dialysate_urea_slab27) <- qdf27 * circuit_dialysate_urea_slab28 - qdf26 * circuit_dialysate_urea_slab27 + mtd * flux27
    d/dt(circuit_dialysate_urea_slab28) <- qdf28 * circuit_dialysate_urea_slab29 - qdf27 * circuit_dialysate_urea_slab28 + mtd * flux28
    d/dt(circuit_dialysate_urea_slab29) <- qdf29 * circuit_dialysate_urea_slab30 - qdf28 * circuit_dialysate_urea_slab29 + mtd * flux29
    d/dt(circuit_dialysate_urea_slab30) <- qdf30 * circuit_dialysate_urea_slab31 - qdf29 * circuit_dialysate_urea_slab30 + mtd * flux30
    d/dt(circuit_dialysate_urea_slab31) <- qdf31 * circuit_dialysate_urea_slab32 - qdf30 * circuit_dialysate_urea_slab31 + mtd * flux31
    d/dt(circuit_dialysate_urea_slab32) <- qdf32 * circuit_dialysate_urea_slab33 - qdf31 * circuit_dialysate_urea_slab32 + mtd * flux32
    d/dt(circuit_dialysate_urea_slab33) <- qdf33 * circuit_dialysate_urea_slab34 - qdf32 * circuit_dialysate_urea_slab33 + mtd * flux33
    d/dt(circuit_dialysate_urea_slab34) <- qdf34 * circuit_dialysate_urea_slab35 - qdf33 * circuit_dialysate_urea_slab34 + mtd * flux34
    d/dt(circuit_dialysate_urea_slab35) <- qdf35 * circuit_dialysate_urea_slab36 - qdf34 * circuit_dialysate_urea_slab35 + mtd * flux35
    d/dt(circuit_dialysate_urea_slab36) <- qdf36 * circuit_dialysate_urea_slab37 - qdf35 * circuit_dialysate_urea_slab36 + mtd * flux36
    d/dt(circuit_dialysate_urea_slab37) <- qdf37 * circuit_dialysate_urea_slab38 - qdf36 * circuit_dialysate_urea_slab37 + mtd * flux37
    d/dt(circuit_dialysate_urea_slab38) <- qdf38 * circuit_dialysate_urea_slab39 - qdf37 * circuit_dialysate_urea_slab38 + mtd * flux38
    d/dt(circuit_dialysate_urea_slab39) <- qdf39 * circuit_dialysate_urea_slab40 - qdf38 * circuit_dialysate_urea_slab39 + mtd * flux39
    d/dt(circuit_dialysate_urea_slab40) <- qdf40 * 0 - qdf39 * circuit_dialysate_urea_slab40 + mtd * flux40

    # Body compartments (Supplement S8), in mass form (states are umol).
    d/dt(intracellular_urea) <- gen - kic * (cic - cec)
    d/dt(extracellular_urea) <- kic * (cic - cec) - qp * cec + (qp - quf) * circuit_plasma_urea_slab40
    d/dt(dialysate_urea) <- qp * cec - (qp - quf) * circuit_plasma_urea_slab40

    # Reported quantities.
    Cplasma_urea <- cec
    mass_body_urea <- intracellular_urea + extracellular_urea
    # Device removal ratio, Equation 9.
    drr_urea <- 1 - (qp - quf) / qp * circuit_plasma_urea_slab40 / cec

    # Supplement S8: urea starts at the same concentration everywhere.
    circuit_plasma_urea_slab1(0) <- cbase
    circuit_plasma_urea_slab2(0) <- cbase
    circuit_plasma_urea_slab3(0) <- cbase
    circuit_plasma_urea_slab4(0) <- cbase
    circuit_plasma_urea_slab5(0) <- cbase
    circuit_plasma_urea_slab6(0) <- cbase
    circuit_plasma_urea_slab7(0) <- cbase
    circuit_plasma_urea_slab8(0) <- cbase
    circuit_plasma_urea_slab9(0) <- cbase
    circuit_plasma_urea_slab10(0) <- cbase
    circuit_plasma_urea_slab11(0) <- cbase
    circuit_plasma_urea_slab12(0) <- cbase
    circuit_plasma_urea_slab13(0) <- cbase
    circuit_plasma_urea_slab14(0) <- cbase
    circuit_plasma_urea_slab15(0) <- cbase
    circuit_plasma_urea_slab16(0) <- cbase
    circuit_plasma_urea_slab17(0) <- cbase
    circuit_plasma_urea_slab18(0) <- cbase
    circuit_plasma_urea_slab19(0) <- cbase
    circuit_plasma_urea_slab20(0) <- cbase
    circuit_plasma_urea_slab21(0) <- cbase
    circuit_plasma_urea_slab22(0) <- cbase
    circuit_plasma_urea_slab23(0) <- cbase
    circuit_plasma_urea_slab24(0) <- cbase
    circuit_plasma_urea_slab25(0) <- cbase
    circuit_plasma_urea_slab26(0) <- cbase
    circuit_plasma_urea_slab27(0) <- cbase
    circuit_plasma_urea_slab28(0) <- cbase
    circuit_plasma_urea_slab29(0) <- cbase
    circuit_plasma_urea_slab30(0) <- cbase
    circuit_plasma_urea_slab31(0) <- cbase
    circuit_plasma_urea_slab32(0) <- cbase
    circuit_plasma_urea_slab33(0) <- cbase
    circuit_plasma_urea_slab34(0) <- cbase
    circuit_plasma_urea_slab35(0) <- cbase
    circuit_plasma_urea_slab36(0) <- cbase
    circuit_plasma_urea_slab37(0) <- cbase
    circuit_plasma_urea_slab38(0) <- cbase
    circuit_plasma_urea_slab39(0) <- cbase
    circuit_plasma_urea_slab40(0) <- cbase
    intracellular_urea(0) <- cbase * v_intracellular
    extracellular_urea(0) <- cbase * v_extracellular
  })
}
