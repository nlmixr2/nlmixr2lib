Takita_2020_enterocyteTurnover_qsp <- function() {
  description <- paste(
    "QSP. Nested enzyme-within-enterocyte turnover model for pharmacodynamics",
    "(NEWE-PD) of a hypothetical orally administered enterocyte-targeting drug.",
    "Oral depot -> gut lumen (first-order gastric emptying in, first-order",
    "small-intestinal transit out to faeces) -> a population of 100 enterocytes",
    "with bidirectional passive permeation at the apical (lumen) and basolateral",
    "(lamina propria) membranes -> lamina propria -> liver (hepatic clearance) ->",
    "central compartment, with villous, portal-vein and hepatic-artery blood",
    "flows. Inside every enterocyte the drug binds its target by one-step",
    "kon/koff kinetics and target and drug-target complex share one first-order",
    "degradation rate with zero-order target synthesis, so free target equals",
    "the baseline target minus the complex. Enterocyte turnover re-initialises",
    "each cell (drug and complex to zero, free target to baseline) once per",
    "enterocyte lifespan, with the 100 cells' turnover clocks uniformly staggered",
    "at time zero. rxode2 has no state-triggered events, so the reinitialisation",
    "is supplied by the event table: build it with",
    "Takita_2020_enterocyteTurnover_qsp_events(), which emits the evid = 5",
    "reset records for a chosen enterocyte lifespan (omitting them simulates",
    "the model without enterocyte turnover). The output is the whole-gut target",
    "occupancy. Theoretical simulation model: no data were fitted, there is no",
    "inter-individual variability and no residual error. The defaults are the",
    "Figure 1 scenario (kon 100 /nM/h, koff 0.1 /h, target half-life 300 h,",
    "single-membrane permeability 0.1 cm/h, 20 umol oral dose).",
    sep = " "
  )
  reference <- paste(
    "Takita H, Darwich AS, Ahmad A, Rostami-Hodjegan A. Application of the",
    "Nested Enzyme-Within-Enterocyte (NEWE) Turnover Model for Predicting the",
    "Time Course of Pharmacodynamic Effects. CPT Pharmacometrics Syst Pharmacol.",
    "2020;9(11):617-627. doi:10.1002/psp4.12557. The units of kon and koff",
    "follow the correction added to the article on 4 November 2020 (/nM/h and",
    "/h). Structure and fixed constants follow the authors' MATLAB model code",
    "(Supplementary Material, NEWE_ODE.m and NEWE_run.m).",
    sep = " "
  )
  vignette <- "Takita_2020_enterocyteTurnover_qsp"

  units <- list(
    time = "h",
    dosing = "umol",
    concentration = "umol/L",
    amount = "umol per whole gut (enterocyte totals) or umol per enterocyte (per-cell states)",
    occupancy = "percent"
  )
  dosing <- "depot"

  covariateData <- list()

  population <- list(
    species = "human (in silico, theoretical simulation)",
    n_subjects = NA_integer_,
    disease_state = paste(
      "Hypothetical enterocyte-targeting oral drug; populations defined only by",
      "enterocyte lifespan: geometric mean 3.48 days (5th-95th percentile",
      "1.69-7.17 days) from a meta-analysis of healthy subjects and patients",
      "with gastrointestinal disease, and 0.25 days for untreated coeliac disease.",
      sep = " "
    ),
    dose_range = paste(
      "20 umol single oral dose (2,000-fold the 0.01 umol whole-gut target",
      "amount; 10 mg at a molecular weight of 500 Da), and repeated 20 umol",
      "doses for the 2-week dosage-interval simulations.",
      sep = " "
    ),
    notes = paste(
      "No clinical data were fitted. Physiological constants come from",
      "Supplementary Tables S1-S2 and the authors' MATLAB code; the kinetic",
      "parameter ranges explored (kon 1e-2 to 1e3 /nM/h, koff 1e-2 to 1e5 /h,",
      "target half-life 12, 60 and 300 h, single-membrane permeability 0.001",
      "and 0.1 cm/h) come from the literature collation summarised in Table 1.",
      sep = " "
    )
  )

  # Per-enterocyte states of the 100-cell enterocyte population (drug amount
  # and drug-target complex amount in cell i), the lamina propria, and the
  # cumulative hepatic-elimination sink. Paper-specific; the cell index is a
  # member of the Lagrangian cell population, not a spatial or transit stage.
  paper_specific_compartment_pattern <- "^(enterocyte|complex)_cell[0-9]+$"
  paper_specific_compartments <- c("lamina_propria", "a_liver_eliminated")
  paper_specific_parameters <- c("s_apical", "s_basal", "perm_enterocyte_membrane")

  # The 100 per-cell entries of each enterocyte state are identical apart from
  # the cell index carried in the state name.
  compartmentData <- c(
    list(
      depot = list(
        analyte = "drug, oral dose not yet emptied from the stomach",
        units = "umol",
        specimen = "administration site",
        verified = TRUE
      ),
      gut_lumen = list(
        analyte = "drug in the intestinal lumen",
        units = "umol",
        specimen = "not applicable",
        verified = TRUE
      )
    ),
    stats::setNames(
      rep(
        list(list(
          analyte = "free drug in one enterocyte",
          units = "umol",
          specimen = "tissue",
          verified = TRUE
        )),
        100L
      ),
      paste0("enterocyte_cell", 1:100)
    ),
    stats::setNames(
      rep(
        list(list(
          analyte = "drug-target complex in one enterocyte",
          units = "umol",
          specimen = "tissue",
          verified = TRUE
        )),
        100L
      ),
      paste0("complex_cell", 1:100)
    ),
    list(
      lamina_propria = list(
        analyte = "drug in the lamina propria",
        units = "umol",
        specimen = "tissue",
        verified = TRUE
      ),
      liver = list(
        analyte = "drug in the liver",
        units = "umol",
        specimen = "tissue",
        verified = TRUE
      ),
      central = list(
        analyte = "drug in the central compartment",
        units = "umol",
        specimen = "plasma",
        verified = TRUE
      ),
      a_feces = list(
        analyte = "cumulative drug excreted in faeces",
        units = "umol",
        specimen = "faeces",
        verified = TRUE
      ),
      a_liver_eliminated = list(
        analyte = "cumulative drug cleared by the liver",
        units = "umol",
        specimen = "not applicable",
        verified = TRUE
      )
    )
  )

  ini({
    kin_lumen <- fixed(4); label("Gastric emptying rate constant, depot to gut lumen (1/h)") # Table S1 k_in,lumen = 4 /h; NEWE_run.m psa(3) = 4
    kout_lumen <- fixed(0.21); label("Small-intestinal transit rate constant, gut lumen to faeces (1/h)") # Table S1 k_out,lumen = 0.21 /h; NEWE_run.m psa(4) = 0.21

    perm_enterocyte_membrane <- fixed(0.1); label("Passive permeability of a single enterocyte membrane (cm/h)") # Table S1 P_single = 0.001 or 0.1 cm/h; NEWE_run.m psa(6) = 0.1; Fig 1 caption 0.1 cm/h
    kon <- fixed(100); label("Drug-target association rate constant (1/nM/h)") # Fig 1 caption k_on = 10^2 /nM/h; NEWE_run.m psa(7) = 100000 L/umol/h
    koff <- fixed(0.1); label("Drug-target dissociation rate constant (1/h)") # Fig 1 caption k_off = 10^-1 /h; NEWE_run.m psa(8) = 0.1
    thalf_target <- fixed(300); label("Half-life of target protein and drug-target complex (h)") # Fig 1 caption 300 hours; NEWE_run.m psa(10) = 300
    bl_target <- fixed(1e-4); label("Baseline target amount per enterocyte (umol)") # Table S1 T0 = 0.0001 per enterocyte; NEWE_run.m psa(9) = 0.0001 umol/enterocyte

    v_lumen <- fixed(6.250408788); label("Volume of the intestinal lumen (L)") # NEWE_ODE.m V_lumen = 6250.408788/1000 L; Table S1 6.3 L; Table S2 sum 6.25 L
    s_apical <- fixed(982877.6223); label("Apical membrane surface area of the intestine (cm^2)") # NEWE_ODE.m S_apical = 982877.6223 cm2; Table S1 9.8e5 cm2
    s_basal <- fixed(72163.74334); label("Basolateral membrane surface area of the intestine (cm^2)") # NEWE_ODE.m S_basal = 72163.74334 cm2; Table S1 7.2e4 cm2
    v_ent_total <- fixed(0.233118743); label("Total enterocyte volume, duodenum to ascending colon (L)") # NEWE_ODE.m v_ent = 0.233118743/n_cells; Table S2 sum 0.23 L; Table S1 per-cell 0.0023 L
    v_propria <- fixed(0.564698713); label("Volume of the lamina propria (L)") # NEWE_ODE.m v_propria = 0.564698713 L; Table S1 0.56 L

    q_villi <- fixed(18); label("Blood flow to the lamina propria (villi) (L/h)") # Table S1 Q_villi = 18 L/h; NEWE_ODE.m q_villi = 18
    q_portal_vein <- fixed(68); label("Portal-vein blood flow (L/h)") # Table S1 Q_pv = 68 L/h; NEWE_ODE.m q_pv = 68
    q_hepatic_artery <- fixed(22); label("Hepatic-artery blood flow (L/h)") # Table S1 Q_HA = 22 L/h; NEWE_ODE.m q_ha = 22
    v_liver <- fixed(1.5); label("Liver volume (L)") # Table S1 V_liver = 1.5 L; NEWE_ODE.m v_liver = 1.5
    cl_hepatic <- fixed(45); label("Hepatic clearance (L/h)") # Table S1 CL_h = 45 L/h; NEWE_ODE.m CLh = 45
    v_central <- fixed(100); label("Volume of the central compartment (L)") # Table S1 V_central = 100 L; NEWE_ODE.m v_ss = 100
  })
  model({
    # Number of enterocytes represented (Table S1 n_cells = 100, 'arbitrary';
    # NEWE_run.m psa(1)). Fixed by the number of per-cell states below, so it
    # is a structural constant rather than a parameter.
    n_cells <- 100

    v_ent <- v_ent_total / n_cells # NEWE_ODE.m: volume of each enterocyte (L)
    # Membrane permeability clearances per enterocyte (Eqs. 5-6; NEWE_ODE.m):
    # cm/h * cm^2 = mL/h, /1000 -> L/h, shared equally by the n_cells cells.
    cl_p1 <- perm_enterocyte_membrane * s_apical / 1000 / n_cells # apical influx
    cl_p2 <- perm_enterocyte_membrane * s_apical / 1000 / n_cells # apical efflux
    cl_p3 <- perm_enterocyte_membrane * s_basal / 1000 / n_cells # basolateral efflux
    cl_p4 <- perm_enterocyte_membrane * s_basal / 1000 / n_cells # basolateral influx
    kdeg_target <- log(2) / thalf_target # NEWE_ODE.m kdeg_target = log(2)/psa(10)
    # kon is per nM; the states are in umol and volumes in L (umol/L = 1000 nM)
    kon_um <- kon * 1000

    d/dt(depot) <- -kin_lumen * depot # Eq. S1

    c_lumen <- gut_lumen / v_lumen
    c_propria <- lamina_propria / v_propria
    c_liver <- liver / v_liver
    c_central <- central / v_central

    # Per-enterocyte drug amount (Eq. 7) and drug-target complex (Eq. 4), in
    # umol per cell. Target and complex share kdeg_target and every cell starts
    # (and is reinitialised) at free target = bl_target with no complex, so
    # target + complex = bl_target at all times and the free target of Eq. 3
    # is bl_target - complex_cell<i> exactly.
    d/dt(enterocyte_cell1) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell1 / v_ent - kon_um * enterocyte_cell1 / v_ent * (bl_target - complex_cell1) + koff * complex_cell1
    d/dt(enterocyte_cell2) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell2 / v_ent - kon_um * enterocyte_cell2 / v_ent * (bl_target - complex_cell2) + koff * complex_cell2
    d/dt(enterocyte_cell3) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell3 / v_ent - kon_um * enterocyte_cell3 / v_ent * (bl_target - complex_cell3) + koff * complex_cell3
    d/dt(enterocyte_cell4) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell4 / v_ent - kon_um * enterocyte_cell4 / v_ent * (bl_target - complex_cell4) + koff * complex_cell4
    d/dt(enterocyte_cell5) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell5 / v_ent - kon_um * enterocyte_cell5 / v_ent * (bl_target - complex_cell5) + koff * complex_cell5
    d/dt(enterocyte_cell6) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell6 / v_ent - kon_um * enterocyte_cell6 / v_ent * (bl_target - complex_cell6) + koff * complex_cell6
    d/dt(enterocyte_cell7) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell7 / v_ent - kon_um * enterocyte_cell7 / v_ent * (bl_target - complex_cell7) + koff * complex_cell7
    d/dt(enterocyte_cell8) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell8 / v_ent - kon_um * enterocyte_cell8 / v_ent * (bl_target - complex_cell8) + koff * complex_cell8
    d/dt(enterocyte_cell9) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell9 / v_ent - kon_um * enterocyte_cell9 / v_ent * (bl_target - complex_cell9) + koff * complex_cell9
    d/dt(enterocyte_cell10) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell10 / v_ent - kon_um * enterocyte_cell10 / v_ent * (bl_target - complex_cell10) + koff * complex_cell10
    d/dt(enterocyte_cell11) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell11 / v_ent - kon_um * enterocyte_cell11 / v_ent * (bl_target - complex_cell11) + koff * complex_cell11
    d/dt(enterocyte_cell12) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell12 / v_ent - kon_um * enterocyte_cell12 / v_ent * (bl_target - complex_cell12) + koff * complex_cell12
    d/dt(enterocyte_cell13) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell13 / v_ent - kon_um * enterocyte_cell13 / v_ent * (bl_target - complex_cell13) + koff * complex_cell13
    d/dt(enterocyte_cell14) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell14 / v_ent - kon_um * enterocyte_cell14 / v_ent * (bl_target - complex_cell14) + koff * complex_cell14
    d/dt(enterocyte_cell15) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell15 / v_ent - kon_um * enterocyte_cell15 / v_ent * (bl_target - complex_cell15) + koff * complex_cell15
    d/dt(enterocyte_cell16) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell16 / v_ent - kon_um * enterocyte_cell16 / v_ent * (bl_target - complex_cell16) + koff * complex_cell16
    d/dt(enterocyte_cell17) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell17 / v_ent - kon_um * enterocyte_cell17 / v_ent * (bl_target - complex_cell17) + koff * complex_cell17
    d/dt(enterocyte_cell18) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell18 / v_ent - kon_um * enterocyte_cell18 / v_ent * (bl_target - complex_cell18) + koff * complex_cell18
    d/dt(enterocyte_cell19) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell19 / v_ent - kon_um * enterocyte_cell19 / v_ent * (bl_target - complex_cell19) + koff * complex_cell19
    d/dt(enterocyte_cell20) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell20 / v_ent - kon_um * enterocyte_cell20 / v_ent * (bl_target - complex_cell20) + koff * complex_cell20
    d/dt(enterocyte_cell21) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell21 / v_ent - kon_um * enterocyte_cell21 / v_ent * (bl_target - complex_cell21) + koff * complex_cell21
    d/dt(enterocyte_cell22) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell22 / v_ent - kon_um * enterocyte_cell22 / v_ent * (bl_target - complex_cell22) + koff * complex_cell22
    d/dt(enterocyte_cell23) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell23 / v_ent - kon_um * enterocyte_cell23 / v_ent * (bl_target - complex_cell23) + koff * complex_cell23
    d/dt(enterocyte_cell24) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell24 / v_ent - kon_um * enterocyte_cell24 / v_ent * (bl_target - complex_cell24) + koff * complex_cell24
    d/dt(enterocyte_cell25) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell25 / v_ent - kon_um * enterocyte_cell25 / v_ent * (bl_target - complex_cell25) + koff * complex_cell25
    d/dt(enterocyte_cell26) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell26 / v_ent - kon_um * enterocyte_cell26 / v_ent * (bl_target - complex_cell26) + koff * complex_cell26
    d/dt(enterocyte_cell27) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell27 / v_ent - kon_um * enterocyte_cell27 / v_ent * (bl_target - complex_cell27) + koff * complex_cell27
    d/dt(enterocyte_cell28) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell28 / v_ent - kon_um * enterocyte_cell28 / v_ent * (bl_target - complex_cell28) + koff * complex_cell28
    d/dt(enterocyte_cell29) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell29 / v_ent - kon_um * enterocyte_cell29 / v_ent * (bl_target - complex_cell29) + koff * complex_cell29
    d/dt(enterocyte_cell30) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell30 / v_ent - kon_um * enterocyte_cell30 / v_ent * (bl_target - complex_cell30) + koff * complex_cell30
    d/dt(enterocyte_cell31) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell31 / v_ent - kon_um * enterocyte_cell31 / v_ent * (bl_target - complex_cell31) + koff * complex_cell31
    d/dt(enterocyte_cell32) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell32 / v_ent - kon_um * enterocyte_cell32 / v_ent * (bl_target - complex_cell32) + koff * complex_cell32
    d/dt(enterocyte_cell33) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell33 / v_ent - kon_um * enterocyte_cell33 / v_ent * (bl_target - complex_cell33) + koff * complex_cell33
    d/dt(enterocyte_cell34) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell34 / v_ent - kon_um * enterocyte_cell34 / v_ent * (bl_target - complex_cell34) + koff * complex_cell34
    d/dt(enterocyte_cell35) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell35 / v_ent - kon_um * enterocyte_cell35 / v_ent * (bl_target - complex_cell35) + koff * complex_cell35
    d/dt(enterocyte_cell36) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell36 / v_ent - kon_um * enterocyte_cell36 / v_ent * (bl_target - complex_cell36) + koff * complex_cell36
    d/dt(enterocyte_cell37) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell37 / v_ent - kon_um * enterocyte_cell37 / v_ent * (bl_target - complex_cell37) + koff * complex_cell37
    d/dt(enterocyte_cell38) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell38 / v_ent - kon_um * enterocyte_cell38 / v_ent * (bl_target - complex_cell38) + koff * complex_cell38
    d/dt(enterocyte_cell39) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell39 / v_ent - kon_um * enterocyte_cell39 / v_ent * (bl_target - complex_cell39) + koff * complex_cell39
    d/dt(enterocyte_cell40) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell40 / v_ent - kon_um * enterocyte_cell40 / v_ent * (bl_target - complex_cell40) + koff * complex_cell40
    d/dt(enterocyte_cell41) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell41 / v_ent - kon_um * enterocyte_cell41 / v_ent * (bl_target - complex_cell41) + koff * complex_cell41
    d/dt(enterocyte_cell42) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell42 / v_ent - kon_um * enterocyte_cell42 / v_ent * (bl_target - complex_cell42) + koff * complex_cell42
    d/dt(enterocyte_cell43) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell43 / v_ent - kon_um * enterocyte_cell43 / v_ent * (bl_target - complex_cell43) + koff * complex_cell43
    d/dt(enterocyte_cell44) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell44 / v_ent - kon_um * enterocyte_cell44 / v_ent * (bl_target - complex_cell44) + koff * complex_cell44
    d/dt(enterocyte_cell45) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell45 / v_ent - kon_um * enterocyte_cell45 / v_ent * (bl_target - complex_cell45) + koff * complex_cell45
    d/dt(enterocyte_cell46) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell46 / v_ent - kon_um * enterocyte_cell46 / v_ent * (bl_target - complex_cell46) + koff * complex_cell46
    d/dt(enterocyte_cell47) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell47 / v_ent - kon_um * enterocyte_cell47 / v_ent * (bl_target - complex_cell47) + koff * complex_cell47
    d/dt(enterocyte_cell48) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell48 / v_ent - kon_um * enterocyte_cell48 / v_ent * (bl_target - complex_cell48) + koff * complex_cell48
    d/dt(enterocyte_cell49) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell49 / v_ent - kon_um * enterocyte_cell49 / v_ent * (bl_target - complex_cell49) + koff * complex_cell49
    d/dt(enterocyte_cell50) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell50 / v_ent - kon_um * enterocyte_cell50 / v_ent * (bl_target - complex_cell50) + koff * complex_cell50
    d/dt(enterocyte_cell51) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell51 / v_ent - kon_um * enterocyte_cell51 / v_ent * (bl_target - complex_cell51) + koff * complex_cell51
    d/dt(enterocyte_cell52) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell52 / v_ent - kon_um * enterocyte_cell52 / v_ent * (bl_target - complex_cell52) + koff * complex_cell52
    d/dt(enterocyte_cell53) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell53 / v_ent - kon_um * enterocyte_cell53 / v_ent * (bl_target - complex_cell53) + koff * complex_cell53
    d/dt(enterocyte_cell54) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell54 / v_ent - kon_um * enterocyte_cell54 / v_ent * (bl_target - complex_cell54) + koff * complex_cell54
    d/dt(enterocyte_cell55) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell55 / v_ent - kon_um * enterocyte_cell55 / v_ent * (bl_target - complex_cell55) + koff * complex_cell55
    d/dt(enterocyte_cell56) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell56 / v_ent - kon_um * enterocyte_cell56 / v_ent * (bl_target - complex_cell56) + koff * complex_cell56
    d/dt(enterocyte_cell57) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell57 / v_ent - kon_um * enterocyte_cell57 / v_ent * (bl_target - complex_cell57) + koff * complex_cell57
    d/dt(enterocyte_cell58) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell58 / v_ent - kon_um * enterocyte_cell58 / v_ent * (bl_target - complex_cell58) + koff * complex_cell58
    d/dt(enterocyte_cell59) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell59 / v_ent - kon_um * enterocyte_cell59 / v_ent * (bl_target - complex_cell59) + koff * complex_cell59
    d/dt(enterocyte_cell60) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell60 / v_ent - kon_um * enterocyte_cell60 / v_ent * (bl_target - complex_cell60) + koff * complex_cell60
    d/dt(enterocyte_cell61) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell61 / v_ent - kon_um * enterocyte_cell61 / v_ent * (bl_target - complex_cell61) + koff * complex_cell61
    d/dt(enterocyte_cell62) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell62 / v_ent - kon_um * enterocyte_cell62 / v_ent * (bl_target - complex_cell62) + koff * complex_cell62
    d/dt(enterocyte_cell63) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell63 / v_ent - kon_um * enterocyte_cell63 / v_ent * (bl_target - complex_cell63) + koff * complex_cell63
    d/dt(enterocyte_cell64) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell64 / v_ent - kon_um * enterocyte_cell64 / v_ent * (bl_target - complex_cell64) + koff * complex_cell64
    d/dt(enterocyte_cell65) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell65 / v_ent - kon_um * enterocyte_cell65 / v_ent * (bl_target - complex_cell65) + koff * complex_cell65
    d/dt(enterocyte_cell66) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell66 / v_ent - kon_um * enterocyte_cell66 / v_ent * (bl_target - complex_cell66) + koff * complex_cell66
    d/dt(enterocyte_cell67) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell67 / v_ent - kon_um * enterocyte_cell67 / v_ent * (bl_target - complex_cell67) + koff * complex_cell67
    d/dt(enterocyte_cell68) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell68 / v_ent - kon_um * enterocyte_cell68 / v_ent * (bl_target - complex_cell68) + koff * complex_cell68
    d/dt(enterocyte_cell69) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell69 / v_ent - kon_um * enterocyte_cell69 / v_ent * (bl_target - complex_cell69) + koff * complex_cell69
    d/dt(enterocyte_cell70) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell70 / v_ent - kon_um * enterocyte_cell70 / v_ent * (bl_target - complex_cell70) + koff * complex_cell70
    d/dt(enterocyte_cell71) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell71 / v_ent - kon_um * enterocyte_cell71 / v_ent * (bl_target - complex_cell71) + koff * complex_cell71
    d/dt(enterocyte_cell72) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell72 / v_ent - kon_um * enterocyte_cell72 / v_ent * (bl_target - complex_cell72) + koff * complex_cell72
    d/dt(enterocyte_cell73) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell73 / v_ent - kon_um * enterocyte_cell73 / v_ent * (bl_target - complex_cell73) + koff * complex_cell73
    d/dt(enterocyte_cell74) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell74 / v_ent - kon_um * enterocyte_cell74 / v_ent * (bl_target - complex_cell74) + koff * complex_cell74
    d/dt(enterocyte_cell75) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell75 / v_ent - kon_um * enterocyte_cell75 / v_ent * (bl_target - complex_cell75) + koff * complex_cell75
    d/dt(enterocyte_cell76) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell76 / v_ent - kon_um * enterocyte_cell76 / v_ent * (bl_target - complex_cell76) + koff * complex_cell76
    d/dt(enterocyte_cell77) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell77 / v_ent - kon_um * enterocyte_cell77 / v_ent * (bl_target - complex_cell77) + koff * complex_cell77
    d/dt(enterocyte_cell78) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell78 / v_ent - kon_um * enterocyte_cell78 / v_ent * (bl_target - complex_cell78) + koff * complex_cell78
    d/dt(enterocyte_cell79) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell79 / v_ent - kon_um * enterocyte_cell79 / v_ent * (bl_target - complex_cell79) + koff * complex_cell79
    d/dt(enterocyte_cell80) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell80 / v_ent - kon_um * enterocyte_cell80 / v_ent * (bl_target - complex_cell80) + koff * complex_cell80
    d/dt(enterocyte_cell81) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell81 / v_ent - kon_um * enterocyte_cell81 / v_ent * (bl_target - complex_cell81) + koff * complex_cell81
    d/dt(enterocyte_cell82) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell82 / v_ent - kon_um * enterocyte_cell82 / v_ent * (bl_target - complex_cell82) + koff * complex_cell82
    d/dt(enterocyte_cell83) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell83 / v_ent - kon_um * enterocyte_cell83 / v_ent * (bl_target - complex_cell83) + koff * complex_cell83
    d/dt(enterocyte_cell84) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell84 / v_ent - kon_um * enterocyte_cell84 / v_ent * (bl_target - complex_cell84) + koff * complex_cell84
    d/dt(enterocyte_cell85) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell85 / v_ent - kon_um * enterocyte_cell85 / v_ent * (bl_target - complex_cell85) + koff * complex_cell85
    d/dt(enterocyte_cell86) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell86 / v_ent - kon_um * enterocyte_cell86 / v_ent * (bl_target - complex_cell86) + koff * complex_cell86
    d/dt(enterocyte_cell87) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell87 / v_ent - kon_um * enterocyte_cell87 / v_ent * (bl_target - complex_cell87) + koff * complex_cell87
    d/dt(enterocyte_cell88) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell88 / v_ent - kon_um * enterocyte_cell88 / v_ent * (bl_target - complex_cell88) + koff * complex_cell88
    d/dt(enterocyte_cell89) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell89 / v_ent - kon_um * enterocyte_cell89 / v_ent * (bl_target - complex_cell89) + koff * complex_cell89
    d/dt(enterocyte_cell90) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell90 / v_ent - kon_um * enterocyte_cell90 / v_ent * (bl_target - complex_cell90) + koff * complex_cell90
    d/dt(enterocyte_cell91) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell91 / v_ent - kon_um * enterocyte_cell91 / v_ent * (bl_target - complex_cell91) + koff * complex_cell91
    d/dt(enterocyte_cell92) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell92 / v_ent - kon_um * enterocyte_cell92 / v_ent * (bl_target - complex_cell92) + koff * complex_cell92
    d/dt(enterocyte_cell93) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell93 / v_ent - kon_um * enterocyte_cell93 / v_ent * (bl_target - complex_cell93) + koff * complex_cell93
    d/dt(enterocyte_cell94) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell94 / v_ent - kon_um * enterocyte_cell94 / v_ent * (bl_target - complex_cell94) + koff * complex_cell94
    d/dt(enterocyte_cell95) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell95 / v_ent - kon_um * enterocyte_cell95 / v_ent * (bl_target - complex_cell95) + koff * complex_cell95
    d/dt(enterocyte_cell96) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell96 / v_ent - kon_um * enterocyte_cell96 / v_ent * (bl_target - complex_cell96) + koff * complex_cell96
    d/dt(enterocyte_cell97) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell97 / v_ent - kon_um * enterocyte_cell97 / v_ent * (bl_target - complex_cell97) + koff * complex_cell97
    d/dt(enterocyte_cell98) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell98 / v_ent - kon_um * enterocyte_cell98 / v_ent * (bl_target - complex_cell98) + koff * complex_cell98
    d/dt(enterocyte_cell99) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell99 / v_ent - kon_um * enterocyte_cell99 / v_ent * (bl_target - complex_cell99) + koff * complex_cell99
    d/dt(enterocyte_cell100) <- cl_p1 * c_lumen + cl_p4 * c_propria - (cl_p2 + cl_p3) * enterocyte_cell100 / v_ent - kon_um * enterocyte_cell100 / v_ent * (bl_target - complex_cell100) + koff * complex_cell100

    d/dt(complex_cell1) <- kon_um * enterocyte_cell1 / v_ent * (bl_target - complex_cell1) - (koff + kdeg_target) * complex_cell1
    d/dt(complex_cell2) <- kon_um * enterocyte_cell2 / v_ent * (bl_target - complex_cell2) - (koff + kdeg_target) * complex_cell2
    d/dt(complex_cell3) <- kon_um * enterocyte_cell3 / v_ent * (bl_target - complex_cell3) - (koff + kdeg_target) * complex_cell3
    d/dt(complex_cell4) <- kon_um * enterocyte_cell4 / v_ent * (bl_target - complex_cell4) - (koff + kdeg_target) * complex_cell4
    d/dt(complex_cell5) <- kon_um * enterocyte_cell5 / v_ent * (bl_target - complex_cell5) - (koff + kdeg_target) * complex_cell5
    d/dt(complex_cell6) <- kon_um * enterocyte_cell6 / v_ent * (bl_target - complex_cell6) - (koff + kdeg_target) * complex_cell6
    d/dt(complex_cell7) <- kon_um * enterocyte_cell7 / v_ent * (bl_target - complex_cell7) - (koff + kdeg_target) * complex_cell7
    d/dt(complex_cell8) <- kon_um * enterocyte_cell8 / v_ent * (bl_target - complex_cell8) - (koff + kdeg_target) * complex_cell8
    d/dt(complex_cell9) <- kon_um * enterocyte_cell9 / v_ent * (bl_target - complex_cell9) - (koff + kdeg_target) * complex_cell9
    d/dt(complex_cell10) <- kon_um * enterocyte_cell10 / v_ent * (bl_target - complex_cell10) - (koff + kdeg_target) * complex_cell10
    d/dt(complex_cell11) <- kon_um * enterocyte_cell11 / v_ent * (bl_target - complex_cell11) - (koff + kdeg_target) * complex_cell11
    d/dt(complex_cell12) <- kon_um * enterocyte_cell12 / v_ent * (bl_target - complex_cell12) - (koff + kdeg_target) * complex_cell12
    d/dt(complex_cell13) <- kon_um * enterocyte_cell13 / v_ent * (bl_target - complex_cell13) - (koff + kdeg_target) * complex_cell13
    d/dt(complex_cell14) <- kon_um * enterocyte_cell14 / v_ent * (bl_target - complex_cell14) - (koff + kdeg_target) * complex_cell14
    d/dt(complex_cell15) <- kon_um * enterocyte_cell15 / v_ent * (bl_target - complex_cell15) - (koff + kdeg_target) * complex_cell15
    d/dt(complex_cell16) <- kon_um * enterocyte_cell16 / v_ent * (bl_target - complex_cell16) - (koff + kdeg_target) * complex_cell16
    d/dt(complex_cell17) <- kon_um * enterocyte_cell17 / v_ent * (bl_target - complex_cell17) - (koff + kdeg_target) * complex_cell17
    d/dt(complex_cell18) <- kon_um * enterocyte_cell18 / v_ent * (bl_target - complex_cell18) - (koff + kdeg_target) * complex_cell18
    d/dt(complex_cell19) <- kon_um * enterocyte_cell19 / v_ent * (bl_target - complex_cell19) - (koff + kdeg_target) * complex_cell19
    d/dt(complex_cell20) <- kon_um * enterocyte_cell20 / v_ent * (bl_target - complex_cell20) - (koff + kdeg_target) * complex_cell20
    d/dt(complex_cell21) <- kon_um * enterocyte_cell21 / v_ent * (bl_target - complex_cell21) - (koff + kdeg_target) * complex_cell21
    d/dt(complex_cell22) <- kon_um * enterocyte_cell22 / v_ent * (bl_target - complex_cell22) - (koff + kdeg_target) * complex_cell22
    d/dt(complex_cell23) <- kon_um * enterocyte_cell23 / v_ent * (bl_target - complex_cell23) - (koff + kdeg_target) * complex_cell23
    d/dt(complex_cell24) <- kon_um * enterocyte_cell24 / v_ent * (bl_target - complex_cell24) - (koff + kdeg_target) * complex_cell24
    d/dt(complex_cell25) <- kon_um * enterocyte_cell25 / v_ent * (bl_target - complex_cell25) - (koff + kdeg_target) * complex_cell25
    d/dt(complex_cell26) <- kon_um * enterocyte_cell26 / v_ent * (bl_target - complex_cell26) - (koff + kdeg_target) * complex_cell26
    d/dt(complex_cell27) <- kon_um * enterocyte_cell27 / v_ent * (bl_target - complex_cell27) - (koff + kdeg_target) * complex_cell27
    d/dt(complex_cell28) <- kon_um * enterocyte_cell28 / v_ent * (bl_target - complex_cell28) - (koff + kdeg_target) * complex_cell28
    d/dt(complex_cell29) <- kon_um * enterocyte_cell29 / v_ent * (bl_target - complex_cell29) - (koff + kdeg_target) * complex_cell29
    d/dt(complex_cell30) <- kon_um * enterocyte_cell30 / v_ent * (bl_target - complex_cell30) - (koff + kdeg_target) * complex_cell30
    d/dt(complex_cell31) <- kon_um * enterocyte_cell31 / v_ent * (bl_target - complex_cell31) - (koff + kdeg_target) * complex_cell31
    d/dt(complex_cell32) <- kon_um * enterocyte_cell32 / v_ent * (bl_target - complex_cell32) - (koff + kdeg_target) * complex_cell32
    d/dt(complex_cell33) <- kon_um * enterocyte_cell33 / v_ent * (bl_target - complex_cell33) - (koff + kdeg_target) * complex_cell33
    d/dt(complex_cell34) <- kon_um * enterocyte_cell34 / v_ent * (bl_target - complex_cell34) - (koff + kdeg_target) * complex_cell34
    d/dt(complex_cell35) <- kon_um * enterocyte_cell35 / v_ent * (bl_target - complex_cell35) - (koff + kdeg_target) * complex_cell35
    d/dt(complex_cell36) <- kon_um * enterocyte_cell36 / v_ent * (bl_target - complex_cell36) - (koff + kdeg_target) * complex_cell36
    d/dt(complex_cell37) <- kon_um * enterocyte_cell37 / v_ent * (bl_target - complex_cell37) - (koff + kdeg_target) * complex_cell37
    d/dt(complex_cell38) <- kon_um * enterocyte_cell38 / v_ent * (bl_target - complex_cell38) - (koff + kdeg_target) * complex_cell38
    d/dt(complex_cell39) <- kon_um * enterocyte_cell39 / v_ent * (bl_target - complex_cell39) - (koff + kdeg_target) * complex_cell39
    d/dt(complex_cell40) <- kon_um * enterocyte_cell40 / v_ent * (bl_target - complex_cell40) - (koff + kdeg_target) * complex_cell40
    d/dt(complex_cell41) <- kon_um * enterocyte_cell41 / v_ent * (bl_target - complex_cell41) - (koff + kdeg_target) * complex_cell41
    d/dt(complex_cell42) <- kon_um * enterocyte_cell42 / v_ent * (bl_target - complex_cell42) - (koff + kdeg_target) * complex_cell42
    d/dt(complex_cell43) <- kon_um * enterocyte_cell43 / v_ent * (bl_target - complex_cell43) - (koff + kdeg_target) * complex_cell43
    d/dt(complex_cell44) <- kon_um * enterocyte_cell44 / v_ent * (bl_target - complex_cell44) - (koff + kdeg_target) * complex_cell44
    d/dt(complex_cell45) <- kon_um * enterocyte_cell45 / v_ent * (bl_target - complex_cell45) - (koff + kdeg_target) * complex_cell45
    d/dt(complex_cell46) <- kon_um * enterocyte_cell46 / v_ent * (bl_target - complex_cell46) - (koff + kdeg_target) * complex_cell46
    d/dt(complex_cell47) <- kon_um * enterocyte_cell47 / v_ent * (bl_target - complex_cell47) - (koff + kdeg_target) * complex_cell47
    d/dt(complex_cell48) <- kon_um * enterocyte_cell48 / v_ent * (bl_target - complex_cell48) - (koff + kdeg_target) * complex_cell48
    d/dt(complex_cell49) <- kon_um * enterocyte_cell49 / v_ent * (bl_target - complex_cell49) - (koff + kdeg_target) * complex_cell49
    d/dt(complex_cell50) <- kon_um * enterocyte_cell50 / v_ent * (bl_target - complex_cell50) - (koff + kdeg_target) * complex_cell50
    d/dt(complex_cell51) <- kon_um * enterocyte_cell51 / v_ent * (bl_target - complex_cell51) - (koff + kdeg_target) * complex_cell51
    d/dt(complex_cell52) <- kon_um * enterocyte_cell52 / v_ent * (bl_target - complex_cell52) - (koff + kdeg_target) * complex_cell52
    d/dt(complex_cell53) <- kon_um * enterocyte_cell53 / v_ent * (bl_target - complex_cell53) - (koff + kdeg_target) * complex_cell53
    d/dt(complex_cell54) <- kon_um * enterocyte_cell54 / v_ent * (bl_target - complex_cell54) - (koff + kdeg_target) * complex_cell54
    d/dt(complex_cell55) <- kon_um * enterocyte_cell55 / v_ent * (bl_target - complex_cell55) - (koff + kdeg_target) * complex_cell55
    d/dt(complex_cell56) <- kon_um * enterocyte_cell56 / v_ent * (bl_target - complex_cell56) - (koff + kdeg_target) * complex_cell56
    d/dt(complex_cell57) <- kon_um * enterocyte_cell57 / v_ent * (bl_target - complex_cell57) - (koff + kdeg_target) * complex_cell57
    d/dt(complex_cell58) <- kon_um * enterocyte_cell58 / v_ent * (bl_target - complex_cell58) - (koff + kdeg_target) * complex_cell58
    d/dt(complex_cell59) <- kon_um * enterocyte_cell59 / v_ent * (bl_target - complex_cell59) - (koff + kdeg_target) * complex_cell59
    d/dt(complex_cell60) <- kon_um * enterocyte_cell60 / v_ent * (bl_target - complex_cell60) - (koff + kdeg_target) * complex_cell60
    d/dt(complex_cell61) <- kon_um * enterocyte_cell61 / v_ent * (bl_target - complex_cell61) - (koff + kdeg_target) * complex_cell61
    d/dt(complex_cell62) <- kon_um * enterocyte_cell62 / v_ent * (bl_target - complex_cell62) - (koff + kdeg_target) * complex_cell62
    d/dt(complex_cell63) <- kon_um * enterocyte_cell63 / v_ent * (bl_target - complex_cell63) - (koff + kdeg_target) * complex_cell63
    d/dt(complex_cell64) <- kon_um * enterocyte_cell64 / v_ent * (bl_target - complex_cell64) - (koff + kdeg_target) * complex_cell64
    d/dt(complex_cell65) <- kon_um * enterocyte_cell65 / v_ent * (bl_target - complex_cell65) - (koff + kdeg_target) * complex_cell65
    d/dt(complex_cell66) <- kon_um * enterocyte_cell66 / v_ent * (bl_target - complex_cell66) - (koff + kdeg_target) * complex_cell66
    d/dt(complex_cell67) <- kon_um * enterocyte_cell67 / v_ent * (bl_target - complex_cell67) - (koff + kdeg_target) * complex_cell67
    d/dt(complex_cell68) <- kon_um * enterocyte_cell68 / v_ent * (bl_target - complex_cell68) - (koff + kdeg_target) * complex_cell68
    d/dt(complex_cell69) <- kon_um * enterocyte_cell69 / v_ent * (bl_target - complex_cell69) - (koff + kdeg_target) * complex_cell69
    d/dt(complex_cell70) <- kon_um * enterocyte_cell70 / v_ent * (bl_target - complex_cell70) - (koff + kdeg_target) * complex_cell70
    d/dt(complex_cell71) <- kon_um * enterocyte_cell71 / v_ent * (bl_target - complex_cell71) - (koff + kdeg_target) * complex_cell71
    d/dt(complex_cell72) <- kon_um * enterocyte_cell72 / v_ent * (bl_target - complex_cell72) - (koff + kdeg_target) * complex_cell72
    d/dt(complex_cell73) <- kon_um * enterocyte_cell73 / v_ent * (bl_target - complex_cell73) - (koff + kdeg_target) * complex_cell73
    d/dt(complex_cell74) <- kon_um * enterocyte_cell74 / v_ent * (bl_target - complex_cell74) - (koff + kdeg_target) * complex_cell74
    d/dt(complex_cell75) <- kon_um * enterocyte_cell75 / v_ent * (bl_target - complex_cell75) - (koff + kdeg_target) * complex_cell75
    d/dt(complex_cell76) <- kon_um * enterocyte_cell76 / v_ent * (bl_target - complex_cell76) - (koff + kdeg_target) * complex_cell76
    d/dt(complex_cell77) <- kon_um * enterocyte_cell77 / v_ent * (bl_target - complex_cell77) - (koff + kdeg_target) * complex_cell77
    d/dt(complex_cell78) <- kon_um * enterocyte_cell78 / v_ent * (bl_target - complex_cell78) - (koff + kdeg_target) * complex_cell78
    d/dt(complex_cell79) <- kon_um * enterocyte_cell79 / v_ent * (bl_target - complex_cell79) - (koff + kdeg_target) * complex_cell79
    d/dt(complex_cell80) <- kon_um * enterocyte_cell80 / v_ent * (bl_target - complex_cell80) - (koff + kdeg_target) * complex_cell80
    d/dt(complex_cell81) <- kon_um * enterocyte_cell81 / v_ent * (bl_target - complex_cell81) - (koff + kdeg_target) * complex_cell81
    d/dt(complex_cell82) <- kon_um * enterocyte_cell82 / v_ent * (bl_target - complex_cell82) - (koff + kdeg_target) * complex_cell82
    d/dt(complex_cell83) <- kon_um * enterocyte_cell83 / v_ent * (bl_target - complex_cell83) - (koff + kdeg_target) * complex_cell83
    d/dt(complex_cell84) <- kon_um * enterocyte_cell84 / v_ent * (bl_target - complex_cell84) - (koff + kdeg_target) * complex_cell84
    d/dt(complex_cell85) <- kon_um * enterocyte_cell85 / v_ent * (bl_target - complex_cell85) - (koff + kdeg_target) * complex_cell85
    d/dt(complex_cell86) <- kon_um * enterocyte_cell86 / v_ent * (bl_target - complex_cell86) - (koff + kdeg_target) * complex_cell86
    d/dt(complex_cell87) <- kon_um * enterocyte_cell87 / v_ent * (bl_target - complex_cell87) - (koff + kdeg_target) * complex_cell87
    d/dt(complex_cell88) <- kon_um * enterocyte_cell88 / v_ent * (bl_target - complex_cell88) - (koff + kdeg_target) * complex_cell88
    d/dt(complex_cell89) <- kon_um * enterocyte_cell89 / v_ent * (bl_target - complex_cell89) - (koff + kdeg_target) * complex_cell89
    d/dt(complex_cell90) <- kon_um * enterocyte_cell90 / v_ent * (bl_target - complex_cell90) - (koff + kdeg_target) * complex_cell90
    d/dt(complex_cell91) <- kon_um * enterocyte_cell91 / v_ent * (bl_target - complex_cell91) - (koff + kdeg_target) * complex_cell91
    d/dt(complex_cell92) <- kon_um * enterocyte_cell92 / v_ent * (bl_target - complex_cell92) - (koff + kdeg_target) * complex_cell92
    d/dt(complex_cell93) <- kon_um * enterocyte_cell93 / v_ent * (bl_target - complex_cell93) - (koff + kdeg_target) * complex_cell93
    d/dt(complex_cell94) <- kon_um * enterocyte_cell94 / v_ent * (bl_target - complex_cell94) - (koff + kdeg_target) * complex_cell94
    d/dt(complex_cell95) <- kon_um * enterocyte_cell95 / v_ent * (bl_target - complex_cell95) - (koff + kdeg_target) * complex_cell95
    d/dt(complex_cell96) <- kon_um * enterocyte_cell96 / v_ent * (bl_target - complex_cell96) - (koff + kdeg_target) * complex_cell96
    d/dt(complex_cell97) <- kon_um * enterocyte_cell97 / v_ent * (bl_target - complex_cell97) - (koff + kdeg_target) * complex_cell97
    d/dt(complex_cell98) <- kon_um * enterocyte_cell98 / v_ent * (bl_target - complex_cell98) - (koff + kdeg_target) * complex_cell98
    d/dt(complex_cell99) <- kon_um * enterocyte_cell99 / v_ent * (bl_target - complex_cell99) - (koff + kdeg_target) * complex_cell99
    d/dt(complex_cell100) <- kon_um * enterocyte_cell100 / v_ent * (bl_target - complex_cell100) - (koff + kdeg_target) * complex_cell100

    # Whole-gut sums over the enterocyte population (umol per gut)
    sum_ent <- sum(
      enterocyte_cell1, enterocyte_cell2, enterocyte_cell3, enterocyte_cell4, enterocyte_cell5,
      enterocyte_cell6, enterocyte_cell7, enterocyte_cell8, enterocyte_cell9, enterocyte_cell10,
      enterocyte_cell11, enterocyte_cell12, enterocyte_cell13, enterocyte_cell14, enterocyte_cell15,
      enterocyte_cell16, enterocyte_cell17, enterocyte_cell18, enterocyte_cell19, enterocyte_cell20,
      enterocyte_cell21, enterocyte_cell22, enterocyte_cell23, enterocyte_cell24, enterocyte_cell25,
      enterocyte_cell26, enterocyte_cell27, enterocyte_cell28, enterocyte_cell29, enterocyte_cell30,
      enterocyte_cell31, enterocyte_cell32, enterocyte_cell33, enterocyte_cell34, enterocyte_cell35,
      enterocyte_cell36, enterocyte_cell37, enterocyte_cell38, enterocyte_cell39, enterocyte_cell40,
      enterocyte_cell41, enterocyte_cell42, enterocyte_cell43, enterocyte_cell44, enterocyte_cell45,
      enterocyte_cell46, enterocyte_cell47, enterocyte_cell48, enterocyte_cell49, enterocyte_cell50,
      enterocyte_cell51, enterocyte_cell52, enterocyte_cell53, enterocyte_cell54, enterocyte_cell55,
      enterocyte_cell56, enterocyte_cell57, enterocyte_cell58, enterocyte_cell59, enterocyte_cell60,
      enterocyte_cell61, enterocyte_cell62, enterocyte_cell63, enterocyte_cell64, enterocyte_cell65,
      enterocyte_cell66, enterocyte_cell67, enterocyte_cell68, enterocyte_cell69, enterocyte_cell70,
      enterocyte_cell71, enterocyte_cell72, enterocyte_cell73, enterocyte_cell74, enterocyte_cell75,
      enterocyte_cell76, enterocyte_cell77, enterocyte_cell78, enterocyte_cell79, enterocyte_cell80,
      enterocyte_cell81, enterocyte_cell82, enterocyte_cell83, enterocyte_cell84, enterocyte_cell85,
      enterocyte_cell86, enterocyte_cell87, enterocyte_cell88, enterocyte_cell89, enterocyte_cell90,
      enterocyte_cell91, enterocyte_cell92, enterocyte_cell93, enterocyte_cell94, enterocyte_cell95,
      enterocyte_cell96, enterocyte_cell97, enterocyte_cell98, enterocyte_cell99, enterocyte_cell100
    )
    sum_complex <- sum(
      complex_cell1, complex_cell2, complex_cell3, complex_cell4, complex_cell5,
      complex_cell6, complex_cell7, complex_cell8, complex_cell9, complex_cell10,
      complex_cell11, complex_cell12, complex_cell13, complex_cell14, complex_cell15,
      complex_cell16, complex_cell17, complex_cell18, complex_cell19, complex_cell20,
      complex_cell21, complex_cell22, complex_cell23, complex_cell24, complex_cell25,
      complex_cell26, complex_cell27, complex_cell28, complex_cell29, complex_cell30,
      complex_cell31, complex_cell32, complex_cell33, complex_cell34, complex_cell35,
      complex_cell36, complex_cell37, complex_cell38, complex_cell39, complex_cell40,
      complex_cell41, complex_cell42, complex_cell43, complex_cell44, complex_cell45,
      complex_cell46, complex_cell47, complex_cell48, complex_cell49, complex_cell50,
      complex_cell51, complex_cell52, complex_cell53, complex_cell54, complex_cell55,
      complex_cell56, complex_cell57, complex_cell58, complex_cell59, complex_cell60,
      complex_cell61, complex_cell62, complex_cell63, complex_cell64, complex_cell65,
      complex_cell66, complex_cell67, complex_cell68, complex_cell69, complex_cell70,
      complex_cell71, complex_cell72, complex_cell73, complex_cell74, complex_cell75,
      complex_cell76, complex_cell77, complex_cell78, complex_cell79, complex_cell80,
      complex_cell81, complex_cell82, complex_cell83, complex_cell84, complex_cell85,
      complex_cell86, complex_cell87, complex_cell88, complex_cell89, complex_cell90,
      complex_cell91, complex_cell92, complex_cell93, complex_cell94, complex_cell95,
      complex_cell96, complex_cell97, complex_cell98, complex_cell99, complex_cell100
    )

    d/dt(gut_lumen) <- kin_lumen * depot - kout_lumen * gut_lumen + cl_p2 * sum_ent / v_ent - n_cells * cl_p1 * c_lumen # Eq. S2
    d/dt(lamina_propria) <- cl_p3 * sum_ent / v_ent + q_villi * c_central - (n_cells * cl_p4 + q_villi) * c_propria # Eq. S3
    # Eq. S4: the (q_pv - q_villi) term is the splanchnic flow that bypasses the
    # lamina propria ('Other' in Figure 1a, not a compartment in NEWE_ODE.m)
    d/dt(liver) <- (q_hepatic_artery + q_portal_vein - q_villi) * c_central + q_villi * c_propria - (q_portal_vein + q_hepatic_artery + cl_hepatic) * c_liver
    d/dt(central) <- (q_portal_vein + q_hepatic_artery) * (c_liver - c_central) # Eq. S5
    d/dt(a_feces) <- kout_lumen * gut_lumen # NEWE_ODE.m y(406), faecal excretion
    d/dt(a_liver_eliminated) <- cl_hepatic * c_liver # NEWE_ODE.m y(405), hepatic elimination

    # Whole-gut totals (umol per gut) and target occupancy (Eq. 9 integrand;
    # NEWE_run.m TO_gi_sum).
    ent_drug_total <- sum_ent
    complex_total <- sum_complex
    target_total <- n_cells * bl_target - sum_complex
    occupancy <- 100 * sum_complex / (n_cells * bl_target)
    Cc <- c_central
  })
}
