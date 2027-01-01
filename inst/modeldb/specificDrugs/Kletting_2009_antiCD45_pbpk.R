Kletting_2009_antiCD45_pbpk <- function() {
  description <- paste(
    "PBPK (semi-mechanistic, 32 ODE states, SAAM II). Physiologically based",
    "pharmacokinetic model for the rat IgG2a anti-CD45 monoclonal antibody",
    "YAML568, 111In-labelled for pre-therapeutic dosimetry of acute myeloid",
    "leukaemia, given after an intravenous preload of unlabelled antibody.",
    "Labelled and unlabelled antibody circulate in two parallel systems coupled",
    "by physical decay (a labelled molecule becomes an unlabelled one where it",
    "is) and by competition for a fixed number of CD45 antigens in plasma,",
    "liver, spleen, red marrow and lymph nodes. Antibody reaches each organ's",
    "vascular space by plasma flow and binds antigen directly from it; the GI",
    "tract is a non-binding vascular space draining into the liver. Bound",
    "antibody is degraded at one rate in every organ, unbound antibody is",
    "degraded in the main plasma compartment (model A, selected over model B",
    "by Akaike weight), and degradation products follow the Eger/Houston",
    "four-state submodel. Ten parameters were fitted individually to the",
    "gamma-camera and blood data of 5 patients with acute myeloid leukaemia,",
    "with the association rate fitted globally; the shipped values are the",
    "Table 3 means. Amounts are nmol and time is minutes.",
    sep = " "
  )
  reference <- paste(
    "Kletting P, Bunjes D, Reske SN, Glatting G. Improving anti-CD45 antibody",
    "radioimmunotherapy using a physiologically based pharmacokinetic model.",
    "J Nucl Med. 2009;50(2):296-302. doi:10.2967/jnumed.108.054189. Model",
    "equations and fixed parameters are in the online Supplemental Data",
    "('Equations and Parameters', Table A).",
    sep = " "
  )
  vignette <- "Kletting_2009_antiCD45_pbpk"
  units <- list(time = "min", dosing = "nmol", concentration = "nmol/L")
  dosing <- c("ab_plasma_unlab", "ab_plasma_lab", "metap_lab")

  paper_specific_compartment_pattern <- "^(ab|agab|ex|metap|metaex1|metaex2|cleared)_"

  paper_specific_parameters <- c(
    "ag0_lymph",
    "ag0_marrow",
    "ag0_plasma",
    "k_metap_metaex1",
    "k_metaex1_metap",
    "k_metaex1_metaex2",
    "k_metaex2_metaex1"
  )

  compartmentData <- list(
    ab_plasma_unlab = list(
      analyte = "anti-CD45 antibody (YAML568)",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    ab_plasma_lab = list(
      analyte = "111In-labelled anti-CD45 antibody",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    ab_liver_unlab = list(
      analyte = "anti-CD45 antibody (YAML568)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    ab_liver_lab = list(
      analyte = "111In-labelled anti-CD45 antibody",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    ab_spleen_unlab = list(
      analyte = "anti-CD45 antibody (YAML568)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    ab_spleen_lab = list(
      analyte = "111In-labelled anti-CD45 antibody",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    ab_marrow_unlab = list(
      analyte = "anti-CD45 antibody (YAML568)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    ab_marrow_lab = list(
      analyte = "111In-labelled anti-CD45 antibody",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    ab_lymph_unlab = list(
      analyte = "anti-CD45 antibody (YAML568)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    ab_lymph_lab = list(
      analyte = "111In-labelled anti-CD45 antibody",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    ab_gi_unlab = list(analyte = "anti-CD45 antibody (YAML568)", units = "nmol", specimen = "tissue", verified = TRUE),
    ab_gi_lab = list(
      analyte = "111In-labelled anti-CD45 antibody",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    agab_plasma_unlab = list(
      analyte = "anti-CD45 antibody bound to CD45",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    agab_plasma_lab = list(
      analyte = "111In-labelled anti-CD45 antibody bound to CD45",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    agab_liver_unlab = list(
      analyte = "anti-CD45 antibody bound to CD45",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    agab_liver_lab = list(
      analyte = "111In-labelled anti-CD45 antibody bound to CD45",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    agab_spleen_unlab = list(
      analyte = "anti-CD45 antibody bound to CD45",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    agab_spleen_lab = list(
      analyte = "111In-labelled anti-CD45 antibody bound to CD45",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    agab_marrow_unlab = list(
      analyte = "anti-CD45 antibody bound to CD45",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    agab_marrow_lab = list(
      analyte = "111In-labelled anti-CD45 antibody bound to CD45",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    agab_lymph_unlab = list(
      analyte = "anti-CD45 antibody bound to CD45",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    agab_lymph_lab = list(
      analyte = "111In-labelled anti-CD45 antibody bound to CD45",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    ex_unlab = list(
      analyte = "degraded anti-CD45 antibody, extravascular delay space",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    ex_lab = list(
      analyte = "111In-labelled degraded anti-CD45 antibody, extravascular delay space",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    metap_unlab = list(
      analyte = "anti-CD45 antibody degradation product",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    metap_lab = list(
      analyte = "111In-labelled degradation product (111In-DTPA, low molecular weight)",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    metaex1_unlab = list(
      analyte = "anti-CD45 antibody degradation product",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    metaex1_lab = list(
      analyte = "111In-labelled degradation product",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    metaex2_unlab = list(
      analyte = "anti-CD45 antibody degradation product",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    metaex2_lab = list(
      analyte = "111In-labelled degradation product",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    cleared_unlab = list(
      analyte = "antibody-derived material excreted from the body",
      units = "nmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    cleared_lab = list(
      analyte = "111In-labelled antibody-derived material excreted from the body",
      units = "nmol",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 5,
    n_studies = 1,
    age_range = "44-58 years",
    sex_female_pct = 20,
    disease_state = "acute myeloid leukaemia (3 refractory, 2 relapsing) before stem-cell transplantation",
    dose_range = paste(
      "Unlabelled YAML568 preload of 0.5 mg/kg (30-47 mg; 200-313 nmol, 1 mg =",
      "6.7 nmol) intravenously, followed 16-34 min later by 121 +/- 21 MBq of",
      "111In-labelled YAML568 as a slow intravenous push."
    ),
    regions = "Germany (Ulm University)",
    notes = paste(
      "Table 1 gives age, sex, preload (nmol) and the delay between the two",
      "injections per patient; body weight and height are not reported. Each",
      "patient was fitted individually in SAAM II (relative weighting, fractional",
      "SD 0.1, 160 data in total) except the association rate k_on, which was",
      "fitted to all five patients jointly. Red-marrow and spleen plasma flows",
      "carried a Bayesian prior from Leggett and Williams 1995. There is no",
      "population model and so no between-subject random effect: Table 3",
      "reports the five individual estimates and their mean +/- SD, and the",
      "means are shipped as the typical values. The between-patient SDs are",
      "F_rm 2.5 %, F_spleen 0.9 %, Ag_plasma 0.4, Ag_rm 33, Ag_liver 24,",
      "Ag_spleen 18, Ag_lymph 31 nmol, K_D 0.14 nmol/L, lambda_db 1.6e-5 /min",
      "and V_total 0.46 L."
    )
  )

  ini({
    # ---- Individually fitted parameters, Table 3 'Mean' row ------------
    ag0_plasma <- fixed(0.9) ; label("Number of CD45 antigens accessible in plasma, Ag_P (nmol)")            # Table 3, Mean 0.9 +/- 0.4
    ag0_marrow <- fixed(97) ; label("Number of CD45 antigens accessible in red marrow, Ag_RM (nmol)")        # Table 3, Mean 97 +/- 33
    ag0_liver <- fixed(49) ; label("Number of CD45 antigens accessible in the liver, Ag_L (nmol)")          # Table 3, Mean 49 +/- 24
    ag0_spleen <- fixed(34) ; label("Number of CD45 antigens accessible in the spleen, Ag_S (nmol)")        # Table 3, Mean 34 +/- 18
    ag0_lymph <- fixed(38) ; label("Number of CD45 antigens accessible in the lymph nodes, Ag_Ly (nmol)")   # Table 3, Mean 38 +/- 31
    fq_red_marrow <- fixed(0.036) ; label("Red-marrow plasma flow as a fraction of total plasma flow F (unitless)") # Table 3, Mean F_rm 3.6 +/- 2.5 %
    fq_spleen <- fixed(0.027) ; label("Splenic plasma flow as a fraction of total plasma flow F (unitless)")    # Table 3, Mean F_spleen 2.7 +/- 0.9 %
    kd <- fixed(0.10) ; label("Effective equilibrium dissociation constant, K_D (nmol/L)")                # Table 3, Mean 0.10 +/- 0.14 nmol/L
    kdeg_antibody_bound <- fixed(5.3e-5) ; label("Degradation rate of bound antibody, lambda_db (1/min)")            # Table 3, Mean 5.3 +/- 1.6 (x 1e-5 /min)
    v_plasma <- fixed(3.32) ; label("Total plasma volume, V_total (L)")                                    # Table 3, Mean 3.32 +/- 0.46 L

    # ---- Globally fitted association rate -------------------------------
    kon <- fixed(0.0162) ; label("Association rate of antibody onto CD45, k_on (L/nmol/min)")             # Results: k_on = 1.62e7 L/mol/min, fitted to all patients jointly

    # ---- Physical decay (Supplemental Table A; Table 2) ----------------
    # 111In, the label the data were acquired with. For the 90Y therapy the
    # decay constant is ln(2) / 64.1 h = 1.80e-4 /min.
    kdecay_physical <- fixed(1.72e-4) ; label("Physical decay constant of 111In, lambda_phy (1/min)")          # Supplemental Table A; Table 2

    # ---- Degradation and degraded-antibody submodel (Supplemental Table A)
    kdeg_antibody_unbound <- fixed(3.9e-4) ; label("Degradation rate of unbound antibody, lambda_du (1/min)")            # Supplemental Table A, ref (1) Eger 1987
    kel_extravascular_delay <- fixed(3.9e-5) ; label("Clearance from the extravascular delay space, lambda_clex (1/min)") # Supplemental Table A, ref (1) Eger 1987
    k_metap_metaex1 <- fixed(0.39) ; label("Degradation product, vascular to extravascular pool 1 (1/min)")    # Supplemental Table A, ref (4) Houston 1979
    k_metaex1_metap <- fixed(0.17) ; label("Degradation product, extravascular pool 1 to vascular (1/min)")    # Supplemental Table A, ref (4) Houston 1979
    k_metaex1_metaex2 <- fixed(0.018) ; label("Degradation product, extravascular pool 1 to pool 2 (1/min)")     # Supplemental Table A, ref (4) Houston 1979
    k_metaex2_metaex1 <- fixed(0.013) ; label("Degradation product, extravascular pool 2 to pool 1 (1/min)")     # Supplemental Table A, ref (4) Houston 1979
    kel_degradation_product <- fixed(0.047) ; label("Clearance of degradation product from the body, lambda_cl (1/min)")    # Supplemental Table A, ref (4) Houston 1979

    # ---- Vascular volumes as fractions of V (Supplemental Table A; Table 2)
    fvol_liver_vascular <- fixed(0.1) ; label("Liver vascular volume as a fraction of V (unitless)")           # Supplemental Table A, V_L = 0.1 V; Table 2, 10 %
    fvol_spleen_vascular <- fixed(0.014) ; label("Spleen vascular volume as a fraction of V (unitless)")       # Supplemental Table A, V_S = 0.014 V; Table 2, 1.4 %
    fvol_gut_vascular <- fixed(0.076) ; label("GI-tract vascular volume as a fraction of V (unitless)")         # Supplemental Table A, V_GI = 0.076 V; Table 2, 7.6 %
    fvol_red_marrow_vascular <- fixed(0.04) ; label("Red-marrow vascular volume as a fraction of V (unitless)")    # Supplemental Table A, V_RM = 0.04 V; Table 2, 4 %
    fvol_lymph_node_vascular <- fixed(0.002) ; label("Lymph-node vascular volume as a fraction of V (unitless)")   # Supplemental Table A, V_Ly = 0.002 V; Table 2, 0.2 %

    # ---- Plasma flows (Supplemental Table A; Table 2) ------------------
    f_flow_total <- fixed(1.23) ; label("Total plasma flow per unit plasma volume, F / V (1/min)")   # Supplemental Table A, F = V * 1.23 (6500 mL/min at V = 5300 mL)
    fq_hepatic_artery <- fixed(0.065) ; label("Hepatic arterial plasma flow as a fraction of F (unitless)") # Supplemental Table A, F_L = 0.065 F; Table 2 footnote: fixed, the fitted value in all cases
    fq_gut <- fixed(0.16) ; label("GI-tract plasma flow as a fraction of F (unitless)")           # Supplemental Table A, F_GI = 0.16 F; Table 2, 16 %
    fq_lymph_node <- fixed(0.017) ; label("Lymph-node plasma flow as a fraction of F (unitless)")     # Supplemental Table A, F_Ly = 0.017 F; Table 2, 1.7 %
  })

  model({
    # ================= Volumes, flows and binding rates =================
    # Vascular volumes, Supplemental Table A (L). V_P is the plasma outside
    # the five explicit organ spaces, V (1 - 0.232).
    vLiver <- fvol_liver_vascular * v_plasma
    vSpleen <- fvol_spleen_vascular * v_plasma
    vGi <- fvol_gut_vascular * v_plasma
    vMarrow <- fvol_red_marrow_vascular * v_plasma
    vLymph <- fvol_lymph_node_vascular * v_plasma
    vPlasma <- v_plasma - vLiver - vSpleen - vGi - vMarrow - vLymph

    # Plasma flows, Supplemental Table A (L/min).
    fTotal <- f_flow_total * v_plasma
    fLiver <- fq_hepatic_artery * fTotal
    fSpleen <- fq_spleen * fTotal
    fGi <- fq_gut * fTotal
    fMarrow <- fq_red_marrow * fTotal
    fLymph <- fq_lymph_node * fTotal
    # Hepatic venous outflow: arterial plus portal (GI and spleen) inflow.
    fLiverOut <- fLiver + fGi + fSpleen

    # Supplemental Table A: k_off = k_on * K_D.
    koff <- kon * kd

    # Nonlinear association terms, Supplemental equations:
    # k_nonl,i = k_on (Ag_i - AgAb*_i - AgAb_i) / V_i (1/min).
    knonlPlasma <- kon * (ag0_plasma - agab_plasma_lab - agab_plasma_unlab) / vPlasma
    knonlLiver <- kon * (ag0_liver - agab_liver_lab - agab_liver_unlab) / vLiver
    knonlSpleen <- kon * (ag0_spleen - agab_spleen_lab - agab_spleen_unlab) / vSpleen
    knonlMarrow <- kon * (ag0_marrow - agab_marrow_lab - agab_marrow_unlab) / vMarrow
    knonlLymph <- kon * (ag0_lymph - agab_lymph_lab - agab_lymph_unlab) / vLymph

    # ============================== ODEs ================================
    # ---- Free antibody, main plasma compartment ------------------------
    # The printed d/dt Ab_P has no binding terms, but Figure 1 draws
    # AgAb main plasma exchanging with Ab main plasma and Table 3 estimates
    # the plasma antigen number with a standard error, which only a binding
    # term can inform; the binding pair is encoded as for every other organ.
    d/dt(ab_plasma_unlab) <- -knonlPlasma * ab_plasma_unlab + koff * agab_plasma_unlab -
      (fLiver + fSpleen + fGi + fMarrow + fLymph) / vPlasma * ab_plasma_unlab +
      fLiverOut / vLiver * ab_liver_unlab + fLymph / vLymph * ab_lymph_unlab +
      fMarrow / vMarrow * ab_marrow_unlab - kdeg_antibody_unbound * ab_plasma_unlab + kdecay_physical * ab_plasma_lab
    d/dt(ab_plasma_lab) <- -knonlPlasma * ab_plasma_lab + koff * agab_plasma_lab -
      (fLiver + fSpleen + fGi + fMarrow + fLymph) / vPlasma * ab_plasma_lab +
      fLiverOut / vLiver * ab_liver_lab + fLymph / vLymph * ab_lymph_lab +
      fMarrow / vMarrow * ab_marrow_lab - kdeg_antibody_unbound * ab_plasma_lab - kdecay_physical * ab_plasma_lab

    # ---- Free antibody, liver ------------------------------------------
    # The printed decay terms read lambda_phy * Ab*_i; the liver's own
    # labelled state Ab*_L is meant, as in every other equation.
    d/dt(ab_liver_unlab) <- -knonlLiver * ab_liver_unlab + koff * agab_liver_unlab +
      fLiver / vPlasma * ab_plasma_unlab + fGi / vGi * ab_gi_unlab + fSpleen / vSpleen * ab_spleen_unlab -
      fLiverOut / vLiver * ab_liver_unlab + kdecay_physical * ab_liver_lab
    d/dt(ab_liver_lab) <- -knonlLiver * ab_liver_lab + koff * agab_liver_lab +
      fLiver / vPlasma * ab_plasma_lab + fGi / vGi * ab_gi_lab + fSpleen / vSpleen * ab_spleen_lab -
      fLiverOut / vLiver * ab_liver_lab - kdecay_physical * ab_liver_lab

    # ---- Free antibody, spleen, red marrow, lymph nodes, GI tract ------
    # Supplemental d/dt Ab_i; the GI tract has no antigen (k_nonl = 0).
    d/dt(ab_spleen_unlab) <- -knonlSpleen * ab_spleen_unlab + koff * agab_spleen_unlab +
      fSpleen / vPlasma * ab_plasma_unlab - fSpleen / vSpleen * ab_spleen_unlab + kdecay_physical * ab_spleen_lab
    d/dt(ab_spleen_lab) <- -knonlSpleen * ab_spleen_lab + koff * agab_spleen_lab +
      fSpleen / vPlasma * ab_plasma_lab - fSpleen / vSpleen * ab_spleen_lab - kdecay_physical * ab_spleen_lab
    d/dt(ab_marrow_unlab) <- -knonlMarrow * ab_marrow_unlab + koff * agab_marrow_unlab +
      fMarrow / vPlasma * ab_plasma_unlab - fMarrow / vMarrow * ab_marrow_unlab + kdecay_physical * ab_marrow_lab
    d/dt(ab_marrow_lab) <- -knonlMarrow * ab_marrow_lab + koff * agab_marrow_lab +
      fMarrow / vPlasma * ab_plasma_lab - fMarrow / vMarrow * ab_marrow_lab - kdecay_physical * ab_marrow_lab
    d/dt(ab_lymph_unlab) <- -knonlLymph * ab_lymph_unlab + koff * agab_lymph_unlab +
      fLymph / vPlasma * ab_plasma_unlab - fLymph / vLymph * ab_lymph_unlab + kdecay_physical * ab_lymph_lab
    d/dt(ab_lymph_lab) <- -knonlLymph * ab_lymph_lab + koff * agab_lymph_lab +
      fLymph / vPlasma * ab_plasma_lab - fLymph / vLymph * ab_lymph_lab - kdecay_physical * ab_lymph_lab
    d/dt(ab_gi_unlab) <- fGi / vPlasma * ab_plasma_unlab - fGi / vGi * ab_gi_unlab + kdecay_physical * ab_gi_lab
    d/dt(ab_gi_lab) <- fGi / vPlasma * ab_plasma_lab - fGi / vGi * ab_gi_lab - kdecay_physical * ab_gi_lab

    # ---- Antibody bound to CD45 (Supplemental d/dt AgAb_i) -------------
    d/dt(agab_plasma_unlab) <- knonlPlasma * ab_plasma_unlab - koff * agab_plasma_unlab -
      kdeg_antibody_bound * agab_plasma_unlab + kdecay_physical * agab_plasma_lab
    d/dt(agab_plasma_lab) <- knonlPlasma * ab_plasma_lab - koff * agab_plasma_lab -
      kdeg_antibody_bound * agab_plasma_lab - kdecay_physical * agab_plasma_lab
    d/dt(agab_liver_unlab) <- knonlLiver * ab_liver_unlab - koff * agab_liver_unlab -
      kdeg_antibody_bound * agab_liver_unlab + kdecay_physical * agab_liver_lab
    d/dt(agab_liver_lab) <- knonlLiver * ab_liver_lab - koff * agab_liver_lab -
      kdeg_antibody_bound * agab_liver_lab - kdecay_physical * agab_liver_lab
    d/dt(agab_spleen_unlab) <- knonlSpleen * ab_spleen_unlab - koff * agab_spleen_unlab -
      kdeg_antibody_bound * agab_spleen_unlab + kdecay_physical * agab_spleen_lab
    d/dt(agab_spleen_lab) <- knonlSpleen * ab_spleen_lab - koff * agab_spleen_lab -
      kdeg_antibody_bound * agab_spleen_lab - kdecay_physical * agab_spleen_lab
    d/dt(agab_marrow_unlab) <- knonlMarrow * ab_marrow_unlab - koff * agab_marrow_unlab -
      kdeg_antibody_bound * agab_marrow_unlab + kdecay_physical * agab_marrow_lab
    d/dt(agab_marrow_lab) <- knonlMarrow * ab_marrow_lab - koff * agab_marrow_lab -
      kdeg_antibody_bound * agab_marrow_lab - kdecay_physical * agab_marrow_lab
    d/dt(agab_lymph_unlab) <- knonlLymph * ab_lymph_unlab - koff * agab_lymph_unlab -
      kdeg_antibody_bound * agab_lymph_unlab + kdecay_physical * agab_lymph_lab
    d/dt(agab_lymph_lab) <- knonlLymph * ab_lymph_lab - koff * agab_lymph_lab -
      kdeg_antibody_bound * agab_lymph_lab - kdecay_physical * agab_lymph_lab

    # ---- Degraded antibody (Eger/Houston submodel, Supplemental) -------
    d/dt(ex_unlab) <- kdeg_antibody_unbound * ab_plasma_unlab - kel_extravascular_delay * ex_unlab + kdecay_physical * ex_lab
    d/dt(ex_lab) <- kdeg_antibody_unbound * ab_plasma_lab - kel_extravascular_delay * ex_lab - kdecay_physical * ex_lab
    d/dt(metap_unlab) <- kel_extravascular_delay * ex_unlab - kel_degradation_product * metap_unlab -
      k_metap_metaex1 * metap_unlab + k_metaex1_metap * metaex1_unlab +
      kdeg_antibody_bound * (agab_plasma_unlab + agab_liver_unlab + agab_spleen_unlab +
        agab_marrow_unlab + agab_lymph_unlab) + kdecay_physical * metap_lab
    d/dt(metap_lab) <- kel_extravascular_delay * ex_lab - kel_degradation_product * metap_lab -
      k_metap_metaex1 * metap_lab + k_metaex1_metap * metaex1_lab +
      kdeg_antibody_bound * (agab_plasma_lab + agab_liver_lab + agab_spleen_lab +
        agab_marrow_lab + agab_lymph_lab) - kdecay_physical * metap_lab
    d/dt(metaex1_unlab) <- k_metap_metaex1 * metap_unlab - (k_metaex1_metap + k_metaex1_metaex2) * metaex1_unlab +
      k_metaex2_metaex1 * metaex2_unlab + kdecay_physical * metaex1_lab
    d/dt(metaex1_lab) <- k_metap_metaex1 * metap_lab - (k_metaex1_metap + k_metaex1_metaex2) * metaex1_lab +
      k_metaex2_metaex1 * metaex2_lab - kdecay_physical * metaex1_lab
    d/dt(metaex2_unlab) <- k_metaex1_metaex2 * metaex1_unlab - k_metaex2_metaex1 * metaex2_unlab + kdecay_physical * metaex2_lab
    d/dt(metaex2_lab) <- k_metaex1_metaex2 * metaex1_lab - k_metaex2_metaex1 * metaex2_lab - kdecay_physical * metaex2_lab

    # ---- Cleared from the body (bookkeeping, not a published state) ----
    # lambda_cl is the only route out of the body; accumulating it makes the
    # total antibody-derived mass exactly conserved.
    d/dt(cleared_unlab) <- kel_degradation_product * metap_unlab + kdecay_physical * cleared_lab
    d/dt(cleared_lab) <- kel_degradation_product * metap_lab - kdecay_physical * cleared_lab

    # ========================= Observed signals =========================
    # The paper does not print its data-assignment equations. Each organ's
    # radiolabelled content is taken as its bound plus vascular free labelled
    # antibody (nmol); divide by the labelled dose for the fraction of
    # administered activity, which is not decay corrected, as in Figure 3.
    abMarrow <- agab_marrow_lab + ab_marrow_lab
    abLiver <- agab_liver_lab + ab_liver_lab
    abSpleen <- agab_spleen_lab + ab_spleen_lab
    abLymph <- agab_lymph_lab + ab_lymph_lab

    # Whole-body radiolabelled content: every labelled state not yet excreted.
    abWholeBody <- ab_plasma_lab + ab_liver_lab + ab_spleen_lab + ab_marrow_lab +
      ab_lymph_lab + ab_gi_lab + agab_plasma_lab + agab_liver_lab +
      agab_spleen_lab + agab_marrow_lab + agab_lymph_lab + ex_lab + metap_lab +
      metaex1_lab + metaex2_lab

    # Blood-sample concentration of radiolabelled material (nmol/L): free and
    # leukocyte-bound antibody and degradation product in the main plasma
    # compartment.
    Cc <- (ab_plasma_lab + agab_plasma_lab + metap_lab) / vPlasma

    # Total antibody-derived mass in the system, for the mass-balance check.
    abMassBalance <- abWholeBody + cleared_lab +
      ab_plasma_unlab + ab_liver_unlab + ab_spleen_unlab + ab_marrow_unlab +
      ab_lymph_unlab + ab_gi_unlab + agab_plasma_unlab + agab_liver_unlab +
      agab_spleen_unlab + agab_marrow_unlab + agab_lymph_unlab + ex_unlab +
      metap_unlab + metaex1_unlab + metaex2_unlab + cleared_unlab
  })
}
