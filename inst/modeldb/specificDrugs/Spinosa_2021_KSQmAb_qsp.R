Spinosa_2021_KSQmAb_qsp <- function() {
  description <- paste(
    "QSP. Semimechanistic PK / receptor-occupancy (SM-PK/RO) model of the",
    "next-generation anti-NKG2A monoclonal antibody 'KSQ mAb' (KSQ",
    "Therapeutics; no INN) projected to adults with solid tumors. It is the",
    "monalizumab model (calibrated to monalizumab PK in rheumatoid arthritis,",
    "gynecological cancer and SCCHN) with only the NKG2A off-rate changed to",
    "the KSQ mAb value, as the paper assumes identical nonspecific PK. Three compartments (central, peripheral, tumor), IV",
    "dosing into central, first-order nonspecific clearance from central only.",
    "In every compartment the bivalent antibody binds the membrane",
    "NKG2A/CD94 receptor on NK and T cells arm by arm (singly bound on site 1",
    "or site 2, then doubly bound), with a model KD of 25 pM",
    "(100-fold below monalizumab's effective 2.5 nM); receptor is synthesised at a rate set by the steady-state",
    "receptor burden and internalised (with any bound drug) at the free",
    "receptor turnover rate, giving target-mediated drug disposition at low",
    "doses. Amounts in nmol, volumes in L. Deterministic: no IIV and no",
    "residual error were reported. The clinical comparator is",
    "modellib('Spinosa_2021_monalizumab_qsp')."
  )
  reference <- paste(
    "Spinosa P, Musial-Siwek M, Presler M, Betts A, Rosentrater E, Villali J,",
    "Wille L, Zhao Y, McCaughtry T, Subramanian K, Liu H. Quantitative modeling",
    "predicts competitive advantages of a next generation anti-NKG2A monoclonal",
    "antibody over monalizumab for the treatment of cancer. CPT",
    "Pharmacometrics Syst Pharmacol. 2021;10(3):220-229. doi:10.1002/psp4.12592.",
    "Parameters from Supplementary Table S2 (macroparameters) and Table S3",
    "(microconstants); states and equations from Tables S4 and S5."
  )
  vignette <- "Spinosa_2021_anti_nkg2a_qsp"

  # Every state is an AMOUNT in nmol, as in the published equations (Table
  # S5, units nmol/s). Second-order binding divides by the compartment volume
  # (L) so kon in L/nmol acts on concentrations in nM. Doses are IV in mg and
  # f(central) converts mg into nmol.
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
  dosing <- c("central")

  # Free drug in the tumor (tumor_free), free receptor in the tumor
  # (target_tumor), and the three drug-receptor complexes in each compartment:
  # drug bound to one receptor on antibody site 1 (complex_site1*), on site 2
  # (complex_site2*), and to two receptors (complex2*). Table S4 calls these
  # DXX_tum, R_tum, DRX_*, DXR_* and DRR_*.
  paper_specific_compartments <- c(
    "tumor_unbound",
    "target_tumor",
    "complex_site1",
    "complex_site2",
    "complex2",
    "complex_site1_peripheral1",
    "complex_site2_peripheral1",
    "complex2_peripheral1",
    "complex_site1_tumor",
    "complex_site2_tumor",
    "complex2_tumor"
  )

  compartmentData <- list(
    central = list(analyte = "KSQ mAb (free)", units = "nmol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "KSQ mAb (free)", units = "nmol", specimen = "tissue", verified = TRUE),
    tumor_unbound = list(analyte = "KSQ mAb (free)", units = "nmol", specimen = "tumor", verified = TRUE),
    target = list(analyte = "NKG2A/CD94 receptor (free)", units = "nmol", specimen = "whole blood", verified = TRUE),
    target_peripheral1 = list(
      analyte = "NKG2A/CD94 receptor (free)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    target_tumor = list(analyte = "NKG2A/CD94 receptor (free)", units = "nmol", specimen = "tumor", verified = TRUE),
    complex_site1 = list(
      analyte = "KSQ mAb bound to one NKG2A on site 1",
      units = "nmol",
      specimen = "whole blood",
      verified = TRUE
    ),
    complex_site2 = list(
      analyte = "KSQ mAb bound to one NKG2A on site 2",
      units = "nmol",
      specimen = "whole blood",
      verified = TRUE
    ),
    complex2 = list(
      analyte = "KSQ mAb bound to two NKG2A",
      units = "nmol",
      specimen = "whole blood",
      verified = TRUE
    ),
    complex_site1_peripheral1 = list(
      analyte = "KSQ mAb bound to one NKG2A on site 1",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    complex_site2_peripheral1 = list(
      analyte = "KSQ mAb bound to one NKG2A on site 2",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    complex2_peripheral1 = list(
      analyte = "KSQ mAb bound to two NKG2A",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    complex_site1_tumor = list(
      analyte = "KSQ mAb bound to one NKG2A on site 1",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    complex_site2_tumor = list(
      analyte = "KSQ mAb bound to one NKG2A on site 2",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    complex2_tumor = list(
      analyte = "KSQ mAb bound to two NKG2A",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 0L,
    age_range = "adults (not reported)",
    weight_range = "not reported; doses are mg/kg and the published volumes are fixed physiological values",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported",
    disease_state = paste(
      "Projection for adults with solid tumors (generic tumor compartment). No",
      "KSQ mAb clinical data: nonspecific PK is borrowed from the monalizumab",
      "calibration (rheumatoid arthritis, gynecological cancer, SCCHN); KSQ mAb",
      "and monalizumab PK overlaid in Tg32 human-FcRn mice (Table 1)"
    ),
    dose_range = "0.1-1 mg/kg IV (Figure 4); 0.15-0.25 mg/kg for 99% tumor RO (Table 2); 0.001-10 mg/kg in the affinity scans (Figure 3)",
    regions = "not reported",
    notes = paste(
      "A forward projection, not a fit to KSQ mAb data: there is no IIV, no",
      "residual error and no covariate.",
      "Nonspecific disposition (clearance, distribution, volumes) is assumed",
      "identical for monalizumab and the KSQ mAb; only the off-rate differs."
    )
  )

  paper_specific_parameters <- c(
    "tdist12",
    "tdist13",
    "pdist12",
    "n_nk_central",
    "n_nk_peripheral1",
    "n_nk_tumor",
    "f_nk_central",
    "f_nk_peripheral1",
    "f_nk_tumor",
    "n_t_central",
    "n_t_peripheral1",
    "n_t_tumor",
    "f_t_central",
    "f_t_peripheral1",
    "f_t_tumor",
    "rpc_nk_systemic",
    "rpc_t_systemic",
    "rpc_nk_tumor",
    "rpc_t_tumor"
  )

  ini({
    # ---- Volumes (Table S2) ----------------------------------------------
    lvc <- fixed(log(2.5)); label("Volume of central compartment, V_cen,L (L)") # Table S2 V_cen,L = 2.50 L
    lvp <- fixed(log(11)); label("Volume of peripheral compartment, V_per,L (L)") # Table S2 V_per,L = 11 L
    lv_tumor <- fixed(log(0.01)); label("Volume of tumor compartment, V_tum,L (L)") # Table S2 V_tum,L = 0.01 L

    # ---- Nonspecific disposition -----------------------------------------
    # Rate constants are published in 1/s and multiplied by 86400 here so the
    # model runs in days; the published value stays visible inside log().
    lkel <- fixed(log(5.03479e-7 * 86400)); label("First-order nonspecific elimination from central, k_el (1/day)") # Table S3 k_el = 5.03479e-7 1/s (= ln2 / T_half,elim; Table S2 T_half,elim,day = 15.9 day)
    tdist12 <- fixed(11); label("Half-time of drug distribution central to peripheral, T_dist,12 (h)") # Table S2 T_dist,12 = 11 h
    tdist13 <- fixed(11); label("Half-time of drug perfusion central to tumor, T_dist,13 (h)") # Table S2 T_dist,13 = 11 h
    pdist12 <- fixed(0.4); label("Partition coefficient of drug, peripheral to central, P_dist,12 (unitless)") # Table S2 P_dist,12 = 0.4
    kp_tumor <- fixed(0.55); label("Partition coefficient of drug, tumor to central, P_dist,13 (unitless)") # Table S2 P_dist,13 = 0.55; Figure 5 'nominal value = 0.55'

    # ---- NKG2A binding ---------------------------------------------------
    lkon <- fixed(log(0.0012 * 86400)); label("On-rate of drug binding to NKG2A, per antibody arm, k_on (L/nmol/day)") # Table S2 k_on = 0.0012 L/nmol/s
    lkoff <- fixed(log(3.00e-5 * 86400)); label("Off-rate of drug dissociating from NKG2A, per arm, k_off; KSQ mAb (1/day)") # Table S2 k_off = 3.00e-5 1/s (KSQ mAb); KD = koff/kon = 25 pM (Figure 3 caption)
    mw <- fixed(150000); label("Antibody molecular weight (g/mol)") # Not printed; back-solved from C_crit = 0.078 ug/mL (Results) = MW * k_syn,cen / (k_el * V_cen) = MW * 0.52024 nM -> 149,930 g/mol

    # ---- NKG2A receptor burden (Table S2) --------------------------------
    n_nk_central <- fixed(2.15e9); label("Number of NK cells in central compartment, n_NK,cen (cells)") # Table S2 n_NK,cen = 2.15e9
    n_nk_peripheral1 <- fixed(6.95e10); label("Number of NK cells in peripheral compartment, n_NK,per (cells)") # Table S2 n_NK,per = 6.95e10
    n_nk_tumor <- fixed(9.00e5); label("Number of NK cells in tumor compartment, n_NK,tum (cells)") # Table S2 n_NK,tum = 9.00e5
    f_nk_central <- fixed(0.4); label("Fraction of NKG2A+ NK cells in central compartment, f_NKG2A+,NK,cen (fraction)") # Table S2 f_NKG2A+,NK,cen = 0.4
    f_nk_peripheral1 <- fixed(0.4); label("Fraction of NKG2A+ NK cells in peripheral compartment, f_NKG2A+,NK,per (fraction)") # Table S2 f_NKG2A+,NK,per = 0.4
    f_nk_tumor <- fixed(0.55); label("Fraction of NKG2A+ NK cells in tumor compartment, f_NKG2A+,NK,tum (fraction)") # Table S2 f_NKG2A+,NK,tum = 0.55
    n_t_central <- fixed(4.10e9); label("Number of T cells in central compartment, n_T,cen (cells)") # Table S2 n_T,cen = 4.10e9
    n_t_peripheral1 <- fixed(1.33e11); label("Number of T cells in peripheral compartment, n_T,per (cells)") # Table S2 n_T,per = 1.33e11
    n_t_tumor <- fixed(5.00e6); label("Number of T cells in tumor compartment, n_T,tum (cells)") # Table S2 n_T,tum = 5.00e6
    f_t_central <- fixed(0.05); label("Fraction of NKG2A+ T cells in central compartment, f_NKG2A+,T,cen (fraction)") # Table S2 f_NKG2A+,T,cen = 0.05
    f_t_peripheral1 <- fixed(0.05); label("Fraction of NKG2A+ T cells in peripheral compartment, f_NKG2A+,T,per (fraction)") # Table S2 f_NKG2A+,T,per = 0.05
    f_t_tumor <- fixed(0.15); label("Fraction of NKG2A+ T cells in tumor compartment, f_NKG2A+,T,tum (fraction)") # Table S2 f_NKG2A+,T,tum = 0.15
    rpc_nk_systemic <- fixed(2.50e4); label("NKG2A expression on systemic NK cells, exp_NK,sys (receptors/cell)") # Table S2 exp_NK,sys = 2.50e4
    rpc_t_systemic <- fixed(2.50e4); label("NKG2A expression on systemic T cells, exp_T,sys (receptors/cell)") # Table S2 exp_T,sys = 2.50e4
    rpc_nk_tumor <- fixed(8.00e4); label("NKG2A expression on tumor-infiltrating NK cells, exp_NK,tum (receptors/cell)") # Table S2 exp_NK,tum = 8.00e4
    rpc_t_tumor <- fixed(8.00e4); label("NKG2A expression on tumor-infiltrating T cells, exp_T,tum (receptors/cell)") # Table S2 exp_T,tum = 8.00e4
    thalf_nkg2a <- fixed(13); label("Half-life of NKG2A (free and drug-bound), T_half,NKG2A (h)") # Table S2 T_half,NKG2A = 13 h; Results 'nominal value of 13 h'
  })

  model({
    n_avogadro <- 6.02214076e23

    vc <- exp(lvc)
    vp <- exp(lvp)
    v_tumor <- exp(lv_tumor)
    kel <- exp(lkel)
    kon <- exp(lkon)
    koff <- exp(lkoff)
    kd <- koff / kon

    # Table S3 microconstants (time base converted from s to day)
    kint <- log(2) / thalf_nkg2a * 24
    kdist12 <- log(2) / tdist12 * 24
    kdist13 <- log(2) / tdist13 * 24
    k12 <- kdist12 * pdist12 / (pdist12 + vc / vp)
    k21 <- kdist12 / (1 + pdist12 * vp / vc)
    k13 <- kdist13 * kp_tumor / (kp_tumor + vc / v_tumor)
    k31 <- kdist13 / (1 + kp_tumor * v_tumor / vc)

    # Receptor synthesis (nmol/day) from the steady-state receptor burden
    ksyn_central <- kint *
      (f_nk_central * n_nk_central * rpc_nk_systemic + f_t_central * n_t_central * rpc_t_systemic) *
      1e9 /
      n_avogadro
    ksyn_peripheral1 <- kint *
      (f_nk_peripheral1 * n_nk_peripheral1 * rpc_nk_systemic + f_t_peripheral1 * n_t_peripheral1 * rpc_t_systemic) *
      1e9 /
      n_avogadro
    ksyn_tumor <- kint *
      (f_nk_tumor * n_nk_tumor * rpc_nk_tumor + f_t_tumor * n_t_tumor * rpc_t_tumor) *
      1e9 /
      n_avogadro

    target(0) <- ksyn_central / kint
    target_peripheral1(0) <- ksyn_peripheral1 / kint
    target_tumor(0) <- ksyn_tumor / kint

    # Table S5. Each antibody arm binds independently (on-rate kon per arm);
    # the doubly bound complex dissociates through either arm (2 * koff) and,
    # as printed, is internalised at 2 * kint.
    d/dt(central) <- k21 * peripheral1 + k31 * tumor_unbound + koff * (complex_site1 + complex_site2) -
      2 * kon / vc * target * central - (k12 + k13 + kel) * central
    d/dt(target) <- ksyn_central + koff * (complex_site1 + complex_site2 + 2 * complex2) -
      kon / vc * target * (2 * central + complex_site1 + complex_site2) - kint * target
    d/dt(complex_site1) <- koff * (complex2 - complex_site1) + kon / vc * target * (central - complex_site1) -
      kint * complex_site1
    d/dt(complex_site2) <- koff * (complex2 - complex_site2) + kon / vc * target * (central - complex_site2) -
      kint * complex_site2
    d/dt(complex2) <- kon / vc * target * (complex_site1 + complex_site2) - 2 * (koff + kint) * complex2

    d/dt(peripheral1) <- k12 * central + koff * (complex_site1_peripheral1 + complex_site2_peripheral1) -
      2 * kon / vp * target_peripheral1 * peripheral1 - k21 * peripheral1
    d/dt(target_peripheral1) <- ksyn_peripheral1 +
      koff * (complex_site1_peripheral1 + complex_site2_peripheral1 + 2 * complex2_peripheral1) -
      kon / vp * target_peripheral1 * (2 * peripheral1 + complex_site1_peripheral1 + complex_site2_peripheral1) -
      kint * target_peripheral1
    d/dt(complex_site1_peripheral1) <- koff * (complex2_peripheral1 - complex_site1_peripheral1) +
      kon / vp * target_peripheral1 * (peripheral1 - complex_site1_peripheral1) - kint * complex_site1_peripheral1
    d/dt(complex_site2_peripheral1) <- koff * (complex2_peripheral1 - complex_site2_peripheral1) +
      kon / vp * target_peripheral1 * (peripheral1 - complex_site2_peripheral1) - kint * complex_site2_peripheral1
    d/dt(complex2_peripheral1) <- kon / vp * target_peripheral1 * (complex_site1_peripheral1 + complex_site2_peripheral1) -
      2 * (koff + kint) * complex2_peripheral1

    d/dt(tumor_unbound) <- k13 * central + koff * (complex_site1_tumor + complex_site2_tumor) -
      2 * kon / v_tumor * target_tumor * tumor_unbound - k31 * tumor_unbound
    d/dt(target_tumor) <- ksyn_tumor + koff * (complex_site1_tumor + complex_site2_tumor + 2 * complex2_tumor) -
      kon / v_tumor * target_tumor * (2 * tumor_unbound + complex_site1_tumor + complex_site2_tumor) - kint * target_tumor
    d/dt(complex_site1_tumor) <- koff * (complex2_tumor - complex_site1_tumor) +
      kon / v_tumor * target_tumor * (tumor_unbound - complex_site1_tumor) - kint * complex_site1_tumor
    d/dt(complex_site2_tumor) <- koff * (complex2_tumor - complex_site2_tumor) +
      kon / v_tumor * target_tumor * (tumor_unbound - complex_site2_tumor) - kint * complex_site2_tumor
    d/dt(complex2_tumor) <- kon / v_tumor * target_tumor * (complex_site1_tumor + complex_site2_tumor) -
      2 * (koff + kint) * complex2_tumor

    # Dose in mg -> nmol
    f(central) <- 1e6 / mw

    # Free antibody in plasma (ug/mL)
    Cc <- central / vc * mw / 1e6

    # Receptor occupancy (%): receptors carrying drug over all receptors; a
    # doubly bound antibody occupies two receptors.
    central_bound <- complex_site1 + complex_site2 + 2 * complex2
    peripheral1_bound <- complex_site1_peripheral1 + complex_site2_peripheral1 + 2 * complex2_peripheral1
    tumor_bound <- complex_site1_tumor + complex_site2_tumor + 2 * complex2_tumor
    ro_central <- 100 * central_bound / (target + central_bound)
    ro_peripheral1 <- 100 * peripheral1_bound / (target_peripheral1 + peripheral1_bound)
    ro_tumor <- 100 * tumor_bound / (target_tumor + tumor_bound)
  })
}
