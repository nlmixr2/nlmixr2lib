Niu_2020_birinapant_paclitaxel_qsp <- function() {
  description <- paste(
    "QSP. In vitro (PANC-1 human pancreatic adenocarcinoma cell line).",
    "Multi-scale proteomics-based cell cycle and apoptosis network model of",
    "synergistic birinapant (BRP) and paclitaxel (PTX) interactions (Niu 2020",
    "Fig. 1b, Table 1, Supplementary Tables S3 and S6). Couples a 10-protein",
    "indirect-response signaling network (cIAP1, pNF-kB p65, BAX, Bcl2, IRAK4,",
    "pSTAT3, pJNK, VDAC1, ELYS, and ASPP2, plus feedback/delay states BAX_fb,",
    "ELYS_fb, and ASPP2_2; all normalized to baseline 1) to a six-state cell",
    "cycle and apoptosis model (G0/G1, S, G2/M, mitotically arrested MA,",
    "polyploid PL, and apoptotic Apo) with Gompertz density-dependent inhibition",
    "of G0/G1-to-S progression. Concentration-dependent drug inputs follow the",
    "Michaelis-Menten transformations of Supplementary Table S6 (IC50_B = 3.41",
    "nmol/L on cIAP1, IC50_P = 4.50 nmol/L on ELYS, IC50_BP = 0.11 nmol/L on",
    "pJNK degradation under combined exposure, and dose-independent StiX = 0.960",
    "on IRAK4 under any drug exposure), which reproduce the fitted 100 nmol/L BRP",
    "and 10 nmol/L PTX proteomics responses identically. Default capacity and",
    "mitotic-arrest parameters (Nmax = 7.43, kma0 = 0.0239 1/h, live0 = 2.0e5",
    "cells) are the 6-well plate estimates of Table 1; override with Nmax = 30",
    "and kma0 = 0.0167 1/h for 96-well plate extrapolation (Supplementary Table",
    "S6, Fig. 6). Initial T0 cell-cycle and apoptosis fractions are not tabulated",
    "and were digitised from Fig. 4a-e. Deterministic typical-value model with no",
    "IIV and no reported residual error magnitudes. Companion cell growth kinetic",
    "model: modellib('Niu_2020_birinapant_paclitaxel_growth').",
    sep = " "
  )
  reference <- paste(
    "Niu J, Wang X, Qu J, Mager DE, Straubinger RM. (2020).",
    "Pharmacodynamic modeling of synergistic birinapant/paclitaxel interactions in",
    "pancreatic cancer cells. BMC Cancer 20:1024.",
    "doi:10.1186/s12885-020-07398-9. PMID: 33097020. PMCID: PMC7583190.",
    "Model structure and ODEs: Methods ('Cell cycle and apoptosis model based on",
    "large-scale proteomics analysis'), Fig. 1b, and Supplementary Table S3",
    "(Eqs 4-32). Parameter estimates: Table 1. Concentration-response and 96-well",
    "plate parameter transformations: Supplementary Table S6.",
    sep = " "
  )
  vignette <- "Niu_2020_birinapant_paclitaxel"
  paper_specific_parameters <- c(
    "f_apo_0",
    "f_g0g1_0",
    "f_s_0",
    "pow_bax_ma_apo",
    "pow_bax_bax",
    "pow_pp65_bax",
    "pow_pp65_bcl2",
    "pow_pstat3_bcl2",
    "pow_vdac1_bcl2",
    "pow_ciap1_death_spontaneous",
    "pow_ciap1_ma_apo",
    "pow_elys_elys",
    "pow_elys_g2m_ma",
    "pow_protein_linear",
    "pow_ciap1_pp65",
    "pow_pjnk_pstat3",
    "lkapm0",
    "lk_g2m_ma_basal",
    "lk_ma_pl",
    "sti_irak4",
    "lk_s_phase_g2m",
    "lk_g0g1_s_phase",
    "lk_g2m_g0g1",
    "lfold_cell_capacity"
  )
  units <- list(
    time = "h",
    dosing = "nmol/L",
    concentration = "nmol/L"
  )

  # Static in vitro bath exposures: the 'dose' at time 0 is the medium
  # concentration (nmol/L) placed directly into `birinapant` and/or `paclitaxel`.
  dosing <- c("birinapant", "paclitaxel")

  # Paper-mechanistic states: static drug bath concentrations, 13 normalized
  # protein / feedback / delay states (Eqs 4-16), and 6 cell-cycle / apoptosis
  # cell-count states (Eqs 17-22).
  paper_specific_compartments <- c(
    "birinapant",
    "paclitaxel",
    "ciap1",
    "pp65",
    "bax",
    "bcl2",
    "irak4",
    "pstat3",
    "pjnk",
    "vdac1",
    "elys",
    "aspp2",
    "aspp2_2",
    "bax_fb",
    "elys_fb",
    "g0g1",
    "s_phase",
    "g2m",
    "ma",
    "pl",
    "apo"
  )

  compartmentData <- list(
    birinapant = list(
      analyte = "birinapant",
      units = "nmol/L",
      specimen = "administration site",
      verified = TRUE
    ),
    paclitaxel = list(
      analyte = "paclitaxel",
      units = "nmol/L",
      specimen = "administration site",
      verified = TRUE
    ),
    ciap1 = list(
      analyte = "cIAP1 protein fold-change relative to vehicle control",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    pp65 = list(
      analyte = "phosphorylated NF-kB p65 fold-change relative to vehicle control",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    bax = list(
      analyte = "BAX protein fold-change relative to vehicle control",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    bcl2 = list(
      analyte = "Bcl2 protein fold-change relative to vehicle control",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    irak4 = list(
      analyte = "IRAK4 protein fold-change relative to vehicle control",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    pstat3 = list(
      analyte = "phosphorylated STAT3 fold-change relative to vehicle control",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    pjnk = list(
      analyte = "phosphorylated JNK fold-change relative to vehicle control",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    vdac1 = list(
      analyte = "VDAC1 protein fold-change relative to vehicle control",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    elys = list(
      analyte = "ELYS kinetochore/nucleoporin protein fold-change relative to vehicle control",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    aspp2 = list(
      analyte = "ASPP2 protein fold-change relative to vehicle control",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    aspp2_2 = list(
      analyte = "delayed ASPP2 signaling compartment (ASPP2_2)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    bax_fb = list(
      analyte = "BAX auto-feedback delay compartment (BAX_fb)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    elys_fb = list(
      analyte = "ELYS auto-feedback delay compartment (ELYS_fb)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    g0g1 = list(
      analyte = "PANC-1 cells in G0/G1 cell-cycle phase",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    s_phase = list(
      analyte = "PANC-1 cells in S cell-cycle phase",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    g2m = list(
      analyte = "PANC-1 cells in normal G2/M cell-cycle phase",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ma = list(
      analyte = "mitotically arrested PANC-1 cells (MA)",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    pl = list(
      analyte = "polyploid PANC-1 cells (DNA content > 4N, PL)",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    apo = list(
      analyte = "apoptotic PANC-1 cells (total AnnexinV+ pool, Apo)",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (PANC-1 human pancreatic adenocarcinoma cell line)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    cell_line = "PANC-1 human pancreatic adenocarcinoma (ATCC; KRAS G12D, TP53 R273H, homozygous CDKN2A deletion)",
    system = "6-well plates (surface area 9.5-9.6 cm^2/well, seeded at 2.0e5 cells/well, adhered ~18 h) for IonStar quantitative proteomics (3325 proteins across all samples; 5 representative proteins modeled), Western blots (5 proteins normalized to GAPDH or beta-actin), PI/RNase flow-cytometry cell-cycle analysis (0, 17, 48, 72 h), and AnnexinV/7-AAD apoptosis assay (0-72 h); external qualification on 96-well plate SRB cell-proliferation data (0-120 h)",
    medium = "DMEM with 10% (v/v) FBS, 5% CO2 at 37 C; 0.1% (v/v) DMSO vehicle control",
    disease_state = "Pancreatic adenocarcinoma (in vitro cell line)",
    dose_range = "Proteomics network fitted at 100 nmol/L BRP and/or 10 nmol/L PTX (0-72 h); cell-cycle and apoptosis assays across 50-3000 nmol/L BRP and 5-50 nmol/L PTX; external qualification across 24 BRP/PTX combinations in 96-well plates",
    notes = paste(
      "Sequential estimation: protein interaction network fitted in MATLAB 2018a",
      "(nlinfit), unperturbed control cell cycle/apoptosis fitted in ADAPT5 (MLE),",
      "and protein-to-cell-cycle coupling fitted in MATLAB 2018a (nlinfit).",
      "Table 1 reports parameter point estimates and CV% without IIV or residual",
      "error SD values. Initial T0 cell-cycle and apoptosis fractions are not",
      "tabulated and were digitised from Fig. 4a-e."
    )
  )

  ini({
    # ---- Drug-to-protein effect parameters (Table 1 & Supplementary Table S6) ----
    lic50_brp <- fixed(log(3.41))
    label("Birinapant IC50 for inhibition of cIAP1 synthesis, derived from InhB = 0.967 at 100 nM (nmol/L)") # Supplementary Table S6: IC50,B = 3.41 nM; Table 1: InhB = -0.967 (CV 0.503%)
    lic50_ptx <- fixed(log(4.50))
    label("Paclitaxel IC50 for stimulation of ELYS synthesis, derived from StiP = 2.22 at 10 nM (nmol/L)") # Supplementary Table S6: IC50,P = 4.50 nM; Table 1: StiP = 2.22 (CV 12.2%)
    lic50_bp <- fixed(log(0.11))
    label("Combined BRP+PTX IC50 for inhibition of pJNK degradation, derived from InhB+P = 0.999 at 110 nM (nmol/L)") # Supplementary Table S6: IC50,B+P = 0.11 nM; Table 1: InhB+P = 1.0 (fixed, footnote a,b)
    sti_irak4 <- 0.960
    label("Dose-independent stimulation of IRAK4 synthesis by BRP, PTX, or BRP+PTX, StiX (unitless)") # Table 1 & Supplementary Table S6: StiX = 0.960 (CV 1.76%)

    # ---- Protein turnover rate constants (Table 1, kdeg_i) ----
    lkdeg_ciap1_pp65_bcl2 <- log(0.649)
    label("Shared turnover rate constant for Bcl2, cIAP1, and pNF-kB p65, kdeg (1/h)") # Table 1: kdeg = 0.649 h-1 (CV 16.8%) for Bcl2, cIAP1 and pNF-kB (pp65)
    lkdeg_irak4 <- log(0.127)
    label("Turnover rate constant for IRAK4, kdeg_IRAK4 (1/h)") # Table 1: kdeg = 0.127 h-1 (CV 6.94%) for IRAK4
    lkdeg_pjnk <- log(8.26e-3)
    label("Turnover rate constant for pJNK, kdeg_pJNK (1/h)") # Table 1: kdeg = 8.26e-3 h-1 (CV 38.9%) for pJNK
    lkdeg_pstat3 <- log(3.16e-2)
    label("Turnover rate constant for pSTAT3, kdeg_pSTAT3 (1/h)") # Table 1: kdeg = 3.16e-2 h-1 (CV 46.7%) for pSTAT3
    lkdeg_vdac1 <- log(0.696)
    label("Turnover rate constant for VDAC1, kdeg_VDAC1 (1/h)") # Table 1: kdeg = 0.696 h-1 (CV 165%) for VDAC1
    lkdeg_elys <- log(2.80e-2)
    label("Turnover rate constant for ELYS, kdeg_ELYS (1/h)") # Table 1: kdeg = 2.80e-2 h-1 (CV 9.39%) for ELYS
    lkdeg_aspp2 <- log(0.861)
    label("Turnover rate constant for ASPP2, kdeg_ASPP2 (1/h)") # Table 1: kdeg = 0.861 h-1 (CV 39.3%) for ASPP2
    lkdeg_bax <- log(2.91e-2)
    label("Turnover rate constant for BAX, kdeg_BAX (1/h)") # Table 1: kdeg = 2.91e-2 h-1 (CV 7.41%) for BAX

    # ---- Protein-protein interaction power coefficients (Table 1, gamma_i-j) ----
    pow_ciap1_pp65 <- -0.298
    label("Power coefficient for cIAP1 inhibition of pNF-kB p65 synthesis (unitless)") # Table 1: -0.298 (CV 9.31%), pNF-kB |- cIAP1
    pow_pp65_bax <- 1.85
    label("Power coefficient for pNF-kB p65 activation of BAX synthesis (unitless)") # Table 1: 1.85 (CV 11.0%), BAX <- pNF-kB
    pow_pp65_bcl2 <- 0.768
    label("Power coefficient for pNF-kB p65 activation of Bcl2 synthesis (unitless)") # Table 1: 0.768 (CV 8.36%), BCL2 <- pNF-kB
    pow_protein_linear <- fixed(1.0)
    label("Power coefficient for IRAK4->pSTAT3, pJNK->VDAC1, and ELYS->ASPP2 (unitless)") # Table 1: 1.0 (footnote a: fixed), pSTAT3 <- IRAK4, VDAC1 <- pJNK, ASPP2 <- ELYS
    pow_pstat3_bcl2 <- 1.33
    label("Power coefficient for pSTAT3 activation of Bcl2 synthesis (unitless)") # Table 1: 1.33 (CV 20.9%), BCL2 <- pSTAT3
    pow_vdac1_bcl2 <- -4.16
    label("Power coefficient for VDAC1 inhibition of Bcl2 synthesis (unitless)") # Table 1: -4.16 (CV 8.38%), BCL2 |- VDAC1
    pow_pjnk_pstat3 <- -2.30
    label("Power coefficient for pJNK inhibition of pSTAT3 synthesis (unitless)") # Table 1: -2.30 (CV 30.3%), pSTAT3 |- pJNK
    pow_bax_bax <- -9.55
    label("Power coefficient for BAX self-feedback inhibition of BAX synthesis (unitless)") # Table 1: -9.55 (CV 16.2%), BAX |- BAX
    pow_elys_elys <- -6.10
    label("Power coefficient for ELYS self-feedback inhibition of ELYS synthesis (unitless)") # Table 1: -6.10 (CV 12.6%), ELYS |- ELYS

    # ---- Cell cycle and apoptosis transition parameters (Table 1) ----
    lk_g0g1_s_phase <- log(4.48e-2)
    label("First-order transition rate constant from G0/G1 to S phase, k12 (1/h)") # Table 1: k12 = 4.48e-2 h-1 (CV 8.60%)
    lk_s_phase_g2m <- log(0.129)
    label("First-order transition rate constant from S to G2/M phase, k23 (1/h)") # Table 1: k23 = 0.129 h-1 (CV 7.25%)
    lk_g2m_g0g1 <- log(8.07e-2)
    label("First-order transition rate constant from G2/M to G0/G1 phase, k31 (1/h)") # Table 1: k31 = 8.07e-2 h-1 (CV 5.78%)
    lkdeath_spontaneous <- log(2.18e-3)
    label("Spontaneous apoptosis and apoptotic clearance rate constant, kap (1/h)") # Table 1: kap = 2.18e-3 h-1 (CV 15.6%)
    lk_ma_pl <- log(1.97e-2)
    label("Transition rate constant from mitotically arrested to polyploid and polyploid turnover, kpl (1/h)") # Table 1: kpl = 1.97e-2 h-1 (CV 0.938%)
    lfold_cell_capacity <- log(7.43)
    label("Gompertz cell density capacity fold-increase in 6-well plates, Nmax (unitless)") # Table 1: Nmax = 7.43 (CV 14.6%); Table S6: 30 for 96-well plates
    rbase_cells_total <- fixed(2.0e5)
    label("Initial cell number at study start in 6-well plates, live0 (cells)") # Table 1: live0 = 2.0e5 (fixed), seeding density in 6-well plates

    # ---- Integrated protein-to-cell-cycle coupling parameters (Table 1) ----
    lk_g2m_ma_basal <- log(2.39e-2)
    label("Basal G2/M to mitotically arrested transition rate constant in 6-well plates, kma0 (1/h)") # Table 1: kma0 = 2.39e-2 h-1 (CV 2.01%); Table S6: 1.67e-2 h-1 for 96-well plates
    lkapm0 <- log(0.111)
    label("Basal mitotically arrested to apoptosis transition rate constant, kapm0 (1/h)") # Table 1: kapm0 = 0.111 h-1 (CV 8.22%)
    pow_ciap1_death_spontaneous <- -0.532
    label("Power coefficient for cIAP1 inhibition of kap (unitless)") # Table 1: -0.532 (CV 0.81%), cIAP1 inhibits kap
    pow_ciap1_ma_apo <- -7.72e-2
    label("Power coefficient for cIAP1 inhibition of kapm0 (unitless)") # Table 1: -7.72e-2 (CV 13.7%), cIAP1 inhibits kapm0
    pow_bax_ma_apo <- 0.208
    label("Power coefficient for BAX stimulation of kapm0 (unitless)") # Table 1: 0.208 (CV 45.8%), BAX stimulates kapm0
    pow_elys_g2m_ma <- fixed(3)
    label("Power coefficient for ELYS stimulation of mitotic arrest kma0 (unitless)") # Table 1: 3 (footnote a: fixed), ELYS stimulates kma (printed as kar)

    # ---- Initial T0 cell-cycle and apoptosis fractions (digitised from Fig. 4a-e) ----
    # Not tabulated in Table 1 or Supplementary Table S3; digitised from the T0
    # baseline points of Fig. 4a, 4b, 4c, and 4e (remaining live fraction 0.544 in G2/M).
    f_g0g1_0 <- fixed(0.292)
    label("Initial fraction of live cells in G0/G1 phase; figure-derived (fraction)") # digitised from Fig. 4a at t = 0 h
    f_s_0 <- fixed(0.164)
    label("Initial fraction of live cells in S phase; figure-derived (fraction)") # digitised from Fig. 4b at t = 0 h (gives 0.544 in G2/M, matching Fig. 4c)
    f_apo_0 <- fixed(0.090)
    label("Initial fraction of total cells in apoptotic state; figure-derived (fraction)") # digitised from Fig. 4e at t = 0 h
  })

  model({
    # 1. Back-transformed parameters
    ic50_brp <- exp(lic50_brp)
    ic50_ptx <- exp(lic50_ptx)
    ic50_bp <- exp(lic50_bp)

    kdeg_ciap1 <- exp(lkdeg_ciap1_pp65_bcl2)
    kdeg_pp65 <- kdeg_ciap1
    kdeg_bcl2 <- kdeg_ciap1
    kdeg_irak4 <- exp(lkdeg_irak4)
    kdeg_pjnk <- exp(lkdeg_pjnk)
    kdeg_pstat3 <- exp(lkdeg_pstat3)
    kdeg_vdac1 <- exp(lkdeg_vdac1)
    kdeg_elys <- exp(lkdeg_elys)
    kdeg_aspp2 <- exp(lkdeg_aspp2)
    kdeg_bax <- exp(lkdeg_bax)

    k_g0g1_s_phase <- exp(lk_g0g1_s_phase)
    k_s_phase_g2m <- exp(lk_s_phase_g2m)
    k_g2m_g0g1 <- exp(lk_g2m_g0g1)
    kdeath_spontaneous <- exp(lkdeath_spontaneous)
    k_ma_pl <- exp(lk_ma_pl)
    fold_cell_capacity <- exp(lfold_cell_capacity)
    k_g2m_ma_basal <- exp(lk_g2m_ma_basal)
    kapm0 <- exp(lkapm0)

    # 2. Concentration-dependent drug effects (Supplementary Table S6)
    inh_b <- 0
    if (birinapant > 0) {
      inh_b <- birinapant / (birinapant + ic50_brp)
    }
    sti_p <- 0
    if (paclitaxel > 0) {
      # Table S6: 1 + StiP = 1 / (1 - InhP) with InhP = CP / (CP + IC50,P) => StiP = CP / IC50,P
      sti_p <- paclitaxel / ic50_ptx
    }
    inh_bp <- 0
    if (birinapant > 0 && paclitaxel > 0) {
      c_bp <- birinapant + paclitaxel
      inh_bp <- c_bp / (c_bp + ic50_bp)
    }
    sti_x <- 0
    if (birinapant > 0 || paclitaxel > 0) {
      sti_x <- sti_irak4
    }

    # 3. Static medium drug concentrations
    d/dt(birinapant) <- 0
    d/dt(paclitaxel) <- 0

    # 4. Protein interaction network ODEs (Supplementary Table S3, Eqs 4-16)
    # All proteins normalized to vehicle control baseline = 1 (ksyn = kdeg)
    d/dt(ciap1) <- kdeg_ciap1 * (1 - inh_b) - kdeg_ciap1 * ciap1
    d/dt(pp65) <- kdeg_pp65 * (ciap1^pow_ciap1_pp65) - kdeg_pp65 * pp65
    d/dt(bax) <- kdeg_bax * (pp65^pow_pp65_bax) * (bax_fb^pow_bax_bax) - kdeg_bax * bax
    bcl2_act <- max(pp65^pow_pp65_bcl2, pstat3^pow_pstat3_bcl2)
    d/dt(bcl2) <- kdeg_bcl2 * bcl2_act * (vdac1^pow_vdac1_bcl2) - kdeg_bcl2 * bcl2
    d/dt(irak4) <- kdeg_irak4 * (1 + sti_x) - kdeg_irak4 * irak4
    d/dt(pstat3) <- kdeg_pstat3 * (pjnk^pow_pjnk_pstat3) * (irak4^pow_protein_linear) - kdeg_pstat3 * pstat3
    d/dt(pjnk) <- kdeg_pjnk - kdeg_pjnk * pjnk * (1 - inh_bp)
    d/dt(vdac1) <- kdeg_vdac1 * (pjnk^pow_protein_linear) - kdeg_vdac1 * vdac1
    d/dt(elys) <- kdeg_elys * (1 + sti_p) * (elys_fb^pow_elys_elys) - kdeg_elys * elys
    d/dt(aspp2) <- kdeg_aspp2 * (elys^pow_protein_linear) - kdeg_aspp2 * aspp2
    d/dt(aspp2_2) <- kdeg_aspp2 * aspp2 - kdeg_aspp2 * aspp2_2
    d/dt(bax_fb) <- kdeg_bax * bax - kdeg_bax * bax_fb
    d/dt(elys_fb) <- kdeg_elys * elys - kdeg_elys * elys_fb

    ciap1(0) <- 1
    pp65(0) <- 1
    bax(0) <- 1
    bcl2(0) <- 1
    irak4(0) <- 1
    pstat3(0) <- 1
    pjnk(0) <- 1
    vdac1(0) <- 1
    elys(0) <- 1
    aspp2(0) <- 1
    aspp2_2(0) <- 1
    bax_fb(0) <- 1
    elys_fb(0) <- 1

    # 5. Cell cycle and apoptosis ODEs (Supplementary Table S3, Eqs 17-25)
    live_init <- rbase_cells_total * (1 - f_apo_0)
    f_g2m_0 <- 1 - f_g0g1_0 - f_s_0
    g0g1(0) <- live_init * f_g0g1_0
    s_phase(0) <- live_init * f_s_0
    g2m(0) <- live_init * f_g2m_0
    ma(0) <- 0
    pl(0) <- 0
    apo(0) <- rbase_cells_total * f_apo_0

    live <- g0g1 + s_phase + g2m + ma + pl
    i0 <- log(fold_cell_capacity * live_init) - log(live)

    kma <- 0
    if (elys > 1) {
      kma <- k_g2m_ma_basal * (elys^pow_elys_g2m_ma)
    }
    kapm <- 0
    if (ma > 0) {
      kapm <- kapm0 * aspp2_2 * (ciap1^pow_ciap1_ma_apo) * (bax^pow_bax_ma_apo) / bcl2
    }
    kap_eff <- kdeath_spontaneous * (ciap1^pow_ciap1_death_spontaneous)

    d/dt(g0g1) <- 2 * k_g2m_g0g1 * g2m - k_g0g1_s_phase * g0g1 * i0 - kap_eff * g0g1
    d/dt(s_phase) <- k_g0g1_s_phase * g0g1 * i0 - k_s_phase_g2m * s_phase - kap_eff * s_phase
    d/dt(g2m) <- k_s_phase_g2m * s_phase - k_g2m_g0g1 * g2m - kap_eff * g2m - kma * g2m
    d/dt(ma) <- kma * g2m - kapm * ma - k_ma_pl * ma
    d/dt(pl) <- k_ma_pl * ma - k_ma_pl * pl
    d/dt(apo) <- kap_eff * (g0g1 + s_phase + g2m) + kapm * ma - kdeath_spontaneous * apo

    # 6. Derived outputs (Supplementary Table S3, Eqs 26-32)
    cells_total <- live + apo
    rel_cell_num <- cells_total / rbase_cells_total
    apo_pct <- apo / cells_total * 100
    g0g1_pct <- g0g1 / live * 100
    s_pct <- s_phase / live * 100
    g2m_pct <- (g2m + ma) / live * 100
    pl_pct <- pl / live * 100
  })
}
