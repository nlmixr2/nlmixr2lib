Ghosh_2026_acetaminophen_hepatotoxicity_qsp <- function() {
  description <- paste(
    "QSP (single hepatocyte APAP metabolism and cellular injury). The",
    "cellular-injury ordinary differential equation module of the Ghosh 2026",
    "multiscale, zonation-resolved model of acetaminophen (APAP)-induced liver",
    "injury, extending the Sluka 2016 hepatocyte metabolism network",
    "(Sluka_2016_acetaminophen_hepatocyte). One well-stirred hepatocyte takes",
    "up extracellular APAP (uptake rate ku); intracellular APAP is cleared by",
    "sulfation (consuming the PAPS co-substrate), glucuronidation, and",
    "reversible oxidation to the toxic metabolite NAPQI by three CYP450",
    "isoenzymes (CYP1A2, CYP2E1, CYP3A4, averaged); NAPQI is detoxified by",
    "second-order conjugation with glutathione (GSH, resynthesised to a",
    "turnover steady state) or forms NAPQI-cysteine protein adducts that drive",
    "a four-state hepatocyte health cascade (healthy -> damaged -> lysed, with",
    "logistic regeneration). Time is in seconds and amounts in mol/cell, as in",
    "the source. The spatial multiscale layers of the paper (a patient PBPK",
    "APAP input and a 5,114-cell lobule blood-flow / advection-diffusion",
    "solver that drives the per-hepatocyte extracellular APAP) are not portable",
    "to rxode2 and are not reproduced here: the standalone module is driven by",
    "a user-supplied bolus of APAP into the extracellular pool. The six",
    "chemical states are carried in fmol/cell (an exact algebraic rescaling of",
    "the paper's mol/cell parameters, done inside model(), so the chemical",
    "states and the O(1) cell-state fractions do not span the >=8 orders of",
    "magnitude that rxode2 refuses). Deterministic, no between-subject",
    "variability or residual error. Metabolic zonation is a sensitivity",
    "analysis over these parameters (paper Tables 1-3); the file ships the",
    "non-zonated baseline. The regeneration term uses the Remien 2012",
    "carrying-capacity form 1 - (healthy + damaged); see the vignette Errata",
    "for the verbatim printed form and the sensitivity of peak injury to it.",
    sep = " "
  )
  reference <- paste(
    "Ghosh D, Camara Dit Pinto S, Malka-Markovitz A, Cherkaoui M, Sadeghi R,",
    "Vierling JM, Gallo NR. Multiscale zonation-resolved modeling of",
    "dose-dependent determinants of acetaminophen-induced liver injury.",
    "Front Pharmacol. 2026;17:1789797. doi:10.3389/fphar.2026.1789797.",
    "PMID 42093887. PMCID PMC13139076.",
    "Model equations from Equations 2-11; parameter values from",
    "Supplementary Table S1; the non-zonated baseline values also appear in",
    "Tables 2-3 (0% zonation column).",
    sep = " "
  )
  vignette <- "Ghosh_2026_acetaminophen_hepatotoxicity_qsp"
  units <- list(time = "s", dosing = "fmol", concentration = "fmol/cell")

  # Every ODE state is a paper-mechanistic hepatocyte species or a hepatocyte
  # health-state fraction; none maps onto a canonical PK compartment role.
  # The six metabolic species carry the hep_ prefix of the sibling
  # Sluka_2016_acetaminophen_hepatocyte module; the four health states keep
  # the paper's names (H -> healthy, Z -> damaged, L -> lysed, R ->
  # regenerated).
  paper_specific_compartments <- c(
    "hep_apap_ext",
    "hep_apap",
    "hep_paps",
    "hep_napqi",
    "hep_gsh",
    "hep_napqicys",
    "healthy",
    "damaged",
    "lysed",
    "regenerated"
  )
  paper_specific_parameters <- c(
    "bpaps",
    "dpaps",
    "n_hepatocytes_liver",
    "kcyp1a2",
    "kcyp2e1",
    "kcyp3a4",
    "k_napqi_napqicys",
    "kdamage",
    "kgluc",
    "kconj_napqi_gsh",
    "klyse",
    "krevox",
    "ksulf",
    "rregen",
    "kuptake_hepatocyte"
  )

  # APAP enters the standalone module as a bolus into the extracellular pool
  # (Equation 2, Plobule), from which it is taken up into the cell.
  dosing <- "hep_apap_ext"

  compartmentData <- list(
    hep_apap_ext = list(
      analyte = "acetaminophen (extracellular, available to the hepatocyte)",
      units = "fmol/cell",
      specimen = "tissue",
      verified = TRUE
    ),
    hep_apap = list(
      analyte = "acetaminophen (intracellular)",
      units = "fmol/cell",
      specimen = "tissue",
      verified = TRUE
    ),
    hep_paps = list(
      analyte = "3'-phosphoadenosine 5'-phosphosulfate (PAPS) co-substrate",
      units = "fmol/cell",
      specimen = "tissue",
      verified = TRUE
    ),
    hep_napqi = list(
      analyte = "N-acetyl-p-benzoquinone imine (NAPQI)",
      units = "fmol/cell",
      specimen = "tissue",
      verified = TRUE
    ),
    hep_gsh = list(analyte = "glutathione (reduced)", units = "fmol/cell", specimen = "tissue", verified = TRUE),
    hep_napqicys = list(
      analyte = "NAPQI-cysteine protein adduct",
      units = "fmol/cell",
      specimen = "tissue",
      verified = TRUE
    ),
    healthy = list(
      analyte = "healthy hepatocyte fraction",
      units = "fraction",
      specimen = "tissue",
      verified = TRUE
    ),
    damaged = list(
      analyte = "damaged hepatocyte fraction",
      units = "fraction",
      specimen = "tissue",
      verified = TRUE
    ),
    lysed = list(
      analyte = "lysed (necrotic) hepatocyte fraction",
      units = "fraction",
      specimen = "tissue",
      verified = TRUE
    ),
    regenerated = list(
      analyte = "cumulative regenerated hepatocyte fraction",
      units = "fraction",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human (single hepatocyte; in silico)",
    n_subjects = 0L,
    n_studies = 0L,
    disease_state = paste(
      "Not applicable: a single simulated hepatocyte, not a fit to individual",
      "data. The parent multiscale study used four representative severe",
      "acetaminophen-overdose cases (6.1-27.1 g ingested) from the Remien",
      "et al. 2012 cohort (52 patients) to drive the non-ported PBPK and",
      "lobule blood-flow layers.",
      sep = " "
    ),
    dose_range = paste(
      "Standalone module: a user-supplied bolus of APAP into the extracellular",
      "pool. In the full model the per-hepatocyte extracellular APAP is set by",
      "the PBPK and lobule blood-flow layers for ingested overdoses of",
      "6.1-27.1 g (patients A-D).",
      sep = " "
    ),
    notes = paste(
      "Rate constants from Supplementary Table S1: ku approximated; ks, kG, kN,",
      "bS, kPSH from Reddyhoff et al. 2015 / Reith et al. 2009; CYP1A2/2E1/3A4",
      "rates calculated from Laine et al. 2009 normalised LC/MS activities; kGSH",
      "from Miner and Kissinger 1979; bG, Hmax, r, eta, deltaZ from Remien et al.",
      "2012; dS, dG from Ookhtens 1985 / Aw 1986 / Lauterburg 1984; dC calibrated.",
      "The PAPS and GSH co-substrate pools start at their synthesis/degradation",
      "turnover steady states (bS/dS and bG/dG); bG/dG = 6.88e-15 mol/cell",
      "matches the 6.87e-15 initial GSH tabulated in Table 2 (0% zonation).",
      "The whole-liver hepatocyte count Hmax = 1.6e11 cells (Remien et al. 2012)",
      "scales the lysed fraction to a whole-liver necrotic-cell output. The six",
      "chemical states are carried in fmol/cell (an exact rescaling of the",
      "mol/cell parameters inside model()).",
      sep = " "
    )
  )

  ini({
    kuptake_hepatocyte <- fixed(8.33e-05); label("APAP uptake rate into the hepatocyte (1/s)") # Table S1 'k_u' 8.33e-05 /s (approximated); Table 2 H1 0% zonation 8.33e-05
    ksulf <- fixed(2.62e+09); label("Sulfation rate constant, APAP + PAPS (cell/mol/s)") # Table S1 'k_s' 2.62e+09 cell/mol/s (Reddyhoff 2015); Table 2 H2 0% zonation 2.62e09
    kgluc <- fixed(3.46e-05); label("Glucuronidation rate constant of APAP (1/s)") # Table S1 'k_G' 3.46e-05 /s (Reith 2009; Reddyhoff 2015); Table 2 H3 portal 0% zonation 3.46e-05
    kcyp1a2 <- fixed(2.60e-06); label("CYP1A2 oxidation rate constant of APAP to NAPQI (1/s)") # Table S1 'k_CYP1A2' 2.60e-06 /s (calculated from Laine 2009); Table 3 0% zonation 2.60e-06
    kcyp2e1 <- fixed(2.80e-06); label("CYP2E1 oxidation rate constant of APAP to NAPQI (1/s)") # Table S1 'k_CYP2E1' 2.80e-06 /s (calculated from Laine 2009); Table 3 0% zonation 2.80e-06
    kcyp3a4 <- fixed(5.60e-06); label("CYP3A4 oxidation rate constant of APAP to NAPQI (1/s)") # Table S1 'k_CYP3A4' 5.60e-06 /s (calculated from Laine 2009); Table 3 0% zonation 5.60e-06
    krevox <- fixed(3.65e-07); label("Reverse oxidation rate constant, NAPQI back to APAP (1/s)") # Table S1 'k_N' 3.65e-07 /s (Reddyhoff 2015)
    bpaps <- fixed(3.07e-19); label("Basal PAPS synthesis rate (mol/cell/s)") # Table S1 'b_S' 3.07e-19 (Reddyhoff 2015); printed unit cell/mol/s is a typo for mol/cell/s
    dpaps <- fixed(2.31e-05); label("PAPS degradation rate constant (1/s)") # Table S1 'd_S' 2.31e-05 /s (Ookhtens 1985; Aw 1986; Lauterburg 1984)
    kconj_napqi_gsh <- fixed(1.85e+13); label("NAPQI-GSH conjugation rate constant (cell/mol/s)") # Table S1 'k_GSH' 1.85e+13 cell/mol/s (Miner and Kissinger 1979); Table 2 H6 0% zonation 1.85e13
    k_napqi_napqicys <- fixed(1.27e-03); label("NAPQI-cysteine adduct formation rate constant (1/s)") # Table S1 'k_PSH' 1.27e-03 /s (Reddyhoff 2015); Table 2 H7 0% zonation 1.27e-03
    ksyn_gsh <- fixed(1.59e-19); label("Basal GSH synthesis rate (mol/cell/s)") # Table S1 'b_G' 1.59e-19 mol/cell/s (Remien 2012); Table 2 H5 production 0% zonation 1.59e-19
    kdeg_gsh <- fixed(2.31e-05); label("GSH degradation rate constant (1/s)") # Table S1 'd_G' 2.31e-05 /s (Ookhtens 1985; Aw 1986; Lauterburg 1984)
    kdeg_napqicys <- fixed(3.00e-05); label("NAPQI-cysteine adduct removal rate constant (1/s)") # Table S1 'd_C' 3.00e-05 /s (calibrated)
    rregen <- fixed(1.16e-05); label("Hepatocyte regeneration rate (1/s)") # Table S1 'r' 1.16e-05 /s (Remien 2012)
    kdamage <- fixed(6.02e+08); label("Hepatocyte damage rate by NAPQI-Cys adducts (cell/mol/s)") # Table S1 'eta' 6.02e+08 cell/mol/s (Remien 2012)
    klyse <- fixed(5.79e-05); label("Damaged hepatocyte lysis rate (1/s)") # Table S1 'delta_Z' 5.79e-05 /s (Remien 2012)
    n_hepatocytes_liver <- fixed(1.6e+11); label("Number of hepatocytes in the whole liver (cells)") # Table S1 'H_max' 1.6e+11 cells (Remien 2012); whole-liver scaling of the cell-state fractions
  })

  model({
    # The paper's parameters are in mol/cell units, but the six chemical state
    # amounts (order 1e-14 mol/cell) and the O(1) cell-state fractions then
    # span more than the eight orders of magnitude rxode2 refuses to solve.
    # Carry the six chemical states in fmol/cell instead: with sc = 1e15
    # fmol/mol this is an exact change of variables. First-order rate constants
    # (1/s) are invariant; second-order constants (cell/mol/s) are divided by
    # sc; zero-order syntheses (mol/cell/s) are multiplied by sc.
    sc <- 1e15
    ksulf_f <- ksulf / sc # cell/mol/s -> cell/fmol/s
    kgsh_f <- kconj_napqi_gsh / sc
    kdamage_f <- kdamage / sc
    bpaps_f <- bpaps * sc # mol/cell/s -> fmol/cell/s
    bgsh_f <- ksyn_gsh * sc

    # Pseudo-first-order oxidation rate: the mean of the three CYP450 isoenzyme
    # rate constants (Equations 3 and 5 use (kCYP1A2 + kCYP2E1 + kCYP3A4) *
    # Pin / 3, i.e. the averaged isoform activity). The three isoenzymes
    # together route ~5-10% of APAP to NAPQI (Figure 2).
    kcyp <- (kcyp1a2 + kcyp2e1 + kcyp3a4) / 3

    # Metabolic fluxes (fmol/cell/s).
    flux_uptake <- kuptake_hepatocyte * hep_apap_ext # Eq 2: extracellular -> intracellular
    flux_sulf <- ksulf_f * hep_paps * hep_apap # sulfation (consumes PAPS)
    flux_gluc <- kgluc * hep_apap # glucuronidation
    flux_ox <- kcyp * hep_apap # oxidation APAP -> NAPQI
    flux_revox <- krevox * hep_napqi # reverse oxidation NAPQI -> APAP
    flux_gshbind <- kgsh_f * hep_napqi * hep_gsh # NAPQI + GSH conjugation
    flux_cys <- k_napqi_napqicys * hep_napqi # NAPQI -> NAPQI-Cys adduct

    d/dt(hep_apap_ext) <- -flux_uptake # Eq 2
    d/dt(hep_apap) <- flux_uptake - flux_sulf - flux_gluc - flux_ox + flux_revox # Eq 3
    d/dt(hep_paps) <- -flux_sulf + bpaps_f - dpaps * hep_paps # Eq 4
    d/dt(hep_napqi) <- flux_ox - flux_revox - flux_gshbind - flux_cys # Eq 5
    d/dt(hep_gsh) <- -flux_gshbind + bgsh_f - kdeg_gsh * hep_gsh # Eq 6
    d/dt(hep_napqicys) <- flux_cys - kdeg_napqicys * hep_napqicys # Eq 7

    # Hepatocyte health cascade (fractions). healthy + damaged + lysed is
    # conserved (= 1); regenerated is a cumulative counter of regeneration
    # events. regen is the logistic regeneration term shared by Equations 8,
    # 10 and 11. The carrying-capacity factor uses 1 - (healthy + damaged) =
    # the lysed fraction, per Remien 2012 (the cited source of r, eta, klyse
    # and hmax); the paper prints it as '1 - H + Z' with the inner parentheses
    # dropped. See the vignette Errata for the verbatim form and its effect.
    regen <- rregen * healthy * (1 - (healthy + damaged))
    damage <- kdamage_f * hep_napqicys * healthy
    d/dt(healthy) <- regen - damage # Eq 8
    d/dt(damaged) <- damage - klyse * damaged # Eq 9
    d/dt(lysed) <- klyse * damaged - regen # Eq 10
    d/dt(regenerated) <- regen # Eq 11

    # Co-substrate pools start at their drug-free turnover steady states (in
    # fmol/cell); the cell starts fully healthy. bgsh_f / dgsh = 6.88 fmol/cell
    # reproduces the Table 2 (0% zonation) initial GSH of 6.87e-15 mol/cell.
    hep_paps(0) <- bpaps_f / dpaps # PAPS synthesis/degradation balance
    hep_gsh(0) <- bgsh_f / kdeg_gsh # GSH synthesis/degradation balance
    healthy(0) <- 1

    # Intracellular APAP amount (fmol/cell) is the canonical observation; the
    # remaining chemical states and the cell-state fractions are returned
    # directly by the solver. necrotic_cells scales the lysed fraction to the
    # whole liver with hmax hepatocytes.
    Cc <- hep_apap
    necrotic_cells <- lysed * n_hepatocytes_liver
  })
}
