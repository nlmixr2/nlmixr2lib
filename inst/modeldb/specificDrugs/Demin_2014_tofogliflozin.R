Demin_2014_tofogliflozin <- function() {
  description <- paste(
    "QSP (semi-mechanistic renal). Tofogliflozin PK/PD model describing oral",
    "absorption from the intestine, first-order degradation of the unbound",
    "drug in plasma, distribution to a peripheral compartment, glomerular",
    "filtration of the unbound drug into the lumen of the kidney's proximal",
    "tubules, and urinary excretion. The luminal drug concentration drives",
    "competitive (Imax = 1) inhibition of the sodium-glucose co-transporters",
    "SGLT1-6 through fixed in vitro IC50 values. For tofogliflozin both active",
    "secretion and reverse reabsorption were estimated to be zero and the",
    "absorption lag was estimated to be zero, so luminal drug is driven by",
    "glomerular filtration alone. Deterministic typical-value model fitted to",
    "study-level mean plasma and urine data; no between-subject variability",
    "and no residual-error model. Parameter values from Demin 2014",
    "Supplementary Table 1.",
    sep = " "
  )
  reference <- paste(
    "Demin O Jr, Yakovleva T, Kolobkov D, Demin O.",
    "Analysis of the efficacy of SGLT2 inhibitors using semi-mechanistic",
    "model. Front Pharmacol. 2014;5:218. doi:10.3389/fphar.2014.00218.",
    sep = " "
  )
  vignette <- "Demin_2014_sglt2_inhibitors"
  paper_specific_parameters <- c("k_secretion_renal", "lagabs", "kreab_renal")
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )
  dosing <- "depot"

  # The kidney proximal-tubule lumen is a mechanistic concentration
  # compartment specific to this renal model; it is not a canonical PK
  # compartment, so it is declared here (see Demin 2014 Table 2 state
  # Drug_lum).
  paper_specific_compartments <- c("kidney_lumen")

  compartmentData <- list(
    depot = list(analyte = "tofogliflozin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tofogliflozin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "tofogliflozin", units = "mg", specimen = "tissue", verified = TRUE),
    kidney_lumen = list(analyte = "tofogliflozin", units = "mg", specimen = "urine", verified = TRUE),
    urine = list(analyte = "tofogliflozin", units = "mg", specimen = "urine", verified = TRUE)
  )

  population <- list(
    species = "human",
    disease_state = paste(
      "Healthy adults and adults with type 2 diabetes. The model was",
      "calibrated against pooled study-level mean plasma concentration and",
      "urinary-recovery data from published single-dose clinical trials",
      "(Demin 2014 Table 3: 24 verification plasma/urine points for",
      "tofogliflozin; no separate multiple-dose validation set was available)."
    ),
    dose_range = "Oral tofogliflozin 20-40 mg single dose (published trial doses used for calibration).",
    data_type = paste(
      "Study-level mean (aggregate) plasma concentration-time and cumulative",
      "urinary-recovery profiles digitised from the literature; no individual",
      "patient data. Fitted in DBSolve Optimum by least squares with 95%",
      "confidence intervals on the estimated parameters."
    ),
    notes = paste(
      "Age, weight, sex and race distributions of the pooled source studies",
      "are not reported. The four physiological parameters (Vplasma, Vlumen,",
      "GFR, Qurine) are shared, fixed literature values common to all five",
      "SGLT2-inhibitor models in Demin 2014. Both secretion and reabsorption",
      "constants were estimated to zero (there was insufficient clinical data",
      "to identify them simultaneously)."
    )
  )

  ini({
    # ---- Physiology: shared fixed literature constants (Demin 2014 Supplementary
    # Table 1, 'General parameters for all compounds') ----
    v_plasma <- fixed(2.75); label("Plasma volume Vplasma (L)") # Suppl. Table 1: Vplasma = 2.75 L (Retzlaff et al., 1969)
    v_lumen <- fixed(0.0171); label("Kidney proximal-tubule lumen volume Vlumen (L)") # Suppl. Table 1: Vlumen = 0.0171 L (calculated; Supplementary 'Kidney proximal tubules lumen volume calculation')
    gfr <- fixed(7.2); label("Glomerular filtration rate GFR (L/h)") # Suppl. Table 1: GFR = 7.2 L/h (= 120 mL/min)
    q_urine <- fixed(0.055); label("Urine formation flux Qurine (L/h)") # Suppl. Table 1: Qurine = 0.055 L/h (= 1.32 L / 24 h, Borghi et al., 1996)

    # ---- Tofogliflozin PK (Demin 2014 Supplementary Table 1, tofogliflozin block) ----
    lfdepot <- fixed(log(0.975)); label("Oral bioavailability F (fraction)") # Suppl. Table 1: F = 0.975, taken from Schwab et al., 2013
    fu <- fixed(0.17); label("Fraction unbound in plasma fup (fraction)") # Suppl. Table 1: fup = 0.17, taken from Schwab et al., 2013
    mw <- fixed(386); label("Molecular weight Mr (g/mol)") # Suppl. Table 1: Mr = 386 g/mol (PubChem CID 46908929)
    lka <- log(0.93); label("Intestinal absorption rate constant kabs (1/h)") # Suppl. Table 1: kabs = 0.93 1/h, fitted
    lagabs <- fixed(0); label("Absorption lag (delay) lagabs (h)") # Suppl. Table 1: lagabs = 0 h, fitted (estimated to zero)
    lkdeg <- log(18.1); label("Plasma degradation rate constant kdeg (1/h)") # Suppl. Table 1: kdeg = 18.1 1/h, fitted
    lq <- log(112); label("Plasma-peripheral exchange flow Qprf (L/h)") # Suppl. Table 1: Qprf = 112 L/h, fitted
    lvp <- log(237); label("Peripheral distribution volume Vdprf (L)") # Suppl. Table 1: Vdprf = 237 L, fitted
    k_secretion_renal <- fixed(0); label("Secretion rate constant from plasma to lumen ksec (1/h)") # Suppl. Table 1: ksec = 0 1/h, fixed (estimated to zero)
    kreab_renal <- fixed(0); label("Reabsorption rate constant from lumen to plasma kreab (1/h)") # Suppl. Table 1: kreab = 0 1/h, fixed (estimated to zero)

    # ---- Tofogliflozin PD: SGLT1-6 inhibition IC50 (fixed in vitro values,
    # Demin 2014 Supplementary Table 1) ----
    ic50_sglt1 <- fixed(7781); label("IC50 for SGLT1 (nM)") # Suppl. Table 1: IC50_sglt1 = 7781 nM, taken (in vitro)
    ic50_sglt2 <- fixed(4.067); label("IC50 for SGLT2 (nM)") # Suppl. Table 1: IC50_sglt2 = 4.067 nM, taken (in vitro)
    ic50_sglt3 <- fixed(19000); label("IC50 for SGLT3 (nM)") # Suppl. Table 1: IC50_sglt3 = 19000 nM, taken (Suzuki et al., 2012)
    ic50_sglt4 <- fixed(7750); label("IC50 for SGLT4 (nM)") # Suppl. Table 1: IC50_sglt4 = 7750 nM, taken (in vitro)
    ic50_sglt5 <- fixed(1770); label("IC50 for SGLT5 (nM)") # Suppl. Table 1: IC50_sglt5 = 1770 nM, taken (in vitro)
    ic50_sglt6 <- fixed(6200); label("IC50 for SGLT6 (nM)") # Suppl. Table 1: IC50_sglt6 = 6200 nM, taken (Suzuki et al., 2012)
  })

  model({
    ka <- exp(lka)
    kdeg <- exp(lkdeg)
    q <- exp(lq)
    vp <- exp(lvp)
    f_depot <- exp(lfdepot)

    # Concentrations (mg/L). cp is the TOTAL plasma concentration; only the
    # unbound fraction fu is filtered, secreted or degraded (Demin 2014
    # Table 1 assumption 2 and the Rdeg/Rgfr/Rsecretion rate equations).
    cp <- central / v_plasma
    cprf <- peripheral1 / vp
    clum <- kidney_lumen / v_lumen

    # Rate equations (Demin 2014 Table 2, R1-R7), written on the amount scale
    # (state = amount in mg). Rdeg = Vplasma*kdeg*fu*cp = kdeg*fu*central;
    # Rsecretion = Vplasma*ksec*fu*cp = ksec*fu*central;
    # Rreabsorption = Vlumen*kreab*clum = kreab*kidney_lumen.
    rabs <- ka * depot
    rdeg <- kdeg * fu * central
    rpls_to_prf <- q * (fu * cp - cprf)
    rgfr <- gfr * fu * cp
    rsec <- k_secretion_renal * fu * central
    rreab <- kreab_renal * kidney_lumen
    rurine <- q_urine * clum

    # Differential equations (Demin 2014 Table 2, D1-D5).
    d/dt(depot) <- -rabs
    d/dt(central) <- rabs - rdeg - rpls_to_prf - rgfr - rsec + rreab
    d/dt(peripheral1) <- rpls_to_prf
    d/dt(kidney_lumen) <- rgfr + rsec - rreab - rurine
    d/dt(urine) <- rurine

    # Oral dose (mg) into the intestine, with bioavailability F. The
    # absorption lag was estimated to zero (Demin 2014 Table 2 D1 initial
    # condition drug_int(t = lagabs) = F*Dose).
    alag(depot) <- lagabs
    f(depot) <- f_depot

    # ---- Outputs ----
    # Total plasma concentration in ng/mL (Demin 2014 Table 2 E1:
    # Drug_plasma_total_ng/ml = Drug_pls * 1e3).
    Cc <- cp * 1000
    # Luminal drug concentration in nM (Table 2 E2:
    # Drug_lumen_nM = Drug_lum / Mr * 1e6).
    clum_nm <- clum / mw * 1e6
    # SGLT1-6 inhibition levels in percent (Table 2 E3:
    # inhibition = 100 * Drug_lumen_nM / (IC50 + Drug_lumen_nM)).
    sglt1_inhibition <- 100 * clum_nm / (ic50_sglt1 + clum_nm)
    sglt2_inhibition <- 100 * clum_nm / (ic50_sglt2 + clum_nm)
    sglt3_inhibition <- 100 * clum_nm / (ic50_sglt3 + clum_nm)
    sglt4_inhibition <- 100 * clum_nm / (ic50_sglt4 + clum_nm)
    sglt5_inhibition <- 100 * clum_nm / (ic50_sglt5 + clum_nm)
    sglt6_inhibition <- 100 * clum_nm / (ic50_sglt6 + clum_nm)
  })
}
