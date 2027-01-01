Demin_2014_empagliflozin <- function() {
  description <- paste(
    "QSP (semi-mechanistic renal). Empagliflozin PK/PD model describing oral",
    "absorption from the intestine with an absorption lag, first-order",
    "degradation of the unbound drug in plasma, glomerular filtration of the",
    "unbound drug into the lumen of the kidney's proximal tubules, active",
    "secretion from plasma to the lumen, and urinary excretion. The luminal",
    "drug concentration drives competitive (Imax = 1) inhibition of the",
    "sodium-glucose co-transporters SGLT1-6 through fixed in vitro IC50",
    "values. Empagliflozin uses a one-compartment plasma disposition (no",
    "peripheral compartment, chosen by AIC) and reverse reabsorption from the",
    "lumen was estimated to be zero; non-zero active secretion carries the",
    "drug into the lumen. Deterministic typical-value model fitted to",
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
    depot = list(analyte = "empagliflozin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "empagliflozin", units = "mg", specimen = "plasma", verified = TRUE),
    kidney_lumen = list(analyte = "empagliflozin", units = "mg", specimen = "urine", verified = TRUE),
    urine = list(analyte = "empagliflozin", units = "mg", specimen = "urine", verified = TRUE)
  )

  population <- list(
    species = "human",
    disease_state = paste(
      "Healthy adults and adults with type 2 diabetes. The model was",
      "calibrated and validated against pooled study-level mean plasma",
      "concentration and urinary-recovery data from published single- and",
      "multiple-dose clinical trials (Demin 2014 Table 3: 158 verification",
      "and 240 validation plasma/urine points for empagliflozin)."
    ),
    dose_range = "Oral empagliflozin 1-100 mg single dose and 2.5-100 mg once daily (published trial doses used for calibration and validation).",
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
      "SGLT2-inhibitor models in Demin 2014. Bioavailability is apparent",
      "(taken for rats from Grempler et al., 2012)."
    )
  )

  ini({
    # ---- Physiology: shared fixed literature constants (Demin 2014 Supplementary
    # Table 1, 'General parameters for all compounds') ----
    v_plasma <- fixed(2.75); label("Plasma volume Vplasma (L)") # Suppl. Table 1: Vplasma = 2.75 L (Retzlaff et al., 1969)
    v_lumen <- fixed(0.0171); label("Kidney proximal-tubule lumen volume Vlumen (L)") # Suppl. Table 1: Vlumen = 0.0171 L (calculated; Supplementary 'Kidney proximal tubules lumen volume calculation')
    gfr <- fixed(7.2); label("Glomerular filtration rate GFR (L/h)") # Suppl. Table 1: GFR = 7.2 L/h (= 120 mL/min)
    q_urine <- fixed(0.055); label("Urine formation flux Qurine (L/h)") # Suppl. Table 1: Qurine = 0.055 L/h (= 1.32 L / 24 h, Borghi et al., 1996)

    # ---- Empagliflozin PK (Demin 2014 Supplementary Table 1, empagliflozin block) ----
    lfdepot <- fixed(log(0.332)); label("Oral bioavailability (apparent) F (fraction)") # Suppl. Table 1: F = 0.332, taken as for rats from Grempler et al., 2012
    fu <- fixed(0.1485); label("Fraction unbound in plasma fup (fraction)") # Suppl. Table 1: fup = 0.1485, taken (Macha et al., 2014a,b)
    mw <- fixed(450.9); label("Molecular weight Mr (g/mol)") # Suppl. Table 1: Mr = 450.9 g/mol (PubChem CID 11949646)
    lka <- log(0.178); label("Intestinal absorption rate constant kabs (1/h)") # Suppl. Table 1: kabs = 0.178 1/h, fitted
    lagabs <- 0.21; label("Absorption lag (delay) lagabs (h)") # Suppl. Table 1: lagabs = 0.21 h, fitted
    lkdeg <- log(5.37); label("Plasma degradation rate constant kdeg (1/h)") # Suppl. Table 1: kdeg = 5.37 1/h, fitted
    k_secretion_renal <- 2.44; label("Secretion rate constant from plasma to lumen ksec (1/h)") # Suppl. Table 1: ksec = 2.44 1/h, fitted
    kreab_renal <- fixed(0); label("Reabsorption rate constant from lumen to plasma kreab (1/h)") # Suppl. Table 1: kreab = 0 1/h, fixed (estimated to zero)

    # ---- Empagliflozin PD: SGLT1-6 inhibition IC50 (fixed in vitro values,
    # Demin 2014 Supplementary Table 1) ----
    ic50_sglt1 <- fixed(4700); label("IC50 for SGLT1 (nM)") # Suppl. Table 1: IC50_sglt1 = 4700 nM, taken (in vitro)
    ic50_sglt2 <- fixed(3.35); label("IC50 for SGLT2 (nM)") # Suppl. Table 1: IC50_sglt2 = 3.35 nM, taken (in vitro)
    ic50_sglt3 <- fixed(62000); label("IC50 for SGLT3 (nM)") # Suppl. Table 1: IC50_sglt3 = 62000 nM, taken (Suzuki et al., 2012)
    ic50_sglt4 <- fixed(6600); label("IC50 for SGLT4 (nM)") # Suppl. Table 1: IC50_sglt4 = 6600 nM, taken (in vitro)
    ic50_sglt5 <- fixed(605); label("IC50 for SGLT5 (nM)") # Suppl. Table 1: IC50_sglt5 = 605 nM, taken (in vitro)
    ic50_sglt6 <- fixed(1550); label("IC50 for SGLT6 (nM)") # Suppl. Table 1: IC50_sglt6 = 1550 nM, taken (Suzuki et al., 2012)
  })

  model({
    ka <- exp(lka)
    kdeg <- exp(lkdeg)
    f_depot <- exp(lfdepot)

    # Concentrations (mg/L). cp is the TOTAL plasma concentration; only the
    # unbound fraction fu is filtered, secreted or degraded (Demin 2014
    # Table 1 assumption 2 and the Rdeg/Rgfr/Rsecretion rate equations).
    cp <- central / v_plasma
    clum <- kidney_lumen / v_lumen

    # Rate equations (Demin 2014 Table 2, R1-R7), written on the amount scale
    # (state = amount in mg). Rdeg = Vplasma*kdeg*fu*cp = kdeg*fu*central;
    # Rsecretion = Vplasma*ksec*fu*cp = ksec*fu*central;
    # Rreabsorption = Vlumen*kreab*clum = kreab*kidney_lumen.
    rabs <- ka * depot
    rdeg <- kdeg * fu * central
    rgfr <- gfr * fu * cp
    rsec <- k_secretion_renal * fu * central
    rreab <- kreab_renal * kidney_lumen
    rurine <- q_urine * clum

    # Differential equations (Demin 2014 Table 2, D1-D5; one-compartment plasma,
    # so no peripheral compartment).
    d/dt(depot) <- -rabs
    d/dt(central) <- rabs - rdeg - rgfr - rsec + rreab
    d/dt(kidney_lumen) <- rgfr + rsec - rreab - rurine
    d/dt(urine) <- rurine

    # Oral dose (mg) into the intestine, with bioavailability F and the
    # absorption lag (Demin 2014 Table 2 D1 initial condition
    # drug_int(t = lagabs) = F*Dose).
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
