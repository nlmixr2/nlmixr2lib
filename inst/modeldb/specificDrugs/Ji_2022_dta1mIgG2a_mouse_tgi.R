Ji_2022_dta1mIgG2a_mouse_tgi <- function() {
  description <- paste(
    "Preclinical (mouse, Colon26 syngeneic tumor model). Coupled",
    "one-compartment linear plus Michaelis-Menten PK model and",
    "four-compartment Simeoni-type exponential tumor growth inhibition (TGI)",
    "model for the anti-murine GITR surrogate antibody DTA-1.mIgG2a following",
    "single IV dosing (0.3-15 mg/kg PK; vehicle, 0.3, and 1 mg/kg TGI;",
    "Phoenix NLME 1.3; Ji 2022 Tables S2 and S4, Figures S1, S2, 1, and 3)."
  )
  reference <- paste(
    "Ji Y, Knee D, Chen X, Dang A, Mataraza J, Wolf B, Sy SKB.",
    "Model-informed drug development for immuno-oncology agonistic anti-GITR",
    "antibody GWN323: Dose selection based on MABEL and biologically active",
    "dose. Clin Transl Sci. 2022;15(9):2218-2229. doi:10.1111/cts.13355.",
    "Mouse PK parameters from Supporting Information Table S2 and Figure S1;",
    "tumor kinetic ODEs and parameters from Figure S2 and Table S4;",
    "fitted PK and TGI curves in Figures 1 and 3.",
    sep = " "
  )
  vignette <- "Ji_2022_gwn323"
  units <- list(time = "h", dosing = "ug", concentration = "ug/mL")

  covariateData <- list()

  compartmentData <- list(
    central        = list(analyte = "DTA-1.mIgG2a", units = "ug", specimen = "serum", verified = TRUE),
    cycling_cells  = list(analyte = "proliferating tumor cells x1", units = "mm^3", specimen = "tumor", verified = TRUE),
    damaged_cells1 = list(analyte = "damaged tumor cells x2", units = "mm^3", specimen = "tumor", verified = TRUE),
    damaged_cells2 = list(analyte = "damaged tumor cells x3", units = "mm^3", specimen = "tumor", verified = TRUE),
    damaged_cells3 = list(analyte = "damaged tumor cells x4", units = "mm^3", specimen = "tumor", verified = TRUE)
  )

  population <- list(
    species        = "mouse (Colon26 syngeneic tumor model)",
    n_subjects     = NA_integer_,
    n_studies      = 1L,
    disease_state  = "Colon26 syngeneic murine tumor model",
    dose_range     = "Single IV dose of 0.3, 1, 3, 5, 10, or 15 mg/kg DTA-1.mIgG2a for PK (pooled mean per dose group, 6 mice/group); vehicle, 0.3, and 1 mg/kg for TGI",
    notes          = paste(
      "Blood samples from 6 mice per dose group were pooled at 1 h, 24 h,",
      "4 days, 7 days, and 14 days post-dose (LC-MS/MS LLOQ 0.1 ug/mL);",
      "concentrations after day 7 were excluded due to ADA formation.",
      "Tumor sizes were measured 3x/week and calculated as (length * width^2)/2.",
      "A 25 g reference mouse weight is implied by Table S3 allometric scaling",
      "(human V 5040 mL / mouse V 1.8 mL = 2800 = 70 kg / 0.025 kg).",
      "Fitted to mean profiles in Phoenix NLME 1.3 (no BSV)."
    )
  )

  ini({
    # One-compartment linear + Michaelis-Menten PK parameters (Table S2).
    # Note: Table S2 prints Vmax units as ug/mL/h, which is a typographic unit
    # error; dimensional analysis, Fig. 1, Fig. 2 AUCinf, and Table S3 exponent
    # 0.75 confirm Vmax is in mass/time (0.38 ug/h).
    lvc   <- log(1.80);   label("Central volume of distribution V (mL)") # Table S2: V = 1.80 +/- 0.12 mL (CV 6.53%)
    lcl   <- log(0.0082); label("Linear clearance CL (mL/h)") # Table S2: CL = 0.0082 +/- 0.003 mL/h (CV 36.55%)
    lkm   <- log(2.17);   label("Michaelis-Menten constant Km (ug/mL)") # Table S2: Km = 2.17 +/- 1.42 ug/mL (CV 65.50%)
    lvmax <- log(0.38);   label("Maximum saturable elimination rate Vmax (ug/h)") # Table S2: Vmax = 0.38 +/- 0.13 (printed ug/mL/h; verified ug/h)

    # Four-compartment Simeoni-type exponential TGI parameters (Table S4, Fig S2).
    ltumor_exp_growth <- log(0.0059); label("Exponential tumor growth rate constant kng (1/h)") # Table S4: Kng = 0.0059 +/- 0.00069 1/h (CV 11.66%)
    ldamage_transit  <- log(0.012);  label("Damaged tumor cell transit rate constant k1 (1/h)") # Table S4: k1 = 0.012 +/- 0.0086 1/h (CV 71.73%)
    ldrug_slope      <- log(0.0078); label("Second-order tumor death potency constant k2 (mL/(ug*h))") # Table S4: k2 = 0.0078 +/- 0.0024 1/(h*ug/mL) (CV 31.01%)
    lrbase_tumor    <- log(146);    label("Initial tumor volume at baseline w0 (mm^3)") # Table S4: w0 = 146 +/- 25.05 mm^3 (CV 17.20%)

    # Residual errors (Table S2 does not report PK residual error; Table S4
    # reports additive tumor-volume SD stdev0 = 98.02 mm^3).
    addSd           <- fixed(0); label("Additive residual error on serum DTA-1.mIgG2a; not reported (ug/mL)") # Table S2: PK residual SD not reported
    addSd_tumor_vol <- 98.02;    label("Additive residual error on tumor volume stdev0 (mm^3)") # Table S4: stdev0 = 98.02 +/- 7.02 mm^3 (CV 7.16%)
  })

  model({
    vc   <- exp(lvc)
    cl   <- exp(lcl)
    km   <- exp(lkm)
    vmax <- exp(lvmax)

    tumorExpGrowth <- exp(ltumor_exp_growth)
    damageTransit  <- exp(ldamage_transit)
    drugSlope      <- exp(ldrug_slope)
    rbase_tumor    <- exp(lrbase_tumor)

    # One-compartment PK with parallel linear and Michaelis-Menten elimination
    # (Figure S1; dose in ug, volume in mL -> Cc in ug/mL).
    Cc <- central / vc
    d/dt(central) <- -(cl / vc) * central - vmax * Cc / (km + Cc)

    # Four-compartment exponential-growth Simeoni TGI model (Figure S2):
    # dx1/dt = kng * x1 - k2 * C * x1; x1(0) = w0, x2(0) = x3(0) = x4(0) = 0.
    cycling_cells(0) <- rbase_tumor
    d/dt(cycling_cells)  <- tumorExpGrowth * cycling_cells - drugSlope * Cc * cycling_cells
    d/dt(damaged_cells1) <- drugSlope * Cc * cycling_cells - damageTransit * damaged_cells1
    d/dt(damaged_cells2) <- damageTransit * (damaged_cells1 - damaged_cells2)
    d/dt(damaged_cells3) <- damageTransit * (damaged_cells2 - damaged_cells3)

    tumor_vol <- cycling_cells + damaged_cells1 + damaged_cells2 + damaged_cells3

    Cc        ~ add(addSd)
    tumor_vol ~ add(addSd_tumor_vol)
  })
}
