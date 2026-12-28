Ji_2022_gwn323_human_tgi <- function() {
  description <- paste(
    "Translational allometric projection (human, 70 kg adult; scaled from",
    "Colon26 mouse DTA-1.mIgG2a model). Coupled one-compartment linear plus",
    "Michaelis-Menten PK model and four-compartment Simeoni-type exponential",
    "tumor growth inhibition (TGI) model for GWN323 used to project the",
    "first-in-human MABEL (3-10 mg Q3W IV) and biologically active dose",
    "(350 mg Q3W IV; Ji 2022 Tables S3 and S5, Figures 4 and S3). PK is",
    "allometrically scaled from 25 g mouse to 70 kg human and tumor death",
    "potency k2 is divided by the 43-fold mouse-to-human GITR KD ratio."
  )
  reference <- paste(
    "Ji Y, Knee D, Chen X, Dang A, Mataraza J, Wolf B, Sy SKB.",
    "Model-informed drug development for immuno-oncology agonistic anti-GITR",
    "antibody GWN323: Dose selection based on MABEL and biologically active",
    "dose. Clin Transl Sci. 2022;15(9):2218-2229. doi:10.1111/cts.13355.",
    "Allometrically scaled human PK parameters from Supporting Information",
    "Table S3; affinity-scaled human tumor kinetic parameters from Table S5",
    "(with w0 carried from Table S4); simulated profiles in Figures 4 and S3.",
    sep = " "
  )
  vignette <- "Ji_2022_gwn323"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  covariateData <- list()

  compartmentData <- list(
    central        = list(analyte = "GWN323", units = "mg", specimen = "serum", verified = TRUE),
    cycling_cells  = list(analyte = "proliferating tumor cells x1", units = "mm^3", specimen = "tumor", verified = TRUE),
    damaged_cells1 = list(analyte = "damaged tumor cells x2", units = "mm^3", specimen = "tumor", verified = TRUE),
    damaged_cells2 = list(analyte = "damaged tumor cells x3", units = "mm^3", specimen = "tumor", verified = TRUE),
    damaged_cells3 = list(analyte = "damaged tumor cells x4", units = "mm^3", specimen = "tumor", verified = TRUE)
  )

  population <- list(
    species        = "human (70 kg adult allometric projection from Colon26 mouse)",
    n_subjects     = NA_integer_,
    n_studies      = 1L,
    weight_median  = "70 kg",
    disease_state  = "projected cancer patient population (pre-FIH translational dose projection)",
    dose_range     = "3.5-900 mg Q3W IV (MABEL 3-10 mg Q3W; biologically active dose 350 mg Q3W)",
    notes          = paste(
      "Deterministic pre-FIH forward projection scaled from the mouse",
      "DTA-1.mIgG2a model (Ji_2022_dta1mIgG2a_mouse_tgi). Allometry assumes",
      "25 g mouse to 70 kg human (weight ratio 2800): exponents 1.0 (V),",
      "0.85 (CL), 0.75 (Vmax), and 0 (Km). Tumor potency k2 is divided by 43",
      "to reflect in-vitro GITR binding KD of 0.1 nM (mouse DTA-1.mIgG2a) vs",
      "4.3 nM (human GWN323), yielding projected human TSC = 32 ug/mL.",
      "All parameters are held constant (projected, not fitted to human data)."
    )
  )

  ini({
    # Allometrically scaled human PK parameters (Table S3; converted from
    # mL, mL/h, and ug/h to L, L/h, and mg/h so clinical doses are in mg and
    # Cc = central / vc is in mg/L = ug/mL).
    lvc   <- fixed(log(5.04));   label("Projected human central volume of distribution V (L)") # Table S3: 5040 mL = 5.04 L (mouse 1.8 mL * 2800^1)
    lcl   <- fixed(log(0.007));  label("Projected human linear clearance CL (L/h)") # Table S3: 7 mL/h = 0.007 L/h (mouse 0.0082 mL/h * 2800^0.85)
    lkm   <- fixed(log(2.17));   label("Michaelis-Menten constant Km (ug/mL)") # Table S3: 2.17 ug/mL (exponent 0, unscaled)
    lvmax <- fixed(log(0.1478)); label("Projected human maximum saturable elimination rate Vmax (mg/h)") # Table S3: 147.8 ug/h = 0.1478 mg/h (printed ug/mL/h; verified mass/h from Fig 4, Fig S3, and 0.75 allometry)

    # Projected human four-compartment Simeoni-type TGI parameters (Table S5,
    # with w0 carried unchanged from Table S4 per Results).
    ltumor_exp_growth <- fixed(log(0.0059));  label("Projected exponential tumor growth rate constant kng (1/h)") # Table S5: 0.0059 1/h (not scaled from mouse)
    ldamage_transit  <- fixed(log(0.012));   label("Projected damaged tumor cell transit rate constant k1 (1/h)") # Table S5: 0.012 1/h (not scaled from mouse)
    ldrug_slope      <- fixed(log(0.00018)); label("Projected human tumor death potency constant k2 (mL/(ug*h))") # Table S5: 0.00018 1/(h*ug/mL) (mouse 0.0078 / 43)
    lrbase_tumor    <- fixed(log(146));     label("Initial tumor volume at baseline w0 (mm^3)") # Table S4 and Results: w0 = 146 mm^3 assumed equal to mouse

    # Deterministic projection: residual errors set to zero.
    addSd           <- fixed(0); label("Additive residual error on serum GWN323; not reported (ug/mL)") # Table S3: deterministic projection
    addSd_tumor_vol <- fixed(0); label("Additive residual error on tumor volume; not reported (mm^3)") # Table S5: deterministic projection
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
    # (Table S3; dose in mg, volume in L -> Cc in mg/L = ug/mL).
    Cc <- central / vc
    d/dt(central) <- -(cl / vc) * central - vmax * Cc / (km + Cc)

    # Four-compartment exponential-growth Simeoni TGI model (Table S5, Fig S2).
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
