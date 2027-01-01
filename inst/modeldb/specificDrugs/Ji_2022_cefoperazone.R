Ji_2022_cefoperazone <- function() {
  description <- paste(
    "Two-compartment intravenous population PK model for cefoperazone in",
    "healthy young-adult male volunteers receiving 30-min IV infusions of",
    "cefoperazone sodium and sulbactam sodium (3:1) at total doses of 1, 2",
    "and 4 g (0.75, 1.5 and 3 g cefoperazone; Ji 2022). No covariates were",
    "retained in the stepwise covariate search. Exponential interindividual",
    "variability is estimated on clearance and central volume, and residual",
    "error is combined additive plus proportional. The unbound plasma",
    "concentration Cu = fu * Cc is returned using the constant unbound",
    "fraction (fu = 0.1, corresponding to 90% protein binding) applied in",
    "the authors' pharmacodynamic PTA analysis. Cefoperazone and sulbactam",
    "were fitted as two independent two-compartment models; see",
    "modellib('Ji_2022_sulbactam') for the partner sulbactam model.",
    sep = " "
  )
  reference <- paste(
    "Ji XW, Zhu X, Li Y, Xue F, Kuan IHS, He QF, Meng XR, Xiang XQ,",
    "Cui YM, Zheng B. Model-Informed Drug Development of New Cefoperazone",
    "Sodium and Sulbactam Sodium Combination (3:1): Pharmacokinetic/",
    "Pharmacodynamic Analysis and Antibacterial Efficacy Against",
    "Enterobacteriaceae. Front Pharmacol. 2022;13:856792.",
    "doi:10.3389/fphar.2022.856792. PMID: 35924047. PMCID: PMC9340253.",
    sep = " "
  )
  vignette <- "Ji_2022_cefoperazone_sulbactam"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list()

  compartmentData <- list(
    central = list(analyte = "cefoperazone", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "cefoperazone", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 9L,
    n_studies = 1L,
    age_range = "26-45 years",
    age_median = "36 years",
    bmi_range = "19-24 kg/m^2",
    bmi_median = "22 kg/m^2",
    height_range = "162.3-182 cm",
    height_median = "168.7 cm",
    sex_female_pct = 0,
    disease_state = "Healthy young-adult male volunteers (Phase I clinical trial).",
    dose_range = paste(
      "Single 30-min IV infusions of 1, 2 and 4 g cefoperazone/sulbactam",
      "(3:1), corresponding to 0.75, 1.5 and 3 g cefoperazone. Blood",
      "samples collected at 0, 0.25, 0.5, 0.75, 1, 1.5, 2, 2.5, 3, 4, 5,",
      "6, 7, 8 and 10 h after dosing."
    ),
    regions = "China",
    notes = paste(
      "Demographics from Ji 2022 Table 2 (9 males, 0 females; median",
      "(min-max) reported). Phase I PK data were supplied by WELMAN",
      "Pharmaceutical Co., Ltd. No significant covariates were identified",
      "in forward addition (p < 0.05) and backward elimination (p < 0.01)."
    )
  )

  ini({
    # Structural PK parameters: Ji 2022 Table 6 (Cefoperazone Sodium column)
    # and Equations 13-14 (NONMEM 7.3 FOCE-I).
    lcl <- log(5.34); label("Clearance (L/h)") # Table 6: CL = 5.34 L/h (RSE 4%); Equation 13
    lvc <- log(8.23); label("Central volume of distribution (L)") # Table 6: V1 = 8.23 L (RSE 6%); Equation 14
    lq <- log(3.54); label("Intercompartmental clearance (L/h)") # Table 6: Q = 3.54 L/h (RSE 21%)
    lvp <- log(3.55); label("Peripheral volume of distribution (L)") # Table 6: V2 = 3.55 L (RSE 8%)
    ld1 <- fixed(log(0.5)); label("Intravenous infusion duration D1 (h)") # Table 6: D1 = 0.5 h FIX

    # Plasma protein binding: Table 3 lists concentration-dependent protein
    # binding (93% at 25 ug/mL, 90% at 250 ug/mL, 82% at 500 ug/mL; Craig &
    # Gerber 1981); the authors' published R code in Supplementary Material
    # uses constant fu_cefo = 0.1 (90% binding) for all PK/PD simulations.
    fu <- fixed(0.1); label("Unbound fraction in human plasma (fraction)") # Table 3 (90% binding at 250 ug/mL) and Supplement R code (fu_cefo = 0.1)

    # Inter-individual variability: Equation 8 exponential model; Table 6
    # reports CV% (RSE%)[shrinkage%], converted via omega^2 = log(1 + CV^2).
    etalcl ~ log(1 + 0.117^2) # Table 6, row 'IIV_CL' = 11.7% (RSE 17%, shrinkage 0%); omega^2 = log(1 + 0.117^2)
    etalvc ~ log(1 + 0.172^2) # Table 6, row 'IIV_V1' = 17.2% (RSE 23%, shrinkage 0%); omega^2 = log(1 + 0.172^2)

    # Residual error: Equation 9 combined additive + proportional model,
    # Cobs = Cpred * (1 + eps1) + eps2 (Table 6).
    propSd <- 0.177; label("Proportional residual error (fraction)") # Table 6: Prop.error = 17.7% (RSE 7%)
    addSd <- 0.512; label("Additive residual error (mg/L)") # Table 6: Add.error = 0.512 (RSE 27%)
  })

  model({
    # Individual parameters (Equations 13-14)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)
    d1 <- exp(ld1)

    # Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment IV ODE system
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Infusion duration applies to dose records with rate = -2; records with
    # an explicit rate or duration override this.
    dur(central) <- d1

    # Total and unbound plasma concentrations (mg/L = ug/mL)
    Cc <- central / vc
    Cc_unbound <- fu * Cc
    Cc ~ add(addSd) + prop(propSd)
  })
}
