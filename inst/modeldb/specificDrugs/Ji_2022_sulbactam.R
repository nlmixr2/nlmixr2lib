Ji_2022_sulbactam <- function() {
  description <- paste(
    "Two-compartment intravenous population PK model for sulbactam in",
    "healthy young-adult male volunteers receiving 30-min IV infusions of",
    "cefoperazone sodium and sulbactam sodium (3:1) at total doses of 1, 2",
    "and 4 g (0.25, 0.5 and 1 g sulbactam; Ji 2022). No covariates were",
    "retained in the stepwise covariate search. Exponential interindividual",
    "variability is estimated on clearance and central volume, and residual",
    "error is combined additive plus proportional. The unbound plasma",
    "concentration Cu = fu * Cc is returned using the constant unbound",
    "fraction (fu = 0.62, corresponding to 38% protein binding) applied in",
    "the authors' pharmacodynamic PTA analysis. Cefoperazone and sulbactam",
    "were fitted as two independent two-compartment models; see",
    "modellib('Ji_2022_cefoperazone') for the partner cefoperazone model.",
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
    central = list(analyte = "sulbactam", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "sulbactam", units = "mg", specimen = "tissue", verified = TRUE)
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
      "(3:1), corresponding to 0.25, 0.5 and 1 g sulbactam. Blood samples",
      "collected at 0, 0.25, 0.5, 0.75, 1, 1.5, 2, 2.5, 3, 4, 5, 6, 7, 8",
      "and 10 h after dosing."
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
    # Structural PK parameters: Ji 2022 Table 6 (Sulbactam Sodium column)
    # and Equations 15-16 (NONMEM 7.3 FOCE-I).
    lcl <- log(8.89); label("Clearance (L/h)") # Table 6: CL = 8.89 L/h (RSE 4%); Equation 15
    lvc <- log(10.1); label("Central volume of distribution (L)") # Table 6: V1 = 10.1 L (RSE 8%); Equation 16
    lq <- log(6.24); label("Intercompartmental clearance (L/h)") # Table 6: Q = 6.24 L/h (RSE 20%)
    lvp <- log(3.57); label("Peripheral volume of distribution (L)") # Table 6: V2 = 3.57 L (RSE 10%)
    ld1 <- fixed(log(0.5)); label("Intravenous infusion duration D1 (h)") # Table 6: D1 = 0.5 h FIX

    # Plasma protein binding: Table 3 lists 38% protein binding (Rafailidis
    # et al. 2007), and the authors' published R code in Supplementary
    # Material uses fu_sulb = 0.62 for all PK/PD simulations.
    fu <- fixed(0.62); label("Unbound fraction in human plasma (fraction)") # Table 3 (38% protein binding) and Supplement R code (fu_sulb = 0.62)

    # Inter-individual variability: Equation 8 exponential model; Table 6
    # reports CV% (RSE%)[shrinkage%], converted via omega^2 = log(1 + CV^2).
    etalcl ~ log(1 + 0.123^2) # Table 6, row 'IIV_CL' = 12.3% (RSE 19%, shrinkage 0%); omega^2 = log(1 + 0.123^2)
    etalvc ~ log(1 + 0.172^2) # Table 6, row 'IIV_V1' = 17.2% (RSE 27%, shrinkage 1%); omega^2 = log(1 + 0.172^2)

    # Residual error: Equation 9 combined additive + proportional model,
    # Cobs = Cpred * (1 + eps1) + eps2 (Table 6).
    propSd <- 0.184; label("Proportional residual error (fraction)") # Table 6: Prop.error = 18.4% (RSE 6%)
    addSd <- 0.0969; label("Additive residual error (mg/L)") # Table 6: Add.error = 0.0969 (RSE 28%)
  })

  model({
    # Individual parameters (Equations 15-16)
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
