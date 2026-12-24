Li_2012_DPDFT_rat <- function() {
  description <- paste(
    "Preclinical (rat).",
    "Two-compartment intravenous-bolus pharmacokinetic model for",
    "di-phenyl-di-(2,4-difluobenzohydroxamato)tin(IV) (DPDFT), a",
    "metal-based (diorganotin(IV) arylhydroxamate) antitumor complex,",
    "in Wistar rats. Disposition was characterised by classical",
    "biexponential compartmental fitting (3p97 software, Chinese",
    "Pharmacology Society) of the mean plasma concentration-time data,",
    "so there are no mixed-effects random effects: the model is a",
    "deterministic typical-value description with no IIV and no reported",
    "residual-error estimate. It is parameterised in micro-constant form",
    "exactly as Table 4 reports it (central elimination rate constant",
    "kel = k10, and inter-compartmental rate constants k12 and k21), with",
    "the central volume vc derived from the tabulated biexponential",
    "intercepts (vc = dose / (A + B)); see the vignette for why the",
    "table's separately printed 'Vd' row is not the central volume. Every",
    "term is normalised to body weight, so the model is coded per",
    "kilogram: the dosed amount is mg/kg and the volume is L/kg, so",
    "central/vc lands directly in mg/L (equivalently ug/mL, the units of",
    "the HPLC-UV assay and Figure 4). The 15 mg/kg (middle) dose is",
    "encoded as the representative set; DPDFT showed nonlinear PK across",
    "7.5-30 mg/kg, and the low- and high-dose parameters are given in the",
    "vignette.",
    sep = " "
  )
  reference <- paste(
    "Li Q, Yang P, Wang H, et al.",
    "Pharmacokinetic Study of",
    "Di-Phenyl-Di-(2,4-Difluobenzohydroxamato)Tin(IV):",
    "Novel Metal-Based Complex with Promising Antitumor Potential.",
    "Bioinorg Chem Appl. 2012;2012:210682.",
    "doi:10.1155/2012/210682.",
    sep = " "
  )
  vignette <- "Li_2012_DPDFT"
  units <- list(
    time = "min",
    dosing = "mg",
    concentration = "mg/L"
  )

  # Per-kg normalisation: the source reports the dose in mg/kg and the
  # volume in L/kg, so the state amounts are mg/kg and central/vc is
  # mg/L == ug/mL, the assay units of Figure 4.
  compartmentData <- list(
    central = list(analyte = "DPDFT", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "DPDFT", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "rat (Wistar)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "adult",
    weight_range = "200-250 g",
    sex_female_pct = 50,
    disease_state = "Healthy (no tumour model in the PK study)",
    dose_range = paste(
      "Single intravenous bolus (lateral tail vein, infusion < 1 min) at",
      "7.5, 15 or 30 mg/kg DPDFT (purity 99.9%), six rats per dose",
      "(half male, half female)."
    ),
    regions = "China (Shanxi Medical University, Taiyuan)",
    notes = paste(
      "Serial plasma sampling at 0, 1, 3, 5, 10, 30, 60 and 120 min",
      "post-dose; DPDFT quantified by RP-HPLC-UV at 228 nm (LOD 3.5 ng,",
      "LOQ 10 ng, linear 0.1-25 ug/mL). PK fit with the 3p97 package to a",
      "two-compartment model; parameters reported as mean +/- SD, with no",
      "significant male/female difference. The study is primarily a",
      "bioanalytical-method paper; the PK is a preliminary application.",
      "See Li 2012 Methods 2.5.3 and Table 4."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Structural parameters -- Li 2012 Table 4, 15 mg/kg (middle) column.
    # Classical 3p97 two-compartment IV-bolus fit; micro-constant
    # parameterisation (vc, k10, k12, k21). The paper's k10 is the
    # canonical kel.
    #
    # Central volume vc: not read from the table's 'Vd' row (1.13 L/kg),
    # which cannot be the central volume -- it is smaller than the volume
    # implied by the biexponential intercepts and does not reproduce the
    # data. vc is instead derived from the tabulated intercepts via
    # C(0) = A + B = dose / vc, i.e. vc = 15 / (7.94 + 0.92) = 1.69 L/kg.
    # This set reproduces Table 4's A, B, alpha and beta and the Figure 4
    # 15 mg/kg curve exactly (C(1 min) ~ 4.9 ug/mL). See the vignette
    # 'Assumptions and deviations' section.
    # ------------------------------------------------------------------
    lvc <- log(1.693) ; label("Central volume of distribution (L/kg)")         # Table 4, 15 mg/kg: vc = dose/(A+B) = 15/(7.94+0.92) = 1.69 L/kg
    lkel <- log(0.24) ; label("Elimination rate constant from central (1/min)") # Table 4, 15 mg/kg: K10 = 0.24 /min
    lk12 <- log(0.38) ; label("Rate constant central -> peripheral1 (1/min)")   # Table 4, 15 mg/kg: K12 = 0.38 /min
    lk21 <- log(0.11) ; label("Rate constant peripheral1 -> central (1/min)")   # Table 4, 15 mg/kg: K21 = 0.11 /min

    # ------------------------------------------------------------------
    # Residual error -- not reported. The 3p97 fit is to mean data and
    # reports no residual-error model; set to zero (deterministic
    # typical-value model). See vignette 'Assumptions and deviations'.
    # ------------------------------------------------------------------
    propSd <- fixed(0) ; label("Proportional residual error; not reported (fraction)")
  })

  model({
    # 1. Individual parameters. No IIV was estimated (classical mean-data
    #    fit), so the typical values are used directly.
    vc <- exp(lvc)
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)

    # 2. Two-compartment IV-bolus disposition (Li 2012, Table 4
    #    micro-constants). States carry amount (mg/kg); the system is the
    #    standard open two-compartment model that 3p97's (V, k10, k12,
    #    k21) parameterisation integrates.
    d/dt(central) <- k21 * peripheral1 - k12 * central - kel * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 3. Observation. Amount in mg/kg over volume in L/kg gives mg/L,
    #    which is ug/mL -- the assay units of Figure 4.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
