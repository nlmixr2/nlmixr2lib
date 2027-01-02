Visintin_2025_tenuazonicAcid <- function() {
  description <- paste(
    "Human toxicokinetic model for the mycotoxin tenuazonic acid:",
    "first-order gut absorption into a central (whole-blood) compartment,",
    "with parallel urinary excretion of unchanged drug and formation of a",
    "phase-II glucuronide metabolite that distributes into its own volume",
    "and is renally cleared; hierarchical Bayesian (GNU MCSim) fit."
  )
  reference <- paste(
    "Visintin L, Lu E-H, Lin H-C, Bader Y, Nguyen TN, Mouchtaris-Michailidis T,",
    "De Saeger S, Chiu WA, De Boevre M. Derivation of human toxicokinetic",
    "parameters and internal threshold of toxicological concern for tenuazonic",
    "acid through a human intervention trial and hierarchical Bayesian population",
    "modeling. J Expo Sci Environ Epidemiol. 2025. doi:10.1038/s41370-025-00746-6.",
    "Structure and parameterization follow the authors' GNU MCSim code at",
    "https://github.com/liavisintin/TK_TeA."
  )
  vignette <- "Visintin_2025_tenuazonicAcid"
  units <- list(time = "h", dosing = "ng", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Structural parameters are reported per kg body weight (volumes L/kg,",
        "clearances L/h/kg); they scale linearly (allometric exponent 1) to the",
        "individual by WT. The single oral bolus is dosed as 1500 ng/kg x WT (ng)."
      ),
      source_name = "BW"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "tenuazonic acid",
      units = "ng",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "tenuazonic acid",
      units = "ng",
      specimen = "whole blood",
      verified = TRUE
    ),
    urine = list(
      analyte = "tenuazonic acid",
      units = "ng",
      specimen = "urine",
      verified = TRUE
    ),
    central_gluc = list(
      analyte = "tenuazonic acid glucuronide",
      units = "ng",
      specimen = "whole blood",
      verified = TRUE
    ),
    urine_gluc = list(
      analyte = "tenuazonic acid glucuronide",
      units = "ng",
      specimen = "urine",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 10L,
    n_studies = 1L,
    age_range = "23-65 years",
    disease_state = "healthy adult volunteers",
    dose_range = "1500 ng/kg single oral bolus (EFSA external TTC dose)",
    race_ethnicity = c(Caucasian = 70, Hispanic = 20, NorthAfrican = 10),
    regions = "Belgium (Ghent)",
    notes = paste(
      "Human intervention trial (Visintin 2025, Material and methods): 10 healthy",
      "volunteers, mostly young (80% under 35 years), BMI range 18.0-31.8 (mean",
      "23.0). Each ingested a 1500 ng/kg bodyweight aqueous bolus of tenuazonic",
      "acid; capillary blood, urine and feces collected over 48 h. Feces contained",
      "no detectable drug. Parameters are the population posterior geometric means",
      "with geometric-standard-deviation inter-individual variability (Table 2)."
    )
  )

  ini({
    # Structural parameters -- population posterior geometric means (Table 2).
    # Volumes are L/kg and clearances L/h/kg; both scale linearly with WT.
    lka <- log(23.9)
    label("Gut absorption rate constant (1/h)") # Table 2 kgutabs GM 23.9 [90% CI 12.5-66.2]
    lcl <- log(1.58)
    label("Total clearance of TeA per body weight (L/h/kg)") # Table 2 Cltot GM 1.58 [1.15-2.04]
    lvc <- log(4.35)
    label("Volume of distribution of TeA per body weight (L/kg)") # Table 2 Vd GM 4.35 [3.10-6.13]
    lcl_gluc <- log(33.7)
    label("Clearance of the glucuronide metabolite per body weight (L/h/kg)") # Table 2 Clmet GM 33.7 [9.67-286]
    lvc_gluc <- log(7.36)
    label("Volume of distribution of the glucuronide metabolite per body weight (L/kg)") # Table 2 Vdmet GM 7.36 [4.54-13.1]
    lfe <- log(0.212)
    label("Fraction of TeA clearance excreted unchanged in urine (fraction)") # Table 2 kufrac GM 0.212 [0.170-0.254]
    lfm_gluc_frac <- log(0.077)
    label("Fraction of metabolized TeA forming the measured glucuronide (fraction)") # Table 2 Fmet GM 0.077 [0.051-0.112]

    # Inter-individual variability: omega^2 = (ln GSD)^2 from the population
    # posterior geometric standard deviations (Table 2, GSD column). The
    # cross-correlation plot (Fig. S2) supported independent (diagonal) etas.
    etalka ~ log(1.14)^2 # Table 2 kgutabs GSD 1.14 -> (ln 1.14)^2
    etalcl ~ log(1.60)^2 # Table 2 Cltot GSD 1.60 -> (ln 1.60)^2
    etalvc ~ log(1.67)^2 # Table 2 Vd GSD 1.67 -> (ln 1.67)^2
    etalcl_gluc ~ log(1.16)^2 # Table 2 Clmet GSD 1.16 -> (ln 1.16)^2
    etalvc_gluc ~ log(1.29)^2 # Table 2 Vdmet GSD 1.29 -> (ln 1.29)^2
    etalfe ~ log(1.49)^2 # Table 2 kufrac GSD 1.49 -> (ln 1.49)^2
    etalfm_gluc_frac ~ log(1.95)^2 # Table 2 Fmet GSD 1.95 -> (ln 1.95)^2

    # Residual error: the calibration used a LogNormal likelihood with a fitted
    # geometric SD per output (GSD_Ccpt / GSD_Ctot / GSD_Qu / GSD_Qu_tot), but
    # the fitted magnitudes are not reported in the paper or supplement. These
    # are placeholders set to the calibration code's prior lower bound GSD = 1.1
    # (ln 1.1 = 0.0953); inter-individual variability dominates the predictive
    # spread.
    expSd <- 0.0953
    label("Lognormal residual error for TeA blood concentration; not reported, placeholder (fraction)")
    expSd_gluc <- 0.0953
    label("Lognormal residual error for glucuronide blood concentration; not reported, placeholder (fraction)")
  })

  model({
    # Individual parameters. Per-kg structural values scale linearly with WT;
    # ka and the two fractions are body-size independent.
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * WT
    vc <- exp(lvc + etalvc) * WT
    cl_gluc <- exp(lcl_gluc + etalcl_gluc) * WT
    vc_gluc <- exp(lvc_gluc + etalvc_gluc) * WT
    fe <- exp(lfe + etalfe)
    fm_gluc_frac <- exp(lfm_gluc_frac + etalfm_gluc_frac)

    # Micro-constants. Total TeA elimination rate kel = Cltot/Vd (WT cancels).
    # The urinary (unchanged) share is fe of that total, capped at 0.99 so the
    # metabolic rate kmet stays positive (mirrors the MCSim ku cap); the
    # remainder is metabolized. The glucuronide is cleared at kumet = Clmet/Vdmet.
    kel <- cl / vc
    ku <- min(fe, 0.99) * kel
    kmet <- kel - ku
    kumet <- cl_gluc / vc_gluc

    # ODE system (amounts, ng). 100% of the bolus is absorbed from the gut; no
    # fecal route. The central_gluc state is the phase-II glucuronide pool whose
    # renal elimination (kumet) drives the measured urinary metabolite
    # (urine_gluc); only fm_gluc_frac of the metabolized TeA reaches it (the
    # remainder is unmeasured oxidative/reductive metabolite and is not tracked).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (ku + kmet) * central
    d/dt(urine) <- ku * central
    d/dt(central_gluc) <- kmet * fm_gluc_frac * central - kumet * central_gluc
    d/dt(urine_gluc) <- kumet * central_gluc

    # Observations (ng/mL). vc is in L and amounts in ng, so dividing by 1000
    # converts ng/L to ng/mL. Cc is free TeA in blood.
    Cc <- central / vc / 1000
    # Blood phase-II conjugate concentration. The authors model the blood
    # phase-II forms as in rapid equilibrium with free TeA, so their total blood
    # concentration is Ctot = Ccpt + Qcpt/(Vdmet*BW): the parent central AMOUNT
    # redistributed into the conjugate volume vc_gluc, NOT the central_gluc state
    # concentration. This is the formula the Table 2 posteriors were calibrated
    # against; it reproduces the reported total/free Cmax ratio ~1.6 = 1 + Vd/Vdmet
    # (0.17-3.13 vs 0.11-1.87 ng/mL). The central_gluc state governs only the
    # urinary metabolite. Total blood TeA (Ccpt_tot) is Cc + Cc_gluc.
    Cc_gluc <- central / vc_gluc / 1000
    Cc ~ lnorm(expSd)
    Cc_gluc ~ lnorm(expSd_gluc)
  })
}
