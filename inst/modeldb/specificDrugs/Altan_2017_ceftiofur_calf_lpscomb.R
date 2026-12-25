Altan_2017_ceftiofur_calf_lpscomb <- function() {
  description <- paste(
    "Preclinical (newborn Holstein calf).",
    "Two-compartment pharmacokinetic model with first-order absorption from",
    "an intramuscular depot for ceftiofur equivalents (ceftiofur and all",
    "desfuroylceftiofur-related metabolites, assayed together as",
    "desfuroylceftiofur after derivatisation) after a single 2.2 mg/kg",
    "intramuscular dose of ceftiofur sodium in endotoxemic calves given ceftiofur sodium as part of a combination therapy (the 'LPS+Comb' group; 2 ug/kg E. coli O111:B4 lipopolysaccharide intravenously, 2 h before treatment).",
    "The authors fitted each calf separately in Phoenix WinNonlin 6.3 and",
    "published only the group mean and SD of the individual estimates",
    "(Table 3, 'LPS+Comb' column). The packaged typical values are the Table 3",
    "means of Ka, V1/F, V2/F and CL/F, with the apparent intercompartmental",
    "clearance taken as mean K12 x mean V1/F. No bioavailability was",
    "estimated, so volumes and clearance are apparent (/F) and the full",
    "dose enters the depot. Volumes and clearance are per kg body weight,",
    "so the dose is given in ug/kg and central/vc is ug/mL. The two-stage",
    "analysis estimated no between-animal variability and reported no",
    "residual error, so none is carried. Sibling groups from the same",
    "paper: Altan_2017_ceftiofur_calf_healthy (healthy, ceftiofur alone), Altan_2017_ceftiofur_calf_lps (endotoxemic, ceftiofur alone) and Altan_2017_ceftiofur_calf_comb (healthy, combination therapy).",
    sep = " "
  )
  reference <- paste(
    "Altan F, Uney K, Er A, Cetin G, Dik B, Yazar E, Elmas M.",
    "Pharmacokinetics of ceftiofur in healthy and lipopolysaccharide-induced",
    "endotoxemic newborn calves treated with single and combined therapy.",
    "J Vet Med Sci. 2017;79(7):1245-1252.",
    "doi:10.1292/jvms.16-0641.",
    sep = " "
  )
  vignette <- "Altan_2017_ceftiofur_calf"

  # Table 3 reports volumes in mL/kg and clearance in mL/hr/kg, so the dose is
  # carried per kg in ug/kg (2.2 mg/kg = 2200 ug/kg) and central/vc is ug/mL,
  # the unit of Table 3's Cmax and of the paper's 2.0 ug/mL MIC breakpoint.
  units <- list(time = "h", dosing = "ug/kg", concentration = "ug/mL")
  dosing <- "depot"

  compartmentData <- list(
    depot = list(
      analyte = "ceftiofur",
      units = "ug/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "ceftiofur equivalents (desfuroylceftiofur-related metabolites)",
      units = "ug/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "ceftiofur equivalents (desfuroylceftiofur-related metabolites)",
      units = "ug/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "cattle (newborn Holstein calves, < 6 days old)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "< 6 days",
    weight_range = "43.54 +/- 5.21 kg (mean +/- SD, all 18 calves)",
    disease_state = "Experimentally induced endotoxemia: intravenous 2 ug/kg E. coli O111:B4 lipopolysaccharide, 2 h before treatment",
    dose_range = paste(
      "Single 2.2 mg/kg intramuscular dose of ceftiofur sodium (Excenel)"
    ),
    co_medication = "Combination therapy given with ceftiofur: hydroxyethyl starch (Voluven, 20 mL/kg IV infusion), Ringer's lactate (20 mL/kg IV), dexamethasone (10 mg/calf IV), dopamine (30 ug/kg/min IV), sodium bicarbonate (8.4% IV) and dextrose (5% IV)",
    regions = "Turkey (Selcuk University, Konya)",
    notes = paste(
      "Eighteen healthy Holstein calves were studied in four groups of six.",
      "Parallel design: a separate group of six calves.",
      "Plasma was sampled at 5, 10, 20, 30, 45, 60 and 90 min and at 2, 3,",
      "4, 6, 8, 10, 22, 34 and 46 h after the ceftiofur dose. Ceftiofur and",
      "all desfuroylceftiofur-related metabolites were converted to",
      "desfuroylceftiofur acetamide (dithioerythritol cleavage then",
      "iodoacetamide derivatisation) and quantified by HPLC-UV (linear",
      "0.05-20 ug/mL, LOQ 0.1 ug/mL, LOD 0.05 ug/mL). Sex was not reported.",
      "See Altan 2017 Materials and Methods, 'Animals and materials',",
      "'Sample collection' and 'CS and desfuroylceftiofur-related metabolite",
      "analysis'."
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Altan 2017 Table 3, 'LPS+Comb' column: mean +/- SD of the six individual
    # two-compartment WinNonlin fits (Data processing: 'The pharmacokinetic
    # variables were analyzed based on a two-compartment model'). These are
    # not population estimates, and means of individual estimates are not
    # mutually consistent, so Ka, V1/F, V2/F and CL/F are taken directly and
    # the intercompartmental clearance is derived as mean K12 x mean V1/F.
    # The alternative K21 x V2/F = 0.36 x 568 = 204.5 mL/hr/kg is discussed in the vignette.
    # Together these reproduce the Table 3 alpha, beta (t1/2beta), K10 and
    # AUC0-inf; see the vignette source trace.
    # ------------------------------------------------------------------------
    lka <- fixed(log(2.52))
    label("First-order intramuscular absorption rate constant Ka (1/h)")
    # Table 3, LPS+Comb, row 'Ka (1/hr)' = 2.52 (SD 0.78)

    lvc <- fixed(log(281))
    label("Apparent central volume of distribution V1/F (mL/kg)")
    # Table 3, LPS+Comb, row 'V1/F (ml/kg)' = 281 (SD 75)

    lvp <- fixed(log(568))
    label("Apparent peripheral volume of distribution V2/F (mL/kg)")
    # Table 3, LPS+Comb, row 'V2/F (ml/kg)' = 568 (SD 126)

    lcl <- fixed(log(26.68))
    label("Apparent total clearance CL/F (mL/h/kg)")
    # Table 3, LPS+Comb, row 'CL/F (ml/hr/kg)' = 26.68 (SD 7.81)

    lq <- fixed(log(216.37))
    label("Apparent intercompartmental clearance Q/F (mL/h/kg)")
    # Derived: Table 3, LPS+Comb, 'K12 (1/hr)' 0.77 (SD 0.41) x 'V1/F' 281 mL/kg = 216.37 mL/hr/kg

    # ------------------------------------------------------------------------
    # Residual error. The paper states neither the WinNonlin weighting scheme
    # nor a residual-error magnitude, so a proportional SD is carried at zero
    # to keep the model simulable; typical-value simulation is unaffected.
    # ------------------------------------------------------------------------
    propSd <- fixed(0)
    label("Proportional residual SD; not reported (fraction)")
  })

  model({
    ka <- exp(lka)
    vc <- exp(lvc)
    vp <- exp(lvp)
    cl <- exp(lcl)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment open model with first-order absorption from the
    # intramuscular injection site (Altan 2017 Data processing; Table 3
    # Ka, K10, K12, K21). Bioavailability is folded into the apparent
    # volumes and clearance.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # ug/kg over mL/kg gives ug/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
