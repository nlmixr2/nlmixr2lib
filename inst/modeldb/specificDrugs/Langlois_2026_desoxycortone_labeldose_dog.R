Langlois_2026_desoxycortone_labeldose_dog <- function() {
  description <- paste(
    "Clinical veterinary (dog).",
    "One-compartment pharmacokinetic model with first-order absorption from a",
    "subcutaneous depot and first-order elimination for desoxycortone",
    "(11-deoxycorticosterone, DOC) after a single subcutaneous injection of",
    "desoxycorticosterone pivalate (DOCP, desoxycortone pivalate) to",
    "client-owned dogs with newly diagnosed primary hypoadrenocorticism",
    "(Langlois 2026, label-dose arm: 2.2 mg/kg DOCP, n = 8 after excluding",
    "2 dogs with atypical absorption). Langlois 2026 fitted each dog",
    "individually in Phoenix WinNonlin and reported only summary statistics",
    "(mean, SD, geometric mean and CV%) of the individual estimates per dose",
    "arm (Table 2). This is therefore a typical-value model, not a population",
    "model: every parameter is fixed at the arm's geometric-mean individual",
    "estimate of the absorption half-life, CL/F and V/F, all per kg body",
    "weight, and there is no between-subject variability or residual-error",
    "model (residual SD fixed at zero). Doses are DOCP in mg/kg and",
    "concentrations are serum DOC in ng/mL, so the apparent parameters absorb",
    "the DOCP-to-DOC conversion. The low-dose arm (1.1 mg/kg) of the same",
    "study is modellib('Langlois_2026_desoxycortone_lowdose_dog')."
  )
  reference <- paste(
    "Langlois DK, Dirikolu L, Brudvig JM, Lehner AF, Nelms LL, Carey SA,",
    "Jablonski SA, Cridge H, Bassiouny E, Zyskowski J, Buchweitz JP (2026).",
    "Pharmacokinetics and pharmacodynamics of desoxycorticosterone pivalate in",
    "dogs with hypoadrenocorticism. J Vet Intern Med 40(1):aalaf003.",
    "doi:10.1093/jvimsj/aalaf003. Correction: J Vet Intern Med",
    "40(2):aalag061, doi:10.1093/jvimsj/aalag061 (funding statement only; no",
    "model value changed)."
  )
  vignette <- "Langlois_2026_desoxycortone_dog"

  # Table 2 publishes CL/F per kg (mL/day/kg) and V/F per kg (10^6 mL/kg), and
  # DOCP was dosed per kg (2.2 mg/kg). Doses are therefore given in mg/kg of
  # DOCP and the compartment amounts are carried in mg/kg; central/vc is mg/L,
  # multiplied by 1000 to give the ng/mL of the LC-MS/MS DOC assay. Time is in
  # days, the unit of Table 2 and of every study visit.
  units <- list(time = "day", dosing = "mg/kg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(
      analyte = "desoxycorticosterone pivalate (DOCP)",
      units = "mg/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    central = list(
      analyte = "desoxycortone (11-deoxycorticosterone, DOC)",
      units = "mg/kg",
      specimen = "serum",
      verified = TRUE
    )
  )

  # Langlois 2026 correlated age, sex and body weight with the individual
  # Cmax, t1/2 and AUC0-inf by Spearman rank correlation (Methods, 'Data and
  # statistical analyses'; Supplementary Table S1). Only rho and p-values are
  # reported, so nothing is recoverable as a covariate effect. Documented here
  # to preserve the screen.
  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Screened, not modelled. The dose and the published CL/F and V/F are",
        "already per kg. Supplementary Table S1, label-dose arm: rho = 0.49",
        "(p = .22) with Cmax, 0.24 (p = .57) with t1/2, 0.68 (p = .07) with",
        "AUC0-inf. Table 1: 21.7 +/- 11.0 kg in this arm (all 10 dogs)."
      )
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Screened, not modelled. Supplementary Table S1, label-dose arm: rho =",
        "0.23 (p = .57) with Cmax, -0.77 (p = .03) with t1/2, -0.24 (p = .56)",
        "with AUC0-inf; no effect size is reported for the significant t1/2",
        "correlation. Table 1: 4.1 +/- 1.7 years in this arm (all 10 dogs)."
      )
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened, not modelled, as a male indicator (SEXF = 1 - male).",
        "Supplementary Table S1, label-dose arm: rho(male) = -0.23 (p = .64)",
        "with Cmax, 0.06 (p = .99) with t1/2, -0.28 (p = .57) with AUC0-inf; in",
        "the combined arms rho(male) = -0.54 (p = .02) with AUC0-inf, with no",
        "effect size reported. Table 1: 4 male / 6 female among all 10 dogs;",
        "the 8 dogs in the PK analysis were 3 male / 5 female (one spayed",
        "female and one castrated male were excluded as outliers)."
      )
    )
  )

  population <- list(
    species = "dog (client-owned, mixed breeds)",
    n_subjects = 8,
    n_studies = 1,
    age_mean = "4.1 years (SD 1.7) across all 10 label-dose dogs; all dogs 2.0 to < 10 years",
    weight_mean = "21.7 kg (SD 11.0) across all 10 label-dose dogs; 1 dog < 10 kg",
    sex_female_pct = 62.5,
    disease_state = paste(
      "Newly diagnosed, naturally occurring primary hypoadrenocorticism",
      "(pre- and post-ACTH cortisol <= 55 nmol/L) with mineralocorticoid",
      "deficiency: all dogs were hyponatraemic and hyperkalaemic with a serum",
      "Na:K ratio < 27 at baseline. All received IV crystalloids and",
      "dexamethasone during hospitalisation, then oral prednisone",
      "(0.1 +/- 0.06 mg/kg at study completion)."
    ),
    dose_range = "Single subcutaneous injection of 2.2 mg/kg DOCP (Zycortal, the label dose) on day 0.",
    regions = "United States (Michigan; two veterinary hospitals)",
    notes = paste(
      "Langlois 2026 Table 1, Results 'Animals' and 'Individual outliers', and",
      "Methods. Prospective, randomised, blinded clinical trial of 21 analysed",
      "dogs (11 low-dose, 10 label-dose). Two label-dose dogs with atypical",
      "absorption (observed Cmax 0.15 ng/mL in one; delayed, prolonged",
      "absorption peaking on days 56-70 in the other; Figure 6) were excluded",
      "from the PK analysis, leaving 8. Serum DOC was sampled at baseline and",
      "on days 1, 7, 10, 14, 21, 28 and weekly thereafter until electrolyte",
      "abnormalities recurred (LC-MS/MS, LLOQ 0.1 ng/mL; values below the",
      "LLOQ were set to 0.05 ng/mL). The companion low-dose arm is",
      "Langlois_2026_desoxycortone_lowdose_dog."
    )
  )

  ini({
    # Langlois 2026 Table 2, label-dose group (n = 8), GEOMETRIC MEAN (GM) of
    # the individual one-compartment WinNonlin estimates. The GM is used
    # because it is unchanged by the log and reciprocal transforms that link
    # each parameter to its half-life or rate constant, and the individual
    # estimates are skewed (CV 26-77%). The GM set is internally consistent:
    # Dose/CL = 2.2 mg/kg / 72.109 L/day/kg = 30.51 ng*day/mL (Table 2 GM
    # AUC0-inf 30.5) and log(2)*V/CL = 12.59 days (Table 2 GM t1/2 12.6).
    # Arithmetic means: t1/2abs 10.1 days, CL/F 74 915 mL/day/kg, V/F
    # 1.49e6 mL/kg.
    lka <- fixed(log(log(2) / 7.8)); label("First-order absorption rate constant from the subcutaneous depot (1/day)") # Table 2, label-dose, t1/2abs GM 7.8 days -> ka = log(2)/7.8
    lcl <- fixed(log(72.109)); label("Apparent clearance CL/F per kg body weight (L/day/kg)") # Table 2, label-dose, Cl/F GM '7 2109' mL/day/kg = 72.109 L/day/kg
    lvc <- fixed(log(1310)); label("Apparent volume of distribution V/F per kg body weight (L/kg)") # Table 2, label-dose, V/F GM 1.31 x 10^6 mL/kg = 1310 L/kg

    addSd <- fixed(0); label("Additive residual SD on serum DOC concentration, not reported (ng/mL)") # individual WinNonlin fits; no residual-error model reported
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # central / vc is mg/L; x 1000 gives the ng/mL of the DOC assay.
    Cc <- 1000 * central / vc

    Cc ~ add(addSd)
  })
}
