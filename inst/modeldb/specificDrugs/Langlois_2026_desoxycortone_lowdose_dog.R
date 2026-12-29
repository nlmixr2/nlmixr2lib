Langlois_2026_desoxycortone_lowdose_dog <- function() {
  description <- paste(
    "Clinical veterinary (dog).",
    "One-compartment pharmacokinetic model with first-order absorption from a",
    "subcutaneous depot and first-order elimination for desoxycortone",
    "(11-deoxycorticosterone, DOC) after a single subcutaneous injection of",
    "desoxycorticosterone pivalate (DOCP, desoxycortone pivalate) to",
    "client-owned dogs with newly diagnosed primary hypoadrenocorticism",
    "(Langlois 2026, low-dose arm: 1.1 mg/kg DOCP, n = 11). Langlois 2026",
    "fitted each dog individually in Phoenix WinNonlin and reported only",
    "summary statistics (mean, SD, geometric mean and CV%) of the individual",
    "estimates per dose arm (Table 2). This is therefore a typical-value",
    "model, not a population model: every parameter is fixed at the arm's",
    "geometric-mean individual estimate of the absorption half-life, CL/F and",
    "V/F, all per kg body weight, and there is no between-subject variability",
    "or residual-error model (residual SD fixed at zero). Doses are DOCP in",
    "mg/kg and concentrations are serum DOC in ng/mL, so the apparent",
    "parameters absorb the DOCP-to-DOC conversion. The label-dose arm (2.2",
    "mg/kg) of the same study is modellib('Langlois_2026_desoxycortone_labeldose_dog')."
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
  # DOCP was dosed per kg (1.1 mg/kg). Doses are therefore given in mg/kg of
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
        "already per kg. Supplementary Table S1, low-dose arm: rho = 0.20",
        "(p = .56) with Cmax, -0.52 (p = .11) with t1/2, 0.10 (p = .78) with",
        "AUC0-inf. Table 1: 25.2 +/- 13.7 kg in this arm."
      )
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Screened, not modelled. Supplementary Table S1, low-dose arm: rho =",
        "0.16 (p = .63) with Cmax, 0.06 (p = .85) with t1/2, 0.58 (p = .07)",
        "with AUC0-inf. Table 1: 4.9 +/- 2.5 years in this arm."
      )
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened, not modelled, as a male indicator (SEXF = 1 - male).",
        "Supplementary Table S1, low-dose arm: rho(male) = 0.0 (p = .99) with",
        "Cmax, -0.26 (p = .50) with t1/2, -0.45 (p = .19) with AUC0-inf; in the",
        "combined arms rho(male) = -0.54 (p = .02) with AUC0-inf, with no",
        "effect size reported. Table 1: 8 male / 3 female in this arm."
      )
    )
  )

  population <- list(
    species = "dog (client-owned, mixed breeds)",
    n_subjects = 11,
    n_studies = 1,
    age_mean = "4.9 years (SD 2.5); all dogs 2.0 to < 10 years",
    weight_mean = "25.2 kg (SD 13.7); 2 dogs < 10 kg",
    sex_female_pct = 27.3,
    disease_state = paste(
      "Newly diagnosed, naturally occurring primary hypoadrenocorticism",
      "(pre- and post-ACTH cortisol <= 55 nmol/L) with mineralocorticoid",
      "deficiency: all dogs had a serum Na:K ratio < 27 at baseline, 10 of 11",
      "were both hyponatraemic and hyperkalaemic. All received IV crystalloids",
      "and dexamethasone during hospitalisation, then oral prednisone",
      "(0.09 +/- 0.06 mg/kg at study completion)."
    ),
    dose_range = "Single subcutaneous injection of 1.1 mg/kg DOCP (Zycortal) on day 0.",
    regions = "United States (Michigan; two veterinary hospitals)",
    notes = paste(
      "Langlois 2026 Table 1, Results 'Animals' and Methods. Prospective,",
      "randomised, blinded clinical trial of 21 analysed dogs (11 low-dose,",
      "10 label-dose); dogs completing >= 28 days were included in the PK",
      "analysis. Serum DOC was sampled at baseline and on days 1, 7, 10, 14,",
      "21, 28 and weekly thereafter until electrolyte abnormalities recurred",
      "(LC-MS/MS, LLOQ 0.1 ng/mL; values below the LLOQ were set to",
      "0.05 ng/mL). The companion label-dose arm is",
      "Langlois_2026_desoxycortone_labeldose_dog."
    )
  )

  ini({
    # Langlois 2026 Table 2, low-dose group (n = 11), GEOMETRIC MEAN (GM) of
    # the individual one-compartment WinNonlin estimates. The GM is used
    # because it is unchanged by the log and reciprocal transforms that link
    # each parameter to its half-life or rate constant, and the individual
    # estimates are skewed (CV 33-82%). The GM set is internally consistent:
    # Dose/CL = 1.1 mg/kg / 58.295 L/day/kg = 18.87 ng*day/mL (Table 2 GM
    # AUC0-inf 18.9) and log(2)*V/CL = 14.98 days (Table 2 GM t1/2 15.0).
    # Arithmetic means: t1/2abs 9.6 days, CL/F 60 881 mL/day/kg, V/F
    # 1.40e6 mL/kg.
    lka <- fixed(log(log(2) / 5.8)); label("First-order absorption rate constant from the subcutaneous depot (1/day)") # Table 2, low-dose, t1/2abs GM 5.8 days -> ka = log(2)/5.8
    lcl <- fixed(log(58.295)); label("Apparent clearance CL/F per kg body weight (L/day/kg)") # Table 2, low-dose, Cl/F GM '5 8295' mL/day/kg = 58.295 L/day/kg
    lvc <- fixed(log(1260)); label("Apparent volume of distribution V/F per kg body weight (L/kg)") # Table 2, low-dose, V/F GM 1.26 x 10^6 mL/kg = 1260 L/kg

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
