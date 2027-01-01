Radohery_2022_dihydroartemisinin_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, female immunodeficient NSG engrafted with human",
    "erythrocytes and infected with Plasmodium falciparum Pf3D70087/N9).",
    "One-compartment open PK model of dihydroartemisinin (DHA, active",
    "metabolite of oral sodium artesunate) with instantaneous absorption",
    "(tlag = 0, ka -> Inf; Radohery 2022, Table 1 and Eq. 2 reduced form).",
    "Oral sodium artesunate doses in mg entering central are scaled to DHA",
    "mass by the molecular-weight ratio 0.7397 via f(central). Between-animal",
    "variability on CL/F and residual unexplained variability were not",
    "reported in the source; BSV is omitted and residual SD is held at",
    "fixed(0). The companion age-structured PDE pharmacodynamic model is",
    "omitted because required parameters (PMF, initial age distributions, and",
    "residual SDs) are unreported; see vignette Assumptions and deviations."
  )
  reference <- paste(
    "Radohery GFR, Walz A, Gumpp C, Cherkaoui-Rbati MH, Gobeau N, Gower J,",
    "Davenport MP, Rottmann M, McCarthy JS, Mohrle JJ, Rebelo M,",
    "Demarta-Gatsi C, Khoury DS. (2022). Parasite Viability as a Measure of",
    "In Vivo Drug Activity in Preclinical and Early Clinical Antimalarial",
    "Drug Assessment. Antimicrob Agents Chemother 66(7):e00114-22.",
    "doi:10.1128/aac.00114-22."
  )
  vignette <- "Radohery_2022_dihydroartemisinin"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte = "dihydroartemisinin",
      units = "mg",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (female immunodeficient NSG engrafted with human erythrocytes)",
    n_subjects = 4L,
    n_studies = 1L,
    weight_typical = "25 g (0.025 kg; average mouse weight assumed in Table 1 footnote b)",
    sex_female_pct = 100,
    disease_state = paste(
      "Induced blood-stage Plasmodium falciparum Pf3D70087/N9 malaria",
      "(2e5 infected erythrocytes IV on day 0; oral treatment started day 3)",
      "in NSG mice engrafted with human erythrocytes 14 days prior."
    ),
    dose_range = paste(
      "Oral sodium artesunate in 70% Tween 80 / 30% ethanol: 50 mg/kg once",
      "daily for 4 days (n = 2; 1.25 mg/dose at 25 g) or 200 mg/kg single",
      "dose (n = 2; 5.0 mg at 25 g)."
    ),
    sampling = paste(
      "Tail-vein whole blood (25 uL) at 0.75, 1.5, 3, 8, 26, 50, and 74 h",
      "(50 mg/kg/day x 4 days) or 0.75, 1.5, 3, and 8 h (200 mg/kg single",
      "dose); HPLC-MS/MS; LOD 1 ng/mL."
    ),
    notes = paste(
      "Four PK mice (experiment 4) from the broader 14-mouse viability study.",
      "No significant dose effect on mouse DHA PK was found (P = 0.32 by",
      "likelihood ratio test; Discussion). Although Materials and Methods",
      "describes tail-vein whole-blood collection (25 uL), Figure S3 caption",
      "refers to mice plasma. Companion human DHA PK model:",
      "modellib('Radohery_2022_dihydroartemisinin_human')."
    )
  )

  ini({
    # Structural PK parameters (Table 1; Eq. 2 reduced form for instantaneous
    # absorption in mice: C(t) = (D / (Vd/F)) * exp(-(CL/Vd) * t))
    lcl <- log(0.94)
    label("Apparent clearance of DHA, CL/F (L/h)") # Table 1: CL/F = 0.94 (95% CI 0.73, 1.15) L/h
    lvc <- log(0.55)
    label("Apparent volume of distribution of DHA, Vd/F (L)") # Table 1: Vd/F = 0.55 (95% CI 0.39, 0.71) L

    # Molecular-weight conversion scaling factor from sodium artesunate to DHA
    # (Methods, 'Pharmacokinetic model': D_DHA = 0.7397 * sodium artesunate mass).
    # Override to lfcentral = log(1) if dosing DHA-equivalent mass directly.
    lfcentral <- fixed(log(0.7397))
    label("Molar conversion scaling factor from sodium artesunate dose to DHA (fraction)") # Methods: scaling factor 0.7397 (MW_DHA / MW_artesunate)

    # Between-animal variability on CL/F (indicated in Methods and Fig. S3)
    # was not reported in Table 1 or Supplement and is omitted rather than
    # encoding a zero-variance diagonal. Residual unexplained variability was
    # also not reported (PK LOD = 1 ng/mL in Supplement B).
    propSd <- fixed(0)
    label("Proportional residual SD; not published in source (fraction)") # Not reported in Radohery 2022
  })

  model({
    # Typical PK parameters
    cl <- exp(lcl)
    vc <- exp(lvc)
    fcentral <- exp(lfcentral)

    # Elimination rate constant
    kel <- cl / vc

    # One-compartment open model with instantaneous absorption (Eq. 2 reduced form)
    d/dt(central) <- -kel * central

    # Molar artesunate-to-DHA dose conversion
    f(central) <- fcentral

    # Whole-blood DHA concentration (mg / L * 1000 = ng/mL = ug/L)
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
