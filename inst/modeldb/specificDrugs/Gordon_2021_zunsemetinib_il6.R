Gordon_2021_zunsemetinib_il6 <- function() {
  description <- paste(
    "Inhibitory Imax concentration-response model (no Hill coefficient)",
    "relating the plasma concentration of zunsemetinib (ATI-450, an oral",
    "p38alpha MAPK/MK2 pathway inhibitor) to the percent inhibition of",
    "ex vivo lipopolysaccharide-stimulated interleukin-6 (IL-6) production",
    "in whole blood, in healthy adults of the phase 1 single and multiple",
    "ascending dose study (Gordon 2021; SAD 10-100 mg and MAD 10-50 mg",
    "twice daily pooled, WinNonlin model 104). Inhibition (%) =",
    "Imax * C / (IC50 + C) with Imax = 116.4% and IC50 = 186.9 ng/mL",
    "(Supplementary Table S3) - IL-6 is the least potent of the five",
    "biomarkers, roughly 20-fold higher IC50 than the others. The output",
    "is inhibition relative to the zero-concentration baseline E0, which",
    "was estimated but not printed. There is no PK layer and no ODE: the",
    "concentration is supplied as the CP_ZUNSEMETINIB_NGML data column.",
    "Sibling biomarker fits: modellib('Gordon_2021_zunsemetinib_tnf'),",
    "'Gordon_2021_zunsemetinib_phsp27', 'Gordon_2021_zunsemetinib_il1b' and",
    "'Gordon_2021_zunsemetinib_il8'."
  )
  reference <- paste(
    "Gordon D, Hellriegel ET, Hope HR, Burt D, Monahan JB.",
    "Safety, tolerability, pharmacokinetics, and pharmacodynamics of the",
    "MK2 inhibitor ATI-450 in healthy subjects: a placebo-controlled,",
    "randomized phase 1 study. Clin Pharmacol. 2021;13:123-134.",
    "doi:10.2147/CPAA.S305308.",
    sep = " "
  )
  vignette <- "Gordon_2021_zunsemetinib"
  units <- list(
    time = "hour (the model is a direct concentration-response; time enters only through the supplied concentration)",
    dosing = "n/a (no dose events; exposure enters as the CP_ZUNSEMETINIB_NGML covariate column)",
    concentration = "il6_lps_inhibition (% inhibition of ex vivo LPS-stimulated IL-6 production relative to the zero-concentration baseline)"
  )

  covariateData <- list(
    CP_ZUNSEMETINIB_NGML = list(
      description = "Zunsemetinib (ATI-450) plasma concentration at the time of the pharmacodynamic blood sample, observed or predicted by an upstream PK model. Supplied as data: this model has no PK layer.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Gordon 2021 Methods 'Pharmacodynamics': the observed ATI-450",
        "plasma concentrations (UPLC-MS/MS, LLOQ 0.500 ng/mL) paired with",
        "the PD samples of all SAD and MAD cohorts. Day-7 means at 50 mg",
        "twice daily: Cmax 219.0 ng/mL, Cmin 58.7 ng/mL (Table 3). Set to",
        "0 for drug-free samples."
      ),
      source_name = "ATI-450 plasma concentration"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 48L,
    n_studies = 1L,
    age_range = "18-53 years (SAD 18-51, MAD 21-53)",
    weight_range = "SAD mean 71.8 kg (SD 11.2), MAD mean 76.1 kg (SD 12.5) including placebo",
    sex_female_pct = 71,
    race_ethnicity = "White 48%, Black 44%, Other 8% (of 62 randomized subjects; Table 1 overall columns)",
    disease_state = "healthy adults",
    dose_range = "single oral doses of 10, 30, 50 or 100 mg (SAD, n = 6 each) or 10, 30 or 50 mg twice daily for 7 days (MAD, n = 8 each), fasted",
    regions = "United States (single site, Lenexa, Kansas)",
    notes = paste(
      "Gordon 2021 Table 1 and Results 'Study Subjects'. The PD analysis",
      "set is the 48 subjects who received ATI-450 (24 SAD, 24 MAD); the",
      "sex and race percentages are of all 62 randomized subjects,",
      "placebo included (32 SAD with 84% female, 30 MAD with 57% female).",
      "PD blood samples: SAD pre-dose and 1, 12 and 24 h post-dose; MAD",
      "pre-dose, 4 and 12 h after the morning dose on days 1 and 7.",
      "Each sample was expressed as % of the subject's day-1 pre-dose",
      "LPS-stimulated value, normalised to the day-1 LPS plus 10 uM",
      "ATI-450 sample as maximum inhibition."
    )
  )

  paper_specific_compartments <- c("il6_lps_inhibition")

  ini({
    # Gordon 2021 Supplementary Table S3 ('Inhibitory Emax model
    # parameters'), IL-6 column; fit of all SAD and MAD
    # concentration-inhibition pairs with WinNonlin model 104 (Methods
    # 'Pharmacodynamics'). IC80 = 747.8 ng/mL = 4 x IC50 (Table S3, Table 4)
    # confirms the simple Imax form with no Hill coefficient.
    limax <- log(116.4)
    label("Maximum percent inhibition of LPS-stimulated IL-6 production, Imax (%)") # Supplementary Table S3, IL-6 column, Imax = 116.4 %
    lic50 <- log(186.9)
    label("Zunsemetinib plasma concentration giving half of Imax, IC50 (ng/mL)") # Supplementary Table S3, IL-6 column, IC50 = 186.9 ng/mL

    # Residual variability is not reported in Gordon 2021; encoded as zero,
    # so the model returns the typical concentration-response curve.
    addSd <- fixed(0)
    label("Additive residual SD on percent inhibition; not reported in the source (%)") # not reported in Gordon 2021
  })

  model({
    imax <- exp(limax)
    ic50 <- exp(lic50)
    # WinNonlin model 104, E = E0 - Imax * C / (IC50 + C), written as the
    # inhibition from baseline E0 - E, which needs no E0 (Methods
    # 'Pharmacodynamics'; ICx = x / (100 - x) * IC50).
    il6_lps_inhibition <- imax * CP_ZUNSEMETINIB_NGML / (ic50 + CP_ZUNSEMETINIB_NGML)

    il6_lps_inhibition ~ add(addSd)
  })
}
