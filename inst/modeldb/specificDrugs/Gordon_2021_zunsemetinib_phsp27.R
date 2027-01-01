Gordon_2021_zunsemetinib_phsp27 <- function() {
  description <- paste(
    "Inhibitory Imax concentration-response model (no Hill coefficient)",
    "relating the plasma concentration of zunsemetinib (ATI-450, an oral",
    "p38alpha MAPK/MK2 pathway inhibitor) to the percent inhibition of",
    "ex vivo lipopolysaccharide-stimulated phosphorylation of heat shock",
    "protein 27 (p-HSP27), the MK2 downstream target biomarker, in whole",
    "blood of healthy adults in the phase 1 single and multiple ascending",
    "dose study (Gordon 2021; SAD 10-100 mg and MAD 10-50 mg twice daily",
    "pooled, WinNonlin model 104). Inhibition (%) = Imax * C / (IC50 + C)",
    "with Imax = 110.6% and IC50 = 9.2 ng/mL (Supplementary Table S3).",
    "The output is inhibition relative to the zero-concentration baseline",
    "E0, which was estimated but not printed. There is no PK layer and no",
    "ODE: the concentration is supplied as the CP_ZUNSEMETINIB_NGML data",
    "column. Sibling biomarker fits: modellib('Gordon_2021_zunsemetinib_tnf'),",
    "'Gordon_2021_zunsemetinib_il1b', 'Gordon_2021_zunsemetinib_il6' and",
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
    concentration = "phsp27_lps_inhibition (% inhibition of ex vivo LPS-stimulated p-HSP27 phosphorylation relative to the zero-concentration baseline)"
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

  paper_specific_compartments <- c("phsp27_lps_inhibition")

  ini({
    # Gordon 2021 Supplementary Table S3 ('Inhibitory Emax model
    # parameters'), p-HSP27 column; fit of all SAD and MAD
    # concentration-inhibition pairs with WinNonlin model 104 (Methods
    # 'Pharmacodynamics'). IC80 = 36.7 ng/mL = 4 x IC50 (Table S3, Table 4)
    # confirms the simple Imax form with no Hill coefficient.
    limax <- log(110.6)
    label("Maximum percent inhibition of LPS-stimulated p-HSP27 phosphorylation, Imax (%)") # Supplementary Table S3, p-HSP27 column, Imax = 110.6 %
    lic50 <- log(9.2)
    label("Zunsemetinib plasma concentration giving half of Imax, IC50 (ng/mL)") # Supplementary Table S3, p-HSP27 column, IC50 = 9.2 ng/mL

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
    phsp27_lps_inhibition <- imax * CP_ZUNSEMETINIB_NGML / (ic50 + CP_ZUNSEMETINIB_NGML)

    phsp27_lps_inhibition ~ add(addSd)
  })
}
