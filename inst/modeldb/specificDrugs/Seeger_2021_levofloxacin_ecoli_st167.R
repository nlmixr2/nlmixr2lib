Seeger_2021_levofloxacin_ecoli_st167 <- function() {
  description <- paste0(
    "In vitro (Escherichia coli ST167 clinical isolate, static and dynamic in vitro infection ",
    "models). Exposure-effect model of levofloxacin against a fluoroquinolone-resistant E. ",
    "coli isolate (gyrA Ser-83->Leu and Asp-87->Asn, parC Ser-80->Ile, no acquired ",
    "fluoroquinolone resistance gene; MIC 8 mg/L): a sigmoidal Emax model with an inhibition ",
    "term, Effect = cumAUC^n / (cumAUC50^n + cumAUC^n) * 1 / (1 + cumAUC / cumAUCreg), ",
    "relating the cumulative levofloxacin AUC cumAUC(t) to the cumulative area between the ",
    "growth-control and the bacterial-killing-and-regrowth log10 CFU curves normalised to the ",
    "cumulative area under the growth-control curve, cumABBC(t)/cumAUGC(t) (Seeger 2021 ",
    "Results 2.4 and Table 2). cumAUC50 and the Hill factor are shared by static and dynamic ",
    "exposure; the regrowth AUC cumAUCreg was estimated separately for static (constant ",
    "concentration) and dynamic (mimicked human 750 mg, 90-min intravenous infusion) exposure ",
    "and is selected by EXPOSURE_DYNAMIC. The model integrates the CONC_LEVOFLOXACIN_MGL ",
    "covariate into the auc_central state. Pooled-data fit with proportional residual error ",
    "and no between-replicate variability. The per-exposure-pattern Supplementary Table S1 ",
    "refits of this isolate are the _static1mic, _static2mic and _dynamic siblings."
  )
  reference <- paste(
    "Seeger J, Guenther S, Schaufler K, Heiden SE, Michelet R, Kloft C.",
    "Novel Pharmacokinetic/Pharmacodynamic Parameters Quantify the",
    "Exposure-Effect Relationship of Levofloxacin against",
    "Fluoroquinolone-Resistant Escherichia coli. Antibiotics (Basel).",
    "2021;10(6):615. doi:10.3390/antibiotics10060615."
  )
  vignette <- "Seeger_2021_levofloxacin_ecoli"
  units <- list(
    time = "h",
    dosing = "none (levofloxacin enters as the medium concentration covariate CONC_LEVOFLOXACIN_MGL)",
    concentration = "mg/L (levofloxacin in the medium); auc_central in mg*h/L; the output is a dimensionless fraction"
  )

  depends <- c("CONC_LEVOFLOXACIN_MGL", "EXPOSURE_DYNAMIC")

  compartmentData <- list(
    auc_central = list(
      analyte = "levofloxacin",
      units = "mg*h/L",
      specimen = "not applicable",
      verified = TRUE,
      notes = "Cumulative levofloxacin AUC in the medium of the in vitro infection model from time zero, cumAUC(t) in Seeger 2021; integrates CONC_LEVOFLOXACIN_MGL."
    )
  )

  covariateData <- list(
    CONC_LEVOFLOXACIN_MGL = list(
      description = "Levofloxacin concentration in the medium of the in vitro infection model, integrated by the model into the cumulative AUC (auc_central) that drives the exposure-effect relationship",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Constant for static exposure (the nominal concentration) and time-varying for dynamic exposure (the mimicked concentration-time profile, one record per time point). Seeger 2021 computed cumAUC(t) by linear trapezoidal integration (pracma cumtrapz) of nominal concentrations for static experiments and of the measured profile for dynamic experiments (Methods 4.3); with time-varying values supply records densely enough, or use covsInterpolation = \"linear\", so the integral matches. Set to 0 for a growth control. The isolate MIC is 8 mg/L (Table 1).",
      source_name = "CLVX (Seeger 2021 Table 3 and Supplementary Tables S1-S2 column headers; cumAUC(t) is its running integral)"
    ),
    EXPOSURE_DYNAMIC = list(
      description = "Exposure-pattern indicator: 1 = dynamic exposure (a time-varying levofloxacin concentration-time profile), 0 = static exposure (a constant levofloxacin concentration)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Selects cumAUCreg,dynamic (1) or cumAUCreg,static (0) in the regrowth inhibition term (Seeger 2021 Results 2.4, Table 2); cumAUC50 and the Hill factor do not depend on it. Constant within an experiment.",
      source_name = "static / dynamic in vitro infection model (Seeger 2021 Results 2.4; subscripts of cumAUCreg,static and cumAUCreg,dynamic in Table 2)"
    )
  )

  population <- list(
    species = "in vitro (Escherichia coli ST167 clinical isolate)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Escherichia coli sequence type 167, a fluoroquinolone-resistant clinical isolate from Charite University Medicine Berlin (gyrA Ser-83->Leu and Asp-87->Asn, parC Ser-80->Ile, no acquired fluoroquinolone resistance gene; levofloxacin broth-microdilution MIC 8 mg/L, Seeger 2021 Table 1)",
    system = "Static in vitro infection model (constant levofloxacin 0.25- to 8-fold the MIC for 1-3 days) and dynamic in vitro infection model (continuous-dilution model after Lowdin et al. mimicking the plasma levofloxacin profile of a 750 mg, 90-min intravenous infusion in humans, 24 h)",
    medium = "cation-adjusted Mueller-Hinton broth (CAMHB)",
    experimental_arms = "static and dynamic in vitro infection model experiments fitted jointly",
    disease_state = "in vitro time-kill experiments with a fluoroquinolone-resistant Escherichia coli isolate",
    dose_range = "static: constant levofloxacin 0.25- to 8-fold the MIC; dynamic: human 750 mg, 90-min intravenous infusion profile",
    regions = "Germany (Freie Universitaet Berlin and Universitaet Greifswald)",
    notes = "Table 2 fit for ST167. The exposure-effect models were fitted by nonlinear regression in R (optim, Nelder-Mead then conjugate gradient) to the observations of all replicates pooled, so there is no between-replicate variability; residual variability is proportional. Across the three isolates the analysis used 43 static and 12 dynamic replicates (Methods 4.2); this isolate contributed 3 of the dynamic replicates (Supplementary Figure S1); its number of static replicates is not stated."
  )

  paper_specific_compartments <- c("area_between_log_cfu_curves_fraction")

  ini({
    # Seeger 2021 Table 2, Sequence Type 167 column; estimate (RSE, %).
    lauc50 <- log(49.4)
    label("Cumulative levofloxacin AUC giving half the maximum effect, cumAUC50 (mg*h/L)") # Table 2 ST167 cumAUC50 = 49.4 mg*h/L (RSE 7.54%)

    hill <- 0.961
    label("Hill factor n, steepness of the exposure-effect relationship (unitless)") # Table 2 ST167 Hill = 0.961 (RSE 6.62%)

    lauc50_regrowth_static <- log(1679)
    label("Cumulative levofloxacin AUC causing regrowth under static exposure, cumAUCreg,static (mg*h/L)") # Table 2 ST167 cumAUCreg,static = 1679 mg*h/L (RSE 20.3%)

    lauc50_regrowth_dynamic <- log(473)
    label("Cumulative levofloxacin AUC causing regrowth under dynamic exposure, cumAUCreg,dynamic (mg*h/L)") # Table 2 ST167 cumAUCreg,dynamic = 473 mg*h/L (RSE 39.2%)

    propSd <- 0.0333
    label("Proportional residual error on the normalised effect (fraction)") # Table 2 ST167 proportional residual variability = 3.33 %CV (RSE 11.3%)
  })

  model({
    auc50 <- exp(lauc50)
    # Table 2: cumAUCreg estimated separately per exposure pattern.
    auc50_regrowth <- exp(lauc50_regrowth_static) * (1 - EXPOSURE_DYNAMIC) +
      exp(lauc50_regrowth_dynamic) * EXPOSURE_DYNAMIC

    d/dt(auc_central) <- CONC_LEVOFLOXACIN_MGL

    # Seeger 2021 Results 2.4: sigmoidal Emax term (killing) times the
    # inhibition term (regrowth), both functions of cumAUC(t) only.
    effect_kill <- auc_central^hill / (auc50^hill + auc_central^hill)
    effect_regrowth <- 1 / (1 + auc_central / auc50_regrowth)

    # cumABBC(t) / cumAUGC(t): 0 = growth as in the control, 1 = eradication.
    area_between_log_cfu_curves_fraction <- effect_kill * effect_regrowth
    area_between_log_cfu_curves_fraction ~ prop(propSd)
  })
}
