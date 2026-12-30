Seeger_2021_levofloxacin_ecoli_st167_static2mic <- function() {
  description <- paste0(
    "In vitro (Escherichia coli ST167 clinical isolate, static in vitro infection model). ",
    "Exposure-effect model of levofloxacin against a fluoroquinolone-resistant E. coli isolate ",
    "(gyrA Ser-83->Leu and Asp-87->Asn, parC Ser-80->Ile, no acquired fluoroquinolone ",
    "resistance gene; MIC 8 mg/L) refitted to only the experiments with static exposure at ",
    "2-fold MIC (Seeger 2021 Methods 4.4.2, Supplementary Table S1 column CLVX=2 MIC): a ",
    "sigmoidal Emax model with an inhibition term, Effect = cumAUC^n / (cumAUC50^n + cumAUC^n) ",
    "* 1 / (1 + cumAUC / cumAUCreg), relating the cumulative levofloxacin AUC cumAUC(t) to the ",
    "cumulative area between the growth-control and the bacterial-killing-and-regrowth log10 ",
    "CFU curves normalised to the cumulative area under the growth-control curve, ",
    "cumABBC(t)/cumAUGC(t). Exposure in these experiments was a constant 16 mg/L (2-fold the ",
    "isolate MIC). The model integrates the CONC_LEVOFLOXACIN_MGL covariate into the ",
    "auc_central state. Pooled-data fit with proportional residual error and no ",
    "between-replicate variability. These stratified fits underlie Figures 2-3, Table 3 and ",
    "Supplementary Table S2; the jointly fitted Table 2 model is ",
    "Seeger_2021_levofloxacin_ecoli_st167."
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

  depends <- "CONC_LEVOFLOXACIN_MGL"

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
      notes = "Constant (static) in this fit: the nominal static concentration, set on every record. Seeger 2021 computed cumAUC(t) by linear trapezoidal integration (pracma cumtrapz) of nominal concentrations for static experiments and of the measured profile for dynamic experiments (Methods 4.3); with time-varying values supply records densely enough, or use covsInterpolation = \"linear\", so the integral matches. Set to 0 for a growth control. The isolate MIC is 8 mg/L (Table 1).",
      source_name = "CLVX (Seeger 2021 Table 3 and Supplementary Tables S1-S2 column headers; cumAUC(t) is its running integral)"
    )
  )

  population <- list(
    species = "in vitro (Escherichia coli ST167 clinical isolate)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Escherichia coli sequence type 167, a fluoroquinolone-resistant clinical isolate from Charite University Medicine Berlin (gyrA Ser-83->Leu and Asp-87->Asn, parC Ser-80->Ile, no acquired fluoroquinolone resistance gene; levofloxacin broth-microdilution MIC 8 mg/L, Seeger 2021 Table 1)",
    system = "Static in vitro infection model (constant levofloxacin 0.25- to 8-fold the MIC for 1-3 days) and dynamic in vitro infection model (continuous-dilution model after Lowdin et al. mimicking the plasma levofloxacin profile of a 750 mg, 90-min intravenous infusion in humans, 24 h)",
    medium = "cation-adjusted Mueller-Hinton broth (CAMHB)",
    experimental_arms = "static exposure at 2-fold MIC experiments only (a constant 16 mg/L (2-fold the isolate MIC))",
    disease_state = "in vitro time-kill experiments with a fluoroquinolone-resistant Escherichia coli isolate",
    dose_range = "static: constant levofloxacin 0.25- to 8-fold the MIC; dynamic: human 750 mg, 90-min intravenous infusion profile",
    regions = "Germany (Freie Universitaet Berlin and Universitaet Greifswald)",
    notes = "Supplementary Table S1 fit for ST167, static exposure at 2-fold MIC. The exposure-effect models were fitted by nonlinear regression in R (optim, Nelder-Mead then conjugate gradient) to the observations of all replicates pooled, so there is no between-replicate variability; residual variability is proportional. Across the three isolates the analysis used 43 static and 12 dynamic replicates (Methods 4.2); this isolate contributed 3 of the dynamic replicates (Supplementary Figure S1); its number of static replicates is not stated."
  )

  paper_specific_compartments <- c("area_between_log_cfu_curves_fraction")

  ini({
    # Seeger 2021 Supplementary Table S1, Sequence type 167, column CLVX=2 MIC;
    # estimate [RSE, %].
    lauc50 <- log(64.6)
    label("Cumulative levofloxacin AUC giving half the maximum effect, cumAUC50 (mg*h/L)") # Table S1 ST167 CLVX=2 MIC cumAUC50 = 64.6 mg*h/L (RSE 4.66%)

    hill <- 1.05
    label("Hill factor n, steepness of the exposure-effect relationship (unitless)") # Table S1 ST167 CLVX=2 MIC Hill = 1.05 (RSE 4.62%)

    lauc50_regrowth <- log(3956)
    label("Cumulative levofloxacin AUC causing regrowth, cumAUCreg (mg*h/L)") # Table S1 ST167 CLVX=2 MIC cumAUCreg = 3956 mg*h/L (RSE 20.3%)

    propSd <- 0.00781
    label("Proportional residual error on the normalised effect (fraction)") # Table S1 ST167 CLVX=2 MIC proportional residual variability = 0.781 %CV (RSE 17.1%)
  })

  model({
    auc50 <- exp(lauc50)
    auc50_regrowth <- exp(lauc50_regrowth)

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
