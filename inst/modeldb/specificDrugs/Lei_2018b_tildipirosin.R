Lei_2018b_tildipirosin <- function() {
  description <- paste0(
    "Veterinary (pig). Ex vivo inhibitory sigmoid Emax PK/PD-integration model for the ",
    "antibacterial effect of tildipirosin against Haemophilus parasuis (strain SH0165) in ",
    "50% pig serum, after a single 4 mg/kg intramuscular dose. The 24 h change in log10 CFU/mL ",
    "is E = e0 - (e0 - emax) * C^N / (C^N + EC50^N), with C the PK/PD index AUC24h/MIC (h), ",
    "formed in the model as the externally supplied per-24-h plasma exposure AUC_TILDIPIROSIN ",
    "divided by the ex vivo (50% serum) MIC of SH0165 (0.25 ug/mL, a fixed parameter that can ",
    "be changed to re-target the model to another isolate). e0 = +2.48 log10 CFU/mL ",
    "(drug-free 24 h growth, Lei 2018 Table 4 'Emax'), emax = -5.99 (Table 4 'E0'), ",
    "EC50 = 61.92 h and N = 1.96 are all transcribed from Table 4 as printed. The printed ",
    "EC50 does not reproduce the paper's own AUC24h/MIC targets (26.35, 52.27, 73.29 h) or ",
    "the fitted curve of Figure 8, both of which correspond to an EC50 of about 40 h; see the ",
    "vignette. The bacterial density bact (CFU/mL, starting at 10^6) is integrated as ",
    "d/dt(bact) = ln(10) * (E / 24) * bact so that log10(bact) changes by exactly E over each ",
    "24 h window. There is no PK component: the plasma PK was analysed non-compartmentally ",
    "only. No between-subject variability or residual error was reported, so there are no ",
    "etas and addSd is fixed at 0 (typical-value simulation)."
  )
  reference <- paste(
    "Lei Z, Liu Q, Yang B, Ahmed S, Cao J, He Q. The pharmacokinetic-pharmacodynamic",
    "modeling and cut-off values of tildipirosin against Haemophilus parasuis.",
    "Oncotarget. 2018;9(2):1673-1690. doi:10.18632/oncotarget.23018.",
    "Sigmoid Emax parameters from Table 4; ex vivo MIC from the Abstract and Discussion.",
    sep = " "
  )
  vignette <- "Lei_2018b_tildipirosin"

  units <- list(
    time = "h",
    dosing = "h*ug/mL (tildipirosin plasma AUC over a 24 h interval, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation)"
  )

  depends <- c("AUC_TILDIPIROSIN")
  paper_specific_compartments <- c("bact")

  compartmentData <- list(
    bact = list(analyte = "Haemophilus parasuis strain SH0165", units = "CFU/mL", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    AUC_TILDIPIROSIN = list(
      description = "Tildipirosin plasma area under the concentration-time curve over the current 24 h interval (AUC24h)",
      units = "h*ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Numerator of the AUC24h/MIC index that drives the sigmoid Emax model (Lei 2018 ",
        "Methods eq 1, where C is the AUC24h/MIC ratio). Lei 2018 Table 3 reports a plasma ",
        "AUC24h of 4.25 +/- 0.60 h*ug/mL after a single 4 mg/kg intramuscular dose; Table 4's ",
        "AUC24h/MIC of 17.12 h is that exposure divided by the ex vivo MIC of 0.25 ug/mL ",
        "(4.25 / 0.25 = 17.0 h). Set to 0 for drug-free control records so the sigmoid term ",
        "vanishes and the predicted 24 h change reduces to e0."
      ),
      source_name = "AUC24h -- Lei 2018 Table 3 (row 'AUC24h', Plasma column) and Table 4 (index 'AUC24h/MIC')"
    )
  )

  population <- list(
    species = "pig",
    n_subjects = 12L,
    n_studies = 1L,
    age_range = NA_character_,
    weight_range = "25-30 kg",
    sex_female_pct = NA_real_,
    disease_state = "healthy crossbred pigs (PK and ex vivo serum donors); ex vivo infection with Haemophilus parasuis",
    dose_range = "single 4 mg/kg tildipirosin intramuscularly",
    regions = "China (Hubei)",
    organism = paste0(
      "Haemophilus parasuis SH0165, chosen from 164 pig lung isolates collected 2014-2016 in 10 ",
      "Chinese provinces (tildipirosin MIC50 0.25 ug/mL, MIC90 2 ug/mL, epidemiological cut-off ",
      "8 ug/mL); MIC 2 ug/mL in tryptic soy broth and 0.25 ug/mL in broth with 50% pig serum"
    ),
    notes = paste0(
      "Fourteen healthy Duroc x Large White x Landrace pigs (sex not reported): two for method ",
      "development and twelve for the PK study, split into a bronchoalveolar-lavage group (n = 6) ",
      "and a blood-sampling group (n = 6). Plasma sampled from 0.25 h to 10 days and assayed by ",
      "HPLC; PK analysed non-compartmentally in WinNonlin. Ex vivo time-kill: samples collected ",
      "before and up to 24 h after the 4 mg/kg intramuscular dose were incubated with SH0165 at ",
      "10^6 CFU/mL in broth containing 50% serum for 24 h; the sigmoid Emax model was fitted in ",
      "WinNonlin."
    )
  )

  ini({
    # =================================================================
    # Lei 2018 Table 4 -- inhibitory sigmoid Emax PK/PD integration
    # =================================================================
    # Lei 2018 eq 1: E = Emax - (Emax - E0) * C^N / (C^N + EC50^N), where
    # the paper's "Emax" is the drug-free 24 h change and its "E0" the
    # maximal antibacterial effect (Table 4 footnote). The canonical roles
    # are swapped relative to the paper's labels: e0 here is the paper's
    # Emax row and emax here is the paper's E0 row.
    #
    # E is a SIGNED change in log10(CFU/mL), so e0 and emax stay on the
    # natural scale.
    e0 <- 2.48
    label("Change in H. parasuis count over 24 h in drug-free serum (log10 CFU/mL)") # Lei 2018 Table 4, row 'Emax' = 2.48 +/- 0.27 LgCFU/ml (footnote: Lg change in bacterial counts of blank sample)
    emax <- -5.99
    label("Maximal change in H. parasuis count over 24 h; negative = reduction (log10 CFU/mL)") # Lei 2018 Table 4, row 'E0' = -5.99 +/- 0.34 LgCFU/ml (footnote: maximal antibacterial effect)
    lec50 <- log(61.92)
    label("AUC24h/MIC producing half the maximal effect, EC50 (h)") # Lei 2018 Table 4, row 'EC50' = 61.92 +/- 6.12 h, as printed; the Table 4 targets and the Figure 8 curve both imply about 40 h (see vignette Errata)
    lhill <- log(1.96)
    label("Hill coefficient N, steepness of the AUC24h/MIC effect curve (unitless)") # Lei 2018 Table 4, row 'N' = 1.96 +/- 0.92

    # =================================================================
    # Minimum inhibitory concentration of the challenge isolate
    # =================================================================
    # Measured property of SH0165, not an estimated parameter. The ex
    # vivo MIC (broth with 50% pig serum) is used because the model was
    # built ex vivo; dividing the Table 3 plasma AUC24h (4.25) by 0.25
    # gives 17.0 h, the Table 4 index (17.12 h). Change it to apply the
    # model to an isolate of different susceptibility.
    mic <- fixed(0.25)
    label("Tildipirosin ex vivo MIC against H. parasuis SH0165 in 50% pig serum (ug/mL)") # Lei 2018 Abstract: 'The ex vivo MIC in plasma of SH0165 was 0.25 ug/ml'; Discussion: 'The MIC in serum (50%) and TSB of SH0165 were 0.25 and 2 ug/ml'

    # =================================================================
    # Starting bacterial density
    # =================================================================
    log10_cfu0 <- fixed(6)
    label("log10 starting H. parasuis density in the ex vivo incubation (log10 CFU/mL)") # Lei 2018 Methods 'In vitro and ex vivo growth, time-kill curves and MIC': 'The bacteria (10^6 CFU/ml) were co-incubated'

    # =================================================================
    # Residual error
    # =================================================================
    # Lei 2018 reports only a correlation of 0.992 between observed and
    # predicted effect (Discussion), no residual SD; held at zero for
    # typical-value simulation.
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; not reported in Lei 2018 (unitless)") # Lei 2018 reports only a correlation of 0.992 (Discussion), no residual SD
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index AUC24h/MIC (h), Lei 2018 eq 1 driver C.
    ce <- AUC_TILDIPIROSIN / mic

    # Inhibitory sigmoid Emax, Lei 2018 eq 1. eff_log10 is the SIGNED
    # change in log10(CFU/mL) over a 24 h window: e0 at zero exposure,
    # approaching emax at saturating exposure.
    eff_log10 <- e0 - (e0 - emax) * ce^hill / (ce^hill + ec50^hill)

    # Spreading the 24 h change uniformly over the window makes
    # log10(bact) change by exactly eff_log10 across each 24 h, matching
    # the paper's endpoint (bacterial count at 0 and 24 h):
    #   d(log10 N)/dt = eff_log10 / 24  =>  dN/dt = ln(10) * (eff_log10 / 24) * N
    d/dt(bact) <- log(10) * (eff_log10 / 24) * bact
    bact(0) <- 10^log10_cfu0

    # log10 CFU/mL observation with a 1-CFU/mL floor so the log10 stays
    # finite if bact is driven below 1 CFU/mL.
    log_cfu <- log10(bact + 1)
    log_cfu ~ add(addSd)
  })
}
