Li_2017_crystalloid_sheep <- function() {
  description <- "Preclinical (sheep). Two-volume population volume-kinetic model (Hahn micro-constant form) for intravenous crystalloid (Ringer's lactate) fluid distribution in acutely septic sheep, with graded adrenergic alpha1- and beta1-receptor-stimulation covariates on the micro-rate constants and central volume, and a coupled Emax model for the fluid-driven change in stroke volume"
  reference <- "Li Y, Zheng X, Ru G, Ding Q, Hahn RG, Ma ZL (2017) Effects of vasoactive drugs on crystalloid fluid kinetics in septic sheep. PLoS One 12(2):e0172361. doi:10.1371/journal.pone.0172361"
  vignette <- "Li_2017_crystalloid"
  units <- list(time = "min", dosing = "mL", concentration = "mL/mL")

  covariateData <- list(
    SCORE_ADRENERGIC_ALPHA1 = list(
      description = "Strength of alpha1-adrenergic receptor stimulation of the vasoactive drug given during the experiment",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 1 activity code (0 = no effect, +1 slight, +2 stronger, +3 strongest); the same 0-3 activity-code scale as SCORE_ADRENERGIC_BETA1. Entered as the raw score with the control group (0) as the reference, matching the paper's printed linear covariate equations; this differs from the mean-centred use in the Hahn 2026 sibling. Multiplies k12 and k10.",
      source_name = "Alpha1"
    ),
    SCORE_ADRENERGIC_BETA1 = list(
      description = "Strength of beta1-adrenergic receptor stimulation of the vasoactive drug given during the experiment",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 1 activity code (-1 = inhibition e.g. esmolol, 0 = no effect, +2 = stronger); the same activity-code scale as SCORE_ADRENERGIC_ALPHA1. Entered as the raw score with the control group (0) as the reference. Multiplies Vc, k12 and k10.",
      source_name = "Beta1"
    )
  )

  covariatesDataExcluded <- list(
    SCORE_ADRENERGIC_DOPAMINE = list(
      description = "Strength of dopamine-receptor stimulation of the vasoactive drug (Table 1 activity code)",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Carried as a candidate covariate (Table 1 dopaminergic column; non-zero only for dopamine) but not retained: the paper found no significant covariate effect for the dopamine receptors.",
      source_name = "Dopaminergic"
    )
  )

  compartmentData <- list(
    central = list(analyte = "crystalloid fluid", units = "mL", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "crystalloid fluid", units = "mL", specimen = "tissue", verified = TRUE),
    urine = list(analyte = "crystalloid fluid", units = "mL", specimen = "urine", verified = TRUE)
  )

  population <- list(
    species = "sheep",
    n_subjects = 25L,
    n_groups = 5L,
    sex = "male",
    weight_range = "14-26 kg (mean 20 kg)",
    disease_state = "acute sepsis (cecal ligation and puncture plus a 10-min lipopolysaccharide infusion, 0.5 mg/kg)",
    dose_range = "Ringer's lactate 20 mL/kg over 30 min, begun 10 min after the start of a constant-rate vasoactive-drug infusion",
    notes = "Twenty-five anaesthetised septic sheep in five groups of five: no drug (control), norepinephrine (1 ug/kg/min), phenylephrine (3 ug/kg/min), dopamine (50 ug/kg/min), or esmolol (50 ug/kg/min). Hb-derived fractional plasma dilution fitted in Phoenix NLME 1.3. The group drug fixes the Table 1 alpha1/beta1 receptor-stimulation scores used as covariates."
  )

  ini({
    # Structural two-volume micro-constants (main paper Table 4, final covariate-model
    # typical values). k21 is NEGATIVE and kel/k12 can be small, so the micro-constants
    # are estimated on the linear (non-log) scale; only the central volume Vc, which is
    # strictly positive, uses the log form.
    lvc <- log(1700)
    label("Operational central plasma fluid volume Vc (mL)") # Table 4 tvVc = 1.70 L = 1700 mL
    k12 <- 0.0064
    label("Central-to-peripheral distribution rate constant k12 (1/min)") # Table 4 tvk12 = 6.4e-3 /min
    k21 <- -0.0041
    label("Peripheral-to-central return rate constant k21, negative in this shock model (1/min)") # Table 4 tvk21 = -4.1e-3 /min
    kel <- 0.00050
    label("Urinary elimination rate constant k10 (1/min)") # Table 4 tvk10 = 0.50e-3 /min
    kel_background <- fixed(0)
    label("Background central loss rate constant kb, unreported and confounded with k10, held at 0 (1/min)") # eq 1 term; reported in no table (see Errata)

    # Linear covariate effects (main paper Table 4). Values are the Table 4 final
    # estimates, which are authoritative over the worked display equation (eq 4); see
    # the Errata for the eq 4 transcription discrepancies.
    cov_score_adrenergic_alpha1_k12 <- 0.45
    label("Linear slope of the alpha1-adrenergic score on k12 (unitless)") # Table 4: tvk12, Alpha1 stimulation = 0.45
    cov_score_adrenergic_alpha1_kel <- 1.93
    label("Linear slope of the alpha1-adrenergic score on kel (unitless)") # Table 4: tvk10, Alpha1 stimulation = 1.93
    cov_score_adrenergic_beta1_vc <- 0.12
    label("Linear slope of the beta1-adrenergic score on Vc (unitless)") # Table 4: tvVc, Beta1 stimulation = 0.12
    cov_score_adrenergic_beta1_k12 <- -0.32
    label("Linear slope of the beta1-adrenergic score on k12 (unitless)") # Table 4: tvk12, Beta1 stimulation = -0.32
    cov_score_adrenergic_beta1_kel <- -0.33
    label("Linear slope of the beta1-adrenergic score on kel (unitless)") # Table 4: tvk10, Beta1 stimulation = -0.33

    # Coupled Emax model for the change in stroke volume driven by plasma dilution
    # (main paper eq 3 and Table 4, 'Emax, delta SV' rows).
    e0 <- 13
    label("Baseline effect E0: stroke-volume rise from fluid alone (mL/beat)") # Table 4 tvE0 = 13 mL/beat
    emax <- 49
    label("Maximum additional stroke-volume effect Emax (mL/beat)") # Table 4 tvEmax = 49 mL/beat
    ec50 <- 9
    label("Fractional plasma dilution giving half-maximal effect EC50 (unitless)") # Table 4 tvE50 = 9

    # Residual error on the Hb-derived fractional plasma dilution (the Cc output). The
    # paper used an additive within-subject residual (ELS) structure but did not
    # tabulate its SD; held at 0 (see Errata).
    addSd <- fixed(0)
    label("Additive residual SD on fractional plasma dilution (unitless)") # Table 3 note: additive within-subject residual; SD not reported
  })

  model({
    # Covariate-adjusted central volume and micro-constants. Scores enter raw (control
    # = 0 reference), multiplicatively, per the paper's final linear covariate model.
    vc <- exp(lvc) * (1 + cov_score_adrenergic_beta1_vc * SCORE_ADRENERGIC_BETA1)
    k12cov <- k12 *
      (1 + cov_score_adrenergic_alpha1_k12 * SCORE_ADRENERGIC_ALPHA1) *
      (1 + cov_score_adrenergic_beta1_k12 * SCORE_ADRENERGIC_BETA1)
    kelcov <- kel *
      (1 + cov_score_adrenergic_alpha1_kel * SCORE_ADRENERGIC_ALPHA1) *
      (1 + cov_score_adrenergic_beta1_kel * SCORE_ADRENERGIC_BETA1)

    # Two-volume kinetic ODE system. States are the EXCESS fluid volumes (mL) above
    # baseline: central = vc - Vc (plasma), peripheral1 = vt - Vt (interstitium). The
    # baselines cancel, so Vt is never needed. urine accumulates the eliminated volume.
    d/dt(central) <- -(kelcov + kel_background + k12cov) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12cov * central - k21 * peripheral1
    d/dt(urine) <- kelcov * central

    # Observation: Hb-derived fractional plasma dilution (dimensionless), central / vc.
    # Named Cc by package convention for a central/vc output (the quantity is the
    # fractional expansion of the central fluid space, not a drug concentration); the
    # sibling Hahn_2026_crystalloid_sheep.R uses the same name for the same quantity.
    Cc <- central / vc
    Cc ~ add(addSd)

    # Coupled PD: change in stroke volume (mL/beat) as an Emax function of dilution.
    delta_sv <- e0 + emax * Cc / (ec50 + Cc)
  })
}
