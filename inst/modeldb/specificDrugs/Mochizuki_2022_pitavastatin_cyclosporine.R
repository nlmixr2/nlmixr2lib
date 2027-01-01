Mochizuki_2022_pitavastatin_cyclosporine <- function() {
  description <- paste(
    "Static hyperbolic inhibition model relating the maximum whole-blood",
    "concentration of the OATP1B1/1B3 perpetrator cyclosporin A (CysA) to",
    "the reciprocal AUC ratio (AUCR^-1 = AUC0-24 control / AUC0-24 with",
    "CysA) of the OATP1B probe drug pitavastatin (0.2 mg orally in a probe",
    "cocktail) in healthy male volunteers given CysA 20 mg or 75 mg orally",
    "1 h before the cocktail (Mochizuki 2022). AUCR^-1 = fCysA / (1 +",
    "Cmax,blood,CysA / Ki,OATP1B1/1B3,app) + (1 - fCysA), with fCysA =",
    "0.943 (fraction of pitavastatin clearance sensitive to CysA) and",
    "Ki,app = 109 nM on the total whole-blood CysA scale, fitted by",
    "nonlinear regression in GraphPad Prism 9 to one AUCR^-1 per subject",
    "and dose (n = 10 subjects x 2 doses). No PK layer and no ODE: the",
    "observed CysA blood Cmax is supplied as the CMAX_CYCLOSPORINE_BLOOD",
    "data column. There is no between-subject random effect and no reported",
    "residual error. The companion coproporphyrin I fit is",
    "modellib('Mochizuki_2022_coproporphyrin_I_cyclosporine')."
  )
  reference <- paste(
    "Mochizuki T, Zamek-Gliszczynski MJ, Yoshida K, Mao J, Taskar K,",
    "Hirabayashi H, Chu X, Lai Y, Takashima T, Rockich K, Yamaura Y,",
    "Fujiwara K, Mizuno T, Maeda K, Furihata K, Sugiyama Y, Kusuhara H.",
    "Effect of Cyclosporin A and Impact of Dose Staggering on OATP1B1/1B3",
    "Endogenous Substrates and Drug Probes for Assessing Clinical Drug",
    "Interactions. Clin Pharmacol Ther. 2022;111(6):1315-1323.",
    "doi:10.1002/cpt.2584."
  )
  vignette <- "Mochizuki_2022_cyclosporine_oatp1b_ddi"
  units <- list(
    time = "n/a (static regression of one AUC ratio per subject and dose; no time dimension)",
    dosing = "n/a (no dose events; CysA exposure enters as the CMAX_CYCLOSPORINE_BLOOD covariate column)",
    concentration = "aucr_inv (reciprocal pitavastatin AUC0-24 ratio, AUC control / AUC with CysA, unitless)"
  )

  # Ki,OATP1B1/1B3,app is this paper's apparent inhibition constant of the
  # perpetrator in the hyperbolic AUCR^-1 equation, the same quantity
  # Barnett_2018_coproporphyrin_I.R declares as paper-specific `lki`.
  paper_specific_parameters <- c("lki_oatp1b_cyclosporine")

  covariateData <- list(
    CMAX_CYCLOSPORINE_BLOOD = list(
      description = "Observed maximum TOTAL whole-blood concentration of the perpetrator cyclosporin A in each subject in the CysA-treated period. Supplied as data: this model has no PK layer.",
      units = "nM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Whole blood, not plasma: the CysA blood-to-plasma ratio observed in",
        "this study is 3.02 (Results), so a plasma Cmax would be about",
        "three-fold lower and would give a three-fold wrong inhibition with",
        "Ki,app = 109 nM, which is defined on the whole-blood scale.",
        "Cyclosporin A is the perpetrator here; pitavastatin is the victim.",
        "The arm-typical values implied by the Results text (unbound Cmax",
        "0.284 and 1.54 nM at 20 and 75 mg divided by the unbound fraction in",
        "blood fB = 0.00491) are 57.8 and 314 nM; the individual values in",
        "Figure S5 span about 30-95 nM (20 mg) and 220-405 nM (75 mg).",
        "Zero means no CysA, giving aucr_inv = 1."
      ),
      source_name = "Cmax,blood,CysA"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 10L,
    n_studies = 1L,
    n_observations = "20 subject-level AUCR^-1 values (10 subjects x CysA 20 mg (-1 h) and 75 mg (-1 h); Figure S5)",
    age_range = "22-39 years (mean 33)",
    weight_range = "53-76 kg (mean 65)",
    sex_female_pct = 0,
    disease_state = "healthy male volunteers",
    dose_range = "pitavastatin 0.2 mg orally (probe cocktail with rosuvastatin 1 mg and valsartan 2 mg) alone or 1 h after cyclosporin A (Neoral) 20 mg or 75 mg orally",
    regions = "Japan",
    notes = paste(
      "Open-label, dual-sequence, four-period crossover study (jRCTs031200012),",
      "height 164-182 cm, BMI 19-24 (Methods, Clinical study design).",
      "Pitavastatin AUC0-24 by the linear trapezoidal rule; geometric-mean",
      "AUCR 1.64 at 20 mg and 3.46 at 75 mg (-1 h) (Table S4). The 75 mg",
      "(-3 h) staggered period (AUCR 2.38) was not part of the regression",
      "(Figure S5 plots 20 points at 20 mg and 75 mg); the model, which has",
      "no time dimension, does not describe the effect of dose staggering."
    )
  )

  paper_specific_compartments <- c("aucr_inv")

  ini({
    # Mochizuki 2022 Results, 'Estimation of Ki,OATP1B1/1B3,app by nonlinear
    # regression analysis': 'The same approach applied to pitavastatin AUCR
    # provided fCysA and Ki,OATP1B1/1B3,app of 0.943 +/- 0.088 and
    # 109 +/- 35 nM (1.6 times smaller than that from CP-I analysis;
    # Figure S5).' Also the Abstract (109 +/- 35 nM).
    limax <- log(0.943)
    label("Fraction of pitavastatin clearance sensitive to inhibition by cyclosporin A, fCysA (fraction)") # Results, fCysA = 0.943 +/- 0.088 (Figure S5)
    lki_oatp1b_cyclosporine <- log(109)
    label("Apparent cyclosporin A inhibition constant for OATP1B1/1B3 on the total whole-blood scale, Ki,OATP1B1/1B3,app (nM)") # Results and Abstract, Ki,app = 109 +/- 35 nM (Figure S5)

    # Least-squares fit of one value per subject and dose; the paper reports
    # no residual error, so it is fixed at zero and the model returns the
    # fitted curve.
    addSd <- fixed(0)
    label("Additive residual error on AUCR^-1; not reported in the source (unitless)")
  })

  model({
    imax <- exp(limax)
    ki_oatp1b_cyclosporine <- exp(lki_oatp1b_cyclosporine)

    # Methods, 'Pharmacokinetic analysis in the human clinical study':
    # AUCR^-1 = fCysA * (1 + Cmax,blood,CysA / Ki,app)^-1 + (1 - fCysA),
    # fitted under 0 < fCysA < 1 and Ki,app > 0. It assumes hepatic
    # clearance changes in parallel with intrinsic clearance and that CysA
    # acts only on hepatic uptake (pitavastatin hepatic extraction 0.43 in
    # the cited PBPK analysis).
    aucr_inv <- imax / (1 + CMAX_CYCLOSPORINE_BLOOD / ki_oatp1b_cyclosporine) + (1 - imax)

    aucr_inv ~ add(addSd)
  })
}
