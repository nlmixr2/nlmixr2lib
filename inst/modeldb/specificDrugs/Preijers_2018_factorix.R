Preijers_2018_factorix <- function() {
  description <- "Three-compartment population PK model for perioperative factor IX (FIX) activity after plasma-derived or recombinant FIX concentrates in children and adults with moderate or severe hemophilia B undergoing surgery (Preijers 2018). All clearances and volumes are allometrically scaled to 70 kg (fixed exponents 0.75 and 1). CL and V1 fall linearly by 0.89% and 1.15% per year of age up to 34 years and are constant thereafter; plasma-derived products have 11.2% lower CL and 17.3% lower V1 than recombinant products, and V1 is 10.5% lower in moderate than in severe hemophilia B. Correlated IIV on CL (18.5% CV) and V1 (18.7% CV), proportional residual error 21.9%. A fitted virtual dose of 8250 IU given 120 h before surgery (bioavailability 0.998, IIV 94.5% CV, IOV 93.4% CV, structural-model values) absorbs pre-surgery FIX above the endogenous baseline; observations are FIX activity above the patient's lowest endogenous baseline."
  reference <- "Preijers T, Hazendonk HCAM, Liesner R, Chowdary P, Driessens MHE, Hart D, Keeling D, Laros-van Gorkom BAP, van der Meer FJM, Meijer K, Fijnvandraat K, Leebeek FWG, Collins PW, Cnossen MH, Mathot RAA; OPTI-CLOT study group. Population pharmacokinetics of factor IX in hemophilia B patients undergoing surgery. J Thromb Haemost. 2018;16(11):2196-2207. doi:10.1111/jth.14292. PMID:30394056."
  vignette <- "Preijers_2018_factorix"
  units <- list(time = "h", dosing = "IU", concentration = "IU/mL")
  dosing <- c("central", "virtual")

  # Bookkeeping states for the fitted virtual dose (Methods, 'Pharmacokinetic
  # modeling'): an arbitrary 8250 IU dose given 120 h before the pre-dose FIX
  # sample that stands for FIX from unrecorded prior dosing. The three states
  # follow the same three-compartment disposition as central / peripheral1 /
  # peripheral2, so by linear superposition the measured FIX above baseline is
  # (central + virtual) / vc.
  paper_specific_compartments <- c("virtual", "virtual_peripheral1", "virtual_peripheral2")

  compartmentData <- list(
    central = list(analyte = "factor ix", units = "IU", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "factor ix", units = "IU", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "factor ix", units = "IU", specimen = "plasma", verified = TRUE),
    virtual = list(analyte = "factor ix", units = "IU", specimen = "plasma", verified = TRUE),
    virtual_peripheral1 = list(analyte = "factor ix", units = "IU", specimen = "plasma", verified = TRUE),
    virtual_peripheral2 = list(analyte = "factor ix", units = "IU", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric power scaling at reference 70 kg; exponent fixed at 0.75 on CL, Q2 and Q3 and 1.0 on V1, V2 and V3 (Methods, 'the 3/4 rule'; Table 2 units per 70 kg; final-model equations below Table 2). Missing in 38 of 255 procedures and imputed by the authors from age with the piecewise linear model of Figure 1: WT = 6.3 + 3.6 * AGE - 3.73 * (AGE - 23.5) * (AGE >= 23.5). Cohort median 79 kg (range 5.3-132; Table 1).",
      source_name = "BW"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Piecewise linear effect on CL and V1: (1 - 0.0089 * (AGE - 34)) and (1 - 0.0115 * (AGE - 34)) below 34 years, 1 from 34 years (final-model equations below Table 2; Results, 'Covariate analysis'). 34 years is the cohort median used as the breakpoint. Cohort median 40 years (range 0.2-90; Table 1).",
      source_name = "Age"
    ),
    FORM_FIX_PD = list(
      description = "Plasma-derived (vs recombinant) factor IX concentrate (1 = plasma-derived, 0 = recombinant)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (recombinant FIX: BeneFix)",
      notes = "Multiplicative 0.888^FORM_FIX_PD on CL and 0.827^FORM_FIX_PD on V1 (Table 2 'CL, plasma-derived product (%) 88.8', 'V1, plasma-derived product (%) 82.7'; final-model equations). Plasma-derived products were AlphaNine SD, Replenine, Haemonine, Mononine and Nonafact; recombinant were BeneFix (IXinity occasions excluded). Plasma-derived in 54 of 255 procedures (21%; Table 1). Set per surgical occasion.",
      source_name = "Plasma-derived product"
    ),
    DIS_HEMOPHILIA_B_MOD = list(
      description = "Moderate (vs severe) hemophilia B (1 = moderate, endogenous FIX 0.01-0.05 IU/mL; 0 = severe, < 0.01 IU/mL)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (severe hemophilia B)",
      notes = "Multiplicative 0.895^DIS_HEMOPHILIA_B_MOD on V1 (Table 2 'V1, if moderate hemophilia patient (%) 89.5'; final-model equation for V1). Severe in 85 of 118 patients (72%; Table 1); the remaining 28% are moderate. Time-fixed per patient.",
      source_name = "moderate hemophilia"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 118L,
    n_studies = 1L,
    n_surgeries = 255L,
    n_observations = 1555L,
    age_range = "0.2-90 years (36 children < 18 years, median 6; 82 adults, median 46)",
    age_median = "40 years",
    weight_range = "5.3-132 kg",
    weight_median = "79 kg",
    sex_female_pct = 0,
    race_ethnicity = "not reported; Netherlands and United Kingdom cohort",
    disease_state = "Severe (72%, FIX < 0.01 IU/mL) or moderate (28%) hemophilia B undergoing minor (53%) or major (47%) elective surgery; on prophylaxis 31%, chronic hepatitis C 40%, historical inhibitors 5%",
    dose_range = "Perioperative FIX concentrate with a loading bolus of about 100 IU/kg, then intermittent boluses (78% of procedures) or continuous infusion (22%); median 7 doses per occasion (range 1-52)",
    regions = "Netherlands (5 hemophilia treatment centres) and United Kingdom (5 centres; 79% of patients); OPTI-CLOT, surgeries 2000-2015",
    notes = "Retrospective observational cohort; demographics from Table 1. Recombinant FIX (BeneFix) in 201 and plasma-derived FIX in 54 of 255 procedures. FIX measured by one-stage assay; the historically lowest endogenous baseline was subtracted from every observation. Pre-surgery FIX above baseline (0.01-0.67 IU/mL) was present in 138 of 255 procedures. Hemophilia B is X-linked, so the cohort is taken as male; the paper does not tabulate sex."
  )

  ini({
    # Structural parameters for a 70 kg, 34-year-old severe hemophilia B patient
    # receiving recombinant FIX (Table 2 footnote), 'Final model - Estimate'.
    lcl <- log(284); label("Clearance at 70 kg (mL/h)") # Table 2 final: CL 284 mL/h/70 kg [266-302]
    lvc <- log(5450); label("Central volume of distribution at 70 kg (mL)") # Table 2 final: V1 5450 mL/70 kg [5005-5895]
    lq <- log(110); label("Intercompartmental clearance to peripheral1 at 70 kg (mL/h)") # Table 2 final: Q2 110 mL/h/70 kg [86-134]
    lvp <- log(4800); label("Peripheral1 volume of distribution at 70 kg (mL)") # Table 2 final: V2 4800 mL/70 kg [3793-5807]
    lq2 <- log(1610); label("Intercompartmental clearance to peripheral2 at 70 kg (mL/h)") # Table 2 final: Q3 1610 mL/h/70 kg [-32 to 3252]
    lvp2 <- log(2040); label("Peripheral2 volume of distribution at 70 kg (mL)") # Table 2 final: V3 2040 mL/70 kg [1344-2736]

    # Virtual-dose bioavailability: estimated in the structural model and not
    # reported for the final model ('ND'); carried at its structural value.
    lfvirtual <- fixed(log(0.998)); label("Bioavailability of the 8250 IU virtual pre-surgery dose (fraction)") # Table 2 structural: Virtual dose 0.998 (RSE 22.0%); final 'ND'

    # Allometric exponents fixed a priori (Methods: 'allometric scaling with
    # the 3/4 rule'; final-model equations below Table 2).
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of (WT/70) on CL, Q2 and Q3 (unitless)") # Table 2 equation: CL = 284 * (BW/70)^0.75 ...
    cov_wt_vc <- fixed(1); label("Allometric exponent of (WT/70) on V1, V2 and V3 (unitless)") # Table 2 equation: V1 = 5450 * (BW/70)^1.0 ...

    # Covariate effects (Table 2 final; form from the equations below Table 2).
    cov_age_cl <- -0.0089; label("Fractional change in CL per year of age below 34 years (1/year)") # Table 2 final: CL % change with age different from 34 years -0.89 [-1.4 to -0.4]
    cov_age_vc <- -0.0115; label("Fractional change in V1 per year of age below 34 years (1/year)") # Table 2 final: V1 % change with age different from 34 years -1.15 [-1.7 to -0.6]
    cov_form_fix_pd_cl <- 0.888; label("Multiplicative factor on CL for a plasma-derived FIX product (unitless)") # Table 2 final: CL, plasma-derived product (%) 88.8 [83.8-93.8]
    cov_form_fix_pd_vc <- 0.827; label("Multiplicative factor on V1 for a plasma-derived FIX product (unitless)") # Table 2 final: V1, plasma-derived product (%) 82.7 [74.7-90.7]
    cov_dis_hemophilia_b_mod_vc <- 0.895; label("Multiplicative factor on V1 for moderate hemophilia B (unitless)") # Table 2 final: V1, if moderate hemophilia patient (%) 89.5 [82.8-96.2]

    # IIV, exponential; %CV taken as sqrt(exp(omega^2) - 1) * 100, so
    # omega^2 = log(1 + CV^2); covariance = r * sqrt(omega2_CL * omega2_V1).
    etalcl + etalvc ~ c(
      0.0336524,
      0.0304050, 0.0343715
    ) # Table 2 final: IIV CL 18.5 %CV, IIV V1 18.7 %CV, correlation CL-V1 89.4 %

    # Virtual-dose IIV and IOV, fixed to the structural-model values during the
    # covariate analysis (Results, 'Covariate analysis'); final column 'ND'.
    etalfvirtual ~ fixed(0.638176) # Table 2 structural: IIV on virtual dose 94.5 %CV; log(1 + 0.945^2)
    etaiov_lfvirtual_1 ~ fixed(0.627198) # Table 2 structural: IOV on virtual dose 93.4 %CV; log(1 + 0.934^2)

    # Proportional residual error on the linear scale.
    propSd <- 0.219; label("Proportional residual error (fraction)") # Table 2 final: Proportional residual error 21.9 %CV [20.2-23.6]
  })
  model({
    # Final-model equations below Table 2:
    #   CL = 284 * (BW/70)^0.75 * (1 - 0.0089 * (Age - 34))^(AGE < 34) *
    #        0.888^(plasma-derived product)
    #   V1 = 5450 * (BW/70)^1.0 * (1 - 0.0115 * (Age - 34))^(AGE < 34) *
    #        0.827^(plasma-derived product) * 0.895^(moderate hemophilia)
    if (AGE < 34) {
      fage_cl <- 1 + cov_age_cl * (AGE - 34)
      fage_vc <- 1 + cov_age_vc * (AGE - 34)
    } else {
      fage_cl <- 1
      fage_vc <- 1
    }

    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * fage_cl * cov_form_fix_pd_cl^FORM_FIX_PD
    vc <- exp(lvc + etalvc) *
      (WT / 70)^cov_wt_vc *
      fage_vc *
      cov_form_fix_pd_vc^FORM_FIX_PD *
      cov_dis_hemophilia_b_mod_vc^DIS_HEMOPHILIA_B_MOD
    q <- exp(lq) * (WT / 70)^cov_wt_cl
    vp <- exp(lvp) * (WT / 70)^cov_wt_vc
    q2 <- exp(lq2) * (WT / 70)^cov_wt_cl
    vp2 <- exp(lvp2) * (WT / 70)^cov_wt_vc

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # Real FIX doses (bolus or continuous infusion) enter central with F = 1.
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1 - k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # The virtual 8250 IU dose is given to `virtual` 120 h before surgery and
    # follows the same disposition; IIV and IOV act on its bioavailability.
    d/dt(virtual) <- -kel * virtual - k12 * virtual + k21 * virtual_peripheral1 - k13 * virtual + k31 * virtual_peripheral2
    d/dt(virtual_peripheral1) <- k12 * virtual - k21 * virtual_peripheral1
    d/dt(virtual_peripheral2) <- k13 * virtual - k31 * virtual_peripheral2
    # One simulated subject stands for one surgical occasion, so the IOV eta
    # is a single draw per subject.
    fvirtual <- exp(lfvirtual + etalfvirtual)
    f(virtual) <- fvirtual * exp(etaiov_lfvirtual_1)

    # FIX activity above the endogenous baseline: dose in IU over V1 in mL
    # gives IU/mL.
    Cc <- (central + virtual) / vc
    Cc ~ prop(propSd)
  })
}
