Ngo_2020_rivaroxaban <- function() {
  description <- "Preclinical (rat). Two-compartment population PK model for oral rivaroxaban (RIV) in male Wistar rats with carbamazepine (CBZ) and phenytoin (PHT) drug-drug-interaction covariates (Ngo 2020). Absorption is a parallel mixed zero- and first-order process: a fraction F1 of the dose enters a depot and is absorbed first-order with rate Ka (lymphatic uptake of the drug carried in its corn-oil vehicle), while the complementary fraction 1 - F1 enters the central compartment directly as a zero-order input of duration D2 after a lag Alag2 (solubility-limited transfer through the enterocyte capillary network and hepatic portal vein). Six days of pretreatment with either inducer acts through two fractional-change covariate terms: carbamazepine increases apparent clearance CL/F by 211 % and the zero-order absorption duration D2 by 33.9 %, phenytoin increases CL/F by 1030 % and D2 by 43.4 %. Disposition parameters are reported per kilogram of body weight, so the model multiplies them by the WT covariate. This is the primary source of the rat fit that Ngo 2023 (Ngo_2023_rivaroxaban_rat) reprints for its carbamazepine arm."
  reference <- "Ngo LT, Yang S-y, Tran QT, Kim SK, Yun H-y, Chae J-w. Effects of Carbamazepine and Phenytoin on Pharmacokinetics and Pharmacodynamics of Rivaroxaban. Pharmaceutics. 2020;12(11):1040. doi:10.3390/pharmaceutics12111040"
  vignette <- "Ngo_2020_rivaroxaban"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed. Ngo 2020 Table 4 reports every disposition parameter per kilogram (CL/F and Q/F in L/h/kg, Vc/F and Vp/F in L/kg), so multiplying by WT is the unit conversion those units denote rather than an estimated allometric relationship: the exponent is exactly 1 and there is no reference weight. Rats were weighed and dosed at 3 mg/kg (Ngo 2020 Section 2.2), so the predicted concentration profile is independent of WT whenever the dose is scaled with it. Individual weights are not reported; 0.25 kg (the average rat weight Ngo 2023 assumes for the same study) is a natural default.",
      source_name = "Body weight (implicit in the L/h/kg and L/kg parameter units)"
    ),
    CONMED_CBZ = list(
      description = "Carbamazepine pretreatment indicator: 1 = rat pretreated with carbamazepine 45 mg/kg orally twice daily for six days before the rivaroxaban dose (group GR2), 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no carbamazepine; the saline control group GR1)",
      notes = "Time-fixed: pretreatment ran on Days 1-6 and on Day 7 rivaroxaban was given 30 min after the morning carbamazepine dose (Ngo 2020 Section 2.2), so induction is established before the single rivaroxaban dose. Ngo 2020 codes the three groups as ONE index variable (1 = GR1 control, 2 = GR2 carbamazepine, 3 = GR3 phenytoin; Section 2.5.2); it is decomposed here into the two binaries CONMED_CBZ and CONMED_PHT, which are mutually exclusive in the study (no rat received both). Enters as fractional-change terms (1 + coefficient * CONMED_CBZ), not log-multiplicative ones: on CL/F (Ngo 2020 Equation 3, FCL = 2.11) and on D2 (Equation 4, FD2 = 0.339).",
      source_name = "group index = 2 (GR2)"
    ),
    CONMED_PHT = list(
      description = "Phenytoin pretreatment indicator: 1 = rat pretreated with phenytoin sodium 15 mg/kg orally twice daily for six days before the rivaroxaban dose (group GR3), 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no phenytoin; the saline control group GR1)",
      notes = "Time-fixed, same design as CONMED_CBZ (Ngo 2020 Section 2.2). Decomposed from the paper's single three-level group index (3 = GR3); mutually exclusive with CONMED_CBZ in the study. Enters as fractional-change terms on CL/F (Ngo 2020 Equation 3, FCL = 10.3) and on D2 (Equation 4, FD2 = 0.434, held fixed in the final model). The phenytoin CL/F effect is much larger than the noncompartmental CL/F ratio in Table 1 (7.46 vs 1.03 L/h/kg, about 7-fold); Ngo 2020 Discussion attributes the gap to plasma levels falling so fast after phenytoin that the elimination phase was poorly sampled.",
      source_name = "group index = 3 (GR3)"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "rivaroxaban", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "rivaroxaban", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "rivaroxaban", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "rat (male Wistar)",
    n_subjects = 24L,
    n_studies = 1L,
    weight_median = "not reported; doses were given per kg of measured body weight",
    sex_female_pct = 0,
    disease_state = "Healthy male Wistar rats (Orientbio, Seongnam, Republic of Korea) randomised into three groups: GR1 control (n = 12, rivaroxaban after saline pretreatment), GR2 (n = 6, after carbamazepine) and GR3 (n = 6, after phenytoin) (Ngo 2020 Section 2.2).",
    dose_range = "Single oral rivaroxaban 3 mg/kg in corn oil on Day 7, 30 min after the last pretreatment dose. Pretreatment twice daily on Days 1-6 (and the morning of Day 7): saline (GR1), carbamazepine 45 mg/kg (GR2) or phenytoin sodium 15 mg/kg (GR3). Doses were chosen from body-surface-area conversion of 20 mg/day rivaroxaban, 900 mg/day carbamazepine and 300 mg/day phenytoin in a 60 kg human, with rivaroxaban raised from about 2 to 3 mg/kg for assay sensitivity (Ngo 2020 Discussion).",
    regions = "Republic of Korea (Chungnam National University, Daejeon)",
    notes = "Plasma sampled before dosing and at 0.25, 0.5, 1, 2, 4, 8, 10 and 24 h after the rivaroxaban dose; LC-MS/MS assay linear over 10-1000 ng/mL (Ngo 2020 Sections 2.2-2.3). The base model was developed on GR1 only and the covariate model on all three groups. NONMEM 7.3.0, FOCE with interaction, via PsN 5.0.0 and Pirana 2.9.7 (Section 2.5.1). Prothrombin time was measured at 0, 1, 4, 8 and 10 h but analysed by NCA only (Table 2); no PD model was developed."
  )

  ini({
    # ====================================================================
    # Structural PK parameters -- Ngo 2020 Table 4, column 'Estimates'
    # (final covariate model 2.4). Clearances and volumes are per kg body
    # weight and are multiplied by WT in model().
    # ====================================================================
    lcl <- log(0.610); label("Apparent clearance CL/F per kg body weight in the control group (L/h/kg)")             # Ngo 2020 Table 4 TVCL/F = 0.61 L/h/kg (RSE 36.9 %); Equation 3 prints 0.610
    lvc <- log(0.693); label("Apparent central volume of distribution Vc/F per kg body weight (L/kg)")               # Ngo 2020 Table 4 Vc/F = 0.693 L/kg (RSE 44.2 %)
    lq  <- log(0.660); label("Apparent inter-compartmental clearance Q/F per kg body weight (L/h/kg)")                # Ngo 2020 Table 4 Q/F = 0.660 L/h/kg (RSE 21.4 %)
    lvp <- log(5.57);  label("Apparent peripheral volume of distribution Vp/F per kg body weight (L/kg)")            # Ngo 2020 Table 4 Vp/F = 5.57 L/kg (RSE 38.1 %)

    lka     <- log(2.27);         label("First-order absorption rate constant Ka of the depot arm (1/h)")                       # Ngo 2020 Table 4 Ka = 2.27 1/h (RSE 33.6 %)
    ld2     <- fixed(log(6.62));  label("Zero-order absorption duration D2 into the central compartment in the control group (h)")  # Ngo 2020 Table 4 TV D2 = 6.62 h (FIXED); Equation 4
    ltlag   <- fixed(log(0.501)); label("Lag time Alag2 before the zero-order absorption arm begins (h)")                       # Ngo 2020 Table 4 Alag2 = 0.501 h (FIXED)
    lfdepot <- log(0.250);        label("Fraction F1 of the dose absorbed by the first-order (depot) arm (unitless)")           # Ngo 2020 Table 4 F1 = 0.250 (RSE 9.10 %); 1 - F1 takes the zero-order route

    # ====================================================================
    # Inducer effects -- fractional changes from the control group,
    # Ngo 2020 Equations 2-4:
    #     CL/F = 0.610 * (1 + FCLgroup)
    #     D2   = 6.62  * (1 + FD2group)
    # with FCLgroup = 0 / 2.11 / 10.3 and FD2group = 0 / 0.339 / 0.434 for
    # GR1 / GR2 / GR3.
    # ====================================================================
    cov_conmed_cbz_cl <- 2.11;         label("Fractional increase in CL/F with carbamazepine pretreatment (unitless)")            # Ngo 2020 Table 4 FCLCBZ = 2.11 (RSE 69.7 %)
    cov_conmed_pht_cl <- 10.3;         label("Fractional increase in CL/F with phenytoin pretreatment (unitless)")                # Ngo 2020 Table 4 FCLPHT = 10.30 (RSE 71.8 %)
    cov_conmed_cbz_d2 <- 0.339;        label("Fractional increase in the zero-order duration D2 with carbamazepine pretreatment (unitless)")  # Ngo 2020 Table 4 FD2CBZ = 0.339 (RSE 17.2 %)
    cov_conmed_pht_d2 <- fixed(0.434); label("Fractional increase in the zero-order duration D2 with phenytoin pretreatment (unitless)")     # Ngo 2020 Table 4 FD2PHT = 0.434 (FIXED)

    # ====================================================================
    # Inter-individual variability -- Ngo 2020 Table 4 prints IIV as '%',
    # read as a CV and converted with omega^2 = log(CV^2 + 1).
    # ====================================================================
    etalcl ~ log(0.490^2 + 1)  # Ngo 2020 Table 4 IIV for CL/F = 49.0 % (RSE 35.0 %, shrinkage 23.0 %)
    etalvc ~ log(0.470^2 + 1)  # Ngo 2020 Table 4 IIV for Vc/F = 47.0 % (RSE 33.0 %, shrinkage 4.0 %)

    # ====================================================================
    # Residual error -- combined additive and proportional (Section 2.5.1).
    # ====================================================================
    addSd  <- 13.6;  label("Additive residual error on plasma rivaroxaban concentration (ng/mL)")        # Ngo 2020 Table 4 additive error = 13.6 ng/mL (RSE 35.8 %)
    propSd <- 0.232; label("Proportional residual error on plasma rivaroxaban concentration (fraction)")  # Ngo 2020 Table 4 proportional error = 23.2 % (RSE 17.2 %)
  })

  model({
    # Per-kg disposition parameters times WT give absolute L/h and L. The
    # inducer terms are fractional changes on the natural scale (Ngo 2020
    # Equations 2-4); CONMED_CBZ and CONMED_PHT are mutually exclusive.
    cl <- exp(lcl + etalcl) * WT *
      (1 + cov_conmed_cbz_cl * CONMED_CBZ + cov_conmed_pht_cl * CONMED_PHT)
    vc <- exp(lvc + etalvc) * WT
    q <- exp(lq) * WT
    vp <- exp(lvp) * WT
    ka <- exp(lka)
    d2 <- exp(ld2) *
      (1 + cov_conmed_cbz_d2 * CONMED_CBZ + cov_conmed_pht_d2 * CONMED_PHT)
    tlag <- exp(ltlag)
    fdepot <- exp(lfdepot)

    # Two-compartment disposition with parallel mixed-order absorption
    # (Ngo 2020 Figure 1). Each oral dose is encoded as two records at the
    # same time: one into depot (first-order arm, fraction F1, no lag) and
    # one into central with rate = -2 (zero-order arm, fraction 1 - F1,
    # duration D2, lag Alag2).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (cl / vc) * central -
      (q / vc) * central + (q / vp) * peripheral1
    d/dt(peripheral1) <- (q / vc) * central - (q / vp) * peripheral1

    f(depot) <- fdepot
    f(central) <- 1 - fdepot
    dur(central) <- d2
    alag(central) <- tlag

    # Dose in mg and vc in L give mg/L; x 1000 converts to ng/mL.
    Cc <- (central / vc) * 1000

    Cc ~ add(addSd) + prop(propSd)
  })
}
