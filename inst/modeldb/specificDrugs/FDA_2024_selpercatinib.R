FDA_2024_selpercatinib <- function() {
  description <- paste(
    "Two-compartment population PK model for oral selpercatinib (RETEVMO, a",
    "selective RET kinase inhibitor) in adults and adolescents with",
    "RET-altered advanced solid tumors, fitted by the sponsor (Eli Lilly,",
    "report ELIL-PMX-SELPERCATINIB-5424, run32) to 9236 plasma",
    "concentrations from 1070 patients in LIBRETTO-001 (LOXO-RET-17001),",
    "J2G-GH-JZJK and LIBRETTO-431 (J2G-MC-JZJC, NSCLC)",
    "and reviewed by the FDA for NDA 213246 Supplement 11 (Table 19.5).",
    "Absorption is sequential zero-order (Dur = 1.1 h) then first-order",
    "(ka = 1.4 1/h); typical apparent values for a 70 kg patient with NSCLC",
    "or thyroid cancer at the 160 mg reference dose are CL/F = 5.4 L/h,",
    "Vc/F = 104 L, Q/F = 31 L/h and Vp/F = 93 L. CL/F falls linearly with",
    "the administered dose (-0.25% per mg around 160 mg) and is 18% higher",
    "in medullary thyroid cancer and 11% higher in other tumor types than",
    "in the NSCLC + thyroid cancer reference; Asian race raises relative",
    "bioavailability by 16%. Body-weight allometry (exponents 0.75 on CL/F",
    "and Q/F, 1 on Vc/F and Vp/F, reference 70 kg), the 160 mg dose centring",
    "and Frel = 1 are not printed in the review and are carried from the",
    "sponsor's previously developed adult model as published in",
    "Liu_2025_selpercatinib. IIV on CL/F (45%), Vc/F (69%), ka (73%) and",
    "Dur (57%); proportional (26%) plus additive (55 ng/mL) residual error.",
    sep = " "
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and",
    "Research. NDA 213246 Supplement 11 (SUPPL-11), Retevmo (selpercatinib)",
    "capsules and tablets, Eli Lilly and Co. NDA/BLA Multi-disciplinary",
    "Review and Evaluation, Section 19.4.1 Population PK Analysis",
    "(Tables 19.2-19.5, review pp. 157-167); approval date 2024-09-27.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2026/213246Orig1s011.pdf.",
    "Fixed allometric, dose-centring and Frel terms as published for the",
    "sponsor's adult model in: Liu D, van der Walt JS. Population",
    "Pharmacokinetics Modeling of Selpercatinib to Support Posology in",
    "Pediatric Patients With RET-Altered Metastatic Thyroid Cancer or Solid",
    "Tumors. CPT Pharmacometrics Syst Pharmacol. 2025;14(11):1848-1856.",
    "doi:10.1002/psp4.70042.",
    sep = " "
  )
  vignette <- "FDA_2024_selpercatinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  dosing <- "depot"

  # Table 19.5 abbreviations: 'Dur=duration of zero-order absorption';
  # review text 'two-compartment disposition, sequential zero- and first-order
  # absorption, and first-order elimination' (review p. 164).
  compartmentData <- list(
    depot = list(analyte = "selpercatinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "selpercatinib", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "selpercatinib", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight at baseline",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline, time-fixed. Review Table 19.3: overall median 65.9 kg",
        "(mean 69.7, SD 18.6, range 26.8-179). Table 19.1 lists body weight",
        "among the intrinsic factors of the final model and the Conclusions",
        "(review p. 167) name weight as a covariate, but Table 19.5 prints",
        "no exponent and no reference weight. The fixed allometric form",
        "(WT/70)^0.75 on CL/F and Q/F and (WT/70)^1 on Vc/F and Vp/F is",
        "taken from the sponsor's adult model as published in Liu 2025",
        "(Methods 'Population PK Analysis', Table 2); see the vignette",
        "Assumptions."
      ),
      source_name = "Body weight"
    ),
    DOSE = list(
      description = "Administered selpercatinib dose per administration",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying, per administration (not per day). Table 19.4 tabulates",
        "dose as a 'subject nonspecific' covariate (dose records 20-360 mg;",
        "72.4% of records at 160 mg) and Table 19.5 prints 'Effect of dose",
        "on CL/F (%/mg)' = -0.25 without a centring value. The 160 mg",
        "centring is the one stated for the sponsor's model in Liu 2025",
        "(Table 2 covariate functions; Table S2 footnote b). The effect is",
        "linear: the multiplier (1 - 0.0025 * (DOSE - 160)) reaches zero",
        "at DOSE = 560 mg; keep DOSE within the 20-360 mg range fitted."
      ),
      source_name = "Dose"
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Asian)",
      notes = paste(
        "Per-subject, time-fixed. Review Table 19.4: 384/1070 (35.9%) Asian",
        "(193 of 803 in LIBRETTO-001, all 77 in J2G-GH-JZJK, 114 of 190 in",
        "J2G-MC-JZJC); 13 (1.2%) missing. Acts on relative bioavailability",
        "('Effect of Asian race on Frel (%)' = 16, Table 19.5)."
      ),
      source_name = "Race / Asian ethnicity"
    ),
    TUMTP_MTC = list(
      description = "RET-mutant medullary thyroid cancer indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (NSCLC or RET fusion-positive thyroid cancer when TUMTP_OTHER = 0)",
      notes = paste(
        "Per-subject, time-fixed. Review Table 19.4 'Tumor type': RET-mutant",
        "MTC 338/1070 (31.6%). Table 19.5 footnote b: 'The reference tumor",
        "type is NSCLC+TC'; 'Effect of MTC tumor type = 1 (reference) +",
        "effect estimate (MTC)'."
      ),
      source_name = "Tumor type"
    ),
    TUMTP_OTHER = list(
      description = "Other (non-MTC, non-NSCLC, non-thyroid) RET-altered tumor type indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (NSCLC or RET fusion-positive thyroid cancer when TUMTP_MTC = 0)",
      notes = paste(
        "Per-subject, time-fixed. Pool composition: every tumor type other",
        "than RET-mutant MTC, RET fusion-positive NSCLC and RET",
        "fusion-positive thyroid cancer, i.e. the 'Other' row of review",
        "Table 19.4, n = 100/1070 (9.3%; 75 in LIBRETTO-001, 25 in",
        "J2G-GH-JZJK), not itemised by histology. The reference pools",
        "RET fusion-positive NSCLC (570, 53.3%) with RET fusion-positive",
        "thyroid cancer (62, 5.8%). At most one of TUMTP_MTC and",
        "TUMTP_OTHER is 1."
      ),
      source_name = "Tumor type"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Baseline age",
      units = "years",
      type = "continuous",
      notes = "Summarised in Table 19.3 (median 58.0, range 15-92 years); not in the final model."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Summarised in Table 19.4 (531/1070, 49.6% female); not in the final model."
    ),
    CRCL = list(
      description = "Baseline creatinine clearance",
      units = "mL/min",
      type = "continuous",
      notes = "Summarised in Table 19.3 (median 91.0, range 20.7-762 mL/min); not in the final model."
    ),
    CONMED_CYP3A4_INHIBITOR = list(
      description = "Concomitant CYP3A4 inhibitor use",
      units = "(binary)",
      type = "binary",
      notes = "Summarised in Table 19.4 (any inhibitor 295/1070, 27.6%); Table 19.1 lists no extrinsic factor in the final model."
    ),
    CONMED_ANTACID = list(
      description = "Concomitant acid-reducing agent (proton pump inhibitor or H2 receptor antagonist) use",
      units = "(binary)",
      type = "binary",
      notes = "Summarised in Table 19.4 (442/1070, 41.3%); Table 19.1 lists no extrinsic factor in the final model."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1070,
    n_observations = 9236,
    n_studies = 3,
    studies = paste(
      "LOXO-RET-17001 (LIBRETTO-001, phase 1/2, advanced solid tumors,",
      "N = 803; data cut-off 13 January 2023), J2G-GH-JZJK (N = 77, all of",
      "Chinese ethnicity per Table 19.4) and J2G-MC-JZJC (LIBRETTO-431, in",
      "RET fusion-positive NSCLC, N = 190: 150 selpercatinib-arm patients",
      "and 40 control-arm patients who crossed over to selpercatinib; data",
      "cut-off 1 May 2023). Review Tables 19.2-19.4.",
      sep = " "
    ),
    age_range = "15-92 years (median 58.0)",
    weight_range = "26.8-179 kg (median 65.9, mean 69.7)",
    sex_female_pct = 49.6,
    race_ethnicity = c(
      White = 56.6,
      Asian = 35.9,
      Black = 2.6,
      AmericanIndian_AlaskaNative = 0.5,
      PacificIslander = 0.1,
      Other = 3.0,
      Missing = 1.2
    ),
    disease_state = paste(
      "RET-altered advanced or metastatic solid tumors: RET fusion-positive",
      "NSCLC 570 (53.3%), RET-mutant medullary thyroid cancer 338 (31.6%),",
      "RET fusion-positive thyroid cancer 62 (5.8%), other tumor types",
      "100 (9.3%) (Table 19.4).",
      sep = " "
    ),
    dose_range = paste(
      "Oral selpercatinib; starting doses 20-240 mg (976/1070, 91.2%, started",
      "at 160 mg; adult regimen 160 mg twice daily, 120 mg twice daily below",
      "50 kg); dose records 20-360 mg, 72.4% at 160 mg (Table 19.4).",
      sep = " "
    ),
    notes = paste(
      "Model fitted by the sponsor in NONMEM 7.5.1 (run32.lst) as an update",
      "of its previously developed adult model (ELIL-PMX-SELPERCATINIB-4567),",
      "and verified by the FDA reviewer ('no significant discordance').",
      "Observations used were 94.9% of the available records.",
      sep = " "
    )
  )

  ini({
    # Table 19.5 'NONMEM parameter estimates for the Final Model' (review
    # p. 164, PDF p. 214; source run32.lst). All disposition values are
    # apparent (/F). Typical values apply at 70 kg, DOSE = 160 mg,
    # NSCLC or thyroid cancer, non-Asian.
    lcl <- log(5.4)  ; label("Apparent clearance CL/F at 160 mg, 70 kg, NSCLC+TC (L/h)")    # Table 19.5 'CL/F (L/h)' = 5.4 (RSE 2.4%)
    lvc <- log(104)  ; label("Apparent central volume Vc/F at 70 kg (L)")                    # Table 19.5 'Vc/F (L)' = 104 (RSE 5.7%)
    lvp <- log(93)   ; label("Apparent peripheral volume Vp/F at 70 kg (L)")                 # Table 19.5 'Vp/F (L)' = 93 (RSE 4.4%)
    lq  <- log(31)   ; label("Apparent intercompartmental clearance Q/F at 70 kg (L/h)")     # Table 19.5 'Q/F (L/h)' = 31 (RSE 7.5%)
    lka <- log(1.4)  ; label("First-order absorption rate constant (1/h)")                   # Table 19.5 'ka (1/h)' = 1.4 (RSE 8.4%)
    ld1 <- log(1.1)  ; label("Duration of zero-order absorption into the depot (h)")         # Table 19.5 'Dur (h)' = 1.1 (RSE 4.4%)

    # Frel is the anchor that the Asian-race effect multiplies; Table 19.5
    # prints only the effect. Fixed at 1 as in the sponsor's adult model
    # (Liu 2025 Table 2 'F1 (fraction) 1.00 Fixed').
    lfdepot <- fixed(log(1)) ; label("Relative bioavailability Frel in non-Asian patients (fraction)") # not printed in the review; carried from Liu 2025 Table 2

    # Allometric exponents: not printed in the review (Table 19.1 and the
    # Conclusions name weight as a covariate). Fixed values and the 70 kg
    # reference carried from the sponsor's adult model, Liu 2025 Methods
    # 'Population PK Analysis' and Table 2 covariate functions.
    cov_wt_cl <- fixed(0.75) ; label("Allometric exponent on CL/F and Q/F, reference 70 kg (unitless)")  # carried from Liu 2025 Methods / Table 2
    cov_wt_vc <- fixed(1)    ; label("Allometric exponent on Vc/F and Vp/F, reference 70 kg (unitless)") # carried from Liu 2025 Methods / Table 2

    # Covariate effects, printed as percentages and entered as fractions.
    # Table 19.5 footnote b: CL = CL_pop x (1 + effect) for the MTC and
    # 'other' tumor types against the NSCLC+TC reference. The dose effect
    # is per mg around 160 mg (centring carried from Liu 2025 Table S2
    # footnote b).
    cov_dose_cl           <- -0.0025 ; label("Linear effect of dose on CL/F per mg above 160 mg (1/mg)")     # Table 19.5 'Effect of dose on CL/F (%/mg)' = -0.25 (RSE 184%), /100
    cov_tumtp_mtc_cl      <- 0.18    ; label("Fractional change in CL/F for medullary thyroid cancer (fraction)") # Table 19.5 'Effect of MTC tumor type on CL/F (%)' = 18 (RSE 23%), /100
    cov_tumtp_other_cl    <- 0.11    ; label("Fractional change in CL/F for other tumor types (fraction)")   # Table 19.5 'Effect of other tumor types on CL/F (%)' = 11 (RSE 49%), /100
    cov_race_asian_fdepot <- 0.16    ; label("Fractional change in Frel for Asian race (fraction)")          # Table 19.5 'Effect of Asian race on Frel (%)' = 16 (RSE 20%), /100

    # IIV printed as CV%; entered as log-normal variances omega^2 =
    # log(CV^2 + 1), the convention used for the same sponsor's model in
    # Liu_2025_selpercatinib. No covariance terms are printed.
    #   CL/F 45% -> 0.1844027; Vc/F 69% -> 0.3894035
    #   ka   73% -> 0.4271614; Dur  57% -> 0.2813370
    etalcl ~ 0.1844027 # Table 19.5 'CL/F' IIV 45% (RSE 30%, shrinkage 4%)
    etalvc ~ 0.3894035 # Table 19.5 'Vc/F' IIV 69% (RSE 7.6%, shrinkage 38%)
    etalka ~ 0.4271614 # Table 19.5 'ka' IIV 73% (RSE 12%, shrinkage 60%)
    etald1 ~ 0.2813370 # Table 19.5 'Dur' IIV 57% (RSE 5.8%, shrinkage 57%)

    propSd <- 0.26 ; label("Proportional residual error (fraction)") # Table 19.5 'Proportional residual error' = 26% (RSE 16%)
    addSd  <- 55   ; label("Additive residual error (ng/mL)")        # Table 19.5 'Additive residual error SD (ng/mL)' = 55 (RSE 33%)
  })

  model({
    # Individual parameters. Tumor-type multiplier per Table 19.5 footnote b;
    # allometry, dose centring and Frel anchor per the sponsor's adult model
    # (Liu 2025 Table 2 covariate functions).
    tumor_cl <- 1 + cov_tumtp_mtc_cl * TUMTP_MTC + cov_tumtp_other_cl * TUMTP_OTHER
    cl <- exp(lcl + etalcl) * (1 + cov_dose_cl * (DOSE - 160)) * tumor_cl * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    vp <- exp(lvp) * (WT / 70)^cov_wt_vc
    q <- exp(lq) * (WT / 70)^cov_wt_cl
    ka <- exp(lka + etalka)
    d1 <- exp(ld1 + etald1)
    fdepot <- exp(lfdepot) * (1 + cov_race_asian_fdepot * RACE_ASIAN)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Sequential zero- then first-order absorption: doses enter depot over
    # dur(depot) (dose records need rate = -2), then drain first-order.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- fdepot
    dur(depot) <- d1

    # mg / L = ug/mL; x1000 gives ng/mL, the scale of the additive error.
    Cc <- central / vc * 1000
    Cc ~ add(addSd) + prop(propSd)
  })
}
