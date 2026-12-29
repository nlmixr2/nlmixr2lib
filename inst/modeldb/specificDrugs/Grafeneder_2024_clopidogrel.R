Grafeneder_2024_clopidogrel <- function() {
  description <- paste(
    "Joint parent-plus-active-metabolite population PK model for oral",
    "clopidogrel in chronic hemodialysis patients and healthy volunteers",
    "(Grafeneder 2024). The model is parameterized in MOLAR units: the",
    "authors converted doses and concentrations to molar quantities before",
    "fitting, so amounts are in nmol, concentrations in nM, and the",
    "metabolite-formation step needs no molecular-weight scaling because",
    "one mole of clopidogrel yields one mole of the active metabolite. A",
    "hepatic first-pass compartment (`liver`) sits between the absorption",
    "depot and the central compartment; its volume is set equal to the",
    "central volume (VH = Vc) because the two were not separately",
    "identifiable. Clopidogrel itself is a two-compartment drug",
    "(`central` + `peripheral1`) exchanging with the liver at Qc and with",
    "the periphery at Qp, and its only elimination is the total hepatic",
    "metabolic clearance CLCLO out of the liver compartment. A fixed",
    "fraction fm = 0.125 of that total metabolic flux forms the active",
    "metabolite (CAM, the H4 thiol; one compartment `central_h4`); the",
    "remaining 0.875 leaves as unmeasured other metabolites and is not",
    "carried as a state. fm is held on the logit scale so individual",
    "values stay in (0, 1). The single retained covariate is chronic",
    "maintenance hemodialysis, which lowers total clopidogrel clearance by",
    "82.7% (CLCLO = CLCLO_HV * (1 - 0.827) for dialysis patients). Body",
    "weight and CYP2C19 genotype were screened and not retained.",
    sep = " "
  )

  reference <- "Grafeneder J, van Os W, Minichmayr IK, Kovacevic Miljevic KD, Reiter B, Saemann MD, Machold-Fabrizii V, Ahmed A, Spechtl P, Omic H, Sunder-Plassmann R, Jilma B, Schoergenhofer C, Eskandary F. Prospective Trial on the Pharmacokinetics of Clopidogrel in Hemodialysis Patients. Kidney Int Rep. 2024;9(10):2996-3006. doi:10.1016/j.ekir.2024.07.029"
  vignette <- "Grafeneder_2024_clopidogrel"
  units <- list(time = "h", dosing = "nmol", concentration = "nM")

  compartmentData <- list(
    depot = list(analyte = "clopidogrel", units = "nmol", specimen = "administration site", verified = TRUE),
    liver = list(analyte = "clopidogrel", units = "nmol", specimen = "tissue", verified = TRUE),
    central = list(analyte = "clopidogrel", units = "nmol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "clopidogrel", units = "nmol", specimen = "plasma", verified = TRUE),
    central_h4 = list(
      analyte = "clopidogrel active metabolite (H4 thiol)",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    RRT_HEMODIAL_STATUS = list(
      description = "Chronic maintenance intermittent-hemodialysis status: 1 = patient undergoing maintenance hemodialysis (the HDP study group); 0 = healthy volunteer with normal renal function (the HV study group).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (healthy volunteer, HV).",
      notes = "Grafeneder 2024 developed this as the study-group covariate (HV vs HDP) acting on total clopidogrel clearance. HDPs were on maintenance intermittent hemodialysis and received chronic clopidogrel 75 mg once daily; HVs had normal renal function. Supplement Table S1 estimates COV_CLCLO,HD = -0.827 (RSE 5.3%) with the relationship CLCLO = CLCLO_HV * (1 + COV_CLCLO,HD * HD), HD = 1 for hemodialysis patients, so dialysis patients have 82.7% lower total clopidogrel clearance (and thus CAM formation rate). Supplement: no significant study-group effect was found on the central volume or on fm, and separate clearances for the CYP2C19 genotype groups were not supported, so hemodialysis status is the only retained covariate.",
      source_name = "study group (HD)"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Allometric scaling of clearance and volume parameters (fixed exponents 0.75 and 1) was assessed but 'did not result in a considerable improvement and was thus not included in the final model' (Grafeneder 2024 Supplement, Results). Body mass index was 26.9 (25.4-30.9) kg/m2 in HVs and 29.2 (22.4-30.5) kg/m2 in HDPs (Table 1)."
    ),
    CYP2C19 = list(
      description = "CYP2C19 metabolizer phenotype (poor / intermediate / normal / rapid / ultrarapid)",
      units = "(categorical)",
      type = "categorical",
      notes = "Genotype was investigated as a categorical covariate on total clopidogrel clearance, with rapid and ultrarapid metabolizers grouped together. 'Estimating separate CLCLO parameters for the different genotype groups was not supported with respect to statistical significance and diagnostic plots' (Grafeneder 2024 Supplement, Results). The genotype distribution was strongly imbalanced between groups (rapid/ultrarapid metabolizers almost exclusively HDPs), which the authors note makes the 82.7% clearance reduction a conservative estimate."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 32L,
    n_studies = 1L,
    n_observations = "For the modeled clopidogrel and CAM concentrations, 11.3% (clopidogrel) and 16.0% (CAM) of observations were below the lower limit of quantification; BLQ values were removed (M1 method) after the M3 method gave convergence issues (Grafeneder 2024 Supplement, Methods). Three outlying predose concentrations (n = 2 clopidogrel, n = 1 CAM) were excluded from the final-model dataset as implausible.",
    age_range = "Age (median, IQR) 56 (53-57) years in HVs and 65 (60-68) years in HDPs (Table 1).",
    weight_range = "Body mass index 26.9 (25.4-30.9) kg/m2 in HVs and 29.2 (22.4-30.5) kg/m2 in HDPs; individual body weights were not tabulated (Table 1).",
    sex_female_pct = 21,
    disease_state = "Two groups: healthy volunteers with normal renal function (HV, n = 16 recruited, 1 screen-failure excluded) and patients on chronic maintenance intermittent hemodialysis receiving clopidogrel 75 mg once daily for >= 1 week (HDP, n = 17). ESRD etiologies among HDPs: diabetic nephropathy 35%, vascular nephropathy 18%, glomerulonephritis 12%, ADPKD 6%, other 29%. Median time on hemodialysis 2 (1-4) years. Inflammation markers (C-reactive protein, interleukin-6, serum amyloid A) were significantly higher in HDPs.",
    dose_range = "HDPs took their usual clopidogrel 75 mg once-daily dose under observation after an overnight fast. HVs received a 300 mg loading dose on day 1, then 75 mg once daily for 6 days, with the day-7 75 mg dose given at the study ward; the model reproduces the once-daily 75 mg maintenance regimen. All participants also received 40 mg intravenous pantoprazole (a CYP2C19 probe, analyzed by NCA only and not part of this model). PK samples at predose and 15 and 30 min and 1, 2, 3 and 4 h after the clopidogrel dose.",
    regions = "Two centers in Vienna, Austria (Medical University of Vienna and Clinic Ottakring); recruited June 2020 to October 2021.",
    notes = "Prospective multicenter study, EudraCT 2019-004577-86. Doses and concentrations were converted to molar units before modeling; the model is therefore parameterized in nmol / nM (lower limit of quantification 0.1 ng/mL for clopidogrel and CAM). Estimation in NONMEM 7.4 with FOCE-I, assisted by PsN and Pirana. Clopidogrel bioavailability was fixed at 100%, so the structural volumes and clearances are apparent oral parameters. The hepatic compartment represents first-pass metabolism; its volume was fixed equal to the central volume. Platelet aggregation (ADP-induced Multiplate, VASP PRI) was measured but not part of the PK model."
  )

  ini({
    # ==================================================================
    # CLOPIDOGREL (PARENT) STRUCTURAL PARAMETERS
    # ==================================================================
    # Molar parameterization (Grafeneder 2024 Supplement, Methods:
    # 'clopidogrel and CAM doses and concentrations were converted to
    # molar units based on their respective molecular weights prior to
    # modeling'). Volumes in L, clearances in L/h, amounts in nmol,
    # concentrations in nM. The apparent volumes and clearances are large
    # because clopidogrel undergoes near-complete first-pass metabolism
    # and no absolute bioavailability term is identifiable from oral data
    # (F fixed to 1). All values are from Supplement Table S1
    # ('Parameter estimates of the final population pharmacokinetic
    # model'); the parenthesised number there is the %RSE.

    lka <- log(2.40)
    label("First-order absorption rate constant depot -> liver (1/h)") # Grafeneder 2024 Table S1: ka = 2.40 1/h (%RSE 13.5)

    ltlag <- log(0.122)
    label("Absorption lag time (h)") # Grafeneder 2024 Table S1: Tlag = 0.122 h (%RSE 11.0)

    lcl <- log(18100)
    label("Total clopidogrel metabolic clearance out of the liver compartment in healthy volunteers (L/h)") # Grafeneder 2024 Table S1: CLCLO,HV = 18,100 L/h (%RSE 17.6); this is the parent's only elimination pathway

    cov_hemodial_cl <- -0.827
    label("Relative difference in total clopidogrel clearance for hemodialysis patients; CLCLO = CLCLO_HV * (1 + cov_hemodial_cl * RRT_HEMODIAL_STATUS) (unitless)") # Grafeneder 2024 Table S1: COV_CLCLO,HD = -0.827 (%RSE 5.3); footnote 'CLCLO = CLCLO,HV * (1 + COV_CLCLO,HD * HD)'

    lvc <- log(1930)
    label("Clopidogrel central volume; the hepatic volume VH is set equal to it (L)") # Grafeneder 2024 Table S1: VC,CLO = VH,CLO = 1,930 L (%RSE 19.7); Supplement Methods: 'The volume of the hepatic compartment was set to be the same as the central volume'

    lvp <- log(5560)
    label("Clopidogrel peripheral volume (L)") # Grafeneder 2024 Table S1: VP,CLO = 5,560 L (%RSE 13.2)

    lq_liver <- log(4370)
    label("Inter-compartmental clearance liver <-> central (L/h)") # Grafeneder 2024 Table S1: QC = 4370 L/h (%RSE 14.1); footnote 'intercompartmental CL between hepatic and central compartment'

    lq <- log(3090)
    label("Inter-compartmental clearance central <-> peripheral1 (L/h)") # Grafeneder 2024 Table S1: QP = 3,090 L/h (%RSE 13.4); footnote 'intercompartmental CL between central and peripheral compartment'

    # ==================================================================
    # ACTIVE METABOLITE (CAM / H4) STRUCTURAL PARAMETERS
    # ==================================================================
    # fm is the fraction of the TOTAL clopidogrel clearance that forms the
    # active metabolite. Supplement Table S1 flags it '0.125 FIX', and
    # Supplement Methods: 'The population estimate of fm was fixed at 0.125
    # according to previous evidence due to reasons of identifiability
    # [S1]. The individual fm values were constrained between 0 and 1
    # using a logit transformation.' It is therefore carried on the logit
    # scale, with the IIV eta additive on that scale.
    #   logit(0.125) = log(0.125 / 0.875) = -1.945910

    logitfm <- fixed(log(0.125 / (1 - 0.125)))
    label("Logit of the typical fraction of total clopidogrel clearance forming the active metabolite; logit(fm) (unitless)") # Grafeneder 2024 Table S1: fm = 0.125 FIX -> logit(0.125) = -1.94591

    lcl_h4 <- log(332)
    label("Active-metabolite (CAM) clearance (L/h)") # Grafeneder 2024 Table S1: CLCAM = 332 L/h (%RSE 12.8)

    lvc_h4 <- log(89.9)
    label("Active-metabolite (CAM) volume of distribution (L)") # Grafeneder 2024 Table S1: VCAM = 89.9 L (%RSE 20.6)

    # ==================================================================
    # INTER-INDIVIDUAL VARIABILITY
    # ==================================================================
    # Supplement Table S1 reports IIV only for CLCLO, VC,CLO and fm, each
    # as a CV% calculated (per the table footnote) as
    #   CV% = sqrt(exp(omega^2) - 1) * 100%,
    # so the variance is omega^2 = log((CV/100)^2 + 1). CLCLO and VC,CLO
    # carry a log-normal (exponential) eta; fm carries its eta additively
    # on the logit scale (Supplement Methods). No IIV was reported on CAM
    # clearance or volume.
    etalcl ~ 0.556622 # Grafeneder 2024 Table S1: IIV CLCLO = 86.3% CV -> log(0.863^2 + 1) = 0.556622
    etalvc ~ 0.682147 # Grafeneder 2024 Table S1: IIV VC,CLO = 98.9% CV -> log(0.989^2 + 1) = 0.682147
    etalogitfm ~ 1.059570 # Grafeneder 2024 Table S1: IIV_fm = 137.3% CV -> log(1.373^2 + 1) = 1.059570 (on the logit scale)

    # ==================================================================
    # RESIDUAL UNEXPLAINED VARIABILITY
    # ==================================================================
    # Clopidogrel carries a combined proportional + additive error; CAM is
    # proportional only (Supplement Table S1 reports RUVadd only for the
    # parent). The additive term is in the model's molar units (nM).
    propSd <- 0.439
    label("Clopidogrel proportional residual SD (fraction)") # Grafeneder 2024 Table S1: RUVprop,CLO = 43.9% CV (%RSE 7.2)

    addSd <- 0.306
    label("Clopidogrel additive residual SD (nM)") # Grafeneder 2024 Table S1: RUVadd,CLO = 0.306 nM (%RSE 15.3)

    propSd_h4 <- 0.497
    label("Active-metabolite (CAM) proportional residual SD (fraction)") # Grafeneder 2024 Table S1: RUVprop,CAM = 49.7% CV (%RSE 7.0)
  })

  model({
    # ------------------------------------------------------------------
    # Individual parameters. VH = Vc exactly (Supplement Methods), so the
    # hepatic volume is not a separate parameter and the individual Vc eta
    # propagates to both. The hemodialysis covariate scales the whole
    # individual clearance: CLCLO = CLCLO_HV * exp(eta) * (1 + (-0.827) *
    # HD), i.e. 82.7% lower for dialysis patients.
    # ------------------------------------------------------------------
    tlag <- exp(ltlag)
    ka <- exp(lka)
    vc <- exp(lvc + etalvc)
    vh <- vc
    vp <- exp(lvp)
    cl <- exp(lcl + etalcl) * (1 + cov_hemodial_cl * RRT_HEMODIAL_STATUS)
    q_liver <- exp(lq_liver)
    q <- exp(lq)

    # Individual active-metabolite fraction, logit scale (stays in (0, 1)
    # for any eta).
    fm <- expit(logitfm + etalogitfm)

    cl_h4 <- exp(lcl_h4)
    vc_h4 <- exp(lvc_h4)

    # ------------------------------------------------------------------
    # ODE system. Molar units, so the CAM formation flux is simply
    # fm * (total metabolic flux out of the liver); moles are conserved
    # and no molecular-weight scaling is needed. The remaining
    # (1 - fm) share of the hepatic metabolic flux leaves as unmeasured
    # 'other' metabolites and is not carried as a state.
    #   dAa/dt  = -ka * Aa
    #   dAH/dt  =  ka * Aa - (CLCLO + Qc)/VH * AH + Qc/Vc * Ac
    #   dAc/dt  =  Qc/VH * AH - (Qc + Qp)/Vc * Ac + Qp/Vp * Ap
    #   dAp/dt  =  Qp/Vc * Ac - Qp/Vp * Ap
    #   dAm/dt  =  fm * CLCLO/VH * AH - CLCAM/VCAM * Am
    # ------------------------------------------------------------------
    d/dt(depot) <- -ka * depot
    d/dt(liver) <- ka * depot -
      (cl + q_liver) / vh * liver +
      q_liver / vc * central
    d/dt(central) <- q_liver / vh * liver -
      (q_liver + q) / vc * central +
      q / vp * peripheral1
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1

    d/dt(central_h4) <- fm * cl / vh * liver -
      cl_h4 / vc_h4 * central_h4

    alag(depot) <- tlag

    # ------------------------------------------------------------------
    # Observations. Molar units throughout: amounts in nmol and volumes
    # in L give concentrations in nM directly (nmol / L = nM), matching
    # the scale on which the additive residual error (0.306 nM) was
    # estimated.
    # ------------------------------------------------------------------
    Cc <- central / vc
    Cc_h4 <- central_h4 / vc_h4

    Cc ~ prop(propSd) + add(addSd)
    Cc_h4 ~ prop(propSd_h4)
  })
}
