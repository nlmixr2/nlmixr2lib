Romano_2021_chloroquine <- function() {
  description <- paste(
    "Paediatric-extrapolation population PK model for oral chloroquine in",
    "whole blood (Romano 2021), adapted from the adult Hoglund 2016 model by",
    "adding fixed allometric scaling on body weight (exponent 0.75 on every",
    "clearance, 1 on every volume, reference 70 kg). A one-transit-compartment",
    "absorption chain (ktr = 2 / MTT) feeds a two-compartment chloroquine",
    "disposition model; an additional formation clearance of 0.176 x CL",
    "drains chloroquine into a two-compartment desethylchloroquine model.",
    "Lung tissue and plasma concentrations are derived from the whole-blood",
    "concentration with the paper's fixed lung:blood ratio of 50 and",
    "blood:plasma ratio of 5. Used by the authors for clinical trial",
    "simulations of COVID-19 dosing in children aged 2-17 years.",
    sep = " "
  )
  reference <- paste(
    "Romano F, D'Agate S, Della Pasqua O. Model-Informed Repurposing of",
    "Medicines for SARS-CoV-2: Extrapolation of Antiviral Activity and Dose",
    "Rationale for Paediatric Patients. Pharmaceutics. 2021;13(8):1299.",
    "doi:10.3390/pharmaceutics13081299.",
    "Adult structural model and parameter values from Hoglund R, Moussavi Y,",
    "Ruengweerayut R, Cheomung A, Abelo A, Na-Bangchang K. Population",
    "pharmacokinetics of a three-day chloroquine treatment in patients with",
    "Plasmodium vivax infection on the Thai-Myanmar border. Malar J.",
    "2016;15:129. doi:10.1186/s12936-016-1181-1.",
    sep = " "
  )
  vignette <- "Romano_2021_sarscov2_paediatric_repurposing"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling of every clearance (exponent 0.75) and every",
        "volume (exponent 1) with reference weight 70 kg (Table S11 $PK).",
        "The paediatric virtual cohort spanned 12.5-100 kg."
      ),
      source_name = "WT"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "chloroquine", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "chloroquine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "chloroquine", units = "mg", specimen = "whole blood", verified = TRUE),
    peripheral1 = list(analyte = "chloroquine", units = "mg", specimen = "tissue", verified = TRUE),
    central_dcq = list(analyte = "desethylchloroquine", units = "mg", specimen = "whole blood", verified = TRUE),
    peripheral1_dcq = list(analyte = "desethylchloroquine", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 963L,
    age_range = "2-17 years (virtual paediatric cohort)",
    age_median = "10 years (IQR 6-13)",
    weight_range = "12.5-100 kg",
    weight_median = "39.4 kg (IQR 23.3-58.25)",
    disease_state = paste(
      "Virtual paediatric cohort (NHANES demographics) simulated for",
      "SARS-CoV-2 infection; adult parameter source: patients with",
      "Plasmodium vivax malaria (Hoglund 2016)."
    ),
    dose_range = paste(
      "Oral chloroquine base 25 mg/kg over 3 days (standard) or 50 mg/kg",
      "over 3 days (high dose), Table 2."
    ),
    regions = "United States (NHANES virtual cohort); adult source data Thailand",
    notes = paste(
      "No new estimation was performed: the adult Hoglund 2016 parameters",
      "were extrapolated to children with fixed allometric exponents",
      "(Romano 2021 Section 2.3 and Table S11). The 963 subjects are the",
      "NHANES virtual cohort used for the clinical trial simulations",
      "(Section 2.5)."
    )
  )

  ini({
    lmtt <- log(0.945)
    label("Mean transit time of the one-transit-compartment absorption chain MTT (h)") # Table S11 $THETA(5) 0.945 ('5.MT'); Table S1 prints 0.773 (Hoglund 2016)
    lcl <- log(6.13)
    label("Apparent chloroquine clearance CL/F at 70 kg (L/h)") # Table S11 $THETA(1) 6.13 ('1.CL/F L/h CQ (Q2)'); Table S1 CL/F 6.13
    lvc <- log(469)
    label("Apparent chloroquine central volume V2/F at 70 kg (L)") # Table S11 $THETA(2) 469; Table S1 VC/F 468
    lq <- log(37.8)
    label("Apparent chloroquine inter-compartmental clearance Q/F at 70 kg (L/h)") # Table S11 $THETA(6) 37.8; Table S1 Q/F 37.7
    lvp <- log(1600)
    label("Apparent chloroquine peripheral volume V4/F at 70 kg (L)") # Table S11 $THETA(7) 1600; Table S1 VP/F 1600

    lcl_dcq <- log(2.05)
    label("Apparent desethylchloroquine clearance at 70 kg (L/h)") # Table S11 $THETA(3) 2.05 ('3.CLM/F L/h M (CL)')
    lvc_dcq <- log(2.31)
    label("Apparent desethylchloroquine central volume V3/F at 70 kg (L)") # Table S11 $THETA(4) 2.31
    lq_dcq <- log(1.46)
    label("Apparent desethylchloroquine inter-compartmental clearance at 70 kg (L/h)") # Table S11 $THETA(11) 1.46
    lvp_dcq <- log(258)
    label("Apparent desethylchloroquine peripheral volume V5/F at 70 kg (L)") # Table S11 $THETA(8) 258

    lfdepot <- fixed(log(1))
    label("Relative oral bioavailability (unitless)") # Table S11 $THETA(12) (1) FIX

    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of body weight on all clearances (unitless)") # Table S11 $PK (WT/70)**0.75 on Q2, CL, Q, Q1
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on all volumes (unitless)") # Table S11 $PK (WT/70)**1 on V2, V3, V4, V5

    lkp_lung <- fixed(log(50))
    label("Lung tissue to whole-blood concentration ratio (unitless)") # Section 2.4 'CQ (ratio = 1:50)'
    lratio_plasma_central <- fixed(log(1 / 5))
    label("Plasma to whole-blood concentration ratio (unitless)") # Section 2.3 'a ratio of 5 was assumed for the correlation between whole blood-and-plasma levels of CQ'

    etalvc_dcq ~ 0.129 # Table S11 $OMEGA(4) 0.129 (ETA(4) on V3)
    etalvp ~ 0.0375 # Table S11 $OMEGA(7) 0.0375 (ETA(7) on V4)
    etalvp_dcq ~ 0.566 # Table S11 $OMEGA(8) 0.566 (ETA(8) on V5)
    etalfdepot ~ 0.0381 # Table S11 $OMEGA(11) 0.0381 (ETA(11) on F1)

    propSd <- 0.396
    label("Proportional residual SD for chloroquine whole-blood concentration (fraction)") # Table S11 $THETA(9) 0.396 ('Add (prop) error'); Table S1 sigma prop 0.401
    propSd_dcq <- 0.428
    label("Proportional residual SD for desethylchloroquine whole-blood concentration (fraction)") # Table S11 $THETA(10) 0.428
  })
  model({
    # Table S11 $PK: fixed allometry, reference weight 70 kg
    wtcl <- (WT / 70)^cov_wt_cl
    wtv <- (WT / 70)^cov_wt_vc

    mtt <- exp(lmtt)
    cl <- exp(lcl) * wtcl
    vc <- exp(lvc) * wtv
    q <- exp(lq) * wtcl
    vp <- exp(lvp + etalvp) * wtv

    cl_dcq <- exp(lcl_dcq) * wtcl
    vc_dcq <- exp(lvc_dcq + etalvc_dcq) * wtv
    q_dcq <- exp(lq_dcq) * wtcl
    vp_dcq <- exp(lvp_dcq + etalvp_dcq) * wtv

    # Table S11: CLM = 0.176*Q2, an extra formation route on top of CL
    cl_met <- 0.176 * cl

    # Table S11: KTR = (nn+1)/MT with nn = 1 transit compartment
    ktr <- 2 / mtt

    kel <- cl / vc
    kform <- cl_met / vc
    k12 <- q / vc
    k21 <- q / vp
    kel_dcq <- cl_dcq / vc_dcq
    k12_dcq <- q_dcq / vc_dcq
    k21_dcq <- q_dcq / vp_dcq

    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(central) <- ktr * transit1 - (kel + kform + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(central_dcq) <- kform * central - (kel_dcq + k12_dcq) * central_dcq + k21_dcq * peripheral1_dcq
    d/dt(peripheral1_dcq) <- k12_dcq * central_dcq - k21_dcq * peripheral1_dcq

    f(depot) <- exp(lfdepot + etalfdepot)

    # Whole-blood concentrations (mg/L); desethylchloroquine in chloroquine-mass units
    Cc <- central / vc
    Cc_dcq <- central_dcq / vc_dcq

    # Section 2.3 / 2.4: derived matrices
    Cc_plasma <- exp(lratio_plasma_central) * Cc
    Clung <- exp(lkp_lung) * Cc

    Cc ~ prop(propSd)
    Cc_dcq ~ prop(propSd_dcq)
  })
}
