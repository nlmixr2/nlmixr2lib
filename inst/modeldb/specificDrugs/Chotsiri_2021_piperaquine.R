# Population pharmacokinetic model for oral piperaquine given as monthly
# dihydroartemisinin-piperaquine intermittent preventive treatment in
# pregnancy (IPTp) in Kenya and Indonesia (Chotsiri 2021, Antimicrob Agents
# Chemother 65(3):e01150-20; doi:10.1128/AAC.01150-20; PMC8092554).
#
# Not the same paper as Chotsiri_2019_piperaquine.R (seasonal malaria
# chemoprevention in Burkinabe children, Nat Commun 2019).

Chotsiri_2021_piperaquine <- function() {
  description <- paste(
    "Population PK model for oral piperaquine given as monthly",
    "dihydroartemisinin-piperaquine (3 once-daily doses per course) for",
    "intermittent preventive treatment of malaria in 467 pregnant women in",
    "their second and third trimesters in Kenya (venous plasma) and",
    "Indonesia (capillary dried blood spots) (Chotsiri 2021 AAC). Five",
    "transit compartments (ktr = 6 / MTT) followed by three-compartment",
    "disposition, estimated with a NONMEM $PRIOR frequentist prior from the",
    "Tarning 2012 Thai pregnancy model. Fixed allometric scaling of all",
    "clearances (power 0.75) and volumes (power 1) on body weight centred",
    "at 48.5 kg. IIV on CL/F, Vc/F and Q2/F; inter-occasion variability on",
    "MTT and relative bioavailability F. Venous plasma Cc and a capillary",
    "dried-blood-spot output Cb = 2.62 x Cc, each with its own log-scale",
    "residual error.",
    sep = " "
  )
  reference <- paste(
    "Chotsiri P, Gutman JR, Ahmed R, Poespoprodjo JR, Syafruddin D,",
    "Khairallah C, Asih PBS, L'lanziva A, Otieno K, Kariuki S, Ouma P,",
    "Were V, Katana A, Price RN, Desai M, ter Kuile FO, Tarning J (2021).",
    "Piperaquine Pharmacokinetics during Intermittent Preventive Treatment",
    "for Malaria in Pregnancy. Antimicrobial Agents and Chemotherapy",
    "65(3):e01150-20. doi:10.1128/AAC.01150-20.",
    sep = " "
  )
  vignette <- "Chotsiri_2021_piperaquine"
  units <- list(time = "h", dosing = "mg (piperaquine base)", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "piperaquine", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "piperaquine", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "piperaquine", units = "mg", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "piperaquine", units = "mg", specimen = "administration site", verified = TRUE),
    transit4 = list(analyte = "piperaquine", units = "mg", specimen = "administration site", verified = TRUE),
    transit5 = list(analyte = "piperaquine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "piperaquine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "piperaquine", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "piperaquine", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight at enrolment",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Measured at enrolment only and held constant (Methods, 'Population",
        "pharmacokinetic analysis'). Fixed allometric function on all",
        "clearances (exponent 0.75) and volumes (exponent 1.00), centred on",
        "48.5 kg, the median body weight of the prior study population.",
        "Observed range 37.4-112 kg (Table 1).",
        sep = " "
      ),
      source_name = "BW"
    ),
    OCC = list(
      description = "Dose occasion index for the inter-occasion variability on MTT and F",
      units = "(categorical)",
      type = "count",
      reference_category = NULL,
      notes = paste(
        "Consumed by the ini() nesting syntax 'etaiov_lmtt ~ ... | OCC' and",
        "'etaiov_lfdepot ~ ... | OCC', not by a model() expression. Each",
        "dose is its own occasion (OCC = k from the k-th dose up to the",
        "next dose), as in the Tarning 2012 prior model whose structure and",
        "inter-occasion variances were carried over as the prior; Chotsiri",
        "2021 does not define the occasion itself. A monthly 3-day course",
        "therefore spans three occasions. rxode2 draws the occasion effects",
        "only when at least one subject has two or more OCC levels.",
        sep = " ",
        "Units: integer."
      ),
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    GA = list(
      description = "Corrected gestational age (time-varying)",
      units = "weeks",
      type = "continuous",
      notes = paste(
        "Tested as a time-varying covariate by stepwise addition and in a",
        "full covariate model on all PK parameters; no significant effect,",
        "not retained (Results; Methods 'Population pharmacokinetic",
        "analysis'). Range at admission 7.57-35.7 weeks (Table 1).",
        sep = " "
      )
    ),
    AGE = list(
      description = "Maternal age",
      units = "years",
      type = "continuous",
      notes = "Tested by stepwise covariate modelling; not retained (Results)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 467L,
    n_studies = 2L,
    n_observations = 1555L,
    age_range = "14.0-42.0 years (Table 1; median 23.0 Kenya, 27.0 Indonesia)",
    weight_range = "37.4-112 kg (Table 1; median 60.9 Kenya, 52.6 Indonesia)",
    sex_female_pct = 100,
    ga_range = "7.57-35.7 weeks corrected gestational age at admission (Table 1; median 22.9 Kenya, 25.0 Indonesia)",
    disease_state = paste(
      "Pregnant women in the second and third trimesters receiving",
      "dihydroartemisinin-piperaquine as intermittent preventive treatment",
      "(IPTp-DP) or intermittent screening and treatment (ISTp-DP) for",
      "malaria in pregnancy, in two randomised trials in areas of malaria",
      "transmission.",
      sep = " "
    ),
    dose_range = paste(
      "Eurartesim fixed-dose tablets (40 mg dihydroartemisinin + 320 mg",
      "piperaquine tetraphosphate, 171.4 mg piperaquine base) dosed by",
      "weight once daily for 3 days, repeated approximately monthly",
      "(Indonesia) or every 4-6 weeks (Kenya). Median total monthly dose of",
      "piperaquine base 25.7 (13.8-34.7) mg/kg in Kenya and 29.3",
      "(21.1-41.3) mg/kg in Indonesia (Table 1).",
      sep = " "
    ),
    regions = "Western Kenya (366 women, venous plasma) and Indonesia (101 women, capillary dried blood spots)",
    notes = paste(
      "1,213 venous plasma samples (Kenya) and 342 capillary dried blood",
      "spot samples (Indonesia), mostly monthly pre-dose troughs plus a",
      "sample at delivery (Table 1; Methods 'Blood sampling'). 2.47% of",
      "concentrations were below the LLOQ and omitted.",
      sep = " "
    )
  )

  ini({
    # ---- Absorption -------------------------------------------------
    # 'The structural model of piperaquine included five transit absorption
    # compartments followed by a three-compartment disposition model'
    # (Methods), carried over from the Tarning 2012 prior model, where the
    # dose compartment and the five transit compartments share one rate
    # constant ktr = (5 + 1) / MTT and the last transit compartment empties
    # into central at the same rate. The paper estimates no separate ka.
    lmtt <- log(2.10); label("Mean absorption transit time MTT (h)") # Table 2: MTT = 2.10 h (95% CI 1.90-2.30; %RSE 4.87); prior 2.04

    # ---- Disposition (typical 48.5-kg pregnant woman) -----------------
    lcl <- log(49.0); label("Apparent elimination clearance CL/F (L/h)") # Table 2: CL/F = 49.0 L/h (95% CI 47.0-51.2; %RSE 2.17); prior 59.4
    lvc <- log(2190); label("Apparent central volume of distribution Vc/F (L)") # Table 2: VC/F = 2,190 L (95% CI 1,800-2,560; %RSE 8.91); prior 2,140
    lq <- log(244); label("Apparent intercompartmental clearance to peripheral1, Q1/F (L/h)") # Table 2: Q1/F = 244 L/h (95% CI 200-294; %RSE 9.97); prior 276
    lvp <- log(3270); label("Apparent first peripheral volume Vp1/F (L)") # Table 2: VP1/F = 3,270 L (95% CI 2,460-4,100; %RSE 13.3); prior 3,560
    lq2 <- log(98.2); label("Apparent intercompartmental clearance to peripheral2, Q2/F (L/h)") # Table 2: Q2/F = 98.2 L/h (95% CI printed 79.3-212; %RSE 11.0); prior 105
    lvp2 <- log(18800); label("Apparent second peripheral volume Vp2/F (L)") # Table 2: VP2/F = 18,800 L (95% CI 17,500-20,200; %RSE 3.65); prior 20,700

    # ---- Relative bioavailability ----------------------------------
    lfdepot <- fixed(log(1)); label("Relative bioavailability F (unitless)") # Table 2: F = 1 (fixed)

    # ---- Allometric scaling -----------------------------------------
    # Methods: 'a fixed allometric function on all volume (exponent of
    # n = 1.00) and clearance (exponent of n = 0.75) parameters, scaled to
    # the median body weight (48.5 kg) of the prior study population'.
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on CL/F, Q1/F and Q2/F (unitless)") # Methods 'Population pharmacokinetic analysis': clearance exponent 0.75, fixed
    cov_wt_vc <- fixed(1); label("Allometric exponent on Vc/F, Vp1/F and Vp2/F (unitless)") # Methods 'Population pharmacokinetic analysis': volume exponent 1.00, fixed

    # ---- Capillary dried-blood-spot : venous plasma conversion -------
    # CF_CAP-VEN, 'proportional conversion factor between capillary and
    # venous drug measurements', estimated without IIV. The direction is
    # capillary DBS = 2.62 x venous plasma: Fig 3 legend gives the venous
    # plasma target 10.3 ng/mL as 'equivalent to 26.9 ... capillary DBS
    # concentrations' (26.9 / 10.3 = 2.61), and the observed Indonesian DBS
    # troughs (Fig 3B) sit about 3-fold above the Kenyan venous troughs
    # (Fig 3A). The factor relates two different matrices (capillary whole
    # blood on filter paper vs venous plasma) and also absorbs any
    # between-site difference (Discussion), so it is encoded as the
    # blood:plasma factor `bpr` rather than the capillary:venous plasma
    # factor `cfcap`.
    bpr <- 2.62; label("Capillary dried-blood-spot : venous plasma piperaquine concentration ratio (unitless)") # Table 2: CF_CAP-VEN = 2.62 (95% CI 2.35-2.87; %RSE 5.18)

    # ---- Inter-individual variability -------------------------------
    # Table 2 prints %CV computed as sqrt(exp(omega^2) - 1) x 100 (footnote
    # c), with the 95% CI on the variance scale; omega^2 = log(1 + CV^2),
    # and each value falls inside its printed variance CI.
    etalcl ~ 0.0431553 # Table 2: IIV CL/F 21.0% CV -> log(1 + 0.210^2); variance 95% CI 0.0385-0.0502
    etalvc ~ 0.14091 # Table 2: IIV VC/F 38.9% CV -> log(1 + 0.389^2); variance 95% CI 0.117-0.169
    etalq2 ~ 0.121864 # Table 2: IIV Q2/F 36.0% CV -> log(1 + 0.360^2); variance 95% CI 0.0895-0.175

    # ---- Inter-occasion variability ---------------------------------
    etaiov_lmtt ~ 0.123141 | OCC # Table 2: IOV MTT 36.2% CV -> log(1 + 0.362^2); variance 95% CI 0.109-0.140
    etaiov_lfdepot ~ 0.158904 | OCC # Table 2: IOV F 41.5% CV -> log(1 + 0.415^2); variance 95% CI 0.138-0.193

    # ---- Residual error ---------------------------------------------
    # Additive error on log-transformed concentrations (Methods), separate
    # for venous plasma and capillary DBS. Table 2 footnote a defines sigma
    # as the 'variance of proportional residual errors', so the log-scale SD
    # is the square root. The printed CIs are on the same (variance) scale
    # as the point estimate, as for the IIV rows: the CI half-widths imply
    # SEs about twice the %RSE column, the signature of a variance whose
    # %RSE is reported on the SD scale.
    expSd <- 0.539444; label("Log-scale residual SD, venous plasma piperaquine (unitless)") # Table 2: sigma_CP = 0.291 (variance; 95% CI 0.257-0.329; %RSE 3.16) -> sqrt(0.291)
    expSd_Cb <- 0.478539; label("Log-scale residual SD, capillary dried-blood-spot piperaquine (unitless)") # Table 2: sigma_DBS = 0.229 (variance; 95% CI 0.173-0.290; %RSE 6.45) -> sqrt(0.229)
  })

  model({
    # Methods: theta_ij = theta x exp(eta_i + kappa_ij) x (BW_i / 48.5)^n
    mtt <- exp(lmtt + etaiov_lmtt)
    cl <- exp(lcl + etalcl) * (WT / 48.5)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 48.5)^cov_wt_vc
    q <- exp(lq) * (WT / 48.5)^cov_wt_cl
    vp <- exp(lvp) * (WT / 48.5)^cov_wt_vc
    q2 <- exp(lq2 + etalq2) * (WT / 48.5)^cov_wt_cl
    vp2 <- exp(lvp2) * (WT / 48.5)^cov_wt_vc

    # Dose compartment + 5 transit compartments, 6 transfers to central
    ktr <- (5 + 1) / mtt

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(transit4) <- ktr * transit3 - ktr * transit4
    d/dt(transit5) <- ktr * transit4 - ktr * transit5
    d/dt(central) <- ktr * transit5 - kel * central - k12 * central + k21 * peripheral1 - k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    f(depot) <- exp(lfdepot + etaiov_lfdepot)

    # mg / L x 1000 = ng/mL; venous plasma
    Cc <- 1000 * central / vc
    # Capillary dried-blood-spot concentration
    Cb <- bpr * Cc

    Cc ~ lnorm(expSd)
    Cb ~ lnorm(expSd_Cb)
  })
}
