Jayachandran_2026_rifapentine <- function() {
  description <- "Lactation population PK model for oral rifapentine and its active metabolite 25-desacetyl rifapentine in maternal plasma and breast milk of pregnant and postpartum women with latent tuberculosis infection, with or without HIV, taking once-weekly 900 mg rifapentine plus isoniazid (3HP) in IMPAACT 2001. One-compartment parent disposition with oral absorption through a chain of four first-order compartments sharing the rate ktr = 4 / MTT; all parent elimination forms the metabolite, which has one-compartment disposition. Apparent parent clearance takes one typical value for each combination of HIV status and pregnancy status (antepartum or postpartum). Breast milk is a partitioned effect compartment for each analyte, whose concentration equilibrates at first-order rate ke0 towards ppc times the plasma concentration of the same analyte (ppc = 0.0236 for rifapentine and 0.0411 for the metabolite). The plasma parameters were fixed from the IMPAACT 2001 plasma model and only the breast-milk parameters were estimated. IIV on CL/F, V/F, F, MTT, metabolite CL/F, the rifapentine milk-to-plasma ratio and the metabolite milk equilibration rate; combined additive and proportional residual error, except additive only for rifapentine in breast milk."
  reference <- paste(
    "Jayachandran P, Mathad JS, Zhang N, Britto P, Wiesner L, Montepiedra G,",
    "Norman J, Townley E, Bradford S, Patil S, Popson S, Chipato T, Rouzier V,",
    "Langat D, Chalermchockcharoentkit A, Gupta A, Dooley KE, Savic R.",
    "Pharmacokinetics of Rifapentine and Desacetyl Rifapentine in Maternal",
    "Plasma and Breast Milk & Infant Cord Blood and Plasma: A Model-Based",
    "Analysis of Mother-Infant Pairs for Tuberculosis Prevention.",
    "Clin Pharmacol Ther. 2026;120(6):1701-1709. doi:10.1002/cpt.70479.",
    "Equations from Supplementary Materials Equations 1-8 and the supplementary",
    "NONMEM control stream; parameter estimates from Table 2. The plasma",
    "parameters were fixed from Mathad JS et al. Clin Infect Dis.",
    "2022;74(9):1604-1613, doi:10.1093/cid/ciab665.",
    sep = " "
  )
  vignette <- "Jayachandran_2026_rifapentine"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  # Doses are in mg and volumes in L, so central and central_desrpt hold mg and
  # Cc / Cc_desrpt are mg/L = ug/mL (control stream header 'CONC: ug/ml ==
  # mg/l', 'AMT: mg'). The two milk states are CONCENTRATIONS (ug/mL), not
  # amounts: Supplementary Equations 7-8 write d C_BM / dt, and the control
  # stream observes A(7) directly ('IF(CMTB.EQ.4) IPRED=A(7)'), so no milk
  # volume enters the model.
  compartmentData <- list(
    depot = list(analyte = "rifapentine", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "rifapentine", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "rifapentine", units = "mg", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "rifapentine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "rifapentine", units = "mg", specimen = "plasma", verified = TRUE),
    central_desrpt = list(analyte = "25-desacetyl rifapentine", units = "mg", specimen = "plasma", verified = TRUE),
    milk = list(analyte = "rifapentine", units = "ug/mL", specimen = "milk", verified = TRUE),
    milk_desrpt = list(analyte = "25-desacetyl rifapentine", units = "ug/mL", specimen = "milk", verified = TRUE)
  )

  covariateData <- list(
    HIV_POS = list(
      description = "HIV infection indicator (1 = living with HIV, 0 = without HIV)",
      units = "(binary)",
      type = "binary",
      reference_category = "none; each HIV x pregnancy-status cell carries its own clearance",
      notes = "Selects the parent CL/F cell together with PREG (Table 2; control stream THETA(1), THETA(6), THETA(11), THETA(12)). Women living with HIV were on an efavirenz-based antiretroviral regimen. The control stream derives it from GROUP (2 and 4 = HIV-positive). Tested on the breast-milk concentration ratio and not retained (Results).",
      source_name = "HIV (derived from GROUP)"
    ),
    PREG = list(
      description = "Pregnancy status indicator (1 = antepartum, 0 = postpartum)",
      units = "(binary)",
      type = "binary",
      reference_category = "none; each HIV x pregnancy-status cell carries its own clearance",
      notes = "Time-varying within a woman: 1 before delivery, 0 after. The control stream carries the complement, PP (0 = antepartum, 1 = postpartum), so PREG = 1 - PP. Breast-milk observations are all postpartum (PREG = 0).",
      source_name = "PP (PREG = 1 - PP)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 50L,
    n_studies = 1L,
    age_range = "adult pregnant and postpartum women (age not reported in Jayachandran 2026; see Mathad 2022)",
    weight_range = "average maternal body weight 61 kg (Discussion)",
    sex_female_pct = 100,
    disease_state = "Latent tuberculosis infection, living with or without HIV; women with HIV on efavirenz-based antiretroviral therapy",
    dose_range = "900 mg rifapentine plus 900 mg isoniazid orally once weekly for 12 doses (3HP), directly observed",
    regions = "IMPAACT 2001 (NCT02651259) sites; regions not listed in Jayachandran 2026",
    pregnancy_status = "Enrolled in the second (>= 14 to < 28 weeks) or third (>= 28 to <= 34 weeks) trimester and followed to 24 weeks postpartum",
    lactation = "22 women still taking rifapentine postpartum gave breast milk in the first and second postpartum weeks",
    infant_partner = "13 infants born within 72 h of a maternal dose were eligible for cord blood and a single infant plasma sample; 5 gave cord blood and 8 gave plasma. Infant concentrations were NOT part of the fitted model; they were compared with simulated maternal plasma as observed-to-predicted ratios (Table 3).",
    notes = "Maternal plasma (N = 50) and breast milk (N = 22) data (Table 1). The joint plasma and breast-milk model was fit to 1,346 rifapentine and 1,344 desacetyl rifapentine observations from 49 women (one outlier removed). Plasma sampling: 0, 0.5, 1, 2, 4, 5, 8, 12, 24, 48 and 72 h after the first dose and 1, 4, 24 and 48 h after the last dose. Breast milk with paired plasma: 3 h post-dose in the first postpartum week, 6 h post-dose in the second, and 24 h after the last dose. Concentrations below the LLOQ (plasma 0.039 ug/mL; milk 0.002 ug/mL rifapentine, 0.004 ug/mL desacetyl rifapentine; < 10% of observations) were excluded. NONMEM 7.4, FOCE with interaction."
  )

  ini({
    # ------------------------------------------------------------------
    # Maternal plasma, rifapentine. Every plasma value is fixed (Table 2
    # dagger, 'fixed estimate'; control stream '$THETA ... FIX'), carried
    # from the IMPAACT 2001 plasma model of Mathad 2022.
    # Apparent clearance takes one typical value per HIV x pregnancy-status
    # cell (Supplementary Materials: 'A unique CL/F parameter was estimated
    # for each HIV status and pregnancy status combination'), so each cell
    # carries a stratum suffix and none keeps the bare lcl.
    # ------------------------------------------------------------------
    lcl_hiv_neg_antepartum <- fixed(log(1.20)); label("Apparent clearance CL/F of rifapentine, without HIV, antepartum (L/h)")  # Table 2 'CL/F [HIV-uninfected, antepartum]' 1.20 L/h (fixed); $THETA 1 '(0, 1.2) FIX'
    lcl_hiv_neg_postpartum <- fixed(log(1.53)); label("Apparent clearance CL/F of rifapentine, without HIV, postpartum (L/h)") # Table 2 'CL/F [HIV-uninfected, postpartum]' 1.53 L/h (fixed); $THETA 11 '(0, 1.53) FIX'
    lcl_hiv_pos_antepartum <- fixed(log(1.56)); label("Apparent clearance CL/F of rifapentine, with HIV, antepartum (L/h)")     # Table 2 'CL/F [HIV-infected, antepartum]' 1.56 L/h (fixed); $THETA 6 '(0, 1.56) FIX'
    lcl_hiv_pos_postpartum <- fixed(log(1.60)); label("Apparent clearance CL/F of rifapentine, with HIV, postpartum (L/h)")    # Table 2 'CL/F [HIV-infected, postpartum]' 1.60 L/h (fixed); $THETA 12 '(0, 1.6) FIX'
    lvc <- fixed(log(29.4)); label("Apparent volume of distribution V/F of rifapentine (L)")                                    # Table 2 'V/F' 29.4 L (fixed); $THETA 2 '(0, 29.4) FIX'
    lmtt <- fixed(log(2.80)); label("Mean transit time MTT of the four-compartment absorption chain (h)")                       # Table 2 'MTT' 2.80 h (fixed); $THETA 3 '(0, 2.8) FIX'
    lfdepot <- fixed(log(1)); label("Bioavailability F, reference value 1 (unitless)")                                                # Table 2 'F' 1 (fixed); $PK 'TVF1=1'

    # Maternal plasma, 25-desacetyl rifapentine. Complete conversion (fm = 1)
    # is assumed, so the metabolite values are apparent per F * fm.
    lcl_desrpt <- fixed(log(2.75)); label("Apparent clearance CLmet/(F*fm) of desacetyl rifapentine (L/h)")                    # Table 2 'CLmet/(F*fm)' 2.75 L/h (fixed); $THETA 4 '(0, 2.75) FIX'
    lvc_desrpt <- fixed(log(17.8)); label("Apparent volume Vmet/(F*fm) of desacetyl rifapentine (L)")                          # Table 2 'Vmet/(F*fm)' 17.8 L (fixed); $THETA 5 '(0, 17.8) FIX'

    # ------------------------------------------------------------------
    # Breast milk: partitioned effect compartments (Supplementary
    # Equations 7-8), the only parameters estimated in this analysis.
    # ------------------------------------------------------------------
    lke0 <- log(1.22); label("Plasma-to-breast-milk equilibration rate constant kP-BM of rifapentine (1/h)")                    # Table 2 'KP-BM' 1.22 1/h (RSE 12%); $THETA 13 initial 1.22
    lratio_milk_plasma <- log(0.0236); label("Breast-milk-to-plasma concentration ratio RP-BM of rifapentine (unitless)")                    # Table 2 'RP-BM' 0.0236 (RSE 6%); $THETA 14 initial 0.0236
    lke0_desrpt <- log(1.58); label("Plasma-to-breast-milk equilibration rate constant kP-BMmet of desacetyl rifapentine (1/h)") # Table 2 'KP-BMmet' 1.58 1/h (RSE 4%)
    lratio_milk_plasma_desrpt <- log(0.0411); label("Breast-milk-to-plasma concentration ratio RP-BMmet of desacetyl rifapentine (unitless)") # Table 2 'RP-BMmet' 0.0411 (RSE 2%)

    # ------------------------------------------------------------------
    # IIV. The control stream's $OMEGA variances give Table 2's CV% as
    # 100 * sqrt(omega^2) (0.0277 -> 16.6, 0.212 -> 46.0, 0.0631 -> 25.1,
    # 0.0526 -> 22.9, 0.0322 -> 17.9), so the one variance not printed in
    # the stream (kP-BMmet) is (CV / 100)^2. The plasma variances are the
    # stream's literal fixed values.
    # ------------------------------------------------------------------
    etalcl ~ fixed(0.00932)        # $OMEGA 1 = 0.00932 (CL); Table 2 'CL/F' IIV 9.70% CV (the stream value gives 9.65%)
    etalvc ~ fixed(0.0277)         # $OMEGA 2 = 0.0277 (VC); Table 2 'V/F' IIV 16.6% CV
    etalmtt ~ fixed(0.212)         # $OMEGA 3 = 0.212 (MTT); Table 2 'MTT' IIV 46.0% CV
    etalfdepot ~ fixed(0.0631)     # $OMEGA 4 = 0.0631 (F1); Table 2 'F' IIV 25.1% CV
    etalcl_desrpt ~ fixed(0.0526)  # $OMEGA 5 = 0.0526 (CLM); Table 2 'CLmet/(F*fm)' IIV 22.9% CV
    etalratio_milk_plasma ~ 0.0322               # $OMEGA 8 '0.0322' (RPB); Table 2 'RP-BM' IIV 17.9% CV (RSE 5%)
    etalke0_desrpt ~ 1.510441      # Table 2 'KP-BMmet' IIV 122.9% CV (RSE 18%) -> 1.229^2

    # ------------------------------------------------------------------
    # Residual error. The stream writes W = SQRT(add^2 + prop^2 * IPRED^2)
    # with $SIGMA 1 FIX, i.e. variances add (nlmixr2 combined2).
    # ------------------------------------------------------------------
    addSd <- fixed(0.326); label("Additive residual error, rifapentine in plasma (ug/mL)")                                         # Table 2 0.326 ug/mL (fixed); $THETA 7 '(0, 0.326) FIX'
    propSd <- fixed(0.350); label("Proportional residual error, rifapentine in plasma (fraction)")                                 # Table 2 35.0% CV (fixed); $THETA 8 '(0, 0.35) FIX'
    addSd_desrpt <- fixed(0.0677); label("Additive residual error, desacetyl rifapentine in plasma (ug/mL)")                       # Table 2 0.0677 ug/mL (fixed); $THETA 9 '(0, 0.0677) FIX'
    propSd_desrpt <- fixed(0.422); label("Proportional residual error, desacetyl rifapentine in plasma (fraction)")               # Table 2 42.2% CV (fixed); $THETA 10 '(0, 0.422) FIX'
    addSd_Cmilk <- 0.138; label("Additive residual error, rifapentine in breast milk (ug/mL)")                                     # Table 2 0.138 ug/mL (RSE 8%); $THETA 15 initial 0.138; proportional part $THETA 16 '(0 FIX)'
    addSd_Cmilk_desrpt <- 0.0049; label("Additive residual error, desacetyl rifapentine in breast milk (ug/mL)")                  # Table 2 0.0049 ug/mL (RSE 11%)
    propSd_Cmilk_desrpt <- 0.299; label("Proportional residual error, desacetyl rifapentine in breast milk (fraction)")           # Table 2 29.9% CV (RSE 1%)
  })

  model({
    # 1. Apparent clearance cell. The control stream maps GROUP (HIV status
    #    and trimester at enrolment) and PP onto THETA(1), (6), (11), (12);
    #    trimester itself has no effect.
    lclCell <- HIV_POS * (PREG * lcl_hiv_pos_antepartum + (1 - PREG) * lcl_hiv_pos_postpartum) +
      (1 - HIV_POS) * (PREG * lcl_hiv_neg_antepartum + (1 - PREG) * lcl_hiv_neg_postpartum)

    # 2. Individual parameters (exponential IIV throughout).
    cl <- exp(lclCell + etalcl)
    vc <- exp(lvc + etalvc)
    mtt <- exp(lmtt + etalmtt)
    cl_desrpt <- exp(lcl_desrpt + etalcl_desrpt)
    vc_desrpt <- exp(lvc_desrpt)
    ke0 <- exp(lke0)
    ratio_milk_plasma <- exp(lratio_milk_plasma + etalratio_milk_plasma)
    ke0_desrpt <- exp(lke0_desrpt + etalke0_desrpt)
    ratio_milk_plasma_desrpt <- exp(lratio_milk_plasma_desrpt)

    # 3. Micro-constants. The stream has three TRANS compartments and one ABS
    #    compartment ahead of the central compartment, each emptying at
    #    KTR = 4 / MTT ($PK 'KTR=4/MTT', K12 = K23 = K34 = K45 = KTR).
    ktr <- 4 / mtt
    kel <- cl / vc
    kel_desrpt <- cl_desrpt / vc_desrpt

    # 4. ODEs: Supplementary Equations 1-6 (plasma) and 7-8 (breast milk).
    #    The dose enters the first chain compartment (stream COMP 1,
    #    DEFDOSE); all parent elimination forms the metabolite (fm = 1).
    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(central) <- ktr * transit3 - kel * central
    d/dt(central_desrpt) <- kel * central - kel_desrpt * central_desrpt

    Cc <- central / vc
    Cc_desrpt <- central_desrpt / vc_desrpt

    # Breast milk concentration states: dC_BM/dt = kP-BM * (RP-BM * C_P - C_BM).
    d/dt(milk) <- ke0 * (ratio_milk_plasma * Cc - milk)
    d/dt(milk_desrpt) <- ke0_desrpt * (ratio_milk_plasma_desrpt * Cc_desrpt - milk_desrpt)

    # 5. Bioavailability on the dosing compartment ($PK 'F1=TVF1*EXP(ETA(4))').
    f(depot) <- exp(lfdepot + etalfdepot)

    # 6. Observations and residual error.
    Cmilk <- milk
    Cmilk_desrpt <- milk_desrpt
    Cc ~ add(addSd) + prop(propSd) + combined2()
    Cc_desrpt ~ add(addSd_desrpt) + prop(propSd_desrpt) + combined2()
    Cmilk ~ add(addSd_Cmilk)
    Cmilk_desrpt ~ add(addSd_Cmilk_desrpt) + prop(propSd_Cmilk_desrpt) + combined2()
  })
}
