Verrest_2021_paromomycin <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption for",
    "intramuscular paromomycin in 528 Eastern African (Kenya, Sudan,",
    "Ethiopia) and Indian patients with visceral leishmaniasis (Verrest",
    "2021), pooled from two randomized trials (NCT00255567, Eastern",
    "Africa, paromomycin 15 or 20 mg/kg/day sulfate with or without",
    "sodium stibogluconate; NCT00216346, India, 15 mg/kg/day sulfate).",
    "CL/F and V/F are allometrically scaled on baseline body weight",
    "(exponents fixed at 0.75 and 1; reference 39 kg). Clearance falls",
    "linearly with age (1.25% per year above 20 years) and, in Eastern",
    "African patients only, declines exponentially over the treatment",
    "course (32.6% lower by day 21). Relative to India (F = 1, fixed),",
    "bioavailability is 1.17-fold in Kenya and Sudan and 2.46-fold in",
    "Ethiopia, where absorption is also 4.5-fold slower. Between-subject",
    "variability on CL/F in all patients, on V/F in Eastern Africans",
    "only and on F in Ethiopians only; proportional residual error",
    "estimated separately for the African and the Indian study."
  )
  reference <- paste(
    "Verrest L, Wasunna M, Kokwaro G, Aman R, Musa AM, Khalil EAG,",
    "Mudawi M, Younis BM, Hailu A, Hurissa Z, Hailu W, Tesfaye S,",
    "Makonnen E, Mekonnen Y, Huitema ADR, Beijnen JH, Kshirsagar SA,",
    "Chakravarty J, Rai M, Sundar S, Alves F, Dorlo TPC. Geographical",
    "variability in paromomycin pharmacokinetics does not explain efficacy",
    "differences between Eastern African and Indian visceral",
    "leishmaniasis patients. Clin Pharmacokinet. 2021;60(11):1463-1473.",
    "doi:10.1007/s40262-021-01036-8"
  )
  vignette <- "Verrest_2021_paromomycin"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  # Amounts are mg of paromomycin BASE: the control stream's AMT column is
  # 'PM base dose amount (mg)' (ESM 1 $INPUT dataset description).
  compartmentData <- list(
    depot = list(analyte = "paromomycin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "paromomycin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT_BASE = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric power scaling on CL/F (exponent fixed 0.75) and V/F",
        "(exponent fixed 1.00), normalized to the median population body",
        "weight of 39 kg (Table 3 legend). Time-FIXED at the subject's",
        "baseline value: the ESM 1 control stream scales on the dataset",
        "column WTB, 'Body weight at baseline (kg)', and its $INPUT has",
        "no time-varying weight column. Methods ('time-varying body",
        "weight was included a priori') and the Table 3 equation",
        "subscript WT_i,t describe a time-varying weight; the control",
        "stream is the executed model and is followed here."
      ),
      source_name = "WTB"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear centred effect on CL/F, (1 + cov_age_cl * (AGE - 20)), with",
        "20 years the median population age (Table 3 legend; control",
        "stream 'CLAGE = (1 + THETA(5)*(AGE - 20))'). Baseline age",
        "(Methods: 'Evaluated patient characteristics included baseline",
        "age'). Cohort age 5-60 years."
      ),
      source_name = "AGE"
    ),
    REGION_KENYA = list(
      description = "Enrolled in Kenya (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (with REGION_SUDAN = REGION_ETHIOPIA = 0: India, the reference population)",
      notes = paste(
        "Kenya and Sudan share one bioavailability fold change (1.17)",
        "relative to India. Being enrolled in any of the three Eastern",
        "African countries also switches on the time-dependent clearance",
        "decline, the between-subject variability on V/F and the Eastern",
        "African residual error. Control stream CNTRY = 1."
      ),
      source_name = "CNTRY"
    ),
    REGION_SUDAN = list(
      description = "Enrolled in Sudan (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (with REGION_KENYA = REGION_ETHIOPIA = 0: India, the reference population)",
      notes = paste(
        "Same effects as REGION_KENYA (the paper estimates one shared",
        "Kenya/Sudan bioavailability fold change). Control stream",
        "CNTRY = 2."
      ),
      source_name = "CNTRY"
    ),
    REGION_ETHIOPIA = list(
      description = "Enrolled in Ethiopia (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (with REGION_KENYA = REGION_SUDAN = 0: India, the reference population)",
      notes = paste(
        "Ethiopian patients (Gondar and Arba Minch sites) have a",
        "2.46-fold bioavailability with its own between-subject",
        "variability and a 0.224-fold absorption rate constant, plus the",
        "Eastern African clearance-time decline, V/F variability and",
        "residual error. Control stream CNTRY = 3."
      ),
      source_name = "CNTRY"
    )
  )

  covariatesDataExcluded <- list(
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Tested on paromomycin clearance (time-varying) and not retained:",
        "creatinine was available only for Kenyan and Ethiopian patients",
        "and was within the normal range (44.2-134 umol/L), which the",
        "authors give as the likely reason (Discussion). eGFR (MDRD, Eq.",
        "3) and absolute GFR (Eqs. 4-5) were tested and not retained",
        "either, including clearance as a fraction of absolute GFR."
      ),
      source_name = "creatinine"
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying albumin tested on ka, F, V and CL to explain the",
        "clearance decline over treatment; no significant effect",
        "(Discussion). Baseline 7-40 g/L in Eastern Africa; not",
        "available for India."
      ),
      source_name = "albumin"
    ),
    CONMED_STIBOGLUCONATE = list(
      description = "Sodium stibogluconate co-medication (1 = paromomycin + SSG arm)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (paromomycin monotherapy)",
      notes = "Tested as a drug-drug interaction covariate; none identified (Results).",
      source_name = "SSG"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 528L,
    n_studies = 2L,
    age_range = "5-60 years",
    age_mean = "22.4 years (Kenya 23.1, Sudan 25.4, Ethiopia 19.9, India 22.5)",
    weight_range = "11-73 kg",
    weight_mean = "36.8 kg (Kenya 47.3, Sudan 49.1, Ethiopia 39.4, India 35.8)",
    sex_female_pct = 32.6,
    race_ethnicity = "Eastern African (Kenya 16, Sudan 16, Ethiopia 42) and Indian (454) patients",
    disease_state = paste(
      "Parasitologically confirmed visceral leishmaniasis; severe VL and",
      "comorbidities including HIV co-infection excluded. 41% of the",
      "patients were under 18 years. Baseline albumin 7-40 g/L (low) in",
      "the Eastern African patients."
    ),
    renal_function = "Baseline serum creatinine 44.2-134 umol/L (Kenya and Ethiopia only); eGFR 62-288 mL/min/1.73 m^2.",
    dose_range = paste(
      "Intramuscular paromomycin sulfate once daily: India 15 mg/kg for",
      "21 days; Eastern Africa 20 mg/kg for 21 days (monotherapy) or",
      "15 mg/kg for 17 days with 20 mg/kg sodium stibogluconate.",
      "Paromomycin base = sulfate x 0.7554 (India) or x 0.733 (Africa).",
      "Doses in this model are mg of paromomycin BASE."
    ),
    regions = "Kenya (Nairobi), Sudan (Kassab), Ethiopia (Gondar, Arba Minch), India (Bihar)",
    samples = paste(
      "1321 analysed plasma concentrations (388 African, 933 Indian)",
      "after excluding all samples at the time of dosing (TAD 0 and",
      "24 h) and BLQ samples (Table 2). Intensive sampling on the first",
      "and last treatment day in Kenya and Sudan; three sparse samples",
      "per patient in Ethiopia (days 7, 14 and 17/21) and India (days",
      "1, 8, 15 and 21)."
    ),
    notes = paste(
      "NONMEM 7.3, ADVAN13, FOCE-I; parameter uncertainty by SIR.",
      "Demographics from Table 1. The abstract's '528 Indian patients",
      "(1321 observations)' is the pooled total; the Results text gives",
      "448 Indian patients and Tables 1-2 give 454. Patients under 30 kg",
      "(Kenya, Sudan) or under 7 years (Ethiopia) were excluded from the",
      "African PK substudy."
    )
  )

  ini({
    # ------------------------------------------------------------
    # Structural parameters -- Table 3 'Population parameters'. India is
    # the reference population (F1pop = 1). Every value below equals the
    # ESM 1 control stream $THETA of the same row.
    # ------------------------------------------------------------
    lcl <- log(4.38)
    label("Apparent clearance CL/F at 39 kg and 20 years, start of treatment (L/h)") # Table 3 'Clpop (L/h)' 4.38 (95% CI 4.17-4.59); $THETA(1)
    lvc <- log(15.6)
    label("Apparent volume of distribution V/F at 39 kg (L)") # Table 3 'Vd,pop (L)' 15.6 (95% CI 15.0-16.2); $THETA(2)
    lka <- log(1.99)
    label("First-order absorption rate constant from the IM site (1/h)") # Table 3 'ka,pop (h-1)' 1.99 (95% CI 1.76-2.27); $THETA(3)
    lfdepot <- fixed(log(1))
    label("Bioavailability in Indian patients; reference (unitless)") # Table 3 'F1pop' 1.00 (fixed); $THETA(4) '(1 FIX)'

    # ------------------------------------------------------------
    # Covariate effects
    # ------------------------------------------------------------
    cov_wt_base_cl <- fixed(0.75)
    label("Allometric exponent of baseline weight on CL/F (unitless)") # Methods 'fixed allometric exponents of 0.75 for clearance'; Table 3 equation; control stream '(WTB/39)**0.75'
    cov_wt_base_vc <- fixed(1)
    label("Allometric exponent of baseline weight on V/F (unitless)") # Methods 'fixed ... 1.00 for volume of distribution'; Table 3 equation; control stream '(WTB/39)**1.00'
    cov_age_cl <- -0.0125
    label("Linear fractional change in CL/F per year of age above 20 years (1/year)") # Table 3 'COVCl,age (year-1)' -0.0125 (95% CI -0.0151 to -0.0100)
    # Table 3 prints the exponential time effect as exp(TIME * COVCl,time)
    # with COVCl,time = -0.000782 1/h; it is written here as the decay rate
    # cl_exp_kdes = -COVCl,time in exp(-cl_exp_kdes * t).
    lcl_exp_kdes <- log(0.000782)
    label("Exponential decline rate of CL/F with time since first dose, Eastern Africa only (1/h)") # Table 3 'COVCl,time (h-1)' -0.000782 (95% CI -0.00101 to -0.000561); Results 'a -32.6% decrease in clearance between the start and end of treatment (day 21)'
    cov_region_ethiopia_ka <- log(0.224)
    label("Log fold change in ka for Ethiopian patients (unitless)") # Table 3 'ka,Ethiopia (fold change ka,pop)' 0.224 (95% CI 0.151-0.305)
    cov_region_ethiopia_fdepot <- log(2.46)
    label("Log fold change in bioavailability for Ethiopian patients (unitless)") # Table 3 'F1Ethiopia (fold change F1pop)' 2.46 (95% CI 1.59-4.01)
    cov_region_kenya_sudan_fdepot <- log(1.17)
    label("Log fold change in bioavailability for Kenyan and Sudanese patients (unitless)") # Table 3 'F1Kenya,Sudan (fold change F1pop)' 1.17 (95% CI 1.06-1.30)

    # ------------------------------------------------------------
    # Between-subject variability -- Table 3 'Between-subject
    # variability' (CV%). The CV is read as sqrt(omega^2), so omega^2 =
    # CV^2; see the vignette's Assumptions and deviations section.
    # ------------------------------------------------------------
    etalcl ~ 0.332^2 # Table 3 'Cl (CV%)' 33.2 (95% CI 30.1-36.5), shrinkage 29%
    etalvc ~ 0.315^2 # Table 3 'Vd,Eastern-Africa (CV%)' 31.5 (95% CI 23.3-41.0), shrinkage 40%; Eastern African patients only
    etalfdepot ~ 1.50^2 # Table 3 'F1Ethiopia (CV%)' 150 (95% CI 120.3-189.1), shrinkage 8%; Ethiopian patients only

    # ------------------------------------------------------------
    # Residual error. The control stream codes W = THETA * IPRED with
    # $SIGMA 1 FIX, so each THETA is a proportional SD; its final values
    # 0.418 (Eastern Africa) and 0.315 (India) are the squares of the
    # Table 3 CV% values 64.6 and 56.1. The THETA values are used; see
    # the vignette's Assumptions and deviations section.
    # ------------------------------------------------------------
    propSd <- 0.315
    label("Proportional residual SD, Indian study (fraction)") # control stream $THETA(11) '0.315 ; Prop. RE India'; Table 3 'Proportional error India (CV%)' 56.1 = 100*sqrt(0.315)
    propSd_eafrica <- 0.418
    label("Proportional residual SD, Eastern African study (fraction)") # control stream $THETA(10) '0.418 ; Prop. RE Eastern Africa'; Table 3 'Proportional error Eastern Africa (CV%)' 64.6 = 100*sqrt(0.418)
  })

  model({
    # Eastern Africa = any of the three African countries; India is the
    # reference with all three indicators at 0.
    ks <- REGION_KENYA + REGION_SUDAN
    eafrica <- ks + REGION_ETHIOPIA

    # Table 3: Cl_TV = Clpop * (WT/WTmed)^0.75 * exp(TIME * COVCl,time) *
    #   (1 + (AGE - AGEmed) * COVCl,age). The control stream drops the
    # time factor for India (CNTRY = 4); t is time since the first dose.
    cl_exp_kdes <- exp(lcl_exp_kdes)
    cl <- exp(lcl + etalcl) *
      (WT_BASE / 39)^cov_wt_base_cl *
      (1 + cov_age_cl * (AGE - 20)) *
      exp(-cl_exp_kdes * t * eafrica)
    # V eta only for Eastern African patients (control stream: India V2
    # has no ETA(2)).
    vc <- exp(lvc + etalvc * eafrica) * (WT_BASE / 39)^cov_wt_base_vc
    ka <- exp(lka + cov_region_ethiopia_ka * REGION_ETHIOPIA)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # F1: India 1; Kenya/Sudan 1.17; Ethiopia 2.46 * exp(ETA(3)).
    f(depot) <- exp(lfdepot +
      cov_region_kenya_sudan_fdepot * ks +
      (cov_region_ethiopia_fdepot + etalfdepot) * REGION_ETHIOPIA)

    # Amounts in mg paromomycin base, vc in L: central / vc is mg/L = ug/mL.
    Cc <- central / vc
    propSd_i <- propSd * (1 - eafrica) + propSd_eafrica * eafrica
    Cc ~ prop(propSd_i)
  })
}
