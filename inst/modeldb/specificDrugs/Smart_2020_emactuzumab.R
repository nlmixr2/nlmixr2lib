Smart_2020_emactuzumab <- function() {
  description <- paste(
    "Two-compartment population PK model with parallel linear and",
    "Michaelis-Menten (target-mediated) elimination for intravenous",
    "emactuzumab, an anti-CSF1R monoclonal antibody, in adults with advanced",
    "solid tumors or diffuse-type tenosynovial giant cell tumor, with",
    "separately estimated typical central volumes for men and women. The",
    "derived target saturation Cc / (Km + Cc) is the surrogate the paper",
    "used to select the 1,000 mg every-2-weeks dose (Smart 2020)."
  )
  reference <- paste(
    "Smart K, Broske AM, Ruttinger D, Mueller C, Phipps A, Walz AC,",
    "Ries C, Baehner M, Cannarile M, Meneses-Lorente G. PK/PD Mediated Dose",
    "Optimization of Emactuzumab, a CSF1R Inhibitor, in Patients With",
    "Advanced Solid Tumors and Diffuse-Type Tenosynovial Giant Cell Tumor.",
    "Clin Pharmacol Ther. 2020;108(3):616-624. doi:10.1002/cpt.1964"
  )
  vignette <- "Smart_2020_emactuzumab"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    SEXF = list(
      description = "Biological sex indicator: 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "The final NONMEM control stream (Supplement 6) sets GEND = 1 when",
        "SEX = 0 and GEND = 2 otherwise, and uses",
        "TVV1 = THETA(2) * (2 - GEND) + THETA(7) * (GEND - 1): THETA(2) =",
        "4.14 L is the typical central volume for SEX = 0 and THETA(7) =",
        "'V1SEX1' = 3.05 L for SEX = 1. The source does not state which sex",
        "SEX = 0 codes. The model takes SEX = 1 as female (SEXF = SEX), the",
        "usual 0/1 indicator coding, under which women have a 26% smaller",
        "central volume; the reverse coding would give women a 36% larger",
        "central volume than men, which is implausible for an IgG antibody."
      ),
      source_name = "SEX"
    )
  )

  compartmentData <- list(
    central = list(analyte = "emactuzumab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "emactuzumab", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 177,
    n_studies = 2,
    n_observations = 4158,
    age_range = "not reported in Smart 2020",
    weight_range = "not reported in Smart 2020",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in Smart 2020",
    disease_state = paste(
      "Advanced solid tumors (monotherapy arm A; arm B ovarian or breast",
      "carcinoma with weekly paclitaxel) or diffuse-type tenosynovial giant",
      "cell tumor (study NCT01494688); locally advanced or metastatic solid",
      "tumors with atezolizumab 1,200 mg every 3 weeks (study NCT02323191)"
    ),
    dose_range = paste(
      "100 mg IV run-in dose 1 week before the cohort dose, then 100-3,000",
      "mg IV every 2 weeks (also every 3 weeks) in NCT01494688; 500, 1,000",
      "or 1,350 mg IV every 3 weeks with atezolizumab in NCT02323191"
    ),
    regions = "multicenter (regions not reported in Smart 2020)",
    notes = paste(
      "Smart 2020 Results 'Clinical pharmacokinetics': 4,158",
      "concentration-time observations from 177 patients at 100-3,000 mg.",
      "The final control stream (Supplement 6) excludes the single 200 mg",
      "cohort patient ('IGNORE=(DOSE.EQ.200)') and records flagged PRD = 999.",
      "Serum emactuzumab by ELISA, LLOQ 1.5 ng/mL in 10% human serum.",
      "Demographics are reported in the primary clinical publications",
      "(Cassier 2015, Gomez-Roca 2019), not in this paper."
    )
  )

  ini({
    # Final-model estimates: Supplement Table S1 ('Parameter estimates and
    # associated standard errors') with the model form from the final NONMEM
    # control stream, Supplement 6 (run 3, 'TMDD Prop error ... OMEGA BLOCK 3
    # SEX on V1'). Table S1 prints every estimate to two decimals, which
    # leaves CL, VM, Q, KM, the omegas and the residual error with one or
    # two significant figures. Its 95% CIs are Wald intervals (each row's
    # half-width / 1.96 equals RSE x estimate, e.g. V1: 0.435 / 1.96 =
    # 0.222 = 5.36% x 4.14), so the CI midpoint is the unrounded estimate;
    # the midpoint is used wherever the printed estimate has fewer than
    # three significant figures.
    lcl <- log(0.011175); label("Linear clearance (L/h)") # Table S1 'CL' printed 0.01 L/h; CI 0.00895-0.0134, midpoint 0.011175 (RSE 10.2%); THETA(1)
    lvc <- log(4.14); label("Central volume of distribution, men (L)") # Table S1 'V1' = 4.14 L (CI 3.71-4.58); THETA(2), SEX = 0
    cov_sexf_vc <- log(3.05 / 4.14); label("Log ratio of the women's to the men's typical central volume (unitless)") # Table S1 'V1SEX' = 3.05 L (CI 2.82-3.28) is the separately estimated SEX = 1 central volume, THETA(7); entered here as log(3.05 / 4.14)
    lq <- log(0.0303); label("Intercompartmental clearance (L/h)") # Table S1 'Q' printed 0.03 L/h; CI 0.0233-0.0373, midpoint 0.0303 (RSE 11.8%); THETA(4)
    lvp <- log(4.39); label("Peripheral volume of distribution (L)") # Table S1 'V2' = 4.39 L (CI 3.24-5.54); THETA(5)
    # Table S1 lists VM in 'ug/mL' and KM in 'ug/mL/h', but the control
    # stream comments are VM '(ug/mL)/h' and KM 'ug/mL', and in $DES the
    # saturable term VM * DCP / (KM + DCP) is subtracted from DADT(1) of the
    # amount A(1) (mg): VM is an amount rate (mg/h) and KM a concentration
    # (ug/mL = mg/L).
    lvmax <- log(0.317); label("Maximum rate of the saturable (target-mediated) elimination (mg/h)") # Table S1 'VM' printed 0.32; CI 0.208-0.426, midpoint 0.317 (RSE 17.5%); THETA(3)
    lkm <- log(0.3925); label("Concentration at half-maximal saturable elimination (ug/mL)") # Table S1 'KM' printed 0.39; CI 0.216-0.569, midpoint 0.3925 (RSE 23.0%); THETA(6)

    # IIV: exponential etas, Table S1 omega^2 (variances). $OMEGA in the
    # control stream: CL alone, BLOCK(3) for V1, VM, Q, then V2 and KM alone.
    etalcl ~ 0.2155 # Table S1 'IIV-CL' printed 0.22; CI 0.1-0.331, midpoint 0.2155
    # V1, VM and Q block. Variances and covariances are the Table S1 CI
    # midpoints (IIV-V1 0.0281, IIV-VM 0.5675, IIV-Q 0.3007, OM3,2 0.0713,
    # OM4,2 0.0537, OM4,3 0.4135). At that precision the VM-Q correlation is
    # 0.4135 / sqrt(0.5675 * 0.3007) = 1.001, so the block is not positive
    # definite; the VM-Q covariance is scaled by 0.99 (correlation 0.991,
    # matching the 0.991 from the printed two-decimal values) and all
    # variances are kept as published.
    etalvc + etalvmax + etalq ~ c(
      0.0281,
      0.0713, 0.5675,
      0.0537, 0.99 * 0.4135, 0.3007
    )
    etalvp ~ 0.3665 # Table S1 'IIV-V2' printed 0.37; CI 0.16-0.573, midpoint 0.3665
    etalkm ~ 0.8615 # Table S1 'IIV-KM' printed 0.86; CI -0.247-1.97, midpoint 0.8615

    # Proportional residual error: W = IPRED * THETA(8), Y = IPRED + W * ERR(1)
    # with $SIGMA 1 FIX, so THETA(8) is the proportional SD.
    propSd <- 0.153; label("Proportional residual error (fraction)") # Table S1 'Proportional Error' printed 0.15; CI 0.15-0.156, midpoint 0.153; THETA(8)
  })
  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + cov_sexf_vc * SEXF + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)
    vmax <- exp(lvmax + etalvmax)
    km <- exp(lkm + etalkm)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    Cc <- central / vc

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1 - vmax * Cc / (km + Cc)
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Target saturation (fraction): the saturable-elimination occupancy
    # Cc / (Km + Cc), Smart 2020 Methods 'General modeling methodologies'
    # (reported there as a percentage, 100 * C / (Km + C)).
    target_saturation <- Cc / (km + Cc)

    Cc ~ prop(propSd)
  })
}
