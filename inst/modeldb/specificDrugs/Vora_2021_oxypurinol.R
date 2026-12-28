Vora_2021_oxypurinol <- function() {
  description <- "Sequential population PK/PD model for oxypurinol (the active metabolite of allopurinol) and serum uric acid in healthy adult volunteers of East Asian, South Asian or European ancestry given a single 300 mg oral dose of allopurinol (Vora 2021). PK: one-compartment model with first-order formation of oxypurinol from the allopurinol dose (formation rate constant Kfm, encoded as the depot absorption rate) and first-order elimination; apparent clearance CL/Fm and apparent volume V/Fm, with V/Fm 24.8% lower in women. PD: direct-effect subtractive Emax model on serum uric acid, SUA = BASE - Emax * Cc / (C50 + Cc), with Emax fixed to 1 mg/dL; the baseline BASE rises with ABCG2 (BCRP) rs2231142 (p.Q141K) genotype (+35.4% heterozygous, +24.4% homozygous variant) and linearly with serum creatinine centred on 0.78 mg/dL. The dose entered is the allopurinol dose in mg; the fraction converted to oxypurinol and the molar conversion are absorbed into CL/Fm and V/Fm."
  reference <- "Vora B, Brackman DJ, Zou L, Garcia-Cremades M, Sirota M, Savic RM, Giacomini KM. Oxypurinol pharmacokinetics and pharmacodynamics in healthy volunteers: Influence of BCRP Q141K polymorphism and patient characteristics. Clin Transl Sci. 2021;14(4):1431-1443. doi:10.1111/cts.12992"
  vignette <- "Vora_2021_oxypurinol"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Effect on apparent volume V/Fm: V/Fm = 57.0 * (1 + theta_gender) with theta_gender = -0.248 for women and 0 for men (Table 3). The NONMEM GENDER column is coded 1 = female (Supplementary Code S2: IF(GENDER.EQ.1) VGENDER = (1 + THETA(6))), so SEXF = GENDER with no transformation.",
      source_name = "GENDER"
    ),
    CREAT = list(
      description = "Serum creatinine at baseline (pre-dose).",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear effect on baseline serum uric acid, (1 + 0.488 * (CREAT - 0.78)), centred on 0.78 mg/dL, the mean serum creatinine of the study dataset (Table 3; Results text). Cohort means 0.716 (CC), 0.819 (CA) and 0.844 (AA) mg/dL (Table 1).",
      source_name = "SCR"
    ),
    SNP_ABCG2_RS2231142_HET = list(
      description = "ABCG2 (BCRP) rs2231142 (c.421C>A, p.Q141K) heterozygote indicator (1 = CA, 0 = CC or AA).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (CC wild-type homozygote when SNP_ABCG2_RS2231142_HOM = 0)",
      notes = "Paired with SNP_ABCG2_RS2231142_HOM to decompose the paper's three-level GENOTYPE column (0 = CC, 1 = CA, 2 = AA): SNP_ABCG2_RS2231142_HET = (GENOTYPE == 1). Baseline serum uric acid multiplied by (1 + 0.354) in heterozygotes (Table 3).",
      source_name = "GENOTYPE"
    ),
    SNP_ABCG2_RS2231142_HOM = list(
      description = "ABCG2 (BCRP) rs2231142 (c.421C>A, p.Q141K) homozygous-variant indicator (1 = AA, 0 = CC or CA).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (CC wild-type homozygote when SNP_ABCG2_RS2231142_HET = 0)",
      notes = "Paired with SNP_ABCG2_RS2231142_HET: SNP_ABCG2_RS2231142_HOM = (GENOTYPE == 2). Baseline serum uric acid multiplied by (1 + 0.244) in variant homozygotes (Table 3). Genotype was not retained on CL/Fm or V/Fm.",
      source_name = "GENOTYPE"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight.",
      units = "kg",
      type = "continuous",
      notes = "Tested on every PK and PK/PD parameter by stepwise covariate modelling but not retained in the final model (Vora 2021 Methods and Results)."
    ),
    RACE = list(
      description = "Self-reported race (East Asian, South Asian, Filipino, European, mixed).",
      units = "(categorical)",
      type = "categorical",
      notes = "Tested on every PK and PK/PD parameter by stepwise covariate modelling but not retained in the final model (Vora 2021 Methods and Results)."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "allopurinol", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(
      analyte = "oxypurinol",
      units = "mg (allopurinol dose-equivalent)",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 19L,
    n_studies = 1L,
    age_range = "18-50 years (inclusion criterion)",
    weight_range = "genotype-group means 69.9-73.4 kg (Table 1)",
    sex_female_pct = 36.8,
    race_ethnicity = c(`East Asian` = 52.6, `South Asian` = 15.8, Filipino = 10.5, European = 5.3, Mixed = 15.8),
    disease_state = "Healthy volunteers; HLA-B*58:01 carriers and subjects on drugs interacting with uric acid, BCRP or allopurinol excluded.",
    dose_range = "Single 300 mg oral allopurinol dose (single-dose data from both protocols of NCT02956278).",
    regions = "United States (San Francisco Bay Area)",
    genotype = "ABCG2 rs2231142 (p.Q141K): 9 CC, 7 CA, 3 AA (Table 1).",
    renal_function = "Serum creatinine group means 0.716 (CC), 0.819 (CA), 0.844 (AA) mg/dL; dataset mean 0.78 mg/dL.",
    baseline_sua = "Group means 4.62 (CC), 6.70 (CA), 6.07 (AA) mg/dL (Table 1).",
    notes = "Prospective clinical study NCT02956278; 19 of 178 screened subjects enrolled (12 male, 7 female). 250 oxypurinol samples, 9 missing or below the 2 ng/mL LLOQ. Demographics from Table 1."
  )

  ini({
    # PK. The PK/PD control stream (Supplementary Code S2) fixes the PK
    # parameters to these values from the sequential PK fit (dose in ng,
    # volume in mL); Table 3 reports them rounded.
    lka <- fixed(log(0.77117)); label("Oxypurinol formation rate constant Kfm (1/h)") # Code S2 THETA(5) 0.77117 FIX; Table 3 Kfm 0.771 1/h
    lcl <- fixed(log(1.74283)); label("Apparent oxypurinol clearance CL/Fm (L/h)") # Code S2 THETA(3) 1742.83 mL/h FIX; Table 3 CL/Fm 1.74 L/h
    lvc <- fixed(log(57.0135)); label("Apparent oxypurinol volume V/Fm in men (L)") # Code S2 THETA(4) 57013.5 mL FIX; Table 3 theta V/Fm 57.0 L
    cov_sexf_vc <- fixed(-0.248189); label("Fractional change in V/Fm for women (unitless)") # Code S2 THETA(6) -0.248189 FIX; Table 3 theta gender (female) -0.248

    # PD: direct-effect subtractive Emax model on serum uric acid
    le0 <- log(4.61); label("Baseline serum uric acid for CC genotype at serum creatinine 0.78 mg/dL (mg/dL)") # Table 3 theta BaselineSUA 4.61
    lemax <- fixed(log(1)); label("Maximum reduction in serum uric acid Emax (mg/dL)") # Table 3 Emax 1; Code S2 THETA(7) 1 FIX
    lec50 <- log(2590); label("Oxypurinol concentration at half-maximal effect C50 (ng/mL)") # Table 3 C50 2590 ng/mL
    cov_abcg2_het_e0 <- 0.354; label("Fractional increase in baseline serum uric acid for ABCG2 rs2231142 CA (unitless)") # Table 3 theta genotype (CA) 0.354
    cov_abcg2_hom_e0 <- 0.244; label("Fractional increase in baseline serum uric acid for ABCG2 rs2231142 AA (unitless)") # Table 3 theta genotype (AA) 0.244
    cov_creat_e0 <- 0.488; label("Linear effect of serum creatinine on baseline serum uric acid (1/(mg/dL))") # Table 3 theta SCR 0.488

    # IIV. CV = sqrt(omega) per Methods, so omega = CV^2.
    etalka ~ fixed(0.304355) # Code S2 $OMEGA ETA3 0.304355 FIX; Table 3 BSV Kfm 55.2%
    etalcl ~ fixed(0.0556119) # Code S2 $OMEGA ETA1 0.0556119 FIX; Table 3 BSV CL/Fm 23.6%
    etalvc ~ fixed(0.034849) # Code S2 $OMEGA ETA2 0.034849 FIX; Table 3 BSV V/Fm 18.7%
    etale0 ~ 0.017689 # Table 3 BSV baseline SUA 13.3% -> 0.133^2

    # Residual error ($SIGMA 1 FIX, so the THETAs are SDs)
    addSd <- fixed(0.01); label("Additive residual error for oxypurinol (ng/mL)") # Code S2 THETA(1) 0.01 FIX; Table 3 footnote PK additive fixed to 0.01 ng/mL
    propSd <- fixed(0.253467); label("Proportional residual error for oxypurinol (fraction)") # Code S2 THETA(2) 0.253467 FIX; Table 3 PK proportional 25.4%
    propSd_sUA <- 0.0767; label("Proportional residual error for serum uric acid (fraction)") # Table 3 PD proportional 7.67%; additive PD part fixed to 0 mg/dL (footnote)
  })

  model({
    # Covariate terms
    vc_sex <- 1 + cov_sexf_vc * SEXF
    e0_genotype <- (1 + cov_abcg2_het_e0 * SNP_ABCG2_RS2231142_HET) *
      (1 + cov_abcg2_hom_e0 * SNP_ABCG2_RS2231142_HOM)
    e0_creat <- 1 + cov_creat_e0 * (CREAT - 0.78)

    # Individual parameters
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc) * vc_sex
    e0 <- exp(le0 + etale0) * e0_genotype * e0_creat
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Oxypurinol concentration, ng/mL (mg/L x 1000)
    Cc <- 1000 * central / vc

    # Serum uric acid, mg/dL
    sUA <- e0 - emax * Cc / (ec50 + Cc)

    Cc ~ add(addSd) + prop(propSd)
    sUA ~ prop(propSd_sUA)
  })
}
