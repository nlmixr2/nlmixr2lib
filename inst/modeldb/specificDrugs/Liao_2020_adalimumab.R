Liao_2020_adalimumab <- function() {
  description <- paste(
    "Population PK model of adalimumab (Humira, single 40 mg SC dose) in",
    "healthy adults with a mechanistic drug / anti-drug antibody (ADA)",
    "interplay. First-order SC absorption into a one-compartment total-drug",
    "pool; drug and ADA bind reversibly (rapid equilibrium, Kd = 3 nM, quadratic",
    "solution for the complex). Unbound drug is cleared linearly (CL_D), the",
    "drug-ADA complex by CL_C, unbound ADA by CL_A. ADA appears after a",
    "three-compartment transit chain (unit stimulus at time 0) and is produced",
    "at rate K_INP. Body weight on CL_D, CL_C, V_D and V_A; ever-ADA-positive",
    "status on CL_D and K_INP. Outputs: total adalimumab concentration and",
    "log10 ADA titer from the titer-to-concentration assay relationship."
  )
  reference <- paste(
    "Liao KH, Udata C, Yin D, Sewell KL, Kantaridis C, Alvarez DF, Meng X.",
    "A mechanistic pharmacokinetic model with drug and antidrug antibody",
    "interplay, and its application for assessing the impact of",
    "immunogenicity response on bioequivalence testing. Br J Clin Pharmacol.",
    "2020;86(11):2182-2191. doi:10.1111/bcp.14312"
  )
  vignette <- "Liao_2020_adalimumab"

  # `ada` holds the total ADA amount (unbound + drug-bound) and
  # ada_transit1-3 the transit chain that delays ADA appearance (Supplemental
  # Table S1 X_TA and A_1-A_3). They carry ADA in nmol of the assay's
  # monoclonal positive control, not drug.
  paper_specific_compartments <- c("ada", "ada_transit1", "ada_transit2", "ada_transit3")

  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ug/mL"
  )
  dosing <- "depot"

  compartmentData <- list(
    depot = list(analyte = "adalimumab", units = "mg", specimen = "not applicable", verified = TRUE),
    central = list(
      analyte = "adalimumab (total: unbound + ADA-bound)",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    ada = list(
      analyte = "anti-adalimumab antibody (total: unbound + drug-bound)",
      units = "nmol (positive-control equivalent)",
      specimen = "serum",
      verified = TRUE
    ),
    ada_transit1 = list(
      analyte = "ADA formation signal (transit compartment 1)",
      units = "unitless (unit stimulus)",
      specimen = "not applicable",
      verified = TRUE
    ),
    ada_transit2 = list(
      analyte = "ADA formation signal (transit compartment 2)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    ada_transit3 = list(
      analyte = "ADA formation signal (transit compartment 3, accumulating)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Normalised to 81 kg (Supplemental Table S1, WT/81). Power exponent",
        "0.701 on CL_D and CL_C; exponent fixed at 1 on V_D and V_A = V_C."
      ),
      source_name = "WT"
    ),
    ADA_POS = list(
      description = paste(
        "Ever ADA-positive during the study (1) versus never positive (0),",
        "by the cell-based neutralising assay"
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ADA-negative)",
      notes = paste(
        "Subject-level, time-fixed: 1 if any sample (including one post-study",
        "sample) tested ADA-positive (Supplemental Methods definition).",
        "Enters as theta^ADA on CL_D (1.38) and K_INP (9.45) (Supplemental",
        "Table S1; Table 3). 82 of 133 subjects (61.7%) were ADA-positive",
        "(Table 1 titre-quartile counts, 39 + 43)."
      ),
      source_name = "ADA"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 133L,
    n_studies = 1L,
    age_range = "mean 35.1 (SD 9.1) and 35.3 (SD 9.3) years in the two Humira arms",
    weight_range = "mean 82.3 (SD 11.6) and 80.2 (SD 10.4) kg in the two Humira arms; median used for normalisation 81 kg",
    sex_female_pct = 0.75,
    disease_state = "Healthy adult volunteers",
    dose_range = "Single 40 mg subcutaneous dose of Humira (EU- or US-sourced)",
    regions = "Not stated (NCT01870986; bioanalysis at QPS LLC, Newark, DE, USA)",
    ada_positive_pct = 61.7,
    notes = paste(
      "Phase 1 three-arm PK similarity study NCT01870986; only the",
      "adalimumab-EU (n = 66) and adalimumab-US (n = 67) Humira arms were",
      "modelled. 2255 adalimumab concentrations (ELISA, LLOQ 250 ng/mL; BLQ",
      "handled with Beal M3) and 529 ADA titres (cell-based TNF-alpha",
      "neutralisation assay, sensitivity 251 ng/mL of positive control) over",
      "10 weeks. 132 of 133 subjects were male. NONMEM 7.1.2, ADVAN6, FOCE-I."
    )
  )

  ini({
    # Adalimumab disposition -- Table 3 and Supplemental Table S1.
    lcl <- log(0.0124); label("Clearance of unbound adalimumab CL_D in an ADA-negative 81 kg subject (L/h)") # Table 3 CL_D 0.0124 L/h (90% CI 0.0120-0.0133); S1 theta1
    cov_wt_cl <- 0.701; label("Power exponent of body weight on CL_D and CL_C (unitless)") # Table 3 'Exponent for body weight effect' 0.701 (0.648-0.730); S1 theta12 shared by CL_D and CL_C
    cov_ada_cl <- 1.38; label("Multiplicative CL_D ratio, ADA-positive to ADA-negative subjects (unitless)") # Table 3 'Ratio: ADA positive to negative subjects' 1.38 (1.25-1.43); S1 theta15^ADA
    lvc <- log(10.3); label("Distribution volume of unbound adalimumab V_D at 81 kg (L)") # Table 3 V_D 10.3 L (10.2-11.0); S1 theta2
    cov_wt_vc <- fixed(1); label("Power exponent of body weight on V_D (unitless)") # Table 3 V_D 'Exponent for body weight effect' 1 (FIX); S1 (WT/81) without exponent
    lcl_complex <- log(0.111); label("Clearance of the adalimumab-ADA complex CL_C at 81 kg (L/h)") # Table 3 CL_C 0.111 L/h (0.109-0.139); S1 theta3
    lvc_ada <- log(1.86); label("Distribution volume of unbound ADA and of the complex, V_A = V_C, at 81 kg (L)") # Table 3 'V_A and V_C' 1.86 L (1.64-2.02); S1 theta5
    cov_wt_vc_ada <- fixed(1); label("Power exponent of body weight on V_A = V_C (unitless)") # Table 3 V_A/V_C 'Exponent for body weight effect' 1 (FIX)
    lkel_ada <- fixed(log(0.00138)); label("Elimination rate constant of unbound ADA, CL_A/V_A (1/h)") # Table 3 'CL_A/V_A' 0.00138 1/h (FIX)
    kd <- fixed(3); label("Equilibrium dissociation constant of the adalimumab-ADA complex K_d (nM)") # Table 3 K_d 3 nM (FIX)
    lka <- log(0.0221); label("First-order SC absorption rate constant K_a (1/h)") # Table 3 K_a 0.0221 1/h (0.0205-0.0233); S1 theta6

    # ADA kinetics -- Table 3 and Supplemental Table S1.
    lktr <- log(0.000644); label("Rate constant of the ADA transit compartments K_tr (1/h)") # Table 3 K_tr 0.000644 1/h (0.000613-0.000767); S1 theta8
    lkin_ada <- log(0.132); label("ADA production rate K_INP in an ADA-negative subject, per unit transit signal (nmol/h)") # Table 3 K_INP 0.132 1/h (0.105-0.136); S1 theta9
    cov_ada_kin_ada <- 9.45; label("Multiplicative K_INP ratio, ADA-positive to ADA-negative subjects (unitless)") # Table 3 'Ratio: ADA positive to negative subjects' 9.45 (7.34-9.97); S1 theta14^ADA

    # IIV (Table 3 'IIV' column, read as CV% of a log-normal parameter:
    # omega^2 = log(1 + CV^2)). Correlations converted to covariances.
    etalcl + etalvc ~ c(
      0.10456,
      0.017620, 0.053309
    ) # Table 3 IIV CL_D 33.2%, V_D 23.4%; 'Correlation between eta(CL_D) and eta(V_D)' 0.236 -> cov = 0.236 * sqrt(0.10456 * 0.053309)
    etalka ~ 0.19118 # Table 3 IIV K_a 45.9% -> log(1 + 0.459^2)
    etalktr + etalkin_ada ~ c(
      0.27876,
      -0.019144, 0.059220
    ) # Table 3 IIV K_tr 56.7%, K_INP 24.7%; 'Correlation between eta(K_INP) and eta(K_tr)' -0.149 -> cov = -0.149 * sqrt(0.27876 * 0.05922)

    # Residual error: Y = F * exp(eps) for each measurement type (Methods,
    # Stochastic model components), encoded as proportional.
    propSd <- 0.123; label("Proportional residual SD for adalimumab concentration (fraction)") # Table 3 'Residual variability for drug concentration' 12.3%
    propSd_log10_ada_titer <- 0.291; label("Proportional residual SD for log10 ADA titer (fraction)") # Table 3 'Residual variability for log10(ADAtiter)' 29.1%
  })
  model({
    # Unit constants (not printed in the paper). Adalimumab molecular weight
    # approximately 148 kDa (Humira prescribing information); the ADA
    # positive control is a monoclonal anti-adalimumab IgG, taken as 150 kDa.
    mw_drug <- 148000
    mw_pc <- 150000
    mg_to_nmol <- 1e6 / mw_drug
    # Assay sensitivity C_PC,ACP = 251 ng/mL of positive control
    # (Supplemental Methods, Eq S2), in nM.
    c_pc_acp <- 251 * 1000 / mw_pc

    # Covariate and random effects (Supplemental Table S1)
    cl <- exp(lcl + etalcl) * (WT / 81)^cov_wt_cl * cov_ada_cl^ADA_POS
    vc <- exp(lvc + etalvc) * (WT / 81)^cov_wt_vc
    cl_complex <- exp(lcl_complex) * (WT / 81)^cov_wt_cl
    vc_ada <- exp(lvc_ada) * (WT / 81)^cov_wt_vc_ada
    vc_complex <- vc_ada
    cl_ada <- exp(lkel_ada) * vc_ada
    ka <- exp(lka + etalka)
    ktr <- exp(lktr + etalktr)
    kin_ada <- exp(lkin_ada + etalkin_ada) * cov_ada_kin_ada^ADA_POS

    # Rapid-equilibrium binding (Supplemental Table S1, Additional
    # Relationships). The complex amount X_C is the smaller root of
    # X_C^2 - b X_C + X_TD X_TA = 0 with b = K_d V_D V_A / V_C + X_TD + X_TA;
    # 2 X_TD X_TA / (b + sqrt(b^2 - 4 X_TD X_TA)) is the same root written
    # without the cancellation of 0.5 (b - sqrt(...)).
    bsum <- kd * vc * vc_ada / vc_complex + central + ada
    complex_amt <- 2 * central * ada / (bsum + sqrt(bsum^2 - 4 * central * ada))
    c_complex <- complex_amt / vc_complex
    c_unbound <- (central - complex_amt) / vc
    c_ada_unbound <- (ada - complex_amt) / vc_ada
    c_total <- c_unbound + c_complex
    c_ada_total <- c_ada_unbound + c_complex

    # Adalimumab disposition (amounts: depot mg, central nmol)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot * mg_to_nmol - cl * c_unbound - cl_complex * c_complex

    # ADA kinetics: unit stimulus in the first transit compartment at t = 0;
    # the third compartment accumulates and drives ADA production.
    d/dt(ada_transit1) <- -ktr * ada_transit1
    d/dt(ada_transit2) <- ktr * ada_transit1 - ktr * ada_transit2
    d/dt(ada_transit3) <- ktr * ada_transit2
    d/dt(ada) <- kin_ada * ada_transit3 - cl_ada * c_ada_unbound - cl_complex * c_complex
    ada_transit1(0) <- 1

    # Total adalimumab concentration in ug/mL (nM x g/mol / 1e6)
    Cc <- c_total * mw_drug / 1e6

    # ADA titer from total ADA and total drug (Supplemental Methods Eq S6);
    # floored at a titer of 1 (log10 = 0) where Eq S6 gives no positive titer.
    ada_titer <- c_ada_total / c_pc_acp - c_total / (c_pc_acp + kd)
    log10_ada_titer <- log10(max(ada_titer, 1))

    Cc ~ prop(propSd)
    log10_ada_titer ~ prop(propSd_log10_ada_titer)
  })
}
