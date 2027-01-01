# Joint parent-metabolite population PK model of tamoxifen, Z-endoxifen and
# Z4'-endoxifen built on the international CEPAM database (7,097 breast-cancer
# patients, 31 studies), extracted from Klima et al. 2026 (Clin Pharmacol Ther).
# The authors' NONMEM control stream (tam_endx.mod) is the authoritative
# structural source: https://github.com/Kloft-Lab/Klima-et-al-2026-model-code

Klima_2026_tamoxifen <- function() {
  description <- paste0(
    "Joint parent-metabolite population PK model of tamoxifen and its ",
    "N-desmethyltamoxifen hydroxylation products Z-endoxifen (active) and ",
    "Z4'-endoxifen in breast-cancer patients, with a CYP2D6-dependent / ",
    "CYP2D6-independent split of Z-endoxifen formation driven by a continuous ",
    "CYP2D6 percentage-activity covariate"
  )
  reference <- paste(
    "Klima S, Mc Laughlin AM, Kloft C, et al. A Precise Activity System for",
    "Pharmacogenetics Based on Estimation of CYP2D6 Allelic Percentage",
    "Activity from the International CEPAM Database.",
    "Clin Pharmacol Ther. 2026. doi:10.1002/cpt.70560. PMID:43015984.",
    "NONMEM code: https://github.com/Kloft-Lab/Klima-et-al-2026-model-code",
    sep = " "
  )
  vignette <- "Klima_2026_tamoxifen"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "tamoxifen", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tamoxifen", units = "mg", specimen = "plasma", verified = TRUE),
    central_endox = list(
      analyte = "Z-endoxifen (tracked in tamoxifen-mass-equivalents)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    central_z4endox = list(
      analyte = "Z4'-endoxifen (tracked in tamoxifen-mass-equivalents)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on tamoxifen clearance, normalized to 50 years (dataset median). Dataset median 51, range 22-95.",
      source_name = "AGE"
    ),
    WT = list(
      description = "Body weight at baseline",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on tamoxifen clearance and on Z-endoxifen and Z4'-endoxifen elimination clearances, normalized to 70 kg (dataset median). Dataset median 68, range 32-190.",
      source_name = "WEIGHT"
    ),
    CYP2D6 = list(
      description = "CYP2D6 individual metabolic-activity score: diplotype-averaged CYP2D6 allelic percentage activity (CYP2D6-PA), the mean of the two allelic percentage activities (CYP2D6-APA)",
      units = "(fraction)",
      type = "continuous",
      reference_category = NULL,
      notes = "Direct multiplier on the CYP2D6-dependent Z-endoxifen formation clearance; reference 1.0 = CYP2D6*1/*1 (100% activity). Ranges from 0 (two no-function alleles) through >1 (gene duplications). Each allele's CYP2D6-APA and the limited-genotyping bias correction are data-preparation steps upstream of the model (paper Table 2 / Equations 1-3); the model consumes only the diplotype-averaged value CYP2D6_GEN. Representative diplotype values from Table 2: *1/*1 = 1.00, *1/*2 = 0.821, *2/*2 = 0.642, *1/*10 = 0.616, *10/*10 = 0.232, *4/*4 = 0 (nonfunctional), *1/*41 = 0.581.",
      source_name = "CYP2D6_GEN"
    ),
    CYP3A4 = list(
      description = "CYP3A4 genotype-predicted phenotype as an ordinal metabolic-activity score",
      units = "(categorical)",
      type = "continuous",
      reference_category = NULL,
      notes = "Exponential ordinal effect on tamoxifen clearance, centered on the normal metabolizer (NM = 2). Ordinal scale 0 = poor, 1 = intermediate, 2 = normal, 3 = ultrarapid metabolizer per the paper's genotype-to-phenotype translation (Pratt 2023 / Whirl-Carrillo 2021).",
      source_name = "CYP3A4_PHENO"
    ),
    CYP2C9 = list(
      description = "CYP2C9 genotype-predicted phenotype as an ordinal metabolic-activity score",
      units = "(categorical)",
      type = "continuous",
      reference_category = NULL,
      notes = "Exponential ordinal effect on the CYP2D6-independent Z-endoxifen formation clearance, centered on the normal metabolizer (NM = 2). Ordinal scale 0 = poor, 1 = intermediate, 2 = normal metabolizer.",
      source_name = "CYP2C9_PHENO"
    ),
    CONMED_CYP2D6_INH_WEAKMOD = list(
      description = "Concomitant weak or moderate CYP2D6 inhibitor coadministration (pooled)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no weak/moderate CYP2D6 inhibitor)",
      notes = "1 = patient on a weak or moderate CYP2D6 inhibitor (pooled: only n=7 moderate patients); 0 otherwise. Reduces CYP2D6-dependent Z-endoxifen formation to 68.2% of the uninhibited value. Inhibitor strength classified per the Flockhart Table. Reference (no inhibitor) = this indicator and CONMED_CYP2D6_INH_STRONG both 0.",
      source_name = "INH_2D6 (levels 1 and 2)"
    ),
    CONMED_CYP2D6_INH_STRONG = list(
      description = "Concomitant strong CYP2D6 inhibitor coadministration",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no strong CYP2D6 inhibitor)",
      notes = "1 = patient on a strong CYP2D6 inhibitor; 0 otherwise. Abolishes CYP2D6-dependent Z-endoxifen formation (relative activity fixed to 0, complete inhibition). Inhibitor strength classified per the Flockhart Table.",
      source_name = "INH_2D6 (level 3)"
    ),
    NONADHERENT = list(
      description = "Reported non-adherence to tamoxifen in the CEPAM database",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (adherent)",
      notes = "1 = patient reported as non-adherent; 0 = adherent (reference). Fractional change on tamoxifen bioavailability: a non-adherent patient has F reduced to 0.274 of the adherent reference.",
      source_name = "NONADH"
    ),
    SAMPLE_INTENSIVE = list(
      description = "Sampling design of the study contributing the observation",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (single sampling timepoint per patient)",
      notes = "1 = observation from a study with MULTIPLE sampling timepoints per patient (intensive); 0 = study with a SINGLE sampling timepoint per patient (sparse). Switches the residual-error magnitude for tamoxifen and Z-endoxifen: the single-timepoint studies (93.7% of patients) carry a larger residual SD because sample-collection times were frequently missing. The paper calls these monosample vs multisample studies.",
      source_name = "FLAG_OCC"
    )
  )

  population <- list(
    n_subjects = 7097,
    n_studies = 31,
    species = "human",
    age_range = "22-95 years (median 51)",
    weight_range = "32-190 kg (median 68)",
    sex_female_pct = 100,
    race_ethnicity = "White 48.4%, Asian 14.0%, Black/African American 6.35%, Other 0.96%, missing 30.3%",
    disease_state = "Hormone-receptor-positive breast cancer on oral tamoxifen at steady state",
    dose_range = "5-40 mg PO QD (93.7% of PK samples at 20 mg QD)",
    regions = "International multi-study pooled cohort (CEPAM database, >30 clinical studies)",
    notes = "Male patients (n=4) and patients not yet at tamoxifen steady state were excluded, so the analysis population is female and at steady state. Z-endoxifen measured in 86.5% of patients, total endoxifen (isomer-nonseparating assays) in 13.5%, Z4'-endoxifen in 19.4%. 93.7% of patients had a single PK sampling timepoint."
  )

  ini({
    # Structural parameter values: Klima 2026 Table 3 and the authors' NONMEM
    # control stream tam_endx.mod ($THETA). Reference patient: 70 kg, 50 years,
    # CYP2D6*1/*1, CYP3A4 and CYP2C9 normal metabolizers, adherent, no CYP2D6
    # inhibitor. Clearances and volumes are apparent (/F); F fixed to 1.
    lka <- log(1.18)
    label("Tamoxifen first-order absorption rate constant (1/h)")
    # Table 3: ka = 1.18 1/h (RSE 12.8%); tam_endx.mod THETA(4) = 1.18
    ltlag <- log(0.401)
    label("Tamoxifen absorption lag time (h)")
    # Table 3: tlag = 0.401 h (RSE 15.3%); tam_endx.mod THETA(3) = 0.401
    lvc <- log(770)
    label("Apparent tamoxifen volume of distribution, VTAM,C/F (L)")
    # Table 3: VTAM,C/F = 770 L (RSE 4.86%); tam_endx.mod THETA(2) = 770
    lcl <- log(6.05)
    label("Apparent tamoxifen clearance to other (non-endoxifen) metabolites, CLTAM/F (L/h)")
    # Table 3: CLTAM/F = 6.05 L/h (RSE 0.718%); tam_endx.mod THETA(1) = 6.05

    lcl_2d6_endox <- log(0.478)
    label("Apparent CYP2D6-dependent Z-endoxifen formation clearance, CLCYP2D6/F (L/h)")
    # Table 3: CLCYP2D6/F = 0.478 L/h (RSE 1.79%); tam_endx.mod THETA(5) = 0.478
    lcl_form_endox <- log(0.160)
    label("Apparent CYP2D6-independent Z-endoxifen formation clearance, CLother/F (L/h)")
    # Table 3: CLother/F = 0.160 L/h (RSE 2.31%); tam_endx.mod THETA(6) = 0.16
    lcl_form_z4endox <- log(0.315)
    label("Apparent Z4'-endoxifen formation clearance from tamoxifen, CLZ4'MET/F (L/h)")
    # Table 3: CLZ4'MET/F = 0.315 L/h (RSE 1.22%); tam_endx.mod THETA(9) = 0.315

    lvc_endox <- fixed(log(400))
    label("Apparent Z-endoxifen volume of distribution, VZ-ENDX,C/F (L)")
    # Table 3: VZ-ENDX,C/F = 400 L (Fixed); tam_endx.mod THETA(7) = 400 FIX
    # (Ahmad et al. 2010 Clin Pharmacol Ther 88(6):814-817)
    lcl_endox <- fixed(log(5.1))
    label("Apparent Z-endoxifen elimination clearance, CLZ-ENDX/F (L/h)")
    # Table 3: CLZ-ENDX/F = 5.10 L/h (Fixed); tam_endx.mod THETA(8) = 5.1 FIX
    # (Ahmad et al. 2010)
    lvc_z4endox <- fixed(log(400))
    label("Apparent Z4'-endoxifen volume of distribution, VZ4'-ENDX,C/F (L)")
    # Table 3: VZ4'-ENDX,C/F = 400 L (Fixed = VZ-ENDX); tam_endx.mod TVV4 = TVV3
    lcl_z4endox <- fixed(log(5.1))
    label("Apparent Z4'-endoxifen elimination clearance, CLZ4'-ENDX/F (L/h)")
    # Table 3: CLZ4'-ENDX/F = 5.10 L/h (Fixed = CLZ-ENDX); tam_endx.mod THETA(10) = 5.1 FIX

    # Covariate effects. tam_endx.mod THETA numbers given in each comment.
    cov_age_cl <- fixed(-0.269)
    label("Power exponent, age on tamoxifen clearance CLTAM/F (unitless)")
    # Table 3: Age exponent on CLTAM/F = -0.269 (RSE 11.5%); THETA(11)
    cov_wt_cl <- fixed(0.170)
    label("Power exponent, body weight on tamoxifen clearance CLTAM/F (unitless)")
    # Table 3: Body weight exponent on CLTAM/F = 0.170 (RSE 21.2%); THETA(12)
    cov_cyp3a4_cl <- fixed(0.163)
    label("Exponential coefficient, CYP3A4 phenotype on tamoxifen clearance CLTAM/F (unitless)")
    # Table 3: CYP3A4 = 0.163 (RSE 21.2%); THETA(13); exp(0.163*(CYP3A4-2))
    cov_cyp2c9_cl_form_endox <- fixed(0.378)
    label("Exponential coefficient, CYP2C9 phenotype on CYP2D6-independent Z-endoxifen formation CLother/F (unitless)")
    # Table 3: CYP2C9 = 0.378 (RSE 14.6%); THETA(35); exp(0.378*(CYP2C9-2))
    cov_wt_cl_endox <- fixed(0.406)
    label("Power exponent, body weight on Z-endoxifen elimination CLZ-ENDX/F (unitless)")
    # Table 3: Body weight exponent on CLZ-ENDX/F = 0.406 (RSE 8.35%); THETA(34)
    cov_wt_cl_z4endox <- fixed(0.234)
    label("Power exponent, body weight on Z4'-endoxifen elimination CLZ4'-ENDX/F (unitless)")
    # Table 3: Body weight exponent on CLZ4'-ENDX/F = 0.234 (RSE 26.4%); THETA(36)
    cov_nonadherent_fdepot <- fixed(-0.726)
    label("Fractional change in tamoxifen bioavailability F due to reported non-adherence (unitless)")
    # Table 3: Non-adherence = -0.726 (RSE 1.57%); THETA(33); F = 1 + (-0.726)*NONADH

    # CYP2D6 inhibitor relative-activity multipliers on the CYP2D6-dependent
    # Z-endoxifen formation clearance. These are retained-fraction multipliers
    # (1 = uninhibited reference), not log/additive shifts; see model().
    cov_conmed_cyp2d6_inh_weakmod_cl <- fixed(0.682)
    label("Relative CYP2D6 activity under a weak/moderate inhibitor, on CYP2D6-dependent Z-endoxifen formation (unitless)")
    # Table 3: CYP2D6 inhibitor (weak/moderate) = 0.682 (RSE 6.76%); THETA(14)
    cov_conmed_cyp2d6_inh_strong_cl <- fixed(0)
    label("Relative CYP2D6 activity under a strong inhibitor, on CYP2D6-dependent Z-endoxifen formation (unitless)")
    # Table 3: CYP2D6 inhibitor (strong) = 0 (Fixed, complete inhibition); THETA(15)

    # IIV is log-normal (additive on the log scale); the reported estimates are
    # variances. etalcl variance 0.244 (%CV 52.6%); etalcl_form_endox variance
    # 0.0755 (%CV 28.0%), applied to the JOINT CYP2D6-dependent + -independent
    # Z-endoxifen formation (tam_endx.mod ETA(2) on CL23 = CL231 + CL232).
    etalcl ~ 0.244
    # Table 3: IIV CLTAM/F = variance 0.244 (52.6% CV, RSE 1.11%); OMEGA(1)
    etalcl_form_endox ~ 0.0755
    # Table 3: IIV joint Z-endoxifen formation = variance 0.0755 (28.0% CV, RSE 3.84%); OMEGA(2)

    # Residual error is exponential (additive on the log scale), so the SDs are
    # on the log scale. The paper reports residual VARIANCES; the SD used here
    # is sqrt(variance). Separate residuals for single- (sparse) vs
    # multiple-timepoint (intensive) studies for tamoxifen and Z-endoxifen.
    expSd_Cc_sparse <- sqrt(0.0852)
    label("Log-scale residual SD, tamoxifen, single-timepoint monosample studies; log units (unitless)")
    # Table 3: RUV TAM monosample = variance 0.0852 (29.8% CV, RSE 2.44%); SIGMA(1)
    expSd_Cc_intensive <- sqrt(0.0292)
    label("Log-scale residual SD, tamoxifen, multiple-timepoint multisample studies; log units (unitless)")
    # Table 3: RUV TAM multisample = variance 0.0292 (17.2% CV, RSE 1.55%); SIGMA(3)
    expSd_endox_sparse <- sqrt(0.175)
    label("Log-scale residual SD, Z-endoxifen, single-timepoint monosample studies; log units (unitless)")
    # Table 3: RUV Z-ENDX monosample = variance 0.175 (43.7% CV, RSE 2.18%); SIGMA(2)
    expSd_endox_intensive <- sqrt(0.027)
    label("Log-scale residual SD, Z-endoxifen, multiple-timepoint multisample studies; log units (unitless)")
    # Table 3: RUV Z-ENDX multisample = variance 0.027 (16.5% CV, RSE 1.58%); SIGMA(4)
    expSd_z4endox <- sqrt(0.171)
    label("Log-scale residual SD, Z4-prime-endoxifen; log units (unitless)")
    # Table 3: RUV Z4'-ENDX = variance 0.171 (43.2% CV, RSE 2.31%); SIGMA(6)
    expSd_totendox <- sqrt(0.283)
    label("Log-scale residual SD, total endoxifen for isomer-nonseparating assays; log units (unitless)")
    # Table 3: RUV total ENDX = variance 0.283 (57.2% CV, RSE 2.73%); SIGMA(5)
  })

  model({
    # Molar masses for the tamoxifen-mass-equivalent -> endoxifen concentration
    # conversion. Metabolite amounts are tracked in tamoxifen-mass-equivalents
    # (1 mole tamoxifen -> 1 mole metabolite), so the measured endoxifen
    # concentration carries the Mendx/Mtam ratio (tam_endx.mod S3/S4 scaling).
    mtam <- 371.51456
    mendx <- 373.48738

    # Tamoxifen disposition. CLTAM/F (to other metabolites) carries age, weight
    # and CYP3A4 effects and the parent IIV.
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) *
      (AGE / 50)^cov_age_cl *
      (WT / 70)^cov_wt_cl *
      exp(cov_cyp3a4_cl * (CYP3A4 - 2))
    vc <- exp(lvc)

    # CYP2D6 inhibitor relative activity: 1 with no inhibitor, 0.682 under a
    # weak/moderate inhibitor, 0 under a strong inhibitor. Reference is both
    # indicators 0.
    cyp2d6_inh <- (1 - CONMED_CYP2D6_INH_WEAKMOD - CONMED_CYP2D6_INH_STRONG) +
      cov_conmed_cyp2d6_inh_weakmod_cl * CONMED_CYP2D6_INH_WEAKMOD +
      cov_conmed_cyp2d6_inh_strong_cl * CONMED_CYP2D6_INH_STRONG

    # Z-endoxifen formation: CYP2D6-dependent arm (scaled by the diplotype
    # CYP2D6 percentage activity and by inhibitor relative activity) plus a
    # CYP2D6-independent arm (scaled by CYP2C9 phenotype). The joint-formation
    # IIV multiplies the sum.
    cl_2d6_endox <- exp(lcl_2d6_endox) * CYP2D6 * cyp2d6_inh
    cl_other_endox <- exp(lcl_form_endox) * exp(cov_cyp2c9_cl_form_endox * (CYP2C9 - 2))
    cl_form_endox <- (cl_2d6_endox + cl_other_endox) * exp(etalcl_form_endox)

    # Z4'-endoxifen formation (no covariate, no IIV).
    cl_form_z4endox <- exp(lcl_form_z4endox)

    # Metabolite disposition. Volumes fixed; elimination clearances carry a
    # body-weight power effect.
    vc_endox <- exp(lvc_endox)
    cl_elim_endox <- exp(lcl_endox) * (WT / 70)^cov_wt_cl_endox
    vc_z4endox <- exp(lvc_z4endox)
    cl_elim_z4endox <- exp(lcl_z4endox) * (WT / 70)^cov_wt_cl_z4endox

    # Bioavailability: fixed reference 1, reduced by reported non-adherence.
    fdepot <- 1 + cov_nonadherent_fdepot * NONADHERENT

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot -
      (cl + cl_form_endox + cl_form_z4endox) * central / vc
    d/dt(central_endox) <- cl_form_endox * central / vc -
      cl_elim_endox * central_endox / vc_endox
    d/dt(central_z4endox) <- cl_form_z4endox * central / vc -
      cl_elim_z4endox * central_z4endox / vc_z4endox

    f(depot) <- fdepot
    lag(depot) <- exp(ltlag)

    # Concentrations in ng/mL. Tamoxifen: amount (mg) / vc (L) gives mg/L, times
    # 1000 gives ng/mL. Endoxifen species: additionally scaled by Mendx/Mtam to
    # convert the tamoxifen-mass-equivalent amount to endoxifen mass. Total
    # endoxifen is the sum of the two isomers (the observable for assays that
    # cannot separate Z- from Z4'-endoxifen).
    Cc <- central / vc * 1000
    Cc_endox <- central_endox / vc_endox * (mendx / mtam) * 1000
    Cc_z4endox <- central_z4endox / vc_z4endox * (mendx / mtam) * 1000
    Cc_totendox <- Cc_endox + Cc_z4endox

    expSd <- expSd_Cc_intensive * SAMPLE_INTENSIVE +
      expSd_Cc_sparse * (1 - SAMPLE_INTENSIVE)
    expSd_endox <- expSd_endox_intensive * SAMPLE_INTENSIVE +
      expSd_endox_sparse * (1 - SAMPLE_INTENSIVE)

    Cc ~ lnorm(expSd)
    Cc_endox ~ lnorm(expSd_endox)
    Cc_z4endox ~ lnorm(expSd_z4endox)
    Cc_totendox ~ lnorm(expSd_totendox)
  })
}
