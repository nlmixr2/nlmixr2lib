FDA_2019_ivabradine_pk <- function() {
  description <- paste(
    "Parent + metabolite population PK model for oral ivabradine (S16257) and",
    "its active N-demethylated metabolite S18982 in children aged 6 months to",
    "18 years with heart failure due to dilated cardiomyopathy (Study",
    "CL2-090). Sponsor (Servier) MONOLIX model reprinted in the FDA Pediatric",
    "Clinical Pharmacology Review of NDA 209964. Dual absorption: a fraction",
    "F1 of each dose reaches the two-compartment parent model with first-order",
    "rate ka1, and a fraction F2 is metabolised pre-systemically and reaches",
    "the one-compartment metabolite model (volume = parent Vc + Vp) with rate",
    "ka2, so every dose is given to both `depot` and `depot_s18982`. The",
    "parent is cleared by a renal arm and a metabolic arm that forms S18982",
    "(equal molecular weights assumed). Allometric weight scaling (exponent",
    "0.75 on clearances, 1 on volumes, reference 70 kg) and a sigmoid age",
    "maturation (Hill 0.83, half-maturation age 0.31 years) on the parent",
    "metabolic and renal clearances and the metabolite clearance. Fitted to",
    "dried-blood-spot whole-blood concentrations."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research, Office of Clinical Pharmacology. NDA 209964 ORIG-1 (Corlanor,",
    "ivabradine oral solution; Amgen, developed by Les Laboratoires Servier),",
    "Pediatric Clinical Pharmacology Review (BPCA), signed 2019-04-12 (Martina",
    "D. Sahre, Eliford N. Kitabi, Chao Liu, Sudharshan Hariharan, Mehul U.",
    "Mehta), approved 2019-04-22. Appendix 4.4 'Population pharmacokinetic",
    "model development and validation': Figure 9 (structure), Equations 2-3",
    "and Table 13 'Final estimates of population pharmacokinetic parameters'",
    "(printed p. 29-30). URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/209964%20ivabradine%20clinpharm%20bpca.pdf.",
    "Half-maturation age of the Equation 3 maturation function (0.31 years,",
    "not printed in the review) from the literature CYP3A4 ontogeny function",
    "whose Hill exponent of 0.83 the review cites: Johnson TN,",
    "Rostami-Hodjegan A, Tucker GT. Prediction of the clearance of eleven",
    "drugs and associated variability in neonates, infants and children.",
    "Clin Pharmacokinet. 2006;45(9):931-956. doi:10.2165/00003088-200645090-00005."
  )
  vignette <- "FDA_2019_ivabradine"
  # Dose in mg and volumes in L give central / vc in mg/L; * 1000 gives ng/mL.
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # Every administered dose goes to BOTH depots (same amount, same time): f()
  # splits it into the directly absorbed parent fraction F1 and the
  # pre-systemically formed metabolite fraction F2.
  dosing <- c("depot", "depot_s18982")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric power on the parent clearances (metabolic, renal,",
        "inter-compartmental; exponent 0.75 fixed), the metabolite clearance",
        "(0.75) and the parent central and peripheral volumes (1 fixed; the",
        "metabolite volume is their sum). Review Equation 2 prints",
        "(WT_i / WT_TV) without a value for WT_TV; 70 kg is assumed (see",
        "vignette Assumptions and deviations)."
      ),
      source_name = "WT"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Sigmoid maturation AGE^0.83 / (AGE^0.83 + 0.31^0.83) on the parent",
        "metabolic and renal clearances and the metabolite clearance",
        "(Equation 3 and its caption). Age in years; the review does not state",
        "the unit, and years is the unit of the literature function supplying",
        "the 0.31-year half-maturation age. Study population 6 months to 18",
        "years."
      ),
      source_name = "AGE"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "ivabradine", units = "mg", specimen = "administration site", verified = TRUE),
    depot_s18982 = list(
      analyte = "ivabradine (pre-systemic route to S18982)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(analyte = "ivabradine", units = "mg", specimen = "whole blood", verified = TRUE),
    peripheral1 = list(analyte = "ivabradine", units = "mg", specimen = "tissue", verified = TRUE),
    central_s18982 = list(
      analyte = "S18982 (N-demethylated ivabradine)",
      units = "mg",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 73L,
    n_studies = 1L,
    studies = "CL2-090 (international, multicentre, randomised, double-blind, placebo-controlled PK/PD study; CSR NP33304)",
    age_range = "6 months to 18 years",
    weight_range = "not printed (dosing classes <40 kg and >=40 kg)",
    sex_female_pct = NA_real_,
    disease_state = "Chronic heart failure due to dilated cardiomyopathy, on optimal background therapy",
    dose_range = paste(
      "Twice daily oral solution or tablet, titrated: 0.02-0.20 mg/kg (6-12",
      "months), 0.05-0.30 mg/kg (1-18 years, <40 kg), 2.5-15 mg (>=40 kg)",
      "(review Table 2)"
    ),
    regions = "international (not itemised in the review)",
    notes = paste(
      "73 children were randomised to ivabradine and 43 to placebo; the",
      "review does not print the number of subjects or observations in the PK",
      "dataset. Up to five sparse samples per child (days 13 and 14 dried",
      "blood spots; one plasma and dried-blood-spot pair between days 28 and",
      "70; review Table 12). Concentrations below the limit of quantification",
      "were handled as left-censored."
    )
  )

  ini({
    # Absorption: directly absorbed parent (Table 13)
    lka <- log(2.14); label("Parent absorption rate constant ka1 (1/h)") # Table 13 'ka1 (1/h)' = 2.14 (RSE 28%)
    logitfdepot <- fixed(log(0.38 / (1 - 0.38))); label("Logit of the parent bioavailability F1 (unitless)") # Table 13 'F1' = 0.38 fixed; logit scale carries the 60.3% IIV

    # Absorption: pre-systemically formed metabolite (Table 13)
    lka_s18982 <- fixed(log(0.51)); label("Metabolite absorption rate constant ka2 (1/h)") # Table 13 'ka2 (1/h)' = 0.51 fixed
    lfdepot_s18982 <- fixed(log(0.18)); label("Fraction of the dose reaching S18982 pre-systemically F2 (fraction)") # Table 13 'F2' = 0.18 fixed

    # Parent disposition at 70 kg, fully mature (Table 13)
    lvc <- log(24.9); label("Parent central volume V1 (L)") # Table 13 'V1 (L)' = 24.9 (RSE 10%)
    lvp <- log(82.6); label("Parent peripheral volume V3 (L)") # Table 13 'V3 (L)' = 82.6 (RSE 11%)
    lq <- log(1.85); label("Parent inter-compartmental clearance Q (L/h)") # Table 13 'Q1 (L/h)' = 1.85 (RSE 19%)
    lcl_met <- log(9.21); label("Parent metabolic clearance forming S18982 CLpm (L/h)") # Table 13 'CLpm (L/h)' = 9.21 (RSE 8%)
    lcl_renal <- log(1.02); label("Parent renal clearance CLpr (L/h)") # Table 13 'CLpr (L/h)' = 1.02 (RSE 17%)

    # Metabolite disposition (Table 13; volume = V1 + V3, Assumption 7)
    lcl_s18982 <- log(48.6); label("S18982 clearance CLm (L/h)") # Table 13 'CLm (L/h)' = 48.6 (RSE 6%)

    # Covariate effects (Equations 2-3)
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on clearances (unitless)") # Equation 2 caption: theta_WT fixed to 0.75 for clearance
    cov_wt_vc_vp <- fixed(1); label("Allometric exponent on volumes (unitless)") # Equation 2 caption: theta_WT fixed to 1 for volume
    mat_hill <- fixed(0.83); label("Hill exponent of the age maturation function (unitless)") # Equation 3 caption: effect of age fixed to the literature value 0.83
    mat_mf50 <- fixed(0.31); label("Age at half maturation (year)") # not printed (Equation 3 repeats AGE^0.83 in its denominator); Johnson 2006 CYP3A4 ontogeny value, cited for the 0.83 exponent

    # IIV (Table 13 'IIV (%)' read as the MONOLIX omega, variance = (IIV/100)^2;
    # the COV row, 1 fixed with 64.6% IIV, is undefined in the review and omitted)
    etalka ~ 2.8224 # Table 13 ka1 IIV 168% (RSE 15%); 1.68^2
    etalogitfdepot ~ 0.363609 # Table 13 F1 IIV 60.3% (RSE 9%); 0.603^2 on the logit scale
    etalvc ~ 0.034969 # Table 13 V1 IIV 18.7% (RSE 65%); 0.187^2
    etalvp ~ 0.299209 # Table 13 V3 IIV 54.7% (RSE 20%); 0.547^2
    etalq ~ 0.881721 # Table 13 Q1 IIV 93.9% (RSE 20%); 0.939^2
    etalcl_met ~ 0.020164 # Table 13 CLpm IIV 14.2% (RSE 55%); 0.142^2
    etalcl_renal ~ 0.075076 # Table 13 CLpr IIV 27.4% (RSE 50%); 0.274^2
    etalcl_s18982 ~ 0.052441 # Table 13 CLm IIV 22.9% (RSE 17%); 0.229^2

    # Residual error (Table 13; MONOLIX combined1 for S18982)
    propSd <- 0.389; label("Parent proportional residual SD (fraction)") # Table 13 'S 16257 prop (%)' = 38.9 (RSE 7%)
    addSd_s18982 <- 0.122; label("S18982 additive residual SD (ng/mL)") # Table 13 'S 18982 add (ng/mL)' = 0.122 (RSE 17%)
    propSd_s18982 <- 0.177; label("S18982 proportional residual SD (fraction)") # Table 13 'S 18982 prop (%)' = 17.7 (RSE 15%)
  })
  model({
    # Allometry (Equation 2, reference weight 70 kg) and maturation (Equation 3)
    wt_cl <- (WT / 70)^cov_wt_cl
    wt_v <- (WT / 70)^cov_wt_vc_vp
    fmat <- AGE^mat_hill / (AGE^mat_hill + mat_mf50^mat_hill)

    ka <- exp(lka + etalka)
    ka_s18982 <- exp(lka_s18982)
    fdepot <- expit(logitfdepot + etalogitfdepot)
    fdepot_s18982 <- exp(lfdepot_s18982)

    vc <- exp(lvc + etalvc) * wt_v
    vp <- exp(lvp + etalvp) * wt_v
    q <- exp(lq + etalq) * wt_cl
    cl_met <- exp(lcl_met + etalcl_met) * wt_cl * fmat
    cl_renal <- exp(lcl_renal + etalcl_renal) * wt_cl * fmat
    cl_s18982 <- exp(lcl_s18982 + etalcl_s18982) * wt_cl * fmat
    # Assumption 7: metabolite volume equals the parent's total volume
    vc_s18982 <- vc + vp

    d/dt(depot) <- -ka * depot
    d/dt(depot_s18982) <- -ka_s18982 * depot_s18982
    d/dt(central) <- ka * depot - (cl_met + cl_renal) / vc * central - q / vc * central + q / vp * peripheral1
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1
    # Assumption 2: equal molecular weights, so formed mass enters unchanged
    d/dt(central_s18982) <- ka_s18982 * depot_s18982 + cl_met / vc * central - cl_s18982 / vc_s18982 * central_s18982

    f(depot) <- fdepot
    f(depot_s18982) <- fdepot_s18982

    Cc <- 1000 * central / vc
    Cc_s18982 <- 1000 * central_s18982 / vc_s18982

    Cc ~ prop(propSd)
    Cc_s18982 ~ add(addSd_s18982) + prop(propSd_s18982) + combined1()
  })
}
