FDA_2017_buprenorphine <- function() {
  description <- paste(
    "Two-compartment population PK model for transdermal buprenorphine",
    "(Butrans, buprenorphine transdermal system, BTDS) in pediatric",
    "patients aged 7-16 years with moderate-to-severe chronic pain from",
    "PREA PMR study BUP3031 (sponsor-fitted by Purdue Pharma, modeling",
    "report PRD0101F; reviewed in FDA NDA 021306 SUPPL-27 Pediatric",
    "Clinical Pharmacology Review, 2017). Sequential zero-order (D1)",
    "then first-order (ka) absorption from the patch depot with fixed",
    "allometric ideal body weight (IBW, reference 70 kg) scaling on",
    "CL/F, Q/F (exponent 0.75) and Vc/F, Vp/F (exponent 1), correlated",
    "IIV on CL/F and Vc/F, four-occasion IOV on F, D1, and ka, and",
    "proportional residual error. Doses are entered as total patch",
    "buprenorphine content in mg (2.5, 5, 7.5, 10, 15, or 20 mg for",
    "the corresponding mcg/h 7-day patch strengths) into depot with",
    "rate = -2."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and",
    "Research, Office of Clinical Pharmacology Review, Butrans",
    "(buprenorphine transdermal system, BTDS), NDA 021306 SUPPL-27",
    "(S027, Reference ID 4150833), Pediatric Clinical Pharmacology",
    "Review (PREA PMR Study BUP3031; Sponsor: Purdue Pharma; modeling",
    "report PRD0101F), signed 2017-09-11, decision date 2017-10-13.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/194_21306S27%20buprenorphine%20clinpharm%20prea.pdf"
  )
  vignette <- "FDA_2017_buprenorphine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    IBW = list(
      description = "Ideal body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Used for allometric size scaling of CL/F and Q/F (exponent 0.75)",
        "and Vc/F and Vp/F (exponent 1) normalized to 70 kg (Section 3.2,",
        "p. 5; Table 1, p. 6; Table 3 footnote, p. 10). The FDA review",
        "does not print the IBW equation; Table 3 reports age-stratified",
        "median IBW from 24.2 kg (age 7 years) to 61.5 kg (age 16 years).",
        "Time-fixed baseline value."
      ),
      source_name = "IBW"
    ),
    OCC = list(
      description = "Integer-valued occasion indicator for inter-occasion-variability multiplexing.",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Values 1, 2, 3, 4 identify the weekly 7-day BTDS patch",
        "application occasion during the 4-week PK sampling period of",
        "study BUP3031 (Section 3.2, p. 5). The four-occasion structure",
        "matches the NONMEM eta numbering in Tables 1-2 (pp. 6-7):",
        "eta_3..eta_6 for IOV on F, eta_7..eta_10 for IOV on D1, and",
        "eta_11..eta_14 for IOV on ka. Each IOV parameter shares one",
        "variance across all four occasions (occasions 2-4 fixed to",
        "occasion 1, equivalent to NONMEM $OMEGA BLOCK(1) SAME).",
        "Decomposed inside model() into oc1..oc4; pass OCC = 1 for",
        "single-occasion runs with IOV, or OCC = 0 to omit IOV."
      ),
      source_name = "OCC"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "buprenorphine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "buprenorphine",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "buprenorphine",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 38L,
    n_studies = 1L,
    age_range = "7-16 years (7-11 years: n=5 evaluable / 6 treated; 12-16 years: n=33 evaluable / 35 treated)",
    weight_range = "Individual weights not reported; Table 3 median IBW 24.2 kg (age 7) to 61.5 kg (age 16), cohort medians 34.4 kg (7-11 y) and 56.6 kg (12-16 y)",
    sex_female_pct = NA_real_,
    disease_state = "pediatric patients with moderate-to-severe chronic pain requiring continuous, around-the-clock opioid treatment",
    dose_range = "BTDS (Butrans) 2.5, 5, 7.5, 10, 15, and 20 mcg/h weekly (7-day) transdermal patches (2.5-20 mg total buprenorphine content per patch); initiated at 2.5 mcg/h (7-11 years) or 5 mcg/h (12-16 years) and titrated up to 20 mcg/h for up to 24 weeks",
    notes = paste(
      "Sponsor-fitted (Purdue Pharma, report PRD0101F) pediatric PopPK",
      "model from open-label, multicenter PREA PMR study BUP3031 (41",
      "treated, 38 evaluable PK subjects after excluding 3 with",
      "non-quantifiable concentrations, 151 plasma concentrations",
      "collected at up to 5 sparse samples over the first 4 weeks).",
      "Informative priors from a previously developed adult BTDS PopPK",
      "model were applied to all parameters except CL/F, which was",
      "estimated from the pediatric data (Section 3.2, p. 5; Reviewer's",
      "Comments, p. 11). Full baseline demographics are not tabulated in",
      "the FDA review; see Section 2.1 (pp. 3-4), Section 3.2 (pp. 5-7),",
      "Table 3 (p. 10), and Table 4 (p. 11)."
    )
  )

  ini({
    # Structural PK parameters -- FDA NDA 021306 S027 Review, Table 1 (p. 6;
    # sponsor report PRD0101F Table 3 p. 26). Estimated on the log domain
    # (exp(theta_1..6)) using informative priors from a prior adult PopPK
    # model for all parameters except CL/F; all 6 carry NONMEM $COVARIANCE
    # 95% CIs. Apparent CL/F, Vc/F, Vp/F, Q/F are referenced to IBW = 70 kg
    # and total patch buprenorphine content (mg; e.g., 10 mg for 10 mcg/h).
    lcl     <- log(293)     ; label("Apparent clearance CL/F at IBW = 70 kg (L/h)")                    # Table 1 (p. 6): exp(theta_1) = 293 (95% CI 264, 326)
    lvc     <- log(2350)    ; label("Apparent central volume Vc/F at IBW = 70 kg (L)")                 # Table 1 (p. 6): exp(theta_2) = 2350 (95% CI 1950, 2820)
    ld1     <- log(28.2)    ; label("Duration of zero-order transdermal input D1 (h)")                 # Table 1 (p. 6): exp(theta_3) = 28.2 (95% CI 24.0, 33.2)
    lka     <- log(0.00751) ; label("First-order absorption rate constant ka (1/h)")                   # Table 1 (p. 6): exp(theta_4) = 0.00751 (95% CI 0.00672, 0.00840)
    lvp     <- log(5520)    ; label("Apparent peripheral volume Vp/F at IBW = 70 kg (L)")              # Table 1 (p. 6): exp(theta_5) = 5520 (95% CI 4670, 6530)
    lq      <- log(299)     ; label("Apparent inter-compartmental clearance Q/F at IBW = 70 kg (L/h)") # Table 1 (p. 6): exp(theta_6) = 299 (95% CI 203, 440)
    lfdepot <- fixed(log(1)); label("Relative bioavailability anchor F (fraction)")                    # Table 1 footnote (p. 6): F was fixed at 1

    # Fixed allometric exponents on IBW (reference 70 kg) -- Table 1 footnote
    # (p. 6): 'Fixed allometric exponents for all clearance (0.75) and volume
    # (1) terms were included in the model'
    cov_ibw_cl_q  <- fixed(0.75) ; label("Allometric exponent on IBW for CL/F and Q/F (unitless)")       # Section 3.2 (p. 5) and Table 1 footnote (p. 6): 0.75
    cov_ibw_vc_vp <- fixed(1)    ; label("Allometric exponent on IBW for Vc/F and Vp/F (unitless)")      # Section 3.2 (p. 5) and Table 1 footnote (p. 6): 1

    # Inter-individual variability -- Table 1 (p. 6) and Table 2 (p. 7).
    # Correlated 2x2 block on CL/F and Vc/F (implied r = 0.0704 / sqrt(0.0488 * 0.353) = 0.536).
    etalcl + etalvc ~ c(0.0488, 0.0704, 0.353) # Table 1 (p. 6): Omega_1,1=0.0488 (22.4% CV, shrinkage 25.5%), Omega_2,1=0.0704, Omega_2,2=0.353 (65.0% CV, shrinkage 61.8%)

    # Inter-occasion variability -- Table 1 (p. 6) and Table 2 (p. 7).
    # Four weekly patch occasions matching NONMEM eta indices eta_3..6 (F),
    # eta_7..10 (D1), and eta_11..14 (ka); occasions 2-4 share the occasion-1
    # variance (NONMEM $OMEGA BLOCK(1) SAME equivalent).
    etaiov_fdepot_1 ~ 0.0959        # Table 1 (p. 6): IOVvar F Omega_3,3 (eta_3) = 0.0959 (31.7% CV, 95% CI 0.0744, 0.117; shrinkage 56.1%)
    etaiov_fdepot_2 ~ fixed(0.0959) # SAME-equivalent: equal to occasion-1 IOV variance on F
    etaiov_fdepot_3 ~ fixed(0.0959) # SAME-equivalent: equal to occasion-1 IOV variance on F
    etaiov_fdepot_4 ~ fixed(0.0959) # SAME-equivalent: equal to occasion-1 IOV variance on F

    etaiov_d1_1 ~ 0.505             # Table 1 (p. 6): IOVvar D1 Omega_7,7 (eta_7) = 0.505 (81.1% CV, 95% CI 0.315, 0.695; shrinkage 69.3%)
    etaiov_d1_2 ~ fixed(0.505)      # SAME-equivalent: equal to occasion-1 IOV variance on D1
    etaiov_d1_3 ~ fixed(0.505)      # SAME-equivalent: equal to occasion-1 IOV variance on D1
    etaiov_d1_4 ~ fixed(0.505)      # SAME-equivalent: equal to occasion-1 IOV variance on D1

    etaiov_ka_1 ~ 0.260             # Table 1 (p. 6): IOVvar ka Omega_11,11 (eta_11) = 0.260 (54.4% CV, 95% CI 0.200, 0.319; shrinkage 59.6%)
    etaiov_ka_2 ~ fixed(0.260)      # SAME-equivalent: equal to occasion-1 IOV variance on ka
    etaiov_ka_3 ~ fixed(0.260)      # SAME-equivalent: equal to occasion-1 IOV variance on ka
    etaiov_ka_4 ~ fixed(0.260)      # SAME-equivalent: equal to occasion-1 IOV variance on ka

    # Proportional residual error -- Table 1 (p. 6): Res_prop (sigma^2) =
    # 0.0475 (%CV = 22.0, 95% CI 0.0213, 0.0737); SD = sqrt(0.0475) = 0.2179.
    propSd <- sqrt(0.0475) ; label("Proportional residual error SD (fraction)") # Table 1 (p. 6): Sigma_1,1,prop = 0.0475 (22.0% CV, 95% CI 0.0213, 0.0737)
  })

  model({
    # 1. Occasion indicators for 4-week inter-occasion variability on F, D1, ka
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)

    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2 +
      oc3 * etaiov_fdepot_3 + oc4 * etaiov_fdepot_4
    iov_d1 <- oc1 * etaiov_d1_1 + oc2 * etaiov_d1_2 +
      oc3 * etaiov_d1_3 + oc4 * etaiov_d1_4
    iov_ka <- oc1 * etaiov_ka_1 + oc2 * etaiov_ka_2 +
      oc3 * etaiov_ka_3 + oc4 * etaiov_ka_4

    # 2. Individual PK parameters with fixed IBW allometry (reference 70 kg)
    allom_cl <- (IBW / 70)^cov_ibw_cl_q
    allom_v  <- (IBW / 70)^cov_ibw_vc_vp

    cl     <- exp(lcl + etalcl) * allom_cl
    vc     <- exp(lvc + etalvc) * allom_v
    vp     <- exp(lvp) * allom_v
    q      <- exp(lq) * allom_cl
    d1     <- exp(ld1 + iov_d1)
    ka     <- exp(lka + iov_ka)
    fdepot <- exp(lfdepot + iov_fdepot)

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. Two-compartment disposition with sequential zero-order then first-order
    #    transdermal absorption. Dose records into depot must set rate = -2 so
    #    rxode2 applies dur(depot).
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 5. Zero-order input duration and relative bioavailability
    dur(depot) <- d1
    f(depot)   <- fdepot

    # 6. Plasma buprenorphine concentration: central (mg) / vc (L) * 1000 = ng/mL
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
