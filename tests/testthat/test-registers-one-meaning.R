# One name, one meaning.
#
# A name a model writes -- a parameter, a covariate, a compartment -- must mean
# one thing across the library. A SOURCE ALIAS is different and is deliberately
# allowed to be ambiguous: it is the spelling a paper used, and `ACS` is acute
# chest syndrome in a sickle-cell paper and acute coronary syndrome in a cardiac
# one. That tension is permanent and is not what this gate is about.
#
# Each register already refuses two entries with the same name. Nothing refused
# the same name in two DIFFERENT registers, which is how a token came to mean a
# sieving coefficient as a parameter and the subcutaneous route as a stratum
# level. This gate closes that, with the names that already collide listed
# below so the set can only shrink.

.registerNameOwners <- function() {
  regs <- c(
    parameters = "parameterRegister",
    `stratum-levels` = "stratumLevelRegister",
    compartments = "compartmentRegister",
    `metabolite-suffixes` = "metaboliteSuffixRegister",
    qualifiers = "qualifierRegister",
    covariates = "covariateRegister"
  )
  owners <- list()
  for (k in names(regs)) {
    obj <- get0(regs[[k]], envir = asNamespace("nlmixr2lib"))
    if (is.null(obj)) {
      next
    }
    for (nm in names(obj$entries)) {
      owners[[nm]] <- unique(c(owners[[nm]], k))
    }
  }
  owners
}

# A drug or analyte abbreviation that is a bare compartment AND a suffix on
# other compartments names the SAME substance in both places -- `van` is
# vancomycin whether it is a compartment or the suffix of `central_van`. One
# meaning in two grammatical positions is not two meanings.
ONE_MEANING_TWO_ROLES <- c(
  "anc",
  "col",
  "complex",
  "dap",
  "hct",
  "igg",
  "il1b",
  "lzd",
  "mer",
  "mero",
  "plasma",
  # Total target: a state where the model tracks it, a parameter where it is constant.
  "target_total",
  "van"
)

# Names that genuinely carry two meanings today. Each is a defect to correct by
# renaming both sides to disambiguated forms, not a convention to keep. Remove
# a name from this list when it is fixed; never add one.
KNOWN_AMBIGUOUS <- c(
  "hep", # hepatic (parameter mechanism) vs hepcidin (biomarker PD output)
  "sc", # sieving coefficient (parameter) vs subcutaneous (route stratum level)
  "bw", # reference body weight, an input, vs the modelled body-weight PD state
  "capsule", # implanted capsule count (compartment) vs capsule formulation (stratum level)
  "papp_ab", # the same apparent permeability registered as a compartment and a parameter
  "papp_ba",
  # The measured covariate and the modelled PD state of one quantity share a
  # spelling, so a model that needs the baseline AND the state cannot name both.
  "FEV1",
  "PLT",
  "RBC",
  "WBC"
)

test_that("no canonical name is registered in more than one register", {
  owners <- .registerNameOwners()
  skip_if(!length(owners), "register data not available in this namespace")
  collides <- Filter(function(v) length(v) > 1L, owners)
  unexpected <- setdiff(names(collides), c(ONE_MEANING_TWO_ROLES, KNOWN_AMBIGUOUS))
  expect_identical(
    sort(unexpected),
    character(0),
    info = paste(
      "a name that means one thing must be registered once;",
      "these are registered in several registers:",
      paste(
        vapply(
          unexpected,
          function(nm) sprintf("%s (%s)", nm, paste(collides[[nm]], collapse = " + ")),
          character(1)
        ),
        collapse = "; "
      )
    )
  )
  # The lists are an inventory of what is wrong, so an entry that no longer
  # collides has to leave them: a stale exemption hides the next collision.
  expect_identical(
    sort(setdiff(c(ONE_MEANING_TWO_ROLES, KNOWN_AMBIGUOUS), names(collides))),
    character(0),
    info = "listed as colliding but no longer does; delete it from the list"
  )
})
