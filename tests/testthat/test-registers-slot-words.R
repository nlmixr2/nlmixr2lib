# The words a composed name is built from: a place is an entry of the
# compartment register, and a process, direction, pathway, binding state or
# sub-place is an entry of the qualifier register. These gates keep the word
# lists and the checker's own spelling table from drifting apart.

.slotWordNames <- function(objName) {
  names(nlmixr2lib:::.registerData(objName)$entries)
}

# Places the checker's spelling table tells an author to write that no register
# holds yet. Each is a gap to close by registering the word or by choosing
# between it and a registered synonym; remove a name when it is closed, never
# add one.
PLACES_NOT_YET_REGISTERED <- c(
  "fat", # 94 papers; `adipose` is registered and no ruling chooses between them
  "lateral_ventricle",
  "left_ventricle",
  "mammary",
  "rest", # `remainder` is used beside it and no ruling chooses between them
  "subarachnoid_space",
  "testis"
)

test_that("every place the spelling table spells out is a registered word", {
  # checkModelConventions() tells an author to write `bone_marrow` for `bm`.
  # Until 17 of those 37 words were registered, the advice named words that no
  # register held.
  spelled <- c(
    unname(nlmixr2lib:::.abbreviatedPlaces),
    nlmixr2lib:::.fullPlaces,
    unname(nlmixr2lib:::.abbreviatedPlaceLetters)
  )
  spelled <- sort(unique(unlist(strsplit(spelled, " or ", fixed = TRUE))))
  registered <- c(.slotWordNames("compartmentRegister"), .slotWordNames("qualifierRegister"))
  expect_identical(setdiff(spelled, registered), sort(PLACES_NOT_YET_REGISTERED))
})

test_that("the pathway adjectives are qualifiers and their organs are places", {
  # `lcl_renal` and `v_kidney` are both right: the pathway is a qualifier, the
  # place is a compartment word. Neither may move to the other register.
  qualifiers <- nlmixr2lib:::.registerData("qualifierRegister")$entries
  pathways <- names(qualifiers)[vapply(qualifiers, function(e) identical(e$type_qualifier, "pathway"), logical(1))]
  expect_identical(sort(pathways), c("biliary", "hepatic", "intrinsic", "nonrenal", "passive", "renal"))
  places <- .slotWordNames("compartmentRegister")
  expect_true(all(c("liver", "kidney", "bile") %in% places))
  expect_identical(intersect(pathways, places), character(0))
})

test_that("the binding states are unbound, bound and total", {
  qualifiers <- nlmixr2lib:::.registerData("qualifierRegister")$entries
  states <- names(qualifiers)[vapply(qualifiers, function(e) identical(e$type_qualifier, "binding-state"), logical(1))]
  expect_identical(sort(states), c("bound", "total", "unbound"))
  # `free` is the retired word: an alias of `unbound`, never a word of its own.
  expect_false("free" %in% names(qualifiers))
  aliases <- vapply(qualifiers$unbound$source_aliases, function(a) a$alias, character(1))
  expect_identical(aliases, "free")
})

test_that("every qualifier word fills exactly one slot", {
  qualifiers <- nlmixr2lib:::.registerData("qualifierRegister")
  slots <- vapply(qualifiers$entries, function(e) e$type_qualifier, character(1))
  expect_setequal(unique(slots), qualifiers$schema$fields$type_qualifier$choices)
  expect_identical(anyDuplicated(names(slots)), 0L)
})
