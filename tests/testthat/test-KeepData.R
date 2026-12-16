library(dsims)
library(testthat)

context("Keeping survey data")

test_that("keep.data returns detections and samplers for every rep", {
  sim <- make.simulation(reps = 3)
  set.seed(211)
  sim.res <- run.simulation(sim, run.parallel = FALSE, counter = FALSE, keep.data = TRUE)
  data <- sim.res@results$data
  expect_equal(length(data), 3)
  for(i in 1:3){
    d <- data[[i]]
    expect_true(all(c("object", "Sample.Label", "Region.Label", "distance",
                      "x", "y", "Effort", "Area") %in% names(d)))
    expect_true(is.numeric(d$Effort))
    # Detections have locations inside the study region
    det <- d[!is.na(d$object), ]
    expect_false(any(is.na(det$x) | is.na(det$y)))
    # One row per detection: the analysis used the same number of
    # detections (all within the truncation distance here)
    n.trunc <- sum(det$distance <= sim@ds.analysis@truncation[[1]])
    expect_equal(n.trunc, sim.res@results$individuals$summary[1, "n", i])
    # Effort per sampler matches the analysed effort
    eff <- tapply(d$Effort, d$Sample.Label, unique)
    expect_equal(sum(eff), sim.res@results$individuals$summary[1, "Effort", i])
    expect_equal(length(eff), sim.res@results$individuals$summary[1, "k", i])
  }
  # Results are unchanged by keeping the data
  set.seed(211)
  sim.plain <- run.simulation(sim, run.parallel = FALSE, counter = FALSE)
  expect_equal(sim.plain@results$individuals$N, sim.res@results$individuals$N)
  expect_null(sim.plain@results$data)
})

test_that("keep.data works in parallel", {
  skip_on_cran()
  sim <- make.simulation(reps = 2)
  set.seed(212)
  sim.ser <- run.simulation(sim, run.parallel = FALSE, counter = FALSE, keep.data = TRUE)
  set.seed(212)
  sim.par <- run.simulation(sim, run.parallel = TRUE, max.cores = 2, counter = FALSE, keep.data = TRUE)
  expect_equal(sim.ser@results$data, sim.par@results$data)
})
