#### COMPONENT pub: Publish
#### MODULE: Publish a prediction as a STAC catalog
context("pub_stacsdm")

skip_no_stacsdm <- function() {
  skip_if_not_installed("stacsdm4r")
  skip_if_not_installed("terra")
}
has_stacsdm <- requireNamespace("stacsdm4r", quietly = TRUE) &&
  requireNamespace("terra", quietly = TRUE)

# synthetic fixtures ----
set.seed(1)
tiny <- terra::rast(nrows = 12, ncols = 15, xmin = -80, xmax = -65, ymin = 0, ymax = 12,
                    crs = "EPSG:4326", vals = runif(180))
names(tiny) <- "fc.LQ_rm.1"
tiny_rl <- raster::raster(tiny)   # wallace stores predictions as RasterLayer

rmm_fx <- list(
  data = list(
    occurrence = list(taxon = "Bassaricyon alleni", sources = "gbif", presenceSampleSize = 42),
    environment = list(variableNames = c("bio1", "bio12"), yearMin = 1970, yearMax = 2000)),
  model = list(algorithms = "maxnet", algorithm = list(maxent = list(clamping = TRUE)),
               partition = list(partitionRule = "block")),
  prediction = list(Type = "cloglog", notes = "cloglog", binary = list(thresholdRule = "none"))
)
rmm_thr <- rmm_fx
rmm_thr$prediction$binary <- list(thresholdRule = "p10", thresholdSet = 0.31)

sp <- "Bassaricyon_alleni"
build <- function(pred = tiny_rl, rmm = rmm_fx, ...) {
  suppressMessages(pub_stacsdm(pred, sp, rmm, authority = "Jane Doe, AMNH",
                               curModel = "fc.LQ_rm.1", ...))
}
if (has_stacsdm) cat_fx <- build()

# a logger as the app has it (a reactiveVal), for the paths that do not stop
fake_logger <- function() {
  txt <- ""
  function(x) if (missing(x)) txt else txt <<- x
}
# outside a shiny session there is no progress bar and no alert box
local_no_shiny <- function(env = parent.frame()) {
  local_mocked_bindings(withProgress = function(expr, ...) expr, .env = env)
  local_mocked_bindings(shinyalert = function(...) invisible(), .package = "shinyalert",
                        .env = env)
}
# run code with the token of the environment set, or in another working directory
with_token <- function(value, code) {
  old <- Sys.getenv("STACSDM_TOKEN", unset = NA)
  on.exit(if (is.na(old)) Sys.unsetenv("STACSDM_TOKEN") else Sys.setenv(STACSDM_TOKEN = old))
  Sys.setenv(STACSDM_TOKEN = value)
  code
}
in_dir <- function(dir, code) {
  dir.create(dir)
  owd <- setwd(dir)
  on.exit(setwd(owd))
  code
}
# the fitted model of the diagnostics test, kept for the session-code test
session_code <- NULL
# what sdm_publish() returns for the hosted target
hosted_result <- function(id = cat_fx$id) {
  structure(list(
    target = "hosted", kind = "hosted", dry_run = FALSE, user = "amnh",
    items = data.frame(collection = "wallace", id = id, bytes = 2048,
                       href = "https://stac.example.org/i.json", stringsAsFactors = FALSE),
    responses = stats::setNames(list(list(
      item_id = id, review_status = "draft", used_bytes = 4096,
      links = list(item = "https://stac.example.org/i.json",
                   collection = "https://stac.example.org/c.json",
                   atlas = "https://atlas.example.org/x",
                   assets = list(data = "https://files.example.org/x.tif")))), id),
    quota = list(message = "4.0 kB used of 10.0 MB.")), class = "sdm_published")
}

# the suggested package ----
test_that("a missing stacsdm4r is reported with the line that installs it", {
  expect_error(wallace:::pub_stacsdm_installed(pkg = "notInstalledPkg"),
               "remotes::install_github\\(\"oceanmetrics/notInstalledPkg\"\\)")
  skip_no_stacsdm()
  expect_true(wallace:::pub_stacsdm_installed())
})

# sdm: block from the rmm ----
test_that("the Item carries the sdm fields mapped from the rmm", {
  skip_no_stacsdm()
  item <- cat_fx$item
  p <- item$properties
  expect_equal(item$type, "Feature")
  expect_true(stacsdm4r::sdm_extension() %in% unlist(item$stac_extensions))
  expect_equal(p[["sdm:response_type"]], "suitability")
  expect_equal(p[["sdm:method"]], "maxent")
  expect_equal(p[["sdm:source_authority"]], "Jane Doe, AMNH")
  expect_equal(p[["sdm:temporal_interval"]], "static")
  expect_equal(p[["sdm:taxon"]]$scientific_name, "Bassaricyon alleni")
  expect_equal(unlist(p[["sdm:predictors"]]), c("bio1", "bio12"))
  expect_match(p[["sdm:method_detail"]], "algorithm maxnet; clamping TRUE; partition block")
  expect_equal(p[["sdm:value_unit"]], "unitless")
  expect_equal(as.numeric(p[["sdm:value_range"]]), c(0, 1))
  expect_equal(as.character(p[["sdm:env_datetime"]]),
               c("1970-01-01T00:00:00Z", "2000-12-31T23:59:59Z"))
  expect_equal(p$title, "Bassaricyon alleni: maxnet, fc.LQ_rm.1, cloglog")
  expect_equal(p[["sci:doi"]], "10.1111/ecog.06547")
  expect_equal(p[["processing:software"]]$wallace, as.character(packageVersion("wallace")))
  # review state is the hosted API's to report: no wallace: fields are written
  expect_false(any(grepl("^wallace:", names(p))))
})

test_that("the Item id is deterministic and sensitive to model and threshold", {
  skip_no_stacsdm()
  expect_equal(cat_fx$id, "wallace-bassaricyon_alleni-maxnet-fc.lq_rm.1-cloglog")
  expect_identical(build(pred = tiny)$id, cat_fx$id)
  other <- suppressMessages(pub_stacsdm(tiny, sp, rmm_fx, "Jane Doe", curModel = "fc.L_rm.1"))
  expect_false(identical(other$id, cat_fx$id))
  expect_equal(cat_fx$threshold, "none")
  expect_equal(unname(cat_fx$years), c(1970, 2000))
})

test_that("a thresholded prediction becomes a range Item with the threshold in its id", {
  skip_no_stacsdm()
  thr <- build(pred = tiny_rl > 0.31, rmm = rmm_thr)
  p <- thr$item$properties
  expect_equal(p[["sdm:response_type"]], "range")
  expect_match(thr$id, "-thr-p10$")
  expect_match(p[["sdm:method_detail"]], "threshold p10 0.31")
  expect_equal(as.numeric(p[["sdm:value_range"]]), c(0, 1))
  expect_equal(thr$threshold, "p10")
})

test_that("a raw prediction has no value range and BIOCLIM is an envelope named once", {
  skip_no_stacsdm()
  # the range is stacsdm4r's to set, for the scales bounded by definition; the
  # unit is Wallace's: every prediction is an index without one
  raw <- rmm_fx
  raw$prediction$notes <- "raw"
  p <- build(rmm = raw)$item$properties
  expect_null(p[["sdm:value_range"]])
  expect_equal(p[["sdm:value_unit"]], "unitless")
  bc <- suppressMessages(pub_stacsdm(
    tiny, "Sp_x", list(model = list(algorithms = "BIOCLIM"), prediction = list(notes = "BIOCLIM")),
    authority = "u", curModel = "bioclim", odmap = FALSE))
  expect_equal(bc$item$properties[["sdm:method"]], "env_envelope")
  expect_equal(bc$id, "wallace-sp_x-bioclim")
  expect_null(bc$item$properties[["sdm:value_range"]])
  expect_null(bc$years)
})

test_that("a transfer is described by its own threshold and years", {
  skip_no_stacsdm()
  xf <- rmm_thr
  xf$prediction$transfer$environment1 <- list(thresholdRule = "mtp", thresholdSet = 0.2)
  xf$data$transfer$environment1 <- list(yearMin = 2061, yearMax = 2080)
  out <- build(pred = tiny_rl > 0.2, rmm = xf, xfer = TRUE)
  expect_match(out$id, "-thr-mtp-xfer$")
  expect_match(out$item$properties$title, "mtp threshold, transferred$")
  expect_match(out$item$properties[["sdm:env_datetime"]][[1]], "^2061")
  expect_equal(out$threshold, "mtp")
  # the same rmm without the transfer flag describes the visualized prediction
  expect_match(build(pred = tiny_rl > 0.31, rmm = xf)$id, "-thr-p10$")
  # a transfer without a threshold is a suitability surface again
  xf$prediction$transfer$environment1 <- list(thresholdRule = "none")
  expect_equal(build(rmm = xf, xfer = TRUE)$item$properties[["sdm:response_type"]], "suitability")
})

test_that("a paleo period is left out of the Item with a message, not silently", {
  skip_no_stacsdm()
  # ecoClimate's last glacial maximum: the specification has no date for it
  expect_error(stacsdm4r::sdm_from_rmm(
    list(data = list(environment = list(yearMin = -21000, yearMax = -21000))), "x"),
    class = "sdm_no_representation")
  xf <- rmm_fx
  xf$data$transfer$environment1 <- list(yearMin = -21000, yearMax = -21000)
  msgs <- testthat::capture_messages(
    paleo <- pub_stacsdm(tiny, sp, xf, "Jane Doe", curModel = "fc.LQ_rm.1", xfer = TRUE))
  expect_match(paste(msgs, collapse = ""),
               "years of the environmental layers \\(-21000 to -21000\\) are not written")
  expect_match(paste(msgs, collapse = ""), "cannot carry a period before the year 1")
  expect_null(paleo$item$properties[["sdm:env_datetime"]])
  expect_true(stacsdm4r::sdm_validate(paleo$dir, level = "conformant", rashid = "never")$ok)
  # the years are kept for the session code, which says the same when it runs
  expect_equal(unname(paleo$years), c(-21000, -21000))
  # years the specification can write give no such message
  expect_false(any(grepl("not written", testthat::capture_messages(
    pub_stacsdm(tiny, sp, rmm_fx, "Jane Doe", curModel = "fc.LQ_rm.1")))))
})

test_that("an author or organisation is required", {
  skip_no_stacsdm()
  expect_error(pub_stacsdm(tiny, sp, rmm_fx, authority = " "), "author or organisation")
  expect_error(pub_stacsdm(tiny, sp, rmm_fx, authority = NULL), "author or organisation")
})

# files and catalog ----
test_that("the catalog holds a COG, the reports and a valid Item and Collection", {
  skip_no_stacsdm()
  files <- list.files(cat_fx$dir, recursive = TRUE)
  expect_true(all(c("catalog.json", "wallace/collection.json",
                    paste0("wallace/items/", cat_fx$id, c(".json", ".tif", "_odmap.csv"))) %in% files))
  tif <- file.path(cat_fx$dir, "wallace", "items", paste0(cat_fx$id, ".tif"))
  expect_true(stacsdm4r::sdm_is_cog(tif))
  back <- terra::rast(tif)
  expect_equal(dim(back)[1:2], c(12, 15))
  expect_equal(terra::values(back)[, 1], terra::values(tiny)[, 1], tolerance = 1e-6)
  v <- stacsdm4r::sdm_validate(cat_fx$dir, level = "conformant", rashid = "never")
  expect_true(v$ok)
  expect_equal(v$level, "conformant")
  item <- stacsdm4r::sdm_read(file.path(cat_fx$dir, "wallace", "items", paste0(cat_fx$id, ".json")))
  expect_equal(item$assets$data$type, "image/tiff; application=geotiff; profile=cloud-optimized")
  expect_equal(item$assets$data[["file:size"]], file.size(tif))
  expect_equal(unlist(item$assets$data[["proj:shape"]]), c(12, 15))
  expect_equal(unlist(item$bbox), c(-80, 0, -65, 12))
  expect_equal(item$assets$odmap[["sdm:report_standard"]], "odmap")
  expect_equal(unlist(item$assets$odmap$roles), "report")
  expect_equal(item$collection, "wallace")
  # the ODMAP draft is filled from the Item
  odmap <- read.csv(file.path(cat_fx$dir, "wallace", "items", paste0(cat_fx$id, "_odmap.csv")))
  expect_true(any(grepl("Bassaricyon alleni", odmap$Value)))
  expect_false("odmap" %in% names(build(odmap = FALSE)$item$assets))
})

test_that("the Collection links the Item, spans its extent and has a slug for an id", {
  skip_no_stacsdm()
  out <- build(collection = "Procyonidae 2026")
  expect_equal(out$collection, "procyonidae_2026")
  coll <- stacsdm4r::sdm_read(file.path(out$dir, "procyonidae_2026", "collection.json"))
  expect_equal(coll$type, "Collection")
  expect_equal(unlist(coll$extent$spatial$bbox[[1]]), c(-80, 0, -65, 12))
  links <- Filter(function(l) l$rel == "item", coll$links)
  expect_length(links, 1)
  expect_equal(links[[1]]$href, paste0("./items/", out$id, ".json"))
  expect_equal(coll$summaries[["sdm:taxon"]][[1]]$scientific_name, "Bassaricyon alleni")
})

test_that("a full RMMS object is attached as a report", {
  skip_no_stacsdm()
  skip_if_not_installed("rangeModelMetadata")
  rmm <- rangeModelMetadata::rmmTemplate()
  rmm$data$occurrence$taxon <- "Bassaricyon alleni"
  rmm$model$algorithms <- "maxnet"
  rmm$prediction$notes <- "cloglog"
  rmm$prediction$binary$thresholdRule <- "none"
  out <- build(rmm = rmm)
  expect_equal(out$item$assets$rmm[["sdm:report_standard"]], "rmms")
  expect_true(file.exists(file.path(out$dir, "wallace", "items", paste0(out$id, "_rmm.csv"))))
  # a plain list (the session code) has no RMMS record to attach
  expect_false("rmm" %in% names(cat_fx$item$assets))
})

# evaluation and diagnostics from the fitted model ----
test_that("metrics and a diagnostics bundle come from the selected model", {
  skip_no_stacsdm()
  skip_if_not_installed("maxnet")
  envs <- envs_userEnvs(
    rasPath = list.files(system.file("extdata/wc", package = "wallace"),
                         pattern = ".tif$", full.names = TRUE),
    rasName = list.files(system.file("extdata/wc", package = "wallace"),
                         pattern = ".tif$", full.names = FALSE))
  occs <- read.csv(system.file("extdata/Bassaricyon_alleni.csv", package = "wallace"))
  bg <- read.csv(system.file("extdata/Bassaricyon_alleni_bgPoints.csv", package = "wallace"))
  partblock <- part_partitionOccs(occs, bg, method = "block")
  m <- model_maxent(occs, bg, user.grp = partblock, bgMsk = terra::rast(envs),
                    rms = c(1, 1), rmsStep = 1, fcs = c("L", "LQ"), clampSel = TRUE,
                    algMaxent = "maxnet", parallel = FALSE)
  rmm <- rmm_fx
  rmm$data$environment$variableNames <- names(envs)
  pred <- raster::raster(m@predictions[["fc.LQ_rm.1"]])
  out <- suppressMessages(pub_stacsdm(pred, sp, rmm, "Jane Doe", evalOut = m,
                                      curModel = "fc.LQ_rm.1"))
  metrics <- out$item$properties[["sdm:evaluation"]]$metrics
  row <- m@results[m@results$tune.args == "fc.LQ_rm.1", ]
  auc <- Filter(function(x) x$name == "auc", metrics)
  expect_equal(vapply(auc, function(x) x$partition, ""), c("train", "cv"))
  expect_equal(vapply(auc, function(x) x$value, 0), c(row$auc.train, row$auc.val.avg))
  expect_equal(out$item$assets$diagnostics[["sdm:diagnostic"]], "bundle")
  bundle <- stacsdm4r::sdm_read(file.path(out$dir, "wallace", "items", "diagnostics.json"))
  expect_setequal(vapply(bundle$response_curves, function(x) x$predictor, ""), names(envs))
  # the session code reproduces the publication (see the module's Rmd)
  session_code <<- list(pred = pred, model = m, envs = envs, id = out$id)
  # a BIOCLIM evaluation has no tune.args: the model is still found by its name
  bc <- model_bioclim(occs, bg, partblock, terra::rast(envs))
  expect_null(bc@results$tune.args)
  rmm$model$algorithms <- rmm$prediction$notes <- "BIOCLIM"
  out <- suppressMessages(pub_stacsdm(raster::raster(bc@predictions[[1]]), sp, rmm, "Jane Doe",
                                      evalOut = bc, curModel = "bioclim"))
  expect_equal(out$item$properties[["sdm:evaluation"]]$metrics[[1]]$value, bc@results$auc.train)
  expect_true("diagnostics" %in% names(out$item$assets))
  # a model in the evaluation that is not there: published, and the log says what is missing
  msgs <- testthat::capture_messages(
    out <- pub_stacsdm(pred, sp, rmm_fx, "Jane Doe", evalOut = m, curModel = "fc.H_rm.9"))
  expect_match(paste(msgs, collapse = ""),
               "Published without evaluation metrics and diagnostics: no such model")
  expect_null(out$item$properties[["sdm:evaluation"]])
  expect_false("diagnostics" %in% names(out$item$assets))
  # maxent.jar: the response curves are computed by stacsdm4r from the model's lambdas
  skip_if_not_installed("rJava")
  skip_if_not(file.exists(file.path(system.file("java", package = "dismo"), "maxent.jar")),
              "no maxent.jar")
  mj <- model_maxent(occs, bg, user.grp = partblock, bgMsk = terra::rast(envs),
                     rms = c(1, 1), rmsStep = 1, fcs = "LQ", clampSel = TRUE,
                     algMaxent = "maxent.jar", parallel = FALSE)
  expect_true(inherits(mj@models[[1]], c("MaxEnt", "MaxEnt_model")))
  rmm <- rmm_fx
  rmm$model$algorithms <- "maxent.jar"
  rmm$data$environment$variableNames <- names(envs)
  out <- suppressMessages(pub_stacsdm(raster::raster(mj@predictions[[1]]), sp, rmm, "Jane Doe",
                                      evalOut = mj, curModel = "fc.LQ_rm.1"))
  expect_equal(out$item$properties[["sdm:method"]], "maxent")
  expect_equal(out$item$properties[["sdm:evaluation"]]$metrics[[1]]$value, mj@results$auc.train)
  bundle <- stacsdm4r::sdm_read(file.path(out$dir, "wallace", "items", "diagnostics.json"))
  expect_setequal(vapply(bundle$response_curves, function(x) x$predictor, ""), names(envs))
  expect_gt(length(bundle$variable_importance), 0)
})

# publish: three targets, stacsdm4r mocked where it would use the network ----
test_that("a folder is published without an account and can be zipped", {
  skip_no_stacsdm()
  dest <- tempfile("www_")
  res <- suppressMessages(pub_stacsdm_publish(cat_fx, target = dest,
                                              baseUrl = "https://example.org/stac"))
  expect_true(res$ok)
  expect_equal(res$kind, "static")
  expect_equal(res$id, cat_fx$id)
  expect_equal(res$links$item,
               paste0("https://example.org/stac/wallace/items/", cat_fx$id, ".json"))
  expect_true(file.exists(file.path(dest, "catalog.json")))
  item <- stacsdm4r::sdm_read(file.path(dest, "wallace", "items", paste0(cat_fx$id, ".json")))
  expect_equal(item$assets$data$href,
               paste0("https://example.org/stac/wallace/items/", cat_fx$id, ".tif"))
  # the path of a catalog works as well as the list, and a blank address is no address
  res2 <- suppressMessages(pub_stacsdm_publish(cat_fx$dir, target = tempfile("www_"), baseUrl = " "))
  expect_equal(res2$links$item, paste0("wallace/items/", cat_fx$id, ".json"))
  zipfile <- tempfile(fileext = ".zip")
  zip::zipr(zipfile, list.files(dest, full.names = TRUE))
  expect_true("catalog.json" %in% zip::zip_list(zipfile)$filename)
})

test_that("hosted: the token goes to sdm_publish() only and the links come back", {
  skip_no_stacsdm()
  seen <- list()
  local_mocked_bindings(.package = "stacsdm4r", sdm_publish = function(dir, target, ...) {
    seen[[length(seen) + 1]] <<- list(dir = dir, target = target, ...)
    hosted_result()
  })
  msgs <- testthat::capture_messages(
    res <- pub_stacsdm_publish(cat_fx, "hosted", token = " secret-token ", review = TRUE))
  expect_equal(seen[[1]]$target, "hosted")
  expect_equal(seen[[1]]$dir, cat_fx$dir)
  expect_equal(seen[[1]]$token, "secret-token")
  expect_true(seen[[1]]$review)
  expect_null(seen[[1]]$base_url)
  expect_true(res$ok)
  expect_equal(res$kind, "hosted")
  expect_equal(res$user, "amnh")
  expect_equal(res$links, list(file = "https://files.example.org/x.tif",
                               item = "https://stac.example.org/i.json",
                               collection = "https://stac.example.org/c.json",
                               atlas = "https://atlas.example.org/x"))
  expect_equal(res$review, "submitted")
  expect_equal(res$quota, "4.0 kB used of 10.0 MB.")
  # neither the result nor the log holds the token
  expect_false(any(grepl("secret-token", c(msgs, capture.output(dput(res))))))
  # without a token none is passed on: stacsdm4r then reads STACSDM_TOKEN itself
  res <- suppressMessages(pub_stacsdm_publish(cat_fx, "hosted", token = ""))
  expect_null(seen[[2]]$token)
  expect_equal(res$review, "draft")
  # the review status is the one the hosted API answers the submission with
  local_mocked_bindings(.package = "stacsdm4r", sdm_publish = function(...) {
    out <- hosted_result()
    out$review <- stats::setNames(list(list(status = "submitted", review_status = "pending")),
                                  cat_fx$id)
    out
  })
  res <- suppressMessages(pub_stacsdm_publish(cat_fx, "hosted", review = TRUE))
  expect_equal(res$review, "pending")
})

test_that("a STAC API gets the address of the files and a token only when one is typed", {
  skip_no_stacsdm()
  seen <- NULL
  local_mocked_bindings(.package = "stacsdm4r", sdm_publish = function(dir, target, ...) {
    seen <<- list(target = target, ...)
    structure(list(target = target, kind = "api", dry_run = FALSE, items = data.frame(
      collection = "wallace", id = cat_fx$id, bytes = 2048, stringsAsFactors = FALSE,
      href = paste0(target, "/collections/wallace/items/", cat_fx$id))), class = "sdm_published")
  })
  res <- with_token("envtok", suppressMessages(pub_stacsdm_publish(
    cat_fx, "https://stac.example.org/api", baseUrl = "https://example.org/stac", token = "")))
  expect_equal(seen$target, "https://stac.example.org/api")
  expect_equal(seen$base_url, "https://example.org/stac")
  # the token of the hosted API in the environment is not sent to another server
  expect_null(seen$token)
  expect_equal(res$kind, "api")
  expect_equal(res$links$item,
               paste0("https://stac.example.org/api/collections/wallace/items/", cat_fx$id))
  expect_null(res$links$atlas)
})

test_that("a failure stops a script, and in the app reports quota and the upgrade link", {
  skip_no_stacsdm()
  local_mocked_bindings(.package = "stacsdm4r",
    sdm_publish = function(...) rlang::abort(
      "Upload of 12.0 MB exceeds the quota (0 B used of 10.0 MB; over by 2.0 MB).",
      class = c("sdm_quota_exceeded", "sdm_api_error"),
      upgrade_url = "https://example.org/upgrade"),
    # the link comes with the condition: the plans are not asked for
    sdm_plans = function(...) stop("sdm_plans() was called"))
  expect_error(suppressMessages(pub_stacsdm_publish(cat_fx, "hosted", token = "secret-token")),
               "Nothing was published: Upload of 12.0 MB exceeds the quota")
  local_no_shiny()
  logger <- fake_logger()
  res <- pub_stacsdm_publish(cat_fx, "hosted", token = "secret-token", logger = logger)
  expect_false(res$ok)
  expect_true(res$overQuota)
  expect_equal(res$upgradeUrl, "https://example.org/upgrade")
  expect_match(logger(), "exceeds the quota")
  expect_false(grepl("secret-token", logger()))
  # the server's own refusal carries the link; another error is not a quota error
  local_mocked_bindings(.package = "stacsdm4r", sdm_publish = function(...) rlang::abort(
    "Upload: HTTP 402 (quota_exceeded)", class = c("sdm_api_quota_exceeded", "sdm_api_error"),
    response = list(upgrade_url = "https://example.org/from-server")))
  expect_equal(pub_stacsdm_publish(cat_fx, "hosted", logger = logger)$upgradeUrl,
               "https://example.org/from-server")
  local_mocked_bindings(.package = "stacsdm4r", sdm_publish = function(...) rlang::abort(
    "Token check: HTTP 401 (invalid_token)", class = c("sdm_api_invalid_token", "sdm_api_error")))
  res <- pub_stacsdm_publish(cat_fx, "hosted", logger = logger)
  expect_false(res$overQuota)
  expect_null(res$upgradeUrl)
  expect_match(logger(), "HTTP 401 \\(invalid_token\\)")
  # an account that stays busy after stacsdm4r's tries: what to do, not the HTTP status
  local_mocked_bindings(.package = "stacsdm4r", sdm_publish = function(...) rlang::abort(
    "Upload: HTTP 409 (publish_in_progress)",
    class = c("sdm_api_publish_in_progress", "sdm_api_error")))
  logger <- fake_logger()
  res <- pub_stacsdm_publish(cat_fx, "hosted", logger = logger)
  expect_false(res$ok)
  expect_false(res$overQuota)
  expect_match(logger(), "another upload or removal of this account is still running")
  expect_match(logger(), "Wait a minute and publish again")
  expect_false(grepl("409", logger()))
})

test_that("a catalog the validator does not pass is not handed on", {
  skip_no_stacsdm()
  # ok is TRUE, FALSE or NA (not applicable): only TRUE passes
  real <- stacsdm4r::sdm_validate
  for (verdict in list(FALSE, NA)) {
    # the check of the written catalog; stacsdm4r's own checks on the way stay real
    local_mocked_bindings(.package = "stacsdm4r", sdm_validate = function(x, level = "valid", ...) {
      if (!identical(level, "conformant")) return(real(x, level, ...))
      list(ok = verdict, applicable = !is.na(verdict), advice = data.frame(),
           errors = data.frame(pointer = "/assets/data", message = "is not cloud-optimized"))
    })
    expect_error(suppressMessages(pub_stacsdm(tiny, sp, rmm_fx, "Jane Doe")),
                 "could not be built: /assets/data is not cloud-optimized")
  }
})

# the shiny module ----
module_file <- system.file("shiny", "modules", "pub_stacsdm.R", package = "wallace")
source(module_file, local = TRUE)

# the R code of the session-code snippet, expanded as server.R expands it
session_rmd <- function(species, spAbr = "Ba") {
  rmd <- do.call(knitr::knit_expand, c(
    list(file = sub("\\.R$", ".Rmd", module_file), spName = spName(sp), sp = sp, spAbr = spAbr),
    pub_stacsdm_module_rmd(species)))
  lines <- strsplit(rmd, "\n")[[1]]
  fence <- grep("^```", lines)
  list(text = rmd, code = lines[(fence[3] + 1):(fence[4] - 1)],
       knit = grepl("echo = TRUE", lines[fence[3]]))
}
# the part of server.R's `common` that the module uses, for one species with a
# visualized prediction
fake_common <- function() {
  spp <- shiny::reactiveValues()
  spp[[sp]] <- list(rmm = rmm_fx, rmd = list(vis_curModel = "fc.LQ_rm.1"),
                    visualization = list(mapPred = tiny_rl))
  list(
    logger = shiny::reactiveVal(""), spp = spp, curSp = shiny::reactive(sp),
    evalOut = shiny::reactive(NULL), rmm = shiny::reactive(spp[[sp]]$rmm),
    mapPred = shiny::reactive(spp[[sp]]$visualization$mapPred),
    mapXfer = shiny::reactive(spp[[sp]]$transfer$mapXfer),
    update_component = function(tab) invisible())
}
# the module as server.R calls it (callModule), in the form testServer() takes
module_fx <- function(id, common) {
  shiny::moduleServer(id, function(input, output, session) {
    pub_stacsdm_module_server(input, output, session, common)
  })
}
# what the module leaves in spp after publishing
published_species <- function(target = "hosted", ...) {
  rmd <- list(source = "vis", authority = "Jane \"JD\" Doe", collection = "wallace",
              odmap = TRUE, model = "fc.LQ_rm.1", threshold = "none",
              years = c(yearMin = 1970, yearMax = 2000), target = target,
              apiUrl = "", baseUrl = "", apiAuth = FALSE, review = FALSE)
  list(rmm = rmm_fx, rmd = list(pub_stacsdm = utils::modifyList(rmd, list(...))))
}

test_that("the session code publishes with stacsdm4r and reads the token from the environment", {
  hosted <- session_rmd(published_species("hosted", review = TRUE))
  expect_true(hosted$knit)
  expect_silent(parse(text = hosted$code))
  code <- paste(hosted$code, collapse = "\n")
  expect_match(code, "pub_stacsdm(", fixed = TRUE)
  expect_match(code, "stacsdm4r::sdm_validate(pubCatalog_Ba$dir)", fixed = TRUE)
  expect_match(code, paste0('stacsdm4r::sdm_publish(pubCatalog_Ba$dir, "hosted", ',
                            'token = Sys.getenv("STACSDM_TOKEN"), review = TRUE)'), fixed = TRUE)
  expect_match(code, 'authority = "Jane \\"JD\\" Doe"', fixed = TRUE)
  expect_match(code, "yearMin = 1970, yearMax = 2000", fixed = TRUE)
  expect_match(code, "pubPred_Ba <- predSel_Ba", fixed = TRUE)
  # a STAC API: the address of the files, and a token only when one was used
  api <- published_species("api", apiUrl = "https://stac.example.org/api",
                           baseUrl = "https://example.org/stac")
  expect_match(paste(session_rmd(api)$code, collapse = "\n"), fixed = TRUE, paste0(
    'sdm_publish(pubCatalog_Ba$dir, "https://stac.example.org/api", ',
    'base_url = "https://example.org/stac")'))
  api$rmd$pub_stacsdm$apiAuth <- TRUE
  expect_match(paste(session_rmd(api)$code, collapse = "\n"), fixed = TRUE,
               'base_url = "https://example.org/stac", token = Sys.getenv("STACSDM_TOKEN"))')
  # a folder needs no token; a transfer names the object of the transfer module
  xf <- published_species("folder", source = "xfer", threshold = "p10")
  xf$rmm$code$wallace$transfer_time <- TRUE
  code <- paste(session_rmd(xf)$code, collapse = "\n")
  expect_match(code, 'sdm_publish(pubCatalog_Ba$dir, "wallace_stac")', fixed = TRUE)
  expect_match(code, "pubPred_Ba <- xfer_time_Ba", fixed = TRUE)
  expect_match(code, "xfer = TRUE", fixed = TRUE)
  expect_match(code, 'thresholdRule = "p10"', fixed = TRUE)
  expect_false(grepl("STACSDM_TOKEN", code))
  # a species that was not published adds nothing to the session code
  none <- session_rmd(list(rmm = rmm_fx, rmd = list()))
  expect_false(none$knit)
  expect_silent(parse(text = none$code))
})

test_that("the session code runs and reproduces the published Item", {
  skip_no_stacsdm()
  skip_if(is.null(session_code), "no fitted model")
  env <- new.env()
  env$predSel_Ba <- session_code$pred
  env$model_Ba <- session_code$model
  env$bgMask_Ba <- session_code$envs
  code <- session_rmd(published_species("folder"))$code
  in_dir(tempfile("session_"), {
    suppressMessages(eval(parse(text = code), env))
    expect_equal(env$pub_Ba$items$id, session_code$id)
    expect_true(file.exists(file.path("wallace_stac", "wallace", "items",
                                      paste0(session_code$id, ".tif"))))
    expect_true(stacsdm4r::sdm_validate("wallace_stac", level = "conformant", rashid = "never")$ok)
  })
})

test_that("a token typed in the module reaches no saved or generated artefact", {
  skip_no_stacsdm()
  secret <- "sdm_SECRET_typed_in_the_module"
  calls <- list()
  local_mocked_bindings(.package = "stacsdm4r",
    sdm_me = function(token = NULL, ...) {
      calls$me <<- token
      list(user = "amnh", tier = "free", quota_bytes = 10 * 1024^2, used_bytes = 1024^2)
    },
    sdm_publish = function(dir, target, ...) {
      calls$publish <<- list(target = target, ...)
      hosted_result(basename(sub("\\.tif$", "", list.files(dir, "\\.tif$", recursive = TRUE))))
    },
    sdm_submit_review = function(user, collection, item, ..., token = NULL) {
      calls$review <<- list(user = user, collection = collection, item = item, token = token)
      list(status = "submitted", review_status = "pending")
    })
  local_mocked_bindings(shinyalert = function(...) invisible(), .package = "shinyalert")
  common <- fake_common()
  spp <- common$spp
  logger <- common$logger
  shiny::testServer(module_fx, args = list(common = common), {
    session$setInputs(source = "vis", authority = "Jane Doe", collection = "wallace_models",
                      odmap = TRUE, target = "hosted", apiUrl = "", apiToken = "",
                      baseUrl = "", token = secret)
    session$setInputs(goCheck = 1)
    expect_equal(calls$me, secret)
    expect_match(as.character(output$accountUI$html), "amnh \\(free plan\\): 1.0 MB used, of 10.0 MB")
    session$setInputs(goPublish = 1)
    expect_equal(calls$publish$target, "hosted")
    expect_equal(calls$publish$token, secret)
    pub <- spp[[sp]]$pub$stacsdm
    expect_equal(pub$links$atlas, "https://atlas.example.org/x")
    expect_equal(pub$review, "draft")
    expect_match(as.character(output$links$html), "https://files.example.org/x.tif", fixed = TRUE)
    expect_match(as.character(output$afterUI$html), "Submit for review", fixed = TRUE)
    session$setInputs(goReview = 1)
    expect_equal(calls$review[c("user", "collection", "token")],
                 list(user = "amnh", collection = "wallace", token = secret))
    expect_equal(spp[[sp]]$pub$stacsdm$review, "pending")
    # the saved session: spp and what the module adds to it
    saved <- list(spp = shiny::reactiveValuesToList(spp), module = session$getReturned()$save())
    saved$spp[[sp]]$visualization <- NULL
    expect_false(any(grepl(secret, capture.output(dput(saved)), fixed = TRUE)))
    expect_false("token" %in% names(saved$module))
    expect_false(grepl(secret, logger(), fixed = TRUE))
    # the session code
    rmd <- session_rmd(saved$spp[[sp]])
    expect_true(rmd$knit)
    expect_false(grepl(secret, rmd$text, fixed = TRUE))
    expect_match(rmd$text, '"hosted", token = Sys.getenv("STACSDM_TOKEN"), review = TRUE', fixed = TRUE)
  })
})

test_that("the module links to an upgrade when the quota is used up, and needs a prediction", {
  skip_no_stacsdm()
  local_mocked_bindings(.package = "stacsdm4r",
    sdm_publish = function(...) rlang::abort("Upload of 12.0 MB exceeds the quota.",
                                             class = c("sdm_quota_exceeded", "sdm_api_error"),
                                             upgrade_url = "https://example.org/upgrade"))
  local_mocked_bindings(shinyalert = function(...) invisible(), .package = "shinyalert")
  common <- fake_common()
  spp <- common$spp
  logger <- common$logger
  shiny::testServer(module_fx, args = list(common = common), {
    session$setInputs(source = "xfer", authority = "Jane Doe", collection = "wallace_models",
                      odmap = FALSE, target = "hosted", apiUrl = "", apiToken = "",
                      baseUrl = "", token = "t")
    session$setInputs(goPublish = 1)
    expect_match(logger(), "No prediction to publish")
    expect_null(spp[[sp]]$pub)
    session$setInputs(source = "vis", goPublish = 2)
    expect_match(logger(), "exceeds the quota")
    expect_null(spp[[sp]]$pub)
    expect_match(as.character(output$accountUI$html), 'href="https://example.org/upgrade"', fixed = TRUE)
    session$setInputs(target = "api", goPublish = 3)
    expect_match(logger(), "Enter the address of the STAC API")
  })
})

test_that("the account panel shows the plan, an upgrade link when full, and no quota when unknown", {
  skip_no_stacsdm()
  me <- list(user = "amnh", tier = "free", quota_bytes = 10 * 1024^2, used_bytes = 10 * 1024^2,
             upgrade_url = "https://example.org/plans")
  local_mocked_bindings(.package = "stacsdm4r", sdm_me = function(...) me)
  local_mocked_bindings(shinyalert = function(...) invisible(), .package = "shinyalert")
  shiny::testServer(module_fx, args = list(common = fake_common()), {
    session$setInputs(target = "hosted", token = "t", goCheck = 1)
    html <- as.character(output$accountUI$html)
    expect_match(html, "amnh (free plan): 10.0 MB used, of 10.0 MB", fixed = TRUE)
    expect_match(html, 'href="https://example.org/plans"', fixed = TRUE)
    # an account without a quota, and one whose quota the API does not state
    me <<- list(user = "amnh", tier = "partner", unlimited = TRUE, used_bytes = 5 * 1024^2)
    session$setInputs(goCheck = 2)
    html <- as.character(output$accountUI$html)
    expect_match(html, "amnh (partner plan): 5.0 MB used, no quota", fixed = TRUE)
    expect_false(grepl("Upgrade", html))
    me <<- list(user = "amnh", tier = "free", used_bytes = 1024^2, upgrade_url = "https://x.org")
    session$setInputs(goCheck = 3)
    expect_false(grepl("Upgrade", as.character(output$accountUI$html)))
  })
})

test_that("the module saves a catalog folder as a zip without an account", {
  skip_no_stacsdm()
  local_mocked_bindings(shinyalert = function(...) invisible(), .package = "shinyalert")
  common <- fake_common()
  spp <- common$spp
  shiny::testServer(module_fx, args = list(common = common), {
    session$setInputs(source = "vis", authority = "Jane Doe", collection = "wallace_models",
                      odmap = TRUE, target = "folder", apiUrl = "", apiToken = "",
                      baseUrl = "", token = "", goPublish = 1)
    pub <- spp[[sp]]$pub$stacsdm
    expect_equal(pub$kind, "static")
    expect_match(as.character(output$afterUI$html), "Download catalog (zip)", fixed = TRUE)
    files <- zip::zip_list(output$dlCatalog)$filename
    expect_true(all(c("catalog.json", "wallace_models/collection.json",
                      paste0("wallace_models/items/", pub$id, ".tif")) %in% files))
    expect_match(session_rmd(shiny::reactiveValuesToList(spp)[[sp]])$text,
                 'sdm_publish(pubCatalog_Ba$dir, "wallace_stac")', fixed = TRUE)
  })
})

test_that("a module's footer links a package that is not from a repository to its own address", {
  source(system.file("shiny", "helpers.R", package = "wallace"), local = TRUE)
  html <- function(desc) paste(vapply(pkgLinks(desc), as.character, ""), collapse = "")
  cran <- html(list(Package = "maxnet", Repository = "CRAN", URL = "https://github.com/x/maxnet"))
  expect_match(cran, 'href="https://cran.r-project.org/web/packages/maxnet/index.html"', fixed = TRUE)
  expect_match(cran, 'href="https://cran.r-project.org/web/packages/maxnet/maxnet.pdf"', fixed = TRUE)
  own <- html(list(Package = "stacsdm4r", URL = paste0(
    "https://github.com/oceanmetrics/stacsdm4r,\n    https://oceanmetrics.github.io/stacsdm4r/")))
  expect_false(grepl("cran", own))
  expect_match(own, '<a href="https://github.com/oceanmetrics/stacsdm4r" target="_blank">GitHub</a>',
               fixed = TRUE)
  expect_match(own, 'href="https://oceanmetrics.github.io/stacsdm4r/" target="_blank">documentation',
               fixed = TRUE)
  expect_match(html(list(Package = "x", URL = "https://x.example.org")), ">website</a>$")
  # nothing better is known: the CRAN page, as before
  expect_match(html(list(Package = "x")), "web/packages/x/index.html", fixed = TRUE)
  skip_no_stacsdm()
  info <- infoGenerator("stacsdm4r", "Publish", "Ben Best", "pub_stacsdm")
  footer <- paste(vapply(uiBottom(info), as.character, ""), collapse = "")
  expect_match(footer, "github.com/oceanmetrics/stacsdm4r", fixed = TRUE)
  expect_false(grepl("cran.r-project.org", footer, fixed = TRUE))
})

test_that("the module's interface offers the three targets and never a plain-text token", {
  ui <- as.character(pub_stacsdm_module_ui("pub_stacsdm"))
  expect_match(ui, "Save a catalog folder", fixed = TRUE)
  expect_match(ui, "My STAC API", fixed = TRUE)
  expect_match(ui, "Ocean Metrics (hosted)", fixed = TRUE)
  expect_match(ui, 'id="pub_stacsdm-token" type="password"', fixed = TRUE)
  expect_match(ui, 'id="pub_stacsdm-apiToken" type="password"', fixed = TRUE)
  expect_match(ui, "free plan stores 10 MB", fixed = TRUE)
})
