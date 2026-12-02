# Wallace EcoMod: a flexible platform for reproducible modeling of
# species niches and distributions.
#
# pub_stacsdm.R
# File author: Wallace EcoMod Dev Team. 2026.
# --------------------------------------------------------------------------
# This file is part of the Wallace EcoMod application
# (hereafter "Wallace").
#
# Wallace is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License,
# or (at your option) any later version.
#
# Wallace is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with Wallace. If not, see <http://www.gnu.org/licenses/>.
# --------------------------------------------------------------------------
#
# Glue between a Wallace session and the stacsdm4r package, which does the
# work: the sdm: block, the Cloud Optimized GeoTIFF, the STAC documents, their
# validation and the three publish targets. stacsdm4r is a suggested package.

# is stacsdm4r installed? logs how to install it when it is not
pub_stacsdm_installed <- function(logger = NULL, pkg = "stacsdm4r") {
  ok <- requireNamespace(pkg, quietly = TRUE)
  if (!ok) logger %>% writeLog(
    type = "error", "Publishing needs the R package '", pkg, "', which is not ",
    "installed. Install it with remotes::install_github(\"oceanmetrics/", pkg,
    "\") and restart Wallace.")
  ok
}

# message of a stacsdm4r condition for the log window (it never holds a token)
pub_stacsdm_msg <- function(e) {
  if (inherits(e, "sdm_api_publish_in_progress")) {
    return(paste("another upload or removal of this account is still running.",
                 "Wait a minute and publish again."))
  }
  gsub("\033\\[[0-9;]*m", "", conditionMessage(e))
}

#' @title pub_stacsdm Describe a model prediction as a STAC catalog
#' @description Maps a Wallace session to calls of the \pkg{stacsdm4r} package:
#'   the \code{sdm:} block is built from the session's RMMS object, the
#'   prediction is written as a Cloud Optimized GeoTIFF, and a STAC Item is
#'   assembled with the evaluation metrics and a diagnostics bundle (response
#'   curves, variable importance) of the selected model, the RMMS record and,
#'   optionally, a draft ODMAP protocol. Item and Collection are written as a
#'   static catalog and validated. Years the specification cannot write (a
#'   paleo period) are left out of the Item, with a message. Nothing is
#'   uploaded: see \code{\link{pub_stacsdm_publish}}.
#' @param pred RasterLayer or SpatRaster. Prediction to publish.
#' @param spN character. Species name, as used in Wallace.
#' @param rmm rangeModelMetadata object of the species, or such a list.
#' @param authority character. Author or organisation the model is attributed
#'   to (\code{sdm:source_authority}).
#' @param evalOut ENMevaluation object. NULL leaves out the evaluation metrics
#'   and the diagnostics bundle.
#' @param curModel character. Name of the selected model in \code{evalOut}.
#' @param xfer logical. TRUE when \code{pred} is a transferred prediction: its
#'   threshold and years are read from the transfer slots of the rmm, when
#'   they are filled.
#' @param collection character. Id of the STAC Collection.
#' @param dir character. Folder to write to.
#' @param odmap logical. Attach a draft ODMAP protocol (CSV) filled from the Item.
#' @param logger Stores all notification messages to be displayed in the Log
#'   Window of Wallace GUI. Insert the logger reactive list here for running
#'   in shiny, otherwise leave the default NULL.
#' @return list with \code{dir} (the catalog folder), \code{id} (Item id),
#'   \code{collection}, \code{item}, the \code{threshold} rule and
#'   \code{years} of the environmental layers that were described, and
#'   \code{advice} (what the specification recommends and the Item lacks);
#'   NULL on failure (reason logged).
#' @examples
#' \dontrun{
#' rmm <- list(data = list(occurrence = list(taxon = "Bassaricyon alleni")),
#'             model = list(algorithms = "maxnet"), prediction = list(notes = "cloglog"))
#' cat <- pub_stacsdm(pred, "Bassaricyon_alleni", rmm, authority = "Jane Doe")
#' pub_stacsdm_publish(cat, target = "my_catalog")
#' }
#' @export
pub_stacsdm <- function(pred, spN, rmm, authority, evalOut = NULL, curModel = NULL,
                        xfer = FALSE, collection = "wallace",
                        dir = tempfile("wallace_stac_"), odmap = TRUE, logger = NULL) {
  if (!pub_stacsdm_installed(logger)) return()
  if (is.null(authority) || !nzchar(trimws(authority))) {
    logger %>% writeLog(type = "error", "Enter the author or organisation of the model.")
    return()
  }
  # the rmm as sdm_from_rmm() reads it: a transfer has its own threshold and years
  sdmRmm <- rmm
  if (xfer) {
    xf <- rmm$prediction$transfer$environment1[c("thresholdRule", "thresholdSet")]
    if (!is.null(xf$thresholdRule)) sdmRmm$prediction$binary <- xf
    yrs <- rmm$data$transfer$environment1[c("yearMin", "yearMax")]
    if (length(unlist(yrs)) == 2) sdmRmm$data$environment[names(yrs)] <- yrs
  }
  yrs <- unlist(sdmRmm$data$environment[c("yearMin", "yearMax")])
  alg <- rmm$model$algorithms
  thr <- c(sdmRmm$prediction$binary$thresholdRule, "none")[1]
  isThr <- thr != "none"
  predType <- if (is.null(rmm$prediction$notes)) alg else rmm$prediction$notes
  src <- file.path(dir, "src")
  res <- tryCatch(smartProgress(logger, "Describing the prediction as STAC...", {
    # metrics, variable importance and response curves of the selected model
    bundle <- if (!is.null(evalOut)) tryCatch(
      stacsdm4r::sdm_diagnostics_from(evalOut, model = curModel,
                                      path = file.path(src, "diagnostics.json")),
      error = function(e) {
        logger %>% writeLog(hlSpp(spN), "Published without evaluation metrics and ",
                            "diagnostics: ", pub_stacsdm_msg(e))
        NULL
      })
    metrics <- bundle$evaluation$metrics
    # every Wallace prediction is an index without a unit; stacsdm4r sets the
    # range of the scales that have one by definition
    sdmProps <- function(...) stacsdm4r::sdm_from_rmm(
      sdmRmm, source_authority = authority, value_unit = "unitless",
      evaluation = if (length(metrics)) stacsdm4r::sdm_evaluation(metrics = metrics), ...)
    props <- tryCatch(sdmProps(), sdm_no_representation = function(e) {
      logger %>% writeLog(
        hlSpp(spN), "The years of the environmental layers (", paste(yrs, collapse = " to "),
        ") are not written to the STAC Item: the STAC SDM specification cannot carry a ",
        "period before the year 1 or after 9999.")
      sdmProps(env_datetime = NULL)
    })
    # algorithm, model and prediction type, once each (BIOCLIM names all three alike)
    what <- c(alg, curModel, predType)
    what <- what[!duplicated(tolower(what))]
    id <- stacsdm4r::sdm_item_id("wallace", spN, what, if (isThr) paste0("thr-", thr),
                                 if (xfer) "xfer")
    cog <- stacsdm4r::sdm_cog(
      pred, file.path(src, paste0(id, ".tif")), web_mercator = FALSE,
      datatype = "FLT4S", resampling = if (isThr) "NEAREST" else "AVERAGE")
    ver <- function(pkg) as.character(utils::packageVersion(pkg))
    item <- stacsdm4r::sdm_item_from_raster(
      cog, props, id = id,
      title = paste0(spName(spN), ": ", paste(c(
        what, if (isThr) paste(thr, "threshold"), if (xfer) "transferred"), collapse = ", ")),
      description = paste0("Model prediction built in Wallace ", ver("wallace"), "."),
      `sci:doi` = "10.1111/ecog.06547",
      `processing:software` = list(wallace = ver("wallace"), stacsdm4r = ver("stacsdm4r")))
    if (!is.null(bundle)) item <- stacsdm4r::sdm_add_diagnostic(item, bundle)
    # reports: the full RMMS record and a draft ODMAP protocol
    report <- function(file, title, standard) stacsdm4r::sdm_asset(
      file, roles = "report", title = title, report_standard = standard)
    if (inherits(rmm, "RMM") && requireNamespace("rangeModelMetadata", quietly = TRUE)) {
      csv <- file.path(src, paste0(id, "_rmm.csv"))
      rangeModelMetadata::rmmToCSV(rmm, csv)
      item$assets$rmm <- report(csv, "Range Model Metadata Standards (RMMS) record", "rmms")
    }
    if (odmap) {
      csv <- file.path(src, paste0(id, "_odmap.csv"))
      stacsdm4r::sdm_odmap_draft(item, csv)
      item$assets$odmap <- report(csv, "Draft ODMAP protocol, filled from this Item", "odmap")
    }
    collection <- stacsdm4r::sdm_slug(collection)
    coll <- stacsdm4r::sdm_collection(
      collection, paste0("Species distribution models built in Wallace by ", authority, "."),
      list(item), title = paste("Wallace models:", authority),
      keywords = c("species distribution model", "Wallace"))
    catalog <- file.path(dir, "catalog")
    stacsdm4r::sdm_write_catalog(catalog, coll, list(item))
    # with Portolan's rashid on the PATH stacsdm4r runs its checks as well
    v <- stacsdm4r::sdm_validate(catalog, level = "conformant")
    if (!isTRUE(v$ok)) stop(paste(v$errors$pointer, v$errors$message, collapse = "; "))
    list(dir = catalog, id = id, collection = collection, item = item,
         threshold = thr, years = yrs, advice = v$advice)
  }), error = function(e) e)
  if (inherits(res, "error")) {
    logger %>% writeLog(type = "error", hlSpp(spN),
                        "The STAC catalog could not be built: ", pub_stacsdm_msg(res))
    return()
  }
  logger %>% writeLog(hlSpp(spN), "STAC Item '", res$id, "' built and validated",
                      " (", paste(names(res$item$assets), collapse = ", "), ").")
  res
}

#' @title pub_stacsdm_publish Publish a STAC catalog of a model prediction
#' @description Sends the catalog written by \code{\link{pub_stacsdm}} to one
#'   of three targets with \code{stacsdm4r::sdm_publish()}: a folder (to zip,
#'   or to serve as static files), a STAC API with the transaction extension,
#'   or the hosted Ocean Metrics publish API (\code{"hosted"}), where names,
#'   kinds of file and the quota of the account are checked before anything is
#'   uploaded. A busy account (another upload still running) is retried by
#'   \pkg{stacsdm4r}; when it stays busy the log says so.
#' @param catalog list from \code{pub_stacsdm()}, or the path of a catalog folder.
#' @param target character. \code{"hosted"}, the URL of a STAC API, or a folder.
#' @param baseUrl character. Address the files are (or will be) served from;
#'   needed for a STAC API, which stores no files.
#' @param token character. Bearer token. For \code{"hosted"} the default is
#'   the environment variable \code{STACSDM_TOKEN}; for a STAC API a token is
#'   only sent when given. It is held in memory only and never logged.
#' @param review logical. For \code{"hosted"}: also submit for review.
#' @inheritParams pub_stacsdm
#' @return list with \code{ok}; when TRUE also \code{kind} ("static", "api" or
#'   "hosted"), \code{id}, \code{collection}, \code{user}, \code{bytes},
#'   \code{links} (\code{file}, \code{item}, \code{collection}, \code{atlas},
#'   as the target returns them), \code{review} and \code{quota}; when FALSE
#'   \code{overQuota} and \code{upgradeUrl}.
#' @export
pub_stacsdm_publish <- function(catalog, target = "hosted", baseUrl = NULL,
                                token = NULL, review = FALSE, logger = NULL) {
  if (!pub_stacsdm_installed(logger)) return()
  if (is.list(catalog)) catalog <- catalog$dir
  given <- function(x) if (!is.null(x) && nzchar(trimws(x))) trimws(x)
  out <- tryCatch(smartProgress(logger, "Publishing...", stacsdm4r::sdm_publish(
    catalog, target, base_url = given(baseUrl), token = given(token),
    review = review)), error = function(e) e)
  if (inherits(out, "error")) {
    over <- inherits(out, c("sdm_quota_exceeded", "sdm_api_quota_exceeded"))
    logger %>% writeLog(type = "error", "Nothing was published: ", pub_stacsdm_msg(out))
    # the link is in the condition (checked before the upload) or in the server's answer
    return(list(ok = FALSE, overQuota = over,
                upgradeUrl = c(out$upgrade_url, out$response$upgrade_url)[1]))
  }
  resp <- if (length(out$responses)) out$responses[[1]] else list()
  links <- list(file = resp$links$assets$data, item = out$items$href[1],
                collection = resp$links$collection, atlas = resp$links$atlas)
  logger %>% writeLog("Published STAC Item '", out$items$id[1], "' (", out$kind, "): ",
                      links$item, if (!is.null(out$quota)) paste0(". ", out$quota$message))
  list(ok = TRUE, kind = out$kind, id = out$items$id[1], collection = out$items$collection[1],
       user = out$user, bytes = out$items$bytes[1], links = links,
       review = c(out$review[[out$items$id[1]]]$review_status, if (review) "submitted",
                  resp$review_status)[1], quota = out$quota$message)
}
