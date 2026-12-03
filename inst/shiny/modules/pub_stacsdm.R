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
pub_stacsdm_module_ui <- function(id) {
  ns <- shiny::NS(id)
  only <- function(target) sprintf("input['%s'] == '%s'", ns("target"), target)
  tagList(
    if (!requireNamespace("stacsdm4r", quietly = TRUE) ||
        utils::packageVersion("stacsdm4r") < "0.2.0") {
      tags$div(class = "alert alert-warning",
               "This module needs the R package ", tags$code("stacsdm4r"),
               " (version 0.2.0 or later), which is not installed. Install it with ",
               tags$code('remotes::install_github("oceanmetrics/stacsdm4r")'),
               " and restart Wallace.")
    },
    # what to publish ----
    strong("Prediction"),
    radioButtons(ns("source"), "",
                 choices = c("Visualized prediction (Visualize component)" = "vis",
                             "Transferred prediction (Transfer component)" = "xfer"),
                 selected = "vis"),
    textInput(ns("authority"), "Author or organisation",
              placeholder = "e.g. Jane Doe, AMNH"),
    textInput(ns("collection"), "Collection id", value = "wallace_models",
              placeholder = "e.g. wallace_models or procyonidae_2026"),
    checkboxInput(ns("odmap"), "Attach a draft ODMAP protocol (CSV)", value = TRUE),
    # areas that limited the model ----
    uiOutput(ns("areasUI")),
    tags$hr(),
    # where to publish ----
    radioButtons(ns("target"), "Publish to",
                 choices = c("Save a catalog folder (zip, no account)" = "folder",
                             "My STAC API" = "api",
                             "Ocean Metrics (hosted)" = "hosted"),
                 selected = "folder"),
    conditionalPanel(
      only("api"),
      textInput(ns("apiUrl"), "STAC API address",
                placeholder = "https://stac.example.org/api"),
      passwordInput(ns("apiToken"), "API token (if the API needs one)")),
    conditionalPanel(
      sprintf("input['%s'] != 'hosted'", ns("target")),
      textInput(ns("baseUrl"), "Address the files are served from",
                placeholder = "https://example.org/stac"),
      tags$small("Optional for a folder (links then become absolute); needed for ",
                 "a STAC API, which stores the metadata but not the files.")),
    conditionalPanel(
      only("hosted"),
      passwordInput(ns("token"), "Publish token",
                    placeholder = "paste token (or set STACSDM_TOKEN)"),
      tags$small("The token stays in this session only and is never saved to disk. ",
                 "The free plan stores 10 MB."),
      br(), br(),
      actionButton(ns("goCheck"), "Check account", icon = icon("user-check")),
      uiOutput(ns("accountUI"))),
    br(),
    actionButton(ns("goPublish"), "Publish", icon = icon("cloud-arrow-up"),
                 class = "btn-primary"),
    uiOutput(ns("afterUI"))
  )
}

pub_stacsdm_module_server <- function(input, output, session, common) {

  logger <- common$logger
  spp <- common$spp
  curSp <- common$curSp
  evalOut <- common$evalOut
  mapPred <- common$mapPred
  mapXfer <- common$mapXfer
  rmm <- common$rmm

  # held in this session only: the account, the upgrade link and the zipped
  # catalogs. tokens are read from the inputs when a button is pressed and are
  # never put in spp, in the saved session or in the session code.
  account <- reactiveVal(NULL)
  upgradeUrl <- reactiveVal(NULL)
  zips <- reactiveValues()

  # run a call to the hosted API; a failure goes to the log window
  hosted <- function(expr, what) {
    tryCatch(expr, error = function(e) {
      logger %>% writeLog(type = "error", what, ": ",
                          gsub("\033\\[[0-9;]*m", "", conditionMessage(e)))
      NULL
    })
  }

  # check account ----
  observeEvent(input$goCheck, {
    me <- hosted(stacsdm4r::sdm_me(input$token), "Account check failed")
    account(me)
    if (!is.null(me)) logger %>% writeLog(
      "Account '", me$user, "': ", me$tier, " plan, ",
      round(as.numeric(me$used_bytes) / 1024^2, 1), " MB used.")
  })

  output$accountUI <- renderUI({
    me <- account()
    over <- !is.null(upgradeUrl())
    if (!is.null(me)) {
      used <- as.numeric(me$used_bytes)
      quota <- as.numeric(me$quota_bytes)
      over <- over || (!isTRUE(me$unlimited) && isTRUE(used >= quota))
      room <- if (isTRUE(me$unlimited)) "no quota" else sprintf("of %.1f MB", quota / 1024^2)
    }
    url <- if (is.null(upgradeUrl())) me$upgrade_url else upgradeUrl()
    tagList(
      if (!is.null(me)) tags$p(tags$small(sprintf(
        "%s (%s plan): %.1f MB used, %s", me$user, me$tier, used / 1024^2, room))),
      if (over && !is.null(url)) tags$p(
        "The quota is used up. ",
        tags$a(href = url, target = "_blank", "Upgrade for more room")))
  })

  # areas that limited the model ----
  # what the session knows of them, one line per area of sdm:areas
  output$areasUI <- renderUI({
    req(curSp())
    if (!requireNamespace("stacsdm4r", quietly = TRUE) ||
        utils::packageVersion("stacsdm4r") < "0.2.0") return()
    areas <- pub_stacsdm_areas(spp[[curSp()]], xfer = identical(input$source, "xfer"))
    tagList(
      strong("Areas that limited the model"),
      if (length(areas$lines)) {
        tags$ul(lapply(areas$lines, function(x) tags$li(tags$small(x))))
      } else {
        tags$p(tags$small("None is written: the session holds no background extent ",
                          "(Process Envs component)."))
      })
  })

  # publish ----
  observeEvent(input$goPublish, {
    req(curSp())
    xfer <- input$source == "xfer"
    pred <- if (xfer) mapXfer() else mapPred()
    if (is.null(pred)) {
      logger %>% writeLog(
        type = "error", hlSpp(curSp()),
        "No prediction to publish. Visualize (or transfer) a model first.")
      return()
    }
    if (input$target == "api" && !grepl("^https?://", input$apiUrl)) {
      logger %>% writeLog(type = "error", "Enter the address of the STAC API.")
      return()
    }
    # the model the prediction was made with
    model <- if (xfer) rmm()$code$wallace$transfer_curModel else
      spp[[curSp()]]$rmd$vis_curModel
    # FUNCTION CALL ####
    catalog <- pub_stacsdm(pred, curSp(), rmm(), input$authority, evalOut(), model,
                           xfer = xfer, collection = input$collection,
                           odmap = input$odmap, bgExt = spp[[curSp()]]$procEnvs$bgExt,
                           xfExt = spp[[curSp()]]$transfer$xfExt, logger = logger)
    if (is.null(catalog)) return()
    folder <- tempfile("wallace_stac_")
    res <- pub_stacsdm_publish(
      catalog, logger = logger,
      target = switch(input$target, folder = folder, api = input$apiUrl,
                      hosted = "hosted"),
      baseUrl = if (input$target != "hosted") input$baseUrl,
      token = switch(input$target, hosted = input$token, api = input$apiToken))
    if (!isTRUE(res$ok)) {
      if (isTRUE(res$overQuota)) upgradeUrl(res$upgradeUrl)
      return()
    }
    if (input$target == "folder") {
      zips[[curSp()]] <- tempfile(fileext = ".zip")
      zip::zipr(zips[[curSp()]], list.files(folder, full.names = TRUE))
    }
    # LOAD INTO SPP ####
    res$areas <- catalog$areas
    spp[[curSp()]]$pub$stacsdm <- res
    # METADATA ####
    spp[[curSp()]]$rmd$pub_stacsdm <- list(
      source = input$source, authority = input$authority,
      collection = catalog$collection, odmap = input$odmap, model = model,
      threshold = catalog$threshold, years = catalog$years,
      target = input$target, apiUrl = input$apiUrl, baseUrl = input$baseUrl,
      apiAuth = nzchar(input$apiToken), review = FALSE)
    common$update_component(tab = "Results")
  })

  # after publishing: download the folder, or submit for review ----
  output$afterUI <- renderUI({
    req(curSp())
    pub <- spp[[curSp()]]$pub$stacsdm
    if (is.null(pub)) return()
    ns <- session$ns
    tagList(
      br(),
      if (pub$kind == "static" && !is.null(zips[[curSp()]])) {
        downloadButton(ns("dlCatalog"), "Download catalog (zip)")
      },
      if (pub$kind == "hosted") {
        actionButton(ns("goReview"), "Submit for review", icon = icon("user-check"))
      })
  })

  output$dlCatalog <- downloadHandler(
    filename = function() paste0(spp[[curSp()]]$pub$stacsdm$id, "_stac.zip"),
    content = function(file) file.copy(zips[[curSp()]], file)
  )

  observeEvent(input$goReview, {
    pub <- spp[[curSp()]]$pub$stacsdm
    req(pub$kind == "hosted")
    rev <- hosted(stacsdm4r::sdm_submit_review(pub$user, pub$collection, pub$id,
                                               token = input$token),
                  "Review submission failed")
    if (is.null(rev)) return()
    spp[[curSp()]]$pub$stacsdm$review <- c(rev$review_status, rev$status, "submitted")[1]
    spp[[curSp()]]$rmd$pub_stacsdm$review <- TRUE
    logger %>% writeLog(hlSpp(curSp()), "Submitted '", pub$id, "' for review.")
  })

  # results ----
  output$links <- renderUI({
    req(curSp())
    pub <- spp[[curSp()]]$pub$stacsdm
    if (is.null(pub)) return(tags$p("Nothing published yet for this species."))
    row <- function(label, value) if (!is.null(value)) tags$tr(tags$td(label), tags$td(value))
    link <- function(href, text = href) {
      if (!is.null(href) && grepl("^https?://", href)) {
        tags$a(href = href, target = "_blank", text)
      } else href
    }
    tagList(
      h4("Published as a STAC Item"),
      tags$table(
        class = "table table-condensed",
        row("Item id", tags$code(pub$id)),
        row("Target", switch(pub$kind, static = "catalog folder", api = "STAC API",
                             hosted = "Ocean Metrics (hosted)")),
        row("Size", format(structure(pub$bytes, class = "object_size"), units = "auto")),
        row("Areas", if (length(pub$areas)) tagList(lapply(pub$areas, tags$div))),
        row("File", link(pub$links$file)),
        row("STAC Item", link(pub$links$item)),
        row("STAC Collection", link(pub$links$collection)),
        row("Atlas", if (!is.null(pub$links$atlas)) link(pub$links$atlas, "Open in the Atlas")),
        row("Review status", pub$review),
        row("Quota", pub$quota)))
  })

  return(list(
    save = function() {
      # no token is saved
      list(source = input$source, authority = input$authority,
           collection = input$collection, odmap = input$odmap,
           target = input$target, apiUrl = input$apiUrl, baseUrl = input$baseUrl)
    },
    load = function(state) {
      updateRadioButtons(session, "source", selected = state$source)
      updateTextInput(session, "authority", value = state$authority)
      updateTextInput(session, "collection", value = state$collection)
      updateCheckboxInput(session, "odmap", value = state$odmap)
      updateRadioButtons(session, "target", selected = state$target)
      updateTextInput(session, "apiUrl", value = state$apiUrl)
      updateTextInput(session, "baseUrl", value = state$baseUrl)
    }
  ))
}

pub_stacsdm_module_result <- function(id) {
  ns <- NS(id)
  uiOutput(ns("links"))
}

pub_stacsdm_module_rmd <- function(species) {
  # Variables used in the module's Rmd code
  r <- species$rmd$pub_stacsdm
  xfer <- identical(r$source, "xfer")
  # text typed by the user becomes a quoted R string
  q <- function(x) if (is.null(x)) '""' else deparse(as.character(x)[1])
  # the object of the session code that holds a transferred prediction
  xferObj <- c(if (!is.null(species$rmm$code$wallace$transfer_area)) "xfer_area",
               if (!is.null(species$rmm$code$wallace$transfer_time)) "xfer_time",
               if (!is.null(species$rmd$transfer_user)) "xfer_userEnvs", "xfer_area")[1]
  # what Wallace recorded of the background extent and, for a transfer, of the
  # transfer extent (of a drawn polygon only that there is one), as R code
  dp <- function(x) paste(deparse(x, width.cutoff = 500L), collapse = "")
  arg <- function(name, x) if (!is.null(x)) paste0(", ", name, " = ", dp(x))
  occ <- species$rmm$data$occurrence
  w <- species$rmm$code$wallace
  areaCode <- Filter(Negate(is.null), c(
    list(bgBuf = w$bgBuf),
    if (xfer) list(XfBuff = w$XfBuff, userXfExt = w$userXfExt,
                   drawExtPolyXfCoords = if (!is.null(w$drawExtPolyXfCoords)) TRUE)))
  # the object of the session code that holds the polygon of the transfer, as
  # the transfer modules choose it
  xfExtObj <- if (!xfer) "bgExt" else if (!is.null(w$userXfShpParams)) "xfer_userExt" else
    if (!is.null(w$drawExtPolyXfCoords)) "xfer_draw" else "bgExt"
  # arguments of sdm_publish() for the target; a token only ever comes from
  # the environment variable STACSDM_TOKEN
  baseUrl <- if (!is.null(r$baseUrl) && nzchar(r$baseUrl)) paste0(", base_url = ", q(r$baseUrl))
  env <- ', token = Sys.getenv("STACSDM_TOKEN")'
  list(
    pub_stacsdm_knit = !is.null(r),
    pub_xfer_rmd = xfer,
    pub_pred_rmd = if (xfer) xferObj else "predSel",
    pub_alg_rmd = q(species$rmm$model$algorithms),
    pub_predType_rmd = q(species$rmm$prediction$notes),
    pub_thr_rmd = q(c(r$threshold, "none")[1]),
    pub_years_rmd = if (length(r$years) == 2) {
      sprintf(", yearMin = %s, yearMax = %s", r$years[1], r$years[2])
    } else "",
    pub_bg_rmd = paste0("", arg("backgroundSampleSizeRule", occ$backgroundSampleSizeRule),
                        arg("backgroundSampleSizeSet", occ$backgroundSampleSizeSet)),
    pub_areaCode_rmd = dp(if (length(areaCode)) areaCode else list()),
    pub_xfExt_rmd = xfExtObj,
    pub_authority_rmd = q(r$authority),
    pub_model_rmd = q(r$model),
    pub_collection_rmd = q(r$collection),
    pub_odmap_rmd = isTRUE(r$odmap),
    pub_args_rmd = switch(
      c(r$target, "folder")[1],
      folder = paste0('"wallace_stac"', baseUrl),
      api = paste0(q(r$apiUrl), baseUrl, if (isTRUE(r$apiAuth)) env),
      hosted = paste0('"hosted"', env, if (isTRUE(r$review)) ", review = TRUE"))
  )
}
