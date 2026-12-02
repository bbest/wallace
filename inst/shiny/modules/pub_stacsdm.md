### **Module:** ***Publish a prediction as a STAC catalog***

**BACKGROUND**

Model predictions are most useful when they can be found, cited and viewed by others. Cloud-native formats (Cloud Optimized GeoTIFF, COG) and the SpatioTemporal Asset Catalog (STAC) specification make a prediction discoverable from a single JSON record that any STAC client, or a web map, can read directly from object storage. The STAC SDM extension (`sdm`) adds the species distribution modeling semantics that core STAC lacks: what the per-cell value means (`sdm:response_type`), how it was modeled (`sdm:method`), the taxon (`sdm:taxon`), the predictors and the evaluation of the model, while pointing at a full Range Modeling Metadata Standards (RMMS; Merow et al. 2019) record and an ODMAP protocol (Zurell et al. 2020) for the detail.

**IMPLEMENTATION**

This module is a thin front end to the R package `stacsdm4r`, which does the work. The package is not on CRAN; install it once from GitHub with

`remotes::install_github("oceanmetrics/stacsdm4r")`

and restart *Wallace*. The module publishes the prediction currently shown in **Component: Visualize Model Results** (or the transferred prediction from **Component: Model Transfer**):

1. **`sdm:` fields**: built from the session's RMMS object (taxon, predictors, algorithm and its settings, partition, threshold rule, years of the environmental layers) with the author or organisation you enter as the source authority. The specification writes years as dates, so a period before the year 1 (the paleoclimate layers of ecoClimate) is left out of the Item, with a message in the log window; the RMMS record keeps it.
2. **COG**: the prediction is written as a Cloud Optimized GeoTIFF with GDAL's COG driver and checked for cloud-optimized layout.
3. **STAC Item**: assembled from the file (footprint, projection, band statistics, size and checksum) with the evaluation metrics of the selected model (training and cross-validation AUC, continuous Boyce index). A diagnostics bundle holds the numbers behind the diagnostic figures: the metrics for every model, the response curves for a maxnet or a maxent.jar model and the variable importance where the modeling package recorded it. The RMMS record and, optionally, a draft ODMAP protocol filled from the Item are attached as reports. Fill in the ODMAP draft before you submit it anywhere: only the elements the catalog can answer are filled.
4. **Validation**: the Item and its Collection are written as a static catalog and validated against the JSON Schema of the extension; the files are checked against what the catalog says about them. When Portolan's `rashid` is installed, its checks are run as well.
5. **Publish** to one of three targets:
    - **Save a catalog folder**: a zip of the static catalog to download; it needs no account. Unzip it on any web server or object store. If you enter the address the files will be served from, the links in the catalog are made absolute.
    - **My STAC API**: the Collection and the Item are created or updated through the transaction extension of a STAC API you run. An API stores metadata, not files: host the catalog folder first and enter its address.
    - **Ocean Metrics (hosted)**: the Item and its files are uploaded to the hosted Ocean Metrics publish API with a publish token. *Check account* shows the plan and how much of its quota is used; the free plan stores 10 MB, and a link to upgrade is shown when the quota is used up. Names, kinds of file and the quota are checked before anything is uploaded. After publishing, *Submit for review* submits the Item for review by a curator.
6. **Links**: the Results tab lists what the target returned: the file, the STAC Item and Collection and, for the hosted target, the link that opens the Item in the Atlas viewer, with the review status.

A token is typed in the module (the hosted target also reads the environment variable `STACSDM_TOKEN`) and is held in the session only: it is never written to the log window, to a saved session or to the session code. The session code downloaded in **Component: Reproduce** repeats the publication with `stacsdm4r` and reads the token from `STACSDM_TOKEN`.

Re-publishing the same prediction (same species, algorithm, model, prediction type and threshold) gives the same Item id, so it replaces the Item rather than duplicating it.

**REFERENCES**

Merow, C., Maitner, B. S., Owens, H. L., Kass, J. M., Enquist, B. J., Jetz, W., & Guralnick, R. (2019). Species' range model metadata standards: RMMS. *Global Ecology and Biogeography*, 28(12), 1912-1924. <https://doi.org/10.1111/geb.12993>

Zurell, D., et al. (2020). A standard protocol for reporting species distribution models. *Ecography*, 43(9), 1261-1277. <https://doi.org/10.1111/ecog.04960>

Kass, J. M., et al. (2023). wallace 2: a shiny app for modeling species niches and distributions redesigned to facilitate expansion via module contributions. *Ecography*, 2023(3), e06547. <https://doi.org/10.1111/ecog.06547>

STAC SDM extension: <https://github.com/oceanmetrics/stac-sdm>. `stacsdm4r`: <https://github.com/oceanmetrics/stacsdm4r>. STAC specification: <https://stacspec.org/>. Cloud Optimized GeoTIFF: <https://cogeo.org/>.
