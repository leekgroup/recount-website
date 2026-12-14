## Deploy the recount2 website (the "recount" app) to shinyapps.io
##
## shinyapps.io installs each package that the app uses from source, at the
## same version as in the local R library used for deploying it. Run this
## script from a fresh R session.
##
## Notes from deploying the app in December 2026:
##
## * Packages: the app only uses CRAN packages (shiny, bslib, DT, and
## sessioninfo), so it doesn't need the rtracklayer and renv workarounds of
## the recount3 study explorer (recount3-docs/study-explorer/deploy.R). The
## app doesn't use the recount R/Bioconductor package; it only shows R code
## that uses it.
##
## * Credentials: .deploy_info.Rdata (not in git) has a list called
## deploy_info with the shinyapps.io token and secret of the jhubiostatistics
## account. If shinyapps.io rejects them (HTTP 401 from setAccountInfo()), get
## new ones from the shinyapps.io dashboard and save them again with:
## deploy_info <- list(token = "<token>", secret = "<secret>")
## save(deploy_info, file = here::here("website", ".deploy_info.Rdata"))

setwd(here::here("website"))

## Rebuild meta_web.Rdata (not in git), which has the information and the
## links of each project. It only needs to be rebuilt if the metadata or the
## files change.
rebuild_meta_web <- FALSE
if (rebuild_meta_web) {
    ## Load metadata information
    load("../metadata_web/meta_web_sra.Rdata")
    if (file.exists("../metadata_web/meta_web_gtex.Rdata")) {
        m <- meta_web
        load("../metadata_web/meta_web_gtex.Rdata")
        meta_web <- rbind(m, meta_web)
    }
    if (file.exists("../metadata_web/meta_web_tcga.Rdata")) {
        m <- meta_web
        load("../metadata_web/meta_web_tcga.Rdata")
        meta_web <- rbind(m, meta_web)
    }
    save(meta_web, file = "meta_web.Rdata")

    ## Add FC-RC files
    # system('cp meta_web.Rdata meta_web_original.Rdata')
    load("meta_web_original.Rdata")
    load("../fileinfo/fc_rc_url_table.Rdata")

    meta_web$"FANTOM-CAT" <- NA
    for (i in seq_len(nrow(meta_web))) {
        proj <- gsub('.*">|</a>', "", meta_web$accession[i])
        if (proj %in% fc_rc_url_table$project) {
            proj_file <- paste0("rse_fc_", proj, ".Rdata")

            res <- paste0(
                '<a href="', fc_rc_url_table$url[fc_rc_url_table$file_name == proj_file], '">RSE</a>'
            )
            if (proj %in% c("SRP012682", "TCGA")) {
                ## Find tissue files (ignore the main one that we added already)
                proj_tab <- subset(fc_rc_url_table, project == proj & file_name != proj_file)

                ## Add tissues
                res <- paste0(res, " RSE by tissue: ", paste(paste0(
                    '<a href="', proj_tab$url, '">',
                    gsub("_", " ", gsub(paste0(".*_", proj, "_|.rda"), "", proj_tab$file_name)),
                    "</a>"
                ), collapse = " "))
            }
            meta_web$"FANTOM-CAT"[i] <- res
        }
    }
    save(meta_web, file = "meta_web.Rdata")
}

## sample_ids.tsv (not in git) matches the sample IDs of the junction files to
## the project and run accession numbers. Copy it from JHPCE if it's missing.
if (!file.exists("www/sample_ids.tsv")) {
    system("scp e:/dcl01/leek/data/tcga_work/tcga_recount_junctions/sample_ids.tsv www/")
}

## Deploy
library("rsconnect")
load(".deploy_info.Rdata")
rsconnect::setAccountInfo(
    name = "jhubiostatistics",
    token = deploy_info$token,
    secret = deploy_info$secret
)
## www has the styles, the JavaScript code, the favicon, the logo, the Google
## Analytics tag (google-analytics.js), which only runs on shinyapps.io, the
## data license, and sample_ids.tsv
rsconnect::deployApp(
    appFiles = c(
        "global.R",
        "ui.R",
        "server.R",
        "meta_web.Rdata",
        file.path("www", c(
            "styles.css",
            "app.js",
            "google-analytics.js",
            "favicon.svg",
            "favicon-32x32.png",
            "favicon.ico",
            "apple-touch-icon.png",
            "recount2-logo.png",
            "LICENSE.txt",
            "sample_ids.tsv"
        ))
    ),
    appName = "recount",
    account = "jhubiostatistics"
)
