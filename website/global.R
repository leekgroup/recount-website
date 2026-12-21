## Code and data shared by ui.R and server.R
library("shiny")
library("bslib")
library("DT")

## meta_web is made by deploy.R (see rebuild_meta_web there). It has one row
## per project, with HTML links to the files in most columns.
load("meta_web.Rdata")

## Resolve https://github.com/leekgroup/recount-website/issues/25 by using
## https instead of http for duffel. The FANTOM-CAT files are no longer at
## idies.jhu.edu, so use the duffel links for them, like
## recount::download_study() does.
for (i in colnames(meta_web)) {
    if (is.character(meta_web[[i]])) {
        meta_web[[i]] <- gsub(
            "http://idies.jhu.edu/recount/data",
            "https://duffel.rail.bio/recount",
            gsub("http://duffel", "https://duffel", meta_web[[i]])
        )
    }
}

## A link that opens in a new tab
ext_link <- function(text, href, ...) {
    tags$a(
        text,
        href = href,
        target = "_blank",
        rel = "noopener",
        ...,
        .noWS = "outside"
    )
}

## A block of code with a button to copy it
code_block <- function(code, id, language = "R") {
    tags$div(
        class = "code-block",
        tags$div(
            class = "code-block-header",
            tags$span(language),
            tags$button(
                type = "button",
                class = "btn btn-sm copy-btn",
                `data-target` = id,
                title = "Copy",
                icon("copy"),
                tags$span(class = "copy-label", "Copy")
            )
        ),
        tags$pre(tags$code(id = id, code, .noWS = "outside"), .noWS = "inside")
    )
}

## Links to the recount R/Bioconductor package documentation
recount_bioc_url <- "https://bioconductor.org/packages/recount"
recount_vignette_url <-
    "https://bioconductor.org/packages/release/bioc/vignettes/recount/inst/doc/recount-quickstart.html"
recount_pkgdown_url <- "https://leekgroup.github.io/recount/"
recount_workflow_url <- "https://f1000research.com/articles/6-1558/v1"
recount3_url <- "https://rna.recount.bio/"
recount3_explorer_url <- "https://jhubiostatistics.shinyapps.io/recount3-study-explorer/"

## Links inside an HTML string from meta_web, as a data.frame with the text
## and the URL of each link
parse_links <- function(html) {
    if (is.na(html) || !nzchar(html)) {
        return(data.frame(text = character(), url = character()))
    }
    links <- regmatches(html, gregexpr("<a [^>]*href=\"[^\"]+\"[^>]*>[^<]*</a>", html))[[1]]
    data.frame(
        text = trimws(sub(".*>([^<]*)</a>$", "\\1", links)),
        url = sub(".*href=\"([^\"]+)\".*", "\\1", links)
    )
}

## The links of a meta_web column, split into the project-level files and the
## files by tissue (GTEx and TCGA only), which come after "RSE by tissue"
split_links <- function(html) {
    if (is.na(html)) html <- ""
    parts <- strsplit(html, "RSE by tissue[^:]*:")[[1]]
    list(
        project = parse_links(parts[1]),
        tissue = if (length(parts) > 1) {
            tissue <- parse_links(parts[2])
            tissue$text <- sub("\\.Rdata$", "", tissue$text)
            tissue
        } else {
            parse_links("")
        }
    )
}

## Some abstracts have text that was encoded twice, like "â€™" instead of
## "’". Reverse it for each of these characters when that gives valid text.
fix_encoding <- function(x) {
    ## Two that windows-1252 can't reverse: the closing quote and a
    ## non-breaking space before a space
    x <- gsub("â€\u009d", "”", x)
    x <- gsub("Â ", " ", x)
    pattern <- "â€.|[ÂÃ]."
    bad <- which(!is.na(x) & grepl(pattern, x))
    for (i in bad) {
        matches <- gregexpr(pattern, x[i])
        regmatches(x[i], matches) <- list(vapply(
            regmatches(x[i], matches)[[1]],
            function(chars) {
                fixed <- iconv(chars, "UTF-8", "windows-1252")
                if (is.na(fixed)) return(chars)
                Encoding(fixed) <- "UTF-8"
                if (validUTF8(fixed) && nchar(fixed) == 1) fixed else chars
            },
            character(1)
        ))
    }
    x
}

## Projects, with the columns used by the app
projects <- data.frame(
    project = sub(".*>([^<]+)</a>.*", "\\1", meta_web$accession),
    project_url = sub(".*href=\"([^\"]+)\".*", "\\1", meta_web$accession),
    n_samples = meta_web$number_samples,
    abstract = fix_encoding(ifelse(
        is.na(meta_web$abstract),
        "",
        trimws(meta_web$abstract)
    ))
)
projects$collection <- ifelse(
    projects$project == "SRP012682",
    "GTEx",
    ifelse(projects$project == "TCGA", "TCGA", "SRA")
)
projects$search_text <- tolower(paste(projects$project, projects$abstract))
projects$abstract_short <- ifelse(
    nchar(projects$abstract) > 220,
    paste0(trimws(substr(projects$abstract, 1, 220)), "…"),
    projects$abstract
)
projects$project_html <- paste0(
    "<span class='project-id'>",
    projects$project,
    "</span>",
    ## GTEx has an SRA ID, so show that it's GTEx
    ifelse(
        projects$collection == "GTEx",
        " <span class='badge text-bg-secondary'>GTEx</span>",
        ""
    ),
    ## Only shown on phones, where the Abstract column is hidden
    "<div class='mobile-title d-sm-none'>",
    htmltools::htmlEscape(substr(projects$abstract, 1, 120)),
    ifelse(nchar(projects$abstract) > 120, "…", ""),
    "</div>"
)

## Files of each project, from the HTML links of meta_web
file_columns <- c(
    gene = "gene",
    exon = "exon",
    jx = "junctions",
    tx = "transcripts",
    phenotype = "phenotype",
    files_info = "files_info",
    fc = "FANTOM-CAT"
)
project_files <- lapply(seq_len(nrow(meta_web)), function(i) {
    lapply(file_columns, function(column) split_links(meta_web[[column]][i]))
})
names(project_files) <- projects$project

## Collections, with labels for people who are not familiar with them
collection_choices <- c(
    "All projects" = "",
    "SRA: public studies from the Sequence Read Archive" = "SRA",
    "GTEx: Genotype-Tissue Expression project" = "GTEx",
    "TCGA: The Cancer Genome Atlas" = "TCGA"
)

## Summary numbers
n_projects <- nrow(projects)
n_samples <- sum(projects$n_samples)
fmt_num <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)

## Data Studio (formerly Looker Studio) report with the visitors to the
## recount2 websites (this one and the recount R package website) by country,
## from the recount2 Google Analytics property (G-3TH8324PW3)
visitors_embed_url <-
    "https://datastudio.google.com/embed/reporting/6bf37d0f-fe87-4e76-bdf0-cf9366500685/page/U2eFG"
visitors_report_url <-
    "https://datastudio.google.com/reporting/6bf37d0f-fe87-4e76-bdf0-cf9366500685"

## R session information, shown at the end of the Help tab because it's
## useful for diagnosing problems with the app. It's computed once, when the
## app starts, after loading all the packages.
session_info_code <- "options(width = 120)\nsessioninfo::session_info()"
session_info_text <- local({
    old <- options(width = 120)
    on.exit(options(old))
    paste(utils::capture.output(print(sessioninfo::session_info())), collapse = "\n")
})
