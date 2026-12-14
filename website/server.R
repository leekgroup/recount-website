## The packages, data, and helper functions are in global.R

## A readable label for a link of meta_web, like "RSE v2" or "jx_cov"
link_label <- function(text) {
    label <- switch(
        sub(" v[12]$", "", text),
        "RSE" = "RangedSummarizedExperiment",
        "counts" = "Count table",
        "jx_bed" = "Junction BED file (jx_bed)",
        "jx_cov" = "Junction raw coverage (jx_cov)",
        "link" = "Sample information (phenotype)",
        "v2" = ,
        "v1" = "Files information",
        text
    )
    version <- regmatches(text, regexpr("v[12]$", text))
    if (length(version) == 1) {
        label <- paste0(label, " (version ", sub("v", "", version), ")")
    }
    label
}

## The file name of a URL, like rse_gene.Rdata
url_file <- function(url) basename(sub("\\?.*", "", url))

## Links to the files of one type, with the files by tissue (GTEx and TCGA)
## in a section that can be expanded
file_group <- function(title, files, file_type, description = NULL) {
    if (nrow(files$project) == 0 && nrow(files$tissue) == 0) {
        return(NULL)
    }
    tags$div(
        class = "file-group",
        tags$h3(class = "h6", title),
        if (!is.null(description)) {
            tags$p(class = "small text-muted mb-1", description)
        },
        if (nrow(files$project) > 0) {
            tags$ul(
                class = "file-list",
                lapply(seq_len(nrow(files$project)), function(i) {
                    tags$li(
                        tags$a(
                            href = files$project$url[i],
                            class = "file-link",
                            `data-file-type` = file_type,
                            icon("download"),
                            link_label(files$project$text[i])
                        ),
                        tags$span(class = "file-name", url_file(files$project$url[i]))
                    )
                })
            )
        },
        if (nrow(files$tissue) > 0) {
            tags$details(
                class = "tissue-files",
                tags$summary(paste0(
                    "One file per tissue (",
                    nrow(files$tissue),
                    if (file_type == "fc") ")" else " files, version 2)"
                )),
                tags$div(
                    class = "tissue-links",
                    lapply(seq_len(nrow(files$tissue)), function(i) {
                        tags$a(
                            href = files$tissue$url[i],
                            class = "file-link",
                            `data-file-type` = paste0(file_type, "_tissue"),
                            files$tissue$text[i]
                        )
                    })
                )
            )
        }
    )
}

shinyServer(function(input, output, session) {
    ## The selected project
    selected_project <- reactiveVal(NULL)

    ## Filters ---------------------------------------------------------------
    search_text <- debounce(reactive(input$search), 400)

    observeEvent(input$reset, {
        updateTextInput(session, "search", value = "")
        updateSelectInput(session, "collection", selected = "")
        updateNumericInput(session, "min_samples", value = NA)
        updateNumericInput(session, "max_samples", value = NA)
    })

    filtered <- reactive({
        meta <- projects
        if (isTruthy(input$collection)) {
            meta <- meta[meta$collection == input$collection, ]
        }
        if (isTruthy(input$min_samples)) {
            meta <- meta[meta$n_samples >= input$min_samples, ]
        }
        if (isTruthy(input$max_samples)) {
            meta <- meta[meta$n_samples <= input$max_samples, ]
        }
        words <- strsplit(tolower(trimws(search_text())), "\\s+")[[1]]
        for (word in words[nzchar(words)]) {
            meta <- meta[grepl(word, meta$search_text, fixed = TRUE), ]
        }
        meta
    })

    output$n_shown <- renderText({
        n <- nrow(filtered())
        if (n == n_projects) {
            paste("All", fmt_num(n), "projects")
        } else {
            paste(fmt_num(n), "of", fmt_num(n_projects), "projects match your filters")
        }
    })

    output$downloadData <- downloadHandler(
        filename = function() {
            paste0("recount2_projects_", format(Sys.Date()), ".csv")
        },
        content = function(file) {
            meta <- filtered()
            write.csv(
                data.frame(
                    project = meta$project,
                    number_samples = meta$n_samples,
                    data_source = meta$collection,
                    abstract = meta$abstract
                ),
                file,
                row.names = FALSE
            )
        }
    )

    ## Table of projects -----------------------------------------------------
    output$metadata <- renderDT({
        meta <- filtered()
        selected <- match(isolate(selected_project()), meta$project, nomatch = 0)
        datatable(
            meta[, c("project_html", "n_samples", "abstract_short")],
            colnames = c("Project", "Samples", "Abstract"),
            rownames = FALSE,
            width = "100%",
            escape = -1, # the project column has HTML
            extensions = "Responsive",
            selection = list(
                mode = "single",
                target = "row",
                selected = if (length(selected) == 1 && selected > 0) selected
            ),
            options = list(
                pageLength = 10,
                lengthMenu = c(5, 10, 25, 50, 100),
                order = list(list(1, "desc")),
                dom = "rt<'dt-bottom'ilp>",
                autoWidth = FALSE,
                columnDefs = list(
                    list(responsivePriority = 1, targets = 0),
                    list(responsivePriority = 2, targets = 1),
                    list(responsivePriority = 3, targets = 2),
                    list(className = "dt-nowrap", targets = c(0, 1)),
                    list(className = "abstract-cell", targets = 2),
                    list(width = "70%", targets = 2)
                ),
                language = list(
                    info = "Showing _START_ to _END_ of _TOTAL_ projects",
                    infoEmpty = "No projects",
                    infoFiltered = "",
                    lengthMenu = "Show _MENU_ per page",
                    zeroRecords = "No projects match your filters. Try a different search or reset the filters.",
                    emptyTable = "No projects match your filters. Try a different search or reset the filters."
                )
            )
        ) |>
            formatRound("n_samples", digits = 0, mark = ",")
    })

    observeEvent(input$metadata_rows_selected, {
        project <- filtered()$project[input$metadata_rows_selected]
        if (length(project) == 1 && !identical(project, selected_project())) {
            selected_project(project)
            session$sendCustomMessage("scroll_to", "project-details")
            session$sendCustomMessage("track", list(
                name = "select_project",
                params = list(project = project)
            ))
        }
    })

    ## Select a project from the address of the page, such as
    ## ?project=SRP009615
    observeEvent(session$clientData$url_search, {
        query <- parseQueryString(session$clientData$url_search)
        if (!isTruthy(query$project)) {
            return()
        }
        if (query$project %in% projects$project) {
            selected_project(query$project)
            updateTextInput(session, "search", value = query$project)
        } else {
            showNotification(
                paste("Project", query$project, "was not found."),
                type = "warning"
            )
        }
    }, once = TRUE)

    current <- reactive({
        req(selected_project())
        as.list(projects[match(selected_project(), projects$project), ])
    })

    ## Keep the address of the page in sync with the selected project
    observeEvent(current(), {
        updateQueryString(paste0("?project=", current()$project), mode = "replace")
    })

    ## Project details -------------------------------------------------------
    output$project_details <- renderUI({
        if (is.null(selected_project())) {
            return(card(
                class = "empty-state",
                card_body(
                    class = "text-center py-5",
                    tags$div(class = "empty-icon", icon("table-list")),
                    tags$h2(class = "h5", "2. Get the data"),
                    tags$p(
                        class = "text-muted mb-0",
                        "Select a project by clicking a row in the table above. You will then see the R code and the links to download its data."
                    )
                )
            ))
        }

        cur <- current()
        card(
            class = "project-card",
            card_header(
                class = "d-flex flex-wrap justify-content-between align-items-center gap-2",
                tags$span(
                    class = "card-step",
                    "2. Get the data for ",
                    tags$span(class = "project-id", cur$project)
                ),
                tags$button(
                    type = "button",
                    class = "btn btn-sm btn-outline-primary copy-link-btn",
                    title = "Copy a link to this project",
                    icon("link"),
                    tags$span(class = "copy-label", "Copy link to this project")
                )
            ),
            card_body(
                tags$div(
                    class = "project-facts",
                    tags$span(
                        class = "fact",
                        icon("database"),
                        names(collection_choices)[collection_choices == cur$collection]
                    ),
                    tags$span(
                        class = "fact",
                        icon("vials"),
                        fmt_num(cur$n_samples),
                        if (cur$n_samples == 1) " sample" else " samples"
                    ),
                    ext_link(
                        tagList(
                            icon("arrow-up-right-from-square"),
                            if (cur$collection == "TCGA") "TCGA website" else "View on SRA"
                        ),
                        cur$project_url,
                        class = "fact"
                    )
                ),
                if (nzchar(cur$abstract)) {
                    tags$details(
                        class = "abstract",
                        tags$summary("Read the study abstract"),
                        tags$p(cur$abstract)
                    )
                },
                navset_underline(
                    id = "access_tabs",
                    nav_panel(
                        tagList(icon("code"), " Use R (recommended)"),
                        value = "r",
                        uiOutput("r_access")
                    ),
                    nav_panel(
                        tagList(icon("download"), " Download files"),
                        value = "files",
                        uiOutput("file_access")
                    )
                )
            )
        )
    })

    ## R code ----------------------------------------------------------------
    output$r_access <- renderUI({
        cur <- current()
        rse_code <- paste0(
            "library(\"recount\")\n\n",
            "## Download the gene counts and the sample information\n",
            "download_study(\"", cur$project, "\", type = \"rse-gene\")\n",
            "load(file.path(\"", cur$project, "\", \"rse_gene.Rdata\"))\n\n",
            "## Scale the base-pair coverage counts to read counts\n",
            "rse_gene <- scale_counts(rse_gene)\n\n",
            "## Information about each sample\n",
            "colData(rse_gene)"
        )
        tags$div(
            class = "pt-3",
            tags$p(
                "recount is an R/Bioconductor package. This code downloads the data of ",
                cur$project,
                " into a single R object (a ",
                tags$em("RangedSummarizedExperiment", .noWS = "outside"),
                ") with the counts, the information about each sample, and the information about each gene."
            ),
            tags$h3(class = "h6", "Install recount (only once)"),
            code_block(
                paste0(
                    "if (!requireNamespace(\"BiocManager\", quietly = TRUE)) {\n",
                    "    install.packages(\"BiocManager\")\n",
                    "}\n",
                    "BiocManager::install(\"recount\")"
                ),
                "install-code"
            ),
            tags$h3(class = "h6", "Download the data"),
            code_block(rse_code, "rse-code"),
            tags$ul(
                class = "small tips",
                tags$li(
                    "For the exon, exon-exon junction, transcript, or FANTOM-CAT counts, change ",
                    tags$code("type = \"rse-gene\""),
                    " to ",
                    tags$code("\"rse-exon\""),
                    ", ",
                    tags$code("\"rse-jx\""),
                    ", ",
                    tags$code("\"rse-tx\""),
                    ", or ",
                    tags$code("\"rse-fc\""),
                    ", and load the file that ",
                    tags$code("download_study()"),
                    " saves in the ",
                    cur$project,
                    " folder. For the coverage BigWig files, use ",
                    tags$code("\"samples\""),
                    " or ",
                    tags$code("\"mean\""),
                    "."
                ),
                tags$li(
                    tags$code("download_study()"),
                    " downloads version 2 of the files. Add ",
                    tags$code("version = 1"),
                    " for version 1. ",
                    tags$a(href = "#", class = "go-tab", `data-tab` = "help", "About the versions", .noWS = "after"),
                    "."
                ),
                tags$li(
                    "The gene and exon counts are the sum of the base-pair coverage, not read counts. ",
                    tags$code("scale_counts()"),
                    " scales them so they behave like read counts."
                ),
                if (cur$collection != "SRA") {
                    tags$li(
                        "The ",
                        cur$collection,
                        " files are very large. The ",
                        tags$em("Download files"),
                        " tab has the files of each tissue, which are smaller."
                    )
                }
            ),
            tags$p(
                class = "small mb-0",
                "More: ",
                ext_link("recount quick start vignette", recount_vignette_url),
                " · ",
                ext_link("recount workflow", recount_workflow_url),
                " · ",
                ext_link("recount package documentation", recount_pkgdown_url)
            )
        )
    })

    ## Files -----------------------------------------------------------------
    output$file_access <- renderUI({
        cur <- current()
        files <- project_files[[cur$project]]
        tags$div(
            class = "pt-3",
            tags$p(
                "These are the files that the R code uses, and a few more. The RangedSummarizedExperiment (RSE) files are R objects in .Rdata files; the other files are tab-separated text files. If you are not sure which version to use, use version 2. ",
                tags$a(href = "#", class = "go-tab", `data-tab` = "help", "About the files and their versions", .noWS = "after")
            ),
            layout_columns(
                col_widths = breakpoints(sm = 12, lg = c(6, 6)),
                tags$div(
                    file_group(
                        "Gene counts",
                        files$gene,
                        "gene",
                        "One row per gene and one column per sample."
                    ),
                    file_group(
                        "Exon counts",
                        files$exon,
                        "exon",
                        "One row per exon and one column per sample."
                    ),
                    file_group(
                        "Exon-exon junctions",
                        files$jx,
                        "jx",
                        "Only available if the project has at least one junction."
                    )
                ),
                tags$div(
                    file_group("Transcripts", files$tx, "tx", "Transcript quantifications by Fu et al."),
                    file_group(
                        "Sample information",
                        files$phenotype,
                        "phenotype",
                        "Information about each sample, like its SRA IDs and number of reads."
                    ),
                    file_group(
                        "Files information",
                        files$files_info,
                        "files_info",
                        "The md5sum, size, and URL of each file."
                    ),
                    file_group(
                        "FANTOM-CAT",
                        files$fc,
                        "fc",
                        "Counts for the FANTOM-CAT/recount2 annotation."
                    )
                )
            )
        )
    })
})
