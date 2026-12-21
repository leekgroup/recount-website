## The packages, data, and helper functions are in global.R

app_theme <- bs_theme(
    version = 5,
    primary = "#4100E2",
    success = "#1E9E0F",
    danger = "#D10000",
    "body-bg" = "#F5F6FA",
    base_font = font_collection(
        "system-ui",
        "-apple-system",
        "Segoe UI",
        "Roboto",
        "Helvetica Neue",
        "Arial",
        "sans-serif"
    ),
    code_font = font_collection(
        "ui-monospace",
        "SFMono-Regular",
        "Menlo",
        "Consolas",
        "monospace"
    ),
    "border-radius" = "0.5rem"
)

## One step of the "how it works" strip
how_step <- function(number, title, text) {
    tags$div(
        class = "how-step",
        tags$span(class = "how-step-number", number),
        tags$div(tags$strong(title), tags$div(class = "small text-muted", text))
    )
}

## One entry of the glossary
glossary_item <- function(term, ...) {
    accordion_panel(title = term, ...)
}

## A publication
publication <- function(authors, title, url, journal, year, doi) {
    tags$li(
        HTML(authors),
        ". ",
        ext_link(title, url),
        ". ",
        tags$em(journal, .noWS = "outside"),
        ", ",
        year,
        ". doi: ",
        doi,
        "."
    )
}

gencode_url <- "https://www.gencodegenes.org/human/release_25.html"

find_panel <- layout_sidebar(
    fillable = FALSE,
    border = FALSE,
    sidebar = sidebar(
        id = "filters",
        title = "Filter projects",
        width = 310,
        gap = "0.25rem",
        open = list(desktop = "open", mobile = "closed"),
        textInput(
            "search",
            "Search",
            placeholder = "brain, autism, SRP009615…"
        ),
        tags$div(
            class = "form-text mt-n2 mb-2",
            "Searches the project IDs and abstracts."
        ),
        selectInput("collection", "Data source", choices = collection_choices),
        tags$div(
            class = "form-text mt-n2 mb-2",
            "Where the samples come from. GTEx and TCGA also have files for each tissue."
        ),
        tags$label(class = "form-label", "Number of samples"),
        tags$div(
            class = "d-flex gap-2 samples-range",
            numericInput("min_samples", "Min", value = NA, min = 1, step = 1),
            numericInput("max_samples", "Max", value = NA, min = 1, step = 1)
        ),
        tags$div(
            class = "form-text",
            "Leave empty for no limit. A minimum of 400 shows the largest projects."
        ),
        actionButton(
            "reset",
            "Reset filters",
            icon = icon("rotate-left"),
            class = "btn-outline-secondary btn-sm"
        ),
        tags$hr(class = "my-2"),
        downloadButton(
            "downloadData",
            "Download this list (CSV)",
            class = "btn-outline-primary btn-sm"
        ),
        tags$div(
            class = "form-text",
            "A table with the projects that match your filters, with their full abstracts."
        )
    ),
    tags$div(
        class = "hero",
        tags$h1(class = "hero-title", "Find RNA-seq data in recount2"),
        tags$p(
            class = "hero-lead",
            "recount2 has uniformly processed human RNA-seq gene, exon, exon-exon junction, and transcript counts for ",
            tags$strong(fmt_num(n_projects), " projects"),
            " (studies) with ",
            tags$strong(fmt_num(n_samples), " samples", .noWS = "after"),
            ", including GTEx and TCGA. ",
            "This app helps you find a project and gives you the R code or the links to download its data. ",
            tags$a(href = "#", class = "go-tab", `data-tab` = "about", "Learn more about recount2.", .noWS = "after")
        ),
        tags$div(
            class = "alert alert-info d-flex gap-3 align-items-start py-2 recount3-note",
            role = "note",
            icon("circle-info", class = "mt-1"),
            tags$div(
                tags$strong("Looking for more data? "),
                ext_link("recount3", recount3_url),
                " is the newer version of this project, with many more samples from human, mouse, and other organisms. Find its projects with the ",
                ext_link("recount3 study explorer", recount3_explorer_url),
                "."
            )
        ),
        tags$div(
            class = "how-steps",
            how_step(
                "1",
                "Find a project",
                "Search and filter the table, then click a row."
            ),
            how_step(
                "2",
                "Pick how to get the data",
                "R code (recommended) or the links to the files."
            ),
            how_step(
                "3",
                "Analyze it",
                "Use the counts and sample information in R or your own tools."
            )
        )
    ),
    card(
        class = "projects-card",
        card_header(
            class = "d-flex flex-wrap justify-content-between align-items-center gap-2",
            tags$span(class = "card-step", "1. Find a project"),
            tags$span(class = "small text-muted", textOutput("n_shown", inline = TRUE))
        ),
        card_body(
            tags$p(
                class = "small text-muted mb-2",
                icon("hand-pointer"),
                " Click a row to select a project."
            ),
            DTOutput("metadata", height = "auto", fill = FALSE)
        )
    ),
    tags$div(id = "project-details", uiOutput("project_details"))
)

## Map of the visitors to the recount2 websites. loading = "lazy" only loads
## it when the About tab is opened.
visitors_card <- card(
    card_header("Where recount2 visitors come from"),
    card_body(
        tags$p(
            class = "text-muted",
            "The number of engaged visits to the recount2 websites (this app and the ",
            ext_link("recount R package website", recount_pkgdown_url),
            ") by country over the last 12 months, from Google Analytics. Engaged visits last longer than 10 seconds or view more than one page, which leaves out most visits from bots. ",
            ext_link("Open the full report", visitors_report_url),
            "."
        ),
        ## Drawn by www/ga-map.js: the whole report on wide screens, and its
        ## map and table stacked on narrow ones. The positions in data-parts
        ## are in pixels on the report's 1000 x 450 canvas in Data Studio.
        tags$div(
            class = "ga-map visitors-map",
            `data-src` = visitors_embed_url,
            `data-title` = "Visitors to the recount2 websites by country",
            `data-canvas` = "1000x449",
            `data-parts` = "map:15,30,552,405;table:567,30,400,405"
        )
    )
)

## R session information, to help diagnose problems with the app
session_info_card <- card(
    card_header("App information"),
    card_body(
        tags$p(
            class = "text-muted",
            "The versions of R and of the R packages that this app uses, from this R code. If you report a problem with the app, please include this information."
        ),
        code_block(session_info_code, "session-info-code"),
        tags$details(
            class = "session-info",
            tags$summary("Show the R session information"),
            code_block(session_info_text, "session-info", language = "Output")
        )
    )
)

help_panel <- tags$div(
    class = "container-lg py-3 help-page",
    tags$h1(class = "hero-title", "How to use the recount2 website"),
    layout_columns(
        col_widths = breakpoints(sm = 12, lg = c(7, 5)),
        card(
            card_header("Step by step"),
            card_body(
                tags$ol(
                    class = "steps-list",
                    tags$li(
                        tags$strong("Find a project. "),
                        "On the ",
                        tags$em("Find data"),
                        " tab, type a word in the search box (like a tissue, a disease, or a project ID) or choose a data source. Then click a row in the table to select that project."
                    ),
                    tags$li(
                        tags$strong("Get the data. "),
                        "Copy the R code (recommended) or download the files directly. If you are not sure which version of the files to use, use version 2."
                    ),
                    tags$li(
                        tags$strong("Share or save. "),
                        "The address of the page changes to point to the selected project, so you can bookmark it or share it. You can also download the list of projects that match your filters."
                    )
                ),
                tags$p(
                    class = "mb-0",
                    "New to R? The ",
                    ext_link("recount quick start vignette", recount_vignette_url),
                    " shows how to install the recount R package and download a project in a few lines of code. The ",
                    ext_link("recount workflow", recount_workflow_url),
                    " paper shows a complete analysis."
                )
            )
        ),
        card(
            card_header("Need help?"),
            card_body(
                tags$ul(
                    class = "mb-0",
                    tags$li(ext_link("recount R package documentation", recount_pkgdown_url)),
                    tags$li(
                        "Questions about the recount R package: the ",
                        ext_link("Bioconductor support website", "https://support.bioconductor.org/tag/recount"),
                        " (use the ",
                        tags$code("recount"),
                        " tag). Check ",
                        ext_link(
                            "how to ask for help for Bioconductor packages",
                            "http://lcolladotor.github.io/2017/03/06/How-to-ask-for-help-for-Bioconductor-packages/"
                        ),
                        "."
                    ),
                    tags$li(
                        "Problems with this website or with reproducing recount2: the ",
                        ext_link("recount-website issues", "https://github.com/leekgroup/recount-website/issues"),
                        "."
                    ),
                    tags$li(
                        "How to cite recount2: see the ",
                        tags$a(href = "#", class = "go-tab", `data-tab` = "about", "publications", .noWS = "after"),
                        "."
                    )
                )
            )
        )
    ),
    card(
        card_header("Glossary"),
        card_body(
            tags$p(
                class = "text-muted",
                "The words and files used in recount2 and in this app, in plain language."
            ),
            accordion(
                open = FALSE,
                multiple = TRUE,
                glossary_item(
                    "Project",
                    tags$p(
                        "A set of samples that were sequenced together, usually one study. SRA projects have IDs like SRP009615 (SRP, ERP, or DRP followed by digits). GTEx (SRP012682) and TCGA also have files for each tissue. The number of samples is the number that recount2 analyzed with ",
                        ext_link("Rail-RNA", "http://rail.bio"),
                        ", which in some exceptional cases is not all the samples of a study."
                    )
                ),
                glossary_item(
                    "Abstract",
                    tags$p(
                        "The abstract describing the study, as provided by SRA via the ",
                        ext_link("SRAdb", "https://bioconductor.org/packages/SRAdb"),
                        " Bioconductor package."
                    )
                ),
                glossary_item(
                    "RangedSummarizedExperiment (RSE)",
                    tags$p(
                        "The R object, saved in an .Rdata file, that keeps together the counts, the information about each sample (",
                        tags$code("colData()"),
                        "), and the information about each gene, exon, or junction (",
                        tags$code("rowRanges()"),
                        "). Most RNA-seq differential expression Bioconductor packages use them: the ",
                        ext_link("DESeq2", "https://bioconductor.org/packages/DESeq2"),
                        " vignette shows an analysis with them, and the ",
                        ext_link("DEFormats", "https://bioconductor.org/packages/DEFormats"),
                        " package converts them to other formats. ",
                        ext_link("SummarizedExperiment documentation", "https://bioconductor.org/packages/SummarizedExperiment"),
                        "."
                    )
                ),
                glossary_item(
                    "Gene and exon counts",
                    tags$p(
                        "The counts summarized at the gene or exon level with the ",
                        ext_link("Gencode v25", gencode_url),
                        " (GRCh38.p7, CHR) annotation, as RSE objects and as count tables (tsv files). The counts are the sum of the base-pair coverage, not the number of reads: use ",
                        tags$code("recount::scale_counts()"),
                        " to scale them to read counts. The GRanges object ",
                        tags$code("recount::recount_genes"),
                        " has the ",
                        tags$code("bp_length"),
                        " of each gene, the sum of its exon widths, where overlapping bases are counted once. The GRangesList ",
                        tags$code("recount::recount_exons"),
                        " has one element per gene with its reduced exons (version 1) or disjoint exons (version 2), which don't overlap within a gene. The version 2 gene count tables include the gene IDs as an extra column."
                    )
                ),
                glossary_item(
                    "Exon-exon junctions",
                    tags$p(
                        "The RSE object and the count table of the junctions have one row per junction, with the transcript names for the Gencode v24 junctions, the transcript names and gene IDs that match the gene and exon files, the junction class, and proposed gene IDs and symbols. They are only available if the project has at least one junction. ",
                        tags$strong("jx_cov"),
                        " is the raw junction coverage file, with the junction IDs, the sample IDs (comma-separated), and the coverage of each junction; you can match its sample IDs to the project and run accession numbers with ",
                        tags$a(href = "sample_ids.tsv", "sample_ids.tsv", .noWS = "outside"),
                        ". ",
                        tags$strong("jx_bed"),
                        " is a BED file with one entry per junction of the project; the name of each junction has its ID and its donor, acceptor, and overall transcript names from Gencode v24 (see the known issues below)."
                    )
                ),
                glossary_item(
                    "Transcripts",
                    tags$p(
                        "RSE objects with the transcript quantifications by ",
                        ext_link("Fu et al, bioRxiv, 2018", "https://www.biorxiv.org/content/10.1101/247346"),
                        ". Version 2 is from May 2018."
                    )
                ),
                glossary_item(
                    "Sample information (phenotype)",
                    tags$p(
                        "A tsv file with the information about each sample, which is also in the RSE objects: the SRA study, sample, experiment, and run IDs, the number of reads reported by SRA, the number of reads aligned by Rail-RNA and the proportion of reads that aligned, whether the sample is paired-end and whether SRA misreported it, the mapped read count, the coverage AUC, the ",
                        ext_link("SHARQ", "http://www.cs.cmu.edu/~ckingsf/sharq/"),
                        " tissue and cell type, the BioSample submission, publication, and update dates, the average read length, the GEO accession, the GEO sample title and characteristics, and the name of the coverage BigWig file."
                    )
                ),
                glossary_item(
                    "Files information",
                    tags$p(
                        "A tsv file with the names of the files of the project, their md5sum, their size in bytes, and the URL to download them. Version 2 includes the md5sum of the transcript files."
                    )
                ),
                glossary_item(
                    "FANTOM-CAT",
                    tags$p(
                        "RSE objects with the counts for the FANTOM-CAT/recount2 annotation, described by ",
                        ext_link("Imada, Sanchez et al, bioRxiv, 2019", "https://www.biorxiv.org/content/10.1101/659490v1"),
                        ". Their rowRanges() is a GRangesList with one element per gene and the exon coordinates of each gene. The md5sum and size of these files are in ",
                        ext_link("fc_rc_files_info.tsv", "https://github.com/leekgroup/recount-website/blob/master/fileinfo/fc_rc_files_info.tsv"),
                        "."
                    )
                ),
                glossary_item(
                    "Annotation",
                    tags$p(
                        "The Gencode v25 GFF3 file with the comprehensive gene annotation (CHR regions) is on the ",
                        ext_link("Gencode website", gencode_url),
                        "."
                    )
                )
            )
        )
    ),
    card(
        card_header("Versions of the files"),
        card_body(
            tags$p(
                tags$strong("Version 2 (disjoint exons, January 12, 2018). "),
                "Use it unless you need to reproduce an older analysis. The exon counts are computed from disjoint exons, so each exonic base is counted once and you can reconstruct the counts of the original exons. The version 2 transcript files were recalculated by Fu et al in May 2018."
            ),
            tags$p(
                tags$strong("Version 1 (reduced exons). "),
                "The exon counts are computed from reduced exons, so each exonic base is also counted once, but you can't reconstruct the counts of the original exons. We realized this during the peer review of the recount workflow paper and kept both versions for backward compatibility. The disjoint exon count files are larger. The gene counts didn't change between versions, except for a handful of gene symbols."
            ),
            tags$p("This R code shows the difference between reduced and disjoint exons:"),
            code_block(
                paste0(
                    "library(\"GenomicRanges\")\n",
                    "exons <- GRanges(\"seq\", IRanges(start = c(1, 1, 13), end = c(5, 8, 15)))\n\n",
                    "## 2 reduced exons: [1, 8] and [13, 15]. You can't get the counts for\n",
                    "## exons 1 or 2.\n",
                    "reduce(exons)\n\n",
                    "## 3 disjoint exons: [1, 5], [6, 8], and [13, 15]. The sum of the\n",
                    "## disjoint exons 1 and 2 is equal to exon 2.\n",
                    "disjoin(exons)"
                ),
                "exons-code"
            )
        )
    ),
    layout_columns(
        col_widths = breakpoints(sm = 12, lg = c(6, 6)),
        card(
            card_header("Known issues"),
            card_body(
                tags$ul(
                    tags$li(
                        tags$strong("Rail-RNA run on SRA data. "),
                        "Check the ",
                        ext_link("notes", "https://github.com/nellore/runs/blob/master/sra/v2/hg38/NOTES"),
                        " on why some samples were discarded, and ",
                        ext_link("this issue", "https://github.com/leekgroup/recount-website/issues/11"),
                        " with the samples with 0 reads downloaded, which are missing from the RSE files."
                    ),
                    tags$li(
                        tags$strong("Single-cell studies with pooled samples. "),
                        "Some single-cell studies, like SRP058046, sequenced more than one single cell but are only available as a pooled sample from SRA. They might not be useful for differential expression analysis, but you can use them to check if an exon-exon junction is present or if a region is expressed. Reported by ",
                        ext_link("Lukas Simon", "https://www.helmholtz-muenchen.de/icb/"),
                        "."
                    ),
                    tags$li(
                        tags$strong("The right end of the junction BED files is off by 1 base pair. "),
                        "The coordinates are the end of exon 1 + 1 and the start of exon 2 - 1 in zero-based coordinates, and should have been the end of exon 1 + 1 and the start of exon 2 to be a ",
                        ext_link("proper BED file", "https://genome.ucsc.edu/FAQ/FAQformat#format1"),
                        ". Check the ",
                        ext_link("R code we used to read them", "https://github.com/leekgroup/recount-website/blob/master/rse/create_rse.R#L341-L346"),
                        "."
                    )
                ),
                tags$p(
                    class = "mb-0",
                    "Found an issue? Please describe it at the ",
                    ext_link("recount-website issues", "https://github.com/leekgroup/recount-website/issues"),
                    ". Thank you!"
                )
            )
        ),
        card(
            card_header("Other ways to use recount2"),
            card_body(
                tags$p(
                    tags$strong("SciServer. "),
                    "Not everyone has over 8 terabytes of disk space to download all the recount2 data. With ",
                    ext_link("SciServer", "https://www.sciserver.org/"),
                    " you can use it from a Jupyter Notebook instead. The ",
                    ext_link("recount vignette", paste0(recount_vignette_url, "#accessing-recount-via-sciserver")),
                    " has the step by step instructions."
                ),
                tags$p(
                    tags$strong("Code. "),
                    "The code for analyzing the Rail-RNA output and making this website is on ",
                    ext_link("GitHub", "https://github.com/leekgroup/recount-website"),
                    "."
                ),
                tags$p(
                    class = "mb-0",
                    tags$strong("Newer data. "),
                    ext_link("recount3", recount3_url),
                    " has many more samples from human, mouse, and other organisms, processed with a newer pipeline."
                )
            )
        )
    ),
    session_info_card
)

about_panel <- tags$div(
    class = "container-lg py-3 help-page",
    tags$h1(class = "hero-title", "About recount2"),
    card(
        card_body(
            tags$p(
                tags$strong("recount2"),
                " is an online resource with RNA-seq gene and exon counts, as well as coverage BigWig files, for 2,041 different studies. It is the second generation of the ",
                ext_link("ReCount project", "http://bowtie-bio.sourceforge.net/recount/"),
                ". The raw sequencing data were processed with ",
                ext_link("Rail-RNA", "http://rail.bio"),
                " as described in the recount2 paper and in ",
                ext_link("Nellore et al, Genome Biology, 2016", "https://genomebiology.biomedcentral.com/articles/10.1186/s13059-016-1118-6"),
                ", which created the coverage BigWig files. For ease of statistical analysis, for each study we created count tables at the gene and exon levels and extracted the phenotype data, which we provide in their raw formats as well as in RangedSummarizedExperiment R objects (described in the ",
                ext_link("SummarizedExperiment", "https://bioconductor.org/packages/SummarizedExperiment"),
                " Bioconductor package). We also computed the mean coverage per study and provide it in a BigWig file, which can be used with the ",
                ext_link("derfinder", "https://bioconductor.org/packages/derfinder"),
                " Bioconductor package to perform annotation-agnostic differential expression analysis at the expressed regions-level as described in ",
                ext_link("Collado-Torres et al, Nucleic Acids Research, 2017", "https://doi.org/10.1093/nar/gkw852"),
                ". We also created the ",
                ext_link("recount", recount_bioc_url),
                " Bioconductor package, which allows you to search and download the data of a study. By taking care of several preprocessing steps and combining many datasets into one easily-accessible website, we make finding and analyzing RNA-seq data considerably more straightforward."
            ),
            tags$p(
                class = "mb-0",
                tags$strong("Contribute your data. "),
                "If you are interested in contributing your human RNA-seq data sequenced on the Illumina platform to recount2, check how to do so at ",
                ext_link("recount-contributions", "https://github.com/leekgroup/recount-contributions"),
                "."
            )
        )
    ),
    card(
        card_header("Publications"),
        card_body(
            tags$h2(class = "h6", "Main publication"),
            tags$ul(
                class = "publications",
                publication(
                    "<b>Collado-Torres L</b>, <b>Nellore A</b>, Kammers K, Ellis SE, Taub MA, Hansen KD, Jaffe AE, Langmead B, Leek JT",
                    "Reproducible RNA-seq analysis using recount2",
                    "http://www.nature.com/nbt/journal/v35/n4/full/nbt.3838.html",
                    "Nature Biotechnology",
                    2017,
                    "10.1038/nbt.3838"
                )
            ),
            tags$h2(class = "h6", "Related publications"),
            tags$ul(
                class = "publications mb-0",
                publication(
                    "<b>Nellore A</b>, Collado-Torres L, Jaffe AE, Alquicira-Hernández J, Wilks C, Pritt J, Morton J, Leek JT, Langmead B",
                    "Rail-RNA: scalable analysis of RNA-seq splicing and coverage",
                    "https://academic.oup.com/bioinformatics/article/33/24/4033/2525684",
                    "Bioinformatics",
                    2017,
                    "10.1093/bioinformatics/btw575"
                ),
                publication(
                    "<b>Nellore A</b>, Wilks C, Hansen KD, Leek JT, Langmead B",
                    "Rail-dbGaP: analyzing dbGaP-protected data in the cloud with Amazon Elastic MapReduce",
                    "https://academic.oup.com/bioinformatics/article/32/16/2551/1743271",
                    "Bioinformatics",
                    2016,
                    "10.1093/bioinformatics/btw177"
                ),
                publication(
                    "<b>Nellore A</b>, Jaffe AE, Fortin JP, Alquicira-Hernández J, Collado-Torres L, Wang S, Phillips RA, Karbhari N, Hansen KD, Langmead B, Leek JT",
                    "Human splicing diversity and the extent of unannotated splice junctions across human RNA-seq samples on the Sequence Read Archive",
                    "https://genomebiology.biomedcentral.com/articles/10.1186/s13059-016-1118-6",
                    "Genome Biology",
                    2016,
                    "10.1186/s13059-016-1118-6"
                ),
                publication(
                    "<b>Ellis SE</b>, Collado-Torres L, Jaffe AE, Leek JT",
                    "Improving the value of public RNA-seq expression data by phenotype prediction",
                    "https://doi.org/10.1093/nar/gky102",
                    "Nucleic Acids Research",
                    2018,
                    "10.1093/nar/gky102"
                ),
                publication(
                    "<b>Collado-Torres L</b>, Nellore A, Jaffe AE",
                    "recount workflow: Accessing over 70,000 human RNA-seq samples with Bioconductor",
                    "https://f1000research.com/articles/6-1558/v1",
                    "F1000Research",
                    2017,
                    "10.12688/f1000research.12223.1"
                ),
                publication(
                    "<b>Wilks C</b>, Gaddipati P, Nellore A, Langmead B",
                    "Snaptron: querying splicing patterns across tens of thousands of RNA-seq samples",
                    "https://academic.oup.com/bioinformatics/article/34/1/114/4101942",
                    "Bioinformatics",
                    2018,
                    "10.1093/bioinformatics/btx547"
                ),
                publication(
                    "<b>Fu J</b>, Kammers K, Nellore A, Collado-Torres L, Leek JT, Taub MA",
                    "RNA-seq transcript quantification from reduced-representation data in recount2",
                    "https://www.biorxiv.org/content/early/2018/05/25/247346",
                    "bioRxiv",
                    2018,
                    "10.1101/247346"
                ),
                publication(
                    "<b>Kuri-Magaña H</b>, Collado-Torres L, Jaffe AE, Valdovinos-Torres H, Ovilla-Muñoz M, Téllez-Sosa JM, Bonifaz-Alfonzo LC, Martínez-Barnetche J",
                    "Non-coding Class Switch Recombination-Related Transcription in Human Normal and Pathological Immune Responses",
                    "https://www.frontiersin.org/articles/10.3389/fimmu.2018.02679/full",
                    "Front. Immunol.",
                    2018,
                    "10.3389/fimmu.2018.02679"
                ),
                publication(
                    "<b>Ling JP</b>, Wilks C, Charles R, Ghosh D, Liang L, Santiago CP, Pang B, Venkataraman A, Clark BS, Nellore A, Langmead B, Blackshaw S",
                    "ASCOT identifies key regulators of neuronal subtype-specific splicing",
                    "https://www.biorxiv.org/content/10.1101/501882v1",
                    "bioRxiv",
                    2018,
                    "10.1101/384172"
                ),
                publication(
                    "<b>Madugundu AK</b>, Na CH, Nirujogi RS, Renuse S, Kim KP, Burns KH, Wilks C, Langmead B, Ellis SE, Collado-Torres L, Halushka MK, Kim M-S, Pandey A",
                    "Integrated transcriptomic and proteomic analysis of primary human umbilical vein endothelial cells",
                    "https://onlinelibrary.wiley.com/doi/10.1002/pmic.201800315",
                    "Proteomics",
                    2019,
                    "10.1002/pmic.201800315"
                ),
                publication(
                    "<b>Razmara A</b>, Ellis SE, Sokolowski DJ, Davis S, Wilson MD, Leek JT, Jaffe AE, Collado-Torres L",
                    "recount-brain: a curated repository of human brain RNA-seq datasets metadata",
                    "https://www.biorxiv.org/content/10.1101/618025v1",
                    "bioRxiv",
                    2019,
                    "10.1101/618025"
                ),
                publication(
                    "<b>Imada EL</b>, <b>Sanchez DF</b>, Collado-Torres L, Wilks C, Matam T, Dinalankara W, Stupnikov A, Lobo-Pereira F, Yip CW, Yasuzawa K, Kondo N, Itoh M, Suzuki H, Kasukawa T, Hon CC, de Hoon H, Shin JW, Carninci P, FANTOM consortium, Jaffe AE, Leek JT, Favorov A, Franco GR, Langmead B, Marchionni L",
                    "Recounting the FANTOM Cage Associated Transcriptome",
                    "https://www.biorxiv.org/content/10.1101/659490v1",
                    "bioRxiv",
                    2019,
                    "10.1101/659490"
                )
            )
        )
    ),
    layout_columns(
        col_widths = breakpoints(sm = 12, lg = c(5, 7)),
        card(
            card_header("Authors"),
            card_body(
                tags$ul(
                    class = "mb-0",
                    tags$li(ext_link("Leonardo Collado-Torres", "http://lcolladotor.github.io/about.html")),
                    tags$li(ext_link("Abhinav Nellore", "http://nellore.bio/")),
                    tags$li(ext_link("Kai Kammers", "http://www.biostat.jhsph.edu/~kkammers/index.html")),
                    tags$li(ext_link("Shannon E Ellis", "http://jtleek.com/people/")),
                    tags$li(ext_link("Margaret A Taub", "http://biostat.jhsph.edu/~mtaub/About.html")),
                    tags$li(ext_link("Kasper D Hansen", "http://www.hansenlab.org/")),
                    tags$li(ext_link("Andrew E Jaffe", "http://aejaffe.com/")),
                    tags$li(ext_link("Ben Langmead", "http://www.cs.jhu.edu/~langmea/")),
                    tags$li(ext_link("Jeff Leek", "http://jtleek.com/"))
                )
            )
        ),
        card(
            card_header("License and acknowledgements"),
            card_body(
                tags$p(
                    "The data in ",
                    tags$strong("recount2"),
                    " are licensed under CC BY 4.0. The legal text is ",
                    tags$a(href = "LICENSE.txt", "here", .noWS = "outside"),
                    "."
                ),
                tags$p(
                    "This research was supported by NIH R01 GM105705. LCT was supported by Consejo Nacional de Ciencia y Tecnología México 351535. LCT and AEJ were supported by NIH 1R21MH109956-01. Amazon Web Services experiments were supported by AWS in Education research grants. Storage costs on S3 for TCGA runs were partially covered by a grant from Seven Bridges Genomics for use of the Cancer Genomics Cloud."
                ),
                tags$p(
                    class = "mb-0",
                    tags$strong("recount2"),
                    " is hosted on ",
                    ext_link("SciServer", "https://www.sciserver.org/"),
                    ", a collaborative research environment for large-scale data-driven science. It is being developed at, and administered by, the ",
                    ext_link("Institute for Data Intensive Engineering and Science (IDIES)", "https://idies.jhu.edu/"),
                    " at Johns Hopkins University. SciServer is funded by the National Science Foundation Award ACI-1261715."
                )
            )
        )
    ),
    visitors_card
)

page_navbar(
    id = "nav",
    title = tags$span(
        class = "d-flex align-items-center gap-2",
        tags$img(src = "recount2-logo.png", alt = "recount2", class = "brand-logo")
    ),
    window_title = "recount2: analysis-ready RNA-seq gene and exon counts",
    theme = app_theme,
    fillable = FALSE,
    navbar_options = navbar_options(bg = "#FFFFFF", theme = "light"),
    header = tags$head(
        ## No favicon.ico: shinyapps.io replaces any app file with that name
        ## with its own icon, which browsers would then show
        tags$link(rel = "icon", type = "image/svg+xml", href = "favicon.svg"),
        tags$link(rel = "icon", type = "image/png", sizes = "32x32", href = "favicon-32x32.png"),
        tags$link(rel = "apple-touch-icon", href = "apple-touch-icon.png"),
        tags$meta(
            name = "description",
            content = "Find recount2 RNA-seq projects and get the R code or the links to download their gene, exon, junction, and transcript counts."
        ),
        tags$script(src = "google-analytics.js"),
        tags$link(rel = "stylesheet", href = "styles.css"),
        tags$script(src = "app.js"),
        tags$script(src = "ga-map.js")
    ),
    nav_panel("Find data", value = "find", icon = icon("magnifying-glass"), find_panel),
    nav_panel("Help", value = "help", icon = icon("circle-question"), help_panel),
    nav_panel("About", value = "about", icon = icon("circle-info"), about_panel),
    nav_spacer(),
    nav_item(ext_link(
        tagList(icon("book"), " recount package"),
        recount_pkgdown_url,
        class = "nav-link"
    )),
    nav_item(ext_link(
        tagList(icon("github"), " GitHub"),
        "https://github.com/leekgroup/recount-website",
        class = "nav-link"
    ))
)
