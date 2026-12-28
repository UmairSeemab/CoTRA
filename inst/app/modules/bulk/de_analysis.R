cotra_pair_design <- function(info, meta = NULL, vars = character(), continuous = character()) {
  ids <- as.character(info$Sample)
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids))
    stop("Check for missing or duplicate sample IDs in the groups.")
  g <- info$Group
  if (!is.factor(g) || nlevels(g) != 2 || anyNA(g) || any(table(g) == 0))
    stop("Select two nonempty groups.")
  d <- data.frame(group = g, row.names = ids)
  if (!is.null(meta)) {
    if (anyDuplicated(names(meta)) || !"Sample" %in% names(meta))
      stop("Use unique headers and a Sample column.")
    key <- trimws(as.character(meta[["Sample"]]))
    if (anyNA(key) || any(!nzchar(key)) || anyDuplicated(key))
      stop("Metadata sample IDs must be unique and nonempty.")
    if (!all(ids %in% key)) stop("Missing metadata for ", paste(setdiff(ids,key), collapse=", "))
    if (!length(vars) || !all(vars %in% names(meta)) ||
        any(!grepl("^[A-Za-z][A-Za-z0-9_]*$", vars)) ||
        any(make.names(vars) != vars) || any(tolower(vars) %in% c("group","condition","sample")))
      stop("Choose covariates with simple, valid R names. Groups come from CoTRA.")
    for (v in vars) {
      z <- trimws(as.character(meta[[v]][match(ids,key)]))
      if (anyNA(z) || any(!nzchar(z))) stop("Missing values in ",v)
      if (v %in% continuous) {
        z <- suppressWarnings(as.numeric(z))
        if (any(!is.finite(z))) stop("Invalid numeric value in ",v)
      } else z <- factor(z)
      if (length(unique(z)) < 2) stop("No variation in ",v)
      d[[v]] <- z
    }
  } else vars <- character()
  f <- stats::reformulate(c(vars,"group"),env=baseenv())
  x <- stats::model.matrix(f,d,contrasts.arg=list(group="contr.treatment"))
  if (qr(x)$rank < ncol(x)) stop("Confounded or redundant terms. Remove a covariate.")
  if (nrow(x) <= ncol(x)) stop("No residual degrees of freedom. Reduce the model.")
  k <- which(attr(x,"assign") == length(vars)+1L)
  stopifnot(length(k)==1L, all(x[,k] == as.integer(g==levels(g)[2])))
  list(data=d, formula=f, matrix=x, coef=k)
}

# ==========================================================
# modules/bulk/de_analysis.R
# Differential expression analysis using grouped samples only
# Supports DESeq2 and edgeR
# Includes help section, result downloads, PDF/SVG plot downloads
# Species selection added
# Comparison group auto updates when reference changes
# Expandable interpretation sections added
# ==========================================================

suppressPackageStartupMessages({
  library(shiny)
  library(shinyjs)
  library(plotly)
  library(DT)
  library(htmlwidgets)
  library(webshot2)
})

mod_bulk_de_ui <- function(id) {
  ns <- NS(id)
  
  tagList(
    shinyjs::useShinyjs(),
    
    actionButton(ns("help_toggle"), icon("question-circle"), class = "btn btn-info btn-sm"),
    
    shinyjs::hidden(
      div(
        id = ns("help_box"),
        style = "border:1px solid #d9d9d9; padding:12px; margin-top:10px; border-radius:6px; background:#f7f7f7;",
        
        h4("Step-by-Step Guide"),
        
        h5("1. Define groups first"),
        p("Create experimental groups in the groups module before running differential expression analysis. Only samples assigned to groups are used here."),
        
        h5("2. Select analysis method"),
        p("Choose DESeq2 or edgeR. Both methods use raw count data and require grouped samples."),
        
        h5("2a. Select species"),
        p("Choose the organism for downstream compatibility with annotation and enrichment steps. Mouse is selected by default."),
        
        h5("3. Choose comparison groups"),
        p("Select one reference group and one comparison group. The analysis estimates differential expression for the comparison group relative to the reference group."),
        
        h5("4. Run analysis"),
        p("Click Run DE analysis to calculate log2 fold changes, adjusted p values, and significance statistics for all genes."),
        
        h5("5. Adjust significance thresholds"),
        p("Use the adjusted p value cutoff and absolute log2 fold change cutoff to filter significant genes."),
        
        h5("6. Explore results"),
        p("The volcano plot, MA plot, PCA, heatmap, and result tables help inspect significant genes and sample separation between selected groups."),
        
        h5("7. Search and download"),
        p("Use the gene search box to filter by gene name. Download tables or export plots as PDF or SVG.")
      )
    ),
    
    br(),
    
    fluidRow(
      column(
        3,
        selectInput(
          ns("species"),
          "Species",
          choices = c("Mouse" = "mouse", "Human" = "human", "Rat" = "rat"),
          selected = "mouse"
        )
      ),
      column(
        3,
        selectInput(
          ns("method"),
          "DE method",
          choices = c("DESeq2", "edgeR"),
          selected = "DESeq2"
        )
      ),
      column(3, uiOutput(ns("ref_group_ui"))),
      column(3, uiOutput(ns("comp_group_ui")))
    ),
    checkboxInput(ns("adjust"), "Adjust for covariates", FALSE),
    conditionalPanel(condition="input.adjust", ns=ns,
      helpText("Keep group assignments in CoTRA. Upload one row per sample with Sample and covariate columns. Terms are categorical unless marked continuous. Only the two selected groups are fitted."),
      fileInput(ns("cov_file"),"Sample metadata CSV",accept=".csv"),
      uiOutput(ns("cov_choices"))
    ),
    verbatimTextOutput(ns("design_preview")),
    
    br(),
    
    fluidRow(
      column(
        3,
        actionButton(
          ns("run_de"),
          "Run DE analysis",
          class = "btn btn-primary"
        )
      ),
      column(
        3,
        sliderInput(
          ns("p_cut_slider"),
          "Adjusted p cutoff",
          min = 0,
          max = 1,
          value = 0.05,
          step = 0.005
        ),
        numericInput(
          ns("p_cut_num"),
          NULL,
          value = 0.05,
          min = 0,
          max = 1,
          step = 0.001
        )
      ),
      column(
        3,
        sliderInput(
          ns("fc_cut_slider"),
          "Absolute log2FC cutoff",
          min = 0,
          max = 5,
          value = 1,
          step = 0.1
        ),
        numericInput(
          ns("fc_cut_num"),
          NULL,
          value = 1,
          min = 0,
          max = 5,
          step = 0.01
        )
      ),
      column(
        3,
        textInput(
          ns("gene_search"),
          "Search gene",
          value = ""
        ),
        br(),
        verbatimTextOutput(ns("status"))
      )
    ),
    
    hr(),
    
    fluidRow(
      column(
        4,
        downloadButton(
          ns("download_csv"),
          "Download filtered DE (CSV)",
          class = "btn btn-success"
        )
      ),
      column(
        4,
        downloadButton(
          ns("download_all_csv"),
          "Download all DE results (CSV)",
          class = "btn btn-default"
        )
      )
    ),
    
    hr(),
    
    tabsetPanel(
      tabPanel(
        "Volcano Plot",
        br(),
        fluidRow(
          column(3, downloadButton(ns("download_volcano_pdf"), "Download PDF")),
          column(3, downloadButton(ns("download_volcano_svg"), "Download SVG"))
        ),
        br(),
        plotly::plotlyOutput(ns("volcano"), height = "550px"),
        br(),
        uiOutput(ns("volcano_interpretation_ui"))
      ),
      
      tabPanel(
        "MA Plot",
        br(),
        fluidRow(
          column(3, downloadButton(ns("download_ma_pdf"), "Download PDF")),
          column(3, downloadButton(ns("download_ma_svg"), "Download SVG"))
        ),
        br(),
        plotly::plotlyOutput(ns("ma_plot"), height = "550px"),
        br(),
        uiOutput(ns("ma_interpretation_ui"))
      ),
      
      tabPanel(
        "PCA of significant genes",
        br(),
        fluidRow(
          column(3, downloadButton(ns("download_pca_pdf"), "Download PDF")),
          column(3, downloadButton(ns("download_pca_svg"), "Download SVG"))
        ),
        br(),
        plotly::plotlyOutput(ns("pca_de"), height = "550px"),
        br(),
        uiOutput(ns("pca_interpretation_ui"))
      ),
      
      tabPanel(
        "Heatmap of significant genes",
        br(),
        numericInput(
          ns("n_genes_heat"),
          "Max genes in heatmap",
          value = 50,
          min = 10,
          max = 200,
          step = 10
        ),
        fluidRow(
          column(3, downloadButton(ns("download_heatmap_pdf"), "Download PDF")),
          column(3, downloadButton(ns("download_heatmap_svg"), "Download SVG"))
        ),
        br(),
        plotly::plotlyOutput(ns("heatmap"), height = "700px"),
        br(),
        uiOutput(ns("heatmap_interpretation_ui"))
      ),
      
      tabPanel(
        "DE Tables",
        br(),
        uiOutput(ns("table_interpretation_ui")),
        br(),
        tabsetPanel(
          tabPanel("All filtered", DT::DTOutput(ns("table_sig"))),
          tabPanel("Upregulated", DT::DTOutput(ns("table_up"))),
          tabPanel("Downregulated", DT::DTOutput(ns("table_down"))),
          tabPanel("All genes", DT::DTOutput(ns("table_all")))
        )
      )
    )
  )
}

mod_bulk_de_server <- function(id, bulk_data, groups) {
  moduleServer(id, function(input, output, session) {
    
    ns <- session$ns
    
    rv <- reactiveValues(
      results = NULL,
      metadata = NULL
    )
    
    observeEvent(input$help_toggle, {
      shinyjs::toggle(id = "help_box", anim = TRUE)
    })
    
    observeEvent(input$volcano_interp_toggle, {
      shinyjs::toggle(id = "volcano_interp_body", anim = TRUE)
    })
    
    observeEvent(input$ma_interp_toggle, {
      shinyjs::toggle(id = "ma_interp_body", anim = TRUE)
    })
    
    observeEvent(input$pca_interp_toggle, {
      shinyjs::toggle(id = "pca_interp_body", anim = TRUE)
    })
    
    observeEvent(input$heatmap_interp_toggle, {
      shinyjs::toggle(id = "heatmap_interp_body", anim = TRUE)
    })
    
    observeEvent(input$table_interp_toggle, {
      shinyjs::toggle(id = "table_interp_body", anim = TRUE)
    })
    
    interpretation_box <- function(title, body_id, button_id, content) {
      tags$div(
        style = "border:1px solid #cfd8dc; border-radius:4px; margin-top:10px; background:white; overflow:hidden; box-shadow:0 1px 2px rgba(0,0,0,0.08);",
        
        tags$div(
          style = "background:#1aa3b0; color:white; padding:9px 14px; display:flex; align-items:center; justify-content:space-between;",
          
          tags$span(
            icon("info-circle"),
            title
          ),
          
          actionButton(
            ns(button_id),
            label = NULL,
            icon = icon("minus"),
            class = "btn btn-xs",
            style = "background:#147f8a; color:white; border:1px solid #0f6c75; padding:2px 8px;"
          )
        ),
        
        div(
          id = ns(body_id),
          style = "padding:16px 18px; color:#111; background:white;",
          content
        )
      )
    }
    
    output$volcano_interpretation_ui <- renderUI({
      interpretation_box(
        title = "Interpretation: Volcano plot",
        body_id = "volcano_interp_body",
        button_id = "volcano_interp_toggle",
        content = tagList(
          h4("How to interpret the volcano plot"),
          p("The volcano plot shows both effect size and statistical significance for each gene."),
          h4("What to look for"),
          tags$ul(
            tags$li("Each point represents one gene."),
            tags$li("The x-axis shows log2 fold change."),
            tags$li("Genes on the right are higher in the comparison group."),
            tags$li("Genes on the left are higher in the reference group."),
            tags$li("The y-axis shows minus log10 adjusted p value. Higher points are more statistically significant.")
          ),
          h4("Good result"),
          p("Strong candidate genes appear far from zero on the x-axis and high on the y-axis."),
          h4("Main caution"),
          p("Genes with large fold change but weak adjusted p values should be interpreted carefully, especially with small sample size."),
          h4("Recommended next step"),
          p("Use the significant genes for functional enrichment, pathway analysis, or focused biological interpretation.")
        )
      )
    })
    
    output$ma_interpretation_ui <- renderUI({
      interpretation_box(
        title = "Interpretation: MA plot",
        body_id = "ma_interp_body",
        button_id = "ma_interp_toggle",
        content = tagList(
          h4("How to interpret the MA plot"),
          p("The MA plot shows gene expression change in relation to average expression level."),
          h4("What to look for"),
          tags$ul(
            tags$li("Each point represents one gene."),
            tags$li("The x-axis shows mean expression."),
            tags$li("The y-axis shows log2 fold change."),
            tags$li("Genes above zero are higher in the comparison group."),
            tags$li("Genes below zero are higher in the reference group.")
          ),
          h4("Good result"),
          p("Significant genes with strong fold changes are visible away from the zero line."),
          h4("Main caution"),
          p("Low-expression genes can show unstable fold changes. Interpret them with care."),
          h4("Recommended next step"),
          p("Check whether key significant genes have enough expression to support reliable interpretation.")
        )
      )
    })
    
    output$pca_interpretation_ui <- renderUI({
      interpretation_box(
        title = "Interpretation: PCA of significant genes",
        body_id = "pca_interp_body",
        button_id = "pca_interp_toggle",
        content = tagList(
          h4("How to interpret PCA of significant genes"),
          p("This PCA shows whether samples separate using only genes that pass the current DE thresholds."),
          h4("What to look for"),
          tags$ul(
            tags$li("Each point represents one sample."),
            tags$li("Samples close together have similar expression patterns among significant genes."),
            tags$li("Clear group separation supports a strong transcriptional difference."),
            tags$li("Mixed samples suggest weaker group structure or higher within-group variation.")
          ),
          h4("Good result"),
          p("Samples from the same group cluster together and separate from the other group."),
          h4("Main caution"),
          p("This plot uses significant genes selected from the same comparison, so it can look stronger than an unbiased PCA."),
          h4("Recommended next step"),
          p("Use this plot as a visual summary, but confirm group structure with QC PCA and biological validation.")
        )
      )
    })
    
    output$heatmap_interpretation_ui <- renderUI({
      interpretation_box(
        title = "Interpretation: Heatmap of significant genes",
        body_id = "heatmap_interp_body",
        button_id = "heatmap_interp_toggle",
        content = tagList(
          h4("How to interpret the heatmap"),
          p("The heatmap shows expression patterns of significant genes across samples."),
          h4("What to look for"),
          tags$ul(
            tags$li("Rows represent genes."),
            tags$li("Columns represent samples."),
            tags$li("Color shows relative expression after scaling by gene."),
            tags$li("Genes with similar expression patterns cluster together."),
            tags$li("Samples with similar expression profiles cluster together.")
          ),
          h4("Good result"),
          p("Samples from the same group cluster together and show consistent gene expression patterns."),
          h4("Main caution"),
          p("Heatmap colors show relative expression, not raw expression. A strong color does not always mean high absolute expression."),
          h4("Recommended next step"),
          p("Inspect top gene clusters and connect them to pathways, known markers, or disease biology.")
        )
      )
    })
    
    output$table_interpretation_ui <- renderUI({
      interpretation_box(
        title = "Interpretation: DE result tables",
        body_id = "table_interp_body",
        button_id = "table_interp_toggle",
        content = tagList(
          h4("How to interpret DE tables"),
          p("The tables list genes tested for differential expression between the selected groups."),
          h4("Important columns"),
          tags$ul(
            tags$li("gene: gene identifier or gene symbol."),
            tags$li("baseMean: average expression level across samples."),
            tags$li("lfc: log2 fold change between comparison and reference group."),
            tags$li("pvalue: raw statistical p value."),
            tags$li("padj: adjusted p value corrected for multiple testing."),
            tags$li("significant: whether the gene passes the selected thresholds.")
          ),
          h4("Direction of change"),
          p("Positive log2FC means the gene is higher in the comparison group. Negative log2FC means the gene is higher in the reference group."),
          h4("Main caution"),
          p("Adjusted p value is more reliable than raw p value for genome-wide analysis."),
          h4("Recommended next step"),
          p("Download filtered, upregulated, and downregulated genes for annotation and enrichment analysis.")
        )
      )
    })
    
    apply_gene_search <- function(df, query) {
      if (is.null(df)) return(NULL)
      if (is.null(query) || trimws(query) == "") return(df)
      
      idx <- grepl(trimws(query), df$gene, ignore.case = TRUE)
      df[idx, , drop = FALSE]
    }
    
    format_extreme_de_pvalues <- function(df, digits = 3) {
      if (is.null(df) || !is.data.frame(df) || nrow(df) == 0) {
        return(df)
      }
      
      out <- df
      
      if ("pvalue" %in% names(out)) {
        p <- suppressWarnings(as.numeric(out$pvalue))
        p_display <- rep(NA_character_, length(p))
        p_display[is.na(p)] <- "NA"
        
        idx_nonzero <- !is.na(p) & p > 0
        p_display[idx_nonzero] <- formatC(
          p[idx_nonzero],
          format = "e",
          digits = digits
        )
        
        idx_zero <- !is.na(p) & p == 0
        
        if (any(idx_zero)) {
          if ("stat" %in% names(out)) {
            z <- abs(suppressWarnings(as.numeric(out$stat[idx_zero])))
            
            log_p <- log(2) + pnorm(
              z,
              lower.tail = FALSE,
              log.p = TRUE
            )
            
            log10_p <- log_p / log(10)
            exponent <- floor(log10_p)
            mantissa <- exp(log_p - exponent * log(10))
            
            formatted <- rep("<1e-300", sum(idx_zero))
            ok <- is.finite(log_p) & is.finite(mantissa) & is.finite(exponent)
            
            formatted[ok] <- paste0(
              formatC(
                mantissa[ok],
                format = "f",
                digits = max(1, digits - 1)
              ),
              "e",
              exponent[ok]
            )
            
            p_display[idx_zero] <- formatted
          } else {
            p_display[idx_zero] <- "<1e-300"
          }
        }
        
        out$pvalue <- p_display
      }
      
      if ("padj" %in% names(out)) {
        padj <- suppressWarnings(as.numeric(out$padj))
        padj_display <- rep(NA_character_, length(padj))
        padj_display[is.na(padj)] <- "NA"
        
        idx_nonzero <- !is.na(padj) & padj > 0
        padj_display[idx_nonzero] <- formatC(
          padj[idx_nonzero],
          format = "e",
          digits = digits
        )
        
        idx_zero <- !is.na(padj) & padj == 0
        padj_display[idx_zero] <- "<1e-300"
        
        out$padj <- padj_display
      }
      
      out
    }
    
    safe_filename <- function(x) {
      x <- gsub("[^A-Za-z0-9_\\-]+", "_", x)
      x <- gsub("_+", "_", x)
      x
    }
    
    export_plotly_widget <- function(p, file, width = 1100, height = 800) {
      tmp_html <- tempfile(fileext = ".html")
      
      htmlwidgets::saveWidget(
        widget = p,
        file = tmp_html,
        selfcontained = TRUE
      )
      
      webshot2::webshot(
        url = tmp_html,
        file = file,
        vwidth = width,
        vheight = height
      )
    }
    
    p_cut <- reactive({
      v <- input$p_cut_num
      if (is.null(v) || is.na(v)) return(0.05)
      max(0, min(1, v))
    })
    
    fc_cut <- reactive({
      v <- input$fc_cut_num
      if (is.null(v) || is.na(v)) return(1)
      max(0, min(5, v))
    })
    
    observeEvent(input$p_cut_slider, {
      updateNumericInput(session, "p_cut_num", value = input$p_cut_slider)
    }, ignoreInit = TRUE)
    
    observeEvent(input$p_cut_num, {
      updateSliderInput(session, "p_cut_slider", value = p_cut())
    }, ignoreInit = TRUE)
    
    observeEvent(input$fc_cut_slider, {
      updateNumericInput(session, "fc_cut_num", value = input$fc_cut_slider)
    }, ignoreInit = TRUE)
    
    observeEvent(input$fc_cut_num, {
      updateSliderInput(session, "fc_cut_slider", value = fc_cut())
    }, ignoreInit = TRUE)
    
    groups_df <- reactive({
      req(groups$groups())
      groups$groups()
    })
    
    available_groups <- reactive({
      df <- groups_df()
      
      if (is.null(df) || nrow(df) == 0) {
        return(character(0))
      }
      
      unique(trimws(df$Group))
    })
    
    output$ref_group_ui <- renderUI({
      grps <- available_groups()
      
      selectInput(
        ns("ref_group"),
        "Reference group",
        choices = grps,
        selected = if (length(grps) >= 1) grps[1] else NULL
      )
    })
    
    output$comp_group_ui <- renderUI({
      grps <- available_groups()
      default_comp <- NULL
      
      if (length(grps) >= 2) {
        if (!is.null(input$ref_group) && input$ref_group %in% grps) {
          other_grps <- setdiff(grps, input$ref_group)
          default_comp <- other_grps[1]
        } else {
          default_comp <- grps[2]
        }
      }
      
      selectInput(
        ns("comp_group"),
        "Comparison group",
        choices = grps,
        selected = default_comp
      )
    })
    
    observeEvent(input$ref_group, {
      grps <- available_groups()
      req(length(grps) >= 2)
      
      other_grps <- setdiff(grps, input$ref_group)
      new_comp <- if (length(other_grps) > 0) other_grps[1] else NULL
      
      updateSelectInput(
        session,
        "comp_group",
        choices = grps,
        selected = new_comp
      )
    }, ignoreInit = TRUE)
    
    grouped_sample_map <- reactive({
      df <- groups_df()
      req(nrow(df) > 0)
      
      out <- do.call(
        rbind,
        lapply(seq_len(nrow(df)), function(i) {
          smp <- trimws(unlist(strsplit(df$Samples[i], ";")))
          smp <- smp[nzchar(smp)]
          
          if (length(smp) == 0) {
            return(NULL)
          }
          
          data.frame(
            Sample = smp,
            Group = trimws(df$Group[i]),
            stringsAsFactors = FALSE
          )
        })
      )
      
      validate(need(!anyDuplicated(out$Sample), "Assign each sample to only one group."))
      rownames(out) <- out$Sample
      out
    })
    
    grouped_norm_matrix <- reactive({
      mat <- bulk_data$final()
      req(mat)
      
      smap <- grouped_sample_map()
      keep <- intersect(colnames(mat), smap$Sample)
      
      validate(
        need(length(keep) >= 2, "At least two grouped samples are required for DE analysis.")
      )
      
      mat[, keep, drop = FALSE]
    })
    
    grouped_raw_matrix <- reactive({
      mat <- bulk_data$raw()
      req(mat)
      
      smap <- grouped_sample_map()
      keep <- intersect(colnames(mat), smap$Sample)
      
      validate(
        need(length(keep) >= 2, "At least two grouped samples are required for DE analysis.")
      )
      
      mat[, keep, drop = FALSE]
    })
    
    comparison_data <- reactive({
      req(input$ref_group, input$comp_group)
      
      validate(
        need(input$ref_group != input$comp_group, "Choose two different groups for comparison.")
      )
      
      smap <- grouped_sample_map()
      
      sel <- smap$Group %in% c(input$ref_group, input$comp_group)
      smap2 <- smap[sel, , drop = FALSE]
      
      validate(
        need(nrow(smap2) >= 2, "Selected groups do not contain enough samples."),
        need(sum(smap2$Group == input$ref_group) >= 1, "Reference group has no samples."),
        need(sum(smap2$Group == input$comp_group) >= 1, "Comparison group has no samples.")
      )
      
      raw_mat <- grouped_raw_matrix()[, smap2$Sample, drop = FALSE]
      norm_mat <- grouped_norm_matrix()[, smap2$Sample, drop = FALSE]
      
      smap2$Group <- factor(
        smap2$Group,
        levels = c(input$ref_group, input$comp_group)
      )
      
      list(
        raw = raw_mat,
        norm = norm_mat,
        sample_info = smap2
      )
    })
    
    cov_data <- reactive({
      req(input$cov_file)
      read.csv(input$cov_file$datapath, colClasses="character", check.names=FALSE,
               row.names=NULL, stringsAsFactors=FALSE, fileEncoding="UTF-8-BOM")
    })
    output$cov_choices <- renderUI({
      choices <- names(cov_data())
      choices <- choices[!tolower(choices) %in% c("sample","group","condition")]
      tagList(
        checkboxGroupInput(ns("cov_vars"),"Adjust for", choices),
        checkboxGroupInput(ns("cov_numeric"),"Treat as continuous (selected terms only)", choices)
      )
    })
    pair_design <- reactive({
      info <- comparison_data()$sample_info
      if (!isTRUE(input$adjust)) return(cotra_pair_design(info))
      if (is.null(input$cov_file)) stop("Upload a metadata CSV.")
      cotra_pair_design(info,cov_data(),input$cov_vars,input$cov_numeric)
    })
    output$design_preview <- renderText({
      tryCatch({
        z <- pair_design()
        paste(deparse(z$formula), "|", nrow(z$matrix), "samples | residual df",
              nrow(z$matrix)-ncol(z$matrix), "|", input$comp_group,"vs",input$ref_group)
      },error=function(e) conditionMessage(e))
    })
    observeEvent(list(comparison_data(), input$method, input$adjust, input$cov_file,
                      input$cov_vars, input$cov_numeric, input$species), {
      if (!is.null(rv$results)) {
        rv$results <- NULL
        rv$metadata <- NULL
        output$status <- renderText("Design or input changed. Run DE analysis again.")
      }
    }, ignoreInit=TRUE, priority=100)
    observeEvent(input$run_de, {
      model <- tryCatch(pair_design(), error=function(e) {
        showNotification(conditionMessage(e),type="error")
        NULL
      })
      req(model)
      req(comparison_data())
      
      dat <- comparison_data()
      
      raw_mat <- dat$raw
      norm_mat <- dat$norm
      sample_info <- dat$sample_info
      
      validate(
        need(ncol(raw_mat) >= 2, "At least two grouped samples are required."),
        need(length(unique(sample_info$Group)) == 2, "Exactly two groups are required for DE analysis."),
        need(all(sample_info$Sample == colnames(raw_mat)), "Sample order mismatch detected."),
        need(sum(sample_info$Group == input$ref_group) >= 1, "Reference group has no samples."),
        need(sum(sample_info$Group == input$comp_group) >= 1, "Comparison group has no samples.")
      )
      
      output$status <- renderText("Running differential expression analysis...")
      
      res_df <- NULL
      
      if (identical(input$method, "DESeq2")) {
        coldata <- model$data
        rownames(coldata) <- sample_info$Sample
        
        dds <- DESeq2::DESeqDataSetFromMatrix(
          countData = round(as.matrix(raw_mat)),
          colData = coldata,
          design = model$formula
        )
        
        keep <- rowSums(DESeq2::counts(dds) >= 10) >= 2
        
        validate(
          need(sum(keep) >= 2, "Too few genes passed count filtering for DESeq2.")
        )
        
        dds <- dds[keep, ]
        dds <- DESeq2::DESeq(dds)
        
        res <- DESeq2::results(
          dds,
          contrast = c("group", input$comp_group, input$ref_group)
        )
        
        res_df <- as.data.frame(res)
        res_df$gene <- rownames(res_df)
        res_df$baseMean <- res_df$baseMean
        res_df$lfc <- res_df$log2FoldChange
        res_df$pvalue <- res_df$pvalue
        res_df$padj <- res_df$padj
      }
      
      if (identical(input$method, "edgeR")) {
        y <- edgeR::DGEList(
          counts = round(as.matrix(raw_mat)),
          group = sample_info$Group
        )
        
        keep <- if (isTRUE(input$adjust)) {
          edgeR::filterByExpr(y, design = model$matrix)
        } else edgeR::filterByExpr(y, group = sample_info$Group)
        
        validate(
          need(sum(keep) >= 2, "Too few genes passed count filtering for edgeR.")
        )
        
        y <- y[keep, , keep.lib.sizes = FALSE]
        y <- edgeR::calcNormFactors(y)
        
        design <- model$matrix
        
        y <- edgeR::estimateDisp(y, design)
        fit <- edgeR::glmQLFit(y, design)
        test <- edgeR::glmQLFTest(fit, coef = model$coef)
        tab <- edgeR::topTags(test, n = Inf)$table
        
        res_df <- as.data.frame(tab)
        res_df$gene <- rownames(res_df)
        # topTags sorts rows. Match normalized mean CPM to the exported gene ID.
        mean_cpm <- rowMeans(edgeR::cpm(y, normalized.lib.sizes = TRUE, log = FALSE))
        if (is.null(names(mean_cpm)) || anyNA(names(mean_cpm)) ||
            anyDuplicated(names(mean_cpm)) || anyDuplicated(res_df$gene) ||
            !setequal(res_df$gene, names(mean_cpm))) {
          stop('Cannot align mean CPM with edgeR result gene IDs.')
        }
        res_df$baseMean <- unname(mean_cpm[res_df$gene])
        res_df$lfc <- res_df$logFC
        res_df$pvalue <- res_df$PValue
        res_df$padj <- res_df$FDR
      }
      
      validate(
        need(!is.null(res_df), "DE analysis failed to produce results.")
      )
      
      res_df$padj[is.na(res_df$padj)] <- 1
      res_df$pvalue[is.na(res_df$pvalue)] <- 1
      res_df$lfc[is.na(res_df$lfc)] <- 0
      
      res_df <- res_df[order(res_df$padj, -abs(res_df$lfc)), , drop = FALSE]
      
      rv$results <- res_df
      
      rv$metadata <- list(
        design_matrix = model$matrix,
        species = input$species,
        method = input$method,
        reference_group = input$ref_group,
        comparison_group = input$comp_group,
        sample_info = sample_info,
        norm_matrix = norm_mat
      )
      
      output$status <- renderText({
        paste0(
          "DE complete. ",
          nrow(res_df), " genes tested. ",
          sum(de_full()$significant, na.rm = TRUE),
          " genes pass current thresholds."
        )
      })
    })
    
    de_full <- reactive({
      # Keep fitted statistics fixed and classify genes using the live cutoffs.
      df <- rv$results
      if (is.null(df)) return(NULL)
      df$significant <- abs(df$lfc) >= fc_cut() & df$padj <= p_cut()
      df
    })
    
    de_sig <- reactive({
      df <- de_full()
      
      if (is.null(df)) {
        return(NULL)
      }
      
      df <- df[df$significant, , drop = FALSE]
      df
    })
    
    de_sig_search <- reactive({
      apply_gene_search(de_sig(), input$gene_search)
    })
    
    de_full_search <- reactive({
      apply_gene_search(de_full(), input$gene_search)
    })
    
    de_up <- reactive({
      df <- de_sig_search()
      
      if (is.null(df)) {
        return(NULL)
      }
      
      df[df$lfc > 0, , drop = FALSE]
    })
    
    de_down <- reactive({
      df <- de_sig_search()
      
      if (is.null(df)) {
        return(NULL)
      }
      
      df[df$lfc < 0, , drop = FALSE]
    })
    
    output$table_sig <- DT::renderDT({
      df <- format_extreme_de_pvalues(de_sig_search())
      
      DT::datatable(
        df,
        rownames = FALSE,
        options = list(scrollX = TRUE, pageLength = 15)
      )
    })
    
    output$table_up <- DT::renderDT({
      df <- format_extreme_de_pvalues(de_up())
      
      DT::datatable(
        df,
        rownames = FALSE,
        options = list(scrollX = TRUE, pageLength = 15)
      )
    })
    
    output$table_down <- DT::renderDT({
      df <- format_extreme_de_pvalues(de_down())
      
      DT::datatable(
        df,
        rownames = FALSE,
        options = list(scrollX = TRUE, pageLength = 15)
      )
    })
    
    output$table_all <- DT::renderDT({
      df <- format_extreme_de_pvalues(de_full_search())
      
      DT::datatable(
        df,
        rownames = FALSE,
        options = list(scrollX = TRUE, pageLength = 15)
      )
    })
    
    volcano_plot_obj <- reactive({
      req(de_full())
      
      df <- de_full_search()
      
      validate(
        need(!is.null(df), "No DE results available."),
        need(nrow(df) > 0, "No genes available for plotting.")
      )
      
      df$plot_group <- ifelse(
        df$significant,
        "Significant",
        "Not significant"
      )
      
      df$neglog10padj <- -log10(df$padj + 1e-300)
      
      plotly::plot_ly(
        df,
        x = ~lfc,
        y = ~neglog10padj,
        type = "scatter",
        mode = "markers",
        color = ~plot_group,
        colors = c("Not significant" = "grey", "Significant" = "red"),
        text = ~paste0(
          "Gene: ", gene,
          "<br>log2FC: ", round(lfc, 3),
          "<br>p value: ", signif(pvalue, 3),
          "<br>Adj p: ", signif(padj, 3)
        ),
        hoverinfo = "text"
      ) %>%
        plotly::layout(
          title = paste0("Volcano Plot: ", input$comp_group, " vs ", input$ref_group),
          xaxis = list(title = "log2 fold change"),
          yaxis = list(title = "-log10 adjusted p value")
        )
    })
    
    ma_plot_obj <- reactive({
      req(de_full())
      
      df <- de_full_search()
      
      validate(
        need(!is.null(df), "No DE results available."),
        need(nrow(df) > 0, "No genes available for plotting.")
      )
      
      df$plot_group <- ifelse(
        df$significant,
        "Significant",
        "Not significant"
      )
      
      plotly::plot_ly(
        df,
        x = ~log10(baseMean + 1),
        y = ~lfc,
        type = "scatter",
        mode = "markers",
        color = ~plot_group,
        colors = c("Not significant" = "grey", "Significant" = "red"),
        text = ~paste0(
          "Gene: ", gene,
          "<br>Mean expression: ", round(baseMean, 3),
          "<br>log2FC: ", round(lfc, 3),
          "<br>p value: ", signif(pvalue, 3),
          "<br>Adj p: ", signif(padj, 3)
        ),
        hoverinfo = "text"
      ) %>%
        plotly::layout(
          title = paste0("MA Plot: ", input$comp_group, " vs ", input$ref_group),
          xaxis = list(title = "log10 mean expression"),
          yaxis = list(title = "log2 fold change")
        )
    })
    
    pca_plot_obj <- reactive({
      req(rv$metadata, de_sig())
      
      sig <- de_sig()
      md <- rv$metadata
      
      validate(
        need(!is.null(sig), "No significant genes available."),
        need(nrow(sig) >= 2, "At least two significant genes are needed for PCA.")
      )
      
      mat <- md$norm_matrix
      genes <- intersect(sig$gene, rownames(mat))
      
      validate(
        need(length(genes) >= 2, "Significant genes are not available in the expression matrix.")
      )
      
      genes <- genes[seq_len(min(length(genes), 500))]
      
      sub <- mat[genes, , drop = FALSE]
      sub <- log2(sub + 1)
      sub <- t(scale(t(sub)))
      sub[is.na(sub)] <- 0
      sub[is.infinite(sub)] <- 0
      
      pca <- prcomp(t(sub), scale. = FALSE)
      
      pcs <- as.data.frame(pca$x)
      pcs$Sample <- rownames(pcs)
      pcs$Group <- md$sample_info[pcs$Sample, "Group"]
      
      ve <- 100 * summary(pca)$importance[2, 1:2]
      
      plotly::plot_ly(
        pcs,
        x = ~PC1,
        y = ~PC2,
        type = "scatter",
        mode = "markers+text",
        color = ~Group,
        text = ~Sample,
        textposition = "top center",
        hoverinfo = "text",
        hovertext = ~paste0(
          "Sample: ", Sample,
          "<br>Group: ", Group
        )
      ) %>%
        plotly::layout(
          title = "PCA of significant genes",
          xaxis = list(title = paste0("PC1 (", round(ve[1], 1), "%)")),
          yaxis = list(title = paste0("PC2 (", round(ve[2], 1), "%)"))
        )
    })
    
    heatmap_plot_obj <- reactive({
      req(rv$metadata, de_sig())
      
      sig <- de_sig()
      md <- rv$metadata
      
      validate(
        need(!is.null(sig), "No significant genes available."),
        need(nrow(sig) > 0, "No significant genes available for heatmap.")
      )
      
      mat <- md$norm_matrix
      genes <- intersect(sig$gene, rownames(mat))
      
      validate(
        need(length(genes) > 0, "Significant genes are not available in the expression matrix.")
      )
      
      n_heat <- input$n_genes_heat
      
      if (is.null(n_heat) || is.na(n_heat)) {
        n_heat <- 50
      }
      
      genes <- genes[seq_len(min(length(genes), n_heat))]
      
      sub <- mat[genes, , drop = FALSE]
      sub <- log2(sub + 1)
      sub <- t(scale(t(sub)))
      sub[is.na(sub)] <- 0
      sub[is.infinite(sub)] <- 0
      
      if (nrow(sub) > 1) {
        row_ord <- hclust(dist(sub))$order
        sub <- sub[row_ord, , drop = FALSE]
      }
      
      if (ncol(sub) > 1) {
        col_ord <- hclust(dist(t(sub)))$order
        sub <- sub[, col_ord, drop = FALSE]
      }
      
      # Add a separate row annotation for DE direction without changing
      # the expression heatmap itself. Up/Down is defined by log2 fold change.
      sig_heat <- sig[match(rownames(sub), sig$gene), , drop = FALSE]
      regulation <- ifelse(sig_heat$lfc > 0, 1, -1)
      regulation_label <- ifelse(
        regulation > 0,
        "Upregulated",
        "Downregulated"
      )

      annotation_z <- matrix(regulation, ncol = 1)
      rownames(annotation_z) <- rownames(sub)
      colnames(annotation_z) <- "DE direction"

      annotation_text <- matrix(
        paste0(
          "Gene: ", rownames(sub),
          "<br>Direction: ", regulation_label
        ),
        ncol = 1
      )

      direction_plot <- plotly::plot_ly(
        x = "DE direction",
        y = rownames(sub),
        z = annotation_z,
        type = "heatmap",
        zmin = -1,
        zmax = 1,
        colorscale = list(
          list(0.000, "#2166AC"),
          list(0.499, "#2166AC"),
          list(0.500, "#B2182B"),
          list(1.000, "#B2182B")
        ),
        text = annotation_text,
        hoverinfo = "text",
        colorbar = list(
          title = "DE direction",
          tickmode = "array",
          tickvals = c(-1, 1),
          ticktext = c("Downregulated", "Upregulated"),
          x = 1.13,
          len = 0.28,
          y = 0.82,
          thickness = 12
        )
      ) %>%
        plotly::layout(
          xaxis = list(title = NULL),
          yaxis = list(title = "Genes", autorange = "reversed")
        )

      expression_plot <- plotly::plot_ly(
        x = colnames(sub),
        y = rownames(sub),
        z = sub,
        type = "heatmap",
        colorscale = "RdBu",
        reversescale = TRUE,
        colorbar = list(
          title = "Scaled expression",
          x = 1.02,
          len = 0.58,
          y = 0.36
        )
      ) %>%
        plotly::layout(
          xaxis = list(title = "Samples"),
          yaxis = list(title = NULL, autorange = "reversed")
        )

      plotly::subplot(
        direction_plot,
        expression_plot,
        widths = c(0.08, 0.92),
        shareY = TRUE,
        margin = 0.01
      ) %>%
        plotly::layout(
          title = paste0("Heatmap of significant genes (", nrow(sub), " genes)"),
          yaxis = list(title = "Genes", autorange = "reversed"),
          margin = list(r = 190)
        )
    })
    
    output$volcano <- plotly::renderPlotly({
      volcano_plot_obj()
    })
    
    output$ma_plot <- plotly::renderPlotly({
      ma_plot_obj()
    })
    
    output$pca_de <- plotly::renderPlotly({
      pca_plot_obj()
    })
    
    output$heatmap <- plotly::renderPlotly({
      heatmap_plot_obj()
    })
    
    output$download_csv <- downloadHandler(
      filename = function() {
        paste0(
          "BulkDE_FilteredResults_",
          safe_filename(input$comp_group),
          "_vs_",
          safe_filename(input$ref_group),
          "_",
          safe_filename(input$method),
          ".csv"
        )
      },
      content = function(file) {
        write.csv(de_sig_search(), file, row.names = FALSE)
      }
    )
    
    output$download_all_csv <- downloadHandler(
      filename = function() {
        paste0(
          "BulkDE_AllResults_",
          safe_filename(input$comp_group),
          "_vs_",
          safe_filename(input$ref_group),
          "_",
          safe_filename(input$method),
          ".csv"
        )
      },
      content = function(file) {
        write.csv(de_full_search(), file, row.names = FALSE)
      }
    )
    
    output$download_volcano_pdf <- downloadHandler(
      filename = function() {
        paste0(
          "BulkDE_VolcanoPlot_",
          safe_filename(input$comp_group),
          "_vs_",
          safe_filename(input$ref_group),
          ".pdf"
        )
      },
      content = function(file) {
        export_plotly_widget(
          volcano_plot_obj(),
          file,
          width = 1100,
          height = 800
        )
      }
    )
    
    output$download_volcano_svg <- downloadHandler(
      filename = function() {
        paste0(
          "BulkDE_VolcanoPlot_",
          safe_filename(input$comp_group),
          "_vs_",
          safe_filename(input$ref_group),
          ".svg"
        )
      },
      content = function(file) {
        export_plotly_widget(
          volcano_plot_obj(),
          file,
          width = 1100,
          height = 800
        )
      }
    )
    
    output$download_ma_pdf <- downloadHandler(
      filename = function() {
        paste0(
          "BulkDE_MAPlot_",
          safe_filename(input$comp_group),
          "_vs_",
          safe_filename(input$ref_group),
          ".pdf"
        )
      },
      content = function(file) {
        export_plotly_widget(
          ma_plot_obj(),
          file,
          width = 1100,
          height = 800
        )
      }
    )
    
    output$download_ma_svg <- downloadHandler(
      filename = function() {
        paste0(
          "BulkDE_MAPlot_",
          safe_filename(input$comp_group),
          "_vs_",
          safe_filename(input$ref_group),
          ".svg"
        )
      },
      content = function(file) {
        export_plotly_widget(
          ma_plot_obj(),
          file,
          width = 1100,
          height = 800
        )
      }
    )
    
    output$download_pca_pdf <- downloadHandler(
      filename = function() {
        paste0(
          "BulkDE_SignificantGenesPCA_",
          safe_filename(input$comp_group),
          "_vs_",
          safe_filename(input$ref_group),
          ".pdf"
        )
      },
      content = function(file) {
        export_plotly_widget(
          pca_plot_obj(),
          file,
          width = 1100,
          height = 800
        )
      }
    )
    
    output$download_pca_svg <- downloadHandler(
      filename = function() {
        paste0(
          "BulkDE_SignificantGenesPCA_",
          safe_filename(input$comp_group),
          "_vs_",
          safe_filename(input$ref_group),
          ".svg"
        )
      },
      content = function(file) {
        export_plotly_widget(
          pca_plot_obj(),
          file,
          width = 1100,
          height = 800
        )
      }
    )
    
    output$download_heatmap_pdf <- downloadHandler(
      filename = function() {
        paste0(
          "BulkDE_SignificantGenesHeatmap_",
          safe_filename(input$comp_group),
          "_vs_",
          safe_filename(input$ref_group),
          ".pdf"
        )
      },
      content = function(file) {
        export_plotly_widget(
          heatmap_plot_obj(),
          file,
          width = 1200,
          height = 1000
        )
      }
    )
    
    output$download_heatmap_svg <- downloadHandler(
      filename = function() {
        paste0(
          "BulkDE_SignificantGenesHeatmap_",
          safe_filename(input$comp_group),
          "_vs_",
          safe_filename(input$ref_group),
          ".svg"
        )
      },
      content = function(file) {
        export_plotly_widget(
          heatmap_plot_obj(),
          file,
          width = 1200,
          height = 1000
        )
      }
    )
    
    return(de_full)
  })
}
