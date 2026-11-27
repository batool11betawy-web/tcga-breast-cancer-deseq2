# ============================================================
# Shiny app: Basal vs LumA breast tumor expression
#
# This app displays the results of the completed analysis.
# It does not rerun DESeq2 or accept a new dataset.
#
# AI assistance was used to help prepare and explain this code.
# ============================================================

library(shiny)
library(ggplot2)
library(DESeq2)

# ------------------------------------------------------------
# Load the saved results and fitted DESeq2 model
# ------------------------------------------------------------

results_data <- read.csv(
  "results/basal_vs_luma/deseq2_all_genes.csv",
  stringsAsFactors = FALSE
)

dds <- readRDS(
  "data/basal_vs_luma_dds.rds"
)

# Obtain normalized counts for the gene-expression plot
normalized_counts <- counts(dds, normalized = TRUE)

stopifnot(
  identical(
    colnames(normalized_counts),
    rownames(colData(dds))
  )
)

# Prepare the searchable gene list
gene_choices_data <- results_data[
  !is.na(results_data$gene_name) &
    results_data$gene_name != "" &
    results_data$gene_id %in% rownames(normalized_counts),
  c("gene_name", "gene_id"),
  drop = FALSE
]

gene_choices_data <- gene_choices_data[
  !duplicated(gene_choices_data$gene_id),
  ,
  drop = FALSE
]

stopifnot(nrow(gene_choices_data) > 0)

gene_choices <- gene_choices_data$gene_id

names(gene_choices) <- paste0(
  gene_choices_data$gene_name,
  " (",
  gene_choices_data$gene_id,
  ")"
)

# Show FOXC1 first, if it is available
default_gene <- gene_choices_data$gene_id[
  match("FOXC1", gene_choices_data$gene_name)
]

if (is.na(default_gene)) {
  default_gene <- gene_choices_data$gene_id[1]
}

# Format adjusted p-values for display
format_padj <- function(x) {
  formatted <- rep("Not available", length(x))
  
  available <- !is.na(x)
  
  formatted[available] <- formatC(
    x[available],
    format = "e",
    digits = 3
  )
  
  formatted[available & x == 0] <- "0 (numerical precision)"
  
  formatted
}

# ============================================================
# USER INTERFACE
# ============================================================

ui <- fluidPage(
  
  titlePanel("Breast cancer gene-expression explorer"),
  
  p(
    "TCGA breast tumors: Basal versus LumA. ",
    "The 173 selected tumors originally had missense or ",
    "truncating TP53 mutations."
  ),
  
  tabsetPanel(
    
    # --------------------------------------------------------
    # Project overview
    # --------------------------------------------------------
    
    tabPanel(
      "Project",
      
      h3("Analysis question"),
      
      p(
        "Which gene entries differ in expression between ",
        "Basal and LumA tumors in the selected samples?"
      ),
      
      p("Samples: 127 Basal and 46 LumA."),
      
      p(
        "A positive log2 fold change means higher estimated ",
        "expression in Basal, relative to LumA."
      ),
      
      p(
        "This is an exploratory analysis. PAM50 subtypes are ",
        "defined using gene-expression patterns."
      )
    ),
    
    # --------------------------------------------------------
    # Interactive gene selection
    # --------------------------------------------------------
    
    tabPanel(
      "Explore a gene",
      
      h3("Choose a gene"),
      
      selectizeInput(
        "gene",
        "Search by gene name or gene ID",
        choices = NULL
      ),
      
      h4("DESeq2 result"),
      
      tableOutput("gene_result"),
      
      h4("Normalized expression by subtype"),
      
      p(
        "Each point represents one tumor sample. ",
        "The plot uses normalized counts for visualization."
      ),
      
      plotOutput("gene_plot")
    ),
    
    # --------------------------------------------------------
    # Saved workflow figures
    # --------------------------------------------------------
    
    tabPanel(
      "Workflow figures",
      
      selectInput(
        "figure",
        "Choose a figure",
        choices = c(
          "Quality control" = "01_quality_control.png",
          "Gene filtering" = "02_gene_filtering.png",
          "PCA" = "03_pca.png",
          "Volcano plot" = "04_volcano.png"
        )
      ),
      
      imageOutput("figure_display")
    ),
    
    # --------------------------------------------------------
    # Filterable results table
    # --------------------------------------------------------
    
    tabPanel(
      "Results table",
      
      sliderInput(
        "padj_cutoff",
        "Maximum adjusted p-value",
        min = 0.001,
        max = 0.10,
        value = 0.05,
        step = 0.001
      ),
      
      numericInput(
        "lfc_cutoff",
        "Minimum absolute log2 fold change",
        value = 0,
        min = 0,
        step = 0.5
      ),
      
      p(
        "These settings filter the saved results. ",
        "The fold-change filter is not a new statistical test."
      ),
      
      textOutput("result_count"),
      
      p("The first 100 matching gene entries are shown."),
      
      tableOutput("results_table"),
      
      downloadButton(
        "download_results",
        "Download matching results"
      )
    ),
    
    # --------------------------------------------------------
    # Analysis script
    # --------------------------------------------------------
    
    tabPanel(
      "Analysis script",
      
      p("R code used to produce the analysis:"),
      
      verbatimTextOutput("script_text")
    )
  )
)

# ============================================================
# SERVER
# ============================================================

server <- function(input, output, session) {
  
  # Populate the searchable gene list
  updateSelectizeInput(
    session,
    "gene",
    choices = gene_choices,
    selected = default_gene,
    server = TRUE
  )
  
  # ----------------------------------------------------------
  # Show the selected gene's DESeq2 result
  # ----------------------------------------------------------
  
  output$gene_result <- renderTable({
    
    req(input$gene)
    
    selected <- results_data[
      results_data$gene_id == input$gene,
      c(
        "gene_name",
        "gene_id",
        "baseMean",
        "log2FoldChange",
        "padj"
      ),
      drop = FALSE
    ]
    
    # Format for display; saved numeric results stay unchanged
    selected$padj <- format_padj(selected$padj)
    
    selected
  })
  
  # ----------------------------------------------------------
  # Plot the selected gene's normalized expression
  # ----------------------------------------------------------
  
  output$gene_plot <- renderPlot({
    
    req(input$gene)
    
    gene_name <- results_data$gene_name[
      match(input$gene, results_data$gene_id)
    ]
    
    gene_data <- data.frame(
      subtype = colData(dds)$subtype,
      normalized_count = as.numeric(
        normalized_counts[input$gene, ]
      )
    )
    
    ggplot(
      gene_data,
      aes(
        x = subtype,
        y = log10(normalized_count + 1),
        colour = subtype
      )
    ) +
      geom_boxplot(outlier.shape = NA) +
      geom_point(
        position = position_jitter(
          width = 0.15,
          seed = 613
        ),
        alpha = 0.6,
        size = 1.6
      ) +
      labs(
        title = paste("Normalized expression of", gene_name),
        x = "Breast cancer subtype",
        y = "log10(normalized counts + 1)"
      ) +
      theme_minimal() +
      theme(legend.position = "none")
  })
  
  # ----------------------------------------------------------
  # Display a saved workflow figure
  # ----------------------------------------------------------
  
  output$figure_display <- renderImage({
    
    figure_path <- file.path(
      "results/basal_vs_luma/figures",
      input$figure
    )
    
    validate(
      need(
        file.exists(figure_path),
        "The selected figure was not found."
      )
    )
    
    list(
      src = figure_path,
      contentType = "image/png",
      alt = "Analysis figure",
      width = "100%"
    )
    
  }, deleteFile = FALSE)
  
  # ----------------------------------------------------------
  # Filter the saved results
  # ----------------------------------------------------------
  
  filtered_results <- reactive({
    
    req(input$padj_cutoff, input$lfc_cutoff)
    
    results_data[
      !is.na(results_data$padj) &
        !is.na(results_data$log2FoldChange) &
        results_data$padj <= input$padj_cutoff &
        abs(results_data$log2FoldChange) >= input$lfc_cutoff,
      ,
      drop = FALSE
    ]
  })
  
  output$result_count <- renderText({
    paste(
      "Matching gene entries:",
      nrow(filtered_results())
    )
  })
  
  output$results_table <- renderTable({
    
    displayed <- head(
      filtered_results()[
        ,
        c(
          "gene_name",
          "gene_id",
          "log2FoldChange",
          "padj"
        ),
        drop = FALSE
      ],
      100
    )
    
    # Format only the displayed table
    displayed$padj <- format_padj(displayed$padj)
    
    displayed
  })
  
  # Download the numeric, filtered results
  output$download_results <- downloadHandler(
    
    filename = function() {
      "basal_vs_luma_filtered_results.csv"
    },
    
    content = function(file) {
      write.csv(
        filtered_results(),
        file,
        row.names = FALSE
      )
    }
  )
  
  # ----------------------------------------------------------
  # Display the analysis script
  # ----------------------------------------------------------
  
  output$script_text <- renderText({
    
    script_path <- "scripts/basal_vs_luma_analysis.R"
    
    validate(
      need(
        file.exists(script_path),
        "The analysis script was not found."
      )
    )
    
    paste(
      readLines(script_path, warn = FALSE),
      collapse = "\n"
    )
  })
}

# Start the app
shinyApp(ui, server)