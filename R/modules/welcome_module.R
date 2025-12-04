# UI
welcome_UI <- function(id) {
  ns <- NS(id)
  tagList(
    fluidRow(
      box(
        width = 12,
        title = "Welcome to the T-Cell Epitope Scope Dashboard",
        status = "primary",
        solidHeader = TRUE,
        h3("🧬 Overview"),
        p("This application helps researchers analyze how SARS-CoV-2 mutations affect T-cell epitope recognition by:"),
        tags$ul(
          tags$li("Analyzing viral mutations from different variants"),
          tags$li("Predicting HLA-peptide binding changes"),
          tags$li("Identifying epitopes that lose, gain, or retain binding"),
          tags$li("Visualizing population-level HLA allele distributions")
        )
      )
    ),
    fluidRow(
      box(
        width = 6,
        title = "📋 Workflow Guide",
        status = "info",
        solidHeader = TRUE,
        tags$ol(
          tags$li(tags$b("Review Reference Epitopes:"), " Check the 'IEDB Assay Data' tab to see experimentally validated T-cell epitopes"),
          tags$li(tags$b("Upload Nextclade Data:"), " Use the file upload field in the Nextclade Mutants tab to upload an NDJSON file from Nextclade"),
          tags$li(tags$b("Browse Mutations:"), " In the 'Nextclade Mutants' tab view viral mutations in your uploaded data"),
          tags$li(tags$b("Examine Predictions:"), " Navigate to 'Peptide Predictions' tab to see how mutations affect epitope binding"),
          tags$li(tags$b("Explore HLA Profiles:"), " View population-level HLA-I distributions in the 'HLA-I Population data' tab")
        )
      ),
      box(
        width = 6,
        title = "📁 Required Data Format",
        status = "warning",
        solidHeader = TRUE,
        tags$div(
          tags$h4("Nextclade NDJSON File:"),
          tags$ul(
            tags$li("Format: NDJSON (newline-delimited JSON)"),
            tags$li("Source: ", tags$a("nextclade", href = "https://clades.nextstrain.org/", target = "_blank"), 
                   " or Nextclade CLI"),
            tags$li("Must contain: aaSubstitutions and customNodeAttributes")
          )
        )
      )
    ),
    fluidRow(
      box(
        width = 12,
        title = "ℹ️ Key Concepts",
        status = "success",
        solidHeader = TRUE,
        collapsible = TRUE,
        collapsed = TRUE,
        tags$dl(
          tags$dt("Pango Lineage:"), 
          tags$dd("A naming system for SARS-CoV-2 variants (e.g., BA.1, XBB.1.5)"),
          
          tags$dt("HLA Alleles:"), 
          tags$dd("Human Leukocyte Antigen variants that present peptides to T-cells"),
          
          tags$dt("Binding Score:"), 
          tags$dd("Predicted strength of peptide-HLA interaction (higher = stronger)"),
          
          tags$dt("Rank Score:"), 
          tags$dd("Percentile rank of binding prediction (< 0.5% = strong binder)"),
        )
      )
    ),
    fluidRow(
      box(
        width = 12,
        title = "⚙️ Technical Details & References",
        status = "primary",
        solidHeader = TRUE,
        collapsible = TRUE,
        collapsed = TRUE,
        tags$ul(
          tags$li(tags$b("Prediction Tool:"), " MixMHCpred 3.0 (",tags$a("source", href = "https://github.com/GfellerLab/MixMHCpred", target = "_blank"),"/",
                  tags$a("fork", href = "https://github.com/dnieuw/MixMHCpred", target = "_blank"),") for HLA-I binding predictions "),
          tags$li(tags$b("Epitope Source:"), " IEDB (",tags$a("Immune Epitope Database & Tools", href = "https://IEDB.org", target = "_blank"),") for experimental data"),
          tags$li(tags$b("Peptide Length:"), " 9-mers"),
          tags$li(tags$b("Max Nextclade File Size:"), "20 MB per upload (configurable)")
        )
      )
    )
  )
}

# Server
welcome_server <- function(id) {
  moduleServer(id, function(input, output, session) {
    # No reactive logic needed for static welcome page
  })
}
