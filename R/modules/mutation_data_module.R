# UI
mutations_table_UI <- function(id) {
  ns <- NS(id)  # Create namespace
  tagList(
    fluidRow(
      column(width = 10,
             box(
               width = NULL,
               title = "Affected Epitope Coverage by Position",
               status = "primary",
               solidHeader = TRUE,
               withSpinner(plotlyOutput(ns("pepPlot")), caption = "Loading IEDB Tcell assay data")
             ),
             box(
               width = NULL,
               title = "Affected Peptides",
               status = "info",
               solidHeader = TRUE,
               withSpinner(DTOutput(ns("tbl")), caption = "Loading Nextclade JSON file..." )
             )
      ),
      column(width = 2,
            box(
                width = NULL,
                title = "Upload Nextclade Data",
                status = "primary",
                solidHeader = TRUE,
                fileInput(ns("nextclade_file_input"), "Upload nextclade NDJSON file", accept = c(".ndjson"))
             ),
             box(
               width = NULL,
               title = "Filter Selection",
               status = "warning",
               solidHeader = TRUE,
               uiOutput(ns("cdsSelect")),
               uiOutput(ns("pangoSelect")),
               uiOutput(ns("peptSelect"))
             )
      )
    )
  )
}

# Server
mutations_table_server <- function(id, tcell_data, uniprot_peptides) {
  moduleServer(id, function(input, output, session) {
    
    nextclade_data <- reactive({
      shiny::validate(
        need(isTruthy(input$nextclade_file_input), message = "Awaiting Nextclade JSON..")
      )

      filepath <- input$nextclade_file_input$datapath
      #nextclade <- fromJSON(filepath)
      
      #Read the ndjson line by line for memory efficiency
      nextclade_data <- new.env()
      stream_in(file(filepath), handler = function(df){
        idx <- as.character(length(nextclade_data) + 1)
        substitutions <- as.data.table(df$aaSubstitutions)
        attributes <- as.data.table(df$customNodeAttributes)
        nextclade_data[[idx]] <- cbind(attributes,substitutions)
      }, pagesize = 1)
      nextclade_data <- rbindlist(as.list(nextclade_data), fill = T)
      
      nextclade_data[,pos:=pos+1] #AA positions are 0 indexed at Nextclade!!!!!
      nextclade_data[cdsName=="ORF1b",pos:=pos+4401] #Add to ORF1b positions to convert to ORF1ab positions
      nextclade_data[cdsName=="ORF1b",cdsName:="ORF1ab"]
      nextclade_data <- unique(nextclade_data)
      nextclade_data <- nextclade_data[qryAa!="*"]
      nextclade_data[,clade_display:=NULL]
      nextclade_data[,clade_display:=NULL]
      nextclade_data[,clade_nextstrain:=NULL]
      nextclade_data[,partiallyAliased:=NULL]
      nextclade_data[,clade_who:=NULL]
      
      return(nextclade_data)
    })
    
    output$cdsSelect <- renderUI({
      req(tcell_data())
      choices <- tcell_data()[order(cdsName),unique(cdsName)]
      selectizeInput(session$ns("cdsSelect"),"Select CDS:", choices, selected=choices, multiple=F)
    })
    
    output$pangoSelect <- renderUI({
      choices <- nextclade_data()[order(Nextclade_pango),unique(Nextclade_pango)]
      selectizeInput(session$ns("pangoSelect"),"Select Pango lineage:", choices, selected=choices, multiple=T)
    })
    
    selected_cds <- debounce(reactive({input$cdsSelect}), 1000)
    selected_pango <- debounce(reactive({input$pangoSelect}), 1000)
    
    filtered_nextclade_data <- reactive({
      nextclade_data()[cdsName%in%selected_cds()][Nextclade_pango%in%selected_pango()]
    })
    
    affected_peptides <- reactive({
      pept_size <- 9
      
      mutate_peptide <- function(dt,by) {
        peptide <- by$peptide
        for (row in 1:nrow(dt)) {
          substr(peptide,dt[row,snp_position],dt[row,snp_position]) <- dt[row,qryAa]
        }
        return(peptide)
      }
      
      nextclade_data <- req(nextclade_data())
      tcell_assay_data <- req(tcell_data())
      
      tcell_assay_data <- tcell_assay_data[,.N,.(peptide,position,cdsName)]
      tcell_assay_data[,N:=NULL]
      
      # Add mutation data by CDS name
      affected_peptides <- merge.data.table(
        tcell_assay_data, nextclade_data, 
        by = "cdsName", 
        allow.cartesian = TRUE
      )
      
      # Calculate SNP position relative to peptide
      affected_peptides[, snp_position := pos - position]
      
      # Keep SNPs within peptide bounds
      affected_peptides <- affected_peptides[
        snp_position >= 0 & snp_position < pept_size
      ]
      
      if (nrow(tcell_assay_data) == 0) {
        return(datatable(data.frame(Message = "No mutations for this peptide/clade combination.")))
      }
      
      # Convert to 1-based index
      affected_peptides[, snp_position := snp_position + 1]
      
      # Apply mutations by peptide, protein, and clade
      affected_peptides[, mutant := mutate_peptide(.SD, .BY), 
                        .(peptide, cdsName, Nextclade_pango)]
      
      affected_peptides <- affected_peptides[,.N,.(Nextclade_pango,cdsName,peptide,mutant)]
      affected_peptides[,N:=NULL]
      
      return(affected_peptides)
    })
    
    output$pepPlot <- renderPlotly({
      
      uniprot_peptides <- req(uniprot_peptides())
      tested_peptides <- req(tcell_data())
      
      selected_cds <- req(selected_cds())
      selected_pango <- req(selected_pango())
      
      affected_peptides <- affected_peptides()[Nextclade_pango%in%selected_pango][cdsName==selected_cds]
      
      df <- tested_peptides[peptide%in%affected_peptides[,peptide]][cdsName == selected_cds, .(n_epitopes=.N, positive_assays=sum(positive_assays)),.(peptide,uniprot_id,position,cdsName)]
      
      xmax <- uniprot_peptides[cdsName == selected_cds, max(position, na.rm = T)]
      
      hoverdata <- split(df, seq_len(nrow(df)))
      
      p <- plotly::plot_ly(data = df, source = "pepPlot_src")
      
      # stems
      p <- plotly::add_segments(
        p,
        x = ~position, xend = ~position,
        y = 0, yend = ~positive_assays,
        line = list(color = "gray", size = 1),
        inherit = F,
        showlegend = F
      )
      
      # points
      p <- plotly::add_markers(
        p,
        x = ~position,
        y = ~positive_assays,
        marker = list(size = 9, color = "#2C7BB6"),
        customdata = hoverdata,
        hovertemplate = paste(
          "<b>Peptide:</b> %{customdata.peptide}<br>",
          "<b>In IEDB Epitopes:</b> %{customdata.n_epitopes}<br>",
          "<b>Total positive assays:</b> %{y}<br>",
          "<b>UniProt ID:</b> %{customdata.uniprot_id}<br>",
          "<b>Position:</b> %{x}<br>",
          "<extra></extra>"
        ),
        inherit = F,
        showlegend = F
      )
      
      # layout
      p <- plotly::layout(
        p,
        xaxis = list(title = "Peptide position", range = c(1, xmax)),
        yaxis = list(title = "Total positive assays"),
        plot_bgcolor = "white",
        paper_bgcolor = "white"
      )
      
      p
    })
    
    selected_peptide <- reactive({
      click <- event_data("plotly_click", source = "pepPlot_src")
      if (is.null(click)) return(NULL)
      return(click[["customdata"]])
    })
    
    output$peptSelect <- renderUI({
      tcell_assays <- req(tcell_data())
      choices <- tcell_assays[,unique(peptide)]
      selectizeInput(session$ns("peptSelect"),"Search specific peptide:", choices, 
                     multiple=T,
                     options = list(maxItems = 1,
                                    maxOptions = 5, 
                                    placeholder = 'Search peptide'))
    })
    
    # Clear peptide search when plot marker is clicked
    observeEvent(event_data("plotly_click", source = "pepPlot_src"), {
      updateSelectizeInput(session, "peptSelect", selected = '')
    })
    
    output$tbl <- DT::renderDT({
      selected_pango <- req(selected_pango())
      selected_cds <- req(selected_cds())
      
      affected_peptides <- affected_peptides()[Nextclade_pango%in%selected_pango][cdsName==selected_cds]
      
      if (isTruthy(input$peptSelect)) {
        affected_peptides <- affected_peptides[peptide == input$peptSelect]
      } else if (isTruthy(selected_peptide())) {
        affected_peptides <- affected_peptides[peptide == selected_peptide()$peptide]
      } else {
        return(datatable(data.frame(Message = "Click a marker to view details.")))
      }
      
      if (nrow(affected_peptides) == 0)
        return(datatable(data.frame(Message = "No affected epitope available.")))
      
      return(datatable(affected_peptides))
    })
    
    return(
      list(
        data = nextclade_data
      )
    )
  })
}