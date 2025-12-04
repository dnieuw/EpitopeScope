# UI
assay_table_UI <- function(id) {
  ns <- NS(id)
  tagList(
    fluidRow(
      column(width = 10,
             box(
               width = NULL,
               title = "Epitope Coverage by Position",
               status = "primary",
               solidHeader = TRUE,
               withSpinner(plotlyOutput(ns("pepPlot")), caption = "Loading IEDB Tcell assay data")
             ),
             box(
               width = NULL,
               title = "Assay Details",
               status = "info",
               solidHeader = TRUE,
               withSpinner(DTOutput(ns("detailsTable")), caption = "Loading IEDB Tcell assay data")
             )
      ),
      column(width = 2,
             box(
               width = NULL,
               title = "Data Source",
               status = "info",
               solidHeader = TRUE,
               checkboxInput(ns("usePreloaded"), "Use preloaded data", value = TRUE),
               helpText("Uncheck to download fresh data from IEDB and generate peptides from UniProt (takes several minutes)")
             ),
             box(
               width = NULL,
               title = "Filter Selection",
               status = "warning",
               solidHeader = TRUE,
               uiOutput(ns("cdsSelect")),
               uiOutput(ns("peptSelect"))
             )
      )
    )
  )
}

# Server
assay_table_server <- function(id) {
  moduleServer(id, function(input, output, session) {
    
    pept_size <- 9
    virus <- "SARS-CoV2"
    
    #Query function for IEDB querying, from https://github.com/IEDB/IQ-API-use-cases?tab=readme-ov-file
    iq_query <- function(endpoint, query_params, base_uri='https://query-api.iedb.org/', page_size = 10000) {
      
      # initialize 'get_text' so we can page through the results
      get_text <- 'NA'
      final_tbl <- data.table()
      url <- paste(base_uri, endpoint,sep='')
      
      # set the offset to 0
      offset <- 0
      
      # we must be careful not to use scientific notation with the offset parameter
      query_params[['offset']] <- format(offset, scientific = F)
      
      while(get_text != '[]') {
        print(paste0("fetching offset: ", query_params[['offset']]))
        #TODO: wrap this in a try block
        get_1 = GET(url, query=query_params)
        get_text = content(get_1,'text')
        resp_tbl <- data.table(fromJSON(get_text))
        final_tbl <- rbind(final_tbl, resp_tbl)
        offset <- offset + page_size
        query_params[['offset']] = format(offset, scientific = F)
        # sleep for 1 second between calls so as not to overload the server
        Sys.sleep(1)
      }
      
      # return the final_tbl
      final_tbl
      
    }
    
    #Function to get protein sequence from Uniprot
    get_protein <- function(uniprot_id) {
      base_uri <- "https://www.uniprot.org/uniprot/"
      url <- paste0(base_uri,uniprot_id,".fasta")
      fasta_text = content(GET(url), as='text', encoding="UTF-8")
      fasta_lines <- strsplit(fasta_text, "\n")[[1]]
      header <- sub("^>", "", fasta_lines[1])
      sequence <- paste(fasta_lines[-1], collapse = "")
      
      # Create AAStringSet
      seq <- AAStringSet(sequence)
      names(seq) <- header
      return(seq)
    }
    
    #Fuction to create sliding window peptides from epitopes/proteomes.
    create_sliding_windows <- function(aastringset, n) {
      if (width(aastringset)<=n) {
        return(aastringset)
      }
      
      # Calculate the number of windows
      num_windows <- width(aastringset) - n + 1
      
      windows <- sapply(seq(num_windows), function(x) subseq(aastringset, start=x, width=n))
      
      return(windows)
    }
    
    #Function to generate peptides for all uniprot IDs
    generate_peptides <- function(uniprot_ids) {
      all_peptides <- rbindlist(lapply(uniprot_ids, function(uniprot_id){
        reference_sequence <- get_protein(uniprot_id)
        windows <- do.call(c, create_sliding_windows(reference_sequence, pept_size))
        peptide_df <- data.table(position=seq(length(windows)), reference=names(windows), peptide=as.character(windows))
        return(peptide_df)
      }))
      return(all_peptides)
    }
    
    download_tcell_assay_data <- reactive({
      query_params <- list()
      query_params[['source_organism_name']] = paste0('eq.',virus)
      query_params[['host_organism_name']] = 'eq.Homo sapiens (human)'
      query_params[['structure_type']] = 'eq.Linear peptide'
      query_params[['mhc_class']] = 'eq.I'
      query_params[['qualitative_measure']] = 'neq.Negative'
      query_params[['select']] = 'curated_source_antigen,linear_sequence_length,linear_sequence,parent_source_antigen_name,structure_id,tcell_id,structure_iri'
      query_params[['order']] = 'reference_id'

      all_tcell_assays <- iq_query('tcell_search',query_params)

      return(all_tcell_assays)
    })
    
    preload_tcell_assay_data <- reactive({
      tcell_assays <- fread("data/tcell_assay_data.csv")
      return(tcell_assays)
    })
    
    parse_tcell_assay_data <- reactive({
      if (input$usePreloaded) {
        tcell_assays <- req(preload_tcell_assay_data())
      } else {
        tcell_assays <- req(download_tcell_assay_data())
      }

      tcell_assays <- tcell_assays[!is.na(curated_source_antigen.starting_position)]
      tcell_assays <- tcell_assays[linear_sequence_length>=pept_size]
      
      tcell_assays[,uniprot_id:=str_extract(parent_source_antigen_name, "(?<=UniProt:)[A-Z0-9]+")]
      
      peptides <- tcell_assays[,.(peptide=create_sliding_windows(linear_sequence, pept_size)),by=.(structure_id,tcell_id)]
      tcell_assays <- merge.data.table(tcell_assays, peptides, by=c("structure_id","tcell_id"))
      return(tcell_assays)
    })
    
    preload_peptides_data <- function(){
      load("data/precalculated_peptides.Rdata")
      return(all_peptides)
    }    
    
    generate_uniprot_peptides <- reactive({
      req(parse_tcell_assay_data())
      
      if (input$usePreloaded) {
        return(preload_peptides_data())
      }
      
      # Generate peptides from UniProt
      link_table <- fread("data/uniprot_nextclade_link.tsv")
      
      uniprot_ids <- parse_tcell_assay_data()[,unique(uniprot_id)]
      all_peptides <- generate_peptides(uniprot_ids)
      all_peptides[,uniprot_id:=str_split(reference,"\\|",simplify = T)[,2]]
      all_peptides <- merge.data.table(all_peptides,link_table,by="uniprot_id")
      all_peptides[,reference:=NULL]
      
      #Remove duplicate peptides of ORF1ab that are already in ORF1a
      all_peptides <- all_peptides[!(cdsName=="ORF1ab"&position<4398)]
      return(all_peptides)
    })
    

    
    filter_tested_peptides <- reactive({
      
      tcell_assays <- parse_tcell_assay_data()
      uniprot_peptides <- generate_uniprot_peptides()
      tested_peptides <- merge.data.table(tcell_assays[,.(positive_assays=.N),.(peptide,structure_iri)],
                                                      uniprot_peptides, 
                                                      by="peptide")
      return(tested_peptides)
    })
    
    output$cdsSelect <- renderUI({
      req(filter_tested_peptides())
      choices <- filter_tested_peptides()[order(cdsName),unique(cdsName)]
      selectizeInput(session$ns("cdsSelect"),"Select CDS:", choices, selected=choices, multiple=F)
    })
    
    selected_cds <- debounce(reactive({input$cdsSelect}), 1000)
    
    output$pepPlot <- renderPlotly({
      
      req(generate_uniprot_peptides())
      req(filter_tested_peptides())
      req(selected_cds())
      
      tested_peptides <- filter_tested_peptides()
      uniprot_peptides <- generate_uniprot_peptides()
      selected_cds <- selected_cds()

      df <- tested_peptides[cdsName == selected_cds, .(n_epitopes=.N, positive_assays=sum(positive_assays)),.(peptide,uniprot_id,position,cdsName)]
      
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
      tcell_assays <- req(parse_tcell_assay_data())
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
    
    output$detailsTable <- renderDT({
      
      tcell_assays <- req(parse_tcell_assay_data())
      
      if (isTruthy(input$peptSelect)) {
        rows <- tcell_assays[peptide == input$peptSelect]
      } else if (isTruthy(selected_peptide())) {
        selected_data <- selected_peptide()
        rows <- tcell_assays[peptide == selected_data$peptide]
      } else {
        return(datatable(data.frame(Message = "Click a marker to view details.")))
      }
      
      if (nrow(rows) == 0)
        return(datatable(data.frame(Message = "No epitope/assay data available.")))
      
      rows[,IEDB_link := sprintf(
        '<a href="https://www.iedb.org/epitope/%s" target="_blank">%s</a>',
        str_remove(structure_iri, "IEDB_EPITOPE:"),
        str_remove(structure_iri, "IEDB_EPITOPE:")
      )]
      
      rows <- rows[,.(positive_assays=.N),.(IEDB_link,peptide, curated_source_antigen.accession,curated_source_antigen.name, linear_sequence, linear_sequence_length)]
      
      datatable(
        rows,
        rownames = F,
        escape = -1,
        extensions = "FixedHeader",
        options = list(
          paging = F,
          scrollY = 300,
          scrollX = T,
          fixedHeader = T
        )
      )
    })
    
    return(
      list(
        data = filter_tested_peptides,
        peptides = generate_uniprot_peptides
      )
    )
  })
}





