# UI
predictions_table_UI <- function(id) {
  ns <- NS(id)  # Create namespace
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
               title = "Prediction Results",
               status = "info",
               solidHeader = TRUE,
               withSpinner(DTOutput(ns("tbl")), caption = "Predicting Tcell activation score for affected epitopes")
             ),
             box(
               width = NULL,
               title = "Binding Perturbation Heatmap",
               status = "success",
               solidHeader = TRUE,
               withSpinner(plotOutput(ns("perturb_heatmap"), height = "600px"), caption = "Preparing perturbation plot")
             )
      ),
      column(width = 2,
             box(
               width = NULL,
               title = "Filter Selection",
               status = "warning",
               solidHeader = TRUE,
               uiOutput(ns("cdsSelect")),
               uiOutput(ns("pangoSelect")),
               uiOutput(ns("peptSelect")),
               uiOutput(ns("allele_select"))
             )
      )
    )
  )
}

# Server
predictions_table_server <- function(id, nextclade_data, tcell_data, uniprot_peptides) {
  moduleServer(id, function(input, output, session) {
    
    parse_prediction_output <- function(prediction_data){
      rank_columns <- c(1,seq(1,ncol(prediction_data)-4,2)+5)
      rank_data <- prediction_data[,..rank_columns]
      rank_data <- melt(rank_data, id.vars="Peptide", value.name = "rank", variable.name="allele")
      rank_data[,allele:=str_remove(allele,"%Rank_")]
      
      score_columns <- c(1,seq(1,ncol(prediction_data)-4,2)+4)
      score_data <- prediction_data[,..score_columns]
      score_data <- melt(score_data, id.vars="Peptide", value.name = "score", variable.name="allele")
      score_data[,allele:=str_remove(allele,"Score_")]
      
      prediction_output <- merge.data.table(rank_data, score_data, by=c("Peptide","allele"))
      
      setnames(prediction_output,"Peptide","peptide")

      prediction_output[,HLA_gene:=str_sub(allele,1,1)]
      prediction_output[,HLA_allele:=str_sub(allele,2,3)]
      prediction_output[,HLA_protein:=str_sub(allele,4,5)]
      
      # Return the output data table
      return(prediction_output)
    }
    
    output$cdsSelect <- renderUI({
      req(tcell_data())
      choices <- tcell_data()[order(cdsName),unique(cdsName)]
      selectizeInput(session$ns("cdsSelect"),"Select CDS:", choices, selected=choices, multiple=F)
    })
    
    output$pangoSelect <- renderUI({
      choices <- nextclade_data()[order(Nextclade_pango),unique(Nextclade_pango)]
      selectizeInput(session$ns("pangoSelect"),"Select Pango lineage:", choices, selected=choices, multiple=T)
    })
    
    output$allele_select <- renderUI({
      selectizeInput(session$ns("allele_select"), "Select HLA-I allele:", choices = HLA_alleles, selected = HLA_rep, multiple = T)
    })
    
    selected_cds <- debounce(reactive({input$cdsSelect}), 500)
    selected_pango <- debounce(reactive({input$pangoSelect}), 500)
    allele_select_reactive <- debounce(reactive({input$allele_select}), 500)
    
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
    
    selected_peptide <- reactive({
      click <- event_data("plotly_click", source = "pepPlot_src")
      if (is.null(click)) return(NULL)
      return(click[["customdata"]])
    })
    
    output$peptSelect <- renderUI({
      combined_data <-  req(combined_data())
      combined_data <- combined_data[type=="binding-lost"]
      choices <- combined_data[,unique(peptide)]
      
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
    
    peptide_predictions <- reactive({
      
      affected_peptides <-  req(affected_peptides())
      
      HLA_string <- paste(req(allele_select_reactive()), collapse = ",")
      
      #Predict binding for wild type peptides
      wild_type_peptides <- affected_peptides[,.N,peptide]
      
      tmp_wt_input <- tempfile("wt_peptides.faa")

      wild_type_peptides_stringset <- wild_type_peptides[,AAStringSet(peptide)]
      names(wild_type_peptides_stringset) <- wild_type_peptides[,peptide]
      writeXStringSet(wild_type_peptides_stringset, tmp_wt_input, format = "fasta")
      
      mixmhcpred_results <- MixMHCpred$run_MixMHCpred(tmp_wt_input, HLA_string)
      prediction_results <- as.data.table(mixmhcpred_results[[2]])
      wt_predictions <- parse_prediction_output(prediction_results)

      #Predict binding for mutant peptides
      mutant_peptides <- affected_peptides[,.N,mutant]
      
      tmp_mut_input <- tempfile("mut_peptides.faa")
      
      mut_peptides_stringset <- mutant_peptides[,AAStringSet(mutant)]
      names(mut_peptides_stringset) <- mutant_peptides[,mutant]
      writeXStringSet(mut_peptides_stringset, tmp_mut_input, format = "fasta")
      
      mixmhcpred_results <- MixMHCpred$run_MixMHCpred(tmp_mut_input, HLA_string)
      prediction_results <- as.data.table(mixmhcpred_results[[2]])
      mut_predictions <- parse_prediction_output(prediction_results)

      return(
        list(
          wildtype = wt_predictions,
          mutant = mut_predictions
        )
      )
    })
    
    combined_data <- reactive({
      selected_pango <- req(selected_pango())
      selected_cds <- req(selected_cds())
      peptide_predictions <- req(peptide_predictions())
      affected_peptides <- req(affected_peptides())

      wt_predictions <- peptide_predictions()$wildtype
      mut_predictions <- peptide_predictions()$mutant
      
      combined <- merge.data.table(affected_peptides, mut_predictions, by.x="mutant", by.y="peptide", allow.cartesian = T)
      combined <- merge.data.table(combined, wt_predictions, by=c("peptide","allele","HLA_gene","HLA_allele","HLA_protein"), suffixes = c("_mut","_wt"))
      combined[,perturb:=(rank_wt/rank_mut)-(rank_mut/rank_wt)]
      
      combined <- combined[Nextclade_pango%in%selected_pango][cdsName==selected_cds]
      
      combined[,pre_binding:=`rank_wt`<0.5]
      combined[,post_binding:=`rank_mut`<0.5]
      combined[,type:=ifelse(pre_binding&post_binding,"binding-retained","")]
      combined[,type:=ifelse(pre_binding&!post_binding,"binding-lost",type)]
      combined[,type:=ifelse(!pre_binding&post_binding,"binding-gained",type)]
      combined[,type:=ifelse(!pre_binding&!post_binding,"no-binding",type)]
      combined[,type:=factor(type,levels=c("binding-lost","binding-gained","binding-retained","no-binding"), ordered = T)]
      
      return(combined)
    })
    
    output$pepPlot <- renderPlotly({
      
      affected_peptides <- req(affected_peptides())
      uniprot_peptides <- req(uniprot_peptides())
      tested_peptides <- req(tcell_data())
        
      selected_cds <- req(selected_cds())
      selected_pango <- req(selected_pango())
      
      combined_data <-  req(combined_data())
      
      combined_data <- combined_data[Nextclade_pango%in%selected_pango][cdsName==selected_cds][type=="binding-lost"]
      
      df <- tested_peptides[peptide%in%combined_data[,peptide]][cdsName == selected_cds, .(n_epitopes=.N, positive_assays=sum(positive_assays)),.(peptide,uniprot_id,position,cdsName)]
      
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
    
    output$perturb_heatmap <- renderPlot({
      plotdata <- req(combined_data())
      plotdata <- plotdata[type=="binding-lost",.N,.(allele,Nextclade_pango)]

      ggplot(plotdata) +
        geom_tile(aes(x=allele, y=Nextclade_pango, fill=N)) +
        scale_fill_viridis_c(option = "plasma") +
        theme_minimal() +
        theme(text = element_text(size = 14),
              axis.text.x = element_text(angle=90, vjust=0.5)) +
        labs(x="HLA alleles", y="Pangolin clades", fill="Number of lost peptides")
    })
    
    output$tbl <- DT::renderDT({
      selected_cds <- req(selected_cds())
      selected_pango <- req(selected_pango())
      combined_data <- req(combined_data())
      
      combined_data <- combined_data[Nextclade_pango%in%selected_pango][cdsName==selected_cds][type=="binding-lost"]
      
      if (isTruthy(input$peptSelect)) {
        combined_data <- combined_data[peptide == input$peptSelect]
      } else if (isTruthy(selected_peptide())) {
        combined_data <- combined_data[peptide == selected_peptide()$peptide]
      } else {
        return(datatable(data.frame(Message = "Click a marker to view details.")))
      }
      
      if (nrow(combined_data) == 0)
        return(datatable(data.frame(Message = "No affected epitope available.")))
      
      datatable(
        combined_data,
        rownames = F,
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
        data = combined_data
      )
    )
  })
}
