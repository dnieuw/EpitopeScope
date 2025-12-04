# UI
UMAP_plot_UI <- function(id) {
  ns <- NS(id)  # Create namespace
  tagList(
    fluidRow(
      column(width = 10,
             box(
               width = NULL,
               title = "HLA-I Population Structure (UMAP)",
               status = "primary",
               solidHeader = TRUE,
               withSpinner(plotlyOutput(ns("umapPlot"), height = "600px"), caption = "Loading population data")
             ),
             box(
               width = NULL,
               title = "Population Impact of Binding Loss",
               status = "success",
               solidHeader = TRUE,
               withSpinner(plotlyOutput(ns("perturb_heatmap"), height = "600px"), caption = "Preparing perturbation plot"),
               actionButton(ns("reset_clicked_data"), "Reset Selection")
             )
      ),
      column(width = 2,
             box(
               width = NULL,
               title = "Filter Selection",
               status = "warning",
               solidHeader = TRUE,
               uiOutput(ns("pangoSelect"))
             )
      )
    )
  )
}

#Server
UMAP_plot_server <- function(id, combined_data) {
  moduleServer(id, function(input, output, session) {
  
    frequency_data <- reactive({
      freq_data <- fread("data/frequency_data.tsv")
      freq_data[,HLA_allele:=formatC(HLA_allele, width = 2, format = "d", flag = "0")]
      
      return(freq_data)
    })
    
    output$pangoSelect <- renderUI({
      choices <- combined_data()[order(Nextclade_pango),unique(Nextclade_pango)]
      selectInput(session$ns("pangoSelect"),"Select Pango lineage:", choices)
    })
    
    selected_pango <- debounce(reactive({input$pangoSelect}), 500)
    
    umap_layout <- reactive({
      
      freq_data <- req(frequency_data())
      
      freq_data_cast <- dcast(freq_data, Population + Ethnicity + Country ~ HLA_gene + HLA_allele, value.var = "scaled_freq")
      freq_data_cast[Ethnicity %in% c("", "Unknown"), Ethnicity := "Unspecified"]
      
      # Impute missing values by mean frequency
      freq_data_melt <- melt(freq_data_cast, variable.name = "allele", value.name = "scaled_freq",
                             id.vars = c("Population", "Ethnicity", "Country"))
      freq_data_melt[, avg_freq := mean(scaled_freq, na.rm = TRUE), by = allele]
      freq_data_melt[is.na(scaled_freq), scaled_freq := avg_freq]
      
      freq_data_cast <- dcast(freq_data_melt, Population + Ethnicity + Country ~ allele, value.var = "scaled_freq")

      freq_data_matrix <- as.matrix(freq_data_cast[, 4:ncol(freq_data_cast)])
      rownames(freq_data_matrix) <- paste(freq_data_cast$Population, freq_data_cast$Ethnicity, freq_data_cast$Country, sep = "|")
      freq_data_matrix[is.na(freq_data_matrix)] <- 0
      freq_data_matrix[!is.finite(freq_data_matrix)] <- 0

      freq_data_umap <- umap(freq_data_matrix, random_state = 1337)
      freq_data_umap_layout <- as.data.table(freq_data_umap$layout)
      freq_data_umap_layout[, lineage := rownames(freq_data_matrix)]

      freq_data_umap_hdbscan <- hdbscan(freq_data_umap_layout[, .(V1, V2)], minPts = 20)
      freq_data_umap_layout[, cluster := as.character(freq_data_umap_hdbscan$cluster)]
      freq_data_umap_layout[cluster == "0", cluster := NA]

      freq_data_umap_layout[, c("Population", "Ethnicity", "Country") := tstrsplit(lineage, "|", fixed = TRUE)]
      freq_data_umap_layout[, lineage := NULL]
      freq_data_umap_layout[, Continent := country_to_continent[Country]]

      freq_data_umap_layout <- merge.data.table(freq_data_umap_layout, freq_data[,.N,.(Population,SampleSize)][,.(Population,SampleSize)], 
                                    by = "Population")
      
      freq_data_umap_layout <- merge.data.table(freq_data_umap_layout, freq_data_cast,
                                    by = c("Population", "Ethnicity", "Country"))
    
      return(freq_data_umap_layout)
    })
    
    scaled_frequency_data <- reactive({
      combined_data <- req(combined_data())
      freq_data <- req(frequency_data())
      
      selected_pango <- req(selected_pango())
      
      combined_subset <- combined_data[type=="binding-lost",.(n_lost=.N/.N),.(peptide, HLA_gene, HLA_allele, Nextclade_pango)][Nextclade_pango==selected_pango][,.(total_lost=sum(n_lost)), .(Nextclade_pango,HLA_gene, HLA_allele)]
      
      merged_data <- merge.data.table(combined_subset, freq_data[,.(HLA_gene,HLA_allele,Population,scaled_freq)], by=c("HLA_gene","HLA_allele"), all=T, allow.cartesian = T)
      merged_data[,weighted_lost:=total_lost*scaled_freq]
      merged_data[is.na(Nextclade_pango),Nextclade_pango:=selected_pango]
      
      return(merged_data)
    })
    
    # Reactive values to store click data
    clicked_data <- reactiveVal(NULL)
    
    # Observe button press to reset
    observeEvent(input$reset_clicked_data, {
      clicked_data(NULL)
    })
    
    # Observe click events
    observeEvent(event_data("plotly_click"), {
      click <- event_data("plotly_click")
      
      if (is.null(clicked_data())) {
        # First click - initialize with the click customdata
        clicked_data(click$customdata)
      } else {
        # Subsequent clicks - append customdata
        clicked_data(rbind(clicked_data(), click$customdata))
      }
    })
    
    # Observe lasso/selection events
    observeEvent(event_data("plotly_selected"), {
      selected <- event_data("plotly_selected")
      
      if (is.null(clicked_data())) {
        # First selection - initialize with the selection customdata
        clicked_data(selected$customdata)
      } else {
        # Subsequent selections - append customdata
        clicked_data(rbind(clicked_data(), selected$customdata))
      }
    })
    
    output$perturb_heatmap <- renderPlotly({
      plotdata <- req(scaled_frequency_data())
      
      shiny::validate(
        need(!is.null(clicked_data()), "No point clicked yet.")
      )
      
      selection <- as.data.table(clicked_data())
      plotdata <- merge.data.table(plotdata, selection[,.(Population, Ethnicity, Country, cluster_named)], by="Population")
      
      p <- ggplot(plotdata) +
        geom_tile(
          aes(
            x = paste(HLA_gene, HLA_allele),
            y = Population,
            fill = weighted_lost,
            text = paste0(
              "Cluster: ", cluster_named,
              "<br>Ethnicity: ", Ethnicity,
              "<br>Country: ", Country,
              "<br>Total lost: ", total_lost,
              "<br>Weighted lost: ", weighted_lost
            )
          )
        ) +
        scale_fill_viridis_c(option = "plasma") +
        facet_grid(cluster_named ~ ., scales = "free_y", space = "free_y") +
        theme_minimal() +
        theme(
          axis.text.x = element_text(angle = 90, vjust = 0.5)
        ) +
        labs(
          x = "HLA alleles",
          y = "Pangolin clades",
          fill = "Weighted recognition loss"
        )
      
      ggplotly(p, tooltip = "text")
    })
    
    output$umapPlot <- renderPlotly({
      
      plotdata <- req(umap_layout())
      
      hull_groups <- plotdata[!is.na(cluster), .(hull = .I[chull(V1, V2)]), by = cluster]
      
      cluster_naming <- plotdata[!is.na(cluster),.N,.(cluster,Ethnicity)][order(-N),.SD[1],cluster][,setNames(paste(cluster,Ethnicity), cluster)]
      
      plotdata[,cluster_named:=cluster_naming[cluster]]
      
      extra_colors <- c(RColorBrewer::brewer.pal(9, "Set1"), RColorBrewer::brewer.pal(12, "Set3"))
      
      create_interactive_plot <- function(plotdata, hull_groups, extra_colors) {
        
        # Initialize empty plot
        fig <- plot_ly()
        
        # Add polygon layers (hulls) for each cluster
        if (!is.null(hull_groups) && nrow(hull_groups) > 0) {
          hull_data <- plotdata[hull_groups$hull, ]
          
          # Get unique clusters
          unique_clusters <- unique(hull_data$cluster_named)
          
          # Set3 palette colors (matching RColorBrewer Set3)
          set3_colors <- c('#8DD3C7', '#FFFFB3', '#BEBADA', '#FB8072', '#80B1D3', 
                           '#FDB462', '#B3DE69', '#FCCDE5', '#D9D9D9', '#BC80BD', 
                           '#CCEBC5', '#FFED6F')
          
          # Add a polygon trace for each cluster
          for (i in seq_along(unique_clusters)) {
            c <- unique_clusters[i]
            cluster_hull <- hull_data[hull_data$cluster_named == c, ]
            
            fig <- fig %>%
              add_trace(
                data = cluster_hull,
                x = ~V1,
                y = ~V2,
                type = 'scatter',
                mode = 'lines',
                fill = 'toself',
                fillcolor = set3_colors[i %% length(set3_colors) + 1],
                opacity = 0.5,
                line = list(color = set3_colors[i %% length(set3_colors) + 1], width = 0),
                name = c,
                legendgroup = paste0('cluster_', i),
                showlegend = TRUE,
                hoverinfo = 'text',
                text = ~paste('Cluster:', c)
              )
          }
        }
        
        # Add scatter points with color by Ethnicity and size by SampleSize
        unique_ethnicities <- unique(plotdata$Ethnicity)
        
        # Create names color vector 
        names(extra_colors) <- unique_ethnicities
        
        for (ethnicity in unique_ethnicities) {
          ethnicity_data <- plotdata[plotdata$Ethnicity == ethnicity, ]
          
          # Get color for this ethnicity
          ethnicity_color <- if (!is.null(extra_colors) && ethnicity %in% names(extra_colors)) {
            extra_colors[ethnicity]
          } else {
            NULL
          }
          
          hoverdata <- split(ethnicity_data, seq_len(nrow(ethnicity_data)))
          
          fig <- fig %>%
            add_trace(
              data = ethnicity_data,
              x = ~V1,
              y = ~V2,
              type = 'scatter',
              mode = 'markers',
              marker = list(
                size = ~scales::rescale(SampleSize, to = c(5, 20), from = range(plotdata$SampleSize)),
                color = ethnicity_color,
                opacity = 1,
                line = list(color = 'white', width = 0.5)
              ),
              name = ethnicity,
              legendgroup = paste0('ethnicity_', ethnicity),
              showlegend = TRUE,
              customdata = hoverdata,
              hovertemplate = paste(
                "<b>Population:</b> %{customdata.Population}<br>",
                "<b>Country:</b> %{customdata.Country}<br>",
                "<b>Ethnicity:</b> %{customdata.Ethnicity}<br>",
                "<b>Study Size:</b> %{customdata.SampleSize}<br>",
                "<b>Cluster name:</b> %{customdata.cluster_named}<br>",
                "<extra></extra>"
              )
            )
        }
        
        # Update layout
        fig <- fig %>%
          layout(
            title = list(text = "HLA gene A/B profiling", font = list(size = 16)),
            xaxis = list(title = "UMAP1"),
            yaxis = list(title = "UMAP2"),
            hovermode = 'closest',
            legend = list(
              orientation = "v",
              yanchor = "top",
              y = 1,
              xanchor = "left",
              x = 1.02
            ),
            margin = list(r = 150)
          )
        
        return(fig)
      }
      
      fig <- create_interactive_plot(plotdata, hull_groups, extra_colors)
      
      # Configure click events
      fig %>%
        event_register('plotly_click') %>%
        event_register('plotly_selected') %>%
        config(
          modeBarButtonsToAdd = "lasso2d"
        )
      
      return(fig)
    })
  })
}