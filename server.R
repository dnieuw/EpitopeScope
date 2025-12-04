function(input, output, session) {
  
  output$menu <- renderMenu({
    sidebarMenu(
        # Setting id makes input$tabs give the tabName of currently-selected tab
        id = "tabs",
        menuItem("Welcome", tabName = "welcome_tab"),
        menuItem("IEDB Assay Data", tabName = "assay_tab"),
        menuItem("Nextclade Mutants", tabName = "nextclade_tab"),
        menuItem("Peptide Predictions", tabName = "peptide_tab"),
        menuItem("HLA-I Population data", tabName = "umap_tab")
      )
  })
  
  #### Module calls
  assay_server_output <- assay_table_server("table1")
  
  mutation_server_output <- mutations_table_server("table2",
                                                   tcell_data = assay_server_output$data, 
                                                   uniprot_peptides = assay_server_output$peptides)
  
  predictions <- predictions_table_server("table3", 
                           nextclade_data = mutation_server_output$data, 
                           tcell_data = assay_server_output$data, 
                           uniprot_peptides = assay_server_output$peptides)
  
  UMAP_plot_server("plot1", combined_data = predictions$data)
}
