download_df_ui <- function(id, label = "Download Data") {
  ns <- NS(id)
  downloadButton(ns("download_data"), label)
}

download_df_server <- function(id, data) {
  moduleServer(id, function(input, output, session) {
    output$download_data <- downloadHandler(
      filename = function() {
        paste0("data-", Sys.Date(), ".csv")
      },
      content = function(file) {
        df <- data()
        write.csv(data(), file, row.names = FALSE)
      }
    )
  })
}