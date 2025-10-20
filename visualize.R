# Load required libraries
library(shiny)
library(dplyr)
#library(shinyWidgets)


source('tims-method-functions.R')


# Define UI
ui = fluidPage(
  title="Slice-PASEF method visualisation",
  sidebarLayout(
    sidebarPanel(
      # width settings
      width=5,
      tags$head(
        tags$style(type="text/css", ".well { min-width: 310px; max-width: 310px;}")
      ),
      tags$style(HTML(".side-by-side { display: flex; justify-content: space-between; align-items: center;}")),
      tags$style(HTML(".small-text, .small-text select, .small-text textarea { font-size: 85%; }")),
      tags$style(HTML(".small-text input { font-size: 90%; }")),
      tags$style(HTML(".form-group { margin-bottom: 8px !important; }")),
      tags$style(HTML(".well { padding: 10px !important; }")),
      
      div(class="small-text",
      
        tags$div(
          tags$h4("Upload method"),
          fileInput("method_file", "Select method file", accept=c(".zip", ".txt")),
		  #tags$h4("Upload report"),
		  #fileInput("diann", "Select DIA-NN report", accept=c(".tsv", ".parquet")),
        ) 
      )
    ),
    mainPanel(
      tags$h2("Slice-PASEF method visualisation"),
      plotOutput("method_plot"),
      textOutput("align_message"),
      #plotOutput("windows_plot"),
      width=7
    )
  )
)

# Define server logic
server = function(input, output, session) {

  method_data = reactiveVal(NULL)
  error_message = reactiveVal(NULL)
  lib_processed = reactiveVal(NULL)
  
  observeEvent(input$method_file, {
    error_message(NULL)
    method_path = input$method_file$datapath
    cat('reading method file...\n')
	print(input$method_file$datapath)
	
	if(endsWith(input$method_file$datapath, '.zip')){ 
	    cat('this is a zip!')
		tempdir_unzip <- tempdir()
		zip::unzip(zipfile=input$method_file$datapath, exdir = tempdir_unzip)
		
		txt_files = list.files(tempdir_unzip, pattern = "\\.txt$", full.names = TRUE)
		if (length(txt_files) != 1) stop("Zip file should contain exactly one .txt file.")
		method_path = txt_files[1]
    }
	print(method_path)

    method_data(read.csv(method_path, check.names=F))
	if(endsWith(input$method_file$datapath, '.zip')) file.remove(txt_files[1])
  })
   
  output$error_message = renderText({
    error_message()
  })
  
  
  output$method_plot = renderPlot({
    validate(
      need(!is.null(method_data()), "Please upload a method file."),
    )
    
    par(lend=1, mar=c(4.2,5,3.7,2)*0.8, mgp=c(2,1,0), font.main=1, cex.main=1.2)
    
    layout(matrix(1:2, nrow=2), heights=c(1,0.6))
	plot_from_df2(df=method_data(), calib=lib_processed())

    
  }, width=600, height=650)
  
  
}

shinyApp(ui, server)