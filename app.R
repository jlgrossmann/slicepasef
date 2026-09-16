# Load required libraries
for(p in c('arrow', 'data.table', 'dplyr', 'MASS', 'scales', 'shiny', 'shinyWidgets', 'zip')) if(!requireNamespace(p, quietly=T)) install.packages(p, repos='https://cloud.r-project.org')
library(shiny)
library(dplyr)
library(shinyWidgets)


source('tims-method-functions.R')


# Define UI
ui = navbarPage(
  "Slice-PASEF tools",

  header = tags$head(
    tags$style(type="text/css", ".well { min-width: 310px; max-width: 310px;}"),
    tags$style(HTML(".side-by-side { display: flex; justify-content: space-between; align-items: center;}")),
    tags$style(HTML(".small-text, .small-text select, .small-text textarea { font-size: 85%; }")),
    tags$style(HTML(".small-text input { font-size: 90%; }")),
    tags$style(HTML(".form-group { margin-bottom: 8px !important; }")),
    tags$style(HTML(".well { padding: 10px !important; }")),
    tags$style(HTML("h4 { margin-top: 6px !important; margin-bottom: 3px !important; }")),
    tags$style(HTML("hr { margin-top: 6px !important; margin-bottom: 6px !important; }")),
    tags$style(HTML(".input-group { margin-bottom: 2px !important; }")),
    tags$style(HTML(".shiny-input-container .progress { height: 3px !important; margin-top: 2px !important; margin-bottom: 0 !important; border-radius: 0 !important; box-shadow: none !important; }")),
    tags$style(HTML("#IM_tol, #min_hits { height: 26px !important; padding-top: 2px !important; padding-bottom: 2px !important; }")),
    tags$style(HTML("#run ~ .selectize-control .selectize-input { font-size: 90% !important; min-height: 26px !important; max-height: 26px !important; padding: 2px 8px !important; line-height: 22px !important; overflow: hidden !important; white-space: nowrap !important; text-overflow: ellipsis !important; }")),
    tags$style(HTML("#charges-label { display: inline !important; margin-right: 6px; } #charges .shiny-options-group { display: inline !important; }"))
  ),

  # --- Generate tab ---
  tabPanel("Method generation",
    sidebarLayout(
      sidebarPanel(
        width=5,
        div(class="small-text",
          tags$div(
            div(style='margin-bottom:6px;',
              shinyWidgets::radioGroupButtons('mode', choices=c('simplified', 'advanced'), selected='simplified', justified=T, size='xs')
            ),
            tags$h4("Library settings"),
            fileInput("lib_file", "Select library", accept=c(".tsv", ".parquet")),

            div(class = "side-by-side",
              div(style = "flex: 0 0 75%;", textAreaInput("lib_filter", "pre-filter library (dplyr syntax)", value="")),
              div(style = "flex: 0 0 20%;", checkboxInput("lib_apply_filter", "apply filter"))
            ),
            checkboxGroupInput("charges", label='Charges to include', choices=2, selected=2, inline=T),
            sliderInput("IM_range", "Select IM range", min=0.5, max=2, value = c(0.75, 1.5), step=0.01),
            sliderInput("mz_range", "Select m/z range", min=300, max=1500, value = c(400, 1000), step=10),
            conditionalPanel(condition='input.mode == "advanced"',
              sliderInput("IM_quants", "Select IM inclusion quantiles", min=0, max=1, value = c(0.035, 0.92), step=0.005),
              div(class = "side-by-side",
                div(style = "flex: 0 0 40%;", textInput("IM_tol", label="min IM width", value=0.1)),
                div(style = "flex: 0 0 50%;",  textInput("min_hits", label="min precursors per mz", value = ""))
              )
            ),

            hr(),
            tags$h4("Calibration settings"),
            fileInput("diann", "Select DIA-NN report", accept=c(".tsv", ".parquet")),
            selectInput("run", "Select run for IM alignment", NULL),

            hr(),
            tags$h4("Slice-PASEF method settings"),
            div(class = "side-by-side", style = "align-items: flex-start;",
              div(style = "flex: 0 0 48%;", shinyWidgets::sliderTextInput("frames", "Frames", choices=1:8)),
              div(style = "flex: 0 0 48%;", sliderInput("steps", "Windows per frame", min=1, max=24, value=15, step=1))
            ),
            conditionalPanel(condition='input.mode == "advanced"',
              div(class = "side-by-side", style = "align-items: flex-start;",
                div(style = "flex: 0 0 48%;", sliderInput("subcycles", "Subcycles", min=1, max=1, value=1, step=1)),
                div(style = "flex: 0 0 48%;", sliderInput("overlap", "Overlap", min=1, max=1, value=1, step=1))
              ),
              selectInput("shuffle_subs", "Shuffle subcycles", 'no')
            ),
            div(class = "side-by-side", style = "align-items: flex-start;",
              div(style = "flex: 0 0 48%;", shinyWidgets::sliderTextInput("repeats", "Repeats", choices=1:10)),
              div(style = "flex: 0 0 48%;", shinyWidgets::sliderTextInput("ms1_dutycycle", "MS1 frequency", choices=c('2'), pre='1/'))
            ),
            div(class = "side-by-side", style = "align-items: center;",
                tags$label(HTML("File name<br>prefix"), style = "margin: 0 6px 0 0;"),
                div(style = "flex: 1; margin: 0 6px 0 0;", textInput("prefix", label=NULL, value='Slice-PASEF')),
                actionButton("downloadBtn", icon("download"))
            ),
          )
        )
      ),
      mainPanel(
        tags$h2("Slice-PASEF method generator"),
        textOutput("error_message"),
        plotOutput("lib_plot"),
        textOutput("align_message"),
        plotOutput("windows_plot"),
        width=7
      )
    )
  ),

  # --- Visualize tab ---
  tabPanel("Method visualisation",
    sidebarLayout(
      sidebarPanel(
        width=5,
        div(class="small-text",
          tags$div(
            tags$h4("Upload method"),
            fileInput("method_file", "Select method file", accept=c(".zip", ".txt")),
          )
        )
      ),
      mainPanel(
        tags$h2("Slice-PASEF method visualisation"),
        textOutput("viz_error_message"),
        plotOutput("method_plot"),
        width=7
      )
    )
  )
)


# Define server logic
options(shiny.maxRequestSize=5*1024^3)  # upload limit 5 GiB
server = function(input, output, session) {

  simplified = reactive(!identical(input$mode, 'advanced'))

  # --- Generate tab reactive values ---
  lib_data = reactiveVal(NULL)
  lib_filtered = reactiveVal(NULL)
  lib_processed = reactiveVal(NULL)
  method = reactiveVal(NULL)
  error_message = reactiveVal(NULL)
  align_message = reactiveVal(NULL)
  min_hits_auto = reactiveVal("10")

  # --- Visualize tab reactive values ---
  viz_method_data = reactiveVal(NULL)
  viz_error_message = reactiveVal(NULL)


  # === Generate tab server logic ===

  observeEvent(input$lib_file, {
    error_message(NULL)
    lib_path = input$lib_file$datapath
    cat('reading library...\n')
    if(endsWith(lib_path, 'tsv')) lib = data.table::fread(lib_path) %>% as.data.frame() else lib = arrow::read_parquet(lib_path) %>% as.data.frame()
    ren = c('PrecursorCharge'='Precursor.Charge', 'IonMobility'='IM', 'PrecursorMz'='Precursor.Mz', 'ModifiedPeptideSequence'='ModifiedPeptide', 'ModifiedPeptide'='Modified.Sequence')
    for(n in names(ren)) if(n%in%names(lib)) names(lib)[names(lib)==n] = ren[n]

    if(!'Precursor.Id'%in%colnames(lib)){
      tryCatch({
        lib$Precursor.Id = paste0(lib[,'Modified.Sequence'], lib[,'Precursor.Charge'])
        lib = lib[!duplicated(lib$Precursor.Id),]
        cat('added Precursor.Id column to library')
      }, error=function(e) error_message('Error: the library needs to have either a Precursor.Id column or a ModifiedPeptide(Sequence)/Modified.Sequence and PrecursorCharge/Precursor.Charge column'))
    }

    if(!'Precursor.Charge'%in%colnames(lib)){
      tryCatch({
        lib$Precursor.Charge = sapply(lib$Precursor.Id, function(x) as.numeric(substr(x, nchar(x), nchar(x))))
        cat('added Precursor.Charge column to library')
      }, error=function(e) error_message('Error: the library needs to have either a Precursor.Charge/PrecursorCharge column or a Precursor.Id column that Precursor.Charge can be deduced from.'))
    }

    if('Run'%in%colnames(lib)){
      cat('This library looks like a DIA-NN report. Using the first occurence of each Precursor.Id.')
      lib = lib[!duplicated(lib$Precursor.Id),c('Precursor.Id', 'Precursor.Mz', 'IM', 'Precursor.Charge')]
    }

    if(!all(c('Precursor.Mz', 'IM') %in% colnames(lib))) {
      error_message('Error: the library has no Precursor.Mz/PrecursorMz or IM/IonMobility columns.')
      return(NULL)
    }

    lib = lib[!duplicated(lib$Precursor.Id),c('Precursor.Id', 'Precursor.Mz', 'IM', 'Precursor.Charge')]

    updateCheckboxGroupInput(session, inputId="charges", choices=sort(unique(lib$Precursor.Charge)), selected=2, inline=T)
    lib_data(lib)
  })

  observeEvent(c(input$lib_apply_filter, lib_data(), input_debounce_charges()), {
    if(is.null(lib_data())) return(NULL)
    lib = lib_data() %>% filter(Precursor.Charge %in% as.numeric(input_debounce_charges()))
    if (input$lib_filter!='' && input$lib_apply_filter) {
      tryCatch({
        lib = lib %>% filter(eval(parse(text = input$lib_filter)))
      }, error = function(e) {
        cat(paste('Error: invalid library filter: \n', e))
        updateCheckboxInput(session, inputId="lib_apply_filter", value=F)
      })
    }
    auto_val = as.character(max(10, 10*round(nrow(lib)/25000)))
    min_hits_auto(auto_val)
    updateTextInput(session, "min_hits", value=auto_val)
    lib_filtered(lib)
  })

  uploaded_diann = reactive({
    req(input$diann)
    align_message(NULL)
    cat('reading DIA-NN report...\n')
    report = tryCatch({
      if (endsWith(input$diann$datapath, '.tsv')) {
        data.table::fread(input$diann$datapath)
      } else if (endsWith(input$diann$datapath, '.parquet')) {
        arrow::read_parquet(input$diann$datapath)
      } else {
        align_message('error reading DIA-NN report: invalid file format')
        stop('invalid file format')
      }
    }, error = function(e) {align_message('error reading DIA-NN report'); return(NULL)})
    if(!"Run" %in% names(report)) {
      align_message('error reading DIA-NN report: Run column missing')
      report = NULL
    }
    return(report)
  })

  observe({
    req(align_message())
    if(is.null(uploaded_diann()))
      updateSelectInput(session, "run", choices=NULL)
  })

  observe({
    req(uploaded_diann())
    updateSelectInput(session, "run", choices=uploaded_diann()[['Run']] %>% unique() %>% sort())
  })

  observeEvent(input$subcycles, {
    if(input$subcycles<=3) choices=c('no') else if(input$subcycles<=23) choices=c('no', 'shuffle', 'split') else choices=c('no', 'split')
    updateSelectInput(session, "shuffle_subs", choices=choices)
  })

  observeEvent(input$frames, {
    updateSliderInput(session, "overlap", max=as.numeric(input$frames)-1)
    if(as.numeric(input$frames)==1) updateSliderInput(session, "subcycles", max=1) else updateSliderInput(session, "subcycles", max=24)
  })

  observeEvent(input$run, {
    error_message(NULL)
  })

  observeEvent(c(input$frames, input$subcycles, input$repeats, input$mode), {
    subcycles = if(simplified()) 1 else input$subcycles
    cycle_len = as.numeric(input$frames) * subcycles * as.numeric(input$repeats)
    frames = as.numeric(input$frames)
    repeats = as.numeric(input$repeats)
    if(frames>1) acceptable = which(sapply(1:50, function(x) {(cycle_len%%x==0 & (x%%(frames*repeats)==0 | repeats%%x==0)) | x%%cycle_len==0}))+1
    else acceptable = which(sapply(1:50, function(x) {x%%cycle_len==0}))+1
    updateSliderTextInput(session, "ms1_dutycycle", choices=acceptable)
  })

  input_reactive = reactive({
    min_hits_val = if(simplified()) min_hits_auto() else input$min_hits
    IM_tol_val   = if(simplified()) "0.1" else input$IM_tol
    validate(
      need(!is.null(lib_filtered()), "Please upload a library file."),
      need(!is.null(min_hits_val) && grepl("^\\d+$", min_hits_val), if(!is.null(lib_filtered())) "Please enter a valid integer for min hits." else ""),
      need(!is.na(as.numeric(IM_tol_val)), "Please enter a valid float for IM tol"),
      need(is.null(error_message()), "Please upload a valid combination of library and report."),
      need(is.null(align_message()), "Please upload a report with valid runs.")
    )
    list(IM_range=input$IM_range, mz_range=input$mz_range,
         IM_quants=if(simplified()) c(0.035, 0.92) else input$IM_quants,
         min_hits=min_hits_val, IM_tol=IM_tol_val,
         lib_filtered=lib_filtered(), run=input$run)
  })

  input_debounce = debounce(input_reactive, 2000)
  input_debounce_charges = debounce(reactive(input$charges), 1000)

  method_inputs = reactive({
    list(
      steps = input$steps,
      subcycles = if(simplified()) 1 else input$subcycles,
      frames = as.numeric(input$frames),
      overlap = if(simplified()) 1 else input$overlap,
      repeats = as.numeric(input$repeats),
      ms1_dutycycle = input$ms1_dutycycle
    )
  })

  method_inputs_debounce = debounce(method_inputs, 750)

  output$error_message = renderText({ error_message() })
  output$align_message = renderText({ align_message() })

  output$lib_plot = renderPlot({
    validate(
      need(!is.null(lib_filtered()), "Please upload a library file."),
      need(!is.null(input_debounce()$min_hits) && grepl("^\\d+$", input_debounce()$min_hits), if(!is.null(lib_filtered())) "Please enter a valid integer for min hits." else ""),
      need(!is.na(as.numeric(input_debounce()$IM_tol)), "Please enter a valid float for IM tol"),
      need(is.null(error_message()), "Please upload a valid combination of library and report."),
      need(is.null(align_message()), "Please upload a report with valid runs.")
    )
    par(lend=1, mar=c(4.2,5,3.7,2)*0.8, mgp=c(2,1,0), font.main=1, cex.main=1.2)
    cat('updating plot 1...\n')
    prepared = prepare_data(lib=input_debounce()$lib_filtered,
                            align=if(input_debounce()$run=='') NULL else uploaded_diann()%>%filter(Run==input_debounce()$run),
                            IM_range=input_debounce()$IM_range,
                            mz_range=input_debounce()$mz_range,
                            min_hits=as.numeric(input_debounce()$min_hits),
                            IM_tol=as.numeric(input_debounce()$IM_tol),
                            include_charges=T,
                            IM_quants=input_debounce()$IM_quants,
                            show_plot=F)
    skiplines = seq(1, nrow(prepared), max(1,round(nrow(prepared)/30000)))
    plot(x=prepared$Precursor.Mz[skiplines],
         y=prepared$IM[skiplines],
         col=scales::alpha(ifelse(prepared$selected[skiplines], prepared$Precursor.Charge[skiplines] + 1,'#aaaaaa'), ifelse(prepared$selected[skiplines], 0.4,0.1)),
         xlab='m/z', ylab=if(input$run=='') '1/k0' else paste('1/k0, aligned to run\n', input$run), cex=0.12, main='library precursors')
    if(!any(prepared$selected)) {
      error_message('Precursors (Precursor.Id) need to overlap between library and selected DIA-NN run.')
      lib_processed(NULL)
    }
    if(!is.null(input_debounce_charges()) & any(prepared$selected)){
      legend('topleft', legend=paste('charge', input_debounce_charges()), pch=16, col=as.numeric(input_debounce_charges())+1, cex=0.7, title='selected')
      legend('bottomright', bty='o', cex=0.7, title='settings',
             legend=c(paste0('IM: ', input_debounce()$IM_range[1], ' – ', input_debounce()$IM_range[2]),
                      paste0('m/z: ', input_debounce()$mz_range[1], ' – ', input_debounce()$mz_range[2])))
      lib_processed(prepared[prepared$selected,])
    }
  }, width=600)

  observe({
    output$windows_plot = renderPlot({
      validate(
        need(!is.null(lib_processed()), "Please process the library first."),
        need(is.null(align_message()), align_message()),
        need(!input$run=='', "Load a DIA-NN report and select a run to align the library first.")
      )
      par(lend=1, mar=c(4.2,5,3.7,2)*0.8, mgp=c(2,1,0), font.main=1, cex.main=1.2)
      cat('updating plots 2+3...\n')
      method_out = generate_windows2(calib=lib_processed(),
                              steps=method_inputs_debounce()$steps,
                              frames=method_inputs_debounce()$frames,
                              overlap=method_inputs_debounce()$overlap,
                              subcycles=method_inputs_debounce()$subcycles,
                              shuffle_subs=if(simplified()) 'no' else input$shuffle_subs,
                              repeats=method_inputs_debounce()$repeats,
                              ms1_dutycycle=1/as.numeric(method_inputs_debounce()$ms1_dutycycle),
                              write_file=F)
      layout(matrix(1:2, nrow=2), heights=c(1,0.6))
      plot_from_df2(df=method_out, calib=lib_processed())
      method(method_out)
    }, width=600, height=650)
  })

  observeEvent(input$downloadBtn, {
    if(is.null(method())) return(NULL)
    temp = tempdir()
    method_name = if(simplified()) {
      paste0(input$prefix,"_fr",input$frames,"_st",input$steps,"_rep",input$repeats,
             "_MS1d", signif(1/as.numeric(input$ms1_dutycycle), 2))
    } else {
      paste0(input$prefix,"_fr",input$frames,"_ov",input$overlap,"_st",input$steps,"_reord-",input$shuffle_subs,
             "_rep",input$repeats,"_sub",input$subcycles,"_MS1d", signif(1/as.numeric(input$ms1_dutycycle), 2))
    }
    write.table(method()[,-8], file.path(temp, paste0(method_name, '.txt')), sep=',', quote=F, row.names=F)
    sapply(names(input), function(x) {
        if(!x %in% c('downloadBtn'))
          paste0(x, ' = ', paste(if(x!='ms1_dutycycle') input[[x]] else paste0('1/',input[[x]]), collapse=', ') )
      }, simplify=F) %>%
      paste(collapse='\n') %>% cat(file=file.path(temp, paste0(method_name, '.settings')))
    zip::zipr(zipfile=file.path(temp, paste0(method_name, '.zip')), files=file.path(temp, paste0(method_name, c('.txt', '.settings'))), recurse=F, include_directories=F)
    file.remove(file.path(temp, paste0(method_name, c('.txt', '.settings'))))
    cat('\nready to provide method')
    showModal(
      modalDialog(
        downloadButton("downloadZip", "Download method (zipped)"),
        size = "s",
        easyClose = T
      )
    )
    output$downloadZip = downloadHandler(
      filename = function() paste0(method_name, '.zip'),
      content = function(file) { file.copy(file.path(temp, paste0(method_name, '.zip')), file); file.remove(file.path(temp, paste0(method_name, '.zip'))); removeModal()}
    )
  })


  # === Visualize tab server logic ===

  observeEvent(input$method_file, {
    viz_error_message(NULL)
    method_path = input$method_file$datapath
    cat('reading method file...\n')
    if(endsWith(input$method_file$datapath, '.zip')){
      cat('this is a zip!')
      tempdir_unzip = tempdir()
      zip::unzip(zipfile=input$method_file$datapath, exdir=tempdir_unzip)
      txt_files = list.files(tempdir_unzip, pattern="\\.txt$", full.names=TRUE)
      if(length(txt_files) != 1) stop("Zip file should contain exactly one .txt file.")
      method_path = txt_files[1]
    }
    viz_method_data(read.csv(method_path, check.names=F))
    if(endsWith(input$method_file$datapath, '.zip')) file.remove(txt_files[1])
  })

  output$viz_error_message = renderText({ viz_error_message() })

  output$method_plot = renderPlot({
    validate(
      need(!is.null(viz_method_data()), "Please upload a method file.")
    )
    par(lend=1, mar=c(4.2,5,3.7,2)*0.8, mgp=c(2,1,0), font.main=1, cex.main=1.2)
    layout(matrix(1:2, nrow=2), heights=c(1,0.6))
    plot_from_df2(df=viz_method_data(), calib=NULL)
  }, width=600, height=650)

}

shinyApp(ui, server)
