library(shiny)
library(plotly)
library(dplyr)
library(tidyr)
library(signal)    
library(Matrix)    
library(MESS)      
library(bslib)
library(DT)
library(ggplot2)
library(devEMF)
library(readxl)
library(writexl)

# Define UI
ui <- page_navbar(
  title = "HaloTES",
  id = "main_nav",
  fillable = TRUE,
  
  nav_panel("Project & Data",
    fluidRow(
      column(4,
        card(
          h5("1. Target Compounds"),
          p(class = "text-muted small", "Type a compound name and press Enter to add it. Delete to remove."),
          selectizeInput("user_compounds", NULL, choices = NULL, multiple = TRUE, 
                         options = list(create = TRUE, placeholder = "e.g. F-, TFA, DFA"))
        ),
        card(
          h5("2. Project Management"),
          div(class = "d-flex gap-2 mb-2",
              downloadButton("save_proj", "Save State (.rds)", class = "btn-info btn-sm flex-fill"),
              fileInput("load_proj", NULL, accept = c(".rds"), buttonLabel = "Load (.rds)", placeholder = "No state")
          )
        )
      ),
      column(4,
        card(
          h5("3. Data Loading"),
          radioButtons("instrument_format", "Instrument Format:", 
                       choices = c("PerkinElmer (.xl, .csv)" = "pe", 
                                   "Agilent (.csv, .tsv, .txt)" = "agilent")),
          textInput("folder_path", "Enter Local Folder Path:", placeholder = "C:/Users/Name/Data"),
          actionButton("load_data", "Load Data Files", class = "btn-primary")
        )
      ),
      column(4,
        accordion(
          open = c("Smoothing & Baseline", "Peak Detection (2nd Deriv)", "Target Compound RTs"),
          accordion_panel("Smoothing & Baseline",
            numericInput("crop_start", "Ignore Before (min):", value = 0, step = 0.5),
            numericInput("crop_end", "Ignore After (min):", value = 999, step = 0.5),
            hr(),
            numericInput("sg_pts", "Savitzky-Golay Points (odd):", value = 21, step = 2),
            numericInput("als_p", "ALS Asymmetric Factor:", value = 0.001, step = 0.001),
            numericInput("als_lambda", "ALS Smoothing (Lambda):", value = 100000, step = 10000),
            numericInput("als_iter", "ALS Iterations:", value = 10, step = 1)
          ),
          accordion_panel("Peak Detection (2nd Deriv)",
            numericInput("peak_d2_pts", "2nd Deriv SG Points (odd):", value = 15, step = 2),
            numericInput("peak_sn", "Min S/N Ratio Threshold:", value = 3.0, step = 0.5),
            numericInput("peak_min_width", "Min Peak Width (points):", value = 5, step = 1),
            numericInput("peak_min_area", "Min Net Area:", value = 100, step = 10),
            uiOutput("auto_int_elements_ui"),
            hr(),
            actionButton("auto_integrate", "Auto-Integrate All Files", class = "btn-warning w-100")
          ),
          accordion_panel("Target Compound RTs",
            p(class = "text-muted small", "Set expected RTs (min) and search windows (+/- min) for auto-assignment."),
            DTOutput("rt_template_table")
          )
        )
      )
    )
  ),
  
  nav_panel("Sample Management",
    card(
      h5("Global Blank Correction"),
      div(class = "d-flex align-items-center gap-3 mb-3",
          checkboxInput("use_blank_corr", "Subtract Blank Area Globally", value = FALSE),
          uiOutput("blank_file_ui")
      ),
      hr(),
      h5("Sample Metadata & QC Definitions"),
      p("Define sample order, types (Sample, Cal, QC), and expected QC concentrations. Calibrations are excluded from drift correction automatically."),
      div(class = "d-flex gap-2 mb-3",
          downloadButton("download_sample_template", "Export Excel Template", class = "btn-outline-primary"),
          fileInput("upload_sample_template", NULL, accept = c(".xlsx"), buttonLabel = "Upload List", placeholder = "No file")
      ),
      DTOutput("sample_meta_table")
    )
  ),
  
  nav_panel("Integration Review",
    fluidRow(
      column(3,
        card(
          h6("Navigation"),
          uiOutput("file_selector"),
          div(class = "d-flex justify-content-between mb-2 gap-2",
              actionButton("prev_file", "< Prev Sample", class = "btn-sm btn-outline-secondary flex-fill"),
              actionButton("next_file", "Next Sample >", class = "btn-sm btn-outline-secondary flex-fill")
          ),
          uiOutput("element_selector"),
          div(class = "d-flex justify-content-between mb-3 gap-2",
              actionButton("prev_elem", "< Prev Element", class = "btn-sm btn-outline-secondary flex-fill"),
              actionButton("next_elem", "Next Element >", class = "btn-sm btn-outline-secondary flex-fill")
          ),
          hr(),
          h6("Interactive Assignment"),
          tags$ol(class="small", style="padding-left: 15px;",
            tags$li("Click on a peak in the plot to select it."),
            tags$li("Click a compound below to assign it."),
            tags$li("Draw a box over a selected peak to adjust boundaries.")
          ),
          uiOutput("selected_peak_ui"),
          uiOutput("dynamic_compound_buttons"),
          actionButton("delete_peak", "Delete Selected Peak", class = "btn-danger w-100"),
          br(),br(),
          downloadButton("download_results", "Export Integrations (CSV)", class = "btn-info w-100")
        )
      ),
      column(9,
        plotlyOutput("chromatogram_plot", height = "450px"),
        hr(),
        h6("Saved Integrations (Current Sample Only)"),
        DTOutput("integration_table")
      )
    )
  ),
  
  nav_panel("Overlay Viewer",
    fluidRow(
      column(4,
        card(
          radioButtons("overlay_mode", "Comparison Mode:", 
                       choices = c("Compare Samples (One Element)", "Compare Elements (One Sample)")),
          uiOutput("overlay_dynamic_ui"),
          selectInput("overlay_color_scheme", "Line Colors:", choices = c("Colorblind Safe (Okabe-Ito)", "Default Plotly"))
        )
      ),
      column(8,
        plotlyOutput("overlay_plot", height = "550px")
      )
    )
  ),
  
  nav_panel("Calibration Modeling",
    fluidRow(
      column(4, 
        card(
          actionButton("calc_calibration", "Calculate & Plot Calibration", class = "btn-primary w-100 mb-3"),
          h5("Export Options"),
          fluidRow(
            column(6, numericInput("emf_w", "Width (px):", value = 800)),
            column(6, numericInput("emf_h", "Height (px):", value = 600))
          ),
          selectInput("emf_color", "EMF Colors:", choices = c("Colorblind Safe", "Black & White")),
          div(class = "d-flex gap-2 mt-2",
              downloadButton("download_cal_emf", "Plot (.EMF)", class = "btn-info w-100"),
              downloadButton("download_cal_csv", "Data (.CSV)", class = "btn-info w-100")
          )
        ),
        card(
          h5("LOD/LOQ Calculation Method"),
          selectInput("lod_method", NULL, choices = c("Residual SE (Sy.x)", "Intercept SE"))
        )
      ),
      column(8, 
        plotlyOutput("cal_curve_plot", height = "350px"),
        br(),
        h5("Calibration Results"),
        DTOutput("cal_results_table")
      )
    )
  ),
  
  nav_panel("Curve Comparison",
    fluidRow(
      column(4, 
        card(
          h5("Statistical Test Matrix"),
          p("Tests equivalence of both slope and intercept simultaneously (ANCOVA)."),
          actionButton("run_comparison", "Calculate Variation Matrices", class = "btn-primary mb-3"),
          hr(),
          radioButtons("comp_variance_view", "Display Heatmap For:", 
                       choices = c("0% (Raw Data)" = "v0", "+/- 5% (Simulated)" = "v5", "+/- 10% (Simulated)" = "v10")),
          hr(),
          h6("Export Results"),
          downloadButton("download_comp_excel", "Export All Matrices (.xlsx)", class = "btn-info w-100 mb-2"),
          downloadButton("download_comp_emf", "Export Current Heatmap (.emf)", class = "btn-info w-100")
        )
      ),
      column(8, 
        card(plotOutput("comparison_heatmap", height = "500px"))
      )
    )
  ),
  
  nav_panel("Quality Control (QC)",
    fluidRow(
      column(4,
        card(
          h5("QC Drift Monitor"),
          p("Uses the expected concentrations defined in Sample Management and current calibration curves."),
          actionButton("calc_qc", "Calculate QC Drift", class = "btn-primary w-100"),
          downloadButton("download_qc_csv", "Export QC Results (.csv)", class = "btn-info w-100 mt-2")
        )
      ),
      column(8,
        card(
          plotOutput("qc_drift_plot", height = "400px")
        )
      )
    )
  ),
  
  nav_panel("Quantification",
    fluidRow(
      column(6,
        card(
          h5("1. Curve Mapping"),
          p("Map integrations to calibration curves. Missing calibrations can use alternative curves."),
          uiOutput("quant_mapping_ui")
        )
      ),
      column(6,
        card(
          h5("2. Calculate & Export"),
          textInput("conc_unit", "Concentration Unit:", value = "ug/L"),
          checkboxInput("apply_drift_corr", "Apply QC Drift Correction (Interpolated)", value = FALSE),
          div(class = "d-flex gap-2 mt-2",
              actionButton("calc_quant", "Calculate Concentrations", class = "btn-primary flex-fill"),
              downloadButton("download_quant_csv", "Export to CSV", class = "btn-info flex-fill")
          ),
          hr(),
          DTOutput("quant_results_table")
        )
      )
    )
  ),
  
  nav_panel("Concentration Overview",
    fluidRow(
      column(3,
        card(
          h5("Graph Settings"),
          checkboxInput("show_lod", "Show LOD Lines", value = TRUE),
          checkboxInput("show_loq", "Show LOQ Lines", value = TRUE)
        )
      ),
      column(9,
        plotlyOutput("concentration_bar_plot", height = "600px")
      )
    )
  ),
  
  nav_panel("Resolution",
    fluidRow(
      column(4,
        card(
          h5("Resolution (Rs) Settings"),
          p("Calculate Rs using the FWHM (W0.5) method for peaks integrated in the current sample."),
          uiOutput("res_file_selector_ui"),
          uiOutput("res_element_selector_ui"),
          uiOutput("res_peak1_selector_ui"),
          uiOutput("res_peak2_selector_ui"),
          actionButton("calc_resolution", "Calculate Resolution", class = "btn-primary w-100 mt-2")
        ),
        card(
          h5("Result"),
          uiOutput("resolution_result_ui")
        )
      ),
      column(8,
        plotlyOutput("resolution_plot", height = "500px")
      )
    )
  )
)

# Define Server
server <- function(input, output, session) {
  
  # Helper to generate unique peak IDs
  gen_peak_id <- function() paste0("pk_", as.numeric(Sys.time()) * 10000, "_", sample(1:1000, 1))

  rv <- reactiveValues(
    compound_list = c("unknown"),
    cb_palette = c("unknown" = "#56B4E9"),
    raw_data = list(),
    file_names = character(),
    sample_meta = data.frame(),
    rt_template = data.frame(
      Compound = character(), Expected_RT = numeric(), Window_min = numeric(), stringsAsFactors = FALSE
    ),
    peaks = data.frame(
      Peak_ID = character(), File = character(), Compound = character(), Element = character(),
      RT_Center = numeric(), Peak_Start_min = numeric(), Peak_End_min = numeric(), 
      Area = numeric(), S_N = numeric(), stringsAsFactors = FALSE
    ),
    selected_peak_id = NULL,
    cal_results = data.frame(),
    cal_plot_data = data.frame(),
    comp_matrices = list(v0 = NULL, v5 = NULL, v10 = NULL),
    quant_results = data.frame(),
    qc_plot_data = data.frame(),
    resolution_data = NULL
  )
  
  # --- Dynamic Compound Logic ---
  observeEvent(input$user_compounds, {
    new_comps <- unique(trimws(input$user_compounds))
    full_list <- c(new_comps, "unknown")
    
    # Dynamically generate colorblind-safe palette
    base_palette <- c("#0072B2", "#D55E00", "#009E73", "#E69F00", "#CC79A7", "#F0E442", "#000000")
    pal <- rep(base_palette, length.out = length(full_list))
    names(pal) <- full_list
    pal["unknown"] <- "#56B4E9"
    
    rv$compound_list <- full_list
    rv$cb_palette <- pal
    
    # Safely update the RT template without overwriting existing user entries
    current_rt <- rv$rt_template
    existing_comps <- current_rt$Compound
    added <- setdiff(new_comps, existing_comps)
    removed <- setdiff(existing_comps, new_comps)
    
    if (length(added) > 0) {
      rv$rt_template <- rbind(rv$rt_template, data.frame(Compound = added, Expected_RT = 0, Window_min = 0.5, stringsAsFactors = FALSE))
    }
    if (length(removed) > 0) {
      rv$rt_template <- rv$rt_template[!rv$rt_template$Compound %in% removed, ]
    }
  }, ignoreNULL = FALSE)

  # Render the dynamic assignment buttons
  output$dynamic_compound_buttons <- renderUI({
    req(length(rv$compound_list) > 0)
    div(class = "d-flex flex-wrap gap-2 mb-3 mt-2",
        lapply(rv$compound_list, function(cmp) {
          actionButton(paste0("btn_", gsub("-", "minus", cmp)), cmp, 
                       style = paste0("background-color:", rv$cb_palette[cmp], "; color: white; border: none; padding: 5px 10px;"))
        })
    )
  })
  
  # Ensure dynamic buttons actually assign the compound when clicked
  observe({
    lapply(rv$compound_list, function(cmp) {
      btn_id <- paste0("btn_", gsub("-", "minus", cmp))
      observeEvent(input[[btn_id]], {
        if(!is.null(rv$selected_peak_id) && rv$selected_peak_id %in% rv$peaks$Peak_ID) {
          idx <- which(rv$peaks$Peak_ID == rv$selected_peak_id)
          rv$peaks$Compound[idx] <- cmp
        } else {
          showNotification("Please select a peak on the plot first.", type="warning")
        }
      }, ignoreInit = TRUE)
    })
  })

  # --- Project Management (Save/Load) ---
  output$save_proj <- downloadHandler(
    filename = function() { paste0("ICP_Project_", Sys.Date(), ".rds") },
    content = function(file) {
      saveRDS(list(
        raw_data = rv$raw_data, file_names = rv$file_names, sample_meta = rv$sample_meta,
        rt_template = rv$rt_template, peaks = rv$peaks, cal_results = rv$cal_results, 
        cal_plot_data = rv$cal_plot_data, compound_list = rv$compound_list, cb_palette = rv$cb_palette
      ), file)
    }
  )
  
  observeEvent(input$load_proj, {
    req(input$load_proj)
    tryCatch({
      dat <- readRDS(input$load_proj$datapath)
      rv$raw_data <- dat$raw_data
      rv$file_names <- dat$file_names
      if(!is.null(dat$sample_meta)) rv$sample_meta <- dat$sample_meta
      if(!is.null(dat$rt_template)) rv$rt_template <- dat$rt_template
      rv$peaks <- dat$peaks
      if(!"Peak_ID" %in% colnames(rv$peaks) && nrow(rv$peaks) > 0) {
        rv$peaks$Peak_ID <- replicate(nrow(rv$peaks), gen_peak_id())
      }
      rv$cal_results <- dat$cal_results
      rv$cal_plot_data <- dat$cal_plot_data
      if(!is.null(dat$compound_list)) rv$compound_list <- dat$compound_list
      if(!is.null(dat$cb_palette)) rv$cb_palette <- dat$cb_palette
      showNotification("Project loaded successfully.", type = "message")
    }, error = function(e) { showNotification("Failed to load project file.", type = "error") })
  })

  # --- Data Loading & Sorting (Format Specific) ---
  observeEvent(input$load_data, {
    req(input$folder_path)
    path <- gsub("\\\\", "/", input$folder_path)
    if (!dir.exists(path)) {
      showNotification("Directory does not exist.", type = "error")
      return()
    }
    
    files <- list.files(path, pattern = "\\.(xl|csv|txt|tsv)$", ignore.case = TRUE, full.names = TRUE)
    if (length(files) == 0) {
      showNotification("No valid data files found in directory.", type = "warning")
      return()
    }
    
    file_info <- file.info(files)
    files <- files[order(file_info$mtime)]
    
    rv$raw_data <- list()
    
    withProgress(message = 'Loading Data...', value = 0, {
      for (i in seq_along(files)) {
        file <- files[i]
        file_name <- basename(file)
        
        # --- PERKINELMER PARSING ---
        if (input$instrument_format == "pe") {
          df <- tryCatch({
            read.csv(file, skip = 1, header = TRUE, sep = ",", check.names = FALSE)
          }, error = function(e) NULL)
          
          if (!is.null(df) && ncol(df) >= 2) {
            colnames(df)[1] <- "Time_min"
            df[, 1] <- as.numeric(df[, 1]) / 60
            rv$raw_data[[file_name]] <- df
          }
          
        # --- AGILENT PARSING ---
        } else if (input$instrument_format == "agilent") {
          raw_lines <- tryCatch(readLines(file, warn = FALSE), error = function(e) NULL)
          if (is.null(raw_lines) || length(raw_lines) == 0) next
          
          # Find the row that starts with Time
          header_idx <- grep("^\\s*\"?Time", raw_lines, ignore.case = TRUE)[1]
          
          if (!is.na(header_idx)) {
            header_line <- raw_lines[header_idx]
            delim <- if (grepl("\t", header_line)) "\t" else if (grepl(",", header_line)) "," else ";"
            
            df <- tryCatch(
              read.table(text = raw_lines[header_idx:length(raw_lines)], header = TRUE, sep = delim, 
                         check.names = FALSE, fill = TRUE, stringsAsFactors = FALSE, strip.white = TRUE),
              error = function(e) NULL
            )
            
            if (!is.null(df) && ncol(df) >= 2) {
              # Clean trailing empty columns
              valid_cols <- colSums(is.na(df) | df == "") < nrow(df)
              df <- df[, valid_cols, drop = FALSE]
              
              colnames(df)[1] <- "Time_min"
              df[, 1] <- suppressWarnings(as.numeric(df[, 1]))
              
              # Convert to minutes if needed
              if (grepl("sec", header_line, ignore.case = TRUE)) {
                df[, 1] <- df[, 1] / 60
              }
              
              for (c in 2:ncol(df)) df[, c] <- suppressWarnings(as.numeric(df[, c]))
              rv$raw_data[[file_name]] <- df
            }
          }
        }
        incProgress(1/length(files))
      }
    })
    
    rv$file_names <- names(rv$raw_data)
    
    if(nrow(rv$sample_meta) == 0 && length(rv$file_names) > 0) {
      meta <- data.frame(
        Order = 1:length(rv$file_names),
        Sample_Name = rv$file_names,
        File = rv$file_names,
        Type = factor(rep("Sample", length(rv$file_names)), levels = c("Sample", "Calibration", "QC")),
        stringsAsFactors = FALSE
      )
      for(cmp in rv$compound_list) meta[[paste0(cmp, "_Expected")]] <- as.numeric(0)
      rv$sample_meta <- meta
    }
    
    if(length(rv$file_names) > 0) {
      showNotification(paste(length(rv$file_names), "files loaded successfully."), type = "message")
    } else {
      showNotification("Failed to parse data files. Check file structure and instrument format.", type = "error")
    }
  })
  
  # --- Sample Management Table & Blank UI ---
  output$blank_file_ui <- renderUI({
    req(length(rv$file_names) > 0)
    selectInput("global_blank_file", NULL, choices = c("None", rv$file_names), width = "100%")
  })

  output$sample_meta_table <- renderDT({
    req(nrow(rv$sample_meta) > 0)
    disp_meta <- rv$sample_meta
    disp_meta$Type <- factor(disp_meta$Type, levels = c("Sample", "Calibration", "QC"))
    
    datatable(disp_meta, 
              editable = list(target = 'cell', disable = list(columns = c(0, 2))), 
              rownames = FALSE,
              options = list(pageLength = 20, autoWidth = TRUE))
  })
  
  observeEvent(input$sample_meta_table_cell_edit, {
    info <- input$sample_meta_table_cell_edit
    new_val <- info$value
    col_name <- colnames(rv$sample_meta)[info$col + 1]
    
    if(grepl("_Expected", col_name)) new_val <- as.numeric(new_val)
    rv$sample_meta[info$row, info$col + 1] <- new_val
  })
  
  output$download_sample_template <- downloadHandler(
    filename = function() { paste0("sample_management_template_", Sys.Date(), ".xlsx") },
    content = function(file) {
      req(nrow(rv$sample_meta) > 0)
      writexl::write_xlsx(rv$sample_meta, path = file)
    }
  )
  
  observeEvent(input$upload_sample_template, {
    req(input$upload_sample_template)
    tryCatch({
      df <- as.data.frame(readxl::read_excel(input$upload_sample_template$datapath))
      df$Type <- factor(df$Type, levels = c("Sample", "Calibration", "QC"))
      
      for(cmp in rv$compound_list) {
        exp_col <- paste0(cmp, "_Expected")
        if(exp_col %in% colnames(df)) df[[exp_col]] <- as.numeric(df[[exp_col]])
      }
      
      rv$sample_meta <- df
      showNotification("Sample list uploaded successfully.", type = "message")
    }, error = function(e) {
      showNotification("Invalid template format.", type = "error")
    })
  })
  
  # --- RT Template Table Handlers ---
  output$rt_template_table <- renderDT({
    datatable(rv$rt_template, editable = 'cell', rownames = FALSE,
              options = list(dom = 't', paging = FALSE))
  })
  
  observeEvent(input$rt_template_table_cell_edit, {
    info <- input$rt_template_table_cell_edit
    rv$rt_template[info$row, info$col + 1] <- as.numeric(info$value)
  })

  # --- Signal Processing Module ---
  calc_als_baseline <- function(y, lambda, p, maxit) {
    L <- length(y)
    D <- diff(Diagonal(L), differences = 2)
    w <- rep(1, L)
    for (i in 1:maxit) {
      W <- Diagonal(x = w)
      H <- W + lambda * crossprod(D)
      z <- as.vector(solve(H, w * y))
      w <- p * (y > z) + (1 - p) * (y <= z)
    }
    return(z)
  }
  
  process_signal <- function(df, element, sg_pts, als_p, als_lambda, als_iter, crop_start, crop_end) {
    if(!element %in% colnames(df)) return(NULL)
    
    df <- df[df$Time_min >= crop_start & df$Time_min <= crop_end, ]
    if(nrow(df) < max(sg_pts, 10)) return(NULL)
    
    time_min <- df$Time_min
    raw_signal <- as.numeric(df[[element]])
    valid_idx <- which(!is.na(raw_signal))
    
    if(length(valid_idx) > 0 && length(valid_idx) < length(raw_signal)) {
       raw_signal <- approx(valid_idx, raw_signal[valid_idx], 1:length(raw_signal), rule=2)$y
    } else if (length(valid_idx) == 0) {
       raw_signal[] <- 0
    }
    
    sg_n <- ifelse(sg_pts %% 2 == 0, sg_pts + 1, sg_pts)
    smoothed_signal <- tryCatch(signal::sgolayfilt(raw_signal, p = 3, n = sg_n), error = function(e) raw_signal)
    
    baseline_fit <- tryCatch({
      base_line <- calc_als_baseline(y = smoothed_signal, lambda = als_lambda, p = als_p, maxit = als_iter)
      subtracted <- smoothed_signal - base_line
      bg_floor <- quantile(subtracted, probs = 0.05, na.rm = TRUE)
      true_baseline <- base_line + bg_floor
      final_sig <- smoothed_signal - true_baseline
      final_sig[final_sig < 0] <- 0
      list(baseline = true_baseline, corrected = final_sig)
    }, error = function(e) {
      list(baseline = rep(0, length(smoothed_signal)), corrected = smoothed_signal)
    })
    
    data.frame(Time_min = time_min, Raw = raw_signal, Smoothed = smoothed_signal, Baseline = baseline_fit$baseline, Final = baseline_fit$corrected)
  }
  
  # --- Auto Integration Element Selection UI ---
  output$auto_int_elements_ui <- renderUI({
    req(length(rv$file_names) > 0)
    elements <- colnames(rv$raw_data[[1]])[-1]
    checkboxGroupInput("auto_int_elements", "Elements to Integrate:", 
                       choices = elements, selected = elements, inline = TRUE)
  })

  # --- Auto Integration Logic ---
  observeEvent(input$auto_integrate, {
    req(length(rv$file_names) > 0)
    
    if (is.null(input$auto_int_elements) || length(input$auto_int_elements) == 0) {
      showNotification("Please select at least one element to integrate.", type = "warning")
      return()
    }
    
    withProgress(message = 'Auto-Integrating & Assigning...', value = 0, {
      new_peaks <- data.frame()
      n_files <- length(rv$file_names)
      
      for (i in seq_along(rv$file_names)) {
        file <- rv$file_names[i]
        df <- rv$raw_data[[file]]
        
        elements <- intersect(colnames(df)[-1], input$auto_int_elements)
        if (length(elements) == 0) next
        
        for (el in elements) {
          proc <- process_signal(df, el, input$sg_pts, input$als_p, input$als_lambda, input$als_iter, input$crop_start, input$crop_end)
          if(is.null(proc)) next
          
          noise_level <- sd(proc$Raw - proc$Smoothed, na.rm=TRUE)
          if(is.na(noise_level) || noise_level == 0) noise_level <- 1
          
          sig_len <- nrow(proc)
          d2_pts <- ifelse(input$peak_d2_pts %% 2 == 0, input$peak_d2_pts + 1, input$peak_d2_pts)
          if(sig_len < d2_pts) next 
          
          deriv2 <- tryCatch(signal::sgolayfilt(proc$Final, p = 3, n = d2_pts, m = 2), 
                             error = function(e) rep(0, sig_len))
          
          inv_d2 <- -deriv2
          d_inv <- diff(inv_d2)
          is_apex <- c(FALSE, d_inv[-length(d_inv)] > 0 & d_inv[-1] < 0, FALSE)
          
          apex_indices <- which(is_apex & inv_d2 > 0)
          valid_apexes <- apex_indices[proc$Final[apex_indices] > (noise_level * input$peak_sn)]
          
          file_el_peaks <- data.frame()
          
          for (apex in valid_apexes) {
            peak_height <- proc$Final[apex]
            
            left_bound <- apex
            while(left_bound > 1) {
              if (proc$Final[left_bound] == 0) break
              if (proc$Final[left_bound - 1] > proc$Final[left_bound]) break
              left_bound <- left_bound - 1
            }
            
            right_bound <- apex
            while(right_bound < sig_len) {
              if (proc$Final[right_bound] == 0) break
              if (proc$Final[right_bound + 1] > proc$Final[right_bound]) break
              right_bound <- right_bound + 1
            }
            
            rt_center <- proc$Time_min[apex]
            
            if (nrow(file_el_peaks) > 0 && any(file_el_peaks$Peak_Start_min <= rt_center & file_el_peaks$Peak_End_min >= rt_center)) {
              next
            }
            
            if ((right_bound - left_bound) >= input$peak_min_width) {
              peak_data <- proc[left_bound:right_bound, ]
              
              net_area <- MESS::auc(peak_data$Time_min * 60, peak_data$Final)
              
              if (net_area >= input$peak_min_area) {
                file_el_peaks <- rbind(file_el_peaks, data.frame(
                  Peak_ID = gen_peak_id(),
                  File = file, Compound = "unknown", Element = el,
                  RT_Center = round(rt_center, 3), 
                  Peak_Start_min = round(proc$Time_min[left_bound], 3), 
                  Peak_End_min = round(proc$Time_min[right_bound], 3), 
                  Area = round(net_area, 2), 
                  S_N = round(peak_height / noise_level, 2), 
                  stringsAsFactors = FALSE
                ))
              }
            }
          }
          
          if (nrow(file_el_peaks) > 0) {
            for (j in 1:nrow(rv$rt_template)) {
              cmp_name <- rv$rt_template$Compound[j]
              exp_rt <- rv$rt_template$Expected_RT[j]
              wnd <- rv$rt_template$Window_min[j]
              
              in_window <- which(abs(file_el_peaks$RT_Center - exp_rt) <= wnd & file_el_peaks$Compound == "unknown")
              if (length(in_window) > 0) {
                best_idx <- in_window[which.max(file_el_peaks$Area[in_window])]
                file_el_peaks$Compound[best_idx] <- cmp_name
              }
            }
            new_peaks <- rbind(new_peaks, file_el_peaks)
          }
        }
        incProgress(1/n_files)
      }
      
      if(nrow(new_peaks) > 0) {
        rv$peaks <- rbind(rv$peaks, new_peaks)
        showNotification(paste("Auto-integration mapped", nrow(new_peaks), "peaks."), type = "message")
      } else {
        showNotification("No peaks met the threshold criteria.", type = "warning")
      }
    })
  })
  
  # --- Integration Review UI & Plots ---
  output$file_selector <- renderUI({
    req(length(rv$file_names) > 0)
    selectInput("current_file", "Sample:", choices = rv$file_names)
  })
  
  output$element_selector <- renderUI({
    req(input$current_file, rv$raw_data[[input$current_file]])
    elements <- colnames(rv$raw_data[[input$current_file]])[-1]
    default_el <- if("F19" %in% elements) "F19" else elements[1]
    selectInput("current_element", "Element:", choices = elements, selected = default_el)
  })
  
  observeEvent(input$current_file, { rv$selected_peak_id <- NULL })
  observeEvent(input$current_element, { rv$selected_peak_id <- NULL })
  
  observeEvent(input$prev_file, {
    req(input$current_file, rv$file_names)
    idx <- which(rv$file_names == input$current_file)
    if (length(idx) > 0 && idx > 1) {
      updateSelectInput(session, "current_file", selected = rv$file_names[idx - 1])
    }
  })
  
  observeEvent(input$next_file, {
    req(input$current_file, rv$file_names)
    idx <- which(rv$file_names == input$current_file)
    if (length(idx) > 0 && idx < length(rv$file_names)) {
      updateSelectInput(session, "current_file", selected = rv$file_names[idx + 1])
    }
  })
  
  observeEvent(input$prev_elem, {
    req(input$current_file, input$current_element, rv$raw_data[[input$current_file]])
    elements <- colnames(rv$raw_data[[input$current_file]])[-1]
    idx <- which(elements == input$current_element)
    if (length(idx) > 0 && idx > 1) {
      updateSelectInput(session, "current_element", selected = elements[idx - 1])
    }
  })
  
  observeEvent(input$next_elem, {
    req(input$current_file, input$current_element, rv$raw_data[[input$current_file]])
    elements <- colnames(rv$raw_data[[input$current_file]])[-1]
    idx <- which(elements == input$current_element)
    if (length(idx) > 0 && idx < length(elements)) {
      updateSelectInput(session, "current_element", selected = elements[idx + 1])
    }
  })
  
  processed_data <- reactive({
    req(input$current_file, input$current_element, rv$raw_data[[input$current_file]])
    process_signal(rv$raw_data[[input$current_file]], input$current_element, input$sg_pts, input$als_p, input$als_lambda, input$als_iter, input$crop_start, input$crop_end)
  })
  
  output$selected_peak_ui <- renderUI({
    if(is.null(rv$selected_peak_id) || !rv$selected_peak_id %in% rv$peaks$Peak_ID) {
      div(class="text-muted small", "No peak selected.")
    } else {
      pk <- rv$peaks[rv$peaks$Peak_ID == rv$selected_peak_id, ]
      div(class="alert alert-info p-2 mb-0 text-center", 
          strong("Selected: "), pk$Compound, br(),
          "Boundaries: ", pk$Peak_Start_min, " - ", pk$Peak_End_min)
    }
  })
  
  output$chromatogram_plot <- renderPlotly({
    req(processed_data())
    df <- processed_data()
    
    p <- plot_ly(df, x = ~Time_min, source = "chrom_plot") %>%
      add_lines(y = ~Raw, name = "Raw", line = list(color = "#999999", width = 1), visible = "legendonly") %>%
      add_lines(y = ~Baseline, name = "Baseline", line = list(color = "#D55E00", dash = 'dash'), visible = "legendonly") %>%
      add_lines(y = ~Final, name = "Processed", line = list(color = "#000000", width = 1.5)) %>%
      add_trace(y = ~Final, type = "scatter", mode = "markers", marker = list(color = "rgba(0,0,0,0)"), showlegend = FALSE, hoverinfo = "skip") 
      
    file_peaks <- rv$peaks %>% dplyr::filter(File == input$current_file, Element == input$current_element)
    if (nrow(file_peaks) > 0) {
      for (i in 1:nrow(file_peaks)) {
        pk <- file_peaks[i, ]
        peak_df <- df %>% dplyr::filter(Time_min >= pk$Peak_Start_min & Time_min <= pk$Peak_End_min)
        comp_color <- rv$cb_palette[pk$Compound]
        if (is.na(comp_color)) comp_color <- "#555555"
        
        is_sel <- !is.null(rv$selected_peak_id) && pk$Peak_ID == rv$selected_peak_id
        
        p <- p %>% add_trace(
          data = peak_df, x = ~Time_min, y = ~Final, type = 'scatter', mode = 'lines',
          fill = 'tozeroy', fillcolor = paste0(comp_color, "80"), 
          line = list(color = if(is_sel) "#000000" else comp_color, width = if(is_sel) 3 else 0), 
          name = pk$Compound, showlegend = FALSE
        ) %>% add_annotations(
          x = pk$RT_Center, y = max(peak_df$Final, na.rm=TRUE), 
          text = paste0(pk$Compound, "\nS/N: ", pk$S_N),
          showarrow = TRUE, arrowhead = 2, arrowcolor = comp_color, font = list(color = comp_color)
        )
      }
    }
    p %>% layout(dragmode = "select", hovermode = "x unified") %>% event_register("plotly_selected") %>% event_register("plotly_click")
  })
  
  # --- Interactive Workflow Observers ---
  
  observeEvent(event_data("plotly_click", source = "chrom_plot"), {
    click_data <- event_data("plotly_click", source = "chrom_plot")
    req(click_data, length(click_data$x) > 0)
    x_click <- click_data$x[1]
    
    file_peaks <- rv$peaks %>% dplyr::filter(File == input$current_file, Element == input$current_element)
    matched <- file_peaks %>% dplyr::filter(Peak_Start_min <= x_click & Peak_End_min >= x_click)
    
    if(nrow(matched) > 0) {
      rv$selected_peak_id <- matched$Peak_ID[1]
    } else {
      rv$selected_peak_id <- NULL
    }
  })
  
  observeEvent(event_data("plotly_selected", source = "chrom_plot"), {
    sel <- event_data("plotly_selected", source = "chrom_plot")
    req(sel, length(sel$x) > 0)
    
    t_start <- min(sel$x)
    t_end <- max(sel$x)
    
    df <- processed_data()
    peak_data <- df %>% dplyr::filter(Time_min >= t_start & Time_min <= t_end)
    
    if(nrow(peak_data) >= 3) {
      max_idx <- which.max(peak_data$Final)
      rt_center <- peak_data$Time_min[max_idx]
      
      noise <- sd(df$Raw - df$Smoothed, na.rm=TRUE)
      if(is.na(noise) || noise == 0) noise <- 1
      sn <- peak_data$Final[max_idx] / noise
      
      net_area <- MESS::auc(peak_data$Time_min * 60, peak_data$Final)
      
      if(!is.null(rv$selected_peak_id) && rv$selected_peak_id %in% rv$peaks$Peak_ID) {
        idx <- which(rv$peaks$Peak_ID == rv$selected_peak_id)
        rv$peaks$Peak_Start_min[idx] <- round(t_start, 3)
        rv$peaks$Peak_End_min[idx] <- round(t_end, 3)
        rv$peaks$RT_Center[idx] <- round(rt_center, 3)
        rv$peaks$Area[idx] <- round(net_area, 2)
        rv$peaks$S_N[idx] <- round(sn, 2)
      } else {
        new_id <- gen_peak_id()
        rv$peaks <- rbind(rv$peaks, data.frame(
          Peak_ID = new_id, File = input$current_file, Compound = "unknown", Element = input$current_element,
          RT_Center = round(rt_center, 3), Peak_Start_min = round(t_start, 3), Peak_End_min = round(t_end, 3),
          Area = round(net_area, 2), S_N = round(sn, 2), stringsAsFactors = FALSE
        ))
      }
    }
    
    rv$selected_peak_id <- NULL 
    
    plotlyProxy("chrom_plot", session) %>%
      plotlyProxyInvoke("relayout", list(selections = list()))
  })
  
  observeEvent(input$delete_peak, {
    if(!is.null(rv$selected_peak_id) && rv$selected_peak_id %in% rv$peaks$Peak_ID) {
      rv$peaks <- rv$peaks[rv$peaks$Peak_ID != rv$selected_peak_id, ]
      rv$selected_peak_id <- NULL
    } else {
      row <- input$integration_table_rows_selected
      if (!is.null(row)) {
        curr_peaks <- rv$peaks[rv$peaks$File == input$current_file, ]
        id_to_del <- curr_peaks$Peak_ID[row]
        rv$peaks <- rv$peaks[rv$peaks$Peak_ID != id_to_del, ]
      }
    }
  })
  
  observeEvent(input$integration_table_rows_selected, {
    row <- input$integration_table_rows_selected
    if(!is.null(row)) {
       curr_peaks <- rv$peaks[rv$peaks$File == input$current_file, ]
       rv$selected_peak_id <- curr_peaks$Peak_ID[row]
    }
  }, ignoreInit = TRUE)
  
  output$integration_table <- renderDT({
    req(input$current_file)
    df_disp <- rv$peaks %>% dplyr::filter(File == input$current_file) %>% select(-Peak_ID)
    datatable(df_disp, selection = 'single', options = list(pageLength = 5))
  })
  
  output$download_results <- downloadHandler(
    filename = function() { paste0("integrations_", format(Sys.time(), "%Y%m%d_%H%M"), ".csv") },
    content = function(file) {
      export_data <- rv$peaks %>% group_by(File, Compound) %>%
        summarize(Area = sum(Area, na.rm = TRUE), RT = mean(RT_Center, na.rm = TRUE), S_N = mean(S_N, na.rm = TRUE), .groups = 'drop') %>%
        pivot_wider(id_cols = File, names_from = Compound, values_from = c(Area, RT, S_N), names_glue = "{Compound}_{.value}", values_fill = 0)
      write.csv(export_data, file, row.names = FALSE)
    }
  )
  
  # --- Overlay Viewer ---
  output$overlay_dynamic_ui <- renderUI({
    req(length(rv$file_names) > 0)
    elements <- colnames(rv$raw_data[[1]])[-1]
    default_el <- if("F19" %in% elements) "F19" else elements[1]
    
    if(input$overlay_mode == "Compare Samples (One Element)") {
      tagList(
        selectInput("ov_elem", "Select Element:", choices = elements, selected = default_el),
        selectizeInput("ov_files", "Select Samples:", choices = rv$file_names, multiple = TRUE)
      )
    } else {
      tagList(
        selectInput("ov_file", "Select Sample:", choices = rv$file_names),
        selectizeInput("ov_elems", "Select Elements:", choices = elements, multiple = TRUE, selected = default_el)
      )
    }
  })
  
  output$overlay_plot <- renderPlotly({
    p <- plot_ly(type = "scatter", mode = "lines") %>% layout(hovermode = "x unified")
    use_cb <- input$overlay_color_scheme == "Colorblind Safe (Okabe-Ito)"
    
    if(input$overlay_mode == "Compare Samples (One Element)") {
      req(input$ov_files, input$ov_elem)
      for(i in seq_along(input$ov_files)) {
        file <- input$ov_files[i]
        df <- process_signal(rv$raw_data[[file]], input$ov_elem, input$sg_pts, input$als_p, input$als_lambda, input$als_iter, input$crop_start, input$crop_end)
        col <- if(use_cb) rv$cb_palette[(i %% length(rv$cb_palette)) + 1] else NULL
        
        if(is.null(col)) p <- p %>% add_lines(data = df, x = ~Time_min, y = ~Final, name = file)
        else p <- p %>% add_lines(data = df, x = ~Time_min, y = ~Final, name = file, line = list(color = col))
        
        peaks <- rv$peaks %>% dplyr::filter(File == file, Element == input$ov_elem)
        for(j in seq_len(nrow(peaks))) {
          pk <- peaks[j,]
          pk_df <- df %>% dplyr::filter(Time_min >= pk$Peak_Start_min & Time_min <= pk$Peak_End_min)
          p <- p %>% add_trace(data = pk_df, x = ~Time_min, y = ~Final, type='scatter', mode='lines',
                               fill = 'tozeroy', fillcolor = paste0(if(is.null(col)) "#888888" else col, "50"),
                               line = list(width = 0), showlegend = FALSE, hoverinfo = "skip")
        }
      }
    } else {
      req(input$ov_file, input$ov_elems)
      for(i in seq_along(input$ov_elems)) {
        el <- input$ov_elems[i]
        df <- process_signal(rv$raw_data[[input$ov_file]], el, input$sg_pts, input$als_p, input$als_lambda, input$als_iter, input$crop_start, input$crop_end)
        col <- if(use_cb) rv$cb_palette[(i %% length(rv$cb_palette)) + 1] else NULL
        if(is.null(col)) p <- p %>% add_lines(data = df, x = ~Time_min, y = ~Final, name = el)
        else p <- p %>% add_lines(data = df, x = ~Time_min, y = ~Final, name = el, line = list(color = col))
        
        peaks <- rv$peaks %>% dplyr::filter(File == input$ov_file, Element == el)
        for(j in seq_len(nrow(peaks))) {
          pk <- peaks[j,]
          pk_df <- df %>% dplyr::filter(Time_min >= pk$Peak_Start_min & Time_min <= pk$Peak_End_min)
          p <- p %>% add_trace(data = pk_df, x = ~Time_min, y = ~Final, type='scatter', mode='lines',
                               fill = 'tozeroy', fillcolor = paste0(if(is.null(col)) "#888888" else col, "50"),
                               line = list(width = 0), showlegend = FALSE, hoverinfo = "skip")
        }
      }
    }
    p
  })
  
  # --- Calibration Modeling (With Blank Correction) ---
  observeEvent(input$calc_calibration, {
    req(nrow(rv$sample_meta) > 0)
    cal_files <- rv$sample_meta$File[rv$sample_meta$Type == "Calibration"]
    if(length(cal_files) == 0) {
      showNotification("No calibration files defined in Sample Management.", type="warning")
      return()
    }
    
    results <- list()
    plot_data <- list()
    
    for (comp in rv$compound_list) {
      expected_col <- paste0(comp, "_Expected")
      if(!expected_col %in% colnames(rv$sample_meta)) next
      
      comp_data <- rv$sample_meta %>% 
        dplyr::filter(Type == "Calibration") %>%
        select(File, Conc = !!sym(expected_col)) %>%
        mutate(Conc = as.numeric(Conc))
      
      b_area <- 0
      if(input$use_blank_corr && !is.null(input$global_blank_file) && input$global_blank_file != "None") {
        b_pk <- rv$peaks %>% dplyr::filter(Compound == comp & File == input$global_blank_file)
        if(nrow(b_pk) > 0) b_area <- sum(b_pk$Area, na.rm = TRUE)
      }
      
      comp_areas <- rv$peaks %>% dplyr::filter(Compound == comp & File %in% cal_files) %>% 
        group_by(File) %>% summarize(Area = max(0, sum(Area, na.rm = TRUE) - b_area), .groups = 'drop')
      
      merged <- left_join(comp_data, comp_areas, by = "File") %>% dplyr::filter(!is.na(Area) & Conc > 0)
      
      if (nrow(merged) >= 3) {
        fit <- lm(Area ~ Conc, data = merged)
        s <- summary(fit)
        slope <- coef(fit)["Conc"]
        int <- coef(fit)["(Intercept)"]
        r2 <- s$r.squared
        
        if (input$lod_method == "Residual SE (Sy.x)") {
          err_val <- s$sigma
        } else {
          err_val <- s$coefficients["(Intercept)", "Std. Error"]
        }
        
        lod <- (err_val * 3.3) / slope
        loq <- (err_val * 10) / slope
        
        results[[comp]] <- data.frame(
          Compound = comp, Function = sprintf("y = %.2fx + %.2f", slope, int), 
          R2 = round(r2, 4), LOD = round(lod, 4), LOQ = round(loq, 4), Error_Term = round(err_val, 4),
          Slope = slope, Intercept = int, stringsAsFactors = FALSE
        )
        merged$Compound <- comp
        plot_data[[comp]] <- merged
      }
    }
    
    if(length(results) > 0) {
      rv$cal_results <- do.call(rbind, results)
      rv$cal_plot_data <- do.call(rbind, plot_data)
      showNotification("Calibration successfully calculated.", type = "message")
    } else {
      showNotification("Not enough data to calculate curves (need minimum 3 points per compound).", type = "error")
    }
  })
  
  output$cal_curve_plot <- renderPlotly({
    req(nrow(rv$cal_plot_data) > 0)
    p <- plot_ly(type = "scatter", mode = "markers") %>% layout(title = "Calibration Curves")
    for (comp in unique(rv$cal_plot_data$Compound)) {
      c_data <- rv$cal_plot_data %>% dplyr::filter(Compound == comp)
      c_color <- rv$cb_palette[comp]
      p <- p %>% add_trace(data = c_data, x = ~Conc, y = ~Area, name = comp, marker = list(color = c_color)) %>%
                 add_trace(x = c_data$Conc, y = fitted(lm(Area ~ Conc, data = c_data)), mode = "lines", name = paste(comp, "Fit"), line = list(color = c_color, dash = "dot"))
    }
    p
  })
  
  output$cal_results_table <- renderDT({ datatable(rv$cal_results, options = list(dom = 't', paging = FALSE)) })
  
  output$download_cal_csv <- downloadHandler(
    filename = function() { paste0("calibration_data_", Sys.Date(), ".csv") },
    content = function(file) {
      req(nrow(rv$cal_plot_data) > 0, nrow(rv$cal_results) > 0)
      
      write.csv(rv$cal_results, file, row.names = FALSE)
      
      cat("\n\n--- INDIVIDUAL CALIBRATION POINTS ---\n", file = file, append = TRUE)
      
      points_df <- rv$cal_plot_data %>%
        select(Compound, Calibration_Level = File, Concentration = Conc, Peak_Area = Area) %>%
        arrange(Compound, Concentration)
        
      write.table(points_df, file, sep = ",", row.names = FALSE, col.names = TRUE, append = TRUE)
    }
  )
  
  output$download_cal_emf <- downloadHandler(
    filename = function() { paste0("calibration_plot_", Sys.Date(), ".emf") },
    content = function(file) {
      req(nrow(rv$cal_plot_data) > 0)
      p <- ggplot(rv$cal_plot_data, aes(x = Conc, y = Area, color = Compound)) +
        geom_point(size = 3) + geom_smooth(method = "lm", se = FALSE, linetype = "dashed", formula = y ~ x) +
        theme_minimal() + labs(x = "Concentration", y = "Peak Area", title = "Calibration Curves")
      
      if(input$emf_color == "Colorblind Safe") p <- p + scale_color_manual(values = rv$cb_palette)
      else p <- p + scale_color_grey()
      
      devEMF::emf(file, width = input$emf_w / 96, height = input$emf_h / 96)
      print(p)
      dev.off()
    }
  )
  
  # --- Curve Comparison (ANCOVA) ---
  observeEvent(input$run_comparison, {
    req(nrow(rv$cal_plot_data) > 0)
    comps <- unique(rv$cal_plot_data$Compound)
    if (length(comps) < 2) {
      showNotification("Need at least 2 calibrated compounds to compare.", type = "warning")
      return()
    }
    
    calc_matrix <- function(var_mult) {
      res_matrix <- data.frame(Comp1 = character(), Comp2 = character(), p_val = numeric(), stringsAsFactors = FALSE)
      
      for (i in 1:(length(comps)-1)) {
        for (j in (i+1):length(comps)) {
          df1 <- rv$cal_plot_data %>% dplyr::filter(Compound == comps[i])
          df2 <- rv$cal_plot_data %>% dplyr::filter(Compound == comps[j])
          df_comb <- rbind(df1, df2)
          df_comb$Compound <- as.factor(df_comb$Compound)
          
          # Fit the base models on clean data
          model_reduced <- lm(Area ~ Conc, data = df_comb)
          model_full <- lm(Area ~ Conc * Compound, data = df_comb)
          
          if (var_mult > 0) {
            # Extract Degrees of Freedom
            df_full <- df.residual(model_full)
            df_diff <- df.residual(model_reduced) - df_full
            
            # Extract original Sum of Squares
            rss_reduced <- sum(resid(model_reduced)^2)
            rss_full <- sum(resid(model_full)^2)
            ss_effect <- rss_reduced - rss_full
            
            # Calculate the deterministic expected variance added by the percentage variation
            added_variance_per_point <- sum((df_comb$Area * var_mult)^2) / nrow(df_comb)
            
            # Adjust Sums of Squares by their expected inflation based on degrees of freedom
            adj_rss_full <- rss_full + (added_variance_per_point * df_full)
            adj_ss_effect <- max(0, ss_effect + (added_variance_per_point * df_diff))
            
            # Calculate the deterministic F-statistic and p-value
            f_stat <- (adj_ss_effect / df_diff) / (adj_rss_full / df_full)
            p_val <- pf(f_stat, df_diff, df_full, lower.tail = FALSE)
            
          } else {
            # Standard ANCOVA for 0% variance
            anv <- tryCatch(anova(model_reduced, model_full), error = function(e) NULL)
            p_val <- if(is.null(anv)) NA else anv$`Pr(>F)`[2]
          }
          
          # Fallback for identical curves (p-value generation failure)
          if (is.na(p_val) || is.nan(p_val)) {
            rss_red <- sum(resid(model_reduced)^2)
            p_val <- ifelse(rss_red < 1e-8, 1.0, 0.0) 
          }
          
          res_matrix <- rbind(res_matrix, data.frame(Comp1 = comps[i], Comp2 = comps[j], p_val = p_val))
          res_matrix <- rbind(res_matrix, data.frame(Comp1 = comps[j], Comp2 = comps[i], p_val = p_val))
        }
      }
      
      for (c in comps) res_matrix <- rbind(res_matrix, data.frame(Comp1 = c, Comp2 = c, p_val = 1.0))
      
      res_matrix$Comp1 <- factor(res_matrix$Comp1, levels = comps)
      res_matrix$Comp2 <- factor(res_matrix$Comp2, levels = rev(comps))
      
      return(res_matrix)
    }
    
    rv$comp_matrices[["v0"]] <- calc_matrix(0)
    rv$comp_matrices[["v5"]] <- calc_matrix(0.05)
    rv$comp_matrices[["v10"]] <- calc_matrix(0.10)
  })
  
  output$comparison_heatmap <- renderPlot({
    view_key <- input$comp_variance_view
    req(rv$comp_matrices[[view_key]])
    
    ggplot(rv$comp_matrices[[view_key]], aes(x = Comp1, y = Comp2, fill = p_val > 0.05)) +
      geom_tile(color = "white", linewidth = 1) +
      geom_text(aes(label = sprintf("%.4f", p_val)), color = "black", size = 5, fontface = "bold") +
      scale_fill_manual(values = c("TRUE" = "#009E73", "FALSE" = "#D55E00"), 
                        name = "Statistically Same\n(p > 0.05)") +
      labs(title = paste("Curve Equivalence -", view_key), x = "", y = "") +
      theme_minimal() +
      theme(text = element_text(size = 14), panel.grid = element_blank(),
            axis.text.x = element_text(angle = 45, hjust = 1))
  })
  
  output$download_comp_excel <- downloadHandler(
    filename = function() { paste0("curve_comparisons_", Sys.Date(), ".xlsx") },
    content = function(file) {
      req(rv$comp_matrices[["v0"]])
      meta_df <- data.frame(Parameter = c("Test Applied", "Null Hypothesis (H0)"), Value = c("Pairwise ANCOVA", "Slopes/Intercepts are identical"))
      to_wide <- function(df) df %>% pivot_wider(id_cols = Comp1, names_from = Comp2, values_from = p_val) %>% rename(Compound = Comp1)
      sheets <- list("Metadata" = meta_df, "Variance_0_Percent" = to_wide(rv$comp_matrices[["v0"]]), 
                     "Variance_5_Percent" = to_wide(rv$comp_matrices[["v5"]]), "Variance_10_Percent" = to_wide(rv$comp_matrices[["v10"]]))
      writexl::write_xlsx(sheets, path = file)
    }
  )
  
  # --- QC Drift Monitor & Export ---
  observeEvent(input$calc_qc, {
    req(nrow(rv$sample_meta) > 0, nrow(rv$cal_results) > 0)
    
    qc_res <- list()
    qcs <- rv$sample_meta %>% dplyr::filter(Type == "QC")
    
    if(nrow(qcs) == 0) {
       showNotification("No QC samples defined in Sample Management.", type="warning")
       return()
    }
    
    for (comp in rv$cal_results$Compound) {
      exp_col <- paste0(comp, "_Expected")
      if(!exp_col %in% colnames(qcs)) next
      
      cal_info <- rv$cal_results[rv$cal_results$Compound == comp, ]
      
      b_area <- 0
      if(input$use_blank_corr && !is.null(input$global_blank_file) && input$global_blank_file != "None") {
        b_pk <- rv$peaks %>% dplyr::filter(Compound == comp & File == input$global_blank_file)
        if(nrow(b_pk) > 0) b_area <- sum(b_pk$Area, na.rm = TRUE)
      }
      
      for (i in 1:nrow(qcs)) {
        file_name <- qcs$File[i]
        expected <- as.numeric(qcs[[exp_col]][i])
        if(is.na(expected) || expected == 0) next 
        
        pk <- rv$peaks %>% dplyr::filter(File == file_name & Compound == comp)
        if(nrow(pk) == 0) next
        
        comp_area <- max(0, sum(pk$Area, na.rm = TRUE) - b_area)
        if (comp_area == 0) next
        
        measured <- (comp_area - cal_info$Intercept) / cal_info$Slope
        rec <- (measured / expected) * 100
        
        qc_res[[length(qc_res) + 1]] <- data.frame(
          Compound = comp, QC_File = file_name, Order = qcs$Order[i],
          Expected = expected, 
          Conc = measured, 
          Recovery_Pct = rec,
          RT = mean(pk$RT_Center, na.rm = TRUE),
          SN = mean(pk$S_N, na.rm = TRUE),
          Area = comp_area,
          stringsAsFactors = FALSE
        )
      }
    }
    
    if(length(qc_res) > 0) {
      rv$qc_plot_data <- do.call(rbind, qc_res)
      showNotification("QC Recovery calculated.", type = "message")
    } else {
      showNotification("No QC peaks found matching expectations.", type = "warning")
    }
  })

  # QC Data Export
  output$download_qc_csv <- downloadHandler(
    filename = function() { paste0("qc_results_", Sys.Date(), ".csv") },
    content = function(file) {
      req(nrow(rv$qc_plot_data) > 0)
      write.csv(rv$qc_plot_data, file, row.names = FALSE) 
    }
  )
  
  output$qc_drift_plot <- renderPlot({
    req(nrow(rv$qc_plot_data) > 0)
    ggplot(rv$qc_plot_data, aes(x = Order, y = Recovery_Pct, color = Compound, group = Compound)) +
      geom_hline(yintercept = 100, linetype = "dashed", color = "gray50") +
      geom_point(size = 4) + geom_line(linewidth = 1) +
      scale_color_manual(values = rv$cb_palette) +
      scale_x_continuous(breaks = rv$qc_plot_data$Order, labels = rv$qc_plot_data$QC_File) +
      labs(title = "QC Recovery % Over Injection Order", x = "QC Sample", y = "Recovery (%)") +
      theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  })
  
  # --- Quantification (With Blank Correction) ---
  output$quant_mapping_ui <- renderUI({
    req(nrow(rv$peaks) > 0)
    found_comps <- unique(rv$peaks$Compound)
    cal_comps <- rv$cal_results$Compound
    
    tagList(
      lapply(found_comps, function(fc) {
        default_sel <- if (fc %in% cal_comps) fc else "None"
        selectInput(paste0("map_global_", fc), paste("Map", fc, "peaks to curve:"), choices = c("None", cal_comps), selected = default_sel)
      })
    )
  })
  
  observeEvent(input$calc_quant, {
    req(nrow(rv$cal_results) > 0)
    samples <- rv$sample_meta$File[rv$sample_meta$Type == "Sample"]
    found_comps <- unique(rv$peaks$Compound[rv$peaks$File %in% samples])
    
    final_quant <- data.frame(Sample = samples, stringsAsFactors=FALSE)
    
    # Calculate Blank Areas globally for quantification
    blank_areas <- list()
    if (input$use_blank_corr && !is.null(input$global_blank_file) && input$global_blank_file != "None") {
      for(cmp in rv$compound_list) {
        b_pk <- rv$peaks %>% dplyr::filter(File == input$global_blank_file, Compound == cmp)
        blank_areas[[cmp]] <- if(nrow(b_pk) > 0) sum(b_pk$Area, na.rm = TRUE) else 0
      }
    } else {
      for(cmp in rv$compound_list) blank_areas[[cmp]] <- 0
    }
    
    drift_funs <- list()
    if (input$apply_drift_corr) {
      qcs <- rv$sample_meta %>% dplyr::filter(Type == "QC")
      if(nrow(qcs) > 1) {
        for(comp in rv$cal_results$Compound) {
          exp_col <- paste0(comp, "_Expected")
          
          # Blank correct QCs before calculating drift
          qc_areas <- rv$peaks %>% dplyr::filter(Compound == comp, File %in% qcs$File) %>% group_by(File) %>% summarize(Area = max(0, sum(Area) - blank_areas[[comp]]))
          qc_merged <- left_join(qcs, qc_areas, by="File") %>% dplyr::filter(Area > 0, as.numeric(!!sym(exp_col)) > 0)
          
          if(nrow(qc_merged) > 1) {
            cal <- rv$cal_results[rv$cal_results$Compound == comp, ]
            measured <- (qc_merged$Area - cal$Intercept) / cal$Slope
            recovery <- measured / as.numeric(qc_merged[[exp_col]])
            drift_funs[[comp]] <- approxfun(x = qc_merged$Order, y = recovery, rule = 2)
          }
        }
      }
    }
    
    for (fc in found_comps) {
      mapped_curve <- input[[paste0("map_global_", fc)]]
      if (is.null(mapped_curve) || mapped_curve == "None") next
      
      cal_info <- rv$cal_results[rv$cal_results$Compound == mapped_curve, ]
      if(nrow(cal_info) == 0) next
      
      comp_res <- data.frame(Sample = samples, Conc = NA, RT = NA, SN = NA, stringsAsFactors=FALSE)
      
      for(i in seq_along(samples)) {
        samp <- samples[i]
        pk <- rv$peaks %>% dplyr::filter(File == samp, Compound == fc)
        if(nrow(pk) > 0) {
          # Apply blank correction before calculating concentration
          area <- max(0, sum(pk$Area, na.rm=TRUE) - blank_areas[[fc]])
          raw_conc <- (area - cal_info$Intercept) / cal_info$Slope
          
          if(input$apply_drift_corr && !is.null(drift_funs[[mapped_curve]])) {
            s_order <- rv$sample_meta$Order[rv$sample_meta$File == samp]
            corr <- drift_funs[[mapped_curve]](s_order)
            raw_conc <- raw_conc / corr
          }
          
          comp_res$Conc[i] <- raw_conc
          comp_res$RT[i] <- mean(pk$RT_Center, na.rm=TRUE)
          comp_res$SN[i] <- mean(pk$S_N, na.rm=TRUE)
        }
      }
      
      comp_res$Formatted <- ifelse(is.na(comp_res$Conc), NA,
                            ifelse(comp_res$Conc < cal_info$LOD, "<LOD",
                            ifelse(comp_res$Conc < cal_info$LOQ, paste0("[", round(comp_res$Conc, 3), "]"),
                            round(comp_res$Conc, 3))))
      
      final_quant[[paste0(fc, " (", input$conc_unit, ")")]] <- comp_res$Formatted
      final_quant[[paste0(fc, " RT (min)")]] <- round(comp_res$RT, 2)
      final_quant[[paste0(fc, " S/N")]] <- round(comp_res$SN, 2)
    }
    
    rv$quant_results <- final_quant
  })
  
  output$quant_results_table <- renderDT({ datatable(rv$quant_results, options = list(pageLength = 20)) })
  
  output$download_quant_csv <- downloadHandler(
    filename = function() { paste0("quantified_results_", Sys.Date(), ".csv") },
    content = function(file) { write.csv(rv$quant_results, file, row.names = FALSE) }
  )
  
  # --- Concentration Overview Visualization ---
  output$concentration_bar_plot <- renderPlotly({
    req(nrow(rv$quant_results) > 0)
    
    plot_df <- data.frame()
    comps <- names(rv$quant_results)[grepl(paste0("\\(", input$conc_unit, "\\)"), names(rv$quant_results))]
    
    for(c_col in comps) {
      c_name <- gsub(paste0(" \\(", input$conc_unit, "\\)"), "", c_col)
      temp <- data.frame(
        Sample = rv$quant_results$Sample,
        Compound = c_name,
        ValueStr = rv$quant_results[[c_col]],
        stringsAsFactors = FALSE
      )
      
      temp$ValueNum <- as.numeric(gsub("\\[|\\]|<LOD", "", temp$ValueStr))
      temp$ValueNum[grepl("<LOD", temp$ValueStr)] <- 0 
      
      plot_df <- rbind(plot_df, temp)
    }
    
    plot_df <- plot_df %>% dplyr::filter(!is.na(ValueNum))
    if (nrow(plot_df) == 0) return(plot_ly())
    
    p <- plot_ly(plot_df, x = ~Sample, y = ~ValueNum, color = ~Compound, colors = rv$cb_palette,
                 type = 'bar', text = ~ValueStr, hoverinfo = 'text+name+x') %>% 
      layout(barmode = 'stack', yaxis = list(title = paste("Concentration", input$conc_unit)), xaxis = list(tickangle = -45))
    
    if(input$show_lod || input$show_loq) {
      for(c_name in unique(plot_df$Compound)) {
        cal <- rv$cal_results[rv$cal_results$Compound == c_name, ]
        if(nrow(cal) == 1) {
          c_color <- rv$cb_palette[c_name]
          if(input$show_lod) p <- p %>% add_lines(y = cal$LOD, x = c(0, length(unique(plot_df$Sample))), 
                                                  line = list(color = c_color, dash = 'solid', width=1), 
                                                  inherit = FALSE, showlegend = FALSE, hoverinfo = 'skip')
          if(input$show_loq) p <- p %>% add_lines(y = cal$LOQ, x = c(0, length(unique(plot_df$Sample))), 
                                                  line = list(color = c_color, dash = 'dot', width=1), 
                                                  inherit = FALSE, showlegend = FALSE, hoverinfo = 'skip')
        }
      }
    }
    p
  })
  
  # --- Resolution (Rs) Calculation ---
  output$res_file_selector_ui <- renderUI({
    req(length(rv$file_names) > 0)
    selectInput("res_file", "Sample:", choices = rv$file_names)
  })
  
  output$res_element_selector_ui <- renderUI({
    req(input$res_file, rv$raw_data[[input$res_file]])
    elements <- colnames(rv$raw_data[[input$res_file]])[-1]
    default_el <- if("F19" %in% elements) "F19" else elements[1]
    selectInput("res_element", "Element:", choices = elements, selected = default_el)
  })
  
  output$res_peak1_selector_ui <- renderUI({
    req(input$res_file, input$res_element, nrow(rv$peaks) > 0)
    pks <- rv$peaks %>% dplyr::filter(File == input$res_file, Element == input$res_element, Compound != "unknown")
    if (nrow(pks) == 0) return(NULL)
    selectInput("res_peak1", "Peak 1 (Earlier Eluting):", choices = pks$Compound)
  })
  
  output$res_peak2_selector_ui <- renderUI({
    req(input$res_file, input$res_element, nrow(rv$peaks) > 0)
    pks <- rv$peaks %>% dplyr::filter(File == input$res_file, Element == input$res_element, Compound != "unknown")
    if (nrow(pks) == 0) return(NULL)
    selectInput("res_peak2", "Peak 2 (Later Eluting):", choices = pks$Compound, selected = pks$Compound[min(2, nrow(pks))])
  })
  
  observeEvent(input$calc_resolution, {
    req(input$res_file, input$res_element, input$res_peak1, input$res_peak2)
    if (input$res_peak1 == input$res_peak2) {
      showNotification("Please select two different peaks to compare.", type = "warning")
      return()
    }
    
    pk1 <- rv$peaks %>% dplyr::filter(File == input$res_file, Element == input$res_element, Compound == input$res_peak1) %>% slice(1)
    pk2 <- rv$peaks %>% dplyr::filter(File == input$res_file, Element == input$res_element, Compound == input$res_peak2) %>% slice(1)
    
    if (nrow(pk1) == 0 || nrow(pk2) == 0) {
      showNotification("Could not find integration data for selected peaks.", type = "error")
      return()
    }
    
    # Ensure Peak 1 is earlier than Peak 2
    if (pk1$RT_Center > pk2$RT_Center) {
      temp <- pk1
      pk1 <- pk2
      pk2 <- temp
    }
    
    # Process signal to calculate FWHM precisely
    df <- process_signal(rv$raw_data[[input$res_file]], input$res_element, input$sg_pts, input$als_p, input$als_lambda, input$als_iter, input$crop_start, input$crop_end)
    
    find_fwhm <- function(pk_info, signal_df) {
      # Extract region around peak
      region <- signal_df %>% dplyr::filter(Time_min >= pk_info$Peak_Start_min & Time_min <= pk_info$Peak_End_min)
      if (nrow(region) < 3) return(list(W05 = NA, Ymax = NA, RT = NA))
      
      max_idx <- which.max(region$Final)
      y_max <- region$Final[max_idx]
      t_max <- region$Time_min[max_idx]
      half_max <- y_max / 2
      
      # Find left intercept
      left_region <- region[1:max_idx, ]
      t_left <- NA
      if(nrow(left_region) >= 2) {
        cross_idx <- which(diff(sign(left_region$Final - half_max)) > 0)
        if(length(cross_idx) > 0) {
          idx <- cross_idx[length(cross_idx)] # closest to peak
          t_left <- left_region$Time_min[idx] + (half_max - left_region$Final[idx]) * (left_region$Time_min[idx+1] - left_region$Time_min[idx]) / (left_region$Final[idx+1] - left_region$Final[idx])
        }
      }
      
      # Find right intercept
      right_region <- region[max_idx:nrow(region), ]
      t_right <- NA
      if(nrow(right_region) >= 2) {
        cross_idx <- which(diff(sign(right_region$Final - half_max)) < 0)
        if(length(cross_idx) > 0) {
          idx <- cross_idx[1]
          t_right <- right_region$Time_min[idx] + (half_max - right_region$Final[idx]) * (right_region$Time_min[idx+1] - right_region$Time_min[idx]) / (right_region$Final[idx+1] - right_region$Final[idx])
        }
      }
      
      if(is.na(t_left)) t_left <- region$Time_min[1]
      if(is.na(t_right)) t_right <- region$Time_min[nrow(region)]
      
      w05 <- t_right - t_left
      return(list(W05 = w05, Ymax = y_max, RT = t_max, t_left = t_left, t_right = t_right))
    }
    
    res1 <- find_fwhm(pk1, df)
    res2 <- find_fwhm(pk2, df)
    
    if (is.na(res1$W05) || is.na(res2$W05)) {
      showNotification("Could not calculate FWHM for one or both peaks.", type = "error")
      return()
    }
    
    Rs <- 1.176 * (res2$RT - res1$RT) / (res1$W05 + res2$W05)
    
    rv$resolution_data <- list(
      Rs = Rs,
      pk1_name = pk1$Compound, pk2_name = pk2$Compound,
      rt1 = res1$RT, rt2 = res2$RT,
      w1 = res1$W05, w2 = res2$W05,
      y1 = res1$Ymax, y2 = res2$Ymax,
      t_left1 = res1$t_left, t_right1 = res1$t_right,
      t_left2 = res2$t_left, t_right2 = res2$t_right,
      df = df,
      file = input$res_file
    )
  })
  
  output$resolution_result_ui <- renderUI({
    if (is.null(rv$resolution_data)) return(p(class="text-muted", "Click 'Calculate Resolution' to see results."))
    d <- rv$resolution_data
    
    # Rs > 1.5 is baseline resolution
    res_color <- ifelse(d$Rs >= 1.5, "text-success", ifelse(d$Rs >= 1.0, "text-warning", "text-danger"))
    
    HTML(sprintf(
      "<h4>Rs = <strong class='%s'>%.2f</strong></h4>
       <hr>
       <table class='table table-sm'>
         <tr><th>Peak</th><th>RT (min)</th><th>W<sub>0.5</sub> (min)</th></tr>
         <tr><td>%s</td><td>%.3f</td><td>%.3f</td></tr>
         <tr><td>%s</td><td>%.3f</td><td>%.3f</td></tr>
       </table>
       <small class='text-muted'>Baseline resolution is generally Rs &ge; 1.5</small>",
      res_color, d$Rs, 
      d$pk1_name, d$rt1, d$w1, 
      d$pk2_name, d$rt2, d$w2
    ))
  })
  
  output$resolution_plot <- renderPlotly({
    req(rv$resolution_data)
    d <- rv$resolution_data
    
    # Zoom range slightly wider than the two peaks
    t_min <- min(d$t_left1, d$t_left2, na.rm=TRUE) - max(d$w1, d$w2)
    t_max <- max(d$t_right1, d$t_right2, na.rm=TRUE) + max(d$w1, d$w2)
    
    plot_df <- d$df %>% dplyr::filter(Time_min >= t_min & Time_min <= t_max)
    
    p <- plot_ly(plot_df, x = ~Time_min) %>%
      add_lines(y = ~Final, name = "Processed Signal", line = list(color = "#000000", width = 2)) %>%
      # Peak 1 FWHM line
      add_segments(x = d$t_left1, xend = d$t_right1, y = d$y1/2, yend = d$y1/2, 
                   line = list(color = rv$cb_palette[d$pk1_name], width = 3), name = paste(d$pk1_name, "W0.5")) %>%
      # Peak 2 FWHM line
      add_segments(x = d$t_left2, xend = d$t_right2, y = d$y2/2, yend = d$y2/2, 
                   line = list(color = rv$cb_palette[d$pk2_name], width = 3), name = paste(d$pk2_name, "W0.5")) %>%
      layout(title = sprintf("Resolution %s vs %s", d$pk1_name, d$pk2_name),
             xaxis = list(title = "Time (min)"),
             yaxis = list(title = "Intensity"),
             hovermode = "x unified")
    p
  })
}

shinyApp(ui = ui, server = server)