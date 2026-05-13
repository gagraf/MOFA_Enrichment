
suppressMessages(suppressWarnings({
  library(MOFA2)    
  library(enrichR) 
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(purrr)
  library(stringr)
  library(ggplot2)
  library(viridis)  
  library(htmltools)
  library(readr)
  library(RColorBrewer)
  library(shiny)
  library(shinyjs)
  library(shinyFiles)
  library(zip)
}))

check_enrichr_available <- function(timeout = 3) {
  ok <- FALSE
  msg <- NULL
  
  try({
    resp <- httr::GET(
      "https://maayanlab.cloud/Enrichr/datasetStatistics",
      httr::timeout(timeout)
    )
    ok <- httr::status_code(resp) == 200
  }, silent = TRUE)
  
  list(
    available = ok,
    message = if (ok) {
      "✅ Enrichr server is reachable."
    } else {
      "❌ Enrichr server appears to be down or unreachable. (You can still save the config and run the sbatch command later.)"
    }
  )
}

ui <- fluidPage(
  useShinyjs(),
  tags$head(
    tags$style(HTML("
      body {
        background-image: url('https://media4.giphy.com/media/v1.Y2lkPTc5MGI3NjExN3hrbW5hdnViamVlNHpwYTE3c2IzN2VscGtxN3FzZjZyanNvZXBwZiZlcD12MV9pbnRlcm5hbF9naWZfYnlfaWQmY3Q9Zw/WoD6JZnwap6s8/giphy.gif');
        background-size: cover;
        background-repeat: no-repeat;
        background-attachment: fixed;
      }
      .content-panel {
        background-color: rgba(255, 255, 255, 0.85);
        padding: 20px;
        border-radius: 10px;
      }
      .title-panel {
        background-color: rgba(0, 0, 0, 0.7);
        padding: 15px;
        border-radius: 10px;
        margin-bottom: 20px;
        color: white;
        text-align: center;
      }
      .status-text {
        color: white;
        font-weight: bold;
        background-color: rgba(0,0,0,0.6);
        padding: 5px 10px;
        border-radius: 5px;
        word-wrap: break-word;
      }
    "))
  ), 
  
  div(class = "title-panel", h2("MOFA Enrichment")),
  
  sidebarLayout(
    sidebarPanel(
      class = "content-panel",
      fileInput("mofa_path", "Upload MOFA Object (.rds)", accept = ".rds"),
      numericInput("factor", "Factor number", value = 1, min = 1),
      selectInput(
        "threshold", 
        "Choose Threshold",
        choices = c(
          "adj_pvalue_0.05",
          "pvalue_0.01"
        ),
        selected = "adj_pvalue_0.05"
      ),
      selectInput(
        "enrichr_db", 
        "Choose Enrichr database",
        choices = c(
          "WikiPathways_2024_Mouse",
          "WikiPathways_2024_Human",
          "KEGG_2019_Mouse",
          "KEGG_2021_Human"
        ),
        selected = "WikiPathways_2024_Mouse"
      ),
      checkboxInput(
        "use_background_genes",
        "Use background genes for Enrichr (Not Currently Working)",
        value = FALSE
      ),
      actionButton("check_enrichr", "Check Enrichr Server Status"),
      textOutput("enrichr_status"),
      hr(),
      actionButton("run_pipeline", "Run Pipeline"),
      shinyjs::disabled(downloadButton("download_results", "Download ZIP Results")),
      br(),
      textOutput("status")
    ),
    
    mainPanel(

    )
  )
)

server <- function(input, output, session) {
  
  results_path <- reactiveVal(NULL)
  
  observeEvent(input$run_pipeline, {
    
    internal_dir <- file.path(tempdir(), "mofa_results")
    
    if (!file.exists(input$mofa_path$datapath)) {
      showNotification("❌ MOFA object not found! Check the path.", type = "error")
      return() 
    }
    
    if (!dir.exists(internal_dir)) {
      dir.create(internal_dir, recursive = TRUE)
    }
    
    req(input$mofa_path$datapath, input$factor, input$enrichr_db, input$threshold, internal_dir)
    
    withProgress(message = 'Crunching Data...', value = 0, {
      
      MOFAobject_path <- input$mofa_path$datapath
      Factor      <- input$factor
      internal_dir = internal_dir
      enrichr_db = input$enrichr_db
      threshold_type = input$threshold
      
      MOFAobject = read_rds(MOFAobject_path)
      
      variance = get_variance_explained(MOFAobject)
      variance = as.data.frame(variance$r2_per_factor[[1]])
      variance = variance[paste0("Factor",Factor),]
      potential_views <- colnames(variance)[variance[1, ] > 1]
      
      viewL <- purrr::keep(potential_views, function(v) {
        # 1. Get ALL features for this view
        all_features <- rownames(MOFAobject@data[[v]][[1]])
        total_count <- length(all_features)
        
        # 2. Identify features that "look" like metabolites
        # Note: We use grepl() on the whole vector; it returns a logical vector
        metabolite_hits <- (
          grepl(" ", all_features) | 
            grepl("[\\(\\)]", all_features) | 
            grepl("[0-9]:[0-9]|^[0-9]-", all_features) | 
            grepl("acid|ketone|alcohol|sulfate|phenol", all_features, ignore.case = TRUE)
        )
        
        # 3. Calculate the percentage of hits
        hit_count <- sum(metabolite_hits)
        hit_percent <- (hit_count / total_count) * 100
        
        # 4. Decision: Keep if less than 10% of features look like metabolites
        # This allows for those Gt(ROSA) or weirdly named RNA genes to exist 
        # without nuking the whole dataset.
        is_gene_view <- hit_percent < 10
        
        if(!is_gene_view) {
          message(sprintf("⚠️ DROPPING VIEW [%s]: %.2f%% of features triggered filters (threshold 10%%).", 
                          v, hit_percent))
        } else {
          message(sprintf("✅ KEEPING VIEW [%s]: Only %.2f%% triggered filters. Proceeding as gene view.", 
                          v, hit_percent))
        }
        
        return(is_gene_view)
      })
      
      showNotification(paste("Processing", length(viewL), "clean gene views. (Skipped", 
                             length(potential_views) - length(viewL), "non-gene views)"), 
                       type = "message")
      
      dir.create(paste0(internal_dir, "/enrichment_plots"), recursive = TRUE, showWarnings = FALSE)
      dir.create(paste0(internal_dir, "/enrichment_summary"), recursive = TRUE, showWarnings = FALSE)
      
      # -------------------------------
      # 1. Extract weights and Background Genes
      # -------------------------------
      incProgress(0.1, detail = "Extracting Features and Weights...")
      
      weight_list <- list()
      background_gene_list = list()
      
      for (view in viewL) {
        weights <- get_weights(
          MOFAobject,
          views = view,
          factors = Factor,
          as.data.frame = TRUE
        )
        
        weights <- weights %>%
          rename(!!paste0("value_", view) := value)
        
        weights$feature <- sub("_.*", "", weights$feature)
        
        weight_list[[view]] <- weights
        
        background_genes = rownames(MOFAobject@data[[view]]$group1)
        background_genes = sub("_.*", "", background_genes)
        
        background_gene_list[[view]] = background_genes
      }
      
      # -------------------------------
      # 2. Thresholding
      # -------------------------------
      thr_grid <- expand_grid(
        thr = seq(0, 2.0, by = 0.1),
        direction = c("Positive", "Negative")
      )
      
      all_threshold_results <- lapply(viewL, function(view) {
        df <- weight_list[[view]]
        value_col <- paste0("value_", view)
        
        lapply(seq_len(nrow(thr_grid)), function(i) {
          thr_val <- thr_grid$thr[i]
          dir <- thr_grid$direction[i]
          
          df %>%
            mutate(
              View = view,
              threshold = thr_val,
              direction = dir
            ) %>%
            filter(
              if (dir == "Positive") .data[[value_col]] >= thr_val
              else                   .data[[value_col]] <= -thr_val
            )
        }) %>% bind_rows()
      }) %>% bind_rows()
      
      # -------------------------------
      # 3. Threshold summary plot
      # -------------------------------
      incProgress(0.1, detail = "Creating Threshold Summary Plot...")
      
      threshold_summary <- all_threshold_results %>%
        group_by(View, threshold, direction) %>%
        summarise(
          n_features = n_distinct(feature),
          .groups = "drop"
        )
      
      p = ggplot(threshold_summary,
                 aes(x = threshold, y = n_features, color = direction)) +
        geom_line() +
        facet_wrap(~ View, scales = "free_y") +
        theme_minimal()
      
      ggsave(paste0(internal_dir, "/enrichment_summary/threshold_summary.pdf"), plot = p, width = 7, height = 7)
      
      # -------------------------------
      # 4. Feature sets
      # -------------------------------
      feature_sets <- all_threshold_results %>%
        group_by(View, direction, threshold) %>%
        summarise(
          features = list(unique(feature)),
          n_features = length(unique(feature)),
          .groups = "drop"
        ) %>%
        filter(n_features >= 5)
      
      # -------------------------------
      # 5. Enrichment function
      # -------------------------------
      run_enrichment_plot <- function(features,
                                      View,
                                      direction,
                                      threshold,
                                      factor,
                                      database = enrichr_db,
                                      threshold_type = threshold_type,
                                      top_n = 20) {
        
        plot_save_path <- file.path(internal_dir, "enrichment_plots")
        
        enr = enrichr(features, databases = database)
        
        if (is.null(enr[[database]]) || nrow(enr[[database]]) == 0) return(NULL)
        
        df <- enr[[database]]
        
        df$OverlapDecimal <- sapply(as.character(df$Overlap), function(x) {
          nums <- as.numeric(strsplit(x, "/")[[1]])
          nums[1] / nums[2]
        })
        
        if (threshold_type == "adj_pvalue_0.05") {
          df <- df %>% filter(Adjusted.P.value < 0.05)
          pval_col <- "Adjusted.P.value"
        } else if (threshold_type == "pvalue_0.01") {
          df <- df %>% filter(P.value < 0.01)
          pval_col <- "P.value"
        } else {
          stop("Unknown threshold_type: ", threshold_type)
        }
        
        df <- df[order(df$OverlapDecimal, decreasing = TRUE), ]
        df <- head(df, top_n)
        
        if (nrow(df) == 0) return(NULL)
        
        p <- ggplot(df,
                    aes(x = OverlapDecimal,
                        y = reorder(Term, OverlapDecimal),
                        color = .data[[pval_col]])) +
          geom_point(alpha = 0.8, size = 3) +
          scale_color_gradient(low = "red", high = "blue") +
          labs(
            x = "Overlap",
            y = "Pathway",
            title = paste("F", factor, View, direction, "thr =", threshold)
          ) +
          theme_bw(base_size = 12) +
          theme(
            axis.text.y = element_text(size = 6),
            plot.title = element_text(face = "bold")
          )
        
        fname <- file.path(
          plot_save_path,
          paste0(
            "F", factor, "_",
            View, "_",
            direction, "_thr",
            threshold, ".pdf"
          )
        )
        
        ggsave(fname, plot = p, width = 7, height = 7)
        
        return(df)
      }
      
      # -------------------------------
      # 6. Run enrichment and save results
      # -------------------------------
      incProgress(0.1, detail = "Creating Enrichment Plots...")
      
      resL <- list() 
      
      for (i in seq_len(nrow(feature_sets))) {
        incProgress(
          amount = 0.5 / nrow(feature_sets), 
          detail = paste0("Plotting ", i, " of ", nrow(feature_sets), " (View: ", feature_sets$View[i], ")")
        )
        
        res <- run_enrichment_plot(
          features  = feature_sets$features[[i]],
          View      = feature_sets$View[i],
          direction = feature_sets$direction[i],
          threshold = feature_sets$threshold[i],
          factor    = Factor,
          database = enrichr_db,
          threshold_type = threshold_type
        )
        
        resL[[paste0(feature_sets$View[i], "_", feature_sets$direction[i], "_thr", feature_sets$threshold[i])]] <- res
      }
      
      # -------------------------------
      # 7. Convert list to dataframe for recurrent pathway analysis
      # -------------------------------
      res_df <- bind_rows(
        lapply(names(resL), function(name) {
          df <- resL[[name]]
          if (is.null(df) || nrow(df) == 0) return(NULL)
          
          parts <- strsplit(name, "_thr")[[1]]
          view_dir <- parts[1]
          threshold <- as.numeric(parts[2])
          
          View <- sub("_(Positive|Negative)$", "", view_dir)
          direction <- sub(".*_", "", view_dir)
          
          df %>%
            dplyr::select(Term, OverlapDecimal) %>%
            mutate(
              View = as.character(View),
              direction = as.character(direction),
              threshold = threshold
            )
        })
      )
      
      if (is.null(res_df) || nrow(res_df) == 0) {
        message("No enrichment results passed filtering; skipping recurrent pathway analysis.")
        showNotification("No results found", type = "error")
      }
      
      recurrent_pathways <- res_df %>%
        group_by(View, direction, Term) %>%
        filter(n() > 1) %>% 
        ungroup()
      
      # -------------------------------
      # 8. Plot recurrent pathways
      # -------------------------------
      incProgress(0.1, detail = "Creating Enrichment Summary Plots...")
      
      c25 <- c(
        "dodgerblue2", "#E31A1C", "green4", "#6A3D9A", "#FF7F00", "black", "gold1",
        "skyblue2", "#FB9A99", "palegreen2", "#CAB2D6", "#FDBF6F", "gray70", "khaki2",
        "maroon", "orchid1", "deeppink1", "blue1", "steelblue4", "darkturquoise", 
        "green1", "yellow4", "yellow3", "darkorange4", "brown"
      )
      
      for (view in viewL) {
        recurrent_view <- recurrent_pathways[recurrent_pathways$View == view, ]
        
        for (dir in unique(recurrent_view$direction)) {
          recurrent_dir <- recurrent_view %>% filter(direction == dir)
          if (nrow(recurrent_dir) == 0) next
          
          top_terms <- recurrent_dir %>%
            group_by(Term) %>%
            summarise(max_overlap = max(OverlapDecimal, na.rm = TRUE),
                      .groups = "drop") %>%
            arrange(desc(max_overlap)) %>%
            slice_head(n = 25) %>%
            pull(Term)
          
          recurrent_dir <- recurrent_dir %>%
            filter(Term %in% top_terms)
          
          terms <- unique(recurrent_dir$Term)
          term_colors <- setNames(c25[seq_along(terms)], terms)
          
          p <- ggplot(recurrent_dir,
                      aes(x = threshold, y = OverlapDecimal, color = Term, group = Term)) +
            geom_line() +
            geom_point() +
            scale_color_manual(values = term_colors) +
            scale_y_continuous(limits = c(0, 1)) +
            theme_bw(base_size = 12) +
            labs(
              x = "Threshold",
              y = "OverlapDecimal",
              title = paste0("F",Factor," ", view, " - ", dir, " Recurrent Pathways Across Thresholds")
            ) +
            theme(
              legend.text = element_text(size = 6),
              legend.title = element_text(size = 8)
            )
          
          out_file <- paste0(internal_dir, "/enrichment_summary/",
                             "recurrent_pathways_", view, "_", dir, ".pdf")
          
          ggsave(out_file, plot = p, width = 10, height = 8)
        }
      }
      
      # -------------------------------
      # 9. Generate HTML gallery
      # -------------------------------
      incProgress(0.1, detail = "Stitching Enrichment Plots into HTML...")
      
      plot_dir <- paste0(internal_dir, "/enrichment_plots")
      files <- list.files(plot_dir, pattern = "\\.pdf$", full.names = TRUE)
      
      html_page <- tags$html(
        tags$body(
          lapply(files, function(f) {
            rel_path <- file.path("..", "enrichment_plots", basename(f))
            tags$div(
              tags$p(basename(f)),
              tags$embed(src = rel_path, type = "application/pdf", width = "600px", height = "800px")
            )
          })
        )
      )
      
      save_html(html_page, file = paste0(internal_dir,"/enrichment_summary/F", Factor, "_enrichment_gallery.html"))
      results_path(internal_dir)
      shinyjs::enable("download_results")
    })
    
    showModal(modalDialog(title = "Task Complete", "You can now download your results!"))
  })
  
  observeEvent(input$check_enrichr, {
    status <- check_enrichr_available()
    output$enrichr_status <- renderText({
      status$message
    })
  })
  
  output$download_results <- downloadHandler(
    filename = function() {
      paste0("MOFA_Results_", Sys.Date(), ".zip")
    },
    content = function(file) {
      req(results_path())
      zip::zip(
        zipfile = file,
        files = list.files(results_path(), full.names = TRUE),
        mode = "cherry-pick"
      )
    }
  )
}

shinyApp(ui, server)
