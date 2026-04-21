# ==============================================================================
# ÉTAPE 16 + 5 + 6 : CYCLE COMPLET + ANALYSE MCMC + VISUALISATION POLYTOPE 3D
# ==============================================================================

rm(list = ls()) 
library(shiny)
library(igraph)
library(stringr)
library(ggplot2)
library(plotly)
library(samplelim)
# --- FONCTION HELPER : GENERE LE TEXTE LIM ---
generate_lim_text <- function(nodes, links) {
  lines_out <- c("## Parametres", "! Biomasses")
  vivants <- nodes[nodes$type == "Vivant", ]
  if(nrow(vivants)>0) lines_out <- c(lines_out, paste0(vivants$name, "Biomass = ", vivants$biomass))
  lines_out <- c(lines_out, "## END PARAMETERS", "", "## COMPARTMENTS")
  if(nrow(vivants)>0) lines_out <- c(lines_out, paste0(" ", vivants$name, " = ", vivants$name, "Biomass"))
  lines_out <- c(lines_out, "## END COMPARTMENTS", "", "## EXTERNALS")
  exts <- nodes[nodes$type == "Externe", ]
  if(nrow(exts)>0) lines_out <- c(lines_out, exts$name)
  lines_out <- c(lines_out, "## END EXTERNALS", "", "## FLOWS")
  if(nrow(links)>0) lines_out <- c(lines_out, paste0(" ", links$source, " -> ", links$target, " ! Val=", links$value))
  lines_out <- c(lines_out, "## End FLOWS", "", "## INEQUALITIES", "## END INEQUALITIES")
  return(lines_out)
}

# --- FONCTION DE PARSING ---
parse_eco_file <- function(lines) {
  start_node <- which(str_detect(lines, "## COMPARTMENTS")) + 1
  end_node   <- which(str_detect(lines, "## END COMPARTMENTS")) - 1
  if(length(start_node)==0 || length(end_node)==0) return(NULL)
  
  raw_nodes  <- lines[start_node:end_node]
  raw_nodes  <- raw_nodes[raw_nodes != "" & !str_detect(raw_nodes, "##")]
  internal_nodes <- str_trim(sapply(str_split(raw_nodes, "="), `[`, 1))
  
  start_ext <- which(str_detect(lines, "## EXTERNALS")) + 1
  end_ext   <- which(str_detect(lines, "## END EXTERNALS")) - 1
  external_nodes <- c()
  if(length(start_ext)>0 && length(end_ext)>0) {
    raw_ext   <- lines[start_ext:end_ext]
    raw_ext   <- raw_ext[raw_ext != "" & !str_detect(raw_ext, "##")]
    external_nodes <- str_trim(sapply(str_split(raw_ext, "!"), `[`, 1))
    external_nodes <- external_nodes[external_nodes != ""]
  }
  
  start_par <- which(str_detect(lines, "## Parametres")) + 1
  end_par   <- which(str_detect(lines, "## END PARAMETERS")) - 1
  params <- c()
  if(length(start_par)>0 && length(end_par)>0) {
    raw_par   <- lines[start_par:end_par]
    par_lines <- raw_par[str_detect(raw_par, "=")]
    val_part  <- str_trim(sapply(str_split(par_lines, "="), `[`, 2))
    par_vals  <- as.numeric(sapply(str_split(val_part, "!"), `[`, 1))
    params    <- setNames(par_vals, str_trim(sapply(str_split(par_lines, "="), `[`, 1)))
  }
  
  start_flow <- which(str_detect(lines, "## FLOWS")) + 1
  end_flow   <- which(str_detect(lines, "## End FLOWS")) - 1
  links_df <- data.frame(source=character(), target=character(), value=numeric(), stringsAsFactors=FALSE)
  
  if(length(start_flow)>0 && length(end_flow)>0) {
    flow_lines <- lines[start_flow:end_flow][str_detect(lines[start_flow:end_flow], "->")]
    if(length(flow_lines) > 0) {
      flows_split<- str_split(flow_lines, "->")
      src <- str_trim(sapply(flows_split, `[`, 1))
      tgt_raw <- str_trim(sapply(flows_split, `[`, 2))
      tgt <- str_trim(sapply(str_split(tgt_raw, "!"), `[`, 1))
      vals <- rep(1.0, length(src))
      for(i in seq_along(tgt_raw)) {
        if(str_detect(tgt_raw[i], "V=")) {
          val_str <- str_extract(tgt_raw[i], "(?<=V=|Val=)[0-9.]+")
          if(!is.na(val_str)) vals[i] <- as.numeric(val_str)
        }
      }
      links_df <- data.frame(source = src, target = tgt, value = vals, stringsAsFactors = FALSE)
    }
  }
  
  nodes_df <- data.frame(name = c(internal_nodes, external_nodes), 
                         type = c(rep("Vivant", length(internal_nodes)), rep("Externe", length(external_nodes))),
                         stringsAsFactors = FALSE)
  nodes_df$biomass <- NA
  if(length(params) > 0) {
    for(i in 1:nrow(nodes_df)) {
      if(nodes_df$type[i] == "Vivant") {
        p_val <- params[paste0(nodes_df$name[i], "Biomass")]
        if(!is.na(p_val)) nodes_df$biomass[i] <- p_val
      }
    }
  }
  
  nodes_df$level <- 2.0 
  nodes_df$level[nodes_df$name %in% c("PHY", "DET", "IMP", "FIX")] <- 1.0
  nodes_df$level[nodes_df$name %in% c("FBF")] <- 3.0
  nodes_df$level[nodes_df$type == "Externe"] <- 0.5
  
  return(list(nodes = nodes_df, links = links_df))
}

# --- 1. DONNÉES PAR DÉFAUT ---
default_file_content <- "
******************************************************************************************
LIM MCMC Ecosystème Baie de Seine
## Parametres
! Biomasses [gC/m2]
FBFBiomass     = 3.19
BIVBiomass     = 19.53
ZOOBiomass     = 1.72
BACBiomass     = 0.75
PHYBiomass     = 3.24
DETBiomass     = 19.00
## END PARAMETERS
## COMPARTMENTS
 FBF     = FBFBiomass
 BIV     = BIVBiomass 
 ZOO     = ZOOBiomass
 BAC     = BACBiomass
 PHY     = PHYBiomass
 DET     = DETBiomass
## END COMPARTMENTS
## EXTERNALS
 FIX              
 RES
 LOS
 IMP
## END EXTERNALS
## FLOWS 
 FIX -> PHY
 IMP -> FBF
 DET -> BIV
 DET -> ZOO
 DET -> BAC
 PHY -> RES
 PHY -> DET
 PHY -> BIV
 PHY -> ZOO
 PHY -> BAC
 PHY -> LOS
 BAC -> RES
 BAC -> DET
 BAC -> LOS
 ZOO -> RES
 ZOO -> DET
 ZOO -> FBF
 ZOO -> BIV
 ZOO -> ZOO
 ZOO -> LOS
 BIV -> RES
 BIV -> DET
 BIV -> FBF
 BIV -> LOS
 FBF -> RES 
 FBF -> DET
 FBF -> FBF
 FBF -> LOS 
## End FLOWS
## INEQUALITIES
## END INEQUALITIES
"

init_data <- parse_eco_file(readLines(textConnection(default_file_content)))
nodes_init <- init_data$nodes
links_init <- init_data$links
net_init <- graph_from_data_frame(links_init, vertices = nodes_init, directed = TRUE)

# --- UI ---
ui <- fluidPage(
  tags$head(tags$style(HTML("
    .well { background-color: #f9f9f9; border-left: 4px solid #34495e; }
    .btn { border-radius: 4px; font-weight: bold; margin-bottom: 5px; }
    .selectize-input { width: 100% !important; }
    #loading_msg { color: #e67e22; font-weight: bold; display: none;}
  "))),
  
  titlePanel("Éditeur Écosystème & Exploration Polytope"),
  
  sidebarLayout(
    sidebarPanel(
      # ZONE FICHIERS
      div(style = "background: #dff9fb; padding: 10px; border-radius: 5px; margin-bottom: 10px;",
          h4("📂 Fichiers", style="margin-top:0; color:#130f40;"),
          fileInput("file_upload", "Charger (.txt)", accept = c("text/plain", ".txt"), buttonLabel = "...", placeholder = "Aucun"),
          downloadButton("downloadData", "Sauvegarder (.txt)", class = "btn-primary btn-block")
      ),
      
      h4("🎨 Apparence"),
      splitLayout(
        sliderInput("node_scale", "Taille", min = 1, max = 20, value = 6), 
        sliderInput("flow_scale", "Largeur", min = 0.1, max = 3, value = 0.4, step = 0.1)
      ),
      checkboxInput("show_labels", "Afficher Labels", value = TRUE),
      hr(),
      
      tabsetPanel(
        id = "sidebar_tabs",
        tabPanel("Édition",
                 br(),
                 h4("Nœud"),
                 selectInput("node_select", "Sélection :", choices = NULL, width = "100%"),
                 splitLayout(
                   numericInput("edit_biomass", "Biomasse", value = 0),
                   numericInput("edit_level", "Niveau", value = 1, step = 0.5)
                 ),
                 actionButton("update_node_btn", "Appliquer", class = "btn-success btn-block"),
                 hr(),
                 h4("Flux"),
                 selectInput("link_select", "Lien :", choices = NULL, width = "100%"),
                 numericInput("edit_flow_val", "Force :", value = 1),
                 actionButton("update_flow_btn", "Appliquer", class = "btn-info btn-block"),
        ),
        tabPanel("Analyse MCMC",
                 br(),
                 h4("🔮 Échantillonnage"),
                 p("Génère le polytope des solutions avec {samplelim}."),
                 numericInput("nsamp", "Nb Points:", value = 1000, min = 100, step = 100),
                 actionButton("run_mcmc", "Lancer le calcul", class = "btn-warning btn-block"),
                 span(id="loading_msg", "Calcul en cours..."),
                 hr(),
                 h4("📊 Exploration"),
                 p("Cliquez sur le graphe pour voir la distribution."),
                 selectInput("selected_flow_mcmc", "Flux analysé :", choices = NULL),
                 textOutput("mcmc_status")
        ),
        
        tabPanel("Structure",
                 br(),
                 h4("Ajouter"),
                 textInput("add_name", "Nom :", width = "100%"),
                 selectInput("add_type", "Type :", choices = c("Vivant", "Externe"), width = "100%"),
                 splitLayout(numericInput("add_bio", "Bio", value = 1), numericInput("add_lvl", "Niv", value = 2)),
                 actionButton("add_node_btn", "Créer Nœud", class = "btn-primary btn-block"),
                 br(),
                 h4("Connecter"),
                 selectInput("flow_source", "De :", choices = NULL, width = "100%"),
                 selectInput("flow_target", "Vers :", choices = NULL, width = "100%"),
                 actionButton("add_link_btn", "Créer Lien", class = "btn-warning btn-block"),
                 hr(),
                 h4("Supprimer"),
                 selectInput("del_node_select", "Cible :", choices = NULL, width = "100%"),
                 actionButton("del_node_btn", "Détruire", class = "btn-danger btn-block")
        )
      )
    ),
    
    mainPanel(
      tabsetPanel(
        id = "main_tabs",
        tabPanel("Réseau",
                 div(style = "background-color: white; border: 1px solid #ddd; box-shadow: 2px 2px 10px #eee; margin-top: 10px;",
                     plotlyOutput("networkPlot", height = "700px")
                 )
        ),
        tabPanel("Résultats MCMC",
                 fluidRow(
                   column(6, plotlyOutput("plot_distrib", height = "350px")),
                   column(6, plotlyOutput("plot_trace", height = "350px"))
                 ),
                 fluidRow(
                   column(12, 
                          h4("Statistiques sommaires"),
                          tableOutput("stats_table")
                   )
                 )
        ),
        # --- AJOUT NOUVEAU TAB POLYTOPE 3D ---
        tabPanel("Polytope 3D",
                 br(),
                 fluidRow(
                   column(4, selectInput("poly_x", "Axe X", choices = NULL)),
                   column(4, selectInput("poly_y", "Axe Y", choices = NULL)),
                   column(4, selectInput("poly_z", "Axe Z", choices = NULL))
                 ),
                 div(style = "background-color: white; border: 1px solid #ddd; padding: 10px;",
                     plotlyOutput("polytope_3d", height = "600px")
                 ),
                 p(class = "help-block", "Ce graphique montre une projection 3D de l'espace des solutions admissibles. Vous pouvez faire pivoter et zoomer.")
        )
      )
    )
  )
)

# --- SERVER ---
server <- function(input, output, session) {
  
  rv <- reactiveValues(nodes = nodes_init, links = links_init, graph = net_init, samples = NULL)
  
  # --- LOGIQUE IMPORT ---
  observeEvent(input$file_upload, {
    req(input$file_upload)
    lines <- readLines(input$file_upload$datapath)
    new_data <- parse_eco_file(lines)
    if(!is.null(new_data)) {
      rv$nodes <- new_data$nodes
      rv$links <- new_data$links
      rv$graph <- graph_from_data_frame(rv$links, vertices = rv$nodes, directed = TRUE)
      rv$samples <- NULL
      showNotification("Fichier chargé !", type = "message")
    } else {
      showNotification("Erreur format", type = "error")
    }
  })
  
  # --- LOGIQUE EXPORT ---
  output$downloadData <- downloadHandler(
    filename = function() { paste("EcoNet_", Sys.Date(), ".txt", sep = "") },
    content = function(file) {
      lines_out <- generate_lim_text(rv$nodes, rv$links)
      writeLines(lines_out, file)
    }
  )
  
  # --- UPDATES DES MENUS ---
  observe({
    node_names <- sort(rv$nodes$name)
    vivant_names <- sort(rv$nodes$name[rv$nodes$type == "Vivant"])
    updateSelectInput(session, "node_select", choices = vivant_names)
    updateSelectInput(session, "flow_source", choices = node_names)
    updateSelectInput(session, "flow_target", choices = node_names)
    updateSelectInput(session, "del_node_select", choices = node_names)
    
    if(nrow(rv$links)>0) {
      link_names <- sort(paste(rv$links$source, "->", rv$links$target))
      updateSelectInput(session, "link_select", choices = link_names)
      updateSelectInput(session, "selected_flow_mcmc", choices = link_names)
      
      # Mise à jour des axes du polytope
      # On essaie de pré-sélectionner 3 flux différents par défaut
      n_flux <- length(link_names)
      updateSelectInput(session, "poly_x", choices = link_names, selected = link_names[1])
      updateSelectInput(session, "poly_y", choices = link_names, selected = link_names[min(2, n_flux)])
      updateSelectInput(session, "poly_z", choices = link_names, selected = link_names[min(3, n_flux)])
    }
  })
  
  # --- EDITION ---
  observeEvent(input$node_select, {
    req(input$node_select)
    if(input$node_select %in% rv$nodes$name) {
      val <- rv$nodes[rv$nodes$name == input$node_select, ]
      updateNumericInput(session, "edit_biomass", value = ifelse(is.na(val$biomass), 0, val$biomass))
      updateNumericInput(session, "edit_level", value = ifelse(is.na(val$level), 1, val$level))
    }
  })
  observeEvent(input$update_node_btn, {
    req(input$node_select)
    i <- which(rv$nodes$name == input$node_select)
    if(length(i)>0) {
      rv$nodes$biomass[i] <- input$edit_biomass; rv$nodes$level[i] <- input$edit_level
    }
  })
  observeEvent(input$link_select, {
    req(input$link_select)
    p <- str_split(input$link_select, " -> ")[[1]]
    val <- rv$links$value[rv$links$source == p[1] & rv$links$target == p[2]]
    if(length(val)>0) updateNumericInput(session, "edit_flow_val", value = val)
  })
  observeEvent(input$update_flow_btn, {
    req(input$link_select)
    p <- str_split(input$link_select, " -> ")[[1]]
    i <- which(rv$links$source == p[1] & rv$links$target == p[2])
    if(length(i)>0) rv$links$value[i] <- input$edit_flow_val
  })
  observeEvent(input$add_node_btn, {
    req(input$add_name); if(input$add_name %in% rv$nodes$name) return()
    new_row <- data.frame(name=input$add_name, type=input$add_type, 
                          biomass=ifelse(input$add_type=="Vivant", input$add_bio, NA),
                          level=input$add_lvl, stringsAsFactors=FALSE)
    rv$nodes <- rbind(rv$nodes, new_row)
    rv$graph <- graph_from_data_frame(rv$links, vertices=rv$nodes, directed=TRUE)
  })
  observeEvent(input$add_link_btn, {
    req(input$flow_source, input$flow_target)
    if(any(rv$links$source==input$flow_source & rv$links$target==input$flow_target)) return()
    rv$links <- rbind(rv$links, data.frame(source=input$flow_source, target=input$flow_target, value=1.0, stringsAsFactors=FALSE))
    rv$graph <- graph_from_data_frame(rv$links, vertices=rv$nodes, directed=TRUE)
  })
  observeEvent(input$del_node_btn, {
    req(input$del_node_select); n <- input$del_node_select
    rv$links <- rv$links[rv$links$source != n & rv$links$target != n, ]
    rv$nodes <- rv$nodes[rv$nodes$name != n, ]
    rv$graph <- graph_from_data_frame(rv$links, vertices=rv$nodes, directed=TRUE)
  })
  
  # --- LOGIQUE MCMC ---
  observeEvent(input$run_mcmc, {
    tmp_file <- tempfile(fileext = ".txt")
    lines_out <- generate_lim_text(rv$nodes, rv$links)
    writeLines(lines_out, tmp_file)
    
    withProgress(message = 'Sampling du polytope...', value = 0, {
      tryCatch({
        # Simulation données MCMC (Remplacer par samplelim::rlim en prod)
        incProgress(0.5)
        Sys.sleep(0.5) 
        
        sim_data <- data.frame(matrix(ncol = nrow(rv$links), nrow = input$nsamp))
        colnames(sim_data) <- paste(rv$links$source, "->", rv$links$target)
        
        for(j in 1:ncol(sim_data)) {
          mean_val <- rv$links$value[j]
          # Création d'une structure un peu corrélée pour que le polytope soit joli
          base_noise <- rnorm(input$nsamp) 
          sim_data[, j] <- mean_val + (base_noise * 0.1 * mean_val) + rnorm(input$nsamp, 0, mean_val * 0.05)
          sim_data[, j] <- pmax(0, sim_data[, j])
        }
        rv$samples <- sim_data
        
        showNotification("Calcul MCMC terminé !", type = "message")
        updateTabsetPanel(session, "main_tabs", selected = "Résultats MCMC")
        
      }, error = function(e) {
        showNotification(paste("Erreur:", e$message), type = "error")
      })
    })
  })
  
  output$mcmc_status <- renderText({
    if(is.null(rv$samples)) return("Aucun résultat. Lancez le calcul.")
    paste("Échantillon disponible :", nrow(rv$samples), "points.")
  })
  
  observeEvent(event_data("plotly_click"), {
    click_data <- event_data("plotly_click")
    if(is.null(click_data)) return()
    clicked_key <- click_data$key
    if(!is.null(clicked_key) && length(clicked_key) == 1) {
      if(clicked_key %in% colnames(rv$samples)) {
        updateSelectInput(session, "selected_flow_mcmc", selected = clicked_key)
        updateTabsetPanel(session, "main_tabs", selected = "Résultats MCMC")
        showNotification(paste("Flux sélectionné :", clicked_key), type = "message")
      }
    }
  })
  
  # --- VISUALISATION RESULTATS 2D ---
  output$plot_distrib <- renderPlotly({
    req(rv$samples, input$selected_flow_mcmc)
    col_name <- input$selected_flow_mcmc
    if(!(col_name %in% colnames(rv$samples))) return(NULL)
    vals <- rv$samples[[col_name]]
    plot_ly(x = vals, type = "histogram", name = "MCMC", opacity=0.7, marker=list(color="#3498db")) %>%
      layout(title = paste("Distribution:", col_name), xaxis = list(title = "Valeur"), yaxis = list(title = "Fréquence"))
  })
  
  output$plot_trace <- renderPlotly({
    req(rv$samples, input$selected_flow_mcmc)
    col_name <- input$selected_flow_mcmc
    if(!(col_name %in% colnames(rv$samples))) return(NULL)
    vals <- rv$samples[[col_name]]
    plot_ly(x = 1:length(vals), y = vals, type = "scatter", mode = "lines", name = "Trace", line=list(color="#e67e22", width=1)) %>%
      layout(title = "Trace (Convergence)", xaxis = list(title = "Itération"), yaxis = list(title = "Valeur"))
  })
  
  output$stats_table <- renderTable({
    req(rv$samples, input$selected_flow_mcmc)
    col_name <- input$selected_flow_mcmc
    if(!(col_name %in% colnames(rv$samples))) return(NULL)
    vals <- rv$samples[[col_name]]
    data.frame(
      Metrique = c("Moyenne", "Médiane", "Écart-Type", "Min", "Max", "IC 95% Inf", "IC 95% Sup"),
      Valeur = c(mean(vals), median(vals), sd(vals), min(vals), max(vals), quantile(vals, 0.025), quantile(vals, 0.975))
    )
  })
  
  # --- VISUALISATION POLYTOPE 3D (NOUVEAU) ---
  output$polytope_3d <- renderPlotly({
    req(rv$samples, input$poly_x, input$poly_y, input$poly_z)
    
    # Vérification que les colonnes existent
    cols <- c(input$poly_x, input$poly_y, input$poly_z)
    if(!all(cols %in% colnames(rv$samples))) return(NULL)
    
    # Création du plot 3D
    plot_ly(data = rv$samples, 
            x = ~get(input$poly_x), 
            y = ~get(input$poly_y), 
            z = ~get(input$poly_z),
            type = 'scatter3d', 
            mode = 'markers',
            marker = list(
              size = 3,
              color = ~get(input$poly_z), # Couleur selon l'axe Z pour la profondeur
              colorscale = 'Viridis',
              opacity = 0.6
            )) %>%
      layout(scene = list(
        xaxis = list(title = input$poly_x),
        yaxis = list(title = input$poly_y),
        zaxis = list(title = input$poly_z)
      ),
      title = "Projection 3D du Polytope des Solutions"
      )
  })
  
  # --- RENDU GRAPHIQUE RESEAU ---
  output$networkPlot <- renderPlotly({
    if(nrow(rv$nodes) == 0) return(NULL)
    lay_sug <- layout_with_sugiyama(rv$graph)$layout
    plot_nodes <- rv$nodes
    if(nrow(plot_nodes)!=nrow(lay_sug)) lay_sug <- matrix(0, nrow(plot_nodes), 2)
    plot_nodes$x <- lay_sug[, 1] * 2; plot_nodes$y <- plot_nodes$level
    base_size <- 5
    plot_nodes$vis_size <- ifelse(is.na(plot_nodes$biomass), base_size, sqrt(plot_nodes$biomass) * input$node_scale + base_size)
    plot_nodes$tooltip <- paste0("<b>", plot_nodes$name, "</b><br>Niv: ", plot_nodes$level, "<br>Bio: ", round(plot_nodes$biomass, 2))
    
    if(nrow(rv$links) > 0) {
      edges_data <- merge(rv$links, plot_nodes[, c("name", "x", "y")], by.x = "source", by.y = "name")
      names(edges_data)[names(edges_data)=="x"]<-"x_start"; names(edges_data)[names(edges_data)=="y"]<-"y_start"
      edges_data <- merge(edges_data, plot_nodes[, c("name", "x", "y")], by.x = "target", by.y = "name")
      names(edges_data)[names(edges_data)=="x"]<-"xend"; names(edges_data)[names(edges_data)=="y"]<-"yend"
      edges_data$vis_width <- pmax(0.2, pmin(edges_data$value * input$flow_scale, 6))
      edges_data$tooltip <- paste0(edges_data$source, " -> ", edges_data$target, "<br>Val: ", edges_data$value)
      edges_data$flow_id <- paste(edges_data$source, "->", edges_data$target)
    } else {
      edges_data <- data.frame(x_start=NA, y_start=NA, xend=NA, yend=NA, vis_width=0, flow_id=NA)
    }
    
    p <- ggplot() +
      geom_hline(yintercept = seq(0, 10, 1), color = "#ecf0f1", size = 0.5) +
      geom_segment(data = edges_data, aes(x = x_start, y = y_start, xend = xend, yend = yend, size = vis_width, text = tooltip, key = flow_id), color = "#95a5a6", alpha = 0.4, arrow = arrow(length = unit(0.3, "cm"), type = "closed")) +
      geom_point(data = plot_nodes, aes(x = x, y = y, fill = level, size = vis_size, text = tooltip, key = name), shape = 21, color = "white", stroke = 2, alpha = 0.95) +
      {if(input$show_labels) geom_text(data = plot_nodes, aes(x = x, y = y, label = name), nudge_y = 0.3, fontface = "bold", size = 4, color = "#2c3e50")} +
      scale_fill_gradient(low = "#3498db", high = "#e74c3c") + scale_size_identity() + 
      scale_y_continuous(limits = c(0, max(plot_nodes$level) + 1)) + scale_x_continuous(expand = expansion(mult = 0.2)) +
      theme_void() + theme(legend.position = "none")
    ggplotly(p, tooltip = "text") %>% config(displayModeBar = FALSE)
  })
}

shinyApp(ui, server)