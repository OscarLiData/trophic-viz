# ==============================================================================
# VISUALISATION RÉSEAU TROPHIQUE (Bowf 2017)
# ==============================================================================

# --- 1. NETTOYAGE ET INSTALLATION ---
rm(list = ls()) 
cat("\014")    

# Fonction pour installer les paquets manquants automatiquement
ensure_package <- function(pkg) {
  if (!require(pkg, character.only = TRUE)) {
    install.packages(pkg, dependencies = TRUE)
    library(pkg, character.only = TRUE)
  }
}

ensure_package("igraph")
ensure_package("stringr")


# 3. LECTURE ET PARSING (Le Moteur) ---
lines <- readLines("DeclarationFileBOWF-short.txt")

# A. Extraction des Nœuds Internes et de leurs variables de biomasse
start_node <- which(str_detect(lines, "## COMPARTMENTS")) + 1
end_node   <- which(str_detect(lines, "## END COMPARTMENTS")) - 1
raw_nodes  <- lines[start_node:end_node]
raw_nodes  <- raw_nodes[raw_nodes != "" & !str_detect(raw_nodes, "##")]
internal_nodes <- str_trim(sapply(str_split(raw_nodes, "="), `[`, 1))
biomass_vars   <- str_trim(sapply(str_split(raw_nodes, "="), `[`, 2))

# B. Extraction des Nœuds Externes
start_ext <- which(str_detect(lines, "## EXTERNALS")) + 1
end_ext   <- which(str_detect(lines, "## END EXTERNALS")) - 1
raw_ext   <- lines[start_ext:end_ext]
raw_ext   <- raw_ext[raw_ext != "" & !str_detect(raw_ext, "##")]
external_nodes <- str_trim(sapply(str_split(raw_ext, "!"), `[`, 1))
external_nodes <- external_nodes[external_nodes != ""]

# C. Extraction des Valeurs de Paramètres (Biomasses)
start_par <- which(str_detect(lines, "## Parametres")) + 1
end_par   <- which(str_detect(lines, "## END PARAMETERS")) - 1
raw_par   <- lines[start_par:end_par]
par_lines <- raw_par[str_detect(raw_par, "=")]
par_names <- str_trim(sapply(str_split(par_lines, "="), `[`, 1))
val_str   <- str_trim(sapply(str_split(par_lines, "="), `[`, 2))
par_vals  <- as.numeric(sapply(str_split(val_str, "!"), `[`, 1)) # Enlève les commentaires
params    <- setNames(par_vals, par_names)

# D. Extraction des Flux 
start_flow <- which(str_detect(lines, "## FLOWS")) + 1
end_flow   <- which(str_detect(lines, "## End FLOWS")) - 1
raw_flows  <- lines[start_flow:end_flow]
flow_lines <- raw_flows[str_detect(raw_flows, "->")]
flows_split<- str_split(flow_lines, "->")
sources    <- str_trim(sapply(flows_split, `[`, 1))
targets    <- str_trim(sapply(flows_split, `[`, 2))
targets    <- str_trim(sapply(str_split(targets, "!"), `[`, 1)) # Nettoyage commentaire

#  4. CONSTRUCTION DU GRAPHE 
all_nodes <- c(internal_nodes, external_nodes)
links_df <- data.frame(source = sources, target = targets)
net <- graph_from_data_frame(d = links_df, vertices = data.frame(name = all_nodes), directed = TRUE)

# 5. ENRICHISSEMENT DES DONNÉES 

# A. Assignation des Biomasses
V(net)$biomass <- NA 
# On boucle pour assigner la bonne valeur au bon nœud
for(i in seq_along(internal_nodes)) {
  node_name <- internal_nodes[i]
  var_name  <- biomass_vars[i]
  V(net)[node_name]$biomass <- params[var_name]
}

# B. Calcul de la Taille (Proportionnelle à la racine carrée de la biomase)
base_size <- 10
# Si biomasse existe -> calcul, sinon -> taille fixe
V(net)$size <- ifelse(!is.na(V(net)$biomass), 
                      sqrt(V(net)$biomass) * 8 + base_size, 
                      base_size)

# C. Couleurs (Interne vs Externe)
V(net)$color <- ifelse(V(net)$name %in% internal_nodes, "#66c2a5", "#fc8d62")

#  6. CALCUL DU LAYOUT
# Sugiyama pour la hiérarchie trophique
set.seed(123)
lay <- layout_with_sugiyama(net)$layout
lay[, 2] <- -lay[, 2] # Inversion axe Y pour avoir les Producteurs en bas

# 7. AFFICHAGE FINAL 
par(bg = "white", mar = c(1, 1, 3, 1)) 

plot(net, 
     layout = lay,
     
     # Nœuds
     vertex.label.color = "black",
     vertex.label.cex = 0.8,
     vertex.label.font = 2,        # Gras
     vertex.frame.color = "white", # Contour blanc style "sticker"
     vertex.frame.width = 2.5,
     
     # Arêtes
     edge.color = "grey70",
     edge.width = 1.2,
     edge.arrow.size = 0.4,
     edge.curved = 0.3,            # Courbes douces
     
     main = "Réseau Trophique Baie de Seine (2017)\nTaille proportionnelle à la biomasse"
)

# Légende
legend("topleft", 
       legend = c("Compartiment (Vivant)", "Externe (Import/Export)"), 
       col = c("#66c2a5", "#fc8d62"), 
       pch = 21, pt.bg = c("#66c2a5", "#fc8d62"), 
       pt.cex = 2, bty = "n", cex = 0.9)