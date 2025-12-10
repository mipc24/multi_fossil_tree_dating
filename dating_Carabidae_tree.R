# Setup ------------------------------------------------------------------------
rm(list = ls())
invisible(gc())
options(stringsAsFactors = FALSE)

# Load libraries ---------------------------------------------------------------
library(ape)
library(stringr)
library(phangorn)
library(tidyverse)
library(phytools)

# Functions --------------------------------------------------------------------
convert_path_to_wsl <- function(win_path) {
  p <- normalizePath(win_path, winslash = "/", mustWork = FALSE)
  sub("^([A-Za-z]):", "/mnt/\\L\\1", p, perl = TRUE)}

append_if_missing <- function(file, lines_to_add) {
  cur <- character(0)
  if (file.exists(file)) cur <- readLines(file, warn = FALSE)
  for (ln in lines_to_add) {
    if (!any(trimws(cur) == trimws(ln))) cur <- c(cur, ln)}
  writeLines(cur, con = file)}

extract_node_ages <- function(tree) {
  ages <- branching.times(tree)
  return(ages)}

tokenise_label <- function(x) {
  x %>%
    str_replace_all("[\\.\\-]", "_") %>%
    str_split("_") %>%
    unlist() %>%
    unique() %>%
    .[. != ""]}

match_calibration_to_tips <- function(tree, calibration_name) {
  cal_tokens <- tokenise_label(tolower(calibration_name))
  matched <- sapply(tree$tip.label, function(tip) {
    tip_tokens <- tokenise_label(tolower(tip))
    all(cal_tokens %in% tip_tokens)})
  tree$tip.label[matched]}

# ------------------------------------------------------------------------------
# 1- First step of dating (TreePL)
# ------------------------------------------------------------------------------
num_sites <- "453"
dating_tree_multi_fossil <- function(treefile, calibrations, nthreads = 4, 
                                     num_sites = num_sites, verbose = TRUE) {
  if (!file.exists(treefile))
    stop("Input treefile not found: ", treefile)
  full_tree <- read.tree(treefile)
  if (verbose) cat("Loaded tree with", length(full_tree$tip.label), "tips\n")
  mito_tips <- grep("_M$", full_tree$tip.label, value = TRUE)
  barcode_tips <- setdiff(full_tree$tip.label, mito_tips)
  if (length(mito_tips) == 0) {
    if (verbose) cat("No mito labels detected — dating full tree\n")
    tree <- full_tree
  } else {
    if (verbose) {
      cat("Mixed mito + barcode tree detected\n")
      cat("Using only mito tips for dating:", length(mito_tips), "tips\n")}
    tree <- drop.tip(full_tree, barcode_tips)}
  zero_edges <- which(tree$edge.length == 0)
  if (length(zero_edges) > 0) {
    tree$edge.length[zero_edges] <- 1e-6
    if (verbose) cat("Adjusted", length(zero_edges), "zero-length edges\n")}
  
  matched_cals <- list()
  for (name in names(calibrations)) {
    min_age <- as.numeric(calibrations[[name]]["min"])
    max_age <- as.numeric(calibrations[[name]]["max"])
    tips <- match_calibration_to_tips(tree, name)
    if (length(tips) < 2) {
      warning("Calibration '", name, "' matched <2 tips — skipped")
      next}
    matched_cals[[name]] <- list(tips = tips, min = min_age, max = max_age)
    if (verbose)
      cat("Calibration:", name, "| matched tips:", length(tips), "| min:", min_age, "| max:", max_age, "\n")}
  if (length(matched_cals) == 0)
    stop("No calibrations matched ≥2 tips. Cannot continue.")
  max_ages <- sapply(matched_cals, function(x) x$max)
  root_name <- names(which.max(max_ages))
  root_age  <- max(max_ages)
  root_group <- matched_cals[[root_name]]$tips
  if (verbose) cat("Root age =", root_age, "\n")
  other_tips <- setdiff(tree$tip.label, root_group)
  outgroup_tip <- other_tips[1]
  fixed_tree_path <- file.path(dirname(treefile), paste0("fixed_", basename(treefile)))
  write.tree(tree, fixed_tree_path)
  if (verbose) cat("Wrote fixed tree:", fixed_tree_path, "\n")
  
  cfg_path <- tempfile(pattern = "treepl_cfg_", fileext = ".txt")
  tree_wsl  <- convert_path_to_wsl(fixed_tree_path)
  out_wsl   <- "/tmp/treepl_output.nwk"
  cfg <- c(paste("treefile =", tree_wsl), paste("outfile =", out_wsl), paste("numsites =", num_sites), paste("nthreads =", nthreads), "",
           "### ROOT CALIBRATION ###", paste("mrca = rootcal", paste(c(root_group[1], outgroup_tip), collapse = " ")),
           paste("min = rootcal", root_age), paste("max = rootcal", root_age), "")
  for (nm in names(matched_cals)) {
    if (nm == root_name) next
    tips <- matched_cals[[nm]]$tips
    cfg <- c(cfg, paste("mrca =", nm, paste(tips, collapse = " ")), paste("min =", nm, matched_cals[[nm]]$min), paste("max =", nm, matched_cals[[nm]]$max),"")}
  cfg <- c(cfg, "opt = 2", "optad = 2", "optcvad = 2", "moredetail")
  writeLines(cfg, cfg_path)
  if (verbose) cat("TreePL config written to:", cfg_path, "\n")
  cfg_wsl <- convert_path_to_wsl(cfg_path)
  treepl_exec <- "/home/linuxbrew/.linuxbrew/bin/treePL"
  if (verbose) cat("Running TreePL...\n")
  system2("wsl", args = c(treepl_exec, cfg_wsl), stdout = NULL, stderr = NULL)
  final_out <- file.path(dirname(treefile), paste0(sub("\\.nwk$", "", basename(treefile)), "_dated_treePL.nwk"))
  system2("wsl", args = c("cp", out_wsl, convert_path_to_wsl(final_out)), stdout = NULL, stderr = NULL)
  if (!file.exists(final_out))
    stop("TreePL did not produce output.")
  dated_tree <- read.tree(final_out)
  
  if (length(mito_tips) > 0) {
    if (verbose) cat("Grafting dated mito-tree back onto full tree...\n")
    new_edge_lengths <- full_tree$edge.length
    get_desc <- function(tr, node) {
      d <- phytools::getDescendants(tr, node)
      if (is.null(d) || length(d) == 0) return(character(0))
      tips <- d[d <= length(tr$tip.label)]
      tr$tip.label[tips]}
    for (i in seq_len(nrow(dated_tree$edge))) {
      child <- dated_tree$edge[i, 2]
      bl <- dated_tree$edge.length[i]
      desc_tips <- get_desc(dated_tree, child)
      if (length(desc_tips) == 0) next
      mrca_full <- suppressWarnings(getMRCA(full_tree, desc_tips))
      if (is.null(mrca_full) || length(mrca_full) != 1 || is.na(mrca_full)) next
      idx <- which(full_tree$edge[, 2] == mrca_full)
      if (length(idx) != 1) next
      new_edge_lengths[idx] <- bl}
    full_tree$edge.length <- new_edge_lengths
    write.tree(full_tree, final_out)
    if (verbose) cat("Final dated tree saved:", final_out, "\n")
  } else {
    write.tree(dated_tree, final_out)
    if (verbose) cat("Final dated tree saved:", final_out, "\n")}
  return(invisible(final_out))}

treefile <- "ryvas_rooted.nwk"

# ------------------------------------------------------------------------------
# 1.1- Test potential fossil calibrations
# ------------------------------------------------------------------------------
# Set fossil calibrations 
calibrations <- list(#Colymbetinae = c(min=11.16, max=15.97),
  Dytiscidae = c(min=155.7, max=166.1),
  #Trachypachidae = c(min=221.5, max=237),
  #Dineutini = c(min=99, max=101),
  #Cupedidae = c(min=228, max=237),
  Cicindelidae = c(min=112, max=115),
  Scaritinae= c(min=15.97, max=23.03),
  Carabini= c(min=5.04, max=5.6),
  Brachinus= c(min=34.9, max=38),
  #Galerita= c(min=49, max=52),
  Lebia= c(min=44.1, max=47),
  Lebiini= c(min=53.4, max=54.3),
  Pterostichini= c(min=80, max=90),
  #Harpalini= c(min=68.2, max=81.1),
  Amara= c(min=54, max=56.5),
  Perigonini= c(min=36, max=48.3),
  #Harpalinae= c(min=92.1, max=102.4),
  Platynini= c(min=52.3, max=55))

tree <- read.tree("ryvas_rooted.nwk")

# Build a fossil contraint table
fossils <- lapply(names(calibrations), function(clade) {
  tips <- grep(clade, tree$tip.label, value = TRUE)
  if (length(tips) < 2) {
    message(paste("WARNING: Not enough tips for calibration:", clade))
    return(NULL)}
  data.frame(Constraint.name = clade, mrca_L = tips[1], mrca_R = tips[2], Min = calibrations[[clade]]["min"], Max = calibrations[[clade]]["max"], stringsAsFactors = FALSE)}) |> dplyr::bind_rows()

# Remove the ones that don't have enough tips for Calibration before running the next function
calibrations <- list(#Colymbetinae = c(min=11.16, max=15.97),
  Dytiscidae = c(min=155.7, max=166.1),
  #Trachypachidae = c(min=221.5, max=237),
  #Dineutini = c(min=99, max=101),
  #Cupedidae = c(min=228, max=237),
  Cicindelidae = c(min=112, max=115),
  Scaritinae= c(min=15.97, max=23.03),
  Carabini= c(min=5.04, max=5.6),
  Brachinus= c(min=34.9, max=38),
  #Galerita= c(min=49, max=52),
  Lebia= c(min=44.1, max=47),
  Lebiini= c(min=53.4, max=54.3),
  Pterostichini= c(min=80, max=90),
  Harpalini= c(min=68.2, max=81.1),
  Amara= c(min=54, max=56.5),
  Perigonini= c(min=36, max=48.3),
  Harpalinae= c(min=92.1, max=102.4),
  Platynini= c(min=52.3, max=55))
  
# Constratint checker adapted from: https://github.com/blackrim/treePL/tree/master/constraint_checker
check_constraints_consistent <- function (phy, cnstrnts) {
  if (!is.rooted(phy)) {
    stop("\n\nWARNING: tree is unrooted! Constraint checking is not possible. Stopping.\n\n")}
  rtax <- cnstrnts$mrca_R
  ltax <- cnstrnts$mrca_L
  nds <- vapply(seq_len(nrow(cnstrnts)), function(i) getMRCA(phy, c(ltax[i], rtax[i])), numeric(1))
  df <- data.frame(constraint = cnstrnts$Constraint.name, node = nds, min = as.numeric(cnstrnts$Min), max = as.numeric(cnstrnts$Max), rtax = rtax, ltax = ltax, stringsAsFactors = FALSE)
  keep  <- rep(TRUE, nrow(df))
  notes <- rep("good", nrow(df))
  
  # 1. check for multiple fossils mapping to same node
  if (anyDuplicated(df$node)) {
    duplicate_nodes <- as.numeric(names(which(table(df$node) > 1)))
    for (nd in duplicate_nodes) {
      idx <- which(df$node == nd)
      ages <- df$min[idx]
      message("Error. The following constraints map to the same node:")
      for (j in idx) {
        message(sprintf("   '%s' (min age=%s).", df$constraint[j], df$min[j]))}
      toDrop <- idx[ages != max(ages)]
      keep[toDrop]  <- FALSE
      notes[toDrop] <- "redundant,younger"}}
  
  # 2. ancestor–descendant age conflict check
  for (i in seq_len(nrow(df))) {
    pnds <- Ancestors(phy, df$node[i], type="all")
    pnds <- pnds[pnds %in% df$node]
    if (length(pnds) > 0) {
      fossil_age <- df$min[i]
      ancestor_ages <- df$min[match(pnds, df$node)]
      if (any(fossil_age >= ancestor_ages)) {
        message(sprintf("Problem with constraint '%s' (minage=%s).", df$constraint[i], fossil_age))
        idx <- which(ancestor_ages <= fossil_age)
        for (ii in idx) {
          anc_idx <- which(df$node == pnds[ii])
          message(sprintf("  Ancestor '%s' has a younger min age (%s).", df$constraint[anc_idx], df$min[anc_idx]))
          keep[anc_idx]  <- FALSE
          notes[anc_idx] <- "invalidated"}}}}
  df$keep  <- keep
  df$notes <- notes
  if (all(df$keep)) {
    message("No issues detected!")}
  df}

res <- check_constraints_consistent(tree, fossils)
res

# Final fossil calibrations
calibrations <- list(#Colymbetinae = c(min=11.16, max=15.97),
  Dytiscidae = c(min=155.7, max=166.1),
  #Trachypachidae = c(min=221.5, max=237),
  #Dineutini = c(min=99, max=101),
  #Cupedidae = c(min=228, max=237),
  Cicindelidae = c(min=112, max=115),
  Scaritinae= c(min=15.97, max=23.03),
  Carabini= c(min=5.04, max=5.6),
  Brachinus= c(min=34.9, max=38),
  #Galerita= c(min=49, max=52),
  Lebia= c(min=44.1, max=47),
  Lebiini= c(min=53.4, max=54.3),
  Pterostichini= c(min=80, max=90),
  #Harpalini= c(min=68.2, max=81.1),
  Amara= c(min=54, max=56.5),
  Perigonini= c(min=36, max=48.3),
  #Harpalinae= c(min=92.1, max=102.4),
  Platynini= c(min=52.3, max=55))

# ------------------------------------------------------------------------------
# 1.2- Run TreePL
# ------------------------------------------------------------------------------
treefile <- "ryvas_rooted.nwk"
dating_tree_multi_fossil(treefile, calibrations)

# ------------------------------------------------------------------------------
# 1.3- Check for polytomies and ultrametricity
# ------------------------------------------------------------------------------
backbone_dated_path <- "C:/Users/mipc_/Desktop/temp_d/data/New_folder/ryvas_rooted_dated_treePL.nwk"
reconstruction_path <- "C:/Users/mipc_/Desktop/temp_d/data/New_folder/ryvas_rooted.nwk"

backbone_tree <- read.tree(backbone_dated_path)
recon_tree <- read.tree(reconstruction_path)

has_polytomies <- function(tree) {
  node_descendants <- sapply(
    (Ntip(tree) + 1):(Ntip(tree) + tree$Nnode),
    function(n) length(phangorn::Descendants(tree, n, type = "children")[[1]]))
  return(any(node_descendants > 2))}

find_polytomies <- function(tree) {
  internal_nodes <- (Ntip(tree) + 1):(Ntip(tree) + tree$Nnode)
  is_poly <- sapply(
    internal_nodes,
    function(n) length(phangorn::Descendants(tree, n, type = "children")[[1]]) > 2)
  internal_nodes[is_poly]}
find_polytomies(backbone_tree)
find_polytomies(recon_tree)

is_ultrametric_tol <- function(tree, tol = 1e-6) {
  depths <- ape::node.depth.edgelength(tree)[1:Ntip(tree)]
  (max(depths) - min(depths)) < tol}

test_tree_properties <- function(tree) {
  cat("\n--- Tree Diagnostics ---\n")
  cat("• Tips:", Ntip(tree), "\n")
  cat("• Nodes:", tree$Nnode, "\n")
  if (has_polytomies(tree)) {
    cat("• Polytomies: YES\n")
  } else {
    cat("• Polytomies: NO (tree is bifurcating)\n")}
  ultra1 <- ape::is.ultrametric(tree)
  ultra2 <- is_ultrametric_tol(tree)
  cat("• Ultrametric (strict):", ultra1, "\n")
  cat("• Ultrametric (tolerant):", ultra2, "\n")}


test_tree_properties(backbone_tree)
test_tree_properties(recon_tree)

ultrametric_tree <- function(ultra_root_tree){
  ultra_root_tree$edge.length[ultra_root_tree$edge.length == 0] <- 1e-8
  ultra_root_tree <- ultra_root_tree %>% force.ultrametric(method = "extend")
  return(ultra_root_tree)}

is.ultrametric(backbone_tree)
ultra_dated_root <- ultrametric_tree(backbone_tree)
is.ultrametric(ultra_dated_root)

write.tree(ultra_dated_root, "ultrametric_ryvas_rooted_dated_treePL.nwk")


# ------------------------------------------------------------------------------
# 2- Second step of dating (chronos)
# ------------------------------------------------------------------------------
# Set up the inputs (undated and dated trees) and confirm that the previous set has produced these files
backbone_dated_path <- "C:/Users/mipc_/Desktop/temp_d/data/New_folder/ultrametric_ryvas_rooted_dated_treePL.nwk"
reconstruction_path <- "C:/Users/mipc_/Desktop/temp_d/data/New_folder/ryvas_rooted.nwk"
file.exists(backbone_dated_path)
file.exists(reconstruction_path)

fix_backbone_dating_to_reconstruction <- function(
    backbone_dated_path, reconstruction_path, plot_result = TRUE, support_threshold = 50, cluster_threshold = 0.5,    
    pick_rule = c("oldest","min_uncertainty","best_support")) {
  pick_rule <- match.arg(pick_rule)
  library(ape)
  library(phangorn)
  library(progress)
  library(future.apply)
  library(parallel)
  n_cores <- max(1, parallel::detectCores() - 1)
  plan(multisession, workers = n_cores)
  cat("Using", n_cores, "cores.\n")
  backbone_dated_tree_path <- backbone_dated_path
  reconstruction_undating_tree_path <- reconstruction_path
  output_dir <- dirname(reconstruction_undating_tree_path)
  print("Step 1: Loading tree files...")
  backbone_tree <- read.tree(backbone_dated_tree_path)
  recon_tree    <- read.tree(reconstruction_undating_tree_path)
  if (any(backbone_tree$edge.length <= 1e-8)) {
    cat("  - Found and fixed tiny/zero-length branches in the backbone tree.\n")
    backbone_tree$edge.length[backbone_tree$edge.length <= 1e-8] <- 1e-8}
  if (any(recon_tree$edge.length <= 1e-8)) {
    cat("  - Found and fixed tiny/zero-length branches in the reconstruction tree.\n")
    recon_tree$edge.length[recon_tree$edge.length <= 1e-6] <- 1e-6}
  
  print("Step 2: Preparing calibration data for chronos()...")
  backbone_ages_map <- setNames(ape::branching.times(backbone_tree), (length(backbone_tree$tip.label) + 1):(length(backbone_tree$tip.label) + backbone_tree$Nnode))
  if (any(backbone_ages_map < 0)) {
    num_neg_nodes <- sum(backbone_ages_map < 0)
    cat(paste("  - Found", num_neg_nodes, "node(s) with negative age. Fixing to 1e-6.\n"))
    backbone_ages_map[backbone_ages_map < 0] <- 1e-6}
  
  calib_df <- data.frame()
  pb <- progress_bar$new(format = "  Preparing calibration [:bar] :percent ETA: :eta", total = length(backbone_ages_map), clear = FALSE, width = 60)
  for (node_id_backbone in names(backbone_ages_map)) {
    pb$tick()
    node_id_backbone_num <- as.numeric(node_id_backbone)
    tips_subset <- ape::extract.clade(backbone_tree, node_id_backbone_num)$tip.label
    if (length(tips_subset) > 1 && all(tips_subset %in% recon_tree$tip.label)) {
      node_id_recon <- ape::getMRCA(recon_tree, tips_subset)
      if (!is.null(node_id_recon)) {
        recon_tips <- ape::extract.clade(recon_tree, node_id_recon)$tip.label
        if (setequal(tips_subset, recon_tips)) {
          node_age <- backbone_ages_map[node_id_backbone]
          support_value <- NA
          if (!is.null(backbone_tree$node.label)) {
            idx <- node_id_backbone_num - length(backbone_tree$tip.label)
            if (idx >= 1 && idx <= length(backbone_tree$node.label)) {
              supp_raw <- backbone_tree$node.label[idx]
              suppressWarnings({
                s_num <- as.numeric(as.character(supp_raw))
                if (!is.na(s_num)) support_value <- s_num else support_value <- NA})}}
          calib_df <- rbind(calib_df, data.frame(backbone_node = node_id_backbone_num, node = node_id_recon, age.min = node_age,
                                                 age.max = node_age, backbone_support = support_value, stringsAsFactors = FALSE))}}}}
  calib_df <- calib_df[!duplicated(calib_df$node), ]
  rownames(calib_df) <- NULL
  print(paste("Successfully prepared", nrow(calib_df), "calibration candidates."))
  if (nrow(calib_df) > 1) {
    cat("Step 3: Clustering calibrations and selecting 1 rep/cluster\n")
    tipsets <- lapply(calib_df$node, function(nd) {
      ape::extract.clade(recon_tree, nd)$tip.label})
    calib_df$ntips <- sapply(tipsets, length)
    k <- length(tipsets)
    J <- matrix(0, nrow = k, ncol = k)
    for (i in seq_len(k-1)) {
      for (j in seq((i+1), k)) {
        a <- tipsets[[i]]; b <- tipsets[[j]]
        J[i,j] <- length(intersect(a,b)) / length(union(a,b))
        J[j,i] <- J[i,j]}}
    diag(J) <- 1
    D <- as.dist(1 - J)
    hc <- hclust(D, method = "average")
    cut_h <- 1 - cluster_threshold
    clusters <- cutree(hc, h = cut_h)
    calib_df$cluster <- clusters
    pick_one <- function(df_cluster) {
      if (nrow(df_cluster) == 1) return(df_cluster[1, , drop=FALSE])
      if (pick_rule == "oldest") {
        idx <- which.max(df_cluster$age.max)
        return(df_cluster[idx, , drop = FALSE])
      } else if (pick_rule == "min_uncertainty") {
        uncertainty <- df_cluster$age.max - df_cluster$age.min
        idx <- which.min(uncertainty)
        return(df_cluster[idx, , drop = FALSE])
      } else if (pick_rule == "best_support") {
        if (all(is.na(df_cluster$backbone_support))) {
          idx <- which.max(df_cluster$age.max)
        } else {
          idx <- which.max(ifelse(is.na(df_cluster$backbone_support), -Inf, df_cluster$backbone_support))}
        return(df_cluster[idx, , drop = FALSE])}}
    selected_list <- lapply(split(calib_df, calib_df$cluster), pick_one)
    calib_selected_df <- do.call(rbind, selected_list)
    rownames(calib_selected_df) <- NULL
    cat(sprintf("  - clusters: %d -> selected calibrations: %d\n", length(unique(clusters)), nrow(calib_selected_df)))
  } else {
    calib_selected_df <- calib_df}
  calib_for_chronos <- data.frame(node = calib_selected_df$node, age.min = as.numeric(calib_selected_df$age.min), 
                                  age.max = as.numeric(calib_selected_df$age.max), soft.bounds = FALSE, stringsAsFactors = FALSE)
  calib_df <- calib_for_chronos
  print("Step 4: Diagnosing and filtering conflicting calibration points...")
  if (nrow(calib_df) > 1) {
    nodes_to_check <- calib_df$node
    ages <- calib_df$age.min
    names(ages) <- nodes_to_check
    conflicting_nodes <- c()
    pb_conflict <- progress_bar$new(format = "  Checking conflicts [:bar] :percent ETA: :eta", total = length(nodes_to_check), clear = FALSE, width = 60)
    for (i in 1:length(nodes_to_check)) {
      pb_conflict$tick()
      ancestor_node <- nodes_to_check[i]
      ancestor_age <- ages[as.character(ancestor_node)]
      descendant_nodes <- phangorn::Descendants(recon_tree, ancestor_node, type = "all")
      calibrated_descendants <- intersect(descendant_nodes, nodes_to_check)
      if (length(calibrated_descendants) > 0) {
        descendant_ages <- ages[as.character(calibrated_descendants)]
        if (any(descendant_ages > ancestor_age)) {
          conflicting_descendants <- calibrated_descendants[descendant_ages > ancestor_age]
          conflicting_nodes <- c(conflicting_nodes, ancestor_node, conflicting_descendants)}}}
    conflicting_nodes <- unique(conflicting_nodes)
    if (length(conflicting_nodes) > 0) {
      print(paste("  - Found", length(conflicting_nodes), "conflicting calibration points. Removing them."))
      calib_df_cleaned <- calib_df[!calib_df$node %in% conflicting_nodes, ]
    } else {
      calib_df_cleaned <- calib_df}
    print(paste("  - Retaining", nrow(calib_df_cleaned), "non-conflicting calibration points."))
  } else {
    calib_df_cleaned <- calib_df}
  
  print("Step 5: Running chronos() dating analysis... This may take some time.")
  calib_df_soft <- calib_df_cleaned
  calib_df_soft$age.min <- calib_df_cleaned$age.min * 0.95
  calib_df_soft$age.max <- calib_df_cleaned$age.max * 1.05
  calib_df_soft$soft.bounds <- TRUE
  start_time <- Sys.time()
  chronos_ctrl <- chronos.control(iter.max = 100000)  
  dated_tree_chronos <- tryCatch({
    cat("  - Attempt 1: Running chronos with hard constraints...\n")
    ape::chronos(recon_tree, lambda = 1, model = "correlated", calibration = calib_df_cleaned, control = chronos_ctrl)
  }, error = function(e) {
    cat("  - WARNING: Hard constraints failed:\n")
    cat(paste("    ", e$message, "\n"))
    cat("  - Attempt 2: Trying soft constraints...\n")
    ape::chronos(recon_tree, lambda = 2, model = "relaxed", calibration = calib_df_soft, control = chronos_ctrl)})
  end_time <- Sys.time()
  print(paste("Dating analysis completed in", round(difftime(end_time, start_time, units="mins"),2), "minutes."))
  dated_recon_tree <- dated_tree_chronos
  
  print("Step 6: Transferring bootstrap support values from backbone...")
  if (is.null(backbone_tree$node.label) || length(backbone_tree$node.label) == 0 ||
      all(is.na(backbone_tree$node.label) | backbone_tree$node.label == "")) {
    cat("  - Backbone tree has no bootstrap/node-labels. Skipping bootstrap transfer.\n")
  } else {
    if (is.null(dated_recon_tree$node.label)) dated_recon_tree$node.label <- rep("", dated_recon_tree$Nnode)
    backbone_bs_numeric <- suppressWarnings(as.numeric(as.character(backbone_tree$node.label)))
    backbone_bs_numeric[is.na(backbone_bs_numeric)] <- NA
    support_origin <- rep("barcode", dated_recon_tree$Nnode)
    for (i in seq_len(backbone_tree$Nnode)) {
      backbone_node_id <- length(backbone_tree$tip.label) + i
      tips_subset <- ape::extract.clade(backbone_tree, backbone_node_id)$tip.label
      if (length(tips_subset) > 1 && all(tips_subset %in% dated_recon_tree$tip.label)) {
        recon_node_id <- ape::getMRCA(dated_recon_tree, tips_subset)
        if (!is.null(recon_node_id)) {
          backbone_bs_value <- backbone_bs_numeric[i]
          recon_node_label_idx <- recon_node_id - length(dated_recon_tree$tip.label)
          dated_recon_tree$node.label[recon_node_label_idx] <- backbone_bs_value
          support_origin[recon_node_label_idx] <- "mitogenome"}}}}
  print("Bootstrap transfer completed.")
  output_path <- file.path(output_dir, paste0(tools::file_path_sans_ext(basename(reconstruction_path)), "_dated_chronos.nwk"))
  ape::write.tree(dated_recon_tree, file = output_path)
  print(paste("Final dated tree has been saved to:", output_path))}

# Run chronos ------------------------------------------------------------------
fix_backbone_dating_to_reconstruction(backbone_dated_path = backbone_dated_path, reconstruction_path = reconstruction_path)





