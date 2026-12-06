#' Access database
#'
#' A function to pull database information from a [domino()] object
#'
#' @param dom a [domino()] object that has been created
#' @param name_only a boolean for whether to return only the name of the database used
#'                  or the entire database that is stored. Default TRUE.
#' @return  A vector of unique databases used in building the [domino()] object OR
#'          a data frame that includes the database information used in the [domino()] object creation
#' @export
#' @family accessors
#' @examples
#' data(DominoObjects)
#' dom <- DominoObjects$built_dom_tiny
#' database_name <- dom_database(dom)
#' full_database <- dom_database(dom, name_only = FALSE)
#'
dom_database <- function(dom, name_only = TRUE) {
    check_arg(dom, allow_class = "domino", allow_len = 1)
    check_arg(name_only, allow_class = "logical", allow_len = 1)
    
    db <- slot(dom, "db_info")
    if (name_only) {
        return(unique(db$database_name))
    } else {
        return(db)
    }
}

#' Access z-scores
#'
#' A function to pull z-scored expression from a [domino()] object
#'
#' @param dom a [domino()] object that has been created with [create_domino()]
#' @return  A matrix containing the z-scored gene expression values for each gene (row) by cell (column)
#' @export
#' @family accessors
#' @examples
#' data(DominoObjects)
#' dom <- DominoObjects$built_dom_tiny
#' zscores <- dom_zscores(dom)
#'
dom_zscores <- function(dom) {
    check_arg(dom, allow_class = "domino", allow_len = 1)
    slot(dom, "z_scores")
}

#' Access counts
#'
#' A function to pull gene expression from a [domino()] object
#'
#' @param dom a [domino()] object that has been created with [create_domino()]
#' @return  A matrix containing the gene expression values for each gene (row) by cell (column)
#' @export
#' @family accessors
#' @examples
#' data(DominoObjects)
#' dom <- DominoObjects$built_dom_tiny
#' counts <- dom_counts(dom)
#' 
dom_counts <- function(dom) {
    check_arg(dom, allow_class = "domino", allow_len = 1)
    as.matrix(slot(dom, "counts"))
}

#' Access clusters
#'
#' A function to pull cluster information from a [domino()] object
#'
#' @param dom a [domino()] object that has been created with [create_domino()]
#' @param labels A boolean for whether to return the cluster labels for each cell
#'   or the clusters used for inferring communication
#' @return A vector containing either the names of the clusters used or factors of
#'   the cluster label for each individual cell
#' @export
#' @family accessors
#' @examples
#' data(DominoObjects)
#' dom <- DominoObjects$built_dom_tiny
#' cluster_names <- dom_clusters(dom)
#' cell_cluster_label <- dom_clusters(dom, labels = TRUE)
#' 
dom_clusters <- function(dom, labels = FALSE) {
    check_arg(dom, allow_class = "domino", allow_len = 1)
    check_arg(labels, allow_class = "logical", allow_len = 1)

    clust <- slot(dom, "clusters")
    if (labels) {
        return(clust)
    } else {
        return(levels(clust))
    }
}

#' Access transcription factor activity scores
#'
#' A function to pull transcription factor activity scores from a [domino()] object
#'
#' @param dom a [domino()] object that has been created with [create_domino()]
#' @return  A matrix containing the transcription factor activity scores for each TF (row) by cell (column)
#' @export
#' @family accessors
#' @examples
#' data(DominoObjects)
#' dom <- DominoObjects$built_dom_tiny
#' tf_activation <- dom_tf_activation(dom)
#' 
dom_tf_activation <- function(dom) {
    check_arg(dom, allow_class = "domino", allow_len = 1)
    slot(dom, "features")
}

#' Access correlations
#'
#' A function to pull receptor-transcription factor correlations from a [domino()] object
#'
#' @param dom a [domino()] object that has been created with [create_domino()]
#' @param type either "rl" or "complex", to select between the receptor-ligand or complex correlation matrix
#' @return  A matrix containing the correlation values for each receptor (row) by transcription factor (column)
#' @export
#' @family accessors
#' @examples
#' data(DominoObjects)
#' dom <- DominoObjects$built_dom_tiny
#' cor_matrix <- dom_correlations(dom, "rl")
#' 
dom_correlations <- function(dom, type = "rl") {
    check_arg(dom, allow_class = "domino", allow_len = 1)
    check_arg(type, allow_class = "character", allow_len = 1, allow_values = c("rl", "complex"))
    # dispatch with switch
    corrs <- switch(type,
        complex = slot(dom, "cor"),
        rl = slot(dom, "misc")[["rec_cor"]]
    )
    return(corrs)
}

#' Access linkages
#'
#' A function to pull linkages from a [domino()] object
#'
#' @param dom a [domino()] object that has been created with [create_domino()]
#' @param link_type one value (out of "complexes", "receptor-ligand",
#'                  "tf-target", "tf-receptor", "receptor", "incoming-ligand") used
#'                  to select the desired type of linkage. Note that "receptor" and
#'  "incoming-ligand" are only available when by_cluster is set to TRUE.
#' @param by_cluster A boolean to indicate whether to return linkages overall or by cluster
#' @return  A list containing linkages between some combination of receptors, ligands,
#'   transcription factors, and clusters
#' @export
#' @family accessors
#' @examples
#' data(DominoObjects)
#' dom <- DominoObjects$built_dom_tiny
#' complexes <- dom_linkages(dom, "complexes")
#' tf_rec_by_cluster <- dom_linkages(dom, "tf-receptor", TRUE)
#' 
dom_linkages <- function(dom, link_type = c(
    "complexes", "receptor-ligand", "tf-target", "tf-receptor", "receptor", "incoming-ligand"),
by_cluster = FALSE) {

    check_arg(dom, allow_class = "domino", allow_len = 1)
    check_arg(by_cluster, allow_class = "logical", allow_len = 1)
    link_type <- match.arg(link_type)
    
    links <- slot(dom, "linkages")

    if (by_cluster) {
        result <- switch(link_type,
            "tf-receptor" = links$clust_tf_rec,
            "receptor" = links$clust_rec,
            "incoming-ligand" = links$clust_incoming_lig,
            stop("This linkage type is not available")
        )
    } else {
        result <- switch(link_type,
            "complexes" = links$complexes,
            "receptor-ligand" = links$rec_lig,
            "tf-target" = links$tf_targets,
            "tf-receptor" = links$tf_rec,
            stop("This linkage type is not available.")
        )
    }
    return(result)
}

#' Access signaling
#'
#' A function to pull signaling matrices from a [domino()] object
#' [dom_signaling()] and [dom_signalling()] are synonyms.
#'
#' @param dom a [domino()] object that has been created with [create_domino()]
#' @param cluster either NULL to indicate global signaling or a specific cluster for which a signaling matrix
#'   is desired. Must match naming of clusters in the [domino()] object.
#' @return  A data frame containing the signaling score through each ligand (row) by each cluster (column) OR
#'. a data frame containing the global summed signaling scores between receptors (rows) and ligands (columns)
#'  of each cluster
#' @export
#' @family accessors
#' @examples
#' data(DominoObjects)
#' dom <- DominoObjects$built_dom_tiny
#' monocyte_signaling <- dom_signaling(dom, cluster = "CD14_monocyte")
#'
dom_signaling <- function(dom, cluster = NULL) {
    check_arg(dom, allow_class = "domino", allow_len = 1)
    check_arg(cluster, allow_class = c("character", "NULL"), allow_len = c(0, 1),
        allow_values = dom_clusters(dom))
    if (is.null(cluster)) {
        as.data.frame(slot(dom, "signaling"))
    } else {
        as.data.frame(slot(dom, "cl_signaling_matrices")[[cluster]])
    }
}

#' @rdname dom_signaling
#' @export
dom_signalling <- dom_signaling

#' Access differential expression
#'
#' A function to pull differential expression p-values from a [domino()] object
#'
#' @param dom a [domino()] object that has been created with [create_domino()]
#' @return  A matrix containing the p-values for differential expression of transcription factors (rows)
#'  in each cluster (columns)
#' @export
#' @family accessors
#' @examples
#' data(DominoObjects)
#' dom <- DominoObjects$built_dom_tiny
#' de_mat <- dom_de(dom)
#' 
dom_de <- function(dom) {
    check_arg(dom, allow_class = "domino", allow_len = 1)
    slot(dom, "clust_de")
}

#' Access build information
#'
#' A function to pull the parameters used when running [build_domino()] from a [domino()] object
#'
#' @param dom a [domino()] object that has been created with [create_domino()]
#' @return  A list containing booleans for whether the object has been created and built, the parameters
#'          used in [create_domino()] and [build_domino()] to infer the signaling network, and the
#'          dominoSignal versions used to create and build the object (NULL if not recorded)
#' @export
#' @family accessors
#' @examples
#' data(DominoObjects)
#' dom <- DominoObjects$built_dom_tiny
#' build_details <- dom_info(dom)
#' 
dom_info <- function(dom) {
    check_arg(dom, allow_class = "domino", allow_len = 1)
    info <- slot(dom, "misc")
    return(list(
        "create" = info$create, "build" = info$build,
        "create_variables" = info$create_vars, "build_variables" = info$build_vars,
        "create_version" = info$create_version, "build_version" = info$build_version
    ))
}

#' Access all features, receptors, or ligands present in a signaling network.
#'
#' This function collates all of the features, receptors, or ligands found in a
#' signaling network anywhere in a list of clusters. This can be useful for
#' comparing signaling networks across two separate conditions. In order to run
#' this [build_domino()] must be run on the object previously.
#'
#' @param dom a [domino()] object containing a signaling network ([build_domino()] was run)
#' @param which_return string indicating whether to collate "features", "receptors", or "ligands".
#'   If NULL then a list of all three will be returned.
#' @param clusters vector indicating clusters to collate network items from.
#'   If left as NULL then all clusters will be included.
#'   Must match naming of clusters in the [domino()] object.
#' @return A vector containing all features, receptors, or ligands in the data set or a list containing all three.
#' @export
#' @family accessors
#' @examples
#' data(DominoObjects)
#' dom <- DominoObjects$built_dom_tiny
#' monocyte_receptors <- dom_network_items(dom, "CD14_monocyte", "receptors")
#' all_tfs <- dom_network_items(dom, which_return = "features")
#' 
dom_network_items <- function(dom, clusters = NULL, which_return = NULL) {
    check_arg(dom, allow_class = "domino", allow_len = 1)
    check_arg(clusters, allow_class = c("character", "NULL"), allow_values = dom_clusters(dom))
    check_arg(which_return, allow_class = c("character", "NULL"),
        allow_values = c("NULL", "features", "receptors", "ligands"),
        allow_len = c(0, 1))

    if (!dom@misc[["build"]]) {
        stop("Please run build_domino prior to generate signaling network.")
    }
    if (is.null(clusters) && is.null(dom@clusters)) {
        stop("There are no clusters in this domino object. Please provide clusters.")
    }
    if (is.null(clusters)) {
        clusters <- levels(dom@clusters)
    }
    # Get all enriched TFs and correlated + expressed receptors for specified clusters
    all_recs <- character()
    all_tfs <- character()
    all_ligs <- character()
    for (cl in clusters) {
        all_recs <- c(all_recs, unlist(dom@linkages$clust_tf_rec[[cl]]))
        tfs <- names(dom@linkages$clust_tf_rec[[cl]])
        tf_wo_rec <- which(lengths(dom@linkages$clust_tf_rec[[cl]]) == 0)
        if (length(tf_wo_rec) > 0) {
            tfs <- tfs[-tf_wo_rec]
        }
        all_tfs <- c(all_tfs, tfs)
        all_ligs <- c(all_ligs, rownames(dom@cl_signaling_matrices[[cl]]))
    }
    all_recs <- unique(all_recs)
    all_tfs <- unique(all_tfs)
    all_ligs <- unique(all_ligs)
    # Make list and return whats asked for
    list_out <- list(features = all_tfs, receptors = all_recs, ligands = all_ligs)
    if (is.null(which_return)) {
        return(list_out)
    } else {
        return(list_out[[which_return]])
    }
}