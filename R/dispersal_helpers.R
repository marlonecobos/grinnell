# dispersers according to values from suitability layer
disperser_rules <- function(layer, max_dispersers) {
  maxsuit <- terra::global(layer, "max", na.rm = TRUE)[[1]]
  Nd_list <- seq_len(max_dispersers)
  incNd <- maxsuit / max_dispersers
  S_list <- seq(incNd, maxsuit, length.out = max_dispersers)

  return(list(Nd_list = Nd_list, S_list = S_list))
}

# defines number of dispersers according to suitability and rules
nd_sval <- function(S_values, disperser_rules) {
  sl <- c(0, disperser_rules$S_list)
  idx <- findInterval(S_values, sl, left.open = TRUE)
  res <- numeric(length(S_values))
  valid <- idx > 0 & idx <= length(disperser_rules$Nd_list)
  res[valid] <- disperser_rules$Nd_list[idx[valid]]

  return(res)
}


# finds locations in the matrix according to coordinates and matrix features
set_loc <- function(coord, NW_vertex, cell_size) {
  loc_val <- cbind(row = NW_vertex[1] - coord[, 2],
                   column = coord[, 1] - NW_vertex[2])

  return(floor(loc_val / cell_size) + 1)
}


# creates a matrix where all cells with records are set as 1 and the others as 0
set_pop <- function(data, NW_vertex, layer_dim, cell_size,
                    proportion = 1, rule = c("random", "suitability"),
                    set_seed = 1) {
  rule <- match.arg(rule)

  nr <- nrow(data)
  C <- matrix(0L, nrow = layer_dim[1], ncol = layer_dim[2])
  if (nr == 0) return(C)

  if (proportion == 1) {
    samp <- data[, 2:3, drop = FALSE]
  } else {
    n <- round(nr * proportion)
    if (n == 0) return(C)

    if (!is.null(set_seed)) set.seed(set_seed)

    if (rule == "random") {
      idx <- sample(nr, n)
    } else {
      probs <- data[, 4]
      idx <- sample(nr, n, prob = probs)
    }
    samp <- data[idx, 2:3, drop = FALSE]
  }

  cells <- set_loc(samp, NW_vertex, cell_size)

  # keep only cells inside the matrix
  valid <- cells[, 1] >= 1 & cells[, 1] <= layer_dim[1] &
    cells[, 2] >= 1 & cells[, 2] <= layer_dim[2]

  if (any(valid)) {
    C[cells[valid, , drop = FALSE]] <- 1L
  }

  return(C)
}


# generates an initial matrix with colonized cells according to a layer and points
initial_colonized <- function(data, base_layer, proportion = 1,
                              rule = c("random", "suitability"),
                              set_seed = 1) {
  l_meta <- layer_metadata(base_layer)

  C <- set_pop(data, l_meta$NW_vertex, l_meta$layer_dim, l_meta$cell_size,
               proportion, rule, set_seed)

  return(C)
}



# sample cells from suitable areas
suitable_cells <- function(suit_layer, data = NULL) {

  if (is.null(data)) {
    vals <- terra::values(suit_layer, mat = FALSE)
    idx <- which(vals > 0)

    if (length(idx) == 0) {
      stop("No suitable cells (> 0) found in 'suit_layer'.")
    }

    xy <- terra::xyFromCell(suit_layer, idx)

    return(data.frame(species = "Species", longitude = xy[, 1],
                      latitude = xy[, 2], suitability = vals[idx]))
  } else {
    sp <- as.character(data[1, 1])
    suit_bar <- terra::extract(suit_layer, data[, 2:3, drop = FALSE],
                               ID = FALSE)[[1]]
    tokeep <- which(suit_bar > 0)

    if (sum(tokeep) == 0) {
      stop("None of the records lay in suitable areas to start the simulation.",
           "\n  Try decreasing 'suitability_threshold' or, if projections are done,",
           "\n  try distinct combinations of the periods for the simulation.")
    }

    return(data.frame(species = sp, longitude = data[tokeep, 2],
                      latitude = data[tokeep, 3],
                      suitability = suit_bar[tokeep]))
  }
}


# id cells that have been colonized in a matrix
which_colonized <- function(colonized_matrix, suitability_matrix = NULL,
                            proportion = 1, rule = c("random", "suitability"),
                            set_seed = 1) {
  rule <- match.arg(rule)

  if (!is.null(suitability_matrix)) {
    idx <- which(colonized_matrix >= 1 & suitability_matrix > 0)
  } else {
    if (proportion < 1 && rule == "weighted") {
      stop("'suitability_matrix' is required when rule = 'suitability'.")
    }
    idx <- which(colonized_matrix >= 1)
  }

  n <- length(idx)
  if (n == 0) {
    res <- matrix(integer(0), nrow = 0, ncol = 2)
    colnames(res) <- c("row", "col")
    return(res)
  }

  if (proportion < 1) {
    ns <- ceiling(n * proportion)
    if (!is.null(set_seed)) set.seed(set_seed)

    if (rule == "random") {
      idx <- idx[sample.int(n, ns)]
    } else {
      keys <- rexp(n) / suitability_matrix[idx]
      idx <- idx[order(keys)[seq_len(ns)]]
    }
  }

  colonized_cells <- arrayInd(idx, .dim = dim(colonized_matrix))
  colnames(colonized_cells) <- c("row", "col")

  return(colonized_cells)
}


# derive angle and distance of a movement based on a dispersal kernel
angle_distance <- function(n = 1, dispersal_kernel = c("normal", "log_normal"),
                           kernel_spread = 1,
                           set_seed = 1) {
  dispersal_kernel <- match.arg(dispersal_kernel)

  if (!is.null(set_seed)) set.seed(set_seed)

  theta <- runif(n = n, min = 0, max = 2 * pi)

  if (dispersal_kernel == "normal") {
    rad <- abs(rnorm(n = n, mean = 0, sd = kernel_spread))
  }
  if (dispersal_kernel == "log_normal") {
    rad <- rlnorm(n = n, meanlog = 0, sdlog = kernel_spread)
  }

  return(list(angle = theta, distance = rad))
}


# get accessed cells based on angle_distance and previously
which_accessed <- function(colonized_cells, angle_distance, layer_dim) {
  d_lat <- round(angle_distance$distance * sin(angle_distance$angle))
  d_lon <- round(angle_distance$distance * cos(angle_distance$angle))

  new_row <- colonized_cells[, 1] + d_lat
  new_col <- colonized_cells[, 2] + d_lon

  out <- new_row < 1 | new_row > layer_dim[1] |
    new_col < 1 | new_col > layer_dim[2]

  if (any(out)) {
    new_row[out] <- colonized_cells[out, 1]
    new_col[out] <- colonized_cells[out, 2]
  }

  return(cbind(row = new_row, col = new_col))
}


# runs simulation steps to update accessed areas
dispersal_steps <- function(colonized_matrix, suitability_matrix,
                            disperser_rules, proportion_to_disperse = 1,
                            sampling_rule = c("random", "suitability"),
                            dispersal_kernel = c("normal", "log_normal"),
                            kernel_spread = 1, set_seed = NULL) {
  # initial checks
  if (missing(colonized_matrix)) {
    stop("Argument 'colonized_matrix' must be defined.")
  }
  if (missing(suitability_matrix)) {
    stop("Argument 'suitability_matrix' must be defined.")
  }
  if (missing(disperser_rules)) {
    stop("Argument 'disperser_rules' must be defined.")
  }
  sampling_rule <- match.arg(sampling_rule)
  dispersal_kernel <- match.arg(dispersal_kernel)

  if (!is.null(set_seed)) set.seed(set_seed)

  layer_dim <- dim(colonized_matrix)

  # select colonized cells
  colonized_cells <- which_colonized(
    colonized_matrix, suitability_matrix,
    proportion = proportion_to_disperse,
    rule = sampling_rule, set_seed = NULL
  )

  if (nrow(colonized_cells) == 0) {
    return(matrix(0L, nrow = layer_dim[1], ncol = layer_dim[2]))
  }

  # number of dispersers per colonized cell
  Sv <- suitability_matrix[colonized_cells]
  n_dispersers <- nd_sval(Sv, disperser_rules)
  total_disp <- sum(n_dispersers)

  if (total_disp == 0) {
    return(matrix(0L, nrow = layer_dim[1], ncol = layer_dim[2]))
  }

  # expand colonized cells by their disperser counts (one row per disperser)
  rep_idx <- rep.int(seq_len(nrow(colonized_cells)), times = n_dispersers)
  cpos <- colonized_cells[rep_idx, , drop = FALSE]

  # single vectorized draw for all dispersers
  ad <- angle_distance(
    n = total_disp, dispersal_kernel = dispersal_kernel,
    kernel_spread = kernel_spread, set_seed = NULL
  )
  rc_now <- which_accessed(cpos, ad, layer_dim)

  # count landings per cell (accurately handles duplicate landings)
  lin_idx <- (rc_now[, 2] - 1L) * layer_dim[1] + rc_now[, 1]
  counts <- tabulate(lin_idx, nbins = layer_dim[1] * layer_dim[2])

  return(matrix(counts, nrow = layer_dim[1], ncol = layer_dim[2]))
}



# update A after dispersal step
update_accessed <- function(accessed_matrix, accessed_matrix_now) {
  idx <- which(accessed_matrix_now > 0)
  if (length(idx) > 0) {
    accessed_matrix[idx] <- accessed_matrix[idx] + accessed_matrix_now[idx]
  }

  return(accessed_matrix)
}


# update C after dispersal step
update_colonized <- function(colonized_matrix, accessed_matrix,
                             suitability_matrix) {
  idx <- which(accessed_matrix > 0 & suitability_matrix > 0)
  if (length(idx) > 0) {
    colonized_matrix[idx] <- colonized_matrix[idx] + accessed_matrix[idx]
  }
  return(colonized_matrix)
}
