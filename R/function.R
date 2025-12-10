## File 3
#' Insert surrounding points around a 3D coordinate
#'
#' This function generates neighboring points around a given 3D point
#' by adding all combinations of offsets defined by the step size.
#' It creates a 3D grid centered at the input point using values from
#' -1 to 1 (with interval = stepwise), and returns all coordinates in
#' this local neighborhood.
#'
#' @param point A numeric vector of length 3 representing the (x, y, z)
#'   coordinates of the center point.
#' @param stepwise A numeric value indicating the interval between grid
#'   points in each dimension. Default is \code{1/3}.
#'
#' @return A matrix where each row corresponds to a neighboring point's
#'   (x, y, z) coordinates.
#'
Insert_point <- function(point, stepwise = 1/3) {
  vec <- seq(-1, 1, by = stepwise)
  neighbors_26 <- as.matrix(expand.grid(vec, vec, vec))
  all_neighbors <- sweep(neighbors_26, 2, point, `+`)
  return(all_neighbors)
}

#' Identify boundary (outside) points in a labeled 3D space
#'
#' This function identifies the boundary points of a labeled 3D volumetric object.
#' A point is defined as a boundary point if it has at least \code{neigh_threshold}
#' neighboring voxels belonging to \code{background}. Optionally, additional
#' outer layers of boundary voxels can be extracted.
#'
#' @param space A 3D array representing the labeled space.
#' @param layer Integer; number of outer layers to extract.
#'   Default is \code{1}.
#' @param key Integer; label value representing the object voxels.
#'   Default is \code{1}.
#' @param background Integer; background voxel value.
#'   Default is \code{0}.
#' @param neigh_threshold Minimum number of background neighbors required to
#'   classify a voxel as boundary. Default is \code{1}.
#' @param full_neigh Logical; if \code{TRUE}, uses 26-neighbor connectivity;
#'   if \code{FALSE}, uses 6-neighbor connectivity. Default is \code{FALSE}.
#'
#' @return A data.frame of \code{x, y, z} coordinates representing boundary voxels.
#'
#' @import dplyr
#' @export
Outside_coor <- function(space,
                         layer = 1,
                         key = 1,
                         background = 0,
                         neigh_threshold = 1,
                         full_neigh = FALSE) {

  require(dplyr)

  space_dim <- dim(space)

  # Get coordinates of key voxels
  key_coor <- which(space == key, arr.ind = TRUE)
  key_coor <- as.data.frame(key_coor)
  colnames(key_coor) <- c("x", "y", "z")

  # Convert non-key voxels to background
  space[space != key] <- background

  # Compute how many neighbors are background
  neigh_num <- apply(
    key_coor, 1,
    function(X) {
      Neigh_count_optimized(
        coordinate = X,
        background = background,
        space = space,
        space_dim = space_dim,
        full_neigh = full_neigh
      )
    }
  )

  # Basic boundary points
  outside <- key_coor[neigh_num >= neigh_threshold, ]

  # If user wants more layers
  if (layer >= 2) {
    for (i in 2:layer) {

      neigh_coordinate <- apply(
        outside,
        MARGIN = 1,
        function(X) {
          Neigh_coor(coordinate = X, full_neigh = full_neigh)
        }
      ) %>%
        bind_rows() %>%
        unique() %>%
        semi_join(key_coor, by = c("x", "y", "z"))

      outside <- rbind(outside, neigh_coordinate) %>%
        unique()
    }
  }

  return(outside)
}




#' Insert interpolated points around boundary and interior voxels
#'
#' This function inserts neighboring points around boundary voxels and interior
#' voxels in a 3D binary shape, optionally filtering them using alpha-shape constraints.
#'
#' @param shape_space A 3D array representing the voxel space.
#' @param key Integer value representing the target voxels in `shape_space`.
#' @param stepwise Numeric step size used for generating neighboring points.
#' @param alpha Alpha parameter for `alphashape3d::ashape3d`. If NULL, alpha filtering is skipped.
#' @param neigh_threshold Neighborhood threshold for detecting boundary voxels via `Outside_coor()`.
#'
#' @return A data.table containing the inserted (x, y, z) points.
#' @export
#'
#' @import data.table
#' @import alphashape3d
#'
Insert_points_dt <- function(shape_space,
                             key = 1,
                             stepwise = 0.5,
                             alpha = 1,
                             neigh_threshold = 1) {

  require(data.table)

  # -------------------------------------------------------
  # Identify shape voxels and boundary vs interior voxels
  # -------------------------------------------------------
  shape_points_dt <- which(shape_space == key, arr.ind = TRUE)
  colnames(shape_points_dt) <- c("x", "y", "z")
  shape_points_dt <- data.table::as.data.table(shape_points_dt)

  boundary_points <- Outside_coor(
    space = shape_space,
    layer = 1,
    key = key,
    background = 0,
    neigh_threshold = neigh_threshold,
    full_neigh = TRUE
  )
  boundary_points_dt <- data.table::as.data.table(boundary_points)

  inside_points_dt <- data.table::fsetdiff(shape_points_dt, boundary_points_dt)

  # -------------------------------------------------------
  # Insert points around boundary voxels
  # -------------------------------------------------------
  insert_points_list_boundary <- apply(boundary_points_dt, 1, function(point) {
    neighbors <- Insert_point(point = point, stepwise = stepwise)
    return(as.data.table(neighbors))
  })

  insert_points_boundary <- rbindlist(insert_points_list_boundary)
  insert_points_boundary <- unique(insert_points_boundary)

  # -------------------------------------------------------
  # Insert points around interior voxels (if available)
  # -------------------------------------------------------
  if (nrow(inside_points_dt) != 0) {

    insert_points_list <- apply(inside_points_dt, 1, function(point) {
      neighbors <- Insert_point(point = point, stepwise = stepwise)
      return(as.data.table(neighbors))
    })

    insert_points_inside <- rbindlist(insert_points_list)
    insert_points_inside <- unique(insert_points_inside)

    # Remove interior-inserted duplicates from boundary insertions
    insert_points_boundary <- data.table::fsetdiff(
      insert_points_boundary,
      insert_points_inside
    )
  }

  # -------------------------------------------------------
  # Filter by nearest voxel value (> threshold logic)
  # -------------------------------------------------------
  nearest_points <- round(insert_points_boundary)
  inside_vec <- shape_space[as.matrix(nearest_points)] == key

  # -------------------------------------------------------
  # Optional alpha-shape filtering
  # -------------------------------------------------------
  if (!is.null(alpha)) {
    require(alphashape3d)

    ashape.obj <- alphashape3d::ashape3d(
      x = as.matrix(shape_points_dt),
      alpha = alpha,
      pert = TRUE
    )

    inside_vec.alpha <- alphashape3d::inashape3d(
      as3d = ashape.obj,
      points = as.matrix(insert_points_boundary)
    )

    inside_vec <- inside_vec & inside_vec.alpha
  }

  # -------------------------------------------------------
  # Combine filtered boundary + interior points
  # -------------------------------------------------------
  if (nrow(inside_points_dt) != 0) {
    insert_points_total <- rbind(
      insert_points_boundary[inside_vec, ],
      insert_points_inside
    )
  } else {
    insert_points_total <- insert_points_boundary[inside_vec, ]
  }

  colnames(insert_points_total) <- c("x", "y", "z")
  return(insert_points_total)
}


######### Find the outside points for each cloud

#' Find boundary points in a labeled 3D space
#'
#' Identify outside (boundary) points of data clouds in a labeled 3D space
#' based on neighborhood counts, with an option to expand to multiple layers.
#'
#' @param space A labeled 3D array (or similar) containing data clouds and background.
#' @param layer Integer; number of boundary layers to return (default \code{1}).
#' @param key Value in \code{space} indicating the target data cloud.
#' @param background Value used to represent background (default \code{0}).
#' @param neigh_threshold Numeric; threshold on neighborhood count used to
#'   classify a point as outside.
#' @param full_neigh Logical; whether to use the full neighborhood
#'   (e.g., 26-neighborhood) when counting neighbors.
#'
#' @return A \code{data.frame} with columns \code{x}, \code{y}, and \code{z}
#'   giving the coordinates of outside points.
#'
Outside_coor <- function(space,layer=1,key=1,background=0,neigh_threshold=3,full_neigh=TRUE){
  require(dplyr)

  space_dim = dim(space)

  key_coor <- which(space == key, arr.ind = TRUE)
  key_coor <- as.data.frame(key_coor)
  colnames(key_coor) <- c("x","y","z")

  space[space != key] <- background

  neigh_num <- apply(
    key_coor, 1,
    function(X){
      Neigh_count_optimized(
        coordinate = X,
        background = background,
        space = space,
        space_dim = space_dim,
        full_neigh = full_neigh
      )
    }
  )

  outside <- key_coor[neigh_num >= neigh_threshold, ]

  if (layer >= 2) {
    for (i in 2:layer) {
      neigh_coordinate <- apply(
        outside, MARGIN = 1,
        function(X) Neigh_coor(coordinate = X, full_neigh = full_neigh)
      ) %>%
        dplyr::bind_rows() %>%
        unique() %>%
        dplyr::semi_join(key_coor, by = c("x","y","z"))

      outside <- rbind(outside, neigh_coordinate) %>% unique()
    }
  }
  return(outside)
}


#' Fast neighborhood background count in 3D space
#'
#' Efficiently counts how many neighboring voxels around a given coordinate
#' are equal to the specified background value in a 3D space, using either
#' 26-neighborhood or 6-neighborhood.
#'
#' @param coordinate Integer vector of length 3 giving (x, y, z) indices.
#' @param space A 3D array representing the labeled voxel space.
#' @param background Value representing background (default 0).
#' @param full_neigh Logical; TRUE for 26 neighbors, FALSE for 6 neighbors.
#' @param space_dim Dimensions of \code{space}; defaults to \code{dim(space)}.
#'
#' @return Integer count of neighboring voxels equal to background.
#'
Neigh_count_optimized <- function(coordinate,
                                  space,
                                  background = 0,
                                  full_neigh = TRUE,
                                  space_dim = dim(space)) {

  if(full_neigh){
    relative_coords <- as.matrix(
      expand.grid(x=-1:1, y=-1:1, z=-1:1)
    )[-14, ]   # remove (0,0,0)
  } else {
    relative_coords <- as.matrix(
      expand.grid(x=-1:1, y=-1:1, z=-1:1)
    )[c(5,11,13,15,17,23), ]   # 6-neighborhood
  }

  all_neighbors <- sweep(relative_coords, 2, coordinate, `+`)

  valid_neighbors <- all_neighbors[
    apply(all_neighbors, 1, function(coord){
      all(coord > 0) && all(coord <= space_dim)
    }),
  ]

  neighbor_values <- space[as.matrix(valid_neighbors)]

  return(sum(neighbor_values == background))
}


#' Remove small disconnected components from a labeled 3D space
#'
#' This function keeps only the largest connected component in a labeled
#' 3D space (e.g., after point insertion) and sets all other components
#' to background.
#'
#' @param space_resize A 3D array representing the (possibly) disconnected
#'   labeled space.
#' @param background Value to assign to voxels not belonging to the largest
#'   connected component. Default is \code{0}.
#' @param high_connectivity Logical; passed to \code{Connect_label()} to
#'   control the neighborhood type used for connectivity.
#'
#' @return A 3D array of the same size as \code{space_resize}, where only
#'   the largest connected component is preserved and all other voxels are
#'   set to \code{background}.
#'
#'@export
Remove_separated_part <- function(space_resize,
                                  background = 0,
                                  high_connectivity = FALSE){
  space_resize_label <- Connect_label(
    space = space_resize,
    high_connectivity = high_connectivity,
    background = 0
  )
  label_vec <- unique(as.vector(space_resize_label))
  label_vec <- 1:max(label_vec)

  label_num <- sapply(
    label_vec,
    function(label){ sum(space_resize_label == label) }
  )

  main_part_label <- label_vec[order(label_num, decreasing = TRUE)][1]
  return_space <- space_resize
  return_space[space_resize_label != main_part_label] <- background

  return(return_space)
}


##### Label the connected part
### use imager package
### we need to transfer the array to image and transfer back at last
### the imager label don't consider background, so the first [1,1,1] will be labeled as 0.
### high_connectivity means 6 or 26 neighbours used in defining the connected part in space.

#' Label connected components in a 3D binary image
#'
#' Labels connected components in a 3D binary array using the \code{imager}
#' package, with a choice of 6- or 26-neighborhood connectivity. Background
#' voxels are assigned the \code{background} value.
#'
#' @param space A 3D binary array representing the input space.
#' @param high_connectivity Logical; if \code{TRUE} (default), use 26-neighbor
#'   connectivity; if \code{FALSE}, use 6-neighbor connectivity.
#' @param background Value in \code{space} treated as background (default \code{0}).
#'
#' @return A 3D array of the same dimensions as \code{space}, with connected
#'   components labeled by integers and background set to \code{background}.
#'
#' @import imager
Connect_label <- function(space,high_connectivity=TRUE,background=0){
  require(imager)

  space.cimg <- suppressWarnings(imager::as.cimg(space,dim=dim(space)))

  labeled <- imager::label(space.cimg,high_connectivity = high_connectivity)
  space.label <- drop(as.array(labeled))

  if(space[1,1,1]!=background){
    # the first value in the array will be assigned the 0th part.
    # So if we will need to change the 1 and 0 in the label array.
    space.label[which(space.label==1)] <- NA
    space.label[which(space.label==background)] <- 1
    space.label[which(is.na(space.label))] <- 0
  }

  # Set all background positions explicitly to background in the label array
  space.label[space==background] <- background

  return(space.label)
}


#' Plot labeled 3D space using Plotly
#'
#' Visualizes a labeled 3D array (such as the output of \code{Connect_label()})
#' by plotting all non-background voxels as 3D scatter points.
#'
#' @param SUVR_space A 3D array where non-zero values represent labeled voxels.
#' @param title Plot title (default \code{"SUVR_label"}).
#' @param angle A list of camera eye positions for Plotly 3D view
#'   (default \code{list(x=0, y=1.7, z=0.6)}).
#' @param size Numeric size of scatter points (default \code{3.5}).
#' @param opacity Opacity of scatter points (default \code{1}).
#'
#' @return A \code{plotly} 3D scatter plot object.
#'
#' @import plotly
#' @import dplyr
#' @export
plot_SUVR_with_label <- function(SUVR_space,
                                 title="SUVR_label",
                                 angle=list(x = 0, y = 1.7, z = 0.6),
                                 size = 3.5,
                                 opacity = 1){
  require(dplyr)
  require(plotly)

  SUVR_space <- as.array(SUVR_space)
  df <- as.data.frame(which(SUVR_space != 0, arr.ind = TRUE))
  colnames(df) <- c("x","y","z")
  df$SUVR <- SUVR_space[SUVR_space != 0]

  plot <- plotly::plot_ly(
    data = df,
    x = ~x,
    y = ~y,
    z = ~z,
    type = 'scatter3d',
    mode = 'markers',
    marker = list(size = size, opacity = opacity)
  ) %>%
    layout(
      scene = list(
        aspectmode = 'data',
        xaxis = list(title = "X", autorange = "reversed"),
        yaxis = list(title = "Y"),
        zaxis = list(title = "Z"),
        camera = list(eye = angle)
      ),
      title = title
    )

  return(plot)
}


#' Flux-based medial surface of a 3D object
#'
#' Compute the medial surface of a 3D binary object using a flux-based
#' thinning algorithm. Optionally return only points with low average
#' outward flux without performing thinning.
#'
#' @param object_space A 3D binary array with \code{1} for object and \code{0} for background.
#' @param thresh Numeric threshold for average flux; points with \code{avg_flux < thresh}
#'   are considered medial candidates. Ignored if \code{thresh_prop} is not \code{NULL}.
#' @param thresh_prop Optional numeric in \code{(0, 1)}; if supplied, \code{thresh}
#'   is set to the corresponding quantile of \code{avg_flux}.
#' @param boundary_connect_full Logical; passed to \code{Outside_coor()} to choose
#'   the neighborhood type when finding boundary points.
#' @param boundary_neigh_threshold Numeric threshold used in \code{Outside_coor()}
#'   for boundary detection.
#' @param only_flux Logical; if \code{TRUE}, return only flux points with
#'   \code{avg_flux < thresh} and skip topology-preserving thinning.
#'
#' @return A list with components:
#' \itemize{
#'   \item \code{medial_surface_dt}: \code{data.table} of medial surface points.
#'   \item \code{Skeletal_end}: \code{data.table} of skeletal end points.
#' }
#' If \code{only_flux = TRUE}, only \code{medial_surface_dt} (flux points below threshold)
#' is returned.
#'
#' @import data.table
#' @export
Flux_Medial_Surface <- function(object_space,
                                thresh = -0.2,
                                thresh_prop = NULL,
                                boundary_connect_full = FALSE,
                                boundary_neigh_threshold = 1,
                                only_flux = FALSE) {
  require(data.table)

  # Step 1: boundary points, inside points, flux-available points
  boundary_points <- Outside_coor(
    space = object_space,
    layer = 1,
    key = 1,
    background = 0,
    neigh_threshold = boundary_neigh_threshold,
    full_neigh = boundary_connect_full
  )
  inside_space <- object_space
  inside_space[as.matrix(boundary_points)] <- 0

  inside_points <- which(inside_space == 1, arr.ind = TRUE)
  colnames(inside_points) <- c("x", "y", "z")

  flux_unavailable_points <- Outside_coor(
    space = inside_space,
    layer = 1,
    key = 1,
    background = 0,
    neigh_threshold = 1,
    full_neigh = TRUE
  )
  flux_available_space <- inside_space
  flux_available_space[as.matrix(flux_unavailable_points)] <- 0

  flux_points <- which(flux_available_space == 1, arr.ind = TRUE)
  colnames(flux_points) <- c("x", "y", "z")

  cat("boundary points:", nrow(boundary_points),
      "flux points:", nrow(flux_points), "\n")

  # Step 2: gradient field
  gradients_field <- Calculate_gradient_vector_field(
    inside_points = inside_points,
    boundary_points = boundary_points
  )

  # Step 3: average outward flux
  Flux_field <- Compute_average_outward_flux(
    inside_points = inside_points,
    gradient_vectors = gradients_field,
    flux_points = flux_points
  )

  if (!is.null(thresh_prop)) {
    thresh <- quantile(Flux_field$avg_flux, thresh_prop)
  }

  if (only_flux) {
    filter_flux <- Flux_field[Flux_field$avg_flux < thresh, ]
    return(list(medial_surface_dt = filter_flux))
  }

  # Step 4: topology-preserving thinning
  flux_boundary_points <- Outside_coor(
    space = flux_available_space,
    layer = 1,
    key = 1,
    background = 0,
    neigh_threshold = 1,
    full_neigh = FALSE
  )

  heap <- Flux_field[data.table::data.table(flux_boundary_points)]
  data.table::setorder(heap, -avg_flux)

  remain_object_space <- flux_available_space
  remain_object_space_dt <- as.data.table(
    which(remain_object_space == 1, arr.ind = TRUE)
  )
  colnames(remain_object_space_dt) <- c("x", "y", "z")
  data.table::setkey(remain_object_space_dt, x, y, z)

  neighbors_26 <- as.matrix(expand.grid(-1:1, -1:1, -1:1))
  colnames(neighbors_26) <- c("x", "y", "z")
  neighbors_26_star <- neighbors_26[-14, ]
  neighbors_18 <- neighbors_26[
    !apply(neighbors_26, 1, function(x) all(abs(x) == 1)),
  ]

  Skeletal_end <- data.table()

  count <- 0
  while (nrow(heap) > 0) {
    x <- heap[1]
    heap <- heap[-1]

    if (Check_point_classification(
      point = as.numeric(x[, 1:3]),
      neighbors_18 = neighbors_18,
      neighbors_26_star = neighbors_26_star,
      Object_points_dt = remain_object_space_dt
    ) %in% c("border", "isolated")) {

      if (Check_edge_point(
        Object_points_dt = remain_object_space_dt,
        point = as.numeric(x[, 1:3]),
        neighbors_26 = neighbors_26
      ) && (x[, avg_flux] < thresh)) {

        Skeletal_end <- rbind(Skeletal_end, x)

      } else {
        remain_object_space_dt <- data.table::fsetdiff(
          remain_object_space_dt,
          x[, 1:3]
        )

        neighbor_coords_x_star <- sweep(
          neighbors_26_star,
          2,
          as.numeric(x[, 1:3]),
          "+"
        )
        remain_neighbors <- remain_object_space_dt[
          data.table(neighbor_coords_x_star),
          nomatch = 0
        ]

        remain_neighbors <- data.table::fsetdiff(
          remain_neighbors,
          heap[, 1:3]
        )

        Simple_vector <- apply(remain_neighbors, 1, function(y) {
          Check_point_classification(
            Object_points_dt = remain_object_space_dt,
            point = as.numeric(y),
            neighbors_18 = neighbors_18,
            neighbors_26_star = neighbors_26_star
          ) %in% c("border", "isolated")
        })

        heap <- rbind(heap, Flux_field[remain_neighbors[Simple_vector, ]])
        setorder(heap, -avg_flux)
      }
    }

    count <- count + 1
    if (count %% 300 == 0) {
      cat("Remaining points:", nrow(remain_object_space_dt),
          "Remaining heap:", nrow(heap), "\n")
    }
  }

  return(list(
    medial_surface_dt = remain_object_space_dt,
    Skeletal_end = Skeletal_end
  ))
}

#' Compute inward gradient vectors toward the nearest boundary
#'
#' For each inside point, find the nearest boundary point and compute the
#' normalized inward gradient vector (point → boundary). Optionally returns
#' additional information including radius and matched boundary coordinates.
#'
#' @param inside_points An \code{n x 3} matrix or data.frame of interior points.
#' @param boundary_points An \code{m x 3} matrix or data.frame of boundary points.
#' @param output If \code{NULL} (default), return only normalized gradient vectors.
#'   If \code{"all"}, return a list containing gradients, radius, and matched points.
#'
#' @return Either an \code{n x 3} matrix of normalized gradient vectors, or a list
#'   with additional components if \code{output = "all"}.
#'
#' @export
Calculate_gradient_vector_field <- function(inside_points, boundary_points, output=NULL){

  # Find nearest boundary point for each inside point
  nearest_indices <- apply(inside_points, 1, function(point) {
    which.min(colSums((t(boundary_points) - point)^2))
  })

  matched_boundary_points <- boundary_points[nearest_indices, ]

  # Compute normalized inward gradient vectors
  gradients <- inside_points - matched_boundary_points
  norm <- sqrt(rowSums(gradients^2))
  normalized_gradients <- gradients / norm

  if (is.null(output)) {
    return(normalized_gradients)
  } else if (output == "all") {
    return(list(
      normalized_gradients = normalized_gradients,
      radius = norm,
      matched_boundary_points = matched_boundary_points
    ))
  }
}


#' Compute average outward flux for 3D points
#'
#' Computes the average outward flux for a set of flux-eligible points by
#' aggregating the dot product of normalized 26-neighborhood directions and
#' local inward gradient vectors.
#'
#' @param inside_points An \code{n x 3} matrix/data.frame of interior points.
#' @param gradient_vectors An \code{n x 3} matrix/data.frame of normalized inward
#'   gradient vectors matching \code{inside_points}.
#' @param flux_points An \code{m x 3} matrix/data.frame of points at which flux
#'   can be computed; must be a subset of \code{inside_points}.
#'
#' @return A \code{data.table} with columns \code{x, y, z, avg_flux}.
#'
#' @export
Compute_average_outward_flux <- function(inside_points, gradient_vectors, flux_points) {
  require(data.table)

  flux_points <- as.matrix(flux_points)
  inside_points <- as.matrix(inside_points)
  gradient_vectors <- as.matrix(gradient_vectors)

  # 26 neighbors (excluding center)
  neighbors <- as.matrix(expand.grid(-1:1, -1:1, -1:1))[-14, ]

  # Normalize neighbor directions
  N_i <- neighbors / sqrt(rowSums(neighbors^2))

  # Build gradient lookup table
  gradient_vectors_dt <- data.table::data.table(
    inside_points,
    gx = gradient_vectors[,1],
    gy = gradient_vectors[,2],
    gz = gradient_vectors[,3]
  )
  data.table::setkey(gradient_vectors_dt, x, y, z)

  # Compute flux for a single point
  Compute_flux_for_point <- function(point) {
    neighbor_coords <- sweep(neighbors, 2, point, "+")

    neighbor_gradients <- gradient_vectors_dt[
      .(neighbor_coords[,1], neighbor_coords[,2], neighbor_coords[,3]),
      .(gx, gy, gz)
    ]

    neighbor_gradients_matrix <- as.matrix(neighbor_gradients)

    mean(rowSums(N_i * neighbor_gradients_matrix, na.rm = TRUE))
  }

  # Compute flux for each point
  flux_values <- apply(flux_points, 1, Compute_flux_for_point)

  flux_field_dt <- data.table::data.table(flux_points, avg_flux = flux_values)
  data.table::setkey(flux_field_dt, x, y, z)

  return(flux_field_dt)
}


#' Plot medial surface with boundary points in 3D
#'
#' Visualize medial surface points together with boundary points using
#' a 3D scatter plot.
#'
#' @param Result_only_flux Either a list containing \code{medial_surface_dt}
#'   (as returned by \code{Flux_Medial_Surface()}) or an \code{n x 3}
#'   data.frame/matrix of medial surface coordinates if \code{input_df = TRUE}.
#' @param Boundary_coor_df An \code{m x 3} data.frame/matrix of boundary
#'   point coordinates with columns \code{x, y, z}.
#' @param input_df Logical; if \code{TRUE}, treat \code{Result_only_flux}
#'   directly as a data.frame of \code{x, y, z}. If \code{FALSE} (default),
#'   extract \code{medial_surface_dt} from the list.
#' @param angle A list passed to the Plotly camera \code{eye} argument for
#'   setting the 3D viewing angle. Defaults to
#'   \code{list(x = 0, y = 1.7, z = 0.6)}.
#'
#' @return A \code{plotly} 3D scatter plot object showing medial surface
#'   points (blue) and boundary points (red, semi-transparent).
#'
#' @import plotly
#' @import dplyr
#' @export
Medial_Surface_plot <- function(Result_only_flux,
                                Boundary_coor_df,
                                input_df = FALSE,
                                angle = list(x = 0, y = 1.7, z = 0.6)){
  require(dplyr)
  require(plotly)

  if (input_df) {
    medial_surface_dt <- Result_only_flux[, 1:3]
  } else {
    medial_surface_dt <- Result_only_flux$medial_surface_dt[, 1:3]
  }

  p1 <- plot_ly(
    data = medial_surface_dt,
    x = ~x,
    y = ~y,
    z = ~z,
    type = "scatter3d",
    mode = "markers",
    marker = list(size = 3, color = "blue")
  ) %>%
    layout(
      scene = list(
        aspectmode = "data",
        xaxis = list(title = "X", autorange = "reversed"),
        yaxis = list(title = "Y"),
        zaxis = list(title = "Z"),
        camera = list(eye = angle)
      )
    )

  p2 <- p1 %>%
    add_trace(
      data = Boundary_coor_df,
      x = ~x,
      y = ~y,
      z = ~z,
      type = "scatter3d",
      mode = "markers",
      marker = list(size = 3, color = "red", opacity = 0.3)
    )

  return(p2)
}


#' Plot principal surface with boundary points in 3D
#'
#' Visualize a fitted principal surface (from \code{PS.medial_surface}) together
#' with boundary points using a 3D scatter plot.
#'
#' @param PS.medial_surface A list-like object containing principal surface
#'   results; element \code{[[kn]]} must have a component \code{PS.grid_nocenter}
#'   (principal surface grid) and \code{Curvature}.
#' @param Boundary_coor_df A data.frame or matrix with columns \code{x, y, z}
#'   giving boundary point coordinates.
#' @param kn Integer index indicating which principal surface in
#'   \code{PS.medial_surface} to plot (default \code{3}).
#' @param title Character plot title (default \code{"hippocampus"}).
#' @param stepwise Numeric step size used when mapping from grid coordinates
#'   back to the original space (default \code{1/3}).
#' @param original_space Logical; if \code{TRUE}, rescale principal surface
#'   grid by \code{stepwise} to original space (default \code{FALSE}).
#' @param angle A list passed to Plotly's camera \code{eye} argument to control
#'   the 3D viewing angle.
#'
#' @return A \code{plotly} 3D scatter plot object showing the principal surface
#'   (blue) and boundary points (red, semi-transparent).
#'
#' @import plotly
#' @import dplyr
PS_with_boundary <- function(PS.medial_surface,
                             Boundary_coor_df,
                             kn = 3,
                             title = "hippocampus",
                             stepwise = 1/3,
                             original_space = FALSE,
                             angle = list(x = 0, y = 1.7, z = 0.6)){
  require(dplyr)
  require(plotly)

  PS.grid_nocenter <- as.data.frame(PS.medial_surface[[kn]]$PS.grid_nocenter)
  if (original_space) {
    PS.grid_nocenter <- PS.grid_nocenter * stepwise
  }

  curvature <- round(PS.medial_surface[[kn]]$Curvature, 2)
  colnames(PS.grid_nocenter) <- c("x","y","z")

  p10 <- plotly::plot_ly(
    data = PS.grid_nocenter,
    x = ~x,
    y = ~y,
    z = ~z,
    type = "scatter3d",
    mode = "markers",
    marker = list(size = 3, color = "blue")
  ) %>%
    layout(
      scene = list(
        aspectmode = "data",
        xaxis = list(title = "X", autorange = "reversed"),
        yaxis = list(title = "Y"),
        zaxis = list(title = "Z"),
        camera = list(eye = angle)
      ),
      title = paste0(title)
      # title = paste0(title," kn=",kn," Curvature=",curvature)
    )

  p12 <- p10 %>%
    add_trace(
      data = Boundary_coor_df,
      x = ~x,
      y = ~y,
      z = ~z,
      type = "scatter3d",
      mode = "markers",
      marker = list(size = 3, color = "red", opacity = 0.3)
    )

  return(p12)
}



#' Plot principal surface with two boundary surfaces in 3D
#'
#' Visualize a principal surface together with subject-specific and
#' structural boundary surfaces using a 3D scatter plot.
#'
#' @param PS.medial_surface A list-like object containing principal surface
#'   results; element \code{[[kn]]} must contain \code{PS.grid_nocenter}
#'   and \code{Curvature}.
#' @param structure_boundary_coor_df A data.frame or matrix with columns
#'   \code{x, y, z} for the structural boundary coordinates.
#' @param subject_boundary_coor_df A data.frame or matrix with columns
#'   \code{x, y, z} for the subject-specific boundary coordinates.
#' @param kn Integer index of the principal surface in \code{PS.medial_surface}
#'   to plot (default \code{3}).
#' @param title Character string for the plot title.
#'
#' @return A \code{plotly} 3D scatter plot object showing the principal
#'   surface (blue), subject boundary (red), and structural boundary
#'   (yellow), with semi-transparent boundaries.
#'
#' @import plotly
#' @import dplyr
PS_with_2boundary <- function(PS.medial_surface,
                              structure_boundary_coor_df,
                              subject_boundary_coor_df,
                              kn = 3,
                              title){
  require(dplyr)
  require(plotly)

  PS.grid_nocenter <- as.data.frame(PS.medial_surface[[kn]]$PS.grid_nocenter)
  curvature <- round(PS.medial_surface[[kn]]$Curvature, 2)

  colnames(PS.grid_nocenter) <- c("x","y","z")

  p10 <- plotly::plot_ly(
    data = PS.grid_nocenter,
    x = ~x,
    y = ~y,
    z = ~z,
    type = "scatter3d",
    mode = "markers",
    marker = list(size = 3, color = "blue")
  ) %>%
    layout(
      scene = list(
        aspectmode = "data"
      ),
      title = paste0(title, " kn=", kn, " Curvature=", curvature)
    )

  p11 <- p10 %>%
    add_trace(
      data = subject_boundary_coor_df,
      x = ~x,
      y = ~y,
      z = ~z,
      type = "scatter3d",
      mode = "markers",
      marker = list(size = 3, color = "red", opacity = 0.3)
    )

  p12 <- p11 %>%
    add_trace(
      data = structure_boundary_coor_df,
      x = ~x,
      y = ~y,
      z = ~z,
      type = "scatter3d",
      mode = "markers",
      marker = list(size = 3, color = "yellow", opacity = 0.3)
    )

  return(p12)
}


#' Fit a 3D principal surface
#'
#' Estimate a principal surface for 3D point clouds using either the proposed
#' grid–backfitting method (\code{"gb"}) or the original Hastie–Stuetzle
#' method (\code{"hs"}). Optionally fits multiple surfaces over a range of
#' knot numbers.
#'
#' @param dat An \code{N x 3} numeric matrix or data.frame; each row is a 3D point.
#' @param method Character, either \code{"gb"} (default) for the proposed method
#'   or \code{"hs"} for the original Hastie–Stuetzle algorithm.
#' @param sub.size Integer; number of data points used to fit the surface for
#'   \code{method = "gb"} (default \code{nrow(dat)}), used to reduce computation.
#' @param grid.n Integer; number of grid divisions in each parameter direction
#'   (default \code{100}).
#' @param max.iter Integer; maximum number of backfitting iterations (default \code{10}).
#' @param err.tol Numeric; convergence tolerance for change in fitting error
#'   (default \code{1e-4}).
#' @param kn Integer vector giving the knot numbers for the GAM fits when
#'   \code{method = "gb"}. If \code{length(kn) == 1} and \code{kn == -1},
#'   automatic knot selection in \pkg{mgcv} is used.
#' @param ini Character; initialization method for the 2D parametrization, one
#'   of \code{"pca"} (default), \code{"isomap"}, or \code{"other"}. When
#'   \code{ini = "other"}, \code{ini.para} must be supplied.
#' @param ini.para Optional \code{N x 2} matrix/data.frame of initial 2D
#'   coordinates when \code{ini = "other"}.
#' @param isomap.n Integer; number of nearest neighbors used in \code{vegan::isomap()}
#'   when \code{ini = "isomap"} (default \code{10}).
#' @param flag Logical; if \code{TRUE} (default), print progress messages.
#' @param hs.neighbor Numeric; neighborhood ratio parameter for the
#'   Hastie–Stuetzle method (\code{method = "hs"}).
#' @param result_notcenter Logical; if \code{TRUE} (default), also return
#'   non-centered versions of the fitted surface and grid.
#' @param return_ori_dat Logical; if \code{TRUE} (default), include the
#'   original data \code{dat} in the output.
#' @param return_gam Logical; if \code{TRUE} (default), include fitted GAM
#'   models (\code{surfx}, \code{surfy}, \code{surfz}) for the \code{"gb"} method.
#' @param gaussian_curvature Logical; if \code{TRUE} (default), compute Gaussian
#'   curvature via \code{Surface.Gaussian_Curvature()}, otherwise use
#'   \code{gridCurvature()}.
#'
#' @return
#' For \code{method = "hs"}, a single list with elements such as:
#' \itemize{
#'   \item \code{Proj}: 2D projection of data onto the surface.
#'   \item \code{PS}: 3D coordinates of projected points.
#'   \item \code{PS.grid}: 3D coordinates of the surface grid.
#'   \item \code{No.iter}: number of iterations used.
#'   \item \code{Residual}: pointwise distances to the surface.
#'   \item \code{MSE}: mean squared distance.
#'   \item \code{Curvature}: curvature summary.
#' }
#' For \code{method = "gb"}, a list where each element (indexed by knot value)
#' is a list with the same components as above, and optionally:
#' \itemize{
#'   \item \code{PS_nocenter}, \code{PS.grid_nocenter}: versions in the original
#'         (non-centered) coordinate system.
#'   \item \code{original_dat}: original input data \code{dat}.
#'   \item \code{surfx}, \code{surfy}, \code{surfz}: fitted GAM models.
#' }
#'
#' @import vegan
#' @export
prinSurf <- function(dat, method='gb', sub.size=nrow(dat), grid.n=100, max.iter=10,
                     err.tol=1e-4, kn=3:10, ini="pca", ini.para=NULL, isomap.n=10,
                     flag=TRUE, hs.neighbor=0.05,
                     result_notcenter=TRUE, return_ori_dat=TRUE,
                     return_gam=TRUE, gaussian_curvature=TRUE){
  require(vegan)

  if (method == "hs"){

    ps.hs <- PrinSurf.HS(dat = dat,
                         neighbor.ratio = hs.neighbor,
                         MaxIter = max.iter,
                         Error.Tol = err.tol)

    if (gaussian_curvature){
      curvature <- Surface.Gaussian_Curvature(ps.hs$grid.surf)
      curvature <- sum(abs(curvature))
    } else {
      curvature <- gridCurvature(ps.hs$grid.surf)
    }

    mse <- mean(ps.hs$height^2)
    Prinsurf <- list(
      Proj     = ps.hs$final.proj,
      PS       = ps.hs$proj.surf,
      PS.grid  = ps.hs$grid.surf,
      No.iter  = ps.hs$Iteration,
      Residual = ps.hs$height,
      MSE      = mse,
      Curvature = curvature
    )

    return(Prinsurf)

  } else if (method == "gb"){

    set.seed(0)
    samp <- sample(1:(dim(dat))[1], sub.size)
    samp.dat <- dat[samp, ]

    # center the data
    center <- apply(dat, 2, mean)
    csamp  <- cbind(samp.dat[,1] - center[1],
                    samp.dat[,2] - center[2],
                    samp.dat[,3] - center[3])
    cdat   <- cbind(dat[,1] - center[1],
                    dat[,2] - center[2],
                    dat[,3] - center[3])

    # Initialization of 2D projection
    if (flag){
      print("Begin Initialization!")
    }

    if (ini == "pca"){
      VarCov <- crossprod(csamp)
      eivec <- eigen(VarCov)$vectors
      score <- csamp %*% eivec[,1:2]
      score <- score * sign(score[1,1])
      score1 <- score[,1]
      score2 <- score[,2]
      score1 <- (score1 - min(score1)) / (max(score1) - min(score1))
      score2 <- (score2 - min(score2)) / (max(score2) - min(score2))
      proj <- cbind(score1, score2)
    } else if (ini == "isomap"){
      dis <- vegan::vegdist(csamp, method = "euclidean")
      ord <- vegan::isomap(dis, ndim=2, k=isomap.n)
      ord$points <- ord$points * sign(ord$points[1,1])
      proj <- cbind(
        (ord$points[,1] - min(ord$points[,1])) / diff(range(ord$points[,1])),
        (ord$points[,2] - min(ord$points[,2])) / diff(range(ord$points[,2]))
      )
    } else {
      ini.para.1 <- (ini.para[,1] - min(ini.para[,1])) / diff(range(ini.para[,1]))
      ini.para.2 <- (ini.para[,2] - min(ini.para[,2])) / diff(range(ini.para[,2]))
      proj <- cbind(ini.para.1, ini.para.2)
      proj <- proj[samp, ]
    }

    if (flag){
      print("Initialization Successful!")
    }

    j <- 1
    errDiff <- 100
    errPath <- NULL
    resultList <- NULL

    if ((length(kn) == 1) & (sum(kn) == -1)){
      # automatic knot selection in mgcv
      while ((j <= max.iter) && (errDiff > err.tol)){
        result <- projection.step(csamp, proj, grid.n+1, rep(kn, 3))
        proj.new <- result$proj
        if (j >= 2){
          errDiff <- abs(result$error - errDist) / sub.size
        }
        errDist <- result$error
        errPath <- c(errPath, errDist / sub.size)
        proj <- proj.new
        j <- j + 1
      }

      if (gaussian_curvature){
        curvaturePen <- Surface.Gaussian_Curvature(result$prin.surf)
        curvaturePen <- sum(abs(curvaturePen))
      } else {
        curvaturePen <- gridCurvature(result$prin.surf)
      }

      grid.fit <- result$prin.surf
      newcoor <- apply(cdat, 1, function(x){
        which.min(colSums((t(grid.fit) - x)^2))
      })
      n.search <- grid.n + 1
      y.p <- floor((newcoor - 1) / n.search) + 1
      x.p <- newcoor - (y.p - 1) * n.search
      grid.x <- seq(0, 1, length.out = grid.n + 1)
      projection <- cbind(grid.x[x.p], grid.x[y.p])
      projection <- data.frame(projection)
      dat.surf <- grid.fit[newcoor, ]
      height <- apply(cdat - dat.surf, 1, function(x){ sqrt(sum(x^2)) })
      MSE <- sum(height^2) / nrow(dat)

      returnlist <- list(
        Proj       = projection,
        PS         = dat.surf,
        PS.grid    = result$prin.surf,
        No.iter    = j - 1,
        center_coor= center,
        Residual   = height,
        MSE        = MSE,
        errPath    = errPath,
        Curvature  = curvaturePen
      )

      if (result_notcenter){
        data.surf_nocenter <- cbind(dat.surf[,1] + center[1],
                                    dat.surf[,2] + center[2],
                                    dat.surf[,3] + center[3])
        PS.grid_nocenter <- cbind(result$prin.surf[,1] + center[1],
                                  result$prin.surf[,2] + center[2],
                                  result$prin.surf[,3] + center[3])
        returnlist$PS_nocenter     <- data.surf_nocenter
        returnlist$PS.grid_nocenter <- PS.grid_nocenter
      }

      if (return_ori_dat){
        returnlist$original_dat <- dat
      }

      if (return_gam){
        returnlist$surfx <- result$surfx
        returnlist$surfy <- result$surfy
        returnlist$surfz <- result$surfz
      }

      resultList[[1]] <- returnlist

    } else {
      for (currKn in kn) {
        j <- 1
        errDiff <- 100
        errPath <- NULL
        projPrev <- proj

        while ((j <= max.iter) && (errDiff > err.tol)){
          result <- projection.step(csamp, projPrev, grid.n+1,
                                    kn = c(currKn, currKn, 2 * currKn))
          if (j >= 2){
            errDiff <- abs(result$error - errDist) / sub.size
          }
          errDist <- result$error
          errPath <- c(errPath, errDist / sub.size)
          projPrev <- result$proj
          j <- j + 1
        }

        if (gaussian_curvature){
          curvaturePen <- Surface.Gaussian_Curvature(result$prin.surf)
          curvaturePen <- sum(abs(curvaturePen))
        } else {
          curvaturePen <- gridCurvature(result$prin.surf)
        }

        if (flag){
          print(paste("Current Df is ", currKn,
                      ", current curvature is ", curvaturePen, sep = ""))
        }

        grid.fit <- result$prin.surf
        newcoor <- apply(cdat, 1, function(x){
          which.min(colSums((t(grid.fit) - x)^2))
        })
        n.search <- grid.n + 1
        y.p <- floor((newcoor - 1) / n.search) + 1
        x.p <- newcoor - (y.p - 1) * n.search
        grid.x <- seq(0, 1, length.out = grid.n + 1)
        projection <- cbind(grid.x[x.p], grid.x[y.p])
        projection <- data.frame(projection)
        dat.surf <- grid.fit[newcoor, ]
        height <- apply(cdat - dat.surf, 1, function(x){ sqrt(sum(x^2)) })
        MSE <- sum(height^2) / nrow(dat)

        returnlist <- list(
          Proj       = projection,
          PS         = dat.surf,
          PS.grid    = result$prin.surf,
          No.iter    = j - 1,
          center_coor= center,
          Residual   = height,
          MSE        = MSE,
          errPath    = errPath,
          Curvature  = curvaturePen
        )

        if (result_notcenter){
          data.surf_nocenter <- cbind(dat.surf[,1] + center[1],
                                      dat.surf[,2] + center[2],
                                      dat.surf[,3] + center[3])
          PS.grid_nocenter <- cbind(result$prin.surf[,1] + center[1],
                                    result$prin.surf[,2] + center[2],
                                    result$prin.surf[,3] + center[3])
          returnlist$PS_nocenter      <- data.surf_nocenter
          returnlist$PS.grid_nocenter <- PS.grid_nocenter
        }

        if (return_ori_dat){
          returnlist$original_dat <- dat
        }

        if (return_gam){
          returnlist$surfx <- result$surfx
          returnlist$surfy <- result$surfy
          returnlist$surfz <- result$surfz
        }

        resultList[[currKn]] <- returnlist
      }
    }

    return(resultList)

  } else {
    print("Please choose the method from 'gb' and 'hs'.")
    return(NULL)
  }
}

#' One projection update for the principal surface algorithm
#'
#' Perform a single projection–smoothing step in the principal surface
#' algorithm. Given 3D data and current 2D parametrization, it fits GAM
#' models for each coordinate using thin-plate splines, evaluates the
#' fitted surface on a 2D grid, and reprojects data to their closest
#' points on the surface.
#'
#' @param dat An \code{n x 3} numeric matrix or data.frame of 3D coordinates.
#' @param proj An \code{n x 2} numeric matrix or data.frame with current 2D
#'   parametrization values \code{(t1, t2)} in \code{[0, 1] x [0, 1]}.
#' @param nGrid Integer; number of grid points per dimension in the 2D
#'   parameter space (default used in \code{prinSurf} is typically \code{grid.n + 1}).
#' @param kn Integer vector of length 3 giving the basis dimensions for
#'   the smooth terms in the GAM models (for \code{s(X1)}, \code{s(X2)},
#'   and \code{s(X1, X2)} respectively).
#'
#' @return A list with components:
#' \itemize{
#'   \item \code{proj}: updated \code{n x 2} matrix of 2D parametrization.
#'   \item \code{prin.surf}: \code{(nGrid^2) x 3} matrix of 3D coordinates
#'         for the fitted principal surface on the grid.
#'   \item \code{surfx}, \code{surfy}, \code{surfz}: fitted \code{mgcv::gam}
#'         models for the three coordinates.
#'   \item \code{error}: sum of squared distances between \code{dat} and
#'         their projections on the fitted surface.
#' }
#'
#' @import mgcv
projection.step <- function(dat, proj, nGrid, kn){
  require(mgcv)
  n.data <- nrow(dat) # number of data points
  proj <- data.frame(proj)
  names(proj) <- c('X1', 'X2') # projection on fitted surface with 2d (t1,t2)

  x.gam <- mgcv::gam(dat[,1] ~
                       s(X1, k = kn[1], m = 2) +
                       s(X2, k = kn[2], m = 2) +
                       s(X1, X2, k = kn[3], m = 2),
                     data = proj, method = "REML")
  y.gam <- mgcv::gam(dat[,2] ~
                       s(X1, k = kn[1], m = 2) +
                       s(X2, k = kn[2], m = 2) +
                       s(X1, X2, k = kn[3], m = 2),
                     data = proj, method = "REML")
  z.gam <- mgcv::gam(dat[,3] ~
                       s(X1, k = kn[1], m = 2) +
                       s(X2, k = kn[2], m = 2) +
                       s(X1, X2, k = kn[3], m = 2),
                     data = proj, method = "REML")

  grid.x <- seq(0, 1, length.out = nGrid)
  pred.grid <- expand.grid(grid.x, grid.x)
  names(pred.grid) <- c("X1", "X2")

  x.pred <- predict(x.gam, pred.grid)
  y.pred <- predict(y.gam, pred.grid)
  z.pred <- predict(z.gam, pred.grid)

  grid.fit <- cbind(x.pred, y.pred, z.pred)

  newcoor <- apply(dat, 1, function(x){
    which.min(colSums((t(grid.fit) - x)^2))
  })

  y.p <- floor((newcoor - 1) / nGrid) + 1
  x.p <- newcoor - (y.p - 1) * nGrid
  projn <- cbind(grid.x[x.p], grid.x[y.p])

  data.fit <- grid.fit[newcoor, ]
  currError <- sum((dat - data.fit)^2)

  projection.step <- list(
    proj      = projn,
    prin.surf = grid.fit,
    surfx     = x.gam,
    surfy     = y.gam,
    surfz     = z.gam,
    error     = currError
  )
}


#' Compute Gaussian curvature on a principal surface grid
#'
#' Given a fitted principal surface represented as a grid of 3D points,
#' this function approximates the Gaussian curvature at interior grid
#' locations using finite differences in the 2D parameter space.
#'
#' @param grid.fit A numeric matrix with \code{nGrid^2} rows and 3 columns,
#'   giving the \code{(x, y, z)} coordinates of the principal surface on a
#'   regular \code{nGrid x nGrid} parameter grid (row-major order).
#'
#' @return A numeric matrix of size \code{(nGrid-2) x (nGrid-2)} containing
#'   the Gaussian curvature values on the interior grid points.
#'
#' @keywords internal
Surface.Gaussian_Curvature <- function(grid.fit){
  nGrid <- sqrt(nrow(grid.fit))

  # define Xmat, Ymat, Zmat
  Xmat <- matrix(grid.fit[,1], nGrid, nGrid)
  Ymat <- matrix(grid.fit[,2], nGrid, nGrid)
  Zmat <- matrix(grid.fit[,3], nGrid, nGrid)

  # First-order partial derivatives
  Partialt1 <- function(Mat){
    (Mat[3:nGrid, 2:(nGrid-1)] - Mat[1:(nGrid-2), 2:(nGrid-1)]) / 2
  }

  Partialt2 <- function(Mat){
    (Mat[2:(nGrid-1), 3:nGrid] - Mat[2:(nGrid-1), 1:(nGrid-2)]) / 2
  }

  # Second-order partial derivatives
  Partialt1t1 <- function(Mat){
    Mat[3:nGrid, 2:(nGrid-1)] -
      2 * Mat[2:(nGrid-1), 2:(nGrid-1)] +
      Mat[1:(nGrid-2), 2:(nGrid-1)]
  }

  Partialt2t2 <- function(Mat){
    Mat[2:(nGrid-1), 3:nGrid] -
      2 * Mat[2:(nGrid-1), 2:(nGrid-1)] +
      Mat[2:(nGrid-1), 1:(nGrid-2)]
  }

  Partialt1t2 <- function(Mat){
    (Mat[3:nGrid, 3:nGrid] - Mat[3:nGrid, 1:(nGrid-2)] -
       Mat[1:(nGrid-2), 3:nGrid] + Mat[1:(nGrid-2), 1:(nGrid-2)]) / 4
  }

  # First-order partials
  Xpartialt1 <- Partialt1(Xmat)
  Xpartialt2 <- Partialt2(Xmat)

  Ypartialt1 <- Partialt1(Ymat)
  Ypartialt2 <- Partialt2(Ymat)

  Zpartialt1 <- Partialt1(Zmat)
  Zpartialt2 <- Partialt2(Zmat)

  # Second-order partials
  Xpartialt1t1 <- Partialt1t1(Xmat)
  Xpartialt2t2 <- Partialt2t2(Xmat)
  Xpartialt1t2 <- Partialt1t2(Xmat)

  Ypartialt1t1 <- Partialt1t1(Ymat)
  Ypartialt2t2 <- Partialt2t2(Ymat)
  Ypartialt1t2 <- Partialt1t2(Ymat)

  Zpartialt1t1 <- Partialt1t1(Zmat)
  Zpartialt2t2 <- Partialt2t2(Zmat)
  Zpartialt1t2 <- Partialt1t2(Zmat)

  # Normal vector via cross product
  Normal1 <- Ypartialt1 * Zpartialt2 - Zpartialt1 * Ypartialt2
  Normal2 <- Zpartialt1 * Xpartialt2 - Xpartialt1 * Zpartialt2
  Normal3 <- Xpartialt1 * Ypartialt2 - Ypartialt1 * Xpartialt2

  Norm <- sqrt(Normal1^2 + Normal2^2 + Normal3^2)
  Normal1 <- Normal1 / Norm
  Normal2 <- Normal2 / Norm
  Normal3 <- Normal3 / Norm

  # First fundamental form (E, F, G)
  E <- Xpartialt1^2 + Ypartialt1^2 + Zpartialt1^2
  Fmat <- Xpartialt1 * Xpartialt2 + Ypartialt1 * Ypartialt2 + Zpartialt1 * Zpartialt2
  G <- Xpartialt2^2 + Ypartialt2^2 + Zpartialt2^2

  # Second fundamental form (L, M, N)
  L <- Normal1 * Xpartialt1t1 + Normal2 * Ypartialt1t1 + Normal3 * Zpartialt1t1
  M <- Normal1 * Xpartialt1t2 + Normal2 * Ypartialt1t2 + Normal3 * Zpartialt1t2
  N <- Normal1 * Xpartialt2t2 + Normal2 * Ypartialt2t2 + Normal3 * Zpartialt2t2

  # Gaussian curvature
  GaussianCurvature <- (L * N - M^2) / (E * G - Fmat^2)

  return(GaussianCurvature)
}


#' Plot principal surface with boundary in 3D
#'
#' Visualize a fitted principal surface together with a boundary surface
#' using a 3D scatter plot.
#'
#' @param PS.medial_surface A list of principal surface results (e.g. from
#'   \code{prinSurf()}), where element \code{[[kn]]} contains
#'   \code{PS.grid_nocenter} and \code{Curvature}.
#' @param Boundary_coor_df A data.frame or matrix with columns \code{x, y, z}
#'   giving boundary point coordinates.
#' @param kn Integer index of the principal surface to plot in
#'   \code{PS.medial_surface} (default \code{3}).
#' @param title Character string for the plot title (default \code{"hippocampus"}).
#' @param stepwise Numeric step size used when mapping grid coordinates back to
#'   the original space (default \code{1/3}).
#' @param original_space Logical; if \code{TRUE}, rescale the principal surface
#'   grid by \code{stepwise} to original space (default \code{FALSE}).
#' @param angle A list passed to Plotly's camera \code{eye} argument to control
#'   the 3D viewing angle.
#'
#' @return A \code{plotly} 3D scatter plot object with the principal surface
#'   (blue) and boundary points (red, semi-transparent).
#'
#' @import plotly
#' @import dplyr
#' @export
PS_with_boundary <- function(PS.medial_surface,
                             Boundary_coor_df,
                             kn = 3,
                             title = "hippocampus",
                             stepwise = 1/3,
                             original_space = FALSE,
                             angle = list(x = 0, y = 1.7, z = 0.6)){
  require(dplyr)
  require(plotly)

  PS.grid_nocenter <- as.data.frame(PS.medial_surface[[kn]]$PS.grid_nocenter)
  if (original_space) {
    PS.grid_nocenter <- PS.grid_nocenter * stepwise
  }

  curvature <- round(PS.medial_surface[[kn]]$Curvature, 2)
  colnames(PS.grid_nocenter) <- c("x","y","z")

  p10 <- plotly::plot_ly(
    data = PS.grid_nocenter,
    x = ~x,
    y = ~y,
    z = ~z,
    type = "scatter3d",
    mode = "markers",
    marker = list(size = 3, color = "blue")
  ) %>%
    layout(
      scene = list(
        aspectmode = "data",
        xaxis = list(title = "X", autorange = "reversed"),
        yaxis = list(title = "Y"),
        zaxis = list(title = "Z"),
        camera = list(eye = angle)
      ),
      title = paste0(title)
      # 如果以后想在标题里加 kn 和曲率，可以改成：
      # title = paste0(title, " kn=", kn, " Curvature=", curvature)
    )

  p12 <- p10 %>%
    add_trace(
      data = Boundary_coor_df,
      x = ~x,
      y = ~y,
      z = ~z,
      type = "scatter3d",
      mode = "markers",
      marker = list(size = 3, color = "red", opacity = 0.3)
    )

  return(p12)
}


#' Convert a 3D array into a binary array
#'
#' Threshold a 3D numeric array into a binary array with values
#' \code{background} and \code{key}. Optionally convert \code{NA} values
#' to background.
#'
#' @param data A 3D numeric array.
#' @param threshold Numeric threshold. Values \code{< threshold} are set to
#'   \code{background}, values \code{>= threshold} are set to \code{key}.
#' @param background Value representing background (default \code{0}).
#' @param key Value representing foreground or retained voxels (default \code{1}).
#' @param na_if Logical; if \code{TRUE} (default), replace \code{NA} values in
#'   \code{data} with \code{background}.
#'
#' @return A 3D array of the same dimension as \code{data}, containing only
#'   \code{background} and \code{key}.
#'
#' @export
Binary_transfer <- function(data, threshold, background = 0, key = 1, na_if = TRUE){
  data.new <- data

  if (na_if) {
    data.new[is.na(data)] <- background
  }

  data.new[data < threshold]  <- background
  data.new[data >= threshold] <- key

  return(data.new)
}


#' Partition boundary points relative to a principal surface
#'
#' Determine whether each boundary point lies on the positive or negative
#' side of a principal surface (PS) by evaluating the sign of the dot product
#' between the PS normal vector and the vector from PS to the boundary point.
#'
#' @param PS.medial_surface A list returned by \code{prinSurf()}, containing
#'   principal surface results. Must include \code{$PS.grid_nocenter}.
#' @param kn Integer; index indicating which fitted surface (knot setting)
#'   to use inside \code{PS.medial_surface}.
#' @param boundary_points An \eqn{n \times 3} matrix or data frame of boundary
#'   coordinates.
#'
#' @return A numeric vector of length \code{n}, each element either
#'   \code{+1} or \code{-1}, indicating the side of the surface for each
#'   boundary point.
#'
#' @details
#' For each boundary point, the function:
#' \enumerate{
#'   \item finds its nearest PS grid point,
#'   \item computes the gradient vector from the surface to the boundary point,
#'   \item extracts the corresponding surface normal vector,
#'   \item evaluates the sign of their dot product.
#' }
#'
#' @export
Partition_shape_with_PS <- function(PS.medial_surface, kn = 7, boundary_points){
  require(dplyr)

  # Extract PS surface points
  PS_points_dt <- as.data.frame(PS.medial_surface[[kn]]$PS.grid_nocenter)
  colnames(PS_points_dt) <- c("x", "y", "z")

  # Find the nearest PS grid point for each boundary point
  nearest_indices <- apply(boundary_points, 1, function(point) {
    which.min(colSums((t(PS_points_dt) - point)^2))
  })

  # Compute gradient vectors from PS to boundary points
  matched_PS_points <- PS_points_dt[nearest_indices, ]
  gradients <- boundary_points - matched_PS_points
  norm <- sqrt(rowSums(gradients^2))   # (not used downstream, but kept)

  # Get normal vectors of the PS
  PS.normal_vector <- Surface.Normal_Vector(PS_points_dt, add_zero = TRUE, output_df = TRUE)
  matched_normals <- PS.normal_vector[nearest_indices, ]

  # Dot product sign: +1 or -1
  directions <- sign(rowSums(gradients * as.matrix(matched_normals)))
  return(directions)
}


#' Plot 3D shape with partition labels
#'
#' Visualize boundary or shape points in 3D, colored by a partition label
#' (e.g., side of a principal surface or other categorical/numeric label).
#'
#' @param shape_coord_df A data.frame containing at least columns \code{x}, \code{y}, \code{z}
#'   for 3D coordinates. Additional columns are allowed.
#' @param partition_label A vector (numeric, integer, or factor) of the same length
#'   as the number of rows in \code{shape_coord_df}, giving the partition or group
#'   label for each point.
#' @param legend_name Character string giving the column name used to store
#'   \code{partition_label} in \code{shape_coord_df} (default \code{"projection_type"}).
#' @param title Optional character plot title.
#' @param color_range Optional numeric vector of length 2 specifying the range
#'   for the color scale (used to set \code{cmin} and \code{cmax}).
#' @param size Numeric point size for markers (default \code{2.5}).
#' @param opacity Numeric opacity in \code{[0, 1]} for markers (default \code{0.8}).
#' @param angle A list passed to the Plotly camera \code{eye} argument to control
#'   the 3D viewing angle.
#'
#' @return A \code{plotly} 3D scatter plot object.
#'
#' @import plotly
#' @import dplyr
#' @export
Plot_shape_with_partition_label <- function(shape_coord_df,
                                            partition_label,
                                            legend_name = "projection_type",
                                            title = NULL,
                                            color_range = NULL,
                                            size = 2.5,
                                            opacity = 0.8,
                                            angle = list(x = 0, y = 1.7, z = 0.8)) {
  require(dplyr)
  require(plotly)

  # Attach partition label as a new column (name = legend_name)
  shape_coord_df[[legend_name]] <- partition_label

  # Base marker list
  marker_list <- list(size = size, opacity = opacity)
  if (!is.null(color_range)) {
    marker_list$cmin <- color_range[1]
    marker_list$cmax <- color_range[2]
  }

  plot <- plotly::plot_ly(
    data = shape_coord_df,
    x = ~x,
    y = ~y,
    z = ~z,
    type = "scatter3d",
    mode = "markers",
    marker = marker_list,
    color = shape_coord_df[[legend_name]]
  )

  plot <- plot %>%
    colorbar(title = legend_name) %>%
    layout(
      title = paste0(title),
      scene = list(
        aspectmode = "data",
        xaxis = list(title = "X", autorange = "reversed"),
        yaxis = list(title = "Y"),
        zaxis = list(title = "Z"),
        camera = list(eye = angle)
      )
    )

  return(plot)
}


#' Plot 3D point cloud
#'
#' Generate a 3D scatter plot of a shape or point cloud using \pkg{plotly}.
#' Useful for visualizing boundary points, medial surfaces, or general
#' 3D structures.
#'
#' @param shape_coord_df A data.frame containing columns \code{x}, \code{y}, \code{z}
#'   representing 3D coordinates.
#' @param title Plot title (default: \code{"Plot"}).
#' @param angle A named list passed to the Plotly camera \code{eye} parameter,
#'   controlling the 3D viewing angle.
#' @param size Marker size (default: \code{2.5}).
#' @param opacity Marker opacity in \code{[0,1]} (default: \code{1}).
#'
#' @return A \code{plotly} 3D scatter plot object.
#'
#' @import plotly
#' @import dplyr
#' @export
Plot_shape <- function(shape_coord_df, title = "Plot",
                       angle = list(x = 0, y = 1.7, z = 0.6),
                       size = 2.5, opacity = 1) {
  require(dplyr)
  require(plotly)

  shape_coord_df <- unique(shape_coord_df)

  plotly::plot_ly(
    data = as.data.frame(shape_coord_df),
    x = ~x,
    y = ~y,
    z = ~z,
    type = "scatter3d",
    mode = "markers",
    marker = list(size = size, opacity = opacity)
  ) %>%
    layout(
      scene = list(
        aspectmode = "data",
        xaxis = list(title = "X", autorange = "reversed"),
        yaxis = list(title = "Y"),
        zaxis = list(title = "Z"),
        camera = list(eye = angle)
      ),
      title = title
    )
}


#' Extend medial surface to nearby boundary points
#'
#' Identify boundary points that lie within a specified distance of a fitted
#' principal/medial surface, and treat them as an extension of the surface.
#'
#' @param PS.medial_surface A list of principal/medial surface results (e.g.
#'   from \code{prinSurf()}), where element \code{[[kn]]} contains
#'   \code{PS.grid_nocenter}.
#' @param kn Integer; index specifying which surface in \code{PS.medial_surface}
#'   to use (default \code{7}).
#' @param boundary_points A matrix or data.frame with at least three columns
#'   giving boundary coordinates \code{(x, y, z)}. Only the first three columns
#'   are used.
#' @param distance_threshold Numeric distance threshold. Boundary points whose
#'   minimal Euclidean distance to the surface is less than this value are
#'   returned (default \code{0.3}).
#'
#' @details
#' For each boundary point, the function finds the nearest grid point on the
#' fitted surface \code{PS.grid_nocenter}, computes the Euclidean distance,
#' and returns those boundary points whose distance is below
#' \code{distance_threshold}. The coverage of the extension is limited by the
#' resolution and support of the previously fitted surface.
#'
#' @return A matrix or data.frame (same class as \code{boundary_points[ , 1:3]})
#'   containing the subset of boundary points within the threshold distance.
#'
#' @import dplyr
#' @export
Extend_medial_surface <- function(PS.medial_surface,
                                  kn = 7,
                                  boundary_points,
                                  distance_threshold = 0.3){
  boundary_points <- boundary_points[, 1:3]

  require(dplyr)

  # Extract principal surface grid points
  PS_points_dt <- as.data.frame(PS.medial_surface[[kn]]$PS.grid_nocenter)
  colnames(PS_points_dt) <- c("x", "y", "z")

  # Optional grid info (currently unused but kept for completeness)
  nGrid <- sqrt(nrow(PS_points_dt))
  grid.x <- seq(0, 1, length.out = nGrid)
  pred.grid <- expand.grid(grid.x, grid.x)
  names(pred.grid) <- c("t1", "t2")

  # Nearest grid point on the surface for each boundary point
  nearest_indices <- apply(boundary_points, 1, function(point) {
    which.min(colSums((t(PS_points_dt) - point)^2))
  })

  matched_PS_points <- PS_points_dt[nearest_indices, ]
  gradients <- boundary_points - matched_PS_points
  norm <- sqrt(rowSums(gradients^2))

  Intersection_points <- boundary_points[norm < distance_threshold, ]

  return(Intersection_points)
}

#' Compute normal vectors on a principal surface grid
#'
#' Given a fitted principal surface represented as a regular grid of 3D points,
#' this function approximates unit normal vectors at each grid point using
#' finite differences in the 2D parameter space.
#'
#' @param grid.fit A numeric matrix with \code{nGrid^2} rows and 3 columns,
#'   giving the \code{(x, y, z)} coordinates of the surface on a regular
#'   \code{nGrid x nGrid} grid (row-major order).
#' @param add_zero Logical; if \code{TRUE} (default), pad the interior
#'   \code{(nGrid-2) x (nGrid-2)} normal field with a one-pixel border
#'   of zeros so that the output has dimension \code{nGrid x nGrid}.
#' @param output_df Logical; if \code{TRUE} (default), return a data.frame
#'   with flattened normal components; otherwise return a list of matrices.
#'
#' @return
#' If \code{output_df = TRUE}, a data.frame with three columns:
#' \code{gradient_normalx}, \code{gradient_normaly}, \code{gradient_normalz},
#' containing the flattened normal vectors.
#'
#' If \code{output_df = FALSE}, a list with components:
#' \itemize{
#'   \item \code{gradient_normalx}: matrix of x-components of the normals.
#'   \item \code{gradient_normaly}: matrix of y-components of the normals.
#'   \item \code{gradient_normalz}: matrix of z-components of the normals.
#' }
#'
#' @keywords internal
Surface.Normal_Vector <- function(grid.fit, add_zero = TRUE, output_df = TRUE) {
  nGrid <- sqrt(nrow(grid.fit))

  # Convert x, y, z coordinates into matrices for partial derivative calculation
  Xmat <- matrix(grid.fit[,1], nGrid, nGrid)
  Ymat <- matrix(grid.fit[,2], nGrid, nGrid)
  Zmat <- matrix(grid.fit[,3], nGrid, nGrid)

  # First-order partial derivatives along t1 and t2
  Partialt1 <- function(Mat) {
    (Mat[3:nGrid, 2:(nGrid-1)] - Mat[1:(nGrid-2), 2:(nGrid-1)]) / 2
  }

  Partialt2 <- function(Mat) {
    (Mat[2:(nGrid-1), 3:nGrid] - Mat[2:(nGrid-1), 1:(nGrid-2)]) / 2
  }

  # Compute first-order partial derivatives for x, y, z
  Xpartialt1 <- Partialt1(Xmat)
  Xpartialt2 <- Partialt2(Xmat)

  Ypartialt1 <- Partialt1(Ymat)
  Ypartialt2 <- Partialt2(Ymat)

  Zpartialt1 <- Partialt1(Zmat)
  Zpartialt2 <- Partialt2(Zmat)

  # Normal vector via cross product of partial derivatives
  Normal1 <- Ypartialt1 * Zpartialt2 - Zpartialt1 * Ypartialt2  # Nx
  Normal2 <- Zpartialt1 * Xpartialt2 - Xpartialt1 * Zpartialt2  # Ny
  Normal3 <- Xpartialt1 * Ypartialt2 - Ypartialt1 * Xpartialt2  # Nz

  # Normalize to unit normals
  Norm <- sqrt(Normal1^2 + Normal2^2 + Normal3^2)
  Normal1 <- Normal1 / Norm
  Normal2 <- Normal2 / Norm
  Normal3 <- Normal3 / Norm

  if (add_zero) {
    # Pad to nGrid x nGrid by adding zero border
    Normal1 <- rbind(0, cbind(0, Normal1, 0), 0)
    Normal2 <- rbind(0, cbind(0, Normal2, 0), 0)
    Normal3 <- rbind(0, cbind(0, Normal3, 0), 0)
  }

  if (output_df) {
    Normal1_vector <- as.vector(Normal1)
    Normal2_vector <- as.vector(Normal2)
    Normal3_vector <- as.vector(Normal3)

    normal_df <- data.frame(
      gradient_normalx = Normal1_vector,
      gradient_normaly = Normal2_vector,
      gradient_normalz = Normal3_vector
    )
    return(normal_df)
  }

  return(list(
    gradient_normalx = Normal1,
    gradient_normaly = Normal2,
    gradient_normalz = Normal3
  ))
}

#' Projection distance from boundary points to a principal surface
#'
#' For each boundary point, find the nearest point on a fitted principal
#' surface (PS), compute the signed projection distance along normal
#' directions, and summarize pointwise distances and normals on the PS grid.
#'
#' The sign of the projection distance is determined by the alignment between
#' the vector from PS to boundary and the intrinsic surface normal obtained
#' from \code{Surface.Normal_Vector()}.
#'
#' @param PS.medial_surface A list of principal surface fits (e.g. output
#'   from \code{prinSurf()}), where element \code{[[kn]]} must contain
#'   \code{PS.grid_nocenter} (the surface grid) and \code{Curvature}.
#' @param kn Integer index specifying which surface in
#'   \code{PS.medial_surface} to use (e.g., \code{7} for right, \code{4} for left).
#' @param boundary_points A matrix/data.frame/data.table with at least three
#'   columns giving boundary coordinates \code{(x, y, z)}. Only the first
#'   three columns are used.
#' @param normal_dot_threshold Numeric in \code{[-1, 1]}; threshold on the
#'   absolute dot product between the intrinsic surface normal and the
#'   data-driven difference normal. When the alignment is below this
#'   threshold, the difference normal is used instead of the intrinsic one
#'   in the selected normal fields.
#' @param remove_outPS_points Logical; if \code{TRUE} (default), remove PS
#'   grid points on the boundary of the parameter domain
#'   (\code{t1 \%in\% c(0,1)} or \code{t2 \%in\% c(0,1)}).
#' @param PS_replicate Logical; if \code{FALSE} (default), aggregate
#'   multiple boundary points that project to the same PS grid point using
#'   group summaries. If \code{TRUE}, keep all replicated projections.
#' @param stepwise Numeric step size used to map from inserted space to
#'   original space (default \code{1/3}), consistent with the PS fitting.
#' @param original_space Logical; if \code{TRUE}, rescale the PS grid
#'   coordinates by \code{stepwise} before computing distances so that
#'   distances are in the original space (default \code{FALSE}).
#' @param gradient_normal_only Logical; if \code{TRUE}, only surface
#'   gradient normals are kept (no difference or selected normals are
#'   computed). Default \code{FALSE}.
#' @param output_boundary Logical; if \code{TRUE} (default), include the
#'   original boundary coordinates (\code{original_X}, \code{original_Y},
#'   \code{original_Z}) in the output.
#'
#' @return A data.frame summarizing projections on the PS grid. Columns
#'   always include:
#'   \itemize{
#'     \item \code{t1, t2}: parameter coordinates on the PS grid.
#'     \item \code{x, y, z}: 3D coordinates of the PS grid point.
#'     \item \code{gradient_normalx, gradient_normaly, gradient_normalz}:
#'       intrinsic surface normals from \code{Surface.Normal_Vector()}.
#'     \item \code{proj_distance_positive}: mean positive projection distance
#'       along the selected direction (or single value if \code{PS_replicate = TRUE}).
#'     \item \code{proj_distance_negative}: mean negative projection distance
#'       (stored as positive numbers).
#'     \item \code{abs_normal_product}: mean absolute dot product between
#'       intrinsic and difference normals.
#'   }
#'
#'   If \code{output_boundary = TRUE}, the first three columns are
#'   \code{original_X, original_Y, original_Z}, giving boundary coordinates.
#'
#'   If \code{gradient_normal_only = FALSE}, additional columns are returned:
#'   \itemize{
#'     \item \code{diff_normalx, diff_normaly, diff_normalz}:
#'       (direction-adjusted) difference normals from PS to boundary.
#'     \item \code{selected_normalx, selected_normaly, selected_normalz}:
#'       chosen normals combining intrinsic and difference normals based on
#'       \code{normal_dot_threshold}.
#'   }
#'
#' @import dplyr
#' @export
Projection_distance <- function(PS.medial_surface, kn = 7, boundary_points,
                                normal_dot_threshold = 0.97,
                                remove_outPS_points = TRUE,
                                PS_replicate = FALSE,
                                stepwise = 1/3,
                                original_space = FALSE,
                                gradient_normal_only = FALSE,
                                output_boundary = TRUE){
  require(dplyr)

  # Use only first three columns and coerce to matrix
  boundary_points <- as.matrix(boundary_points[, 1:3])

  # Extract PS points
  PS_points_dt <- as.data.frame(PS.medial_surface[[kn]]$PS.grid_nocenter)
  if (original_space) {
    PS_points_dt <- PS_points_dt * stepwise
  }
  colnames(PS_points_dt) <- c("x", "y", "z")

  # Parameter grid associated with PS
  nGrid <- sqrt(nrow(PS_points_dt))
  grid.x <- seq(0, 1, length.out = nGrid)
  pred.grid <- expand.grid(grid.x, grid.x)
  names(pred.grid) <- c("t1", "t2")

  # Nearest PS grid index for each boundary point
  nearest_indices <- apply(boundary_points, 1, function(point) {
    which.min(colSums((t(PS_points_dt) - point)^2))
  })

  # Difference vectors and unit normals from PS to boundary
  matched_PS_points <- PS_points_dt[nearest_indices, ]
  diff_vec <- boundary_points - as.matrix(matched_PS_points)
  norm <- sqrt(rowSums(diff_vec^2))
  diff_normals <- diff_vec / norm

  # Intrinsic surface normals
  PS.normal_vector <- Surface.Normal_Vector(PS_points_dt, add_zero = TRUE, output_df = TRUE)
  matched_normals <- PS.normal_vector[nearest_indices, ]

  # Dot product between difference normal and intrinsic normal
  diff_normals_df <- as.data.frame(diff_normals)
  colnames(diff_normals_df) <- c("x", "y", "z")
  dot_product <- rowSums(diff_normals_df * as.matrix(matched_normals))
  abs_normal_product <- abs(dot_product)

  # Signed distance along intrinsic normal direction
  directions <- sign(dot_product)
  signed_distances <- norm * directions

  # Adjust difference normals to align with gradient normals
  directed_diff_normals <- as.data.frame(directions * diff_normals)
  colnames(directed_diff_normals) <- c("x", "y", "z")

  matched_PS_points.grid <- pred.grid[nearest_indices, ]

  # Base result table
  results <- data.frame(
    t1 = matched_PS_points.grid$t1,
    t2 = matched_PS_points.grid$t2,
    x  = matched_PS_points$x,
    y  = matched_PS_points$y,
    z  = matched_PS_points$z,
    gradient_normalx = matched_normals$gradient_normalx,
    gradient_normaly = matched_normals$gradient_normaly,
    gradient_normalz = matched_normals$gradient_normalz,
    proj_distance_positive = ifelse(signed_distances > 0,  signed_distances, NA),
    proj_distance_negative = ifelse(signed_distances < 0,  abs(signed_distances), NA),
    abs_normal_product = abs_normal_product
  )

  # Optionally attach original boundary coordinates
  if (output_boundary) {
    results$original_X <- boundary_points[, 1]
    results$original_Y <- boundary_points[, 2]
    results$original_Z <- boundary_points[, 3]
    results <- results %>% relocate(original_X, original_Y, original_Z)
  }

  if (!gradient_normal_only) {
    results$diff_normalx <- directed_diff_normals$x
    results$diff_normaly <- directed_diff_normals$y
    results$diff_normalz <- directed_diff_normals$z

    results$selected_normalx <- ifelse(
      abs_normal_product >= normal_dot_threshold,
      matched_normals$gradient_normalx,
      directed_diff_normals$x
    )
    results$selected_normaly <- ifelse(
      abs_normal_product >= normal_dot_threshold,
      matched_normals$gradient_normaly,
      directed_diff_normals$y
    )
    results$selected_normalz <- ifelse(
      abs_normal_product >= normal_dot_threshold,
      matched_normals$gradient_normalz,
      directed_diff_normals$z
    )

    if (!PS_replicate) {
      suppressWarnings(
        results <- results %>%
          group_by(t1, t2) %>%
          summarise(
            x = first(x),
            y = first(y),
            z = first(z),
            selected_normalx = mean(selected_normalx),
            selected_normaly = mean(selected_normaly),
            selected_normalz = mean(selected_normalz),
            gradient_normalx = mean(gradient_normalx),
            gradient_normaly = mean(gradient_normaly),
            gradient_normalz = mean(gradient_normalz),
            diff_normalx = mean(diff_normalx),
            diff_normaly = mean(diff_normaly),
            diff_normalz = mean(diff_normalz),
            abs_normal_product = mean(abs_normal_product),
            proj_distance_positive = mean(proj_distance_positive, na.rm = TRUE),
            proj_distance_negative = mean(proj_distance_negative, na.rm = TRUE),
            .groups = "drop"
          )
      )
    }
  } else {
    if (!PS_replicate) {
      suppressWarnings(
        results <- results %>%
          group_by(t1, t2) %>%
          summarise(
            x = first(x),
            y = first(y),
            z = first(z),
            gradient_normalx = mean(gradient_normalx),
            gradient_normaly = mean(gradient_normaly),
            gradient_normalz = mean(gradient_normalz),
            abs_normal_product = mean(abs_normal_product),
            proj_distance_positive = mean(proj_distance_positive, na.rm = TRUE),
            proj_distance_negative = mean(proj_distance_negative, na.rm = TRUE),
            .groups = "drop"
          )
      )
    }
  }

  if (remove_outPS_points) {
    results <- results %>% filter(!(t1 %in% c(0, 1) | t2 %in% c(0, 1)))
  }

  return(results)
}

#' Reconstruct boundary points from medial surface and projection distances
#'
#' Reconstruct boundary points by extending medial surface points along
#' chosen normal directions using positive and negative projection distances.
#' Typically used together with \code{Projection_distance()} output.
#'
#' @param distance_df A data.frame (e.g. from \code{Projection_distance()})
#'   containing at least columns \code{x, y, z} for medial surface points,
#'   normal vector components, and projection distances.
#' @param positive_col Character; column name in \code{distance_df} containing
#'   projection distances in the positive normal direction
#'   (default \code{"proj_distance_positive"}).
#' @param negative_col Character; column name in \code{distance_df} containing
#'   projection distances in the negative normal direction
#'   (default \code{"proj_distance_negative"}).
#' @param Round Logical; if \code{TRUE}, reconstructed boundary coordinates
#'   are rounded and unique points are returned (default \code{FALSE}).
#' @param Normal Character; which normal field to use. One of
#'   \code{"gradient"} (intrinsic surface normal),
#'   \code{"difference"} (difference-based normal),
#'   or \code{"selection"} (combined/selected normal). The first element
#'   is used if multiple are supplied.
#'
#' @return A data.frame with columns \code{x, y, z} giving reconstructed
#'   boundary point coordinates. Each medial surface point can contribute
#'   up to two boundary points (positive and/or negative direction),
#'   depending on whether the corresponding projection distances are
#'   non-\code{NA}.
#'
#' @seealso \code{\link{Projection_distance}}
#' @export
Reconstruct_boundary <- function(distance_df,
                                 positive_col = "proj_distance_positive",
                                 negative_col = "proj_distance_negative",
                                 Round = FALSE,
                                 Normal = c("gradient", "difference", "selection")) {
  # normalize choice
  Normal <- Normal[1]

  distance_df <- as.data.frame(distance_df)

  if (Normal == "selection") {
    normal_vectors <- as.matrix(distance_df[, c("selected_normalx",
                                                "selected_normaly",
                                                "selected_normalz")])
  } else if (Normal == "gradient") {
    normal_vectors <- as.matrix(distance_df[, c("gradient_normalx",
                                                "gradient_normaly",
                                                "gradient_normalz")])
  } else if (Normal == "difference") {
    normal_vectors <- as.matrix(distance_df[, c("diff_normalx",
                                                "diff_normaly",
                                                "diff_normalz")])
  } else {
    stop("Normal must be one of 'gradient', 'difference', or 'selection'.")
  }

  points <- as.matrix(distance_df[, c("x", "y", "z")])

  # Helper: reconstruct boundary points for one medial point
  calculate_boundary_points <- function(i) {
    point <- points[i, ]
    normal_vector <- normal_vectors[i, ]

    boundary_points_list <- list()

    # Positive direction
    pos_d <- as.matrix(distance_df[, positive_col])[i]
    if (!is.na(pos_d)) {
      boundary_positive <- point + normal_vector * pos_d
      boundary_points_list[[length(boundary_points_list) + 1]] <- boundary_positive
    }

    # Negative direction
    neg_d <- as.matrix(distance_df[, negative_col])[i]
    if (!is.na(neg_d)) {
      boundary_negative <- point - normal_vector * neg_d
      boundary_points_list[[length(boundary_points_list) + 1]] <- boundary_negative
    }

    if (length(boundary_points_list) == 0) {
      return(NULL)
    }
    do.call(rbind, boundary_points_list)
  }

  all_boundary_points <- do.call(
    rbind,
    lapply(seq_len(nrow(distance_df)), calculate_boundary_points)
  )

  if (is.null(all_boundary_points)) {
    return(data.frame(x = numeric(0), y = numeric(0), z = numeric(0)))
  }

  colnames(all_boundary_points) <- c("x", "y", "z")

  if (Round) {
    all_boundary_points <- unique(round(all_boundary_points))
  }

  return(as.data.frame(all_boundary_points))
}

#' Loess interpolation of projection distances on a principal surface
#'
#' For a given subject shape and a fitted principal surface (PS), this function
#' computes projection distances from boundary points to the PS in the inserted
#' (voxel) space, and then uses bivariate loess to interpolate these distances
#' over the shared portion of the PS that lies inside the subject shape.
#'
#' The result is a dense map of positive and negative projection distances on
#' the PS grid, together with gradient normal vectors, which can be further
#' used for reconstruction or shape comparison.
#'
#' @param PS.medial_surface A list of principal surface fits (typically from
#'   \code{prinSurf()}), where element \code{[[kn]]} contains
#'   \code{PS.grid_nocenter}.
#' @param kn Integer; index of the principal surface in \code{PS.medial_surface}
#'   to use (default \code{7}).
#' @param subject_shape_space A 3D array representing the subject's shape in
#'   inserted space (e.g. binary array where \code{1} indicates shape and
#'   \code{0} background).
#' @param span Numeric span parameter for the \code{loess()} smoother
#'   (default \code{0.08}).
#'
#' @details
#' The workflow is:
#' \enumerate{
#'   \item Identify interior PS grid points that lie inside the subject shape
#'         using an \code{alphashape3d} hull.
#'   \item Compute projection distances from subject boundary points to the PS
#'         using \code{\link{Projection_distance}} in inserted space.
#'   \item Split into confident positive / negative distances and remove
#'         PS-grid boundary points.
#'   \item Use bivariate loess (\code{proj\_distance\_* ~ t1 * t2}) to interpolate
#'         distances onto PS grid points that are inside the shape but not
#'         directly observed from boundary projections.
#'   \item Combine interpolated distances with original projections and attach
#'         gradient normal vectors from \code{\link{Surface.Normal_Vector}}.
#' }
#'
#' @return A data frame with columns:
#' \itemize{
#'   \item \code{t1, t2}: PS parameter coordinates.
#'   \item \code{x, y, z}: PS coordinates in inserted space.
#'   \item \code{gradient_normalx, gradient_normaly, gradient_normalz}:
#'         gradient normal vectors on the PS.
#'   \item \code{proj_distance_positive, proj_distance_negative}:
#'         interpolated (and observed) positive/negative projection distances.
#' }
#'
#' @import dplyr
#' @import alphashape3d
#' @export
Loess_insert_distance <- function(PS.medial_surface,
                                  kn = 7,
                                  subject_shape_space,
                                  span = 0.08){
  require(dplyr)
  require(alphashape3d)

  # find the inside vectors
  shape_points_dt <- data.table::data.table(
    which(subject_shape_space == 1, arr.ind = TRUE)
  )
  colnames(shape_points_dt) <- c("x","y","z")

  ashape.obj <- alphashape3d::ashape3d(
    x = as.matrix(shape_points_dt),
    alpha = 0.95,
    pert = TRUE
  )

  PS_points_dt <- data.table::data.table(
    PS.medial_surface[[kn]]$PS.grid_nocenter
  )
  colnames(PS_points_dt) <- c("x","y","z")

  inside_vec <- alphashape3d::inashape3d(
    as3d   = ashape.obj,
    points = as.matrix(PS_points_dt)
  )

  ##### 2D grid from PS
  grid.x <- seq(0, 1, length.out = sqrt(nrow(PS_points_dt)))
  pred.grid <- expand.grid(grid.x, grid.x)
  names(pred.grid) <- c("t1", "t2")

  PS_df <- cbind(pred.grid, PS_points_dt)  # t1 t2 x y z

  # shared PS included in the subject shape, excluding parameter boundary
  PS_df_include <- PS_df[inside_vec, ] %>%
    dplyr::filter(!(t1 %in% c(0, 1) | t2 %in% c(0, 1)))

  ##### Get projection distances of subject boundary before interpolation
  subject_boundary_coor_df <- Outside_coor(
    space          = subject_shape_space,
    layer          = 1,
    key            = 1,
    background     = 0,
    neigh_threshold= 3,
    full_neigh     = TRUE
  )

  inserted.distance_df <- Projection_distance(
    PS.medial_surface   = PS.medial_surface,
    kn                  = kn,
    boundary_points     = subject_boundary_coor_df,
    original_space      = FALSE,
    PS_replicate        = FALSE,
    remove_outPS_points = TRUE,
    gradient_normal_only= TRUE
  )

  positive_conf_proj <- inserted.distance_df %>%
    dplyr::filter(!is.na(proj_distance_positive))
  negative_conf_proj <- inserted.distance_df %>%
    dplyr::filter(!is.na(proj_distance_negative))

  # PS points inside shape but not already in projection set
  predict_df.positive <- dplyr::anti_join(
    PS_df_include,
    positive_conf_proj[, 1:5],
    by = c("t1","t2","x","y","z")
  )
  predict_df.negative <- dplyr::anti_join(
    PS_df_include,
    negative_conf_proj[, 1:5],
    by = c("t1","t2","x","y","z")
  )

  ##### loess insertion
  loess_model_positive <- stats::loess(
    proj_distance_positive ~ t1 * t2,
    data = positive_conf_proj,
    span = span
  )
  predict_df.positive$proj_distance_positive <- predict(
    loess_model_positive,
    newdata = predict_df.positive
  )

  loess_model_negative <- stats::loess(
    proj_distance_negative ~ t1 * t2,
    data = negative_conf_proj,
    span = span
  )
  predict_df.negative$proj_distance_negative <- predict(
    loess_model_negative,
    newdata = predict_df.negative
  )

  # remove negative distances
  predict_df.positive <- predict_df.positive %>%
    dplyr::filter(proj_distance_positive > 0)
  predict_df.negative <- predict_df.negative %>%
    dplyr::filter(proj_distance_negative > 0)

  ### Add gradient normal vectors to PS_df
  PS.normal_vectors <- Surface.Normal_Vector(
    PS.medial_surface[[kn]]$PS.grid_nocenter,
    add_zero  = TRUE,
    output_df = TRUE
  )
  PS.normal_vectors.df <- cbind(PS_df, PS.normal_vectors)

  # merge positive / negative interpolated distances and attach normals
  predict_df.both <- dplyr::full_join(
    predict_df.positive,
    predict_df.negative,
    by = c("t1","t2","x","y","z")
  )
  predict_df.both <- dplyr::left_join(
    predict_df.both,
    PS.normal_vectors.df,
    by = c("t1","t2","x","y","z")
  )

  # combine interpolated with original (drop column 9 from inserted.distance_df)
  interpolated.proj <- rbind(
    predict_df.both,
    inserted.distance_df[, -9]
  ) %>%
    dplyr::group_by(t1, t2) %>%
    dplyr::summarise(
      x = dplyr::first(x),
      y = dplyr::first(y),
      z = dplyr::first(z),
      gradient_normalx = mean(gradient_normalx),
      gradient_normaly = mean(gradient_normaly),
      gradient_normalz = mean(gradient_normalz),
      proj_distance_positive = mean(proj_distance_positive, na.rm = TRUE),
      proj_distance_negative = mean(proj_distance_negative, na.rm = TRUE),
      .groups = "drop"
    )

  return(interpolated.proj)
}

#' Project SUVR values onto a principal surface
#'
#' For a given subject's SUVR volume and corresponding shape mask, this function
#' projects voxelwise SUVR values onto a fitted principal surface (PS)
#' and optionally performs local Gaussian smoothing on the manifold.
#'
#' The computation is done in the original voxel space by rescaling the PS
#' coordinates using \code{stepwise}.
#'
#' @param PS.medial_surface A list of principal surface fits (typically from
#'   \code{prinSurf()}), where element \code{[[kn]]} contains
#'   \code{PS.grid_nocenter}.
#' @param kn Integer; index specifying which principal surface in
#'   \code{PS.medial_surface} to use (e.g., \code{7} for right, \code{4} for left).
#' @param subject_SUVR_space A 3D numeric array (e.g., from NIfTI data,
#'   such as \code{91 x 109 x 91}) containing SUVR values.
#' @param subject_shape_space A 3D array of the same dimension as
#'   \code{subject_SUVR_space}, typically a binary mask where \code{1}
#'   indicates voxels belonging to the structure of interest.
#' @param remove_outPS_points Logical; if \code{TRUE} (default), PS grid
#'   boundary points (with zero normal from \code{Surface.Normal_Vector()})
#'   are removed from the projection.
#' @param PS_replicate Logical; if \code{FALSE} (default), multiple shape
#'   voxels projecting to the same PS grid point are aggregated (averaged).
#'   If \code{TRUE}, all replicated projections are kept.
#' @param stepwise Numeric; step size relating inserted PS space to the
#'   original voxel space (default \code{1/3}).
#' @param original_space Logical; if \code{TRUE} (default), PS grid \code{PS.grid_nocenter}—is rescaled by \code{stepwise} so that distances
#'   and coordinates are in the original voxel space.
#' @param local_average Logical; if \code{TRUE} (default), apply Gaussian
#'   kernel smoothing of SUVR values on the \code{(t1,t2)} parameter space
#'   of the PS.
#' @param bandwidth Numeric; bandwidth parameter for the Gaussian kernel
#'   on the \code{(t1,t2)} manifold (default \code{0.03}).
#'
#' @return A data.frame with at least the following columns:
#' \itemize{
#'   \item \code{t1, t2}: 2D parameter coordinates on the PS grid.
#'   \item \code{x, y, z}: PS grid coordinates in original voxel space.
#'   \item \code{proj_SUVR}: projected SUVR values (averaged if
#'         \code{PS_replicate = FALSE}).
#' }
#' If \code{local_average = TRUE}, an additional column is included:
#' \itemize{
#'   \item \code{smoothed_suvr}: locally smoothed SUVR values on the PS
#'         using a Gaussian kernel with the specified \code{bandwidth}.
#' }
#'
#' @import dplyr
#' @export
Projection_SUVR <- function(PS.medial_surface, kn = 7,
                            subject_SUVR_space,
                            subject_shape_space,
                            remove_outPS_points = TRUE,
                            PS_replicate = FALSE,
                            stepwise = 1/3,
                            original_space = TRUE,
                            local_average = TRUE,
                            bandwidth = 0.03){

  require(dplyr)

  # Extract subject shape voxels
  subject_shape_dt <- which(subject_shape_space == 1, arr.ind = TRUE)
  colnames(subject_shape_dt) <- c("x", "y", "z")

  # Extract PS grid points and rescale to original space if requested
  PS_points_dt <- as.data.frame(PS.medial_surface[[kn]]$PS.grid_nocenter)
  if (original_space) {
    PS_points_dt <- PS_points_dt * stepwise
  }
  colnames(PS_points_dt) <- c("x", "y", "z")

  # PS parameter grid
  nGrid <- sqrt(nrow(PS_points_dt))
  grid.x <- seq(0, 1, length.out = nGrid)
  pred.grid <- expand.grid(grid.x, grid.x)
  names(pred.grid) <- c("t1", "t2")

  # For each shape voxel, find nearest PS grid point
  nearest_indices <- apply(subject_shape_dt, 1, function(point) {
    which.min(colSums((t(PS_points_dt) - point)^2))
  })

  if (remove_outPS_points) {
    # Intrinsic normal vectors on PS; boundary PS grid points have zero normals
    PS.normal_vector <- Surface.Normal_Vector(
      PS_points_dt,
      add_zero  = TRUE,
      output_df = TRUE
    )
    matched_normals <- PS.normal_vector[nearest_indices, ]
    outPS_points <- rowSums(matched_normals) == 0

    nearest_indices <- nearest_indices[!outPS_points]
    proj_SUVR <- subject_SUVR_space[as.matrix(subject_shape_dt[!outPS_points, ])]
  } else {
    proj_SUVR <- subject_SUVR_space[as.matrix(subject_shape_dt)]
  }

  # Match PS grid coordinates and parameters to each projected SUVR value
  matched_PS_points      <- PS_points_dt[nearest_indices, ]
  matched_PS_points.grid <- pred.grid[nearest_indices, ]

  results <- data.frame(
    t1        = matched_PS_points.grid$t1,
    t2        = matched_PS_points.grid$t2,
    x         = matched_PS_points$x,
    y         = matched_PS_points$y,
    z         = matched_PS_points$z,
    proj_SUVR = proj_SUVR
  )

  # Optional Gaussian kernel smoothing on manifold (t1, t2)
  if (local_average) {
    gaussian_kernel <- function(distance, h) {
      weight <- exp(-0.5 * (distance / h)^2)
      # truncate far-away points for efficiency / locality
      weight[distance > h * 2] <- 0
      return(weight)
    }

    smoothed_suvr <- sapply(seq_len(nrow(results)), function(i) {
      distances <- sqrt(
        (results$t1 - results$t1[i])^2 +
          (results$t2 - results$t2[i])^2
      )
      weights <- gaussian_kernel(distances, bandwidth)
      sum(weights * results$proj_SUVR) / sum(weights)
    })

    results$smoothed_suvr <- smoothed_suvr
  }

  # Aggregate multiple shape voxels mapping to the same PS grid point
  if (!PS_replicate) {
    if (local_average) {
      suppressWarnings(
        results <- results %>%
          group_by(t1, t2) %>%
          summarise(
            x = first(x),
            y = first(y),
            z = first(z),
            proj_SUVR    = mean(proj_SUVR,    na.rm = TRUE),
            smoothed_suvr = mean(smoothed_suvr, na.rm = TRUE),
            .groups = "drop"
          )
      )
    } else {
      suppressWarnings(
        results <- results %>%
          group_by(t1, t2) %>%
          summarise(
            x = first(x),
            y = first(y),
            z = first(z),
            proj_SUVR = mean(proj_SUVR, na.rm = TRUE),
            .groups = "drop"
          )
      )
    }
  }

  return(results)
}


#' Loess interpolation of SUVR on a principal surface
#'
#' This function projects voxelwise SUVR values onto a fitted principal
#' surface (PS) via \code{\link{Projection_SUVR}}, then fills in PS grid
#' locations that lie inside the subject shape but have no direct SUVR
#' projection by bivariate loess interpolation in the \code{(t1, t2)}
#' parameter space.
#'
#' The method operates in the original voxel space (after rescaling
#' \code{PS.grid_nocenter} by \code{stepwise}) and does not depend on
#' any additional information from an inserted grid.
#'
#' @param PS.medial_surface A list of principal surface fits (e.g. from
#'   \code{prinSurf()}), where element \code{[[kn]]} contains
#'   \code{PS.grid_nocenter}.
#' @param kn Integer index specifying which PS in \code{PS.medial_surface}
#'   to use (default \code{7}).
#' @param subject_shape_space A 3D array representing the subject's shape
#'   in original voxel space (typically a binary mask).
#' @param subject_SUVR_space A 3D numeric array of SUVR values, of the
#'   same dimension as \code{subject_shape_space}.
#' @param bandwidth Numeric; bandwidth parameter passed to
#'   \code{\link{Projection_SUVR}} for optional Gaussian smoothing on the
#'   manifold (default \code{0.03}).
#' @param span Numeric; span argument for the bivariate \code{loess()}
#'   interpolation of \code{proj_SUVR} and \code{smoothed_suvr} on
#'   \code{(t1, t2)} (default \code{0.1}).
#' @param stepwise Numeric step size used to map \code{PS.grid_nocenter}
#'   from inserted space to original voxel space (default \code{1/3}).
#'
#' @details
#' The workflow is:
#' \enumerate{
#'   \item Call \code{\link{Projection_SUVR}} to obtain SUVR values projected
#'         onto PS grid points (with optional local Gaussian smoothing).
#'   \item Identify PS grid points that are inside the subject shape via
#'         \code{alphashape3d}, and remove parameter boundary points
#'         (\code{t1, t2 \%in\% \{0,1\}}).
#'   \item For PS points inside the shape but missing SUVR projections,
#'         use \code{loess(proj\_SUVR ~ t1 * t2)} and
#'         \code{loess(smoothed\_suvr ~ t1 * t2)} to interpolate values.
#'   \item Combine original projected SUVR and interpolated values to
#'         obtain a dense SUVR field on the PS.
#' }
#'
#' @return A data.frame with columns:
#' \itemize{
#'   \item \code{t1, t2}: PS parameter coordinates.
#'   \item \code{x, y, z}: PS coordinates in original voxel space.
#'   \item \code{proj_SUVR}: projected or interpolated SUVR values.
#'   \item \code{smoothed_suvr}: smoothed SUVR values on the manifold
#'         (combining original and interpolated points).
#' }
#'
#' @import dplyr
#' @import alphashape3d
#' @export
Loess_insert_suvr <- function(PS.medial_surface,
                              kn = 7,
                              subject_shape_space,
                              subject_SUVR_space,
                              bandwidth = 0.03,
                              span = 0.1,
                              stepwise = 1/3){
  require(dplyr)
  require(alphashape3d)

  # 1) SUVR projection onto PS in original space
  original_SUVR_proj <- Projection_SUVR(
    PS.medial_surface     = PS.medial_surface,
    kn                    = kn,
    subject_SUVR_space    = subject_SUVR_space,
    subject_shape_space   = subject_shape_space,
    original_space        = TRUE,
    bandwidth             = bandwidth,
    local_average         = TRUE
  )

  # 2) Find interior PS points that lie inside the subject shape
  shape_points_dt <- data.table::data.table(
    which(subject_shape_space == 1, arr.ind = TRUE)
  )
  colnames(shape_points_dt) <- c("x","y","z")

  ashape.obj <- alphashape3d::ashape3d(
    x    = as.matrix(shape_points_dt),
    alpha= 0.95,
    pert = TRUE
  )

  PS_points_dt <- data.table::data.table(
    PS.medial_surface[[kn]]$PS.grid_nocenter
  ) * stepwise  # transform to original space
  colnames(PS_points_dt) <- c("x","y","z")

  inside_vec <- alphashape3d::inashape3d(
    as3d   = ashape.obj,
    points = as.matrix(PS_points_dt)
  )

  # 2D parameter grid of PS
  grid.x <- seq(0, 1, length.out = sqrt(nrow(PS_points_dt)))
  pred.grid <- expand.grid(grid.x, grid.x)
  names(pred.grid) <- c("t1", "t2")

  PS_df <- cbind(pred.grid, PS_points_dt)  # t1, t2, x, y, z

  # PS interior points inside subject shape, excluding t1/t2 boundary
  PS_df_include <- PS_df[inside_vec, ] %>%
    dplyr::filter(!(t1 %in% c(0, 1) | t2 %in% c(0, 1)))

  # PS points inside shape but without SUVR projection yet
  predict_df.suvr <- dplyr::anti_join(
    PS_df_include,
    original_SUVR_proj[, 1:5],
    by = c("t1","t2","x","y","z")
  )

  # 3) Loess interpolation of proj_SUVR and smoothed_suvr over (t1, t2)
  loess_model_proj_suvr <- stats::loess(
    proj_SUVR ~ t1 * t2,
    data = original_SUVR_proj,
    span = span
  )
  predict_df.suvr$proj_SUVR <- predict(
    loess_model_proj_suvr,
    newdata = predict_df.suvr
  )

  loess_model_smooth_suvr <- stats::loess(
    smoothed_suvr ~ t1 * t2,
    data = original_SUVR_proj,
    span = span
  )
  predict_df.suvr$smoothed_suvr <- predict(
    loess_model_smooth_suvr,
    newdata = predict_df.suvr
  )

  # 4) Combine original projected SUVR with interpolated values
  interpolated_suvr_df <- rbind(original_SUVR_proj, predict_df.suvr) %>%
    unique()

  return(interpolated_suvr_df)
}

## File 4
#' Process PET data for a single subject and project values onto a principal surface
#'
#' This function takes a subject's SUVR volume, shape mask, and principal surface
#' and computes (1) distance projection and (2) SUVR projection onto the same PS grid.
#'
#' @param PS.medial_surface A data frame containing principal surface (PS) coordinates.
#' @param kn Integer. The index indicating which medial surface is used.
#' @param subject_shape_space 3D array. Binary mask of subject-specific shape.
#' @param subject_SUVR_space 3D array of PET SUVR.
#' @param stepwise Numeric. Resolution factor for distance interpolation (default = 1/3).
#' @param distance_span Loess span for distance interpolation (default = 0.08).
#' @param suvr_span Loess span for SUVR interpolation (default = 0.10).
#'
#' @return A data frame containing PS coordinates, interpolated SUVR,
#'         positive/negative distance fields, and normal vectors.
#'         Columns typically include:
#'         \code{t1, t2, x, y, z, suvr, proj_distance_positive, proj_distance_negative}
#' @export
Process_subject_PET <- function(
    PS.medial_surface,
    kn,
    subject_shape_space,
    subject_SUVR_space,
    stepwise = 1/3,
    distance_span = 0.08,
    suvr_span = 0.10
){

  # 1. Distance projection → insertion space
  Inserted_dt <- Insert_points_dt(
    shape_space = subject_shape_space,
    stepwise = stepwise,
    alpha = 0.95
  )

  Inserted_dt_resize <- Inserted_dt / stepwise
  dim_new <- dim(subject_shape_space) / stepwise

  space_resize <- array(0, dim = dim_new)
  space_resize[as.matrix(Inserted_dt_resize)] <- 1

  # 2. Loess interpolation of distance on PS
  interpolated_distance <- Loess_insert_distance(
    PS.medial_surface,
    kn,
    subject_shape_space = space_resize,
    span = distance_span
  )

  dist_part <- interpolated_distance[, c("t1", "t2",
                                         "proj_distance_positive",
                                         "proj_distance_negative")]

  # Scale back distance values
  dist_part$proj_distance_positive  <- dist_part$proj_distance_positive * stepwise
  dist_part$proj_distance_negative  <- dist_part$proj_distance_negative * stepwise

  # 3. SUVR interpolation on PS
  interpolated_suvr <- Loess_insert_suvr(
    PS.medial_surface,
    kn,
    subject_SUVR_space = subject_SUVR_space,
    subject_shape_space = subject_shape_space,
    span = suvr_span
  )

  # 4. Merge SUVR + distance interpolation
  final_df <- dplyr::left_join(
    interpolated_suvr,
    dist_part,
    by = c("t1", "t2")
  )

  return(final_df)
}

#' Collect processed PET projection results from multiple subjects
#'
#' This function takes a list of file paths pointing to subject-level
#' PS projection results (typically saved by \code{Process_subject_PET})
#' and combines them into a single long-format data frame.
#'
#' @param file_paths A character vector of .Rds/.Rda file paths.
#' @param id_vector Optional vector of subject IDs to attach.
#'
#' @return A combined data frame containing projection results for all subjects.
#' @export
Collect_subject_results <- function(file_paths, id_vector = NULL){

  loaded_list <- vector("list", length(file_paths))

  for(i in seq_along(file_paths)){
    if(file.exists(file_paths[i])){
      loaded_list[[i]] <- readRDS(file_paths[i])
    } else {
      warning(paste("File missing:", file_paths[i]))
      loaded_list[[i]] <- NULL
    }
  }

  # Bind together
  combined <- dplyr::bind_rows(loaded_list, .id = "subject_index")

  # Attach IDs if provided
  if(!is.null(id_vector)){
    combined$subject_id <- id_vector[as.numeric(combined$subject_index)]
  }

  return(combined)
}

#' Determine which PS points fall inside the subject shape
#'
#' This function computes a logical mask indicating whether each
#' principal surface (PS) location lies inside the 3D subject-specific shape.
#'
#' @param PS.coords A data frame containing PS x,y,z coordinates.
#' @param shape_space A 3D array representing the subject's binary mask.
#' @param alpha Numeric. Shape-convexity tuning parameter for ashpape3d (default 0.95).
#'
#' @return A logical vector, TRUE for PS points inside the shape.
#' @export
Get_PS_inside_mask <- function(
    PS.coords,
    shape_space,
    alpha = 0.95
){
  require(alphashape3d)

  # Extract voxel coordinates of shape surface
  xyz <- which(shape_space == 1, arr.ind = TRUE)

  # Build alpha shape
  ashape.obj <- ashape3d::ashape3d(xyz, alpha = alpha)

  # Check inside/outside
  inside_vec <- alphashape3d::inashape3d(
    ashape = ashape.obj,
    point = PS.coords[, c("x","y","z")]
  )

  return(inside_vec)
}

## File5
#' Prepare Point-wise Regression Data from Hippocampal Surface Features
#'
#' This function extracts subject-level principal-surface features
#' (SUVR, distances, coverage, and geometry) from the output of
#' \code{Collect_points_values.R} or an equivalent subject-level
#' feature list, and organizes them into a convenient structure for
#' point-wise regression analyses.
#'
#' The output is a list where:
#' \itemize{
#'   \item \code{final_data$Covariates}: subject-level covariates.
#'   \item \code{final_data$Point_k}: data frame for PS point \code{k} with columns:
#'         \code{PTID}, \code{smoothed_suvr}, \code{positive_distance},
#'         \code{negative_distance}, \code{coverage}.
#' }
#'
#' Each point-specific data frame includes an attribute \code{"geometry"}
#' that stores spatial coordinates (\code{x,y,z}), surface parameters
#' (\code{t1,t2}), local normal vectors, and coverage count.
#'
#' @param DF_values A data frame output from \code{Collect_subject_results()} or
#'        loaded \code{*_tau12m_values.Rda}. Must contain a column
#'        \code{loaded_data}, where each entry is a data frame containing
#'        PS-level features for a subject.
#'
#' @param Covariates_vec A character vector of covariate names to keep.
#'        Default: \code{c("PTID","Sex","Age","DIAGNOSIS","ml_subtype","ml_stage")}.
#'
#' @param point_vec Optional integer vector specifying which PS points to extract.
#'        If NULL, all PS points from the first subject are used.
#'
#' @return A list where:
#'   \itemize{
#'     \item \code{[[1]]}: subject-level covariates.
#'     \item \code{[[k+1]]}: per-point regression data for point \code{k}.
#'   }
#'
#' @export
#'
#' @examples
#' \dontrun{
#'   df <- load("Righthippocampus_tau12m_values.Rda")
#'   regdat <- Prepare_regression_data(df)
#'   regdat$Point_10   # regression data for point 10
#'   attr(regdat$Point_10, "geometry")  # geometry metadata
#' }
Prepare_regression_data <- function(
    DF_values,
    Covariates_vec = c("PTID", "Sex", "Age", "DIAGNOSIS", "ml_subtype", "ml_stage"),
    point_vec = NULL
){
  # -----------------------------
  # Input checks
  # -----------------------------
  if(!("loaded_data" %in% names(DF_values))){
    stop("DF_values must contain a column named 'loaded_data' created by Collect_subject_results().")
  }

  if(!is.list(DF_values$loaded_data)){
    stop("'loaded_data' must be a list column where each element is a PS feature data frame.")
  }

  # Determine point indices
  if (is.null(point_vec)) {
    point_vec <- seq_len(nrow(DF_values$loaded_data[[1]]))
  }

  # -----------------------------
  # Prepare output list
  # -----------------------------
  final_data <- list()

  # 1) Store covariates
  final_data[[1]] <- DF_values[, Covariates_vec, drop = FALSE]
  names(final_data)[1] <- "Covariates"

  # -----------------------------
  # Loop through PS points
  # -----------------------------
  point_id <- 1

  for (i in point_vec) {

    point_data <- data.frame(
      PTID = DF_values[[Covariates_vec[1]]],
      smoothed_suvr = sapply(DF_values$loaded_data,
                             function(df) if (is.list(df)) df$smoothed_suvr[i] else NA),
      positive_distance = sapply(DF_values$loaded_data,
                                 function(df) if (is.list(df)) df$proj_distance_positive[i] else NA),
      negative_distance = sapply(DF_values$loaded_data,
                                 function(df) if (is.list(df)) df$proj_distance_negative[i] else NA),
      coverage = sapply(DF_values$loaded_data,
                        function(df) if (is.list(df)) df$retain[i] else FALSE)
    )

    # -----------------------------
    # Build geometry attribute
    # -----------------------------
    geometry_info <- list(
      t1 = DF_values$loaded_data[[1]]$t1[i],
      t2 = DF_values$loaded_data[[1]]$t2[i],
      x  = DF_values$loaded_data[[1]]$x[i],
      y  = DF_values$loaded_data[[1]]$y[i],
      z  = DF_values$loaded_data[[1]]$z[i],
      gradient_normalx = DF_values$loaded_data[[1]]$gradient_normalx[i],
      gradient_normaly = DF_values$loaded_data[[1]]$gradient_normaly[i],
      gradient_normalz = DF_values$loaded_data[[1]]$gradient_normalz[i],
      coverage_num = sum(point_data$coverage, na.rm = TRUE)
    )

    attr(point_data, "geometry") <- geometry_info

    # Save into output structure
    final_data[[point_id + 1]] <- point_data
    names(final_data)[point_id + 1] <- paste0("Point_", point_id)

    point_id <- point_id + 1
  }

  return(final_data)
}

#' Merge Left and Right Hippocampus Regression Data Lists
#'
#' This function merges the processed left and right hippocampal point-wise
#' regression lists (produced by \code{Prepare_regression_data}), and renames
#' their elements to clearly indicate the hemisphere of origin.
#'
#' The function assumes the following structure for each input list:
#' \itemize{
#'   \item \code{$Covariates} -- a data frame with subject-level covariates.
#'   \item \code{$Point_k} -- point-wise regression data frames.
#' }
#'
#' The merged output contains:
#' \itemize{
#'   \item \code{$Covariates} (kept from the left list)
#'   \item \code{$left_point_1, left_point_2, ..., left_point_K}
#'   \item \code{$right_point_1, right_point_2, ..., right_point_M}
#' }
#'
#' Geometry attributes attached to each point data frame are preserved.
#'
#' @param left_list A list created by \code{Prepare_regression_data} for the left hippocampus.
#' @param right_list A list created by \code{Prepare_regression_data} for the right hippocampus.
#'
#' @return A merged list containing covariates and renamed point-level datasets.
#' @export
#'
#' @examples
#' \dontrun{
#'   left  <- Prepare_regression_data(left_values)
#'   right <- Prepare_regression_data(right_values)
#'   merged <- merge_and_rename_lists(left, right)
#'
#'   names(merged)[1:10]
#'   # "Covariates" "left_point_1" "left_point_2" ... "right_point_1"
#' }
merge_and_rename_lists <- function(left_list, right_list) {

  # -------------------------------
  # Input checks
  # -------------------------------
  if (!is.list(left_list) || !is.list(right_list)) {
    stop("Both 'left_list' and 'right_list' must be lists produced by Prepare_regression_data().")
  }

  if (!"Covariates" %in% names(left_list)) {
    stop("'left_list' must contain an element named 'Covariates'.")
  }
  if (!"Covariates" %in% names(right_list)) {
    stop("'right_list' must contain an element named 'Covariates'.")
  }

  # -------------------------------
  # Initialize output
  # -------------------------------
  combined_list <- list()

  # Keep covariates (assuming identical)
  combined_list$Covariates <- left_list$Covariates

  # -------------------------------
  # Process left points
  # -------------------------------
  left_points <- grep("^Point_", names(left_list), value = TRUE)

  for (i in seq_along(left_points)) {
    new_name <- paste0("left_point_", i)
    combined_list[[new_name]] <- left_list[[left_points[i]]]
  }

  # -------------------------------
  # Process right points
  # -------------------------------
  right_points <- grep("^Point_", names(right_list), value = TRUE)

  for (i in seq_along(right_points)) {
    new_name <- paste0("right_point_", i)
    combined_list[[new_name]] <- right_list[[right_points[i]]]
  }

  # -------------------------------
  # Return
  # -------------------------------
  return(combined_list)
}

#' Fit Coverage Logistic Regression or Mixed-Effects Logistic Regression
#'
#' This function fits a point-wise coverage regression model using covariates
#' and point-level hippocampal surface data (output of \code{Prepare_regression_data}).
#'
#' The response variable is a logical/binary coverage indicator.
#'
#' Users can choose:
#' \itemize{
#'   \item standard logistic regression (\code{glm})
#'   \item mixed-effects logistic regression with random intercepts for subjects (\code{lme4::glmer})
#' }
#'
#' The function also supports:
#' \itemize{
#'   \item automatic formula generation from a predictor vector
#'   \item optional interaction terms (e.g., \code{Age * ml_stage})
#'   \item fully custom formula input via \code{formula_str}
#' }
#'
#' @param covariates_df A data frame containing subject-level covariates.
#'        Must include \code{PTID} if \code{mixed_effect = TRUE}.
#'
#' @param point_data A point-wise feature data frame for one principal-surface point.
#'        First column must be \code{PTID}.
#'
#' @param predictors A character vector of predictor terms used to build the formula.
#'
#' @param interaction Logical. Whether to include interaction terms between
#'        \code{predictors} and \code{interaction_factor}.
#'
#' @param interaction_factor Character. Variable name to interact with predictors
#'        when \code{interaction = TRUE}.
#'
#' @param formula_str Optional. A full model formula string. If provided, it
#'        overrides \code{predictors} and \code{interaction}.
#'
#' @param mixed_effect Logical. Whether to include a random intercept by subject
#'        using \code{lme4::glmer}.
#'
#' @return A fitted \code{glm} or \code{glmer} model object.
#' @export
#'
#' @examples
#' \dontrun{
#'   m <- run_coverage_model(
#'         covariates_df = regdat$Covariates,
#'         point_data = regdat$Point_10,
#'         predictors = c("Age", "Sex", "ml_subtype"),
#'         mixed_effect = FALSE
#'       )
#'   summary(m)
#' }
run_coverage_model <- function(
    covariates_df,
    point_data,
    predictors = c("Age", "Sex", "DIAGNOSIS", "poly(ml_stage, 2)"),
    interaction = FALSE,
    interaction_factor = "ml_subtype",
    formula_str = NULL,
    mixed_effect = FALSE
){

  # -----------------------------------------------------------
  # Input validation
  # -----------------------------------------------------------
  if (!is.data.frame(covariates_df)) {
    stop("'covariates_df' must be a data frame.")
  }
  if (!is.data.frame(point_data)) {
    stop("'point_data' must be a data frame from Prepare_regression_data().")
  }
  if (!("PTID" %in% names(point_data))) {
    stop("`point_data` must have PTID as its first column.")
  }
  if (mixed_effect && !("PTID" %in% names(covariates_df))) {
    stop("`covariates_df` must contain PTID when mixed_effect = TRUE.")
  }

  # -----------------------------------------------------------
  # Merge covariates with point-wise data
  # Drop PTID from point_data (first column)
  # -----------------------------------------------------------
  merged_df <- cbind(covariates_df, point_data[, -1, drop = FALSE])

  # -----------------------------------------------------------
  # Step 1: Auto-generate formula if not supplied
  # -----------------------------------------------------------
  if (is.null(formula_str)) {

    if (interaction) {
      # predictors × interaction_factor
      interaction_terms <- paste0(predictors, " * ", interaction_factor)
      model_rhs <- paste(interaction_terms, collapse = " + ")

    } else {
      # simple additive model
      model_rhs <- paste(predictors, collapse = " + ")
    }

    formula_str <- paste("coverage ~", model_rhs)
  }

  # -----------------------------------------------------------
  # Step 2: Mixed-effects vs standard logistic regression
  # -----------------------------------------------------------
  if (mixed_effect) {
    if (!requireNamespace("lme4", quietly = TRUE)) {
      stop("Package 'lme4' is required for mixed-effect models.")
    }
    # add random intercept term
    formula_str <- paste(formula_str, "+ (1 | PTID)")
    model <- lme4::glmer(
      as.formula(formula_str),
      data = merged_df,
      family = binomial
    )

  } else {
    # glm logistic regression
    model <- glm(
      as.formula(formula_str),
      data = merged_df,
      family = binomial
    )
  }

  return(model)
}

#' Fit a Linear Model for Pointwise SUVR or Distance
#'
#' This function fits a linear regression model for continuous pointwise outcomes
#' such as smoothed SUVR or projected distance.
#'
#' @param covariates_df Subject-level covariates.
#' @param point_data A point-level list entry from Prepare_regression_data().
#' @param outcome Character. Outcome column name such as "smoothed_suvr".
#' @param predictors Character vector of predictors.
#'
#' @return A fitted lm model.
#' @export
run_outcome_model <- function(
    covariates_df,
    point_data,
    outcome = "smoothed_suvr",
    predictors = c("Age", "Sex", "DIAGNOSIS", "ml_subtype", "poly(ml_stage, 2)")
) {

  point_data <- cbind(covariates_df, point_data[, -1])

  formula_str <- paste(outcome, "~", paste(predictors, collapse = " + "))
  model <- stats::lm(as.formula(formula_str), data = point_data)

  return(model)
}


#' Extract Coefficients and Geometry Information from Point-wise Regression Models
#'
#' This function extracts model coefficients, p-values, geometric attributes,
#' and optionally VIF values for each point-wise regression model (GLM or LM),
#' and merges them into a single data frame for visualization or statistical testing.
#'
#' @param GLMs A named list of fitted \code{glm} models (typically coverage models).
#' @param LMs A named list of fitted \code{lm} models (e.g., for SUVR / distance).
#'        Exactly one of \code{GLMs} or \code{LMs} must be non-null.
#'
#' @param subtype_points A list produced by \code{Prepare_regression_data()},
#'        where each element contains point-wise data and geometry attributes.
#'
#' @param p_adjust Logical. Whether to apply Benjamini-Hochberg correction
#'        to all extracted p-values. Default = TRUE.
#'
#' @param VIF Logical. Whether to compute VIF for each model (requires \code{car} package).
#'
#' @param term Character vector specifying which model terms to extract.
#'        If NULL, extracts all coefficient terms.
#'
#' @return A data frame containing:
#' \itemize{
#'   \item geometric attributes (t1, t2, x, y, z, normals)
#'   \item coefficient estimates for the specified terms
#'   \item (adjusted) p-values for the specified terms
#'   \item optional VIF columns
#'   \item a \code{Point} index matching the model list order
#' }
#'
#' @export
#'
#' @examples
#' \dontrun{
#'   df <- Extract_model_coefficients(GLMs = coverage_models,
#'                                    subtype_points = merged_points)
#'   head(df)
#' }
Extract_model_coefficients <- function(
    GLMs = NULL,
    LMs = NULL,
    subtype_points,
    p_adjust = TRUE,
    VIF = FALSE,
    term = c("Age", "SexM", "DIAGNOSIS.L", "ml_subtype2",
             "poly(ml_stage, 2)1", "poly(ml_stage, 2)2")
){

  # -----------------------------------------------------------
  # Input validation
  # -----------------------------------------------------------
  if (is.null(GLMs) && is.null(LMs)) {
    stop("Either GLMs or LMs must be provided.")
  }
  if (!is.null(GLMs) && !is.list(GLMs)) {
    stop("GLMs must be a list of glm model objects.")
  }
  if (!is.null(LMs) && !is.list(LMs)) {
    stop("LMs must be a list of lm model objects.")
  }
  if (!is.list(subtype_points)) {
    stop("subtype_points must be a list from Prepare_regression_data().")
  }

  # -----------------------------------------------------------
  # Step 1: Extract model summaries
  # -----------------------------------------------------------
  if (!is.null(GLMs)) {
    model_list <- GLMs
    model_results <- lapply(GLMs, function(model) {
      coefs <- summary(model)$coefficients
      data.frame(
        term = rownames(coefs),
        estimate = coefs[, "Estimate"],
        std_error = coefs[, "Std. Error"],
        z_value = coefs[, "z value"],
        p_value = coefs[, "Pr(>|z|)"],
        row.names = NULL
      )
    })
  } else {
    model_list <- LMs
    model_results <- lapply(LMs, function(model) {
      coefs <- summary(model)$coefficients
      data.frame(
        term = rownames(coefs),
        estimate = coefs[, "Estimate"],
        std_error = coefs[, "Std. Error"],
        t_value = coefs[, "t value"],
        p_value = coefs[, "Pr(>|t|)"],
        row.names = NULL
      )
    })
  }

  # If user didn't specify which terms to extract, take all from first model
  if (is.null(term)) {
    term <- model_results[[1]]$term
  }

  # -----------------------------------------------------------
  # Step 2: Combine each point's coefficients + geometry
  # -----------------------------------------------------------
  point_data_coef <- lapply(names(model_results), function(pt_name) {

    i <- pt_name  # list index == point name from Prepare_regression_data()

    # Geometry from subtype_points
    geom <- as.data.frame(attr(subtype_points[[i]], "geometry"))

    # Extract p-values and estimates
    p_vec <- model_results[[i]]$p_value
    names(p_vec) <- model_results[[i]]$term
    p_sub <- p_vec[term]
    names(p_sub) <- paste0(term, ".p")

    est_vec <- model_results[[i]]$estimate
    names(est_vec) <- model_results[[i]]$term
    est_sub <- est_vec[term]
    names(est_sub) <- paste0(term, ".est")

    # Final merged row
    result <- cbind(geom, t(est_sub), t(p_sub))
    result$Point <- i
    return(result)
  })

  # Combine into a full data frame
  final_df <- do.call(rbind, point_data_coef)

  # -----------------------------------------------------------
  # Step 3: Adjust p-values (optional)
  # -----------------------------------------------------------
  if (p_adjust) {
    p_cols <- paste0(term, ".p")
    p_df <- final_df[, p_cols]

    if (is.vector(p_df)) {  # only one term
      final_df[, p_cols] <- p.adjust(p_df, method = "BH")
    } else {
      adj <- as.data.frame(lapply(p_df, function(x) p.adjust(x, method = "BH")))
      colnames(adj) <- p_cols
      final_df[, p_cols] <- adj
    }
  }

  # -----------------------------------------------------------
  # Step 4: Compute VIF (optional)
  # -----------------------------------------------------------
  if (VIF) {
    if (!requireNamespace("car", quietly = TRUE)) {
      stop("Package 'car' is required for VIF computation.")
    }

    vif_list <- lapply(model_list, function(model) {
      vif_vals <- car::vif(model)
      # Support for both named vector or matrix output
      if (is.matrix(vif_vals)) vif_vals <- vif_vals[, 1]
      names(vif_vals) <- paste0("VIF_", names(vif_vals))
      return(t(vif_vals))
    })

    vif_df <- do.call(rbind, vif_list)
    final_df <- cbind(final_df, vif_df)
  }

  # Ensure 'Point' is the first column
  final_df <- final_df[, c("Point", setdiff(colnames(final_df), "Point"))]

  return(final_df)
}

#' Plot 3D Significance Levels on the Principal Surface
#'
#' This function visualizes statistical significance levels (based on p-values)
#' on a 3D hippocampal principal surface using \code{plotly}. It assigns colors
#' according to standard significance thresholds and produces an interactive
#' 3D scatterplot.
#'
#' @param data A data frame that must contain columns \code{x}, \code{y}, \code{z},
#'        and the p-value column specified by \code{p_value_column}.
#'
#' @param p_value_column Character. Name of the column containing p-values to visualize.
#'        Default: \code{"ml_subtype2_adjusted"}.
#'
#' @param title Character. Plot title.
#'
#' @param size Numeric. Marker size. Default = 2.5.
#' @param opacity Numeric (0–1). Marker opacity. Default = 1.
#'
#' @param angle A named list of camera eye positions for \code{plotly}.
#'        Default: \code{list(x = 0, y = 1.7, z = 0.6)}.
#'
#' @return A \code{plotly} 3D scatterplot object.
#' @export
#'
#' @examples
#' \dontrun{
#'   plot_significance_levels(
#'       data = results_df,
#'       p_value_column = "ml_subtype2.p",
#'       title = "Subtype Effect Significance"
#'   )
#' }
plot_significance_levels <- function(
    data,
    p_value_column = "ml_subtype2_adjusted",
    title = NULL,
    size = 2.5,
    opacity = 1,
    angle = list(x = 0, y = 1.7, z = 0.6)
) {

  # -------------------------------------------------------
  # Input validation
  # -------------------------------------------------------
  required_cols <- c("x", "y", "z")

  missing_cols <- setdiff(required_cols, names(data))
  if (length(missing_cols) > 0) {
    stop("Data is missing required columns: ", paste(missing_cols, collapse = ", "))
  }

  if (!(p_value_column %in% names(data))) {
    stop("Column '", p_value_column, "' not found in data.")
  }

  if (!requireNamespace("plotly", quietly = TRUE)) {
    stop("Package 'plotly' is required for this function.")
  }

  # -------------------------------------------------------
  # Extract data
  # -------------------------------------------------------
  x <- data$x
  y <- data$y
  z <- data$z
  p_value <- data[[p_value_column]]

  # -------------------------------------------------------
  # Classification into significance levels
  # -------------------------------------------------------
  significance_level <- cut(
    p_value,
    breaks = c(-Inf, 0.0001, 0.001, 0.01, 0.05, Inf),
    labels = c(
      "**** (p < 0.0001)",
      "*** (p < 0.001)",
      "** (p < 0.01)",
      "* (p < 0.05)",
      "ns (not significant)"
    ),
    right = FALSE
  )

  # Color palette for significance
  colors <- c("darkred", "red", "orange", "yellow", "gray")
  color_map <- setNames(colors, levels(significance_level))

  # -------------------------------------------------------
  # Build plotly figure
  # -------------------------------------------------------
  fig <- plotly::plot_ly(
    x = ~x, y = ~y, z = ~z,
    color = ~significance_level,
    colors = color_map,
    marker = list(size = size, opacity = opacity),
    text = ~paste(
      "Point:", data$Point, "<br>",
      "p-value:", format(p_value, digits = 3), "<br>",
      "Significance:", significance_level
    ),
    type = "scatter3d",
    mode = "markers"
  ) %>%
    plotly::layout(
      title = title,
      scene = list(
        aspectmode = "data",
        xaxis = list(title = "X", autorange = "reversed"),
        yaxis = list(title = "Y"),
        zaxis = list(title = "Z"),
        camera = list(eye = angle)
      ),
      legend = list(title = list(text = "Significance Level"))
    )

  return(fig)
}

#' Plot 3D Effect Estimates on the Principal Surface
#'
#' This function visualizes regression effect size estimates (e.g., subtype effects)
#' on a 3D hippocampal principal surface using \code{plotly}.
#'
#' Colors are mapped symmetrically around zero:
#' \itemize{
#'   \item negative values → blue
#'   \item zero → white
#'   \item positive values → red
#' }
#'
#' @param data A data frame containing at least: \code{x}, \code{y}, \code{z},
#'        and the specified estimate column.
#'
#' @param estimate_column Character. Name of the column containing coefficient
#'        estimates to visualize. Default: \code{"ml_subtype2_estimate"}.
#'
#' @param title Plot title.
#' @param size Numeric. Marker size. Default = 2.5.
#' @param opacity Numeric (0–1). Marker opacity. Default = 1.
#'
#' @param angle A list specifying the camera eye position
#'        (default: \code{list(x = 0, y = 1.7, z = 0.6)}).
#'
#' @return A \code{plotly} 3D scatterplot object.
#' @export
#'
#' @examples
#' \dontrun{
#'   plot_estimate_levels(
#'       data = results_df,
#'       estimate_column = "ml_subtype2.est",
#'       title = "Subtype 2 Effect Estimate"
#'   )
#' }
plot_estimate_levels <- function(
    data,
    estimate_column = "ml_subtype2_estimate",
    title = NULL,
    size = 2.5,
    opacity = 1,
    angle = list(x = 0, y = 1.7, z = 0.6)
) {

  # -------------------------------------------------------
  # Input validation
  # -------------------------------------------------------
  required_cols <- c("x", "y", "z")

  missing_cols <- setdiff(required_cols, names(data))
  if (length(missing_cols) > 0) {
    stop("Data is missing required columns: ",
         paste(missing_cols, collapse = ", "))
  }

  if (!(estimate_column %in% names(data))) {
    stop("Column '", estimate_column, "' not found in data.")
  }

  if (!requireNamespace("plotly", quietly = TRUE)) {
    stop("Package 'plotly' is required for this function.")
  }

  # Extract values
  x <- data$x
  y <- data$y
  z <- data$z
  estimate <- data[[estimate_column]]

  # -------------------------------------------------------
  # Symmetric dynamic color range
  # -------------------------------------------------------
  color_min <- min(estimate, na.rm = TRUE)
  color_max <- max(estimate, na.rm = TRUE)
  abs_max <- max(abs(color_min), abs(color_max))

  # color axis range
  color_range <- c(-abs_max, abs_max)

  # Blue → White → Red
  colorscale <- list(
    list(0,   "blue"),   # negative
    list(0.5, "white"),  # 0
    list(1,   "red")     # positive
  )

  # -------------------------------------------------------
  # Build plotly figure
  # -------------------------------------------------------
  fig <- plotly::plot_ly(
    data = data,
    x = ~x, y = ~y, z = ~z,
    marker = list(size = size, opacity = opacity),
    color = ~estimate,
    colorscale = colorscale,
    zmin = color_range[1],
    zmax = color_range[2],
    text = ~paste(
      "Point:", data$Point, "<br>",
      "Estimate:", format(estimate, digits = 3)
    ),
    type = "scatter3d",
    mode = "markers"
  ) %>%
    plotly::layout(
      title = title,
      scene = list(
        aspectmode = "data",
        xaxis = list(title = "X", autorange = "reversed"),
        yaxis = list(title = "Y"),
        zaxis = list(title = "Z"),
        camera = list(eye = angle)
      ),
      coloraxis = list(
        colorbar = list(
          title = "Estimate",
          tickvals = seq(color_range[1], color_range[2], length.out = 5)
        )
      )
    )

  return(fig)
}

#' Plot Principal Surface Boundary Points with Partition Labels
#'
#' This function visualizes boundary or surface points on a 3D hippocampal
#' principal surface, colored by a partition label.
#'
#' The partition label is typically generated by
#' \code{Partition_shape_with_PS()} from \code{Manifold_Comparison.R}, which
#' classifies PS points based on their normal vector directions.
#'
#' @param shape_coord_df A data frame containing 3D coordinates with columns
#'        \code{x}, \code{y}, \code{z}, and optionally \code{coverage_num}.
#'
#' @param partition_label A vector of labels (one per PS point), used for coloring.
#'
#' @param legend_name Name of the new column storing the partition label in the
#'        data frame. Default: \code{"projection_type"}.
#'
#' @param title Plot title.
#'
#' @param color_range Optional numeric vector giving color scale limits.
#'
#' @param size Marker size (default = 2.5).
#' @param opacity Marker opacity (default = 0.8).
#'
#' @param angle A list defining the camera eye position for plotly 3D view.
#'
#' @return A \code{plotly} 3D scatterplot.
#' @export
#'
#' @examples
#' \dontrun{
#'   Plot_shape_with_partition_label(
#'       shape_coord_df = boundary_df,
#'       partition_label = boundary_df$projection_type,
#'       legend_name = "projection_type",
#'       title = "Partition of Boundary Points"
#'   )
#' }
Plot_shape_with_partition_label <- function(
    shape_coord_df,
    partition_label,
    legend_name = "projection_type",
    title = NULL,
    color_range = NULL,
    size = 2.5,
    opacity = 0.8,
    angle = list(x = 0, y = 1.7, z = 0.8)
) {

  # -------------------------------------------------------
  # Input validation
  # -------------------------------------------------------
  if (!is.data.frame(shape_coord_df)) {
    stop("shape_coord_df must be a data frame.")
  }

  required_cols <- c("x", "y", "z")
  missing_cols <- setdiff(required_cols, names(shape_coord_df))
  if (length(missing_cols) > 0) {
    stop("shape_coord_df is missing required columns: ",
         paste(missing_cols, collapse = ", "))
  }

  if (length(partition_label) != nrow(shape_coord_df)) {
    stop("partition_label must have the same length as shape_coord_df rows.")
  }

  if (!requireNamespace("plotly", quietly = TRUE)) {
    stop("Package 'plotly' is required for this function.")
  }

  # -------------------------------------------------------
  # Add label as new column
  # -------------------------------------------------------
  shape_coord_df[[legend_name]] <- partition_label

  # -------------------------------------------------------
  # Plot with plotly
  # -------------------------------------------------------
  fig <- plotly::plot_ly(
    data = shape_coord_df,
    x = ~x,
    y = ~y,
    z = ~z,
    type = "scatter3d",
    mode = "markers",
    marker = list(size = size, opacity = opacity),
    color = ~get(legend_name),
    text = ~paste(
      "Partition label:", get(legend_name),
      "<br>x:", x, "<br>y:", y, "<br>z:", z
    )
  )

  # Optional color range
  if (!is.null(color_range)) {
    fig <- fig %>% plotly::colorbar(limits = color_range)
  }

  # -------------------------------------------------------
  # Layout
  # -------------------------------------------------------
  fig <- fig %>%
    plotly::layout(
      title = title,
      scene = list(
        aspectmode = "data",
        xaxis = list(title = "X", autorange = "reversed"),
        yaxis = list(title = "Y"),
        zaxis = list(title = "Z"),
        camera = list(eye = angle)
      ),
      legend = list(title = list(text = legend_name))
    )

  return(fig)
}


#' Test Independence Between Coverage Probability and Feature Residuals (One Point)
#'
#' This function performs an independence test between:
#' \itemize{
#'   \item the fitted coverage probability from a logistic regression model, and
#'   \item the residuals from a continuous-outcome regression model
#' }
#'
#' This follows the two-step regression diagnostic idea used in the hippocampal
#' manifold pipeline:
#' \strong{Step 1:} model coverage (binary)
#' \strong{Step 2:} model the feature (e.g., SUVR) conditional on coverage
#'
#' For a single point, the function extracts:
#'  \itemize{
#'    \item logistic fitted probabilities for scans where the point is covered
#'    \item residuals of the feature model
#'  }
#'
#' Then a simple linear regression is fit:
#'
#' \deqn{ residual ~ logistic\_probability }
#'
#' @param coverage_model A fitted logistic model from \code{run_coverage_model()}.
#' @param feature_model A fitted linear model from \code{run_outcome_model()}.
#' @param point_data A point-wise data frame from \code{Prepare_regression_data()}.
#' @param feature Character, name of the continuous feature column (default: \code{"smoothed_suvr"}).
#'
#' @return A fitted \code{lm} object testing independence.
#' @export
#'
#' @examples
#' \dontrun{
#'   fit1 <- run_coverage_model(covariates_df, point_data)
#'   fit2 <- run_outcome_model(covariates_df, point_data)
#'
#'   test <- Regression_Independence_test_onepoint(
#'              coverage_model = fit1,
#'              feature_model  = fit2,
#'              point_data     = point_data
#'          )
#'
#'   summary(test)
#' }
Regression_Independence_test_onepoint <- function(
    coverage_model,
    feature_model,
    point_data,
    feature = "smoothed_suvr"
) {

  # -------------------------------------------------------
  # Input validation
  # -------------------------------------------------------
  if (is.null(coverage_model$fitted.values)) {
    stop("coverage_model must be a fitted glm/glmer model with fitted.values.")
  }

  if (is.null(feature_model$residuals)) {
    stop("feature_model must be a fitted lm model.")
  }

  if (!(feature %in% names(point_data))) {
    stop("feature '", feature, "' not found in point_data.")
  }

  # -------------------------------------------------------
  # Extract fitted probabilities for coverage model
  # -------------------------------------------------------
  fitted_prob <- coverage_model$fitted.values

  # Select only scans where feature is observed (covered points)
  covered_idx <- !is.na(point_data[[feature]])

  fitted_prob_covered <- fitted_prob[covered_idx]

  # Extract feature residuals for those same scans
  feature_resid <- feature_model$residuals  # linear model residuals already match observed rows

  # -------------------------------------------------------
  # Fit independence regression:
  # residuals ~ fitted coverage prob
  # -------------------------------------------------------
  independence_model <- lm(feature_resid ~ fitted_prob_covered)

  return(independence_model)
}

##File6

#' Resize a 3D SUVR Volume by Expanding Coordinates (Without Interpolation)
#'
#' This function rescales a 3D array by expanding voxel coordinates
#' according to a specified \code{stepwise} factor.
#'
#' Unlike interpolation methods, this function:
#' \itemize{
#'   \item only moves voxel locations (x, y, z)
#'   \item keeps the original SUVR values unchanged
#'   \item is used in the principal surface contamination analysis pipeline
#' }
#'
#' @param original_space A 3D numeric array (e.g., SUVR values).
#' @param stepwise Numeric. Scaling factor (default = 1/3).
#'
#' @return A resized 3D array with expanded dimensions.
#' @export
#'
#' @examples
#' \dontrun{
#'   resized <- Resize_Space(suvr_volume, stepwise = 1/3)
#' }
Resize_Space <- function(original_space, stepwise = 1/3) {

  # -----------------------------
  # Input Validation
  # -----------------------------
  if (!is.array(original_space) || length(dim(original_space)) != 3) {
    stop("original_space must be a 3D numeric array.")
  }

  if (!is.numeric(stepwise) || stepwise <= 0) {
    stop("stepwise must be a positive numeric value.")
  }

  # -----------------------------
  # Extract non-zero voxel coordinates
  # -----------------------------
  nonzero_points <- which(original_space != 0, arr.ind = TRUE)
  if (nrow(nonzero_points) == 0) {
    warning("No non-zero voxels found; returning empty resized array.")
    new_dims <- round(dim(original_space) / stepwise)
    return(array(0, dim = new_dims))
  }

  # -----------------------------
  # Scale coordinates
  # -----------------------------
  expanded_points <- nonzero_points / stepwise
  expanded_points <- round(expanded_points)   # ensure valid array indices

  # -----------------------------
  # Create new array
  # -----------------------------
  new_dims <- dim(original_space) / stepwise

  if (any(new_dims %% 1 != 0)) {
    stop("New dimensions are not integers. Please choose a stepwise factor that divides the original dimensions.")
  }

  new_dims <- as.integer(new_dims)
  resized_space <- array(0, dim = new_dims)

  # -----------------------------
  # Assign SUVR values to new coordinates
  # -----------------------------
  idx_orig <- as.matrix(nonzero_points)
  idx_new  <- as.matrix(expanded_points)

  resized_space[idx_new] <- original_space[idx_orig]

  return(resized_space)
}

