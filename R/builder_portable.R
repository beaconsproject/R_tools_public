### builder_portable ###
#
#' Call BenchmarkBuilder v4 from R on Windows or Linux.
#'
#' Experimental. Runs BenchmarkBuilder v4.0.0 or later on Windows and Linux. It will replace [builder()], which only runs
#' the Windows executable of earlier versions, once it is stable.
#'
#' Writes the input tables (seeds, neighbours, catchments) to the output directory, runs the BUILDER step, then the HANDLER
#' step of the BenchmarkBuilder command line, and returns the HANDLER table listing the catchments of each conservation area.
#' The executable is \code{BenchmarkBuilder_cmd.exe} on Windows and \code{BenchmarkBuilder_cmd} on Linux; on Linux it must be
#' executable (\code{chmod +x}).
#'
#' If no output directory is given, a temp folder is used and deleted when the function exits. Give an output directory
#' to keep every BUILDER and HANDLER table (e.g. hydrology metrics, summaries), or to run BUILDER several times in a loop.
#' The main output file is named "*_COLUMN_All_Unique_BAs.csv".
#'
#' Differences with [builder()]:
#' \itemize{
#'   \item{The executable is chosen for the operating system, and \code{builder_local_path} defaults to the
#'   \code{BENCHMARKBUILDER_DIR} environment variable.}
#'   \item{New arguments \code{background_workers}, \code{build_additional_area_targets},
#'   \code{track_additional_area_targets} and \code{additional_area_targets}.}
#'   \item{The isolated column is only required when \code{handle_isolated_catchments = TRUE}.}
#'   \item{The function stops with an error when BUILDER or HANDLER returns a non-zero exit code.}
#'   \item{HANDLER receives the ROW_AREAWATER file as its area water file ([builder()] passed ROW_AREALAND twice).}
#' }
#'
#' @inheritParams builder
#' @param builder_local_path Directory holding the BenchmarkBuilder executable. Defaults to the
#' \code{BENCHMARKBUILDER_DIR} environment variable.
#' @param background_workers Number of workers for multicore processing. 0 lets BenchmarkBuilder use as many as it can;
#' otherwise use a number up to the number of physical CPUs. Use a small number on a shared server.
#' @param area_type "land", "water" or "landwater": which area counts towards the area target.
#' @param build_additional_area_targets Should BUILDER build to the additional area targets?
#' @param track_additional_area_targets Should BUILDER track the additional area targets?
#' @param additional_area_targets Character vector of \code{catchments_sf} columns holding additional area targets. Required when
#' \code{build_additional_area_targets} or \code{track_additional_area_targets} is TRUE.
#' @param isolated Catchments column identifying catchments isolated from the stream network. Only used when
#' \code{handle_isolated_catchments = TRUE}.
#' @param summary_intactness_props If a summary is created, the intactness proportions to summarise, as a numeric vector
#' (e.g. \code{c(0.7, 0.8, 0.9)}) or a string ("0.7,0.8,0.9").
#' @param summary_area_target_props If a summary is created, the area target proportions to summarise, as a numeric
#' vector or a string.
#'
#' @return A tibble with column names representing conservation areas, and rows of catchments making up the conservation areas.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' library(dplyr)
#' nghbrs <- neighbours(builder_catchments_sample)
#' seed <- builder_catchments_sample %>%
#'               filter(intact == 1) %>%
#'               seeds(catchments_sf = ., areatarget_value = 500000000)
#' builder_portable(catchments_sf = builder_catchments_sample, seeds = seed[1:10, ], neighbours = nghbrs,
#'                  builder_local_path = "C:/BenchmarkBuilder_v4.0.0")
#' }
builder_portable <- function(catchments_sf, data_source = c("catchment", "Reserve"), seeds, reserve_name = NULL, neighbours, # input tables
                             out_dir = NULL, # output dir
                             builder_local_path = Sys.getenv("BENCHMARKBUILDER_DIR"),
                             background_workers = 0,
                             catchment_level_intactness = 1, conservation_areas_intactness = 1, area_target_proportion = 1, # main parameters
                             area_type = c("land", "water", "landwater"),
                             build_additional_area_targets = FALSE, track_additional_area_targets = FALSE, additional_area_targets = NULL,
                             construct_conservation_areas = TRUE, area_target_multiplier = 1,
                             handle_isolated_catchments = TRUE, output_upstream = FALSE, output_downstream = FALSE, output_hydrology_metrics = FALSE,
                             area_land = "Area_Land", area_water = "Area_Water",
                             skeluid = "SKELUID", catchnum = "CATCHNUM", subzone = "FDA", zone = "MDA", basin = "BASIN", order1 = "ORDER1",
                             order2 = "ORDER2", order3 = "ORDER3", stream_length = "STRMLEN", intactness = "intact", isolated = "Isolated",
                             unique_identifier = "PB", handler_summary = FALSE, summary_intactness_props = NULL, summary_area_target_props = NULL
){
  old_opts <- options(scipen = 999)
  on.exit(options(old_opts), add = TRUE)

  data_source <- match.arg(data_source)
  area_type <- match.arg(tolower(area_type), c("land", "water", "landwater"))

  # empty placeholder argument: BenchmarkBuilder needs something at every position, even for ignored arguments
  empty_arg <- '""'
  # comma separated list argument (e.g. "0.7,0.8,0.9"); empty placeholder when there are no values
  list_arg <- function(x){
    x <- as.character(x)
    x <- x[nzchar(x) & x != empty_arg]
    if(length(x) == 0) empty_arg else shQuote(paste(x, collapse = ","))
  }

  # executable: BenchmarkBuilder_cmd.exe on Windows, BenchmarkBuilder_cmd on Linux
  on_windows <- .Platform$OS.type == "windows"
  if(is.null(builder_local_path) || !nzchar(builder_local_path)){
    stop("builder_local_path is missing: give the directory holding the BenchmarkBuilder executable, or set BENCHMARKBUILDER_DIR")
  }
  builder_cmd <- file.path(builder_local_path, if(on_windows) "BenchmarkBuilder_cmd.exe" else "BenchmarkBuilder_cmd")
  if(!file.exists(builder_cmd)){
    stop("BenchmarkBuilder executable not found: ", builder_cmd)
  }
  if(!on_windows && file.access(builder_cmd, mode = 1) != 0){
    stop("BenchmarkBuilder executable is not executable, run: chmod +x ", builder_cmd)
  }

  # set up output directory. Default is a temp folder. out_dir can be used if builder output should be saved, e.g. in a looped analysis.
  if(is.null(out_dir)){
    outdir <- file.path(tempdir(), "builder")
    if(!dir.exists(outdir)){
      dir.create(outdir)
    }
    # delete the temp folder however the function exits (success or error)
    on.exit(unlink(outdir, recursive = TRUE), add = TRUE)
  } else{
    outdir <- out_dir
    # check no spaces
    if(grepl(" ", outdir)){
      stop("out_dir cannot have spaces")
    }
    if(!dir.exists(outdir)){
      dir.create(outdir, recursive = TRUE)
    }
  }

  # BenchmarkBuilder names its files by date to the minute, so two runs in the same minute overwrite each other's files:
  # a file is new output of this run if it was modified after the run started.
  run_start <- Sys.time() - 1
  has_new_file <- function(pattern){
    f <- list.files(outdir, pattern = pattern, full.names = TRUE)
    any(file.mtime(f) >= run_start)
  }

  # seeds table
  message("checking seeds table")
  use_additional_targets <- isTRUE(build_additional_area_targets) || isTRUE(track_additional_area_targets)
  if(use_additional_targets && length(additional_area_targets) == 0){
    stop("additional_area_targets must list the catchments_sf columns holding the additional area targets")
  }
  if(data_source == "Reserve"){
    if(is.null(reserve_name)){
      stop("You must provide the column name holding the reserve name")
    }
    if(!reserve_name %in% colnames(seeds)){
      stop("reserve_name must be contained in the reserve seed file provided")
    }
  }
  seed_cols <- c("CATCHNUM", "Areatarget", if(data_source == "Reserve") reserve_name)
  missing_cols <- check_colnames(seeds, seed_cols)
  if (length(missing_cols) > 0) stop("Column(s) missing from seeds: ", paste(missing_cols, collapse = ", "))

  check_seeds_areatargets(seeds)
  check_seeds_in_catchments(seeds, catchments_sf)
  seeds_file <- file.path(outdir, "seeds.csv")
  utils::write.csv(seeds, seeds_file, row.names = FALSE)

  # neighbours table
  message("checking neighbours table")
  missing_cols <- check_colnames(neighbours, c("CATCHNUM", "neighbours", "key"))
  if (length(missing_cols) > 0) stop("Column(s) missing from neighbours: ", paste(missing_cols, collapse = ", "))
  neighbours <- make_all_integer(neighbours)
  neighbours_file <- file.path(outdir, "neighbours.csv")
  utils::write.csv(neighbours, neighbours_file, row.names = FALSE)

  # catchment attributes (the isolated column is only needed when isolated catchments are handled,
  # the additional area target columns only when additional area targets are used)
  catchments_csv <- sf::st_drop_geometry(catchments_sf)
  catch_cols <- c(area_land, area_water, skeluid, catchnum, subzone, zone, basin, order1, order2, order3, stream_length, intactness,
                  if(isTRUE(handle_isolated_catchments)) isolated,
                  if(use_additional_targets) additional_area_targets)
  missing_cols <- check_colnames(catchments_csv, catch_cols)
  if (length(missing_cols) > 0) stop("Column(s) missing from catchments_sf: ", paste(missing_cols, collapse = ", "))
  catchments_csv <- make_all_character(catchments_csv, c(order1, order3, zone, subzone, basin)) # check type
  catchments_csv <- make_all_integer(catchments_csv, c(catchnum, skeluid, if(isTRUE(handle_isolated_catchments)) isolated))
  catchments_csv <- make_all_numeric(catchments_csv, c(order2, area_land, area_water, intactness,
                                                       if(use_additional_targets) additional_area_targets))
  catchments_file <- file.path(outdir, "catchments.csv")
  utils::write.csv(catchments_csv, catchments_file, row.names = FALSE)

  # BUILDER arguments, in the order of the BenchmarkBuilder v4 command line (39 arguments after the executable).
  # Table names are the file names without extension. Paths are quoted so folders with spaces work.
  builder_args <- c(
    "BUILDER",                                             # 0  processor
    background_workers,                                    # 1  background workers
    shQuote(outdir),                                       # 2  output directory
    if(data_source == "Reserve") "RESERVE" else "CATCHMENT", # 3  seed type
    shQuote(seeds_file),                                   # 4  seed file
    "seeds",                                               # 5  seed table name
    "CATCHNUM",                                            # 6  seed catchnum field
    "Areatarget",                                          # 7  seed area target field
    if(data_source == "Reserve") reserve_name else empty_arg, # 8  reserve name field
    toupper(area_type),                                    # 9  land | water | landwater
    logical_to_integer(build_additional_area_targets),     # 10 build to additional area targets
    logical_to_integer(track_additional_area_targets),     # 11 track additional area targets
    logical_to_integer(construct_conservation_areas),      # 12 construct benchmarks
    catchment_level_intactness,                            # 13 intactness threshold
    area_target_multiplier,                                # 14 area target multiplier
    logical_to_integer(handle_isolated_catchments),        # 15 handle isolated catchments
    logical_to_integer(output_upstream),                   # 16 output upstream catchments
    logical_to_integer(output_downstream),                 # 17 output downstream catchments
    logical_to_integer(output_hydrology_metrics),          # 18 output hydrology metrics
    shQuote(catchments_file),                              # 19 polygon attribute file
    "catchments",                                          # 20 polygon attribute table name
    area_land,                                             # 21 area of land field
    area_water,                                            # 22 area of water field
    skeluid,                                               # 23 skeluid field
    catchnum,                                              # 24 catchnum field
    subzone,                                               # 25 subsubcode field
    basin,                                                 # 26 basin field
    order1,                                                # 27 order1 field
    order2,                                                # 28 order2 field
    order3,                                                # 29 order3 field
    stream_length,                                         # 30 length field
    intactness,                                            # 31 intactness field
    zone,                                                  # 32 zone field
    if(isTRUE(handle_isolated_catchments)) isolated else empty_arg, # 33 isolated field
    if(use_additional_targets) list_arg(additional_area_targets) else empty_arg, # 34 additional area target fields
    shQuote(neighbours_file),                              # 35 neighbourhood file
    "neighbours",                                          # 36 neighbourhood table name
    "CATCHNUM",                                            # 37 neighbours catchnum field
    "neighbours"                                           # 38 neighbours field
  )
  stopifnot(length(builder_args) == 39)

  # call BUILDER
  # BenchmarkBuilder v4.0.0 can exit with code 0 after an error (e.g. a bad parameter), so also check it wrote a new ROW file
  status <- system(paste(shQuote(builder_cmd), paste(builder_args, collapse = " ")))
  if(status != 0 || !has_new_file("_ROW[.]csv$")){
    stop("BenchmarkBuilder BUILDER step failed (exit code ", status, "): see its messages above. ",
         "Check parameters, file paths and input tables.")
  }

  # HANDLER input files: newest BUILDER file matching pattern (file names start with the date), quoted for the command line.
  # Empty placeholder if BUILDER did not write that file.
  latest_file <- function(pattern){
    f <- list.files(outdir, pattern = pattern, full.names = TRUE)
    if(length(f) > 0) shQuote(f[[length(f)]]) else empty_arg
  }
  handler_args <- c(
    "HANDLER",                                             # 0  processor
    latest_file("_ROW[.]csv$"),                            # 1  builder output row file
    latest_file("_ROW_AREALAND[.]csv$"),                   # 2  builder area land file
    latest_file("_ROW_AREAWATER[.]csv$"),                  # 3  builder area water file
    latest_file("_ROW_UPSTREAM_CATCHMENTS[.]csv$"),        # 4  builder upstream output row file
    latest_file("_ROW_DOWNSTREAM_CATCHMENTS[.]csv$"),      # 5  builder downstream output row file
    conservation_areas_intactness,                         # 6  benchmark level intactness
    area_target_proportion,                                # 7  area target proportion
    unique_identifier,                                     # 8  benchmark identifier
    logical_to_integer(handler_summary),                   # 9  summary enabled
    list_arg(summary_intactness_props),                    # 10 summary intactness values
    list_arg(summary_area_target_props)                    # 11 summary area target proportions
  )

  # call HANDLER
  status <- system(paste(shQuote(builder_cmd), paste(handler_args, collapse = " ")))
  if(status != 0){
    stop("BenchmarkBuilder HANDLER step failed (exit code ", status, ").")
  }

  # Check HANDLER wrote a new output table (out_dir may already hold tables from earlier runs)
  if(!has_new_file("COLUMN_All_Unique_BAs[.]csv$")){
    stop("No output produced. Check parameters, file paths and input tables.")
  }

  # Load the newest output table. The temp folder (if used) is deleted by on.exit() after reading.
  return(fetch_builder_output(outdir, "BENCHMARKS"))
}
