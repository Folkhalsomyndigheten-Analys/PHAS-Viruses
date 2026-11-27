axis_clear <- list(
  visible = FALSE, 
  zerolinecolor = "#ffffff", 
  gridcolor = "#ffffff"
)

#' Plots amplicon coverage with color
#'
#' @param amp_cov_data A data frame with the following columns:
#' * start - amplicon start position (integer)
#' * end - amplicon end position (integer)
#' * cov_grouped - amplicon coverage, binned (factor)
#' * amplicon - amplicon name (character)
#' @param colors A character vector of same length as factor levels in `amplicon`
#' column in `amp_cov_data`
#'
#' @return A plotly plot
#' 
#' @importFrom magrittr %>%
#' @importFrom plotly plot_ly add_segments layout
plot_amplicon_coverage <- function(amp_cov_data, colors) {
  plot_ly() %>% 
    add_segments(
      x = amp_cov_data$start, xend = amp_cov_data$end, 
      y = 0, yend = 0, 
      size = 2, 
      color = amp_cov_data$cov_grouped, 
      colors = colors, 
      text = ~amp_cov_data$amplicon, 
      hovertemplate = "Amplicon: %{text}", 
      showlegend = FALSE
    ) %>% 
    layout(
      yaxis = list(
        visible = FALSE, 
        zerolinecolor = "#ffffff"
      ),
      xaxis = list(
        visible = FALSE, 
        zerolinecolor = "#ffffff"
      )
    )
}
# plot_amplicon_coverage(p1)

#' Plot a genome with annotations
#'
#' @param gene_data A data frame with annotation data (.bed format) with columns:
#' * name - gene name (character)
#' * start - gene start position (integer)
#' * end - gene end position (integer)
#' @param x_max An integer indicating total genome size
#'
#' @return A plotly plot
#'
#' @importFrom magrittr %>%
#' @importFrom tibble tibble
#' @importFrom dplyr bind_rows
#' @importFrom tidyr arrange
#' @importFrom plotly plot_ly add_lines add_segments layout
plot_annotation <- function(gene_data, x_max) {
  # set colorscale
  if(nrow(gene_data) %% 2 == 0) {
    plot_colors <- rep(c("#D9D9D94D", "#BDBDBD4D"), nrow(gene_data)/2)
  } else {
    plot_colors <- c(rep(c("#D9D9D94D", "#BDBDBD4D"), nrow(gene_data)/2), "#D9D9D94D")
  }
  
  # for hovervalues
  genes_long <- apply(
    gene_data[, c("name", "start", "end")], 
    1, 
    function(x) tibble(gene = rep(unname(x[1]), length(x[3]:x[2])), position = x[2]:x[3])
  ) %>% 
    bind_rows() %>% 
    arrange(position)
  
  # plot
  plot_ly() %>% 
    add_lines(
      name = "Gene",
      x = c(0, genes_long$position, x_max),
      y = 1.5,
      showlegend = FALSE,
      text = c("", genes_long$gene, ""),
      hovertemplate = "%{text}",
      color = plot_colors[2], 
      colors = c(plot_colors[2], plot_colors)
    ) %>%
    add_segments(
      x = ~gene_data$start, xend = ~gene_data$end, 
      y = 1.5, yend = 1.5, 
      size = 5, 
      color = ~plot_colors,
      showlegend = FALSE
    ) %>% 
    layout(
      yaxis = list(
        visible = FALSE, 
        zerolinecolor = "#ffffff"
      ),
      xaxis = list(
        visible = FALSE, 
        zerolinecolor = "#ffffff"
      )
    )
}
# plot_annotation(annotation, max(cov$position))

#' Plots pool coverage in an area plot
#'
#' @param pool_data A data frame (long format) with columns:
#' * position - base pair position (integer)
#' * new_coverage - pool coverage (integer)
#' * amplicon - the amplicon that the position is included in (character)
#' * fill_color - a hex color code for the amplicon (character)
#' @param neg A logical. Should the plot be inverted on the x-axis? 
#' @param pool An integer indicating the pool
#'
#' @return A plotly plot
#'
#' @importFrom magrittr %>%
#' @importFrom plotly plot_ly add_trace layout
#' @importFrom dplyr filter
plot_pool_coverage <- function(pool_data, neg = FALSE, pool = 1) {
  if(neg) {
    pool_data$y <- -pool_data$new_coverage
    range <- c(-400, 0)
    tickvals = c(-10000, -7500, -5000, -2500, -1000, -500, -400, -300, -200, -100)
    ticktext = c("10000", "7500", "5000", "2500", "1000", "500", "400", "300", "200", "100")
    title <- paste0("Pool ", pool, "\n\u2190 depth")
  } else {
    pool_data$y <- pool_data$new_coverage
    range <- c(0, 400)
    tickvals <- c(100, 200, 300, 400, 500, 1000, 2500, 5000, 7500, 10000)
    ticktext <- tickvals
    title <- paste0("Pool ", pool, "\ndepth \u2192")
  }
  p <- plot_ly(data = pool_data)
  for(i in unique(pool_data$amplicon)) {
    pool_f <- pool_data %>% 
      filter(amplicon == i)
    plot_fill <- unique(pool_f$fill_color)
    p <- p %>% 
      add_trace(
        data = pool_f,
        name = i,
        x = ~position, 
        y = ~y, 
        text = abs(pool_f$new_coverage),
        hovertemplate = "%{text}x coverage (pos %{x})",
        type = "scatter", 
        mode = "lines",
        fill = "tozeroy", 
        fillcolor = plot_fill, 
        line = list(
          color = "#00000000"
        ),
        showlegend = FALSE
      )
  } 
  p %>% 
  layout(
    yaxis = list(
      title = title,
      range = range,
      tickvals = tickvals,
      ticktext = ticktext,
      zerolinecolor = "#ffffff"
    ),
    xaxis = list(
      title = "Position",
      zerolinecolor = "#ffffff"
    )
  )
}
# plot_pool_coverage(pool_1)
# plot_pool_coverage(pool_2, neg = TRUE, pool = 2)

#' Create a legend in the form of a plot
#'
#' @param levels A character vector of levels
#' @param colors A character vector of colors (hex or rgb codes)
#'
#' @return A plotly plot
#'
#' @importFrom magrittr %>%
#' @importFrom plotly plot_ly add_segments add_text layout
plot_legend <- function(levels, colors) {
  x <- (1:length(levels))*2+1
  plot_ly() %>% 
    add_segments(
      x = x, xend = x+0.5,
      y = 0, yend = 0,
      color = factor(x),
      colors = colors,
      showlegend = FALSE,
      hoverinfo = "none"
    ) %>%
    add_text(
      x = c(0, x+0.7), 
      y = 0,
      text = c("Lowest coverage within amplicon", levels), 
      textposition = "center right", 
      hoverinfo = "none"
    ) %>% 
    layout(
      yaxis = axis_clear,
      xaxis = c(axis_clear, list(range = c(0, max(x)+1)))
    )
}
# plot_legend(levels(amp1$cov_grouped)[-1], red_4_colors[-1])

#' Calculate amplicon coverage
#' 
#' Calculates the minimum/mean coverage between start and end.
#'
#' @param coverage_data A data frame with columns:
#' * position - base pair position (integer)
#' * coverage - (integer)
#' @param start - An integer
#' @param end - An integer
#' @param minimum - Should minimum or mean be calculated? If `TRUE`, minimum
#'
#' @return An integer of calculated coverage
#'
#' @importFrom magrittr %>%
#' @importFrom dplyr filter pull
calculate_amplicon_coverage <- function(coverage_data, start, end, minimum = TRUE) {
  amp_cov <- coverage_data %>% 
    filter(
      position >= start, 
      position <= end
    ) %>% 
    pull(coverage)
  
  if(minimum) {
    min(amp_cov)
  } else {
    mean(amp_cov)
  }
}

#' Compute the pool data in long format
#' 
#' Use to create long table for each pool separately. 
#'
#' @param pool_data A data frame with amplicon start and end positions with 
#' columns:
#' * amplicon - amplicon name (character)
#' * start - primer start position (integer)
#' * end - primer end position (integer)
#' * coverage - amplicon coverage (integer)
#' * pool - pool number (integer)
#' * amplicon - the amplicon that the position belongs to (character)
#' * cov_grouped - coverage grouped for the amplicon, should be of length 4 (factor)
#' @param coverage_data A data frame with columns:
#' * position - base pair position (integer)
#' * coverage - base pair coverage (integer)
#' @param pool_number An integer
#' @param n4_color_palette A character vector of length 4 with hex color codes
#'
#' @return A data frame
#'
#' @importFrom magrittr %>%
#' @importFrom tidyr separate_rows replace_na 
#' @importFrom dplyr right_join select mutate arrange filter
compute_pool_data <- function(pool_data, coverage_data, pool_number, n4_color_palette) {
  pool_data$position <- apply(pool_data, 1, function(x) paste(c(x["start"]:x["end"]), collapse = ";"))
  m <- pool_data %>% 
    separate_rows(position, sep = ";", convert = TRUE) %>% 
    right_join(coverage_data, by = "position") %>% 
    select(position, coverage = coverage.y, pool, amplicon) %>% 
    unique() %>% 
    replace_na(list(pool=pool_number)) %>% 
    mutate(new_coverage = ifelse(is.na(amplicon), 0, coverage)) %>% 
    arrange(position) %>% 
    mutate(
      same_as_prev = new_coverage == lag(new_coverage), 
      same_as_next = new_coverage == lead(new_coverage), 
      remove = same_as_prev & same_as_next
    ) %>% 
    filter(!remove)
  m <- m %>% 
    left_join(select(pool_data, amplicon, cov_grouped), by = "amplicon") %>% 
    mutate(
      fill_color = case_when(
        cov_grouped == levels(pool_data$cov_grouped)[1] ~ paste0(n4_color_palette[1], "80"), 
        cov_grouped == levels(pool_data$cov_grouped)[2] ~ n4_color_palette[2], 
        cov_grouped == levels(pool_data$cov_grouped)[3] ~ n4_color_palette[3], 
        cov_grouped == levels(pool_data$cov_grouped)[4] ~ n4_color_palette[4], 
      )
    )

  return(m)
}

#' Compute amplicon data
#' 
#' From primer pair data (.bed format), this extracts the amplicon start and end
#' positions located between each primer pair.  
#'
#' @param primer_data A data frame with primer data in .bed format with columns:
#' * primer_pair - (character)
#' * start - primer start position (integer)
#' * end - primer end position (integer)
#' * primer_no - primer pair number (integer)
#' * pool - (integer)
#' @param coverage_data A data frame with columns:
#' * position - base pair position (integer)
#' * coverage - base pair coverage (integer)
#'
#' @return A data frame
#'
#' @importFrom magrittr %>%
#' @importFrom tibble tibble
#' @importFrom dplyr filter pull mutate bind_rows
compute_amplicon_data <- function(primer_data, coverage_data) {
  amplicons <- tibble()
  for(amplicon in unique(primer_data$primer_pair)) {
    d <- primer_data %>% 
      filter(primer_pair == amplicon)
    l_primer <- which(d$start == min(d$start))
    r_primer <- which(d$end == max(d$end))
    start <- d[l_primer, ] %>% 
      pull(end) + 1
    end <- d[r_primer, ] %>% 
      pull(start) - 1
    primer_df <- tibble(
      amplicon = amplicon, 
      amplicon_no = unique(d$primer_no),
      pool = unique(d$pool),
      start = start, 
      end = end, 
      size = end - start + 1
    ) %>% 
      mutate(
        coverage = calculate_amplicon_coverage(coverage_data, start, end)
      )
    amplicons <- amplicons %>% 
      bind_rows(primer_df)
  }
  
  amplicons %>% 
    filter(size > 0 & size < 10000) %>% 
    bin_coverage()
}

#' Bin coverage
#'
#' @param df A data frame with columns:
#' * coverage - (integer)
#'
#' @return A data frame
#'
#' @importFrom magrittr %>%
#' @importFrom dplyr mutate case_when
bin_coverage <- function(df) {
  df %>% 
    mutate(
      cov_grouped = case_when(
        coverage < 5 ~ "<5x", 
        coverage < 10 ~ "<10x", 
        coverage < 100 ~ "<100x", 
        coverage >= 100 ~ ">=100x", 
        TRUE ~ as.character(NA)
      ) %>% 
        factor(levels = rev(c("<5x", "<10x", "<100x", ">=100x"))) 
    )
}

multiplot <- function(..., plotlist=NULL, file, cols=1, layout=NULL) {
  library(grid)

  # Make a list from the ... arguments and plotlist
  plots <- c(list(...), plotlist)

  numPlots = length(plots)

  # If layout is NULL, then use 'cols' to determine layout
  if (is.null(layout)) {
    # Make the panel
    # ncol: Number of columns of plots
    # nrow: Number of rows needed, calculated from # of cols
    layout <- matrix(seq(1, cols * ceiling(numPlots/cols)),
                    ncol = cols, nrow = ceiling(numPlots/cols))
  }

 if (numPlots==1) {
    print(plots[[1]])

  } else {
    # Set up the page
    grid.newpage()
    pushViewport(viewport(layout = grid.layout(nrow(layout), ncol(layout))))

    # Make each plot, in the correct location
    for (i in 1:numPlots) {
      # Get the i,j matrix positions of the regions that contain this subplot
      matchidx <- as.data.frame(which(layout == i, arr.ind = TRUE))

      print(plots[[i]], vp = viewport(layout.pos.row = matchidx$row,
                                      layout.pos.col = matchidx$col))
    }
  }
}

# Safe strict-positive test for Nextclade JSON counts (avoids if(NA) when value is NA).
safe_gt_zero <- function(x) {
  if (is.null(x)) return(FALSE)
  v <- suppressWarnings(as.numeric(unlist(x)))
  if (length(v) == 0) return(FALSE)
  isTRUE(!is.na(v[1]) && v[1] > 0)
}

# TRUE when the field is present but not a usable number (e.g. all NA).
is_unusable_numeric_metric <- function(x) {
  if (is.null(x)) return(FALSE)
  v <- suppressWarnings(as.numeric(unlist(x)))
  length(v) >= 1 && all(is.na(v))
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# First Nextclade record as a named list (handles one-row data.frame or list).
nc_first_record <- function(nc_data) {
  if (is.null(nc_data) || length(nc_data) == 0) return(NULL)
  if (inherits(nc_data, "data.frame")) {
    if (nrow(nc_data) < 1) return(NULL)
    as.list(nc_data[1, , drop = FALSE])
  } else if (is.list(nc_data)) {
    if (length(nc_data) >= 1L && is.list(nc_data[[1]]) &&
        !inherits(nc_data[[1]], "data.frame")) {
      nc_data[[1]]
    } else {
      nc_data
    }
  } else {
    NULL
  }
}

# TRUE if any main Nextclade total is NA (show a single quality notice in the report).
nextclade_has_na_totals <- function(nc_data) {
  row <- nc_first_record(nc_data)
  if (is.null(row)) return(FALSE)
  tot_fields <- c(
    "totalNonACGTNs", "totalFrameShifts", "totalMissing", "totalSubstitutions",
    "totalDeletions", "totalInsertions"
  )
  any(vapply(tot_fields, function(nm) {
    is_unusable_numeric_metric(row[[nm]])
  }, logical(1)))
}

# Format a scalar for summary tables.
format_nc_display <- function(x) {
  if (is.null(x)) return("N/A")
  if (length(x) != 1L) x <- x[1]
  if (is.na(x) && !is.character(x)) return("N/A")
  if (is.logical(x)) return(if (x) "TRUE" else "FALSE")
  if (is.numeric(x) && !is.integer(x)) return(as.character(round(as.numeric(x), 6)))
  as.character(x)
}

# Nextclade QC table: nested qc{} from raw JSON and/or flat qc_overall* from parser.
build_nextclade_score_df <- function(nc_data) {
  row1 <- nc_first_record(nc_data)
  if (is.null(row1)) return(NULL)

  qc <- row1$qc
  if (inherits(nc_data, "data.frame") && nrow(nc_data) >= 1L && "qc" %in% names(nc_data)) {
    qraw <- nc_data[["qc"]]
    if (!is.null(qraw) && length(qraw) >= 1L) {
      qcell <- qraw[[1]]
      if (!is.null(qcell) && is.list(qcell) && length(qcell) > 0) qc <- qcell
    }
  }

  nested_has_content <- is.list(qc) && length(qc) > 0 && (
    !is.null(qc$overallScore) || !is.null(qc$missingData) || !is.null(qc$mixedSites) ||
      !is.null(qc$privateMutations) || !is.null(qc$snpClusters) ||
      !is.null(qc$frameShifts) || !is.null(qc$stopCodons)
  )

  if (nested_has_content) {
    parts <- list()
    if (!is.null(qc$overallScore)) {
      parts[[length(parts) + 1L]] <- data.frame(
        Category = "Overall",
        Score = round(suppressWarnings(as.numeric(qc$overallScore)), 2),
        Status = as.character(qc$overallStatus %||% ""),
        stringsAsFactors = FALSE
      )
    }
    subs <- list(
      c("Missing data", "missingData"),
      c("Mixed sites", "mixedSites"),
      c("Private mutations", "privateMutations"),
      c("SNP clusters", "snpClusters"),
      c("Frame shifts", "frameShifts"),
      c("Stop codons", "stopCodons")
    )
    for (s in subs) {
      blk <- qc[[s[2]]]
      if (!is.null(blk) && is.list(blk)) {
        sc <- blk$score
        parts[[length(parts) + 1L]] <- data.frame(
          Category = s[1],
          Score = if (!is.null(sc)) round(suppressWarnings(as.numeric(sc)), 2) else NA_real_,
          Status = as.character(blk$status %||% ""),
          stringsAsFactors = FALSE
        )
      }
    }
    if (length(parts)) return(do.call(rbind, parts))
  }

  if (!is.null(row1$qc_overallScore) || !is.null(row1$qc_overallStatus)) {
    return(data.frame(
      Category = "Overall",
      Score = if (!is.null(row1$qc_overallScore)) {
        round(suppressWarnings(as.numeric(row1$qc_overallScore)), 2)
      } else {
        NA_real_
      },
      Status = as.character(row1$qc_overallStatus %||% ""),
      stringsAsFactors = FALSE
    ))
  }

  NULL
}

# Remove seqName from merged result tables (refName kept for reference context).
drop_seqname_col <- function(df) {
  if (is.null(df) || !is.data.frame(df)) return(df)
  if ("seqName" %in% names(df)) {
    df[, names(df) != "seqName", drop = FALSE]
  } else {
    df
  }
}

# Prepend sample name (for merging multi-sample table exports).
add_sample_column <- function(df, sample_name) {
  if (is.null(df) || !is.data.frame(df)) return(df)
  nm <- if (is.null(sample_name) || (length(sample_name) == 1L && is.na(sample_name))) {
    ""
  } else {
    as.character(sample_name)[1]
  }
  n <- nrow(df)
  cbind(
    data.frame(sample_name = rep(nm, n), stringsAsFactors = FALSE),
    df
  )
}

# Convert nested Nextclade list-of-records to a data.frame (nonACGTNs, frameShifts, ...).
nextclade_nested_list_df <- function(x) {
  if (is.null(x) || length(x) == 0L) return(NULL)
  if (is.data.frame(x)) return(if (nrow(x) > 0L) x else NULL)
  rs <- lapply(seq_along(x), function(i) {
    z <- x[[i]]
    if (is.null(z)) return(NULL)
    as.data.frame(as.list(z), stringsAsFactors = FALSE)
  })
  rs <- Filter(Negate(is.null), rs)
  if (length(rs) == 0L) return(NULL)
  tryCatch(do.call(rbind, rs), error = function(e) NULL)
}

# First row of pangolin data (list or one-row data.frame).
pangolin_first_record <- function(pg) {
  if (is.null(pg) || length(pg) == 0) return(NULL)
  if (inherits(pg, "data.frame")) {
    if (nrow(pg) < 1L) return(NULL)
    as.list(pg[1, , drop = FALSE])
  } else if (is.list(pg)) {
    pg[[1]]
  } else {
    NULL
  }
}