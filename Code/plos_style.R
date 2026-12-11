# plos_style.R
# Shared output formatting for PLOS ONE, sourced by scripts 04-09.
#   plos_text(): cleans text in Word tables (symbols, terms, citation style)
#   plos_df():   applies plos_text() to every character column and the header
#   save_fig():  saves a figure as TIFF (for submission) and PNG (for viewing)
# CSV outputs are left unchanged so that they stay machine-readable.

plos_text <- function(x) {
  if (!is.character(x)) return(x)
  fixed <- c(
    "chi-sq" = "\u03c7\u00b2",
    "HbA1c x Lab tests" = "HbA1c \u00d7 laboratory tests",
    "HbA1c x Laboratory tests" = "HbA1c \u00d7 laboratory tests",
    "HbA1c x Medications" = "HbA1c \u00d7 medications",
    "HbA1c x Discharge disposition" = "HbA1c \u00d7 discharge disposition",
    "HbA1c x Primary diagnosis" = "HbA1c \u00d7 primary diagnosis",
    "HbA1c x " = "HbA1c \u00d7 ",
    "S1. Propensity overlap" = "SA1. Propensity score overlap",
    "S2. Repeated random splits" = "SA2. Repeated random splits",
    "S3. Covariate set" = "SA3. Covariate set",
    "S4. Multiple testing" = "SA4. Multiple testing",
    "S1: one forest" = "SA1: one forest",
    "S2: the 50/50 split" = "SA2: the 50/50 split",
    "S3: likelihood ratio test" = "SA3: likelihood ratio test",
    "S4: Holm adjustment" = "SA4: Holm adjustment",
    "trimmed to PS " = "trimmed sample, propensity scores ",
    "in-hospital process variables" = "in-hospital care variables",
    "from Causal Forest" = "from the causal forest",
    "Causal Forest" = "causal forest",
    "Number of lab tests" = "Number of laboratory tests",
    "Lab tests" = "Laboratory tests",
    "lab tests" = "laboratory tests",
    "unknown gender" = "unknown sex",
    "emphasise" = "emphasize",
    "favours" = "favors",
    "Strack et al. (2014)" = "Strack et al. [4]",
    "(Masnoon et al., 2017)" = "[22]",
    "(VanderWeele & Ding, 2017)" = "[23]",
    "See Figure 3" = "See Fig 3",
    "alpha 0.05" = "\u03b1 = 0.05",
    "(discovery, %p)" = "(discovery set, pp)",
    "True modifier in top 3" = "Target variable in top 3",
    "true modifier" = "target variable",
    "Null: medications used for the interaction test." =
      paste("In the null scenario, the number of medications was used as the",
            "target variable for the interaction test and the importance rank."),
    "shows the bias toward" = "suggests a bias toward",
    "effect on the variable." = "effect on the variable. pp, percentage points.",
    "(500 trees per forest)." = "(500 trees per forest). pp, percentage points.",
    "B3 adds two random variables" =
      paste("B1\u2013B5 correspond to the five additional analyses described",
            "in Methods. B3 adds two random variables"),
    "->" = "\u2192", ">=" = "\u2265", "<=" = "\u2264")
  for (k in names(fixed)) x <- gsub(k, fixed[[k]], x, fixed = TRUE)
  x <- gsub("^Table S([0-9])\\.", "S\\1 Table.", x)
  x <- gsub("([0-9])%p", "\\1 pp", x)
  x <- gsub("%p", "pp", x, fixed = TRUE)
  x <- gsub("\\b(1|2)000 trees", "\\1,000 trees", x, perl = TRUE)
  x <- gsub("([0-9])th-([0-9])", "\\1th\u2013\\2", x)
  x <- gsub("([0-9])-([0-9])", "\\1\u2013\\2", x)
  x <- gsub("(^|[[:space:](\\[;,])-([0-9])", "\\1\u2212\\2", x, perl = TRUE)
  x
}

plos_df <- function(d) {
  d[] <- lapply(d, plos_text)
  names(d) <- plos_text(names(d))
  d
}

# PLOS ONE figures: TIFF, 300 dpi, width <= 7.5 in (2,250 px), height
# <= 8.75 in, no title or caption inside the file (captions are in the
# manuscript). Text uses Arial ("sans" is Arial on Windows).
save_fig <- function(p, name, width, height) {
  p <- p + ggplot2::labs(title = NULL, subtitle = NULL, caption = NULL) +
    ggplot2::theme(text = ggplot2::element_text(
      family = if (.Platform$OS.type == "windows") "sans" else "Arial"))
  width  <- min(width, 7.5)
  height <- min(height, 8.75)
  ggplot2::ggsave(paste0(name, ".tif"), p, width = width, height = height,
                  units = "in", dpi = 300, device = "tiff",
                  compression = "lzw", bg = "white")
  ggplot2::ggsave(paste0(name, ".png"), p, width = width, height = height,
                  units = "in", dpi = 300, bg = "white")
}
