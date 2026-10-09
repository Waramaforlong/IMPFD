###############################################################################
#  UNIFIED FUNGAL MULTI-OMICS WORKFLOW — COLOR PALETTES
#  nature · science · cell · coastal · spatial · epitrans
# ---------------------------------------------------------------------------
#  Source this file to load all palette definitions and theme functions.
#  Usage in engine scripts:
#    source(file.path(WF_ROOT, "scripts", "color_palettes.R"))
#    palette <- get_palette("spatial")
#    theme  <- get_theme("spatial")
###############################################################################

# ── Nature palette (default) ────────────────────────────────────────────────
pal_nature <- c("#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F",
                "#8491B4", "#91D1C2", "#DC0000", "#7E6148", "#B09C85",
                "#5D6D7E", "#D4AC0D", "#7D3C98", "#2ECC71", "#E67E22",
                "#1ABC9C", "#C0392B", "#8E44AD", "#27AE60", "#F1C40F")

theme_nature <- function(base_size = 11) {
  theme_classic(base_size = base_size) + theme(
    text = element_text(colour = "grey15"),
    plot.title = element_text(size = rel(1.25), face = "bold", hjust = 0.5, margin = margin(b = 8)),
    axis.title = element_text(size = rel(1.0), face = "bold"),
    axis.text = element_text(size = rel(0.85), colour = "grey30"),
    axis.line = element_line(linewidth = 0.45, colour = "grey30"),
    legend.title = element_text(size = rel(0.9), face = "bold"),
    legend.text = element_text(size = rel(0.8)),
    panel.grid.major = element_line(colour = "grey93", linewidth = 0.25),
    panel.grid.minor = element_blank(),
    plot.margin = margin(12, 12, 8, 8)
  )
}

# ── Science palette ──────────────────────────────────────────────────────────
pal_science <- c("#0072B5", "#BC3C29", "#E18727", "#20854E", "#7876B1",
                 "#6F99AD", "#FFDC91", "#EE4C97", "#4A6990", "#B09C85",
                 "#003C67", "#8B0000", "#CD853F", "#006400", "#4B0082")

theme_science <- function(base_size = 11) {
  theme_classic(base_size = base_size) + theme(
    text = element_text(colour = "black"),
    plot.title = element_text(size = rel(1.3), face = "bold"),
    axis.title = element_text(size = rel(1.0)),
    axis.text = element_text(size = rel(0.85)),
    panel.grid.major = element_line(colour = "grey90", linewidth = 0.2),
    panel.grid.minor = element_blank(),
    plot.margin = margin(14, 14, 10, 10)
  )
}

# ── Cell palette ─────────────────────────────────────────────────────────────
pal_cell <- c("#5050FF", "#CE3D32", "#749B58", "#F0E685", "#466983",
              "#BA6338", "#5DB1DD", "#802268", "#6BD76B", "#D595A7",
              "#924822", "#837B8D", "#C75127", "#78B7C5", "#E8A419")

theme_cell <- function(base_size = 11) {
  theme_bw(base_size = base_size) + theme(
    text = element_text(colour = "grey20"),
    plot.title = element_text(size = rel(1.2), face = "bold", hjust = 0.5),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "grey95", linewidth = 0.3),
    strip.background = element_rect(fill = "grey95", colour = NA),
    plot.margin = margin(10, 10, 8, 8)
  )
}

# ── Coastal palette ──────────────────────────────────────────────────────────
pal_coastal <- c("#006D77", "#83C5BE", "#EDF6F9", "#FFDDD2", "#E29578",
                 "#264653", "#2A9D8F", "#E9C46A", "#F4A261", "#E76F51",
                 "#5FAD56", "#F2C14E", "#A23B72", "#4CB944", "#F18F01")

theme_coastal <- function(base_size = 11) {
  theme_minimal(base_size = base_size) + theme(
    text = element_text(colour = "#264653"),
    plot.title = element_text(size = rel(1.3), face = "bold", colour = "#006D77"),
    axis.title = element_text(size = rel(0.95), colour = "#264653"),
    axis.text = element_text(size = rel(0.85), colour = "#3D5A6E"),
    panel.grid.major = element_line(colour = "#E8F0F2", linewidth = 0.3),
    panel.grid.minor = element_line(colour = "#F5F9FA", linewidth = 0.15),
    legend.position = "bottom",
    plot.margin = margin(12, 12, 8, 8)
  )
}

# ══════════════════════════════════════════════════════════════════════════════
#  NEW: SPATIAL palette — spatial transcriptomics
#  Design: Viridis-derived spatial heatmap + tissue-region contrast colors
#  Inspired by 10X Visium / SpatialDE / Squidpy visualization conventions
# ══════════════════════════════════════════════════════════════════════════════

pal_spatial <- c(
  "#440154", "#482878", "#3E4A89", "#31688E", "#26828E",  # Viridis core (spatial depth)
  "#1F9E89", "#35B779", "#6DCD59", "#B4DE2C", "#FDE725",  # expression gradient
  "#E63946", "#F4A261", "#2A9D8F", "#264653", "#A8DADC",  # tissue region contrast
  "#457B9D", "#F1FAEE", "#E76F51", "#9B5DE5", "#F15BB5",  # niche colours
  "#00BBF9", "#FEE440", "#9B5DE5", "#FF6B6B", "#4ECDC4"   # cell-type highlights
)

theme_spatial <- function(base_size = 11) {
  theme_classic(base_size = base_size) + theme(
    text = element_text(colour = "#2D3047"),
    plot.title = element_text(size = rel(1.3), face = "bold", hjust = 0.5,
                              colour = "#440154", margin = margin(b = 10)),
    plot.subtitle = element_text(size = rel(0.9), hjust = 0.5, colour = "#666666"),
    axis.title = element_text(size = rel(0.95), colour = "#2D3047"),
    axis.text = element_text(size = rel(0.8), colour = "#555555"),
    axis.line = element_line(linewidth = 0.4, colour = "#666666"),
    panel.grid.major = element_line(colour = "#F0F0F0", linewidth = 0.2),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "#FAFAFA"),
    legend.title = element_text(size = rel(0.85), colour = "#2D3047"),
    legend.text = element_text(size = rel(0.75), colour = "#555555"),
    legend.key.size = unit(0.5, "cm"),
    legend.position = "right",
    strip.background = element_rect(fill = "#440154", colour = NA),
    strip.text = element_text(colour = "white", size = rel(0.85), face = "bold"),
    plot.margin = margin(14, 14, 10, 10)
  )
}

# ══════════════════════════════════════════════════════════════════════════════
#  NEW: EPITRANS palette — epitranscriptomics
#  Design: RNA chemical modification theme — methyl/m6A amber + nucleotide
#          purine/pyrimidine colours + regulatory warm/cool contrasts
# ══════════════════════════════════════════════════════════════════════════════

pal_epitrans <- c(
  "#8B4513", "#D2691E", "#F4A460", "#FFD700", "#FFEC8B",  # m6A/Amber → methyl gold
  "#1B5E20", "#2E7D32", "#43A047", "#66BB6A", "#A5D6A7",  # m5C → cytosine green
  "#B71C1C", "#D32F2F", "#F44336", "#EF9A9A", "#FFCDD2",  # Ψ → pseudouridine rose
  "#0D47A1", "#1565C0", "#1976D2", "#42A5F5", "#BBDEFB",  # Writers (blue)
  "#4A148C", "#7B1FA2", "#9C27B0", "#CE93D8", "#F3E5F5",  # Erasers (purple)
  "#E65100", "#EF6C00", "#FF9800", "#FFB74D", "#FFE0B2"   # Readers (orange)
)

theme_epitrans <- function(base_size = 11) {
  theme_bw(base_size = base_size) + theme(
    text = element_text(colour = "#3E2723"),
    plot.title = element_text(size = rel(1.3), face = "bold", hjust = 0.5,
                              colour = "#8B4513", margin = margin(b = 10)),
    plot.subtitle = element_text(size = rel(0.9), hjust = 0.5, colour = "#795548"),
    axis.title = element_text(size = rel(0.95), colour = "#3E2723"),
    axis.text = element_text(size = rel(0.8), colour = "#5D4037"),
    axis.line = element_line(linewidth = 0.4, colour = "#795548"),
    panel.grid.major = element_line(colour = "#FFF8E1", linewidth = 0.3),
    panel.grid.minor = element_line(colour = "#FFFDE7", linewidth = 0.15),
    panel.background = element_rect(fill = "#FFFBEB"),
    legend.title = element_text(size = rel(0.85), colour = "#5D4037"),
    legend.text = element_text(size = rel(0.75), colour = "#795548"),
    legend.key.size = unit(0.5, "cm"),
    legend.position = "right",
    strip.background = element_rect(fill = "#8B4513", colour = NA),
    strip.text = element_text(colour = "white", size = rel(0.85), face = "bold"),
    plot.margin = margin(14, 14, 10, 10)
  )
}

# ══════════════════════════════════════════════════════════════════════════════
#  NEW: PROTEOME palette — proteomics
#  Design: Protein biochemistry theme — mass spec intensity gradient +
#          amino acid property colors + PTM highlight colors
# ══════════════════════════════════════════════════════════════════════════════

pal_proteome <- c(
  "#2C3E50", "#34495E", "#1A5276", "#2471A3", "#2E86C1",  # Mass spec gradient (deep blue)
  "#1ABC9C", "#17A589", "#148F77", "#138D75", "#117A65",  # Peptide identification (teal)
  "#E74C3C", "#C0392B", "#EC7063", "#F1948A", "#F5B7B1",  # DEP up (red)
  "#3498DB", "#2980B9", "#7FB3D8", "#AED6F1", "#D4E6F1",  # DEP down (blue)
  "#F39C12", "#E67E22", "#F5B041", "#F8C471", "#FDEBD0",  # PTM highlights (amber)
  "#8E44AD", "#7D3C98", "#A569BD", "#D2B4DE", "#E8DAEF",  # PPI network (purple)
  "#27AE60", "#229954", "#52BE80", "#7DCEA0", "#D5F5E3"   # Localization (green)
)

theme_proteome <- function(base_size = 11) {
  theme_classic(base_size = base_size) + theme(
    text = element_text(colour = "#2C3E50"),
    plot.title = element_text(size = rel(1.3), face = "bold", hjust = 0.5,
                              colour = "#1A5276", margin = margin(b = 10)),
    plot.subtitle = element_text(size = rel(0.9), hjust = 0.5, colour = "#5D6D7E"),
    axis.title = element_text(size = rel(0.95), colour = "#2C3E50"),
    axis.text = element_text(size = rel(0.8), colour = "#566573"),
    axis.line = element_line(linewidth = 0.4, colour = "#5D6D7E"),
    panel.grid.major = element_line(colour = "#EBF5FB", linewidth = 0.25),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "#F8FBFC"),
    legend.title = element_text(size = rel(0.85), colour = "#2C3E50"),
    legend.text = element_text(size = rel(0.75), colour = "#566573"),
    legend.key.size = unit(0.5, "cm"),
    legend.position = "right",
    strip.background = element_rect(fill = "#2471A3", colour = NA),
    strip.text = element_text(colour = "white", size = rel(0.85), face = "bold"),
    plot.margin = margin(14, 14, 10, 10)
  )
}

# ══════════════════════════════════════════════════════════════════════════════
#  HELPER: get palette + theme by name
# ══════════════════════════════════════════════════════════════════════════════

get_palette <- function(name = c("nature", "science", "cell", "coastal", "spatial", "epitrans", "proteome")) {
  name <- match.arg(name)
  switch(name,
    nature   = pal_nature,
    science   = pal_science,
    cell       = pal_cell,
    coastal   = pal_coastal,
    spatial   = pal_spatial,
    epitrans  = pal_epitrans,
    proteome  = pal_proteome,
    pal_nature  # fallback
  )
}

get_theme <- function(name = c("nature", "science", "cell", "coastal", "spatial", "epitrans", "proteome")) {
  name <- match.arg(name)
  switch(name,
    nature   = theme_nature,
    science   = theme_science,
    cell       = theme_cell,
    coastal   = theme_coastal,
    spatial   = theme_spatial,
    epitrans  = theme_epitrans,
    proteome  = theme_proteome,
    theme_nature
  )
}

# ══════════════════════════════════════════════════════════════════════════════
#  CROSS-PALETTE COORDINATION — spatial × epitrans
# ---------------------------------------------------------------------------
#  Design principle: spatial & epitrans palettes occupy distinct hue ranges so
#  multi-panel figures never confuse the reader.
#
#  Spatial (Viridis-derived)   →  purple · blue · teal · green · yellow
#    Use for: continuous gradients, spatial depth, expression overlay
#    Hue range: 260°–55° (cool → warm continuous)
#
#  Epitrans (Modification map) →  amber/gold · cytosine green · Ψ rose
#    Use for: categorical modification types, enzyme families
#    Hue range: 30°–350° (discrete, warm-toned, chemistry-inspired)
#
#  When creating integrated spatial × epitrans figures:
#    - Spatial heatmaps: use pal_spatial (continuous)
#    - Modification categories: use mod_main_color mapping (categorical)
#    - Don't mix viridis greens with cytosine greens in the same axis
# ══════════════════════════════════════════════════════════════════════════════

# Helper: return modification-specific main color for cross-module integration
get_mod_color <- function(modification) {
  mod_map <- c(
    "m6A"  = "#F4A460",   # amber — epitrans pal[3]
    "m5C"  = "#43A047",   # cytosine green — epitrans pal[8]
    "psi"  = "#D32F2F",   # pseudouridine rose — epitrans pal[12]
    "ac4C" = "#D2691E",   # cinnamon — epitrans pal[2]
    "m1A"  = "#D32F2F",   # rose — epitrans pal[12]
    "m7G"  = "#EF6C00"    # orange — epitrans pal[27]
  )
  if (modification %in% names(mod_map)) mod_map[modification] else "#888888"
}

# Helper: return enzyme-type color
get_enzyme_color <- function(enzyme_type = c("writer", "eraser", "reader")) {
  enzyme_type <- match.arg(enzyme_type)
  switch(enzyme_type,
    writer = "#1565C0",  # blue — epitrans pal[17]
    eraser = "#7B1FA2",  # purple — epitrans pal[22]
    reader = "#FF9800"   # orange — epitrans pal[28]
  )
}

# Message on source
message("[color_palettes.R] Palettes loaded: nature, science, cell, coastal, spatial, epitrans")
message("[color_palettes.R] Cross-module helpers: get_mod_color() · get_enzyme_color()")
