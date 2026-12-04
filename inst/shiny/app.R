library(shiny)
library(ggplot2)

options(shiny.maxRequestSize = 500 * 1024^2)

pkg_root <- if (file.exists("DESCRIPTION")) "." else if (file.exists(file.path("..", "..", "DESCRIPTION"))) file.path("..", "..") else NULL
if (!is.null(pkg_root) && requireNamespace("pkgload", quietly = TRUE)) {
  pkgload::load_all(pkg_root, quiet = TRUE)
} else if (!("magnetmodel" %in% loadedNamespaces()) && requireNamespace("magnetmodel", quietly = TRUE)) {
  library(magnetmodel)
}

model_md_path <- Filter(
  file.exists,
  c(
    "breakthrough_model.md",
    file.path("inst", "shiny", "breakthrough_model.md"),
    system.file("shiny", "breakthrough_model.md", package = "magnetmodel")
  )
)[1L]

ui <- fluidPage(
  withMathJax(),
  titlePanel("N52 Cylindrical Magnet: Paramagnetic Bead Pull Field"),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      h4("Magnet & Field"),
      textInput(
        inputId = "diameter_str",
        label = "Magnet Diameter (default mm; e.g. 6 or 5/16 in)",
        value = "6"
      ),
      textInput(
        inputId = "height_str",
        label = "Magnet Height (default mm; e.g. 6 or 1/4 in)",
        value = "6"
      ),
      sliderInput(
        inputId = "magnet_z_top_mm",
        label = "Magnet Top Face Z in Assembly (mm)",
        min = -30,
        max = 30,
        value = 0,
        step = 0.25
      ),
      sliderInput(
        inputId = "view_mm",
        label = "Plot Half-Extent (mm)",
        min = 5,
        max = 50,
        value = 15,
        step = 0.25
      ),
      numericInput(
        inputId = "bead_diameter_nm",
        label = "Particle Diameter (nm)",
        value = 400,
        min = 10,
        max = 10000,
        step = 10
      ),
      selectInput(
        inputId = "regime",
        label = "Particle Magnetization Regime",
        choices = c(
          "Frohlich-Kennelly (saturation)" = "frohlich_kennelly",
          "Saturated" = "saturated",
          "Linear (unsaturated)" = "linear"
        ),
        selected = "frohlich_kennelly"
      ),
      checkboxInput(
        inputId = "show_crossover",
        label = "Show B = B0 crossover (dashed)",
        value = TRUE
      ),
      hr(),
      h4("CAD Assembly Cross-Section"),
      fileInput(
        inputId = "stl_file",
        label = "Upload STL File(s)",
        multiple = TRUE,
        accept = c(".stl", ".STL")
      ),
      div(
        style = "margin-bottom: 10px;",
        actionButton("clear_stls", "Unload All STLs", class = "btn-sm")
      ),
      checkboxGroupInput(
        inputId = "active_cad_parts",
        label = "Loaded STL Parts",
        choices = character(0L),
        selected = character(0L)
      ),
      checkboxInput(
        inputId = "show_cad",
        label = "Overlay CAD cross-section",
        value = TRUE
      ),
      selectInput(
        inputId = "cad_plane",
        label = "Slice Plane (through assembly origin)",
        choices = c("Right (YZ)" = "YZ", "Top (XY)" = "XY", "Front (XZ)" = "XZ"),
        selected = "YZ"
      ),
      checkboxInput(
        inputId = "cad_rotate90",
        label = "Rotate 90 deg (align Y-axis to Z)",
        value = TRUE
      ),
      sliderInput(
        inputId = "cad_plane_offset",
        label = "Plane Offset from Assembly Origin (mm)",
        min = -20,
        max = 20,
        value = 0,
        step = 0.25
      ),
      sliderInput(
        inputId = "cad_shift_r",
        label = "Assembly Radial Shift (mm)",
        min = -20,
        max = 20,
        value = 0,
        step = 0.25
      ),
      sliderInput(
        inputId = "cad_shift_z",
        label = "Assembly Axial Shift (mm)",
        min = -20,
        max = 20,
        value = 0,
        step = 0.25
      ),
      hr(),
      div(
        style = "display: flex; flex-direction: column; gap: 6px;",
        downloadButton("download_pdf", "Save Plot as PDF"),
        downloadButton("download_dxf", "Save Sketch as DXF")
      )
    ),
    mainPanel(
      width = 9,
      tabsetPanel(
        id = "main_tabs",
        tabPanel(
          title = "Pull Field Plot",
          br(),
          div(
            style = "margin-bottom: 6px; padding: 6px 10px; background: #f7f7f7; border: 1px solid #e0e0e0; border-radius: 4px; font-family: monospace; font-size: 13px;",
            textOutput("hover_info", inline = TRUE)
          ),
          plotOutput(
            "pull_plot",
            height = "760px",
            hover = hoverOpts(id = "plot_hover", delay = 50, delayType = "throttle")
          )
        ),
        tabPanel(
          title = "Breakthrough Table",
          br(),
          wellPanel(
            fluidRow(
              column(
                3,
                selectInput(
                  inputId = "surf_type",
                  label = "Surfactant Type",
                  choices = c(
                    "Tween-20" = "tween20",
                    "Triton X-100" = "triton_x100",
                    "Tergitol (15-S-9)" = "tergitol",
                    "Sarkosyl" = "sarkosyl",
                    "None" = "none"
                  ),
                  selected = "tween20"
                )
              ),
              column(
                2,
                numericInput(
                  inputId = "surf_conc_pct",
                  label = "Surfactant (% w/v)",
                  value = 0.1,
                  min = 0,
                  max = 10,
                  step = 0.01
                )
              ),
              column(
                2,
                numericInput(
                  inputId = "bsa_conc_pct",
                  label = "Background BSA (% w/v)",
                  value = 0,
                  min = 0,
                  max = 10,
                  step = 0.05
                )
              ),
              column(
                3,
                numericInput(
                  inputId = "base_force_pN",
                  label = "Base Bead Force (pN)",
                  value = 0.10,
                  min = 1e-5,
                  max = 1000,
                  step = 0.01
                )
              ),
              column(
                2,
                numericInput(
                  inputId = "pore_diameter_mm",
                  label = "Pore Diam. (mm)",
                  value = 0.5,
                  min = 0.05,
                  max = 10,
                  step = 0.05
                )
              )
            )
          ),
          tableOutput("breakthrough_table")
        ),
        tabPanel(
          title = "Model Notes",
          br(),
          uiOutput("model_notes_ui")
        )
      )
    )
  )
)

server <- function(input, output, session) {
  cad_meshes <- reactiveVal(NULL)

  observeEvent(input$stl_file, {
    req(input$stl_file)
    if (nrow(input$stl_file) > 0L) {
      meshes <- lapply(input$stl_file$datapath, read_stl)
      names(meshes) <- input$stl_file$name
      cad_meshes(meshes)
    }
  })

  observeEvent(input$clear_stls, {
    cad_meshes(NULL)
  })

  observe({
    meshes <- cad_meshes()
    part_names <- if (is.null(meshes)) character(0L) else names(meshes)
    updateCheckboxGroupInput(
      session,
      inputId = "active_cad_parts",
      choices = part_names,
      selected = part_names
    )
  })

  cad_slice_res <- reactive({
    if (!isTRUE(input$show_cad)) return(NULL)
    meshes <- cad_meshes()
    if (is.null(meshes) || length(meshes) == 0L) return(NULL)
    meshes <- meshes[names(meshes) %in% input$active_cad_parts]
    if (length(meshes) == 0L) return(NULL)

    normal <- switch(
      input$cad_plane,
      YZ = c(1, 0, 0),
      XY = c(0, 0, 1),
      XZ = c(0, 1, 0)
    )
    origin <- normal * input$cad_plane_offset
    lapply(meshes, slice_stl, plane_normal = normal, plane_origin = origin)
  })

  magnet_obj <- reactive({
    d_mm <- parse_length_mm(input$diameter_str)
    h_mm <- parse_length_mm(input$height_str)
    validate(
      need(is.finite(d_mm) && d_mm > 0, "Enter a valid positive Magnet Diameter (e.g. '6' or '5/16 in')."),
      need(is.finite(h_mm) && h_mm > 0, "Enter a valid positive Magnet Height (e.g. '6' or '1/4 in').")
    )
    magnet_n52(
      radius = (d_mm / 2) * 1e-3,
      length = h_mm * 1e-3,
      Br = 1.44,
      z_top = input$magnet_z_top_mm * 1e-3
    )
  })

  particle_obj <- reactive({
    d_nm <- input$bead_diameter_nm
    validate(need(is.finite(d_nm) && d_nm > 0, "Enter a valid positive Particle Diameter (nm)."))
    particle_serasil_400(diameter = d_nm * 1e-9, regime = input$regime)
  })

  pull_plot_obj <- reactive({
    mag <- magnet_obj()
    bead <- particle_obj()
    lim_m <- c(-input$view_mm, input$view_mm) * 1e-3

    plot_pull_field(
      magnet = mag,
      particle = bead,
      r_lim = lim_m,
      z_lim = lim_m,
      grid_n = 90L,
      n_contours = 12L,
      show_crossover = isTRUE(input$show_crossover),
      cad_slice = cad_slice_res(),
      cad_offset = c(input$cad_shift_r, input$cad_shift_z),
      cad_rotate90 = isTRUE(input$cad_rotate90)
    )
  })

  output$pull_plot <- renderPlot({
    pull_plot_obj()
  })

  output$hover_info <- renderText({
    hov <- input$plot_hover
    if (is.null(hov) || is.null(hov$x) || is.null(hov$y)) {
      return("Hover over plot to inspect log10(F_pull / pN) at cursor.")
    }
    mag <- magnet_obj()
    bead <- particle_obj()
    res <- particle_force(hov$x * 1e-3, hov$y * 1e-3, magnet = mag, particle = bead)
    if (is.finite(res$Fmag_pN) && res$Fmag_pN > 0) {
      sprintf(
        "r = %.2f mm, z = %.2f mm  |  log10(F_pull / pN) = %.3f  (F_pull = %.3g pN, |B| = %.3f T)",
        hov$x, hov$y, log10(res$Fmag_pN), res$Fmag_pN, res$Bmag
      )
    } else {
      sprintf("r = %.2f mm, z = %.2f mm  |  (inside magnet)", hov$x, hov$y)
    }
  })

  output$breakthrough_table <- renderTable({
    d_nm <- input$bead_diameter_nm
    d_pore <- input$pore_diameter_mm
    fb <- input$base_force_pN
    conc <- input$surf_conc_pct
    bsa <- input$bsa_conc_pct
    validate(
      need(is.finite(d_nm) && d_nm > 0, "Enter a valid positive Particle Diameter (nm)."),
      need(is.finite(d_pore) && d_pore > 0, "Enter a valid positive Pore Diameter (mm)."),
      need(is.finite(fb) && fb > 0, "Enter a valid positive Base Bead Force (pN)."),
      need(is.finite(conc) && conc >= 0, "Enter a valid non-negative Surfactant Concentration (% w/v)."),
      need(is.finite(bsa) && bsa >= 0, "Enter a valid non-negative Background BSA (% w/v).")
    )

    df <- estimate_breakthrough_table(
      pore_diameter_mm = d_pore,
      bead_diameter_nm = d_nm,
      base_force_pN = fb,
      surfactant = input$surf_type,
      conc_pct = conc,
      bsa_pct = bsa
    )

    data.frame(
      Oil = df$Oil,
      Aqueous = df$Aqueous,
      `Gamma (mN/m)` = sprintf("%.1f", df$Gamma_mN_m),
      `F_cap (uN)` = sprintf("%.2f", df$F_cap_uN),
      `Base F_bead (pN)` = sprintf("%.3g", df$Base_F_pN),
      `Initial r0` = sprintf("%.2fx", df$Initial_r0),
      `Centroid dz (mm)` = sprintf("%+.3f", df$Centroid_dz_mm),
      `Boost` = sprintf("%.2fx", df$Boost),
      `Eff F_bead (pN)` = sprintf("%.3f", df$Eff_F_pN),
      `Beads (N1)` = sprintf("%.2e", df$Beads_N1),
      `Volume (nL)` = sprintf("%.1f", df$Volume_nL),
      `Sphere Multiple` = sprintf("%.2fx", df$Sphere_Multiple),
      check.names = FALSE
    )
  }, striped = TRUE, hover = TRUE, bordered = TRUE)

  output$model_notes_ui <- renderUI({
    if (!is.na(model_md_path) && file.exists(model_md_path)) {
      md_text <- paste(readLines(model_md_path, warn = FALSE), collapse = "\n")
      withMathJax(HTML(shiny::markdown(md_text)))
    } else {
      helpText("breakthrough_model.md not found.")
    }
  })

  output$download_pdf <- downloadHandler(
    filename = function() {
      sprintf("magnet_pull_field_%s.pdf", format(Sys.time(), "%Y%m%d_%H%M%S"))
    },
    content = function(file) {
      w_px <- session$clientData$output_pull_plot_width
      h_px <- session$clientData$output_pull_plot_height
      if (is.null(w_px) || !is.finite(w_px) || w_px <= 0) w_px <- 760
      if (is.null(h_px) || !is.finite(h_px) || h_px <= 0) h_px <- 760
      ggplot2::ggsave(
        filename = file,
        plot = pull_plot_obj(),
        device = "pdf",
        width = w_px / 72,
        height = h_px / 72,
        units = "in"
      )
    }
  )

  output$download_dxf <- downloadHandler(
    filename = function() {
      sprintf("magnet_pull_field_%s.dxf", format(Sys.time(), "%Y%m%d_%H%M%S"))
    },
    content = function(file) {
      mag <- magnet_obj()
      bead <- particle_obj()
      lim_m <- c(-input$view_mm, input$view_mm) * 1e-3
      export_pull_dxf(
        path = file,
        magnet = mag,
        particle = bead,
        r_lim = lim_m,
        z_lim = lim_m,
        grid_n = 90L,
        n_contours = 12L,
        show_crossover = isTRUE(input$show_crossover)
      )
    }
  )
}

shinyApp(ui = ui, server = server)
