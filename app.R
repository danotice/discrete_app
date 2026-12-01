library(shiny)
library(bslib)
library(ggplot2)
library(shinyMatrix)
library(shinyjs)

# library(safegen)
# to load functions locally instead of from package
library(extraDistr)
library(HDInterval)
sapply(list.files("./discrete", full.names=TRUE), source)

## TODO:
## Extra features:
## - if the data is changed give warning (grey out data input boxes after saving results)
##   and add a reset button
##
## Necessary changes
## - validate components and p
## - include instructions


# Helper functions -------

param_sym <- c(dpp = "\\alpha_0", dcp = "\\tau", dhm = "\\gamma")

param_info <- function(label, tooltip_text) {
  tagList(
    label,
    tooltip(
      bsicons::bs_icon("info-circle", size = "0.6em"),
      tooltip_text,
      placement = "right"
    )
  )
}

create_beta_prior <- function(a, b) {
  if (is.na(a) || is.na(b)) {
    return(c())
  } else {
    return(beta_hyparam(a, b))
  }
}

data_input_card <- function(tab, header = "Input Data", details = NA) {
  details <- if (is.na(details)) "Observed count data from contingency table" else details

  pair <- function(measure, k1, k2, lab1, lab2, tip1) {
    conditionalPanel(
      sprintf("input.measure == '%s'", measure),
      numericInput(paste0(k1, tab), param_info(withMathJax(lab1), tip1),
                     value = NA_integer_, min = 0, step = 1),
      numericInput(paste0(k2, tab), withMathJax(lab2),
                     value = NA_integer_, min = 0, step = 1)
    )
  }

  card(
    card_header(param_info(header, details)),
    pair("sensitivity", "n11", "nT1",
         "True positives (\\(n_{11}\\))", "Total with disease (\\(n_{T1}\\))",
         "Test positive, with disease"),
    pair("specificity", "n22", "nT2",
         "True negatives (\\(n_{22}\\))", "Total without disease (\\(n_{T2}\\))",
         "Test negative, without disease"),
    fill = FALSE
  )
}

validate_data <- function(d, measure, label) {
  keys <- if (measure == "sensitivity") c("n11", "nT1") else c("n22", "nT2")
  x <- unlist(d[keys])

  if (anyNA(x))
    stop(label, ": ", paste(keys, collapse = " and "), " required for ", measure, call. = FALSE)
  if (any(x < 0))
    stop(label, ": counts must be non-negative", call. = FALSE)
  if (x[[1]] > x[[2]])
    stop(label, ": ", keys[1], " (", x[[1]], ") cannot exceed ", keys[2], " (", x[[2]], ")", call. = FALSE)

  invisible(d)
}

comps_inputs <- function(id, param) {
  col_names = c(sprintf("\\(%s\\)", param),
                sprintf("\\(p_{%s}\\)", param))
  tagList(
    numericInput(paste0("K_", id), "Number of Components (K):", value = 2, min = 1, max = 10),
    matrixInput(paste0(id, "_comps"),
                label = "Borrowing Components",
                value = matrix(c(0, 1, 0.5, 0.5), nrow = 2, ncol = 2,
                               dimnames = list(NULL, col_names)),
                rows = list(names = FALSE),
                cols = list(names = TRUE))
  )
}

update_matrix_dimensions = function(session, input_id, k_val, current_matrix) {
  # Helper function to update matrix dimensions

  # ignore empty, out-of-range or non-integer K until submit
  if (is.na(k_val) || k_val < 1 || k_val > 10 || k_val %% 1 != 0) {
    return(invisible(NULL))
  }

  if (nrow(current_matrix) < k_val) {
    # Add empty rows
    new_rows <- matrix(rep(NA, 2*(k_val - nrow(current_matrix))),
                       ncol = 2)
    new_matrix <- rbind(current_matrix, new_rows)
  } else if (nrow(current_matrix) > k_val) {
    # Remove rows
    new_matrix <- current_matrix[1:k_val, , drop = FALSE]
  } else {
    new_matrix <- current_matrix
  }

  # reset p column
  new_matrix[, 2] <- rep(NA, k_val)

  colnames(new_matrix) <- colnames(current_matrix)
  updateMatrixInput(session, input_id, new_matrix)
}

model_comps_probs = function(res) {
  if (res$model == "dpp"){
    tab_out = data.frame(res$prior[c("alpha0","p_alpha0")],
                         res$posterior$probs_post)
    colnames(tab_out)<- c("\\(\\alpha_0\\)", "Prior", "Posterior")

  } else if (res$model == "dcp"){
    tab_out = data.frame(res$prior[c("tau","p_tau")],
                         res$posterior$p_tau_post)
    colnames(tab_out)<- c("\\(\\tau\\)", "Prior", "Posterior")
  } else if (res$model == "dhm"){
    tab_out = data.frame(res$prior[c("gamma","p_gamma")],
                         res$posterior$p_gamma_post)
    colnames(tab_out)<- c("\\(\\gamma\\)", "Prior", "Posterior")
  }

  tab_out
}

output_tab <- function(df, class="") {
  HTML(
    knitr::kable(df, "html", digits = 3, row.names = FALSE, escape = FALSE,
                 table.attr = sprintf('class="table table-sm w-auto %s"', class)))
}

convert_scientific_input = function(input) {
  input_num = numeric(length(input))
  for (i in 1:length(input)) {
    t = stringr::str_remove_all(input[i]," ")
    if (startsWith(t, "1-")) {
      t = 1 - as.numeric(stringr::str_remove(t,"1-"))
    } else {
      t = as.numeric(t)
    }
    input_num[i] = t
  }
  input_num
}

# UI ---------------
ui <- page_fluid(

  tags$head(
    tags$style(HTML("
    .MathJax {
      font-size: 0.9em !important;
    }
  "))
  ),

  tags$head(
    tags$style(HTML("
    .first-col-highlight td:first-child {
      font-weight: bold;
      background-color: var(--bs-tertiary-bg);
    }
    "))
  ),

  useShinyjs(),

  title = "Credible Interval Calculator",

  accordion(
    accordion_panel("Instructions", open = FALSE)
  ),

  # data ------
  card(
    #card_header("Accuracy Measure"),
    radioButtons("measure", "Accuracy Measure", choices = c("sensitivity", "specificity"), selected = character(),
                 inline = TRUE)
  ),

  layout_columns(
    col_widths = c(6,6),
    data_input_card("_d0", "Historic Data"),
    data_input_card("_d1", "Current Data")
  ),

  # param inputs -------
  card(
    card_header("Model Parameters"),
    radioButtons("method", "Method",
                 choices = c("DPP" = "dpp", "DCP" = "dcp", "DHM" = "dhm"),
                 selected = NULL, inline = TRUE),

    conditionalPanel(
      "input.method == 'dpp'",
      comps_inputs("dpp", param_sym["dpp"])
    ),

    conditionalPanel(
      "input.method == 'dcp'",
      comps_inputs("dcp", param_sym["dcp"]),
      numericInput("grid_size_dcp", "Grid Size:", value = 5000, min = 100)
    ),

    conditionalPanel(
      "input.method == 'dhm'",
      comps_inputs("dhm", param_sym["dhm"]),
      numericInput("grid_size_dhm", "Grid Size:", value = 5000, min = 100)
    ),



    layout_columns(
      col_widths = c(6,6),
      numericInput("param_a", "a:", value = 1, min = 1),
      numericInput("param_b", "b:", value = 1, min = 1)
    ),

    conditionalPanel(
      "input.method == 'dhm'",
      layout_columns(
        col_widths = c(6,6),
        numericInput("mu_a_dhm", "mu a:", value = 1, min = 1),
        numericInput("mu_b_dhm", "mu b:", value = 1, min = 1)
      )
    ),
  ),

  card(
    card_header("Computational Parameters"),
    layout_columns(
      col_widths = c(6,6),
      numericInput("sample_size", "Sample Size:", value = 4e6, min = 100),
      numericInput("seed", "Random Seed:", value = NA)
    ),

    layout_columns(
      col_widths = c(6,6),
      numericInput("ci_level", "CI Level:", value = 0.95, min = 0, max=1),
      selectInput("ci_type", "CI Type:",
                list("HPD"="hpd","Central"="central"),selected = "hpd")
    ),

    input_task_button("calculate_ci", "Estimate Model",
                      class = "btn-primary"),
    uiOutput("ci_error")
  ),



  ## outputs -----
  card(
    card_header("Results"),
    uiOutput("results"),
    actionButton("save_model", "Save model", disabled = TRUE)
  ),

  card(
    card_header("Compare Models"),
    uiOutput("all_models_table"),
    plotOutput("compare_plot")


  )
)

## server -------
server <- function(input, output, session) {

  saved_models <- reactiveVal(NULL)

  # Update matrix dimensions when K changes
  observeEvent(input$K_dpp, {
    update_matrix_dimensions(session, "dpp_comps", input$K_dpp, input$dpp_comps)
  })
  observeEvent(input$K_dcp, {
    update_matrix_dimensions(session, "dcp_comps", input$K_dcp, input$dcp_comps)
  })
  observeEvent(input$K_dhm, {
    update_matrix_dimensions(session, "dhm_comps", input$K_dhm, input$dhm_comps)
  })


  ci_result <- eventReactive(input$calculate_ci, {

    req(input$measure, input$method)

    # Parse inputs
    d0 <- list(
      n11 = as.integer(input$n11_d0),nT1 = as.integer(input$nT1_d0),
      n22 = as.integer(input$n22_d0),nT2 = as.integer(input$nT2_d0)
    )
    validate_data(d0, input$measure, "Historic data")

    d1 <- list(
      n11 = as.integer(input$n11_d1),nT1 = as.integer(input$nT1_d1),
      n22 = as.integer(input$n22_d1),nT2 = as.integer(input$nT2_d1)
    )
    validate_data(d1, input$measure, "Current data")

    # TODO: validate components and p
    comps_grid <- convert_scientific_input(input[[paste0(input$method, "_comps")]][,1])
    p_grid = convert_scientific_input(input[[paste0(input$method, "_comps")]][,2])
    prior <- create_beta_prior(input$param_a, input$param_b)


    # Set seed
    if (!is.na(input$seed)) set.seed(input$seed)

    tryCatch({
      if (input$method == "dpp") {
        dpp_ci(d0, d1,
               measure = input$measure,
               alpha0_grid = comps_grid, p_alpha0 = p_grid,
               param_prior = prior,
               sample_size = input$sample_size,
               ci_level = input$ci_level, ci_type = input$ci_type)

      } else if (input$method == "dcp") {
        dcp_ci(d0, d1,
               measure = input$measure,
               tau_grid = comps_grid, p_tau = p_grid,
               grid_size = input$grid_size_dcp,
               param_prior = prior,
               sample_size = input$sample_size,
               ci_level = input$ci_level, ci_type = input$ci_type)

      } else if (input$method == "dhm") {
        dhm_ci(d0, d1,
               measure = input$measure,
               gamma_grid = comps_grid, p_gamma =  p_grid,
               param_prior = prior,
               mu_prior = create_beta_prior(input$mu_a_dhm, input$mu_b_dhm),
               sample_size = input$sample_size,
               grid_size = input$grid_size_dhm,
               ci_level = input$ci_level, ci_type = input$ci_type)
      }
    }, error = function(e) {
      return(paste("Unable to estimate parameters:", e$message))
    })
  })

  output$ci_error <- renderUI({
    req(is.character(ci_result()))
    div(class = "text-danger mt-2", ci_result())
  })

  output$results <- renderUI({

    req(!is.character(ci_result()))
    res <- ci_result()

    measure_label <- switch(res$measure,
                            sensitivity = "Sensitivity \\(\\lambda\\)",
                            specificity = "Specificity \\(\\theta\\)")

    withMathJax(
      layout_column_wrap(
        width = 1/2,
        div(
          h5("Model - ", toupper(res$model)),
          h6(measure_label, " - posterior summary"),
          output_tab(setNames(data.frame(res$summary), c("Mean", "Median", "Std Dev"))),
          h6(sprintf("%g%% %s credible interval [%.3f, %.3f]",
                     100 * res$ci_level, ifelse(res$ci_type == "hpd", "HPD", "central"),
                     res$interval[["lower"]], res$interval[["upper"]]))
        ),
        div(
          h6("Posterior component probabilities"),
          output_tab(model_comps_probs(res), "first-col-highlight")
        )
      )
    )
  })

  # output$ci_plot <- renderPlot({
  #   req(!is.character(ci_result()))
  #   plot(ci_result())
  #   })

  ## save models

  # button enabled only while ci_result() is a valid model
  observe(updateActionButton(session, "save_model", disabled = !is.list(ci_result())))

  # saving model
  observeEvent(input$save_model, {

    prev_save <- saved_models()
    x <- ci_result()

    # model type counted eg DPP (1)
    label <- sprintf(
      "%s (%d)",
      toupper(x$model),
      1 + sum(startsWith(as.character(prev_save$Model), toupper(x$model)))
      )

    saved_models(rbind(prev_save, data.frame(
      Model      = label,
      Mean       = x$summary$mean,
      lower      = x$interval[["lower"]],
      upper      = x$interval[["upper"]],
      Components     = sprintf("\\(%s = \\{%s\\}\\)  with \\(p_{%s} = (%s) \\)",
                               param_sym[[x$model]],
                               toString(round(x$prior[[1]], 3)),
                               param_sym[[x$model]],
                               toString(round(x$prior[[2]], 3))
                               )
      #Prior = sprintf("(%s)", toString(round(x$prior[[2]], 3)))
    )))
  })

  output$all_models_table <- renderUI({
    req(saved_models())

    saved_tab <- saved_models()

    saved_tab$`Credible Interval` <- sprintf("(%.3f, %.3f)", saved_tab$lower, saved_tab$upper)
    saved_tab <- saved_tab[c("Model", "Mean", "Credible Interval", "Components")]

    withMathJax(
      output_tab(saved_tab)
    )
  })

  output$compare_plot <- renderPlot({
    req(saved_models())
    plot_data <- saved_models()[c("Model", "Mean", "lower", "upper")]

    plot_data$Model <- factor(plot_data$Model, levels = rev(plot_data$Model))  # first saved on top

    ggplot(plot_data, aes(y = Model, x = Mean, xmin = lower, xmax = upper)) +
      geom_pointrange() +
      labs(x = "Estimate (mean and credible interval)", y = NULL)
  })


}


shinyApp(ui, server)
