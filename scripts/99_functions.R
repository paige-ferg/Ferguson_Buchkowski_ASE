# Function to load in plot data:
load_plot_level_data <- function(OH_contam = "remove"){

  plotdata <- read_rds("Data/data_all_clean.rds")$plotdata
  subplotdata <- read_rds("Data/data_all_clean.rds")$subplotdata

  # Toggle to keep or remove the OH contamination data:
  subplotdata_input <- if (OH_contam == "remove") {
    subplotdata %>%
      filter(OH_contamination == 0)
  } else {
    subplotdata
  }

  # Summarize data at the plot level:

  plotdata_all = subplotdata_input %>%
    # Remove negative values and make NA
    mutate(
      across(
        where(is.numeric),
        ~ replace(.x, .x < 0, NA)
      )
    ) %>%
    # Calculate clay, silt, and sand percentages when one of the three is missing.
    rowwise() %>%
    mutate(
      n_missing = sum(is.na(c(clay_percent, sand_percent, silt_percent))),
      clay_percent = if_else(n_missing == 1 & is.na(clay_percent),
                             100 - sum(c(sand_percent, silt_percent), na.rm = TRUE),
                             clay_percent),
      sand_percent = if_else(n_missing == 1 & is.na(sand_percent),
                             100 - sum(c(clay_percent, silt_percent), na.rm = TRUE),
                             sand_percent),
      silt_percent = if_else(n_missing == 1 & is.na(silt_percent),
                             100 - sum(c(clay_percent, sand_percent), na.rm = TRUE),
                             silt_percent)
    ) %>%
    ungroup() %>%
    dplyr::select(-n_missing) %>%
    mutate(clay_silt = clay_percent + silt_percent) %>%
    group_by(PlotID) %>%
    reframe(
      LFH = mean(LFH, na.rm = T),
      TW = mean(TW, na.rm = T),
      OM_C_g_cm2 = mean(OM_C_g_cm2, na.rm = T),
      SC_g_cm2_20cm = mean(SC_g_cm2_20cm, na.rm = T),
      SC_g_cm2_30cm = mean(SC_g_cm2_30cm, na.rm = T),
      mean_pctC_20cm = mean(mean_pctC_20cm, na.rm = T),
      BD_g_cm3 = mean(BD_g_cm3, na.rm = T),
      clay_percent = mean(clay_percent, na.rm = T),
      ph_h2o = mean(ph_h2o, na.rm = T),
      clay_silt=mean(clay_silt, na.rm = T)
    ) %>%
    full_join(
      plotdata, by = join_by(PlotID)
    ) %>%
    filter(!is.na(SC_g_cm2_20cm))%>%
    mutate(LFH=ifelse(LFH<0, NA, LFH)) %>%

    # coalesce the ph and clay columns (NFI plots are in a different column)
    mutate(ph_h2o = coalesce(ph_h2o.x, ph_h2o.y)) %>%
    mutate(clay_percent = coalesce(clay_percent.x, clay_percent.y))%>%
    mutate(
      ASPECT = as.factor(paste(ASPECT)),
      DRAIN = paste(DRAIN)
    ) %>%
    mutate(goodDRAIN = as.factor(ifelse(DRAIN == "2", 1,0))) %>%
    mutate(dist_wildfire = ifelse(is.na(dist_wildfire), dist_fire, dist_wildfire)) %>%
    mutate(
      #Convert to kg/m2
      SC_kg_m2_20cm      = SC_g_cm2_20cm * 10,
      OM_C_kg_m2         = OM_C_g_cm2 * 10,
      Wpres              = as.factor(ifelse(TW >0, 1,0)),
      forested1954       = as.factor(forested1954),
      forested           = as.factor(forested)
    ) %>%
    # Add Block and Group columns
    mutate(first_digit = str_extract(PlotID, "\\d"), # Extracts the first single digit found in the string
               Block = case_when(
                 first_digit == "1" ~ "1",
                 first_digit == "2" ~ "2",
                 first_digit == "3" ~ "3",
                 TRUE ~ "Other" # fallback if none match
               ),
           Block         = as.factor(Block),
           Group         = as.factor(paste(forested1954, forested, sep = ""))
             )

  # Add a grouping column for spatial variation (other than block)
  # West-most plots: 2013, 3013, 3113, 2113, 2112, 2111, 31132
  westplots=c(2013, 3013, 3113, 2113, 2112, 2111, 31132)

  plotdata_all<- plotdata_all%>%
    mutate(location = ifelse(PlotID%in%westplots, "W",
                             ifelse(Block==1, "N", "E")))

  # Clean up the columns and data:
  plotdata_all = plotdata_all  %>%
    # Convert to km:
    mutate(dist_clear = dist_clear/1000, dist_clear1954 = dist_clear1954/1000) %>%
    dplyr::select(PlotID, Block, Group, SC_kg_m2_20cm, OM_C_kg_m2, LFH, mean_pctC_20cm, dist_wildfire, dist_fire, forested, forested1954, dist_clear1954, dist_clear, clay_silt, clay_percent, sand_percent, perSW, StandType, elevation, ASPECT, DRAIN, goodDRAIN, MAT2000_2017, MAP2000_2017, TW, Wpres, location, total_BA, BA_SW, ph_h2o)

  return(plotdata_all)
}





# Produce standardized, correct, dataset:
clean_dataset <- function(datain,
                          formula_string) {

  form <- stats::as.formula(formula_string)

  # Response variable
  response_var <- all.vars(form[[2]])

  # Predictor variables appearing in the formula
  predictor_vars <- all.vars(
    stats::delete.response(stats::terms(form))
  )

  # Remove _sc suffix to get original variable names
  predictor_vars_orig <- sub("_sc$", "", predictor_vars)

  # Variables required for complete-case filtering
  vars_needed <- unique(c(response_var, predictor_vars_orig))

  # Check variables exist
  missing_vars <- setdiff(vars_needed, names(datain))
  if (length(missing_vars) > 0) {
    stop(
      "The following variables are not present in datain: ",
      paste(missing_vars, collapse = ", ")
    )
  }

  # Filter to complete cases
  dataout <- datain[
    stats::complete.cases(datain[, vars_needed, drop = FALSE]),
    ,
    drop = FALSE
  ]

  # Scale only numeric independent variables
  numeric_predictors <- predictor_vars_orig[
    sapply(dataout[predictor_vars_orig], is.numeric)
  ]

  for (v in numeric_predictors) {
    dataout[[paste0(v, "_sc")]] <- as.numeric(scale(dataout[[v]]))
  }

  return(dataout)
}

# ID uninformative variables:
get_uninformative_vars <- function(model) {

  cf <- if(class(model) == "glmmTMB"){
    stats::coef(summary(model))$cond
  }else{
    stats::coef(summary(model))
  }



  vars <- rownames(cf)
  est  <- cf[, 1]
  se   <- cf[, 2]

  vars[
    vars != "(Intercept)" &
      abs(est) < se
  ]
}


# Function to get metrics from a single model:
get_model_metrics <- function(model,
                              data,
                              response){

  data$pred <- predict(
    model,
    newdata = data,
    type = "response",
    allow.new.levels = TRUE
  )

  calc_fit_metrics(obs = data[[response]],
                   pred = data$pred)
}



make_model_plots <- function(modelin,
                             data,
                             ylab = "Response") {

  library(ggplot2)
  library(visreg)

  #------------------------------------------#
  # Response variable
  #------------------------------------------#

  response_var <- all.vars(formula(modelin))[1]

  #------------------------------------------#
  # Axis label lookup table
  #------------------------------------------#

  xlabels <- c(
    poorDRAIN        = "Poor Drainage",
    forested1954     = "Forested in 1953",
    Project          = "Project",
    ASPECT           = "Aspect",
    dist_wildfire_sc = "Distance to nearest wildfire (km)",
    dist_clear_sc    = "Distance to clearing (km)",
    clay_silt_sc     = "Clay and Silt (%)",
    clay_percent_sc     = "Clay (%)",
    BA_m2_ha_sc      = expression(Basal~Area~(m^2~ha^-1)),
    MAP2000_2017_sc  = "Total annual precip. (mm)",
    MAT2000_2017_sc  = "Mean annual temp. (°C)",
    pit              = "Bulk density method",
    ph_h2o_sc        = "pH",
    TW_sc            = expression(Earthworms~(m^-2)),
    perSW_sc         = "Conifer (%)"
  )

  #------------------------------------------#
  # Factor relabeling
  #------------------------------------------#

  factor_labels <- list(

    poorDRAIN = c(
      "0" = "No",
      "1" = "Yes"
    ),

    forested1954 = c(
      "0" = "No",
      "1" = "Yes"
    ),
    pit = c(
      "0" = "Core",
      "1" = "Pit & beads"
    ),

    Project = c(
      "ARF"   = "ARF",
      "NFI"   = "NFI",
      "Greta" = "G1",
      "EW"    = "G2",
      "PF"    = "G3"
    )
  )

  #------------------------------------------#
  # Predictor names
  #------------------------------------------#

  predictors <- attr(terms(modelin), "term.labels")

  #------------------------------------------#
  # Histogram of dependent variable
  #------------------------------------------#

  plots <- list(

    ggplot(data,
           aes(x = .data[[response_var]])) +
      geom_histogram() +
      labs(
        x = ylab,
        y = "Frequency"
      )
  )

  #------------------------------------------#
  # Predictor plots
  #------------------------------------------#

  for (v in predictors) {

    p <- visreg(modelin, v) +
      labs(
        x = if (v %in% names(xlabels)) xlabels[[v]] else v,
        y = ylab
      )

    if (v %in% names(factor_labels)) {

      p <- p +
        scale_x_discrete(
          labels = factor_labels[[v]]
        )
    }

    if (grepl("_sc$", v)) {

      original_var <- sub("_sc$", "", v)

      if (original_var %in% names(data)) {

        mu <- mean(data[[original_var]], na.rm = TRUE)
        sdv <- sd(data[[original_var]], na.rm = TRUE)

        p <- p +
          rescaled_x_axis(
            mu, sdv, digits = ifelse(original_var == "ph_h2o", 1, 0)
          )
      }
    }

    plots[[length(plots) + 1]] <- p
  }

  plots
}


calc_fit_metrics <- function(obs, pred){
  obs_pred_mod <- lm(
    obs ~ pred
  )

  tibble::tibble(
    RMSE = yardstick::rmse_vec(
      truth = obs,
      estimate = pred
    ),
    MAE = yardstick::mae_vec(
      truth = obs,
      estimate = pred
    ),
    RSQ = yardstick::rsq_vec(
      truth = obs,
      estimate = pred
    ),
    Bias = mean(pred - obs, na.rm = TRUE),
    Slope = coef(obs_pred_mod)[2],
    Intercept = coef(obs_pred_mod)[1],
    RSQ_cv =
      1 -
      sum(
        (obs - pred)^2,
        na.rm = TRUE
      ) /
      sum(
        (obs -
           mean(obs,
                na.rm = TRUE))^2,
        na.rm = TRUE
      )
  )
}


# Function to extract the model results for a table:
extract_model <- function(model, name) {

  broom.mixed::tidy(
    model,
    effects = "fixed",
    conf.int = TRUE
  ) %>%
    dplyr::mutate(
      psymbol = dplyr::case_when(
        p.value < 0.001 ~ "***",
        p.value < 0.01 ~ "**",
        p.value < 0.05 ~ "*",
        TRUE ~ sprintf("%.3s", " ")
      )) %>%
    dplyr::mutate(
      Model = name,
      Effect = sprintf(
        "%.3f (%.3f, %.3f) %.3s",
        estimate,
        conf.low,
        conf.high,
        psymbol
      ),
      p = dplyr::case_when(
        p.value < 0.001 ~ "<0.001",
        TRUE ~ sprintf("%.3f", p.value)
      )
    ) %>%
    dplyr::select(Model, term, Effect)
}

obs_pred_plot <- function(data, observed, predicted) {

  observed <- rlang::enquo(observed)
  predicted <- rlang::enquo(predicted)

  tmp <- data %>%
    dplyr::select(
      obs = !!observed,
      pred = !!predicted
    ) %>%
    tidyr::drop_na()

  # Statistics
  mod <- stats::lm(obs ~ pred, data = tmp)

  r2 <- summary(mod)$r.squared
  rmse <- sqrt(mean(stats::residuals(mod)^2))
  slope <- stats::coef(mod)[2]
  intercept <- stats::coef(mod)[1]

  # Common axis limits
  lims <- range(c(0, tmp$obs, tmp$pred), na.rm = TRUE)

  ggplot2::ggplot(tmp, ggplot2::aes(x = pred, y = obs)) +
    ggplot2::geom_point(size = 2, alpha = 0.7) +
    ggplot2::geom_abline(
      slope = 1,
      intercept = 0,
      linetype = "dashed",
      colour = "red"
    ) +
    ggplot2::coord_equal(xlim = lims, ylim = lims) +
    ggplot2::annotate(
      "text",
      x = lims[1] + 0.02 * diff(lims),
      y = lims[2] - 0.02 * diff(lims),
      hjust = 0,
      vjust = 1,
      label = paste0(
        "R² = ", round(r2, 3), "\n",
        "RMSE = ", round(rmse, 2), "\n",
        "Slope = ", round(slope, 3), "\n",
        "Intercept = ", round(intercept, 3)
      )
    ) +
    ggplot2::labs(
      x = expression("Predicted SOC (" * kg ~ m^-2 * ")"),
      y = expression("Observed SOC (" * kg ~ m^-2 * ")")
    ) +
    ggplot2::theme_classic()
}


# Rescale the x axis for partial plot figures:
rescaled_x_axis <- function(mean, sd, digits = 0, n = 5) {

  local_mean <- mean
  local_sd <- sd
  local_digits <- digits
  local_n <- n

  scale_x_continuous(
    breaks = function(x) {

      pretty_orig <- pretty(
        x * local_sd + local_mean,
        n = local_n
      )

      (pretty_orig - local_mean) / local_sd
    },
    labels = function(x) {
      round(
        x * local_sd + local_mean,
        local_digits
      )
    }
  )
}

predict_effect <- function(model,
                           data,
                           variable,
                           delta = 1,
                           re.form = NA,
                           factor_ref = c("mode", "first")) {

  factor_ref <- match.arg(factor_ref)

  # Build single reference row
  newdata1 <- lapply(data, function(x) {

    if (is.numeric(x)) {

      mean(x, na.rm = TRUE)

    } else if (is.factor(x)) {

      if (factor_ref == "first") {

        factor(levels(x)[1],
               levels = levels(x))

      } else {

        lev <- names(sort(table(x), decreasing = TRUE))[1]

        factor(lev, levels = levels(x))
      }

    } else if (is.character(x)) {

      names(sort(table(x), decreasing = TRUE))[1]

    } else {

      x[1]
    }

  })

  newdata1 <- as.data.frame(newdata1)
  newdata2 <- newdata1

  # ------------------------------------------ #
  # Apply change to focal variable
  # delta is always interpreted in ORIGINAL units
  # ------------------------------------------ #

  if (grepl("_sc$", variable)) {

    raw_var <- sub("_sc$", "", variable)

    if (raw_var %in% names(data)) {

      sd_raw <- sd(data[[raw_var]], na.rm = TRUE)

      newdata2[[variable]] <-
        newdata2[[variable]] + delta / sd_raw

    } else {

      warning(
        paste0(
          "Original variable '",
          raw_var,
          "' not found. Treating delta as scaled units."
        )
      )

      newdata2[[variable]] <-
        newdata2[[variable]] + delta
    }

  } else {

    newdata2[[variable]] <-
      newdata2[[variable]] + delta
  }

  pred1 <- predict(
    model,
    newdata = newdata1,
    type = "response",
    re.form = re.form
  )

  pred2 <- predict(
    model,
    newdata = newdata2,
    type = "response",
    re.form = re.form
  )

  tibble::tibble(
    variable = variable,
    delta = delta,
    baseline_prediction = pred1,
    new_prediction = pred2,
    absolute_change = pred2 - pred1,
    percent_change = 100 * (pred2 / pred1 - 1)
  )
}


predict_factor_effect <- function(model,
                                  data,
                                  variable,
                                  from,
                                  to,
                                  re.form = NA) {

  # reference row
  newdata1 <- data[1, , drop = FALSE]

  for(v in names(data)) {

    if(is.numeric(data[[v]]))
      newdata1[[v]] <- mean(data[[v]], na.rm = TRUE)

    if(is.factor(data[[v]]))
      newdata1[[v]] <- factor(
        names(sort(table(data[[v]]), decreasing = TRUE))[1],
        levels = levels(data[[v]])
      )
  }

  newdata2 <- newdata1

  newdata1[[variable]] <- factor(
    from,
    levels = levels(factor(data[[variable]]))
  )

  newdata2[[variable]] <- factor(
    to,
    levels = levels(factor(data[[variable]]))
  )

  p1 <- predict(
    model,
    newdata = newdata1,
    type = "response",
    re.form = re.form
  )

  p2 <- predict(
    model,
    newdata = newdata2,
    type = "response",
    re.form = re.form
  )

  tibble(
    variable = variable,
    from = from,
    to = to,
    baseline_prediction = p1,
    new_prediction = p2,
    absolute_change = p2 - p1,
    percent_change = 100 * (p2 / p1 - 1)
  )
}

run_all_effects <- function(model,
                            data = NULL,
                            delta = 1,
                            delta_numeric = NULL,
                            factor_mode = c("reference", "all"),
                            re.form = NA) {

  if (is.null(data)) {
    data <- get_model_data(model)
  }

  factor_mode <- match.arg(factor_mode)

  is_binary_numeric <- function(x) {

    is.numeric(x) &&
      identical(
        sort(unique(stats::na.omit(x))),
        c(0, 1)
      )
  }

  vars <- attr(stats::terms(model), "term.labels")
  vars <- vars[vars %in% names(data)]

  results <- list()

  for (v in vars) {

    # ========================================== #
    # Binary numeric variables (0/1)
    # ========================================== #

    if (is_binary_numeric(data[[v]])) {

      tmp <- predict_factor_effect(
        model = model,
        data = data,
        variable = v,
        from = 0,
        to = 1,
        re.form = re.form
      )

      tmp$from <- "No"
      tmp$to <- "Yes"

      results[[v]] <- tmp

      next
    }

    # ========================================== #
    # Continuous variables
    # ========================================== #

    if (is.numeric(data[[v]])) {

      this_delta <- delta

      if (!is.null(delta_numeric) &&
          v %in% names(delta_numeric)) {

        this_delta <- delta_numeric[[v]]
      }

      results[[v]] <- predict_effect(
        model = model,
        data = data,
        variable = v,
        delta = this_delta,
        re.form = re.form
      )

      next
    }

    # ========================================== #
    # Factors
    # ========================================== #

    if (is.factor(data[[v]])) {

      levs <- levels(data[[v]])

      if (length(levs) == 2) {

        results[[v]] <- predict_factor_effect(
          model = model,
          data = data,
          variable = v,
          from = levs[1],
          to = levs[2],
          re.form = re.form
        )

      } else if (length(levs) > 2) {

        if (factor_mode == "reference") {

          ref <- levs[1]

          results[[v]] <- purrr::map_dfr(
            setdiff(levs, ref),
            function(x) {

              predict_factor_effect(
                model = model,
                data = data,
                variable = v,
                from = ref,
                to = x,
                re.form = re.form
              )
            }
          )

        } else {

          pairs <- combn(
            levs,
            2,
            simplify = FALSE
          )

          results[[v]] <- purrr::map_dfr(
            pairs,
            function(x) {

              predict_factor_effect(
                model = model,
                data = data,
                variable = v,
                from = x[1],
                to = x[2],
                re.form = re.form
              )
            }
          )
        }
      }
    }
  }

  dplyr::bind_rows(results)
}

check_model_function <- function(model, tile = FALSE, indplots = FALSE){

  mdata <- get_model_data(model)

  print(summary(model))
  print(r.squaredGLMM(model))

  print(performance::check_singularity(model))
  print(performance::check_convergence(model))
  print(performance::check_collinearity(model))

  simres1 <- simulateResiduals(model, n = 2000)

  par(mfrow = c(1,1))
  testResiduals(simres1)
  testQuantiles(simres1)

  if(indplots){
    vars <- attr(terms(model), "term.labels")
    vars <- vars[vars %in% names(mdata)]

    if(tile) par(mfrow = c(3, ceiling(length(vars)/3)))

    for (v in vars) {
      plotResiduals(
        simres1,
        form = mdata[[v]],
        main = v
      )
    }
  }
}

get_model_data <- function(model) {

  tryCatch(
    model.frame(model),
    error = function(e) {

      dat_name <- as.character(model$call$data)

      if(length(dat_name))
        eval(model$call$data, parent.frame())
      else
        stop("Could not extract model data.")
    }
  )
}

cv_fun <- function(split, response, indvar, mtype = "glm") {

  train <- analysis(split)
  test  <- assessment(split)

  mod <- if(mtype == "glm"){
    glmmTMB(as.formula(
      paste(response, "~", indvar)
    ),
    data = train,
    family = Gamma(link = "log"),
    na.action = "na.fail")
  }else{
    lm(as.formula(
      paste(response, "~", indvar)
    ),
    data = train,
    na.action = "na.fail")
  }


  pred <- predict(
    mod,
    newdata = test,
    type = "response"
  )

  obs <- test[[response]]

  calc_fit_metrics(obs = obs,
                   pred = pred)
}
