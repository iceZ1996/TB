
# ============================================================
# 说明：
# 本脚本为论文相关统计分析与绘图代码。所用数据、数据处理
# 流程、统计分析方法、降维策略及参数选择均以论文正文所述
# 的材料与方法（Materials and Methods）为准。
# 代码中涉及的具体参数可根据实际数据特征及分析需要进行
# 合理调整，但不改变论文所采用的核心分析方法及统计原则。
# ============================================================
options(stringsAsFactors = FALSE)



library(randomForest)
library(ggplot2)


output_dir <- "RandomForest_Final_Results"

if (!dir.exists(output_dir)) {
  dir.create(output_dir)
}




otu_file <- "otu_table(2).txt"
group_file <- "group(2).txt"

if (!file.exists(otu_file)) {
  message("Please select otu_table(2)(2).txt")
  otu_file <- file.choose()
}

if (!file.exists(group_file)) {
  message("Please select group(2)(2).txt")
  group_file <- file.choose()
}

otu <- read.delim(
  otu_file,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

group <- read.delim(
  group_file,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

stopifnot("ID" %in% colnames(otu))

stopifnot(
  all(c("samples", "groups") %in% colnames(group))
)

stopifnot(!anyDuplicated(otu$ID))
stopifnot(!anyDuplicated(group$samples))

sample_names <- setdiff(
  colnames(otu),
  "ID"
)

# Convert abundance data to numeric
otu[, sample_names] <- lapply(
  otu[, sample_names, drop = FALSE],
  function(x) as.numeric(as.character(x))
)

if (anyNA(otu[, sample_names])) {
  stop("Missing or non-numeric values detected.")
}

if (any(as.matrix(otu[, sample_names]) < 0)) {
  stop("Negative ASV abundance detected.")
}

# Match sample order
if (!setequal(sample_names, group$samples)) {
  stop("Sample names do not match between input files.")
}

group <- group[
  match(sample_names, group$samples),
  ,
  drop = FALSE
]

stopifnot(
  identical(sample_names, group$samples)
)


X <- t(
  as.matrix(
    otu[, sample_names, drop = FALSE]
  )
)

colnames(X) <- make.unique(as.character(otu$ID))

rownames(X) <- sample_names

storage.mode(X) <- "numeric"


class_levels <- c(
  "BN0",
  "BN168",
  "BN312",
  "SN0",
  "SN168",
  "SN312"
)

Y <- factor(
  group$groups,
  levels = class_levels
)

if (anyNA(Y)) {
  stop("Unexpected sample group labels.")
}

if (nrow(X) != 30) {
  stop("The number of samples is not 30.")
}

cat("\nData imported successfully.\n")
cat("Samples:", nrow(X), "\n")
cat("ASVs:", ncol(X), "\n")
cat("Groups:", nlevels(Y), "\n")




site <- ifelse(
  grepl("^B", sample_names),
  "Black",
  ifelse(
    grepl("^S", sample_names),
    "Sandy",
    NA
  )
)

replicate_id <- sub(
  ".*_",
  "",
  sample_names
)

if (anyNA(site)) {
  stop("Cannot identify soil site from sample names.")
}

if (any(!replicate_id %in% as.character(1:5))) {
  stop("Unexpected block numbering.")
}

Block <- factor(
  paste(site, replicate_id, sep = "_")
)

names(Block) <- sample_names


block_check <- data.frame(
  Sample = sample_names,
  Group = as.character(Y),
  Block = as.character(Block)
)

if (length(unique(Block)) != 10) {
  stop("Expected 10 independent blocks.")
}

for (b in levels(Block)) {
  
  current_groups <- as.character(
    Y[Block == b]
  )
  
  expected_groups <- if (grepl("^Black", b)) {
    c("BN0", "BN168", "BN312")
  } else {
    c("SN0", "SN168", "SN312")
  }
  
  if (
    length(current_groups) != 3 ||
    !setequal(current_groups, expected_groups)
  ) {
    stop(paste("Block structure error:", b))
  }
}


output_dir <- "RandomForest_Final_Results"


if (!dir.exists(output_dir)) {
  dir.create(output_dir)
}

write.csv(
  block_check,
  file.path(output_dir, "00_Block_structure.csv"),
  row.names = FALSE
)

cat("Independent blocks:", length(unique(Block)), "\n")




screen_features <- function(x, top_n = 2000) {
  
  vars <- apply(x, 2, var)
  
  vars[!is.finite(vars)] <- 0
  
  vars <- vars[vars > 0]
  
  if (length(vars) == 0) {
    stop("No non-zero-variance ASVs.")
  }
  
  ranked <- names(
    sort(vars, decreasing = TRUE)
  )
  
  head(
    ranked,
    min(top_n, length(ranked))
  )
}




rank_features <- function(
    x_train,
    y_train,
    top_n = 2000,
    ntree = 500,
    seed = 123
) {
  
  set.seed(seed)
  
  selected <- screen_features(
    x_train,
    top_n
  )
  
  x_screen <- x_train[
    ,
    selected,
    drop = FALSE
  ]
  
  rf <- randomForest::randomForest(
    x = x_screen,
    y = factor(y_train),
    ntree = ntree,
    importance = TRUE
  )
  

  importance_matrix <- rf$importance
  
  if (
    is.null(dim(importance_matrix)) ||
    !("MeanDecreaseAccuracy" %in%
      colnames(importance_matrix))
  ) {
    stop("MDA importance could not be extracted.")
  }
  
  mda <- importance_matrix[
    ,
    "MeanDecreaseAccuracy"
  ]
  
  importance_table <- data.frame(
    ASV = rownames(importance_matrix),
    MDA = as.numeric(mda)
  )
  
  importance_table <- importance_table[
    order(
      importance_table$MDA,
      decreasing = TRUE
    ),
    ,
    drop = FALSE
  ]
  
  rownames(importance_table) <- NULL
  
  list(
    model = rf,
    ranking = importance_table,
    features = selected
  )
}




predict_rf <- function(
    x_train,
    y_train,
    x_test,
    features,
    ntree = 500,
    seed = 123
) {
  
  features <- intersect(
    features,
    colnames(x_train)
  )
  
  if (length(features) == 0) {
    stop("No selected features available.")
  }
  
  set.seed(seed)
  
  rf <- randomForest::randomForest(
    x = x_train[
      ,
      features,
      drop = FALSE
    ],
    y = factor(y_train),
    ntree = ntree
  )
  
  prediction <- stats::predict(
    rf,
    newdata = x_test[
      ,
      features,
      drop = FALSE
    ]
  )
  
  as.character(prediction)
}




calculate_accuracy <- function(
    observed,
    predicted
) {
  
  mean(
    as.character(observed) ==
      as.character(predicted)
  )
}



calculate_macroF1 <- function(
    observed,
    predicted,
    class_levels
) {
  
  observed <- factor(
    observed,
    levels = class_levels
  )
  
  predicted <- factor(
    predicted,
    levels = class_levels
  )
  
  f1_values <- sapply(
    class_levels,
    function(cl) {
      
      TP <- sum(
        observed == cl &
          predicted == cl
      )
      
      FP <- sum(
        observed != cl &
          predicted == cl
      )
      
      FN <- sum(
        observed == cl &
          predicted != cl
      )
      
      precision <- ifelse(
        TP + FP == 0,
        0,
        TP / (TP + FP)
      )
      
      recall <- ifelse(
        TP + FN == 0,
        0,
        TP / (TP + FN)
      )
      
      ifelse(
        precision + recall == 0,
        0,
        2 * precision * recall /
          (precision + recall)
      )
    }
  )
  
  mean(f1_values)
}




cat("\nStep 1: Initial Random Forest model...\n")


initial_features <- screen_features(
  X,
  top_n = 2000
)

X_initial <- X[
  ,
  initial_features,
  drop = FALSE
]



rf_initial <- randomForest::randomForest(
  x = X_initial,
  y = Y,
  ntree = 500,
  importance = TRUE
)


OOB_error <- rf_initial$err.rate[
  rf_initial$ntree,
  "OOB"
]

OOB_accuracy <- 1 - OOB_error

OOB_results <- data.frame(
  OOB_error = OOB_error,
  OOB_accuracy = OOB_accuracy,
  ntree = rf_initial$ntree,
  mtry = rf_initial$mtry
)

write.csv(
  OOB_results,
  file.path(output_dir, "01_OOB_performance.csv"),
  row.names = FALSE
)


initial_importance <- rf_initial$importance

MDA_results <- data.frame(
  ASV = rownames(initial_importance),
  MDA = as.numeric(
    initial_importance[, "MeanDecreaseAccuracy"]
  )
)

MDA_results <- MDA_results[
  order(MDA_results$MDA, decreasing = TRUE),
  ,
  drop = FALSE
]

rownames(MDA_results) <- NULL

write.csv(
  MDA_results,
  file.path(output_dir, "02_Initial_MDA_ranking.csv"),
  row.names = FALSE
)

cat("OOB error:", OOB_error, "\n")
cat("OOB accuracy:", OOB_accuracy, "\n")




cat("\nStep 2: rfcv feature-number selection...\n")

set.seed(20261202)



rfcv_result <- randomForest::rfcv(
  trainx = X_initial,
  trainy = Y,
  cv.fold = 5,
  step = 0.2,
  scale = "log",
  ntree = 500
)

rfcv_results <- data.frame(
  Number_of_ASVs = as.numeric(
    names(rfcv_result$error.cv)
  ),
  CV_error = as.numeric(
    rfcv_result$error.cv
  )
)

rfcv_results <- rfcv_results[
  order(rfcv_results$Number_of_ASVs),
  ,
  drop = FALSE
]

write.csv(
  rfcv_results,
  file.path(output_dir, "03_rfcv_error_curve.csv"),
  row.names = FALSE
)


p_rfcv <- ggplot(
  rfcv_results,
  aes(
    x = Number_of_ASVs,
    y = CV_error
  )
) +
  geom_line() +
  geom_point(size = 2) +
  scale_x_log10() +
  theme_classic() +
  labs(
    x = "Number of ASVs",
    y = "Cross-validation error",
    title = "Random Forest feature-number selection"
  )

ggsave(
  file.path(output_dir, "03_rfcv_error_curve.png"),
  p_rfcv,
  width = 7,
  height = 5,
  dpi = 300
)


optimal_n <- rfcv_results$Number_of_ASVs[
  which.min(rfcv_results$CV_error)
]

cat(
  "Optimal feature number according to rfcv():",
  optimal_n,
  "\n"
)


if (optimal_n != 80) {
  warning(
    "The current rfcv() result is not 80. ",
    "Please inspect the error curve before reporting ",
    "80 as the optimal feature number."
  )
}




cat("\nStep 3: Block-based nested cross-validation...\n")


candidate_k <- c(
  10, 20, 40, 60, 80, 100
)

block_ids <- levels(Block)



outer_predictions <- data.frame()

inner_results_all <- data.frame()

outer_selected_features <- list()

optimal_k_by_fold <- data.frame()



for (o in seq_along(block_ids)) {
  
  test_block <- block_ids[o]
  
  cat(
    "\n====================================\n",
    "Outer fold: ", o, "/", length(block_ids),
    "\nTest block: ", test_block,
    "\n====================================\n",
    sep = ""
  )
  
  # Outer test set
  test_idx <- which(
    as.character(Block) == test_block
  )
  
  # Outer training set
  train_idx <- which(
    as.character(Block) != test_block
  )
  
  X_train_outer <- X[
    train_idx,
    ,
    drop = FALSE
  ]
  
  Y_train_outer <- droplevels(
    Y[train_idx]
  )
  
  X_test_outer <- X[
    test_idx,
    ,
    drop = FALSE
  ]
  
  Y_test_outer <- Y[test_idx]
 
  inner_blocks <- unique(
    as.character(Block[train_idx])
  )
  
 
  inner_metrics <- data.frame()
  
  
 
  
  for (k in candidate_k) {
    
    inner_observed <- character()
    
    inner_predicted <- character()
    
    for (j in seq_along(inner_blocks)) {
      
      validation_block <- inner_blocks[j]
      
      
      inner_train_idx <- which(
        as.character(Block[train_idx]) !=
          validation_block
      )
      
      
      inner_validation_idx <- which(
        as.character(Block[train_idx]) ==
          validation_block
      )
      
      X_inner_train <- X_train_outer[
        inner_train_idx,
        ,
        drop = FALSE
      ]
      
      Y_inner_train <- droplevels(
        Y_train_outer[inner_train_idx]
      )
      
      X_inner_validation <- X_train_outer[
        inner_validation_idx,
        ,
        drop = FALSE
      ]
      
      Y_inner_validation <- Y_train_outer[
        inner_validation_idx
      ]
      
      
      
      
      ranking_inner <- rank_features(
        x_train = X_inner_train,
        y_train = Y_inner_train,
        top_n = 2000,
        ntree = 500,
        seed = 10000 + o * 100 + j
      )
      
      selected_inner <- head(
        ranking_inner$ranking$ASV,
        min(
          k,
          nrow(ranking_inner$ranking)
        )
      )
      
      
     
      prediction_inner <- predict_rf(
        x_train = X_inner_train,
        y_train = Y_inner_train,
        x_test = X_inner_validation,
        features = selected_inner,
        ntree = 500,
        seed = 20000 + o * 100 + j
      )
      
      inner_observed <- c(
        inner_observed,
        as.character(Y_inner_validation)
      )
      
      inner_predicted <- c(
        inner_predicted,
        prediction_inner
      )
    }
    
    

    current_accuracy <- calculate_accuracy(
      inner_observed,
      inner_predicted
    )
    
    current_macroF1 <- calculate_macroF1(
      inner_observed,
      inner_predicted,
      class_levels
    )
    
    inner_metrics <- rbind(
      inner_metrics,
      data.frame(
        Outer_fold = o,
        Test_block = test_block,
        Number_of_ASVs = k,
        Accuracy = current_accuracy,
        Macro_F1 = current_macroF1
      )
    )
  }
  
  
  
  
  inner_metrics <- inner_metrics[
    order(
      -inner_metrics$Macro_F1,
      -inner_metrics$Accuracy,
      inner_metrics$Number_of_ASVs
    ),
    ,
    drop = FALSE
  ]
  
  best_k <- inner_metrics$Number_of_ASVs[1]
  
  inner_results_all <- rbind(
    inner_results_all,
    inner_metrics
  )
  
  optimal_k_by_fold <- rbind(
    optimal_k_by_fold,
    data.frame(
      BlockID = test_block,
      Optimal_ASV_number = best_k
    )
  )
  
  cat(
    "Selected feature number:",
    best_k,
    "\n"
  )
  
 
  
  ranking_outer <- rank_features(
    x_train = X_train_outer,
    y_train = Y_train_outer,
    top_n = 2000,
    ntree = 500,
    seed = 30000 + o
  )
  
  selected_outer <- head(
    ranking_outer$ranking$ASV,
    min(
      best_k,
      nrow(ranking_outer$ranking)
    )
  )
  
  outer_selected_features[[test_block]] <- selected_outer
  
  
 
  
  prediction_outer <- predict_rf(
    x_train = X_train_outer,
    y_train = Y_train_outer,
    x_test = X_test_outer,
    features = selected_outer,
    ntree = 500,
    seed = 40000 + o
  )
  
  
  
  current_outer_prediction <- data.frame(
    Sample = rownames(X_test_outer),
    Block = test_block,
    Observed = as.character(Y_test_outer),
    Predicted = prediction_outer,
    Selected_ASVs = best_k
  )
  
 
  outer_predictions <- rbind(
    outer_predictions,
    current_outer_prediction
  )
  
  cat(
    "Completed outer fold:",
    o,
    "\n"
  )
}




cat("\nChecking outer predictions...\n")

if (nrow(outer_predictions) != 30) {
  stop(
    paste(
      "Expected 30 predictions, but found",
      nrow(outer_predictions),
      ". Do not use these results."
    )
  )
}

if (anyDuplicated(outer_predictions$Sample)) {
  stop(
    "Duplicated sample predictions detected."
  )
}

if (
  !setequal(
    outer_predictions$Sample,
    sample_names
  )
) {
  stop(
    "Some samples are missing from outer predictions."
  )
}

cat("Verification passed: 30 unique samples predicted once.\n")




outer_predictions$Observed <- factor(
  outer_predictions$Observed,
  levels = class_levels
)

outer_predictions$Predicted <- factor(
  outer_predictions$Predicted,
  levels = class_levels
)


confusion_matrix <- table(
  Observed = outer_predictions$Observed,
  Predicted = outer_predictions$Predicted
)


outer_accuracy <- calculate_accuracy(
  outer_predictions$Observed,
  outer_predictions$Predicted
)


outer_macroF1 <- calculate_macroF1(
  outer_predictions$Observed,
  outer_predictions$Predicted,
  class_levels
)

outer_performance <- data.frame(
  Samples = nrow(outer_predictions),
  Independent_blocks = length(block_ids),
  Accuracy = outer_accuracy,
  Macro_F1 = outer_macroF1
)


write.csv(
  outer_predictions,
  file.path(output_dir, "04_Outer_CV_predictions.csv"),
  row.names = FALSE
)

write.csv(
  as.data.frame.matrix(confusion_matrix),
  file.path(output_dir, "05_Outer_CV_confusion_matrix.csv")
)

write.csv(
  outer_performance,
  file.path(output_dir, "06_Outer_CV_performance.csv"),
  row.names = FALSE
)

write.csv(
  inner_results_all,
  file.path(output_dir, "07_Inner_CV_results.csv"),
  row.names = FALSE
)

write.csv(
  optimal_k_by_fold,
  file.path(output_dir, "08_Optimal_ASV_number_by_fold.csv"),
  row.names = FALSE
)




class_performance <- data.frame()

for (cl in class_levels) {
  
  TP <- sum(
    outer_predictions$Observed == cl &
      outer_predictions$Predicted == cl
  )
  
  FP <- sum(
    outer_predictions$Observed != cl &
      outer_predictions$Predicted == cl
  )
  
  FN <- sum(
    outer_predictions$Observed == cl &
      outer_predictions$Predicted != cl
  )
  
  precision <- ifelse(
    TP + FP == 0,
    0,
    TP / (TP + FP)
  )
  
  recall <- ifelse(
    TP + FN == 0,
    0,
    TP / (TP + FN)
  )
  
  F1 <- ifelse(
    precision + recall == 0,
    0,
    2 * precision * recall /
      (precision + recall)
  )
  
  class_performance <- rbind(
    class_performance,
    data.frame(
      Group = cl,
      Precision = precision,
      Recall = recall,
      F1 = F1
    )
  )
}

write.csv(
  class_performance,
  file.path(output_dir, "09_Class_specific_performance.csv"),
  row.names = FALSE
)




all_selected_features <- unlist(
  outer_selected_features,
  use.names = FALSE
)

selection_frequency <- sort(
  table(all_selected_features),
  decreasing = TRUE
)

selection_frequency_results <- data.frame(
  ASV = names(selection_frequency),
  Selected_outer_folds = as.integer(
    selection_frequency
  ),
  Selection_frequency = as.integer(
    selection_frequency
  ) / length(block_ids)
)

write.csv(
  selection_frequency_results,
  file.path(output_dir, "10_ASV_selection_stability.csv"),
  row.names = FALSE
)




cat("\nStep 4: Final biomarker identification...\n")



final_ranking <- rank_features(
  x_train = X,
  y_train = Y,
  top_n = 2000,
  ntree = 500,
  seed = 20261202
)

final_MDA <- final_ranking$ranking

write.csv(
  final_MDA,
  file.path(output_dir, "11_Final_full_data_MDA_ranking.csv"),
  row.names = FALSE
)




final_n <- optimal_n

if (final_n != 80) {
  
  stop(
    paste0(
      "The current rfcv() curve selected ",
      final_n,
      " ASVs rather than 80. ",
      "Please inspect the curve and original settings. ",
      "The script will not falsely label this result as 80."
    )
  )
}

if (nrow(final_MDA) < final_n) {
  stop("Insufficient ASVs for final biomarker selection.")
}

final_biomarkers <- head(
  final_MDA,
  final_n
)

final_biomarkers$Rank <- seq_len(
  nrow(final_biomarkers)
)

final_biomarkers <- final_biomarkers[
  ,
  c("Rank", "ASV", "MDA"),
  drop = FALSE
]

write.csv(
  final_biomarkers,
  file.path(output_dir, "12_Final_80_ASV_biomarkers.csv"),
  row.names = FALSE
)




selected_abundance <- otu[
  match(
    final_biomarkers$ASV,
    otu$ID
  ),
  ,
  drop = FALSE
]

write.csv(
  selected_abundance,
  file.path(output_dir, "13_Final_80_ASV_abundance.csv"),
  row.names = FALSE
)




p_MDA <- ggplot(
  final_biomarkers,
  aes(
    x = reorder(ASV, MDA),
    y = MDA
  )
) +
  geom_col() +
  coord_flip() +
  theme_classic() +
  labs(
    x = "ASV",
    y = "Mean Decrease Accuracy (MDA)",
    title = "Top 80 ASV biomarkers"
  )

ggsave(
  file.path(output_dir, "14_Final_80_ASV_MDA.png"),
  p_MDA,
  width = 8,
  height = 12,
  dpi = 300
)




software_info <- c(
  paste("R version:", R.version.string),
  paste(
    "randomForest version:",
    as.character(packageVersion("randomForest"))
  ),
  paste(
    "ggplot2 version:",
    as.character(packageVersion("ggplot2"))
  ),
  "Number of samples: 30",
  "Number of independent blocks: 10",
  "Number of classification groups: 6",
  "Number of trees: 500",
  "Variance screening: Top 2000 ASVs",
  "Outer CV: 10-fold leave-one-block-out",
  "Inner CV: 9-fold leave-one-block-out",
  "Candidate features: 10, 20, 40, 60, 80, 100",
  paste("rfcv optimal feature number:", optimal_n),
  paste("Outer CV Accuracy:", outer_accuracy),
  paste("Outer CV Macro-F1:", outer_macroF1),
  paste("OOB error:", OOB_error),
  paste("OOB accuracy:", OOB_accuracy)
)

writeLines(
  software_info,
  file.path(output_dir, "15_Analysis_summary.txt")
)

capture.output(
  sessionInfo(),
  file = file.path(output_dir, "16_SessionInfo.txt")
)




cat("\n")
cat("============================================\n")
cat("RANDOM FOREST ANALYSIS COMPLETED\n")
cat("============================================\n")

cat("Samples:", nrow(X), "\n")
cat("ASVs:", ncol(X), "\n")
cat("Independent blocks:", length(block_ids), "\n")

cat("\nInitial RF model:\n")
cat("OOB error:", round(OOB_error, 4), "\n")
cat("OOB accuracy:", round(OOB_accuracy, 4), "\n")

cat("\nrfcv feature selection:\n")
cat("Optimal ASV number:", optimal_n, "\n")

cat("\nNested cross-validation:\n")
cat("Outer CV predictions:", nrow(outer_predictions), "\n")
cat("Unique predicted samples:",
    length(unique(outer_predictions$Sample)), "\n")
cat("Accuracy:", round(outer_accuracy, 4), "\n")
cat("Macro-F1:", round(outer_macroF1, 4), "\n")

cat("\nFinal biomarkers:", final_n, "\n")

cat("\nAll results saved in:\n")
cat(normalizePath(output_dir), "\n")

cat("============================================\n")