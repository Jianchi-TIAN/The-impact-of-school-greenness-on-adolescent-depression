# School greenness and adolescent depressive symptoms
# 01. Configuration and packages -----------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
input_file <- if (length(args) >= 1L) args[1L] else "data/analysis_input.rds"
region_t_test_var_equal <- FALSE
set.seed(20261127)
options(contrasts = c("contr.treatment", "contr.poly"))
required_packages <- c("dplyr", "ggplot2", "WeightIt", "cobalt", "MuMIn",
                       "rms", "emmeans", "tableone", "psych", "patchwork",
                       "performance")
available <- vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
if (!all(available)) stop("Install required packages: ",
                          paste(required_packages[!available], collapse = ", "))
library(dplyr)
library(ggplot2)
library(rms)
library(patchwork)

# 02. Read final analytical data  ----------------------------
if (!file.exists(input_file)) stop("Missing final analytical data bundle: ", input_file,
                                 ". See DATA_REQUIREMENTS.md; no raw data are read.")
analysis_input <- readRDS(input_file)
required_objects <- c("source_sample", "main100", "main500", "main1000",
                      "full27_100", "full27_500", "full27_1000",
                      "region100", "region500", "region1000")
if (!is.list(analysis_input) || !all(required_objects %in% names(analysis_input))) {
  stop("analysis_input.rds must contain: ", paste(required_objects, collapse = ", "))
}
source_sample <- analysis_input$source_sample
main100 <- analysis_input$main100
main500 <- analysis_input$main500
main1000 <- analysis_input$main1000
full27_100 <- analysis_input$full27_100
full27_500 <- analysis_input$full27_500
full27_1000 <- analysis_input$full27_1000
region100 <- analysis_input$region100
region500 <- analysis_input$region500
region1000 <- analysis_input$region1000

covariates <- c("age", "gender", "Urban", "fam_parent_relation", "fam_econ_status",
                "fam_father_relation", "fam_mother_relation", "risk_selfharm_history",
                "risk_family_suicide", "risk_family_mental", "risk_self_mental",
                "life_family_conflict", "life_parent_abuse", "life_family_separation",
                "life_school_dislike", "life_school_bullying", "life_academic_stress")
age_levels <- c("Early adolescence(10-13)", "Middle adolescence(14-17)",
                "Late adolescence(18-20)")
buffer_levels <- c("100 m", "500 m", "1,000 m")
# Use the full 27-item order for consistent numbering in both samples.
cdi22_items <- paste0("CDI", setdiff(1:27, c(2, 10, 11, 14, 24)))
cdi27_items <- paste0("CDI", 1:27)

# 03. Result-formatting helpers (no analytical model is fitted inside these helpers) ----
check_frame <- function(dat, exposure, weight, items, label, full27 = FALSE) {
  needed <- unique(c("CDI_total", exposure, covariates, "NS", "school_id",
                     "age_group", "fam_econ_status_score", weight, items,
                     if (!full27) "CDI_group" else "depression"))
  absent <- setdiff(needed, names(dat))
  if (length(absent)) stop(label, ": missing final columns: ", paste(absent, collapse=", "))
  if (!is.data.frame(dat) || inherits(dat, "data.table"))
    stop(label, ": supply a base data.frame or tibble, not a data.table.")
  fitted_columns <- unique(c("CDI_total", exposure, covariates, "NS", "school_id", "age_group", "fam_econ_status_score", weight))
  if (anyNA(dat[fitted_columns])) stop(label, ": analysis-ready model columns contain NA; clean upstream.")
  if (!is.numeric(dat[[exposure]]) || any(!is.finite(dat[[exposure]]))) stop(label, ": exposure must be finite numeric.")
  if (!is.numeric(dat[[weight]]) || any(!is.finite(dat[[weight]])) || any(dat[[weight]] <= 0))
    stop(label, ": final weights must be positive and finite.")
  if (!identical(levels(dat$age_group), age_levels)) stop(label, ": incorrect age_group factor levels.")
  if (!identical(levels(dat$NS), c("North", "South"))) stop(label, ": NS must be factor North, South.")
  if (!identical(levels(dat$gender), c("0", "1")) ||
      !identical(levels(dat$Urban), c("0", "1"))) stop(label, ": gender/Urban must have factor levels 0, 1.")
  if (!identical(levels(dat$fam_econ_status), c("Low", "Medium", "High")))
    stop(label, ": family economic status levels must be Low, Medium, High.")
  if (full27) {
    if (anyNA(dat[c("depression", items)]) || !all(dat$depression %in% c(0,1)) ||
        !all(dat$depression == as.integer(dat$CDI_total >= 20)))
      stop(label, ": full-27-item score/binary definition or item completeness is inconsistent.")
  } else {
    if (!all(is.na(dat$CDI6) | dat$CDI6 %in% 0:2))
      stop(label, ": mapped concern item must already be scored 0/1/2 upstream.")
    if (!identical(levels(dat$CDI_group), c("High25", "Low25")))
      stop(label, ": CDI_group must have factor levels High25, Low25; NA for middle observations.")
  }
  invisible(TRUE)
}
coefficient_rows <- function(model, standardized = TRUE) {
  raw <- as.matrix(summary(model)$coefficients)
  standardized_rows <- if (standardized) MuMIn::std.coef(model, partial.sd=FALSE) else raw
  ans <- data.frame(Term = rownames(raw), Estimate = standardized_rows[,1],
                    SE = standardized_rows[,2], Statistic = raw[,3], P = raw[,4],
                    row.names = NULL, check.names = FALSE)
  ans$Stars <- ifelse(ans$P < .001, "***", ifelse(ans$P < .01, "**", ifelse(ans$P < .05, "*", "")))
  ans[ans$Term != "(Intercept)", , drop=FALSE]
}
summarize_models <- function(models, standardized = TRUE) {
  long <- bind_rows(Map(function(model, buffer) {
    transform(coefficient_rows(model, standardized), Buffer=buffer)
  }, models, buffer_levels))
  long$Term[long$Term %in% paste0("summer_EVI_buffer", c(100,500,1000))] <- "Summer EVI"
  long$Term <- gsub("summer_EVI_buffer(1000|500|100)", "EVI", long$Term)
  wide_parts <- Map(function(buffer, suffix) {
    z <- long[long$Buffer == buffer, c("Term", "Estimate", "SE", "Stars"), drop=FALSE]
    names(z)[-1] <- paste0(names(z)[-1], "_", suffix)
    z
  }, buffer_levels, c("100m","500m","1000m"))
  wide <- Reduce(function(x,y) merge(x,y,by="Term",all=TRUE,sort=FALSE), wide_parts)
  wide <- wide[match(unique(long$Term), wide$Term), , drop=FALSE]
  fits <- bind_rows(Map(function(model, buffer) {
    gaussian <- !inherits(model,"glm") || family(model)$family == "gaussian"
    s <- if (gaussian) summary.lm(model) else NULL
    data.frame(Buffer=buffer, n=nobs(model),
               R2=if (gaussian) s$r.squared else NA_real_,
               Adjusted_R2=if (gaussian) s$adj.r.squared else NA_real_,
               Nagelkerke_R2=if (!gaussian) as.numeric(performance::r2_nagelkerke(model)) else NA_real_)
  }, models, buffer_levels))
  list(coefficients=long, wide=wide, fit=fits)
}
iqr_effect <- function(model, exposure, dat, buffer, logistic = FALSE) {
  b <- unname(coef(model)[exposure])
  se <- sqrt(vcov(model)[exposure,exposure])
  p <- summary(model)$coefficients[exposure,4]
  iqr <- IQR(dat[[exposure]])
  estimate <- b * iqr
  limits <- (b + c(-1,1)*1.96*se)*iqr
  data.frame(Buffer=buffer, Estimate=b, SE=se, P=p, IQR=iqr,
             Effect=if (logistic) exp(estimate) else estimate,
             Lower=if (logistic) exp(limits[1]) else limits[1],
             Upper=if (logistic) exp(limits[2]) else limits[2])
}
trend_rows <- function(object, buffer, iqr) {
  z <- as.data.frame(summary(object, infer=c(TRUE,TRUE), adjust="none"))
  trend <- grep("\\.trend$", names(z), value=TRUE)
  stopifnot(length(trend)==1L)
  names(z)[names(z)==trend] <- "Trend"
  low <- intersect(c("lower.CL","asymp.LCL"), names(z))
  high <- intersect(c("upper.CL","asymp.UCL"), names(z))
  z$Buffer <- buffer
  z$IQR <- iqr
  z$Effect <- z$Trend*iqr
  z$Lower <- z[[low]]*iqr
  z$Upper <- z[[high]]*iqr
  z
}
contrast_rows <- function(object, buffer) {
  z <- as.data.frame(summary(pairs(object, adjust="tukey"), infer=c(TRUE,TRUE)))
  z$Buffer <- buffer
  z
}
descriptive <- function(dat, binary=FALSE, exposure=NULL) {
  vars <- c(if(binary) "depression" else "CDI_total", exposure, covariates)
  factors <- c(if(binary) "depression", "gender", "Urban", "fam_econ_status",
               "risk_selfharm_history", "risk_family_suicide", "risk_family_mental", "risk_self_mental")
  tab <- tableone::CreateTableOne(vars=vars, data=dat, factorVars=factors)
  z <- print(tab, showAllLevels=TRUE, printToggle=FALSE, noSpaces=TRUE)
  data.frame(Characteristic=rownames(z), z, check.names=FALSE, row.names=NULL)
}
regional_test <- function(dat, exposure, buffer) {
  north <- dat[[exposure]][dat$NS=="North"]
  south <- dat[[exposure]][dat$NS=="South"]
  test <- t.test(north, south, var.equal=region_t_test_var_equal)
  data.frame(Buffer=buffer, North_n=length(north), South_n=length(south),
             North_mean=mean(north), South_mean=mean(south),
             Difference=mean(north)-mean(south), Lower=test$conf.int[1],
             Upper=test$conf.int[2], t=unname(test$statistic),
             df=unname(test$parameter), P=test$p.value,
             Method=test$method)
}
prediction_rows <- function(prediction, exposure, buffer) {
  z <- as.data.frame(prediction)
  z$EVI <- z[[exposure]]
  z$Buffer <- factor(buffer, levels=buffer_levels)
  z
}
threshold_rows <- function(dat, group) {
  dat %>% group_by(.data[[group]], Buffer) %>% arrange(EVI, .by_group=TRUE) %>%
    mutate(Slope=c(NA_real_,diff(yhat)/diff(EVI)),
           Max_abs_slope=max(abs(Slope),na.rm=TRUE)) %>%
    filter(is.finite(Slope), is.finite(Max_abs_slope),
           abs(Slope)<=0.01*Max_abs_slope) %>% slice_head(n=1) %>%
    ungroup() %>% select(all_of(group), Buffer, EVI, Predicted_depression=yhat, Slope)
}
effect_plot <- function(dat, group=NULL, colours=NULL) {
  dat$Buffer <- factor(dat$Buffer,levels=buffer_levels)
  p <- ggplot(dat,aes(x=Buffer,y=Effect)) +
    geom_hline(yintercept=0,linetype="dashed",colour="grey50")
  if (is.null(group)) {
    p <- p + geom_pointrange(aes(ymin=Lower,ymax=Upper),linewidth=.5)
  } else {
    p <- ggplot(dat,aes(x=age_group,y=Effect,colour=.data[[group]],group=.data[[group]])) +
      geom_hline(yintercept=0,linetype="dashed",colour="grey50") +
      geom_pointrange(aes(ymin=Lower,ymax=Upper),position=position_dodge(.35),linewidth=.5) +
      facet_wrap(~Buffer,nrow=1) +
      scale_x_discrete(labels=setNames(c("Early (10-13)","Middle (14-17)","Late (18-20)"),age_levels))
    if (!is.null(colours)) {
      labels <- if (group=="age_group") setNames(c("Early (10-13)","Middle (14-17)","Late (18-20)"),age_levels) else
        if (group=="CDI_group") c(High25="High depression (top quartile)",Low25="Low depression (bottom quartile)") else
          c(North="North",South="South")
      p <- p + scale_colour_manual(values=colours,labels=labels)
    }
  }
  p + labs(x=if(is.null(group)) "Buffer" else "Developmental stage",
           y="Change in depressive-symptom score\nper IQR increase in EVI",colour=if(is.null(group)) NULL else
             switch(group,age_group="Developmental stage",CDI_group="Depression group",NS="Region",group)) +
    theme_classic(base_size=12) + theme(legend.position="bottom",axis.text.x=element_text(angle=12,hjust=1))
}
curve_plot <- function(dat, thresholds, group, colours) {
  labels <- if (group=="age_group") setNames(c("Early (10-13)","Middle (14-17)","Late (18-20)"),age_levels) else c(North="North",South="South")
  legend_title <- if (group=="age_group") "Developmental stage" else "Region"
  ggplot(dat,aes(x=EVI,y=yhat,colour=.data[[group]],fill=.data[[group]])) +
    geom_ribbon(aes(ymin=lower,ymax=upper),alpha=.15,colour=NA) +
    geom_line(linewidth=.8) +
    geom_vline(data=thresholds,aes(xintercept=EVI,colour=.data[[group]]),linetype="dashed",inherit.aes=FALSE) +
    geom_point(data=thresholds,aes(x=EVI,y=Predicted_depression),
               shape=21,size=2.5,stroke=.8,fill="white",colour="black",
               inherit.aes=FALSE) +
    geom_text(data=thresholds,aes(x=EVI,y=Predicted_depression,label=sprintf("%.2f",EVI)),
              inherit.aes=FALSE,check_overlap=TRUE,size=3,vjust=-.6) +
    facet_wrap(~Buffer,nrow=1) + scale_colour_manual(values=colours,labels=labels) +
    scale_fill_manual(values=colours,labels=labels) +
    labs(x="Enhanced Vegetation Index (EVI)",y="Predicted depression score",colour=legend_title,fill=legend_title) +
    theme_classic(base_size=12) + theme(legend.position="bottom")
}

spline_test_row <- function(tab, exposure, group, buffer) {
  mat <- as.matrix(tab)
  labels <- trimws(rownames(mat))
  overall <- which(startsWith(labels, exposure) & !grepl("*",labels,fixed=TRUE))[1]
  nonlinear <- which(startsWith(labels,"Nonlinear (Factor+Higher Order Factors)"))[1]
  interaction <- which(startsWith(labels,paste0(exposure," * ",group)))[1]
  nonlinear_interaction <- which(startsWith(labels,"Nonlinear Interaction"))[1]
  index <- c(overall,nonlinear,interaction,nonlinear_interaction)
  if (anyNA(index)) stop("Unrecognized rms ANOVA rows: inspect the retained spline ANOVA object.")
  data.frame(Buffer=buffer,
    Overall_EVI_F=mat[overall,"F"],Overall_EVI_P=mat[overall,"P"],Overall_EVI_df=mat[overall,"d.f."],
    Nonlinearity_F=mat[nonlinear,"F"],Nonlinearity_P=mat[nonlinear,"P"],Nonlinearity_df=mat[nonlinear,"d.f."],
    Interaction_F=mat[interaction,"F"],Interaction_P=mat[interaction,"P"],Interaction_df=mat[interaction,"d.f."],
    Nonlinear_interaction_F=mat[nonlinear_interaction,"F"],Nonlinear_interaction_P=mat[nonlinear_interaction,"P"],
    Nonlinear_interaction_df=mat[nonlinear_interaction,"d.f."])
}

balance_covariates <- covariates
balance_covariates[balance_covariates=="fam_econ_status"] <- "fam_econ_status_score"
balance_labels <- c(fam_econ_status_score="Family economic status", NS_South="Region: South")

# 04. Final weight and analytical input checks ----------------------------

check_frame(main100, "summer_EVI_buffer100", "weight100", cdi22_items, "main100", full27=FALSE)

check_frame(main500, "summer_EVI_buffer500", "weight500", cdi22_items, "main500", full27=FALSE)

check_frame(main1000, "summer_EVI_buffer1000", "weight1000", cdi22_items, "main1000", full27=FALSE)

check_frame(full27_100, "summer_EVI_buffer100", "weight100", cdi27_items, "full27_100", full27=TRUE)

check_frame(full27_500, "summer_EVI_buffer500", "weight500", cdi27_items, "full27_500", full27=TRUE)

check_frame(full27_1000, "summer_EVI_buffer1000", "weight1000", cdi27_items, "full27_1000", full27=TRUE)

if (!all(c("summer_EVI_buffer100", balance_covariates, "NS", "weight100") %in% names(region100)))
  stop("region100: missing region-balance input columns")
if (anyNA(region100[c("summer_EVI_buffer100",balance_covariates,"NS","weight100")]))
  stop("region100: region-balance columns contain missing values")
same_sample_columns100 <- unique(c("CDI_total","summer_EVI_buffer100",covariates,"NS","school_id"))
if (!isTRUE(all.equal(main100[same_sample_columns100],region100[same_sample_columns100],
                      check.attributes=FALSE,tolerance=0)))
  stop("Supplementary Figure 7 requires the SAME main 22-item sample rows and row order, with region-inclusive weights.")

if (!all(c("summer_EVI_buffer500", balance_covariates, "NS", "weight500") %in% names(region500)))
  stop("region500: missing region-balance input columns")
if (anyNA(region500[c("summer_EVI_buffer500",balance_covariates,"NS","weight500")]))
  stop("region500: region-balance columns contain missing values")
same_sample_columns500 <- unique(c("CDI_total","summer_EVI_buffer500",covariates,"NS","school_id"))
if (!isTRUE(all.equal(main500[same_sample_columns500],region500[same_sample_columns500],
                      check.attributes=FALSE,tolerance=0)))
  stop("Supplementary Figure 8 requires the SAME main 22-item sample rows and row order, with region-inclusive weights.")

if (!all(c("summer_EVI_buffer1000", balance_covariates, "NS", "weight1000") %in% names(region1000)))
  stop("region1000: missing region-balance input columns")
if (anyNA(region1000[c("summer_EVI_buffer1000",balance_covariates,"NS","weight1000")]))
  stop("region1000: region-balance columns contain missing values")
same_sample_columns1000 <- unique(c("CDI_total","summer_EVI_buffer1000",covariates,"NS","school_id"))
if (!isTRUE(all.equal(main1000[same_sample_columns1000],region1000[same_sample_columns1000],
                      check.attributes=FALSE,tolerance=0)))
  stop("Supplementary Figure 9 requires the SAME main 22-item sample rows and row order, with region-inclusive weights.")

input_counts <- data.frame(
  Dataset=c("source_sample","main100","main500","main1000","full27_100","full27_500","full27_1000","region100","region500","region1000"),
  n=c(nrow(source_sample),nrow(main100),nrow(main500),nrow(main1000),nrow(full27_100),nrow(full27_500),nrow(full27_1000),nrow(region100),nrow(region500),nrow(region1000)))
input_sample_counts <- input_counts
print(input_sample_counts)
input_metadata <- analysis_input$metadata
main_sample_school_counts <- data.frame(Buffer=buffer_levels,
  n=c(nrow(main100),nrow(main500),nrow(main1000)),
  Schools=c(length(unique(main100$school_id)),length(unique(main500$school_id)),length(unique(main1000$school_id))))
print(main_sample_school_counts)

# 05. Supplementary Table 1 and reliability of the primary score ------------

item_mapping <- data.frame(Main_column=cdi22_items, Full27_column=cdi22_items,
  Mapping_basis="Corresponding questionnaire item; shared full-scale numbering")
item_mapping$Mapping_basis[item_mapping$Main_column=="CDI6"] <-
  "Author-confirmed corresponding item: same 2-week recall, response options and coding; introductory wording differs"
stopifnot(length(setdiff(cdi27_items,item_mapping$Full27_column))==5L)
CDI_item_mapping <- item_mapping
print(CDI_item_mapping)
CDI_five_omitted_items <- data.frame(Omitted_full27_item=setdiff(cdi27_items,item_mapping$Full27_column))
print(CDI_five_omitted_items)

Supplementary_Table_01_source <- descriptive(source_sample)
print(Supplementary_Table_01_source)

Supplementary_Table_01_100m <- descriptive(main100, exposure="summer_EVI_buffer100")
print(Supplementary_Table_01_100m)

alpha22_100 <- psych::alpha(main100[cdi22_items], check.keys=FALSE, warnings=TRUE)
CDI22_alpha_100m <- alpha22_100$total
print(CDI22_alpha_100m)

Supplementary_Table_01_500m <- descriptive(main500, exposure="summer_EVI_buffer500")
print(Supplementary_Table_01_500m)

alpha22_500 <- psych::alpha(main500[cdi22_items], check.keys=FALSE, warnings=TRUE)
CDI22_alpha_500m <- alpha22_500$total
print(CDI22_alpha_500m)

Supplementary_Table_01_1000m <- descriptive(main1000, exposure="summer_EVI_buffer1000")
print(Supplementary_Table_01_1000m)

alpha22_1000 <- psych::alpha(main1000[cdi22_items], check.keys=FALSE, warnings=TRUE)
CDI22_alpha_1000m <- alpha22_1000$total
print(CDI22_alpha_1000m)

# 06. Primary weighted models: Figure 1 and Supplementary Tables 3-4 --------

model_main100 <- lm(
  CDI_total ~
    summer_EVI_buffer100 +
    age + gender + Urban +
    fam_parent_relation + fam_econ_status + fam_father_relation +
    fam_mother_relation + risk_selfharm_history + risk_family_suicide +
    risk_family_mental + risk_self_mental + life_family_conflict +
    life_parent_abuse + life_family_separation + life_school_dislike +
    life_school_bullying + life_academic_stress,
  data = main100,
  weights = weight100,
  na.action = na.fail
)

model_main500 <- lm(
  CDI_total ~
    summer_EVI_buffer500 +
    age + gender + Urban +
    fam_parent_relation + fam_econ_status + fam_father_relation +
    fam_mother_relation + risk_selfharm_history + risk_family_suicide +
    risk_family_mental + risk_self_mental + life_family_conflict +
    life_parent_abuse + life_family_separation + life_school_dislike +
    life_school_bullying + life_academic_stress,
  data = main500,
  weights = weight500,
  na.action = na.fail
)

model_main1000 <- lm(
  CDI_total ~
    summer_EVI_buffer1000 +
    age + gender + Urban +
    fam_parent_relation + fam_econ_status + fam_father_relation +
    fam_mother_relation + risk_selfharm_history + risk_family_suicide +
    risk_family_mental + risk_self_mental + life_family_conflict +
    life_parent_abuse + life_family_separation + life_school_dislike +
    life_school_bullying + life_academic_stress,
  data = main1000,
  weights = weight1000,
  na.action = na.fail
)

Supplementary_Table_03 <- summarize_models(list(model_main100, model_main500, model_main1000))
print(Supplementary_Table_03)

main_iqr <- bind_rows(
  iqr_effect(model_main100, "summer_EVI_buffer100", main100, "100 m", logistic=FALSE),
  iqr_effect(model_main500, "summer_EVI_buffer500", main500, "500 m", logistic=FALSE),
  iqr_effect(model_main1000, "summer_EVI_buffer1000", main1000, "1,000 m", logistic=FALSE)
)

Supplementary_Table_04 <- main_iqr
print(Supplementary_Table_04)
figure1 <- effect_plot(main_iqr)
if (interactive()) print(figure1)

rm(model_main100, model_main500, model_main1000)
invisible(gc())

# 07. Unweighted school-clustered sensitivity: Supplementary Tables 7-8 -----

model_cluster100 <- WeightIt::lm_weightit(
  CDI_total ~
    summer_EVI_buffer100 +
    age + gender + Urban +
    fam_parent_relation + fam_econ_status + fam_father_relation +
    fam_mother_relation + risk_selfharm_history + risk_family_suicide +
    risk_family_mental + risk_self_mental + life_family_conflict +
    life_parent_abuse + life_family_separation + life_school_dislike +
    life_school_bullying + life_academic_stress,
  data = main100,
  vcov = "HC0", cluster = ~school_id
)

model_cluster500 <- WeightIt::lm_weightit(
  CDI_total ~
    summer_EVI_buffer500 +
    age + gender + Urban +
    fam_parent_relation + fam_econ_status + fam_father_relation +
    fam_mother_relation + risk_selfharm_history + risk_family_suicide +
    risk_family_mental + risk_self_mental + life_family_conflict +
    life_parent_abuse + life_family_separation + life_school_dislike +
    life_school_bullying + life_academic_stress,
  data = main500,
  vcov = "HC0", cluster = ~school_id
)

model_cluster1000 <- WeightIt::lm_weightit(
  CDI_total ~
    summer_EVI_buffer1000 +
    age + gender + Urban +
    fam_parent_relation + fam_econ_status + fam_father_relation +
    fam_mother_relation + risk_selfharm_history + risk_family_suicide +
    risk_family_mental + risk_self_mental + life_family_conflict +
    life_parent_abuse + life_family_separation + life_school_dislike +
    life_school_bullying + life_academic_stress,
  data = main1000,
  vcov = "HC0", cluster = ~school_id
)

Supplementary_Table_07 <- summarize_models(list(model_cluster100, model_cluster500, model_cluster1000))
print(Supplementary_Table_07)

cluster_iqr <- bind_rows(
  iqr_effect(model_cluster100, "summer_EVI_buffer100", main100, "100 m", logistic=FALSE),
  iqr_effect(model_cluster500, "summer_EVI_buffer500", main500, "500 m", logistic=FALSE),
  iqr_effect(model_cluster1000, "summer_EVI_buffer1000", main1000, "1,000 m", logistic=FALSE)
)

Supplementary_Table_08 <- cluster_iqr
print(Supplementary_Table_08)

rm(model_cluster100, model_cluster500, model_cluster1000)
invisible(gc())

# 08. Economic effect modification: Supplementary Tables 9-11 ---------------

model_economic100 <- lm(
  CDI_total ~
    summer_EVI_buffer100 * fam_econ_status +
    age + gender + Urban +
    fam_parent_relation + fam_father_relation + fam_mother_relation +
    risk_selfharm_history + risk_family_suicide + risk_family_mental +
    risk_self_mental + life_family_conflict + life_parent_abuse +
    life_family_separation + life_school_dislike + life_school_bullying +
    life_academic_stress,
  data = main100,
  weights = weight100,
  na.action = na.fail
)

model_economic500 <- lm(
  CDI_total ~
    summer_EVI_buffer500 * fam_econ_status +
    age + gender + Urban +
    fam_parent_relation + fam_father_relation + fam_mother_relation +
    risk_selfharm_history + risk_family_suicide + risk_family_mental +
    risk_self_mental + life_family_conflict + life_parent_abuse +
    life_family_separation + life_school_dislike + life_school_bullying +
    life_academic_stress,
  data = main500,
  weights = weight500,
  na.action = na.fail
)

model_economic1000 <- lm(
  CDI_total ~
    summer_EVI_buffer1000 * fam_econ_status +
    age + gender + Urban +
    fam_parent_relation + fam_father_relation + fam_mother_relation +
    risk_selfharm_history + risk_family_suicide + risk_family_mental +
    risk_self_mental + life_family_conflict + life_parent_abuse +
    life_family_separation + life_school_dislike + life_school_bullying +
    life_academic_stress,
  data = main1000,
  weights = weight1000,
  na.action = na.fail
)

Supplementary_Table_09 <- summarize_models(list(model_economic100, model_economic500, model_economic1000))
print(Supplementary_Table_09)

trends100 <- emmeans::emtrends(model_economic100, specs="fam_econ_status", var="summer_EVI_buffer100")

trends500 <- emmeans::emtrends(model_economic500, specs="fam_econ_status", var="summer_EVI_buffer500")

trends1000 <- emmeans::emtrends(model_economic1000, specs="fam_econ_status", var="summer_EVI_buffer1000")

economic_trends <- bind_rows(
  trend_rows(trends100, "100 m", IQR(main100$summer_EVI_buffer100)),
  trend_rows(trends500, "500 m", IQR(main500$summer_EVI_buffer500)),
  trend_rows(trends1000, "1,000 m", IQR(main1000$summer_EVI_buffer1000))
)

Supplementary_Table_10 <- economic_trends
print(Supplementary_Table_10)

Supplementary_Table_11 <- bind_rows(
  contrast_rows(trends100, "100 m"),
  contrast_rows(trends500, "500 m"),
  contrast_rows(trends1000, "1,000 m")
)
print(Supplementary_Table_11)

rm(model_economic100, model_economic500, model_economic1000, trends100, trends500, trends1000)
invisible(gc())

# 09. Location effect modification: Supplementary Tables 12-14 --------------

model_location100 <- lm(
  CDI_total ~
    summer_EVI_buffer100 * Urban +
    age + gender + fam_parent_relation +
    fam_econ_status + fam_father_relation + fam_mother_relation +
    risk_selfharm_history + risk_family_suicide + risk_family_mental +
    risk_self_mental + life_family_conflict + life_parent_abuse +
    life_family_separation + life_school_dislike + life_school_bullying +
    life_academic_stress,
  data = main100,
  weights = weight100,
  na.action = na.fail
)

model_location500 <- lm(
  CDI_total ~
    summer_EVI_buffer500 * Urban +
    age + gender + fam_parent_relation +
    fam_econ_status + fam_father_relation + fam_mother_relation +
    risk_selfharm_history + risk_family_suicide + risk_family_mental +
    risk_self_mental + life_family_conflict + life_parent_abuse +
    life_family_separation + life_school_dislike + life_school_bullying +
    life_academic_stress,
  data = main500,
  weights = weight500,
  na.action = na.fail
)

model_location1000 <- lm(
  CDI_total ~
    summer_EVI_buffer1000 * Urban +
    age + gender + fam_parent_relation +
    fam_econ_status + fam_father_relation + fam_mother_relation +
    risk_selfharm_history + risk_family_suicide + risk_family_mental +
    risk_self_mental + life_family_conflict + life_parent_abuse +
    life_family_separation + life_school_dislike + life_school_bullying +
    life_academic_stress,
  data = main1000,
  weights = weight1000,
  na.action = na.fail
)

Supplementary_Table_12 <- summarize_models(list(model_location100, model_location500, model_location1000))
print(Supplementary_Table_12)

trends100 <- emmeans::emtrends(model_location100, specs="Urban", var="summer_EVI_buffer100")

trends500 <- emmeans::emtrends(model_location500, specs="Urban", var="summer_EVI_buffer500")

trends1000 <- emmeans::emtrends(model_location1000, specs="Urban", var="summer_EVI_buffer1000")

location_trends <- bind_rows(
  trend_rows(trends100, "100 m", IQR(main100$summer_EVI_buffer100)),
  trend_rows(trends500, "500 m", IQR(main500$summer_EVI_buffer500)),
  trend_rows(trends1000, "1,000 m", IQR(main1000$summer_EVI_buffer1000))
)

Supplementary_Table_13 <- location_trends
print(Supplementary_Table_13)

Supplementary_Table_14 <- bind_rows(
  contrast_rows(trends100, "100 m"),
  contrast_rows(trends500, "500 m"),
  contrast_rows(trends1000, "1,000 m")
)
print(Supplementary_Table_14)

rm(model_location100, model_location500, model_location1000, trends100, trends500, trends1000)
invisible(gc())

# 10. Age-group comparisons: Supplementary Figure 1 -------------------------

anova_age100 <- aov(CDI_total ~ age_group, data=main100, na.action=na.fail)
Supplementary_Figure_1_ANOVA_100m <- as.data.frame(summary(anova_age100)[[1]]) %>% tibble::rownames_to_column("Term")
print(Supplementary_Figure_1_ANOVA_100m)
Supplementary_Figure_1_Tukey_100m <- as.data.frame(TukeyHSD(anova_age100)$age_group) %>% tibble::rownames_to_column("Contrast")
print(Supplementary_Figure_1_Tukey_100m)
Supplementary_Figure_1_descriptives_100m <- main100 %>% group_by(age_group) %>% summarise(n=n(),Mean=mean(CDI_total),SD=sd(CDI_total),.groups="drop")
print(Supplementary_Figure_1_descriptives_100m)

anova_age500 <- aov(CDI_total ~ age_group, data=main500, na.action=na.fail)
Supplementary_Figure_1_ANOVA_500m <- as.data.frame(summary(anova_age500)[[1]]) %>% tibble::rownames_to_column("Term")
print(Supplementary_Figure_1_ANOVA_500m)
Supplementary_Figure_1_Tukey_500m <- as.data.frame(TukeyHSD(anova_age500)$age_group) %>% tibble::rownames_to_column("Contrast")
print(Supplementary_Figure_1_Tukey_500m)
Supplementary_Figure_1_descriptives_500m <- main500 %>% group_by(age_group) %>% summarise(n=n(),Mean=mean(CDI_total),SD=sd(CDI_total),.groups="drop")
print(Supplementary_Figure_1_descriptives_500m)

anova_age1000 <- aov(CDI_total ~ age_group, data=main1000, na.action=na.fail)
Supplementary_Figure_1_ANOVA_1000m <- as.data.frame(summary(anova_age1000)[[1]]) %>% tibble::rownames_to_column("Term")
print(Supplementary_Figure_1_ANOVA_1000m)
Supplementary_Figure_1_Tukey_1000m <- as.data.frame(TukeyHSD(anova_age1000)$age_group) %>% tibble::rownames_to_column("Contrast")
print(Supplementary_Figure_1_Tukey_1000m)
Supplementary_Figure_1_descriptives_1000m <- main1000 %>% group_by(age_group) %>% summarise(n=n(),Mean=mean(CDI_total),SD=sd(CDI_total),.groups="drop")
print(Supplementary_Figure_1_descriptives_1000m)

age_distribution <- bind_rows(
  main100 %>% select(age_group,CDI_total) %>% mutate(Buffer="100 m"),
  main500 %>% select(age_group,CDI_total) %>% mutate(Buffer="500 m"),
  main1000 %>% select(age_group,CDI_total) %>% mutate(Buffer="1,000 m"))
figure_s1 <- ggplot(age_distribution,aes(x=age_group,y=CDI_total,fill=age_group)) +
  geom_violin(trim=FALSE,alpha=.5,colour=NA) +
  geom_boxplot(width=.12,outlier.shape=NA,fill="white") +
  facet_wrap(~factor(Buffer,levels=buffer_levels),nrow=1) +
  scale_x_discrete(labels=setNames(c("Early (10-13)","Middle (14-17)","Late (18-20)"),age_levels)) +
  labs(x="Developmental stage",y="Depression score") + theme_classic(base_size=12) +
  theme(legend.position="none",axis.text.x=element_text(angle=12,hjust=1))
if (interactive()) print(figure_s1)
rm(age_distribution); invisible(gc())

# 11. Age interaction: Figure 2a and Supplementary Tables 15-16 -------------

model_age100 <- lm(
  CDI_total ~
    summer_EVI_buffer100 * age_group +
    gender + Urban + fam_parent_relation +
    fam_econ_status + fam_father_relation + fam_mother_relation +
    risk_selfharm_history + risk_family_suicide + risk_family_mental +
    risk_self_mental + life_family_conflict + life_parent_abuse +
    life_family_separation + life_school_dislike + life_school_bullying +
    life_academic_stress,
  data = main100,
  weights = weight100,
  na.action = na.fail
)

model_age500 <- lm(
  CDI_total ~
    summer_EVI_buffer500 * age_group +
    gender + Urban + fam_parent_relation +
    fam_econ_status + fam_father_relation + fam_mother_relation +
    risk_selfharm_history + risk_family_suicide + risk_family_mental +
    risk_self_mental + life_family_conflict + life_parent_abuse +
    life_family_separation + life_school_dislike + life_school_bullying +
    life_academic_stress,
  data = main500,
  weights = weight500,
  na.action = na.fail
)

model_age1000 <- lm(
  CDI_total ~
    summer_EVI_buffer1000 * age_group +
    gender + Urban + fam_parent_relation +
    fam_econ_status + fam_father_relation + fam_mother_relation +
    risk_selfharm_history + risk_family_suicide + risk_family_mental +
    risk_self_mental + life_family_conflict + life_parent_abuse +
    life_family_separation + life_school_dislike + life_school_bullying +
    life_academic_stress,
  data = main1000,
  weights = weight1000,
  na.action = na.fail
)

Supplementary_Table_15 <- summarize_models(list(model_age100, model_age500, model_age1000))
print(Supplementary_Table_15)

trends100 <- emmeans::emtrends(model_age100, specs="age_group", var="summer_EVI_buffer100")

trends500 <- emmeans::emtrends(model_age500, specs="age_group", var="summer_EVI_buffer500")

trends1000 <- emmeans::emtrends(model_age1000, specs="age_group", var="summer_EVI_buffer1000")

age_trends <- bind_rows(
  trend_rows(trends100, "100 m", IQR(main100$summer_EVI_buffer100)),
  trend_rows(trends500, "500 m", IQR(main500$summer_EVI_buffer500)),
  trend_rows(trends1000, "1,000 m", IQR(main1000$summer_EVI_buffer1000))
)

Supplementary_Table_16 <- age_trends
print(Supplementary_Table_16)

age_colours <- setNames(c("#a0d9f2","#92bde5","#90a0d2"),age_levels)
figure2a <- effect_plot(age_trends,"age_group",age_colours) + theme(legend.position="none")
if (interactive()) print(figure2a)

rm(model_age100, model_age500, model_age1000, trends100, trends500, trends1000)
invisible(gc())

# 12. Depression-severity interaction: Supplementary Figure 2 and Tables 17-18 --


model_severity100 <- lm(
  CDI_total ~
    summer_EVI_buffer100 * age_group * CDI_group +
    gender + Urban + fam_parent_relation +
    fam_econ_status + fam_father_relation + fam_mother_relation +
    risk_selfharm_history + risk_family_suicide + risk_family_mental +
    risk_self_mental + life_family_conflict + life_parent_abuse +
    life_family_separation + life_school_dislike + life_school_bullying +
    life_academic_stress,
  data = main100,
  weights = weight100,
  subset = !is.na(CDI_group), na.action = na.fail
)

model_severity500 <- lm(
  CDI_total ~
    summer_EVI_buffer500 * age_group * CDI_group +
    gender + Urban + fam_parent_relation +
    fam_econ_status + fam_father_relation + fam_mother_relation +
    risk_selfharm_history + risk_family_suicide + risk_family_mental +
    risk_self_mental + life_family_conflict + life_parent_abuse +
    life_family_separation + life_school_dislike + life_school_bullying +
    life_academic_stress,
  data = main500,
  weights = weight500,
  subset = !is.na(CDI_group), na.action = na.fail
)

model_severity1000 <- lm(
  CDI_total ~
    summer_EVI_buffer1000 * age_group * CDI_group +
    gender + Urban + fam_parent_relation +
    fam_econ_status + fam_father_relation + fam_mother_relation +
    risk_selfharm_history + risk_family_suicide + risk_family_mental +
    risk_self_mental + life_family_conflict + life_parent_abuse +
    life_family_separation + life_school_dislike + life_school_bullying +
    life_academic_stress,
  data = main1000,
  weights = weight1000,
  subset = !is.na(CDI_group), na.action = na.fail
)

Supplementary_Table_17 <- summarize_models(list(model_severity100, model_severity500, model_severity1000))
print(Supplementary_Table_17)

trends100 <- emmeans::emtrends(model_severity100, specs=c("age_group","CDI_group"), var="summer_EVI_buffer100")

trends500 <- emmeans::emtrends(model_severity500, specs=c("age_group","CDI_group"), var="summer_EVI_buffer500")

trends1000 <- emmeans::emtrends(model_severity1000, specs=c("age_group","CDI_group"), var="summer_EVI_buffer1000")

severity_trends <- bind_rows(
  trend_rows(trends100, "100 m", IQR(main100$summer_EVI_buffer100)),
  trend_rows(trends500, "500 m", IQR(main500$summer_EVI_buffer500)),
  trend_rows(trends1000, "1,000 m", IQR(main1000$summer_EVI_buffer1000))
)

Supplementary_Table_18 <- severity_trends
print(Supplementary_Table_18)

severity_group_sample_counts <- bind_rows(
  main100 %>% count(age_group,CDI_group,.drop=FALSE) %>% mutate(Buffer="100 m"),
  main500 %>% count(age_group,CDI_group,.drop=FALSE) %>% mutate(Buffer="500 m"),
  main1000 %>% count(age_group,CDI_group,.drop=FALSE) %>% mutate(Buffer="1,000 m"))
print(severity_group_sample_counts)
figure_s2 <- effect_plot(severity_trends,"CDI_group",c(High25="#D7191C",Low25="#2C7BB6"))
if (interactive()) print(figure_s2)

rm(model_severity100, model_severity500, model_severity1000, trends100, trends500, trends1000)
invisible(gc())

# 13. Regional exposure distributions: Supplementary Figure 3 and Table 21 --

regional_exposure <- bind_rows(
  main100 %>% transmute(NS,EVI=summer_EVI_buffer100,Buffer="100 m"),
  main500 %>% transmute(NS,EVI=summer_EVI_buffer500,Buffer="500 m"),
  main1000 %>% transmute(NS,EVI=summer_EVI_buffer1000,Buffer="1,000 m"))
region_colours <- c(North="#4C72B0",South="#55A868")
regional_exposure$Buffer <- factor(regional_exposure$Buffer,levels=buffer_levels,
                                   labels=c("100m","500m","1000m"))
region_distribution_colours <- c(North="#E64B35FF",South="#4DBBD5FF")
figure_s3 <- ggplot(regional_exposure,aes(x=NS,y=EVI,fill=NS)) +
  geom_violin(trim=TRUE,alpha=.5,colour="black",linewidth=.3) +
  geom_boxplot(width=.12,outlier.shape=NA,fill="white",alpha=.8) +
  facet_wrap(~Buffer,nrow=1) +
  labs(x=NULL,y="EVI",fill="Geographical Region") +
  scale_fill_manual(values=region_distribution_colours,guide="none") +
  theme_classic(base_size=14)
if (interactive()) print(figure_s3)
Supplementary_Table_21 <- bind_rows(
  regional_test(main100,"summer_EVI_buffer100","100 m"),
  regional_test(main500,"summer_EVI_buffer500","500 m"),
  regional_test(main1000,"summer_EVI_buffer1000","1,000 m"))
print(Supplementary_Table_21)
rm(regional_exposure); invisible(gc())

# 14. Regional developmental heterogeneity: Figure 3a and Tables 22-23 ------
model_age_region100 <- lm(
  CDI_total ~
    summer_EVI_buffer100 * age_group * NS +
    gender + Urban + fam_parent_relation +
    fam_econ_status + fam_father_relation + fam_mother_relation +
    risk_selfharm_history + risk_family_suicide + risk_family_mental +
    risk_self_mental + life_family_conflict + life_parent_abuse +
    life_family_separation + life_school_dislike + life_school_bullying +
    life_academic_stress,
  data = region100,
  weights = weight100,
  na.action = na.fail
)

model_age_region500 <- lm(
  CDI_total ~
    summer_EVI_buffer500 * age_group * NS +
    gender + Urban + fam_parent_relation +
    fam_econ_status + fam_father_relation + fam_mother_relation +
    risk_selfharm_history + risk_family_suicide + risk_family_mental +
    risk_self_mental + life_family_conflict + life_parent_abuse +
    life_family_separation + life_school_dislike + life_school_bullying +
    life_academic_stress,
  data = region500,
  weights = weight500,
  na.action = na.fail
)

model_age_region1000 <- lm(
  CDI_total ~
    summer_EVI_buffer1000 * age_group * NS +
    gender + Urban + fam_parent_relation +
    fam_econ_status + fam_father_relation + fam_mother_relation +
    risk_selfharm_history + risk_family_suicide + risk_family_mental +
    risk_self_mental + life_family_conflict + life_parent_abuse +
    life_family_separation + life_school_dislike + life_school_bullying +
    life_academic_stress,
  data = region1000,
  weights = weight1000,
  na.action = na.fail
)

Supplementary_Table_22 <- summarize_models(list(model_age_region100, model_age_region500, model_age_region1000))
print(Supplementary_Table_22)

trends100 <- emmeans::emtrends(model_age_region100, specs=c("age_group","NS"), var="summer_EVI_buffer100")

trends500 <- emmeans::emtrends(model_age_region500, specs=c("age_group","NS"), var="summer_EVI_buffer500")

trends1000 <- emmeans::emtrends(model_age_region1000, specs=c("age_group","NS"), var="summer_EVI_buffer1000")

region_age_trends <- bind_rows(
  trend_rows(trends100, "100 m", IQR(region100$summer_EVI_buffer100)),
  trend_rows(trends500, "500 m", IQR(region500$summer_EVI_buffer500)),
  trend_rows(trends1000, "1,000 m", IQR(region1000$summer_EVI_buffer1000))
)

Supplementary_Table_23 <- region_age_trends
print(Supplementary_Table_23)

figure3a <- effect_plot(region_age_trends,"NS",region_colours)
if (interactive()) print(figure3a)

rm(model_age_region100, model_age_region500, model_age_region1000, trends100, trends500, trends1000)
invisible(gc())

# 15. Restricted cubic splines by age: Figure 2b and Tables 19-20 -----------

knots100 <- quantile(main100$summer_EVI_buffer100,c(.1,.5,.9))
dd100 <- rms::datadist(main100[unique(c("CDI_total","summer_EVI_buffer100",covariates,"age_group","NS"))])
options(datadist=dd100)

model_spline_age100 <- rms::ols(
  CDI_total ~
    rcs(summer_EVI_buffer100, knots100) * age_group +
    gender + Urban + fam_parent_relation +
    fam_econ_status + fam_father_relation + fam_mother_relation +
    risk_selfharm_history + risk_family_suicide + risk_family_mental +
    risk_self_mental + life_family_conflict + life_parent_abuse +
    life_family_separation + life_school_dislike + life_school_bullying +
    life_academic_stress,
  data = main100,
  weights = weight100,
  x = TRUE, y = TRUE
)

spline_anova_age100 <- anova(model_spline_age100)
Supplementary_Table_19_100m_all_tests <- as.matrix(spline_anova_age100)
print(Supplementary_Table_19_100m_all_tests)
prediction_age100 <- rms::Predict(model_spline_age100,summer_EVI_buffer100,age_group,np=200)
curve_age100 <- prediction_rows(prediction_age100,"summer_EVI_buffer100","100 m")
Figure_2b_predictions_100m <- curve_age100
print(Figure_2b_predictions_100m)

rm(model_spline_age100, prediction_age100)
invisible(gc())

knots500 <- quantile(main500$summer_EVI_buffer500,c(.1,.5,.9))
dd500 <- rms::datadist(main500[unique(c("CDI_total","summer_EVI_buffer500",covariates,"age_group","NS"))])
options(datadist=dd500)

model_spline_age500 <- rms::ols(
  CDI_total ~
    rcs(summer_EVI_buffer500, knots500) * age_group +
    gender + Urban + fam_parent_relation +
    fam_econ_status + fam_father_relation + fam_mother_relation +
    risk_selfharm_history + risk_family_suicide + risk_family_mental +
    risk_self_mental + life_family_conflict + life_parent_abuse +
    life_family_separation + life_school_dislike + life_school_bullying +
    life_academic_stress,
  data = main500,
  weights = weight500,
  x = TRUE, y = TRUE
)

spline_anova_age500 <- anova(model_spline_age500)
Supplementary_Table_19_500m_all_tests <- as.matrix(spline_anova_age500)
print(Supplementary_Table_19_500m_all_tests)
prediction_age500 <- rms::Predict(model_spline_age500,summer_EVI_buffer500,age_group,np=200)
curve_age500 <- prediction_rows(prediction_age500,"summer_EVI_buffer500","500 m")
Figure_2b_predictions_500m <- curve_age500
print(Figure_2b_predictions_500m)

rm(model_spline_age500, prediction_age500)
invisible(gc())

knots1000 <- quantile(main1000$summer_EVI_buffer1000,c(.1,.5,.9))
dd1000 <- rms::datadist(main1000[unique(c("CDI_total","summer_EVI_buffer1000",covariates,"age_group","NS"))])
options(datadist=dd1000)

model_spline_age1000 <- rms::ols(
  CDI_total ~
    rcs(summer_EVI_buffer1000, knots1000) * age_group +
    gender + Urban + fam_parent_relation +
    fam_econ_status + fam_father_relation + fam_mother_relation +
    risk_selfharm_history + risk_family_suicide + risk_family_mental +
    risk_self_mental + life_family_conflict + life_parent_abuse +
    life_family_separation + life_school_dislike + life_school_bullying +
    life_academic_stress,
  data = main1000,
  weights = weight1000,
  x = TRUE, y = TRUE
)

spline_anova_age1000 <- anova(model_spline_age1000)
Supplementary_Table_19_1000m_all_tests <- as.matrix(spline_anova_age1000)
print(Supplementary_Table_19_1000m_all_tests)
prediction_age1000 <- rms::Predict(model_spline_age1000,summer_EVI_buffer1000,age_group,np=200)
curve_age1000 <- prediction_rows(prediction_age1000,"summer_EVI_buffer1000","1,000 m")
Figure_2b_predictions_1000m <- curve_age1000
print(Figure_2b_predictions_1000m)

rm(model_spline_age1000, prediction_age1000)
invisible(gc())

Supplementary_Table_19 <- bind_rows(
  spline_test_row(spline_anova_age100,"summer_EVI_buffer100","age_group","100 m"),
  spline_test_row(spline_anova_age500,"summer_EVI_buffer500","age_group","500 m"),
  spline_test_row(spline_anova_age1000,"summer_EVI_buffer1000","age_group","1,000 m")
)
print(Supplementary_Table_19)

curves_age <- bind_rows(curve_age100, curve_age500, curve_age1000)
thresholds_age <- threshold_rows(curves_age,"age_group")
Supplementary_Table_20 <- thresholds_age
print(Supplementary_Table_20)
curves_age$age_group <- factor(curves_age$age_group,levels=age_levels)
thresholds_age$age_group <- factor(thresholds_age$age_group,levels=age_levels)
figure2b <- ggplot(curves_age,aes(x=EVI,y=yhat,colour=age_group,fill=age_group)) +
  geom_ribbon(aes(ymin=lower,ymax=upper),alpha=.15,colour=NA) +
  geom_line(linewidth=1) +
  geom_vline(data=thresholds_age,aes(xintercept=EVI),linetype="dashed",
             linewidth=.6,colour="grey30",inherit.aes=FALSE) +
  geom_point(data=thresholds_age,aes(x=EVI,y=Predicted_depression),size=2.5,
             shape=21,stroke=.8,fill="white",colour="black",inherit.aes=FALSE) +
  geom_text(data=thresholds_age,
            aes(x=EVI+.05,y=Predicted_depression-1,label=round(EVI,2)),
            size=3,colour="black",inherit.aes=FALSE) +
  facet_grid(age_group ~ Buffer,
    labeller=labeller(age_group=setNames(c("Early (10-13)","Middle (14-17)","Late (18-20)"),age_levels),
                      Buffer=setNames(c("100m","500m","1000m"),buffer_levels))) +
  scale_colour_manual(values=age_colours) + scale_fill_manual(values=age_colours) +
  labs(x="Enhanced Vegetation Index (EVI)",y="Predicted depression score") +
  theme_classic(base_size=14) +
  theme(legend.position="none",strip.background=element_blank(),
        strip.text=element_text(size=12,face="bold"),
        axis.title.x=element_text(margin=margin(t=10)),
        axis.title.y=element_text(margin=margin(r=10)),
        panel.spacing=grid::unit(1.2,"lines"))
if (interactive()) print(figure2b)
figure2 <- (figure2a / figure2b) +
  plot_layout(heights=c(1,3),guides="collect") +
  plot_annotation(tag_levels="a") & theme(legend.position="none")
if (interactive()) print(figure2)

rm(curve_age100, curve_age500, curve_age1000)
invisible(gc())

# 16. Restricted cubic splines by region: Figure 3b and Tables 24-25 --------

knots100 <- quantile(region100$summer_EVI_buffer100,c(.1,.5,.9))
dd100 <- rms::datadist(region100[unique(c("CDI_total","summer_EVI_buffer100",covariates,"age_group","NS"))])
options(datadist=dd100)

model_spline_region100 <- rms::ols(
  CDI_total ~
    rcs(summer_EVI_buffer100, knots100) * NS +
    age + gender + Urban +
    fam_parent_relation + fam_econ_status + fam_father_relation +
    fam_mother_relation + risk_selfharm_history + risk_family_suicide +
    risk_family_mental + risk_self_mental + life_family_conflict +
    life_parent_abuse + life_family_separation + life_school_dislike +
    life_school_bullying + life_academic_stress,
  data = region100,
  weights = weight100,
  x = TRUE, y = TRUE
)

spline_anova_region100 <- anova(model_spline_region100)
Supplementary_Table_24_100m_all_tests <- as.matrix(spline_anova_region100)
print(Supplementary_Table_24_100m_all_tests)
prediction_region100 <- rms::Predict(model_spline_region100,summer_EVI_buffer100,NS,np=200)
curve_region100 <- prediction_rows(prediction_region100,"summer_EVI_buffer100","100 m")
Figure_3b_predictions_100m <- curve_region100
print(Figure_3b_predictions_100m)

rm(model_spline_region100, prediction_region100)
invisible(gc())

knots500 <- quantile(region500$summer_EVI_buffer500,c(.1,.5,.9))
dd500 <- rms::datadist(region500[unique(c("CDI_total","summer_EVI_buffer500",covariates,"age_group","NS"))])
options(datadist=dd500)

model_spline_region500 <- rms::ols(
  CDI_total ~
    rcs(summer_EVI_buffer500, knots500) * NS +
    age + gender + Urban +
    fam_parent_relation + fam_econ_status + fam_father_relation +
    fam_mother_relation + risk_selfharm_history + risk_family_suicide +
    risk_family_mental + risk_self_mental + life_family_conflict +
    life_parent_abuse + life_family_separation + life_school_dislike +
    life_school_bullying + life_academic_stress,
  data = region500,
  weights = weight500,
  x = TRUE, y = TRUE
)

spline_anova_region500 <- anova(model_spline_region500)
Supplementary_Table_24_500m_all_tests <- as.matrix(spline_anova_region500)
print(Supplementary_Table_24_500m_all_tests)
prediction_region500 <- rms::Predict(model_spline_region500,summer_EVI_buffer500,NS,np=200)
curve_region500 <- prediction_rows(prediction_region500,"summer_EVI_buffer500","500 m")
Figure_3b_predictions_500m <- curve_region500
print(Figure_3b_predictions_500m)

rm(model_spline_region500, prediction_region500)
invisible(gc())

knots1000 <- quantile(region1000$summer_EVI_buffer1000,c(.1,.5,.9))
dd1000 <- rms::datadist(region1000[unique(c("CDI_total","summer_EVI_buffer1000",covariates,"age_group","NS"))])
options(datadist=dd1000)

model_spline_region1000 <- rms::ols(
  CDI_total ~
    rcs(summer_EVI_buffer1000, knots1000) * NS +
    age + gender + Urban +
    fam_parent_relation + fam_econ_status + fam_father_relation +
    fam_mother_relation + risk_selfharm_history + risk_family_suicide +
    risk_family_mental + risk_self_mental + life_family_conflict +
    life_parent_abuse + life_family_separation + life_school_dislike +
    life_school_bullying + life_academic_stress,
  data = region1000,
  weights = weight1000,
  x = TRUE, y = TRUE
)

spline_anova_region1000 <- anova(model_spline_region1000)
Supplementary_Table_24_1000m_all_tests <- as.matrix(spline_anova_region1000)
print(Supplementary_Table_24_1000m_all_tests)
prediction_region1000 <- rms::Predict(model_spline_region1000,summer_EVI_buffer1000,NS,np=200)
curve_region1000 <- prediction_rows(prediction_region1000,"summer_EVI_buffer1000","1,000 m")
Figure_3b_predictions_1000m <- curve_region1000
print(Figure_3b_predictions_1000m)

rm(model_spline_region1000, prediction_region1000)
invisible(gc())

Supplementary_Table_24 <- bind_rows(
  spline_test_row(spline_anova_region100,"summer_EVI_buffer100","NS","100 m"),
  spline_test_row(spline_anova_region500,"summer_EVI_buffer500","NS","500 m"),
  spline_test_row(spline_anova_region1000,"summer_EVI_buffer1000","NS","1,000 m")
)
print(Supplementary_Table_24)

curves_region <- bind_rows(curve_region100, curve_region500, curve_region1000)
thresholds_region <- threshold_rows(curves_region,"NS")
Supplementary_Table_25 <- thresholds_region
print(Supplementary_Table_25)
figure3b <- curve_plot(curves_region,thresholds_region,"NS",region_colours)
if (interactive()) print(figure3b)
figure3 <- ((figure3a + theme(legend.position="none")) /
               (figure3b + theme(legend.position="bottom"))) + plot_annotation(tag_levels="a")
if (interactive()) print(figure3)

rm(curve_region100, curve_region500, curve_region1000)
invisible(gc())

# 17. Full 27-item CDI dataset: Supplementary Tables 2, 5-6 and sensitivity models --

Supplementary_Table_02_100m <- descriptive(full27_100,binary=TRUE,exposure="summer_EVI_buffer100")
print(Supplementary_Table_02_100m)
alpha27_100 <- psych::alpha(full27_100[cdi27_items],check.keys=FALSE,warnings=TRUE)
CDI27_alpha_100m <- alpha27_100$total
print(CDI27_alpha_100m)

Supplementary_Table_02_500m <- descriptive(full27_500,binary=TRUE,exposure="summer_EVI_buffer500")
print(Supplementary_Table_02_500m)
alpha27_500 <- psych::alpha(full27_500[cdi27_items],check.keys=FALSE,warnings=TRUE)
CDI27_alpha_500m <- alpha27_500$total
print(CDI27_alpha_500m)

Supplementary_Table_02_1000m <- descriptive(full27_1000,binary=TRUE,exposure="summer_EVI_buffer1000")
print(Supplementary_Table_02_1000m)
alpha27_1000 <- psych::alpha(full27_1000[cdi27_items],check.keys=FALSE,warnings=TRUE)
CDI27_alpha_1000m <- alpha27_1000$total
print(CDI27_alpha_1000m)

model_full27_continuous100 <- lm(
  CDI_total ~
    summer_EVI_buffer100 +
    age + gender + Urban +
    fam_parent_relation + fam_econ_status + fam_father_relation +
    fam_mother_relation + risk_selfharm_history + risk_family_suicide +
    risk_family_mental + risk_self_mental + life_family_conflict +
    life_parent_abuse + life_family_separation + life_school_dislike +
    life_school_bullying + life_academic_stress,
  data = full27_100,
  weights = weight100,
  na.action = na.fail
)

model_full27_continuous500 <- lm(
  CDI_total ~
    summer_EVI_buffer500 +
    age + gender + Urban +
    fam_parent_relation + fam_econ_status + fam_father_relation +
    fam_mother_relation + risk_selfharm_history + risk_family_suicide +
    risk_family_mental + risk_self_mental + life_family_conflict +
    life_parent_abuse + life_family_separation + life_school_dislike +
    life_school_bullying + life_academic_stress,
  data = full27_500,
  weights = weight500,
  na.action = na.fail
)

model_full27_continuous1000 <- lm(
  CDI_total ~
    summer_EVI_buffer1000 +
    age + gender + Urban +
    fam_parent_relation + fam_econ_status + fam_father_relation +
    fam_mother_relation + risk_selfharm_history + risk_family_suicide +
    risk_family_mental + risk_self_mental + life_family_conflict +
    life_parent_abuse + life_family_separation + life_school_dislike +
    life_school_bullying + life_academic_stress,
  data = full27_1000,
  weights = weight1000,
  na.action = na.fail
)

Sensitivity_full27_continuous <- summarize_models(list(model_full27_continuous100, model_full27_continuous500, model_full27_continuous1000))
print(Sensitivity_full27_continuous)

full27_continuous_iqr <- bind_rows(
  iqr_effect(model_full27_continuous100, "summer_EVI_buffer100", full27_100, "100 m", logistic=FALSE),
  iqr_effect(model_full27_continuous500, "summer_EVI_buffer500", full27_500, "500 m", logistic=FALSE),
  iqr_effect(model_full27_continuous1000, "summer_EVI_buffer1000", full27_1000, "1,000 m", logistic=FALSE)
)

Sensitivity_full27_continuous_IQR <- full27_continuous_iqr
print(Sensitivity_full27_continuous_IQR)

rm(model_full27_continuous100, model_full27_continuous500, model_full27_continuous1000)
invisible(gc())

model_full27_binary100 <- glm(
  depression ~
    summer_EVI_buffer100 +
    age + gender + Urban +
    fam_parent_relation + fam_econ_status + fam_father_relation +
    fam_mother_relation + risk_selfharm_history + risk_family_suicide +
    risk_family_mental + risk_self_mental + life_family_conflict +
    life_parent_abuse + life_family_separation + life_school_dislike +
    life_school_bullying + life_academic_stress,
  data = full27_100,
  weights = weight100,
  family = binomial()
)

model_full27_binary500 <- glm(
  depression ~
    summer_EVI_buffer500 +
    age + gender + Urban +
    fam_parent_relation + fam_econ_status + fam_father_relation +
    fam_mother_relation + risk_selfharm_history + risk_family_suicide +
    risk_family_mental + risk_self_mental + life_family_conflict +
    life_parent_abuse + life_family_separation + life_school_dislike +
    life_school_bullying + life_academic_stress,
  data = full27_500,
  weights = weight500,
  family = binomial()
)

model_full27_binary1000 <- glm(
  depression ~
    summer_EVI_buffer1000 +
    age + gender + Urban +
    fam_parent_relation + fam_econ_status + fam_father_relation +
    fam_mother_relation + risk_selfharm_history + risk_family_suicide +
    risk_family_mental + risk_self_mental + life_family_conflict +
    life_parent_abuse + life_family_separation + life_school_dislike +
    life_school_bullying + life_academic_stress,
  data = full27_1000,
  weights = weight1000,
  family = binomial()
)


Supplementary_Table_05 <- summarize_models(list(model_full27_binary100, model_full27_binary500, model_full27_binary1000))
print(Supplementary_Table_05)

Supplementary_Table_05_raw_logodds <- summarize_models(list(model_full27_binary100, model_full27_binary500, model_full27_binary1000), standardized=FALSE)
print(Supplementary_Table_05_raw_logodds)

binary_iqr <- bind_rows(
  iqr_effect(model_full27_binary100, "summer_EVI_buffer100", full27_100, "100 m", logistic=TRUE),
  iqr_effect(model_full27_binary500, "summer_EVI_buffer500", full27_500, "500 m", logistic=TRUE),
  iqr_effect(model_full27_binary1000, "summer_EVI_buffer1000", full27_1000, "1,000 m", logistic=TRUE)
)

Supplementary_Table_06 <- binary_iqr
print(Supplementary_Table_06)

rm(model_full27_binary100, model_full27_binary500, model_full27_binary1000)
invisible(gc())

# 18. Continuous-exposure balance: Supplementary Figures 4-9 ----------------

balance_main100 <- cobalt::bal.tab(
  stats::reformulate(c(balance_covariates),response="summer_EVI_buffer100"), data=main100, weights=main100$weight100,
  stats="correlations", un=TRUE, thresholds=c(cor=.10)
)
Supplementary_Figure_4_balance <- balance_main100$Balance %>% tibble::rownames_to_column("Covariate")
print(Supplementary_Figure_4_balance)
plot_balance_main100 <- cobalt::love.plot(
  balance_main100, stats="correlations", abs=TRUE,
  thresholds=c(cor=.10), var.names=balance_labels,
  sample.names=c("Unadjusted","Adjusted")
)
if (interactive()) print(plot_balance_main100)

balance_main500 <- cobalt::bal.tab(
  stats::reformulate(c(balance_covariates),response="summer_EVI_buffer500"), data=main500, weights=main500$weight500,
  stats="correlations", un=TRUE, thresholds=c(cor=.10)
)
Supplementary_Figure_5_balance <- balance_main500$Balance %>% tibble::rownames_to_column("Covariate")
print(Supplementary_Figure_5_balance)
plot_balance_main500 <- cobalt::love.plot(
  balance_main500, stats="correlations", abs=TRUE,
  thresholds=c(cor=.10), var.names=balance_labels,
  sample.names=c("Unadjusted","Adjusted")
)
if (interactive()) print(plot_balance_main500)

balance_main1000 <- cobalt::bal.tab(
  stats::reformulate(c(balance_covariates),response="summer_EVI_buffer1000"), data=main1000, weights=main1000$weight1000,
  stats="correlations", un=TRUE, thresholds=c(cor=.10)
)
Supplementary_Figure_6_balance <- balance_main1000$Balance %>% tibble::rownames_to_column("Covariate")
print(Supplementary_Figure_6_balance)
plot_balance_main1000 <- cobalt::love.plot(
  balance_main1000, stats="correlations", abs=TRUE,
  thresholds=c(cor=.10), var.names=balance_labels,
  sample.names=c("Unadjusted","Adjusted")
)
if (interactive()) print(plot_balance_main1000)

balance_region100 <- cobalt::bal.tab(
  stats::reformulate(c(balance_covariates, "NS"),response="summer_EVI_buffer100"), data=region100, weights=region100$weight100,
  stats="correlations", un=TRUE, thresholds=c(cor=.10)
)
Supplementary_Figure_7_balance <- balance_region100$Balance %>% tibble::rownames_to_column("Covariate")
print(Supplementary_Figure_7_balance)
plot_balance_region100 <- cobalt::love.plot(
  balance_region100, stats="correlations", abs=TRUE,
  thresholds=c(cor=.10), var.names=balance_labels,
  sample.names=c("Unadjusted","Adjusted")
)
if (interactive()) print(plot_balance_region100)

balance_region500 <- cobalt::bal.tab(
  stats::reformulate(c(balance_covariates, "NS"),response="summer_EVI_buffer500"), data=region500, weights=region500$weight500,
  stats="correlations", un=TRUE, thresholds=c(cor=.10)
)
Supplementary_Figure_8_balance <- balance_region500$Balance %>% tibble::rownames_to_column("Covariate")
print(Supplementary_Figure_8_balance)
plot_balance_region500 <- cobalt::love.plot(
  balance_region500, stats="correlations", abs=TRUE,
  thresholds=c(cor=.10), var.names=balance_labels,
  sample.names=c("Unadjusted","Adjusted")
)
if (interactive()) print(plot_balance_region500)

balance_region1000 <- cobalt::bal.tab(
  stats::reformulate(c(balance_covariates, "NS"),response="summer_EVI_buffer1000"), data=region1000, weights=region1000$weight1000,
  stats="correlations", un=TRUE, thresholds=c(cor=.10)
)
Supplementary_Figure_9_balance <- balance_region1000$Balance %>% tibble::rownames_to_column("Covariate")
print(Supplementary_Figure_9_balance)
plot_balance_region1000 <- cobalt::love.plot(
  balance_region1000, stats="correlations", abs=TRUE,
  thresholds=c(cor=.10), var.names=balance_labels,
  sample.names=c("Unadjusted","Adjusted")
)
if (interactive()) print(plot_balance_region1000)
