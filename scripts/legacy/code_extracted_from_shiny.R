library(scales)
library(sf)
library(tidyverse)
library(ggrepel)
library(ggsci)
library(patchwork)
library(tidyverse)
library(patchwork)
library(BAPC)
library(INLA)
library(dplyr)
library(data.table)
library(ff)
library(bigmemory)
library(dplyr)



load("/Users/mac/Desktop/GBD最新版本/shinyGBD_V2.37/GBD.Rdata")
load("/Users/mac/Desktop/GBD最新版本/shinyGBD_V2.37/GBDpop1990_2100.Rdata")
load("/Users/mac/Desktop/GBD最新版本/shinyGBD_V2.37/population231.Rdata")





########fig2
seg_apcAuto2021 = function(dfx = dfx, labx = "xxx", decx = 3) {
  library(dplyr)
  library(ggplot2)
  library(segmented)
  dfx <- dfx %>% 
    filter(val>0) %>% 
    filter(year>1989)
  # 仅保留所需的列
  df1 <- dfx %>% dplyr::select(year, val)
  
  # 初始 GLM 拟合
  base_model <- tryCatch(glm(log(val) ~ year, data = df1), error = function(e) return(NULL))
  if (is.null(base_model)) stop("GLM model failed.")
  
  # 使用 selgmented 自动选择断点（最多 5 个）
  segmented_model <- tryCatch(
    selgmented(base_model, seg.Z = ~ year, type = "bic", Kmax = 5),
    error = function(e) stop("Segmented model fitting failed.")
  )
  
  # 提取斜率数据
  slope_data <- slope(segmented_model)$year %>% as.data.frame() %>%
    rename("slope" = 1, "low" = 4, "up" = 5)
  t_vals <- slope(segmented_model)$year[, 3]
  
  slope_data <- slope_data %>%
    mutate(
      APC = (exp(slope) - 1) * 100,
      APC_CI_95_l = (exp(low) - 1) * 100,
      APC_CI_95_u = (exp(up) - 1) * 100,
      APC_SE = (APC_CI_95_u - APC) / 1.96,
      t_value = t_vals,
      p_value = 2 * (1 - pt(abs(t_value), df = Inf))
    )
  
  # 计算 AAPC
  segment_breaks <- c(min(df1$year), segmented_model$psi[, 2], max(df1$year))
  segment_lengths <- diff(segment_breaks)
  total_years <- sum(segment_lengths)
  
  AAPC <- sum(slope_data$APC * segment_lengths) / total_years
  AAPC_SE <- sqrt(sum((segment_lengths^2 * slope_data$APC_SE^2))) / total_years
  AAPC_lower_CI <- AAPC - 1.96 * AAPC_SE
  AAPC_upper_CI <- AAPC + 1.96 * AAPC_SE
  z_value <- AAPC / AAPC_SE
  AAPC_p_value <- 2 * (1 - pnorm(abs(z_value)))
  
  AAPC_results <- data.frame(
    AAPC = AAPC,
    AAPC_CI_95_l = AAPC_lower_CI,
    AAPC_CI_95_u = AAPC_upper_CI,
    p_value = AAPC_p_value
  ) %>%
    mutate(x = sprintf(
      paste0("AAPC = %.", decx, "f (95%% CI: %.", decx, "f - %.", decx, "f), Pval = %.", decx, "f"),
      AAPC, AAPC_CI_95_l, AAPC_CI_95_u, p_value
    ))
  
  # 绘图
  breakpoints <- sort(as.integer(segmented_model$psi[, 2]))
  breakpoints <- c(min(df1$year), breakpoints, max(df1$year))
  segment_labels <- paste0(breakpoints[-length(breakpoints)], "-", breakpoints[-1])
  
  df11 <- df1 %>%
    mutate(segment = cut(year, breaks = breakpoints, labels = segment_labels, include.lowest = TRUE))
  
  my.fitted <- fitted(segmented_model)
  my.model <- data.frame(year = df11$year, val = my.fitted)
  dft <- df11 %>% filter(year %in% breakpoints)
  
  p2 <- ggplot() +
    geom_line(data = my.model, aes(x = year, y = exp(val)), color = "red") +
    geom_point(data = df11, aes(year, val), color = "#7B68EE", size = 1) +
    geom_vline(xintercept = breakpoints, linetype = "dashed") +
    scale_x_continuous(
      breaks = seq(min(df11$year), max(df11$year), by = 5)
    ) +
    annotate("text", x = breakpoints, y = dft$val, label = as.character(breakpoints),
             vjust = -1, hjust = -0.1, color = "black", size = 3.5) +
    theme_bw() +
    labs(x = "Time", y = unique(dfx$measure_name)) +
    theme(
      axis.text.x = element_text(size = 14, face = "bold"),
      axis.text.y = element_text(size = 14, face = "bold"),
      axis.title.x = element_text(size = 16, face = "bold"),
      axis.title.y = element_text(size = 16, face = "bold"),
      legend.text = element_text(size = 14, face = "bold"),
      legend.title = element_text(size = 16, face = "bold"),
      strip.text = element_text(size = 16, face = "bold"),
      plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
    )
  
  rownames(slope_data) <- segment_labels
  slope_data <- slope_data %>%
    dplyr::select(APC, APC_CI_95_l, p_value, APC_CI_95_u) %>%
    mutate(APC_95_CI = sprintf(
      paste0("%.", decx, "f (%.", decx, "f - %.", decx, "f)"),
      APC, APC_CI_95_l, APC_CI_95_u
    ))
  
  return(list(
    dfx = dfx,
    aapc = AAPC_results,
    p = p2,
    apcslope = slope_data,
    plotdata = my.model
  ))
}





##########fig3
age_twofigProp = function(dfx = dfx, labx = "Number of cases", color_scheme = 2) {
  dfx = dfx %>% mutate(age_name = if_else(age_name %in% c("80-84", "85-89", "90-94"),
                                          paste(age_name, "years"), age_name))
  dfage = dfage %>% mutate(age_name = if_else(age_name %in% c("80-84", "85-89", "90-94"),
                                              paste(age_name, "years"), age_name))
  
  if (length(unique(dfx$age_id)) < 2 || length(unique(dfx$year)) > 1) {
    return(
      ggplot() +
        geom_text(aes(x = 0.5, y = 0.5, label = "Oops, your data is not suitable for this plot"),
                  size = 12, fontface = "bold") +
        theme_void()
    )
  }
  
  dfid = dfx %>%
    select(age_id, age_name) %>%
    distinct(age_id, .keep_all = TRUE) %>%
    left_join(., dfage) %>%
    arrange(id)
  dfx = left_join(dfx, dfid) %>% filter(!is.na(id))
  dfx$age_name <- factor(dfx$age_name, levels = unique(dfid$age_name[order(dfid$id)]))
  sexx = unique(dfx$sex_name)
  
  if ("Male" %in% sexx && "Female" %in% sexx) {
    dfx1 = dfx %>% filter(sex_name != "Both") %>%
      mutate(val = ifelse(sex_name == "Male", -val, val))
    
    y_max1 <- max((dfx1$val))
    y_max2 <- min((dfx1$val))
    num_rei_names = length(unique(dfx$cause_name))
    
    base_theme <- theme_bw() +
      theme(
        axis.text.x = element_text(size = 12, face = "bold"),
        axis.text.y = element_text(size = 12, face = "bold"),
        axis.title.x = element_text(size = 14, face = "bold"),
        axis.title.y = element_text(size = 14, face = "bold"),
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12, face = "bold"),
        strip.text = element_text(size = 14, face = "bold")
      )
    
    if (num_rei_names < 8) {
      px = ggplot(dfx1, aes(x = age_name, y = val, fill = cause_name)) +
        geom_bar(stat = "identity", position = "stack", color = "black") +
        scale_y_continuous(labels = function(x) scales::label_number()(abs(x))) +
        geom_hline(yintercept = 0, color = "black") +
        coord_flip() +
        labs(x = "", y = labx, fill = "Cause Name") +
        base_theme +
        annotate("text", x = Inf, y = y_max1, label = "Female", hjust = -0.1, vjust = 1, size = 5, fontface = "bold") +
        annotate("text", x = Inf, y = y_max2, label = "Male", hjust = -0.1, vjust = 1, size = 5, fontface = "bold")
      
      if (color_scheme %in% datacolor$Name) {
        color_function <- datacolor$Scales2[datacolor$Name == color_scheme]
        px <- px + eval(parse(text = color_function))
      }
      
    } else {
      colors <- c(pal_npg("nrc", alpha = 0.7)(9),
                  pal_aaas("default", alpha = 0.7)(9),
                  pal_flatui("default", alpha = 0.7)(8),
                  pal_lancet("lanonc", alpha = 0.7)(7))
      
      px = ggplot(dfx1, aes(x = age_name, y = val, fill = cause_name)) +
        geom_bar(stat = "identity", position = "stack", color = "black") +
        scale_y_continuous(labels = function(x) scales::label_number()(abs(x))) +
        geom_hline(yintercept = 0, color = "black") +
        scale_fill_manual(values = colors) +
        coord_flip() +
        labs(x = "", y = labx, fill = "Cause Name") +
        base_theme +
        annotate("text", x = Inf, y = y_max1, label = "Female", hjust = -0.1, vjust = 1, size = 5, fontface = "bold") +
        annotate("text", x = Inf, y = y_max2, label = "Male", hjust = -0.1, vjust = 1, size = 5, fontface = "bold")
    }
    
  } else if (length(sexx) == 3) {
    return(
      ggplot() +
        geom_text(aes(x = 0.5, y = 0.5, label = "Oops, check your sex name"),
                  size = 12, fontface = "bold") +
        theme_void()
    )
    
  } else {
    num_rei_names = length(unique(dfx$cause_name))
    base_theme <- theme_classic() +
      theme(
        axis.text.x = element_text(size = 12, face = "bold", angle = 90, hjust = 1),
        axis.text.y = element_text(size = 12, face = "bold"),
        axis.title.x = element_text(size = 14, face = "bold"),
        axis.title.y = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12, face = "bold"),
        legend.title = element_text(size = 14, face = "bold")
      )
    
    if (num_rei_names < 8) {
      p1 = ggplot(dfx, aes(x = age_name, y = val, fill = cause_name)) +
        geom_bar(stat = "identity", position = "stack") +
        labs(x = "", y = labx, fill = "") +
        scale_y_continuous(labels = scales::label_number(unit = "K")) +
        base_theme +
        theme(legend.position = "none")
      
      if (color_scheme %in% datacolor$Name) {
        color_function <- datacolor$Scales2[datacolor$Name == color_scheme]
        p1 <- p1 + eval(parse(text = color_function))
      }
      
    } else {
      colors <- c(pal_npg("nrc", alpha = 0.7)(9),
                  pal_aaas("default", alpha = 0.7)(9),
                  pal_flatui("default", alpha = 0.7)(8),
                  pal_lancet("lanonc", alpha = 0.7)(7))
      
      p1 = ggplot(dfx, aes(x = age_name, y = val, fill = cause_name)) +
        geom_bar(stat = "identity", position = "stack") +
        labs(x = "", y = labx, fill = "") +
        scale_fill_manual(values = colors) +
        scale_y_continuous(labels = scales::label_number(unit = "K")) +
        base_theme +
        theme(legend.position = "none")
    }
    
    # 第二个图：比例图
    dfx2 <- dfx %>%
      group_by(age_name) %>%
      mutate(total_val = sum(val)) %>%
      mutate(proportion = val / total_val)
    
    if (num_rei_names < 8) {
      p2 = ggplot(dfx2, aes(x = age_name, y = proportion * 100, fill = cause_name)) +
        geom_bar(stat = "identity", position = "stack") +
        scale_y_continuous(labels = scales::percent_format(scale = 1)) +
        labs(x = "", y = "Percentage", fill = "") +
        base_theme
      
      if (color_scheme %in% datacolor$Name) {
        color_function <- datacolor$Scales2[datacolor$Name == color_scheme]
        p2 <- p2 + eval(parse(text = color_function))
      }
      
    } else {
      colors <- c(pal_npg("nrc", alpha = 0.5)(9),
                  pal_aaas("default", alpha = 0.7)(9),
                  pal_flatui("default", alpha = 0.8)(8),
                  pal_lancet("lanonc", alpha = 0.7)(7))
      
      p2 = ggplot(dfx2, aes(x = age_name, y = proportion * 100, fill = cause_name)) +
        geom_bar(stat = "identity", position = "stack") +
        scale_fill_manual(values = colors) +
        scale_y_continuous(labels = scales::percent_format(scale = 1)) +
        labs(x = "", y = "Percentage", fill = "") +
        base_theme
    }
    
    px = p1 + p2
  }
  
  return(px)
}


##########fig4
Decomp2021=function(dfx=dfx,labx=labx,y1=y1,y2=y2,add=T,color_expr = "scale_fill_npg()"){
  
  ## Rate
  dfx=dfx 
  
  ## Pop
  pop=population %>% filter(location_id %in% unique(dfx$location_id)) %>% 
    filter(age_id %in% unique(dfx$age_id)) %>% 
    filter(sex_id %in% unique(dfx$sex_id)) %>% 
    filter(year %in% c(y1,y2)) %>% 
    select(age_id,location_id,sex_id,year,val)
  
  #计算1990,2023年全人群的年龄构成
  # Assuming your data frame is named 'pop'
  pop_summary <- pop %>%
    group_by(year) %>%
    mutate(total_population = sum(val)) %>%  # Calculate total population for each year
    mutate(proportion = val / total_population) %>%  # Calculate proportion for each age group
    ungroup() %>% mutate(pop=val) %>% select(-val)
  
  dfy=left_join(dfx,pop_summary) %>% 
    select(location_name,age_name,sex_name,year,val,total_population,proportion,pop)
  
  # Function to calculate effects for a given dataset
  calculate_effects <- function(dfx) {
    # Split the data into 1990 and 2023 data frames
    df_1990 <- dfx %>% filter(year == y1)
    df_2023 <- dfx %>% filter(year == y2)
    
    # Calculate a_effect using the given formula
    a_effect <- round((sum(df_2023$proportion * df_1990$total_population * df_1990$val) + 
                         sum(df_2023$proportion * df_2023$total_population * df_2023$val)) / 3 +
                        (sum(df_2023$proportion * df_1990$total_population * df_2023$val) + 
                           sum(df_2023$proportion * df_2023$total_population * df_1990$val)) / 6 -
                        (sum(df_1990$proportion * df_1990$total_population * df_1990$val) + 
                           sum(df_1990$proportion * df_2023$total_population * df_2023$val)) / 3 -
                        (sum(df_1990$proportion * df_1990$total_population * df_2023$val) + 
                           sum(df_1990$proportion * df_2023$total_population * df_1990$val)) / 6, 3)
    
    # Calculate p_effect using the given formula
    p_effect <- round((sum(df_1990$proportion * df_2023$total_population * df_1990$val) + 
                         sum(df_2023$proportion * df_2023$total_population * df_2023$val)) / 3 +
                        (sum(df_1990$proportion * df_2023$total_population * df_2023$val) + 
                           sum(df_2023$proportion * df_2023$total_population * df_1990$val)) / 6 -
                        (sum(df_1990$proportion * df_1990$total_population * df_1990$val) + 
                           sum(df_2023$proportion * df_1990$total_population * df_2023$val)) / 3 -
                        (sum(df_1990$proportion * df_1990$total_population * df_2023$val) + 
                           sum(df_2023$proportion * df_1990$total_population * df_1990$val)) / 6, 3)
    
    # Calculate r_effect using the given formula
    r_effect <- round((sum(df_1990$proportion * df_1990$total_population * df_2023$val) + 
                         sum(df_2023$proportion * df_2023$total_population * df_2023$val)) / 3 +
                        (sum(df_1990$proportion * df_2023$total_population * df_2023$val) + 
                           sum(df_2023$proportion * df_1990$total_population * df_2023$val)) / 6 -
                        (sum(df_1990$proportion * df_1990$total_population * df_1990$val) + 
                           sum(df_2023$proportion * df_2023$total_population * df_1990$val)) / 3 -
                        (sum(df_1990$proportion * df_2023$total_population * df_1990$val) + 
                           sum(df_2023$proportion * df_1990$total_population * df_1990$val)) / 6, 3)
    
    # Calculate the overall difference
    overall_difference <- round(a_effect + p_effect + r_effect, 2)
    
    # Calculate the percentage contributions
    a_percent <- round(a_effect / overall_difference * 100, 2)
    p_percent <- round(p_effect / overall_difference * 100, 2)
    r_percent <- round(r_effect / overall_difference * 100, 2)
    
    # Combine the results into a data frame
    data.frame(
      Overall_Difference = round(overall_difference/100000,2),
      Aging = round(a_effect/100000,2),
      Population = round(p_effect/100000,2),
      Epidemiological_Change = round(r_effect/100000,2),
      Aging_Percentage = a_percent,
      Population_Percentage = p_percent,
      Epidemiological_Change_Percentage = r_percent
    )
  }
  
  # Group the data by sex and apply the calculate_effects function to each group
  combined_effects <- dfy %>% mutate(group=paste0(location_name,sex_name)) %>% 
    group_by(group) %>%
    group_modify(~ calculate_effects(.x)) %>%
    ungroup() 
  
  a=dfy %>% select(location_name,sex_name) %>% unique() %>% 
    mutate(group=paste0(location_name,sex_name)) %>% filter(group %in% combined_effects$group)
  # View the combined data frame
  combined_effects=left_join(a,combined_effects)
  dfp=combined_effects %>% select(1:7) %>% 
    gather("Effect","Value",-location_name,-sex_name,-group)
  
  fill_fun <- tryCatch({
    eval(parse(text = gsub("\\(\\)", "", color_expr)))
  }, error = function(e) {
    warning("颜色函数解析失败，使用默认 scale_fill_npg")
    ggsci::scale_fill_npg
  })
  p1 <- ggplot(dfp %>% filter(!Effect == "Overall_Difference"), aes(x = location_name, y = Value, fill = Effect)) +
    geom_bar(stat = "identity", position = "stack") +
    coord_flip() + 
    facet_wrap(~sex_name) +
    scale_y_continuous(labels = label_number(unit = "K")) +
    labs(x = "", y = labx, fill = "") +
    fill_fun() +  # 这里动态填色
    theme_bw() +
    theme(
      strip.background = element_blank(),
      legend.position = "top",
      legend.title = element_text(size = 14, face = "bold"),  # 图例标题加粗变大
      legend.text = element_text(size = 12, face = "bold"),   # 图例项加粗
      axis.text.x = element_text(size = 12, face = "bold", angle = 45, hjust = 1),
      axis.text.y = element_text(size = 12, face = "bold"),
      axis.title.x = element_text(size = 14, face = "bold"),  # x轴标题加粗变大
      axis.title.y = element_text(size = 14, face = "bold")   # y轴标题加粗变大
    )
  
  p2=p1+geom_point(data=dfp %>% filter(Effect == "Overall_Difference"), 
                   mapping=aes(x=location_name,y= Value),
                   fill='black',color='black',size=3)
  if(add){
    p=p2
  } else{
    p=p1
  }
  
  return(list(combined_effects=combined_effects,p1=p))
}






#fig5

apc2035New=function(dfx=dfx,preyear=2040,addzero=T,CI=F){
  # locid=1
  # locid=1
  agename2035 <- data.frame(
    AgeGrp = c("0-4", "5-9", "10-14", "15-19", "20-24", "25-29", "30-34", "35-39", "40-44", "45-49", "50-54", "55-59", "60-64", "65-69", "70-74", "75-79", "80-84", "85-89", "90-94", "95-99", "100+")
  )
  agename2035$age_id <- c(1,6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 30, 31, 32, 235, 235)
  # preyear=2035
  #loc=locdf2035 %>% filter(location_id==unique(dfx$location_id))
  print(unique((dfx$location_name)))
  ########################
  ### select one contry
  dfNum = dfx 
  
  ### cases number
  agegroup=dfNum %>% select(age_id,age_name) %>% unique() %>% arrange(age_id)
  Num_1 = dfNum %>% filter(metric_name=="Number") %>% ## number of case
    select(year,val,age_id) %>% 
    mutate(val=round(val,0))
  xg=setdiff(c(1,6:20,30,31,32,235), unique(Num_1$age_id))
  Numage=tibble(year=rep(c(1990:2023),length(xg)),
                val=0,
                age_id=rep(xg,each=34)
  )
  ### cases number
  agegroup=dfNum %>% select(age_id,age_name) %>% unique() %>% arrange(age_id)
  # Num = dfNum %>% filter(metric_name=="Number") %>% ## number of case
  #   select(year,val,age_id) %>% 
  #   mutate(val=round(val,0)) %>% # change to interger
  #   spread(age_id,val)%>% select(-1) %>% as.data.frame()
  Numx=rbind(Numage,Num_1) 
  Num=rbind(Numage,Num_1) %>% 
    spread(age_id,val)%>% select(-1) %>% as.data.frame()
  
  ### bing to five age group
  ## We have 5 age groups case
  #"0-19"  "20 to 39"  "40 to 59" "60 to 79" "80+"
  Num17 = Num 
  ## predict
  PreNum= tibble(year=rep(c(2024:preyear),each=length(colnames(Num17))),
                 ageid=rep(c(colnames(Num17)),preyear-2023),
                 val=NA) %>% 
    #mutate(ageid=as.integer(ageid),ageid=factor(ageid,level=agegroup$age_id)) %>% 
    spread(ageid,val)%>% select(-1) %>% as.data.frame() %>% 
    select(colnames(Num))
  
  x=dfage %>% filter(age_id %in% as.numeric(colnames(PreNum)))
  apcNum=rbind(Num17,PreNum)
  colnames(apcNum) = x$age_name
  #colnames(apcNum) = c(agegroup$age_name)
  rownames(apcNum) = 1990:preyear
  ## We have 5 age groups population
  #"0-19"  "20 to 39"  "40 to 59" "60 to 79" "80+"
  
  ########################
  ## Populations from GBD2100
  dfpop=GBDpop1990_2100 %>% filter(year %in% c(1990:preyear)) %>% # here with 2035
    filter(age_id %in% unique(Numx$age_id)) %>% 
    filter(location_id%in% unique(dfx$location_id)) %>% ## location name, should be consist with location_id
    filter(sex_name %in% unique(dfx$sex_name)) %>% select(-location_id,-location_name,-age_name,-sex_name) %>% 
    spread(age_id,val) %>%select(-1) %>% as.data.frame()
  
  Pop17=dfpop
  colnames(Pop17)= colnames(apcNum)
  ########################
  ## Apc-list with World (WHO 2000-2025) Standards database 
  data(whostandard)
  wstand =c(whostandard[1:4,2])/100
  # 标准年龄结构数据age_stand
  #  age_stand <- read.csv("age_stand.csv")
  wstand <- c(age_stand$std_population[1:2] %>% as.numeric() %>% sum(),
              age_stand$std_population[3:21] %>% as.numeric())/sum(age_stand$std_population[1:21])
  wstandx=data.frame(x=  wstand)
  wstandx$age_id=c(1,6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 30, 31, 32, 235)
  standpop=wstandx %>%   filter(age_id %in% unique(Numx$age_id)) 
  wstand2035=wstandx %>% filter(age_id %in% agegroup$age_id) %>% pull(x)
  
  # Calculate the total sum of the 'x' column
  total_sum <- sum(standpop$x)
  # Calculate the proportion for each age_id
  standpop$proportion <- standpop$x / total_sum
  if(addzero){
    apcNum = apcNum
    Pop17 =  Pop17
    standpop=standpop
  } else {
    # Detect columns with all 0 values
    # zero_cols <- Num17 %>%
    #   select_if(~all(. == 0))
    agelength=setdiff(as.numeric(colnames(Num17)),unique(dfx$age_id))
    zero_cols <- Num17 %>% select(as.character(agelength))
    # Remove the zero columns
    apcNum_updated <- Num17 %>%
      select(-all_of(names(zero_cols)))
    
    standpop=standpop %>% filter(age_id %in% colnames(apcNum_updated))
    x=dfage %>%  filter(age_id %in% colnames(apcNum_updated))
    apcNum = apcNum %>% select(x$age_name)
    Pop17 =  Pop17  %>% select(x$age_name)
    
  }
  
  
  
  
  
  ## Apc-list
  gloAPC = APCList(apcNum, Pop17, gf=5,agelab=colnames(Pop17))
  print(gloAPC)
  # perform retrospective projection for 16 years, see section 5
  np=preyear-2023
  #glores = BAPC(gloAPC, predict=list(npredict=np, retro=TRUE))
  
  ## Apc-list with World (WHO 2000-2025) Standards database 
  # Define the function to perform the BAPC analysis
  perform_BAPC <- function() {
    tryCatch({
      print("rw2")
      # First attempt
      glores <- BAPC(gloAPC, predict=list(npredict=np, retro=TRUE),
                     verbose=FALSE,
                     secondDiff = FALSE,
                     model=list(age=list(model="rw2",
                                         prior = "loggamma", param = c(1, 0.00005)),
                                period=list(include=TRUE, model="rw1",
                                            prior = "loggamma", param = c(1, 0.00005)),
                                cohort=list(include=TRUE, model="rw2",
                                            prior = "loggamma", param = c(1, 0.00005)),
                                overdis=list(include=TRUE, model="iid",
                                             prior = "loggamma", param = c(1, 0.005))),
                     stdweight=standpop$proportion)
      
      message("First attempt successful.")
      return(glores)
    }, error = function(e) {
      message("First attempt failed: ", e$message)
      message("Attempting second option...")
      print("seconds...")
      # Second attempt
      glores <- BAPC(gloAPC, predict=list(npredict=np, retro=TRUE),
                     verbose=FALSE, 
                     secondDiff = FALSE,
                     stdweight=standpop$proportion)
      message("Second attempt successful.")
      return(glores)
    })
  }
  # Perform the BAPC analysis
  glores <- perform_BAPC()
  # Now you can use glores as needed
  ## 95%CI
  #dfres= qapc(glores, percentiles=c(0.025, 0.5, 0.975))
  #agespec.proj(resci)[[1]]
  
  ########  ########  ########  ########  ########  ########  ########
  ## plot1 ASR
  
  dfax=agestd.rate(glores) %>% as_tibble() %>% 
    dplyr::mutate(Time=1990:preyear,group="ASR") %>% 
    purrr::set_names("val","sd","Time","group") %>% 
    dplyr::mutate(val=val*100000,sd=sd*100000)
  
  # Calculate multiple confidence intervals
  dfa <- dfax %>%
    dplyr::mutate(
      low_50 = val - 0.674 * sd,up_50 = val + 0.674 * sd,
      low_60 = val - 0.841 * sd,up_60 = val + 0.841 * sd,
      low_70 = val - 1.036 * sd,up_70 = val + 1.036 * sd,
      low_80 = val - 1.282 * sd,up_80 = val + 1.282 * sd,
      low_95 = val - 1.96 * sd, up_95 = val + 1.96 * sd
    )
  
  # Plot using ggplot2
  p1=ggplot(data = dfa, aes(Time, val)) +
    geom_point(color = 'black') +
    geom_line(color = '#a696c8') +
    geom_ribbon(aes(ymin = low_95, ymax = up_95), fill = '#6b6ecf', alpha = 0.2) +
    geom_ribbon(aes(ymin = low_80, ymax = up_80), fill = '#9e9ac8', alpha = 0.2) +
    geom_ribbon(aes(ymin = low_70, ymax = up_70), fill = '#bcbddc', alpha = 0.2) +
    geom_ribbon(aes(ymin = low_60, ymax = up_60), fill = '#dadaeb', alpha = 0.2) +
    geom_ribbon(aes(ymin = low_50, ymax = up_50), fill = '#efedf5', alpha = 0.2) +
    geom_point(data = dfa %>% filter(Time > 2023), aes(Time, val), color = "red") +
    geom_line(data = dfa %>% filter(Time > 2023), aes(Time, val), color = "red") +
    geom_vline(xintercept = 2023, linetype = "dashed", color = "grey") +
    scale_x_continuous(breaks = seq(1990, preyear, by = 5)) +
    labs(y="ASR per 100 000",x="Year")+
    theme_classic() +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(size = 14, face = "bold"),
      axis.title.x = element_text(size = 16, face = "bold"),
      axis.title.y = element_text(size = 16, face = "bold"),
      axis.text.x = element_text(size = 14, face = "bold"),
      axis.text.y = element_text(size = 14, face = "bold"),
      legend.text = element_text(size = 14, face = "bold"),
      legend.title = element_text(size = 14, face = "bold"),
      legend.position = "none"
    )
  
  ########  ########  ########  ########  ########  ########  ########
  ## plot1 age specific number
  ########  ########  ########  ########  ########  ########  ########
  ## plot1 ALl age cases
  #BAPC::agestd.proj(result)
  dfax_cases=agestd.proj(glores) %>% as_tibble() %>% 
    dplyr::mutate(Time=1990:preyear,group="Number") %>% 
    purrr::set_names("val","sd","Time","group") 
  
  # Calculate multiple confidence intervals
  dfa_case <- dfax_cases %>%
    dplyr::mutate(
      low_50 = val - 0.674 * sd,up_50 = val + 0.674 * sd,
      low_60 = val - 0.841 * sd,up_60 = val + 0.841 * sd,
      low_70 = val - 1.036 * sd,up_70 = val + 1.036 * sd,
      low_80 = val - 1.282 * sd,up_80 = val + 1.282 * sd,
      low_95 = val - 1.96 * sd, up_95 = val + 1.96 * sd
    )
  
  # Plot using ggplot2
  p1x=ggplot(data = dfa_case, aes(Time, val)) +
    geom_point(color = 'black') +
    geom_line(color = '#a696c8') +
    geom_ribbon(aes(ymin = low_95, ymax = up_95), fill = '#6b6ecf', alpha = 0.2) +
    geom_ribbon(aes(ymin = low_80, ymax = up_80), fill = '#9e9ac8', alpha = 0.2) +
    geom_ribbon(aes(ymin = low_70, ymax = up_70), fill = '#bcbddc', alpha = 0.2) +
    geom_ribbon(aes(ymin = low_60, ymax = up_60), fill = '#dadaeb', alpha = 0.2) +
    geom_ribbon(aes(ymin = low_50, ymax = up_50), fill = '#efedf5', alpha = 0.2) +
    geom_point(data = dfa_case %>% filter(Time > 2023), aes(Time, val), color = "red") +
    geom_line(data = dfa_case %>% filter(Time > 2023), aes(Time, val), color = "red") +
    geom_vline(xintercept = 2023, linetype = "dashed", color = "grey") +
    scale_x_continuous(breaks = seq(1990, preyear, by = 5)) +
    labs(y="Number of cases",x="Year")+
    theme_classic() +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(size = 14, face = "bold"),
      axis.title.x = element_text(size = 16, face = "bold"),
      axis.title.y = element_text(size = 16, face = "bold"),
      axis.text.x = element_text(size = 14, face = "bold"),
      axis.text.y = element_text(size = 14, face = "bold"),
      legend.text = element_text(size = 14, face = "bold"),
      legend.title = element_text(size = 14, face = "bold"),
      legend.position = "none"
    )
  ########  ########  ########  ########  ########  ########  ########
  ## plot1 age specific number
  
  ######################################################################
  ### Age specific rate
  #dfres= glores@agespec.proj
  dfres=BAPC::agespec.rate(glores)
  # Assuming dfres is a list where each element contains data for a specific age group
  age_groups <- names(dfres)
  # Create a function to process each age group
  process_age_group <- function(data, group_name) {
    data %>% as_tibble() %>%
      dplyr::mutate(Time = 1990:preyear, group = group_name) %>%
      purrr::set_names(c("val", "sd","Time", "group"))
  }
  
  # Use map2 from purrr to apply the function to each element in dfres along with the corresponding age group name
  combined_df <- map2_dfr(dfres, age_groups, process_age_group) %>% 
    dplyr::mutate(val=val*100000,sd=sd*100000) %>% 
    dplyr::mutate(
      low_50 = val - 0.674 * sd,up_50 = val + 0.674 * sd,
      low_60 = val - 0.841 * sd,up_60 = val + 0.841 * sd,
      low_70 = val - 1.036 * sd,up_70 = val + 1.036 * sd,
      low_80 = val - 1.282 * sd,up_80 = val + 1.282 * sd,
      low = val - 1.96 * sd, up = val + 1.96 * sd
    ) %>% filter(val>0 )
  
  xage= dfage %>% filter(age_name %in% unique(combined_df$group)) %>% 
    arrange(id)
  combined_df$group=factor(combined_df$group,levels = xage$age_name)
  
  ### ggplot
  p2=ggplot(data=combined_df,aes(Time,val))+
    geom_point(color = '#8ac6d1')+
    geom_line(color = '#8ac6d1')+
    geom_point(data=combined_df %>% filter(Time>2023),aes(Time,val,color="red"))+
    geom_line(data=combined_df %>% filter(Time>2023),aes(Time,val,color="red"))+
    geom_vline(xintercept=2023, linetype="dashed", color = "grey")+
    scale_x_continuous(breaks = seq(1990, preyear, by = 5))+
    facet_wrap(vars(group), ncol = 4,scales = "free")+
    labs(y="Prediction rate")+
    theme_classic()+
    theme(
      strip.background = element_blank(),
      strip.text = element_text(size = 14, face = "bold"),
      axis.title.x = element_text(size = 16, face = "bold"),
      axis.title.y = element_text(size = 16, face = "bold"),
      axis.text.x = element_text(size = 14, face = "bold", angle = 45, hjust = 1, vjust = 1),
      axis.text.y = element_text(size = 14, face = "bold"),
      legend.title = element_text(size = 14, face = "bold"),
      legend.text = element_text(size = 14, face = "bold"),
      legend.position = "none"
    )
  
  if(CI){
    p2=p2+
      geom_ribbon(aes(ymin = low, ymax = up), alpha = 0.2)
    
  } else{
    p2=p2
  }
  
  
  
  ######################################################################
  ### Age specific rate
  #dfres= glores@agespec.proj
  dfres=BAPC::agespec.proj(glores)
  #dfres=BAPC::agespec.proj(glores)
  # Assuming dfres is a list where each element contains data for a specific age group
  age_groups <- names(dfres)
  # Create a function to process each age group
  process_age_group <- function(data, group_name) {
    data %>% as_tibble() %>%
      dplyr::mutate(Time = 1990:preyear, group = group_name) %>%
      purrr::set_names(c("val", "sd","Time", "group"))
  }
  
  # Use map2 from purrr to apply the function to each element in dfres along with the corresponding age group name
  combined_dfcase <- map2_dfr(dfres, age_groups, process_age_group) %>% 
    dplyr::mutate(val=val,sd=sd) %>% 
    dplyr::mutate(
      low_50 = val - 0.674 * sd,up_50 = val + 0.674 * sd,
      low_60 = val - 0.841 * sd,up_60 = val + 0.841 * sd,
      low_70 = val - 1.036 * sd,up_70 = val + 1.036 * sd,
      low_80 = val - 1.282 * sd,up_80 = val + 1.282 * sd,
      low = val - 1.96 * sd, up = val + 1.96 * sd
    ) %>% filter(val>0 )
  
  combined_dfcase $group=factor(combined_dfcase$group,levels = xage$age_name)
  
  ### ggplot
  p3=ggplot(data=combined_dfcase,aes(Time,val))+
    geom_point(color = '#8ac6d1')+
    geom_line(color = '#8ac6d1')+
    #geom_ribbon(aes(ymin = low, ymax = up), alpha = 0.2)+
    geom_point(data=combined_dfcase %>% filter(Time>2023),aes(Time,val,color="red"))+
    geom_line(data=combined_dfcase %>% filter(Time>2023),aes(Time,val,color="red"))+
    geom_vline(xintercept=2023, linetype="dashed", color = "grey")+
    scale_x_continuous(breaks = seq(1990, preyear, by = 5))+
    facet_wrap(vars(group), ncol = 4,scales = "free")+
    labs(y="Prediction cases")+
    theme_classic()+
    theme(
      strip.background = element_blank(),
      strip.text = element_text(size = 14, face = "bold"),        # facet标签
      axis.title.x = element_text(size = 16, face = "bold"),      # x轴标题
      axis.title.y = element_text(size = 16, face = "bold"),      # y轴标题
      axis.text.x = element_text(size = 14, face = "bold", angle = 45, hjust = 1, vjust = 1),  # x轴刻度
      axis.text.y = element_text(size = 14, face = "bold"),       # y轴刻度
      legend.title = element_text(size = 14, face = "bold"),      # 图例标题（尽管已隐藏）
      legend.text = element_text(size = 14, face = "bold"),       # 图例内容
      legend.position = "none"
    )
  
  if(CI){
    p3=p3+
      geom_ribbon(aes(ymin = low, ymax = up), alpha = 0.2)
  } else{
    p3=p3
  }
  
  ######### ggplot with plot asr
  pp1=ggplot(data = dfa, aes(Time, val)) +
    geom_point(color = 'black') +
    geom_line(color = 'black') +
    # 绘制预测部分的置信区间，从深蓝到浅灰色
    geom_ribbon(aes(ymin = low_95, ymax = up_95), fill = '#E2E2E2', alpha = 1) +  # 95%置信区间，最浅的灰色
    geom_ribbon(aes(ymin = low_80, ymax = up_80), fill = '#CBCDD9', alpha = 1) +  # 80%置信区间，浅蓝色
    geom_ribbon(aes(ymin = low_70, ymax = up_70), fill = '#A1A6C8', alpha = 1) +  # 70%置信区间，中度蓝色
    geom_ribbon(aes(ymin = low_60, ymax = up_60), fill = '#6A76B2', alpha = 1) +  # 60%置信区间，深蓝色
    geom_ribbon(aes(ymin = low_50, ymax = up_50), fill = '#013FA5', alpha = 1) +  # 50%置信区间，最深的蓝色
    # 预测部分的点和线条，使用黑色
    #geom_point(data =dfa %>% filter(Time > 2021), aes(Time, val), color = "black") +
    geom_line(data =dfa %>% filter(Time > 2023), aes(Time, val), color = "black") +
    # 添加垂直虚线，表示预测开始的年份2021
    geom_vline(xintercept = 2023, linetype = "dashed", color = "grey") +
    # 设置X轴刻度，从1990到预测年份
    scale_x_continuous(breaks = seq(1990, preyear, by = 10)) +
    # 设置Y轴和X轴标签
    labs(y = "Agestd. rate per 100000", x = "Period") +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(size = 14, face = "bold"),        # 分面标签加粗放大
      legend.position = "none",
      axis.text = element_text(size = 14, face = "bold"),         # 坐标轴刻度
      axis.title = element_text(size = 16, face = "bold"),        # 坐标轴标题
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, size = 1),
      panel.background = element_rect(fill = "transparent", color = NA),
      plot.background = element_rect(fill = "transparent", color = NA)
    )
  
  
  ######### ggplot with plot asr
  pp2=ggplot(data = combined_df, aes(Time, val)) +
    # 历史数据点和线条，使用黑色
    geom_point(color = 'black') +
    geom_line(color = 'black') +
    # 绘制预测部分的置信区间，从深蓝到浅灰色
    geom_ribbon(aes(ymin = low, ymax = up), fill = '#E2E2E2', alpha = 1) +  # 95%置信区间，最浅的灰色
    geom_ribbon(aes(ymin = low_80, ymax = up_80), fill = '#CBCDD9', alpha = 1) +  # 80%置信区间，浅蓝色
    geom_ribbon(aes(ymin = low_70, ymax = up_70), fill = '#A1A6C8', alpha = 1) +  # 70%置信区间，中度蓝色
    geom_ribbon(aes(ymin = low_60, ymax = up_60), fill = '#6A76B2', alpha = 1) +  # 60%置信区间，深蓝色
    geom_ribbon(aes(ymin = low_50, ymax = up_50), fill = '#013FA5', alpha = 1) +  # 50%置信区间，最深的蓝色
    # 预测部分的点和线条，使用黑色
    #geom_point(data = combined_df %>% filter(Time > 2021), aes(Time, val), color = "black") +
    geom_line(data = combined_df %>% filter(Time > 2023), aes(Time, val), color = "black") +
    # 添加垂直虚线，表示预测开始的年份2021
    geom_vline(xintercept = 2023, linetype = "dashed", color = "grey") +
    # 设置X轴刻度，从1990到预测年份
    scale_x_continuous(breaks = seq(1990, preyear, by = 5)) +
    facet_wrap(vars(group), ncol = 4,scales = "free")+
    # 设置Y轴和X轴标签
    labs(y = "Agestd. rate per 100000", x = "Period") +
    # 使用经典主题
    #theme_classic() +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(size = 14, face = "bold"),       # 分面标签
      axis.title = element_text(size = 16, face = "bold"),       # 坐标轴标题
      axis.text = element_text(size = 14, face = "bold"),        # 坐标轴刻度
      axis.text.x = element_text(angle = 0, hjust = 1, vjust = 1, size = 14, face = "bold"),
      legend.position = "none",
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, size = 1),
      panel.background = element_rect(fill = "transparent", color = NA),
      plot.background = element_rect(fill = "transparent", color = NA)
    )
  
  return(list(dfx=dfx,apc_res= glores,p1=p1,p1x=p1x,
              p2=p2,p3=p3,dfasr=dfa,dfcomb=combined_df,
              dfcase=dfa_case,
              combined_dfcase=combined_dfcase,pp1=pp1,pp2=pp2))
}








