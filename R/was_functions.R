explore_was_space <- function(outcome, 
                              outcome_delay,
                              direction, 
                              adj_set_method, 
                              was_method, 
                              weights, 
                              trimming, 
                              logit_sd_caliper,
                              data, 
                              exposures, 
                              candidate_adjust, 
                              default_covariates,
                              family,
                              knowledge=list(),
                              verbose = FALSE
                             ){
    
    if (family == "binomial"){
        outcome_delay <- rep("", length(outcome))
    }
    outcomes <- cbind(outcome, outcome_delay)
    all_result <- list()
    


    #iterate outcomes
    for (i in 1:nrow(outcomes)){
        outcome_result <- list()

        outcome <- outcomes[i, 1]
        outcome_delay <- outcomes[i, 2]
        
        if (verbose){
            message( glue::glue("####### Outcome: {outcome} #######"))
        }
        
        if (direction == "outcome_exposition"){
            ##############################################################################################
            #####################################GET COVARIATES ##########################################
            ##############################################################################################
            #first select outcome related var, then exposition related var
            if (verbose){
                message( glue::glue("Direction: {direction}"))

            }

            

            

            for (asm in adj_set_method){
              if (verbose){
                  message( glue::glue("Adjustment set selection method: {asm}"))

              }
              ############ INTERSECTION BASED method (method 1)
              ############STEPAIC ONLY
              ############
              #Cov are INTERSECTION of var related to outcome and exposition and default cov
              #var are selected using stepAIC
              if (asm == "stepAIC"){
                #compute outcome related subset
                cov_subset <- step_aic_selection(voi = outcome,
                                                 outcome_delay = outcome_delay,
                                                 family = family,
                                                 dt = data, 
                                                 candidates = candidate_adjust,
                                                 default_covariates= default_covariates,
                                                 join_type = "union"
                                                )
                  
                #compute exposition related subset
                step_adj_set <- get_adjustment_sets(dt = data,
                                                    exposures = exposures,
                                                    candidates = cov_subset,
                                                    method = asm,
                                                    default_covariates= default_covariates,
                                                    family = "binomial",
                                                    join_type = "union"
                                                   )
                  
              #Cov are INTERSECTION of var related to outcome and exposition and default cov
              #var are selected using stepAIC with interaction term for pair of var
              } else if (asm == "stepAIC.2"){
                #compute outcome related subset
                cov_subset <- step_aic_selection(voi = outcome, 
                                                 outcome_delay = outcome_delay,
                                                 family = family,
                                                 dt = data, 
                                                 candidates = candidate_adjust,
                                                 default_covariates= default_covariates,
                                                 join_type = "union"
                                                )
                  
                #compute exposition related subset
                step_adj_set <- get_adjustment_sets(dt = data,
                                                    exposures = exposures,
                                                    candidates = cov_subset,
                                                    method = "stepAIC",
                                                    default_covariates= default_covariates,
                                                    family = "binomial",
                                                    join_type = "union",
                                                    scope = 2
                                                   )
                  
              ############UNIV ONLY
              ############
                #Cov are INTERSECTION of var related to outcome and exposition and default cov
                #var are selected using univariate association test
              } else if (asm == "univariate"){
                stopifnot(family == "binomial")
                #compute outcome related subset
                cov_subset <- univ_selection(voi = outcome, 
                                             family = family,
                                             dt = data, 
                                             candidates = candidate_adjust,
                                             default_covariates= default_covariates,
                                             univ_threshold =0.2, 
                                             top_n = FALSE,
                                             join_type = "union"
                                            )
                  
                #compute exposition related subset
                step_adj_set <- get_adjustment_sets(dt = data,
                                                    exposures = exposures,
                                                    candidates = cov_subset,
                                                    method = asm,
                                                    default_covariates= default_covariates,
                                                    family = "binomial",
                                                    join_type = "union"
                                                   )
                  

             } else if (asm == "lasso"){
                  if (glue::glue("{outcome}_{asm}") %in% names(knowledge)){
                        step_adj_set <- knowledge[[glue::glue("{outcome}_{asm}")]]$step_adj_set
                        cov_subset <- knowledge[[glue::glue("{outcome}_{asm}")]]$cov_subset

                      
                        if (verbose){
                            message(glue::glue("Use previous knowledge for : {outcome}_{asm}"))
                        }
                  }else {
                      
                        #compute outcome related subset
                        cov_subset <- lasso_selection(voi = outcome,
                                                         outcome_delay = outcome_delay,
                                                         family = family,
                                                         dt = data, 
                                                         candidates = candidate_adjust,
                                                         default_covariates= default_covariates,
                                                         join_type = "isempty"
                                                        )

                        #compute exposition related subset
                        step_adj_set <- get_adjustment_sets(dt = data,
                                                            exposures = exposures,
                                                            candidates = cov_subset,
                                                            method = asm,
                                                            default_covariates= default_covariates,
                                                            family = "binomial",
                                                            join_type = "isempty"
                                                           )
                  }
             } else if (asm == "outcome_lasso"){
                  if (glue::glue("{outcome}_{asm}") %in% names(knowledge)){
                        step_adj_set <- knowledge[[glue::glue("{outcome}_{asm}")]]$step_adj_set
                        cov_subset <- knowledge[[glue::glue("{outcome}_{asm}")]]$cov_subset

                      
                        if (verbose){
                            message(glue::glue("Use previous knowledge for : {outcome}_{asm}"))
                        }
                  }else {
                      
                        #compute outcome related subset
                        cov_subset <- lasso_selection(voi = outcome,
                                                         outcome_delay = outcome_delay,
                                                         family = family,
                                                         dt = data, 
                                                         candidates = candidate_adjust,
                                                         default_covariates= default_covariates,
                                                         join_type = "isempty"
                                                        )

                        #set vovsubset as every exposition related subset
                        step_adj_set <- lapply(exposures, function(x) cov_subset)

                        names(step_adj_set) <- exposures
                  }

             } else if (asm == "univ_lasso"){
                  if (glue::glue("{outcome}_{asm}") %in% names(knowledge)){
                        step_adj_set <- knowledge[[glue::glue("{outcome}_{asm}")]]$step_adj_set
                        cov_subset <- knowledge[[glue::glue("{outcome}_{asm}")]]$cov_subset

                      
                        if (verbose){
                            message(glue::glue("Use previous knowledge for : {outcome}_{asm}"))
                        }
                  }else {
                      
                        #compute outcome related subset
                        cov_subset <- univ_selection(voi = outcome, 
                                                     family = family,
                                                     dt = data, 
                                                     candidates = candidate_adjust,
                                                     default_covariates= default_covariates,
                                                     univ_threshold =0.2, 
                                                     top_n = FALSE,
                                                     join_type = "union"
                                                    )

                        #compute exposition related subset
                        step_adj_set <- get_adjustment_sets(dt = data,
                                                            exposures = exposures,
                                                            candidates = cov_subset,
                                                            method = "lasso",
                                                            default_covariates= default_covariates,
                                                            family = "binomial",
                                                            join_type = "union"
                                                           )
                  }
                  


                #Cov for each exp is searched over all candidates
                #var are selected using LASSO
              } else if (asm == "lasso_large"){ ## !! computationally intensive !!
                  if (glue::glue("{outcome}_{asm}") %in% names(knowledge)){
                        step_adj_set <- knowledge[[glue::glue("{outcome}_{asm}")]]$step_adj_set
                        cov_subset <- knowledge[[glue::glue("{outcome}_{asm}")]]$cov_subset

                        if (verbose){
                            message(glue::glue("Use previous knowledge for : {outcome}_{asm}"))
                        }
                  }else {
                    #compute outcome related subset
                    cov_subset <- lasso_selection(voi = outcome, 
                                                  outcome_delay = outcome_delay,
                                                  family = family,
                                                  dt = data, 
                                                  candidates = candidate_adjust,
                                                  default_covariates= default_covariates,
                                                  join_type = "union"
                                                 )

                    #compute exposition related subset
                    step_adj_set <- get_adjustment_sets(dt = data,
                                                        exposures = exposures,
                                                        candidates = candidate_adjust, ## all candidates are considered for instruments
                                                        method = "lasso",
                                                        default_covariates= default_covariates, 
                                                        family = "binomial",
                                                        join_type = "union"
                                                       )
                      }
                #transfer knowledge: transfer score from models fitted on previous DS
                } else if (asm == "kb_transfer"){
                  
                  step_adj_set <- knowledge[[glue::glue("{outcome}_{asm}")]]$step_adj_set
                  cov_subset <- knowledge[[glue::glue("{outcome}_{asm}")]]$cov_subset
                  
                #transfer knowledge: transfer learned adj sets from previous DS
                } else if (asm == "kb_transfer2"){
                  
                  step_adj_set <- knowledge[[glue::glue("{outcome}_{asm}")]]$step_adj_set
                  cov_subset <- knowledge[[glue::glue("{outcome}_{asm}")]]$cov_subset
                  
                #knowledge based: prognosis factor only
                } else if (asm == "kb_progonly"){
                    #compute outcome related subset
                    cov_subset <- knowledge$prognosis_factor

                    #compute exposition related subset
                    step_adj_set <- lapply(exposures, function(x) cov_subset)
                                           
                    names(step_adj_set) <- exposures
                                           
                #knowledge based prognosis factor UNION data-driven confusion factor
                }  else if (asm == "kb_prog_univariate"){
                    #compute outcome related subset
                    cov_subset <- knowledge$prognosis_factor

                    #compute exposition related subset
                    step_adj_set <- get_adjustment_sets(dt = data,
                                                        exposures = exposures,
                                                        candidates = candidate_adjust, ## all candidates are considered for instruments
                                                        method = 'univariate',
                                                        default_covariates= cov_subset, ## var associated with outcomes as default COV
                                                        family = "binomial",
                                                        join_type = "union"
                                                       )    
                    
                #knowledge based prognosis factor UNION data-driven confusion factor
                }  else if (asm == "kb_prog_stepAIC"){
                    #compute outcome related subset
                    cov_subset <- knowledge$prognosis_factor

                    #compute exposition related subset
                    step_adj_set <- get_adjustment_sets(dt = data,
                                                        exposures = exposures,
                                                        candidates = candidate_adjust, ## all candidates are considered for instruments
                                                        method = "stepAIC",
                                                        default_covariates= cov_subset, ## var associated with outcomes as default COV
                                                        family = "binomial",
                                                        join_type = "union"
                                                       )    
                                           
                #knowledge based prognosis factor UNION data-driven confusion factor
                }  else if (asm == "kb_prog_lasso"){
                  if (glue::glue("{outcome}_{asm}") %in% names(knowledge)){
                        step_adj_set <- knowledge[[glue::glue("{outcome}_{asm}")]]$step_adj_set
                        cov_subset <- knowledge[[glue::glue("{outcome}_{asm}")]]$cov_subset

                        if (verbose){
                            message(glue::glue("Use previous knowledge for : {outcome}_{asm}"))
                        }
                  }else {
                        #compute outcome related subset
                        cov_subset <- knowledge$prognosis_factor

                        #compute exposition related subset
                        step_adj_set <- get_adjustment_sets(dt = data,
                                                            exposures = exposures,
                                                            candidates = candidate_adjust, ## all candidates are considered for instruments
                                                            method = "lasso",
                                                            default_covariates= cov_subset, ## var associated with outcomes as default COV
                                                            family = "binomial",
                                                            join_type = "union"
                                                           ) 
                      }
                                           
                }
                                           
                
                #save for DR
#                 exposures <- names(step_adj_set)
                step_adj_set[[glue::glue("{outcome}_{asm}")]] <- cov_subset


                
                
              ##############################################################################################
              #####################################GET TREATMENT EFFETCS   #######################
              ##############################################################################################
              #iterate analysis configs
              was_result <- list()
              iwas <- 0
              for (adj_method in was_method){
                  #require PS computation
                  if (!adj_method %in% c("raw", "ra")){
                    for (wtype in weights){
                        for (trim_val in trimming){
                            for (ratio in logit_sd_caliper){

                                if (verbose){
                                    message(glue::glue("\t\tEstimation method: {adj_method}, wtype {wtype}, trim_val {trim_val}, caliper {ratio}"))
                                }
                                #don't run matching with ATE
                                if ((adj_method !='matching')|((adj_method =='matching') & str_split(wtype, "_")[[1]][[1]] == "ATT")){
                                    #runwas
                                    was <- run_was(dt = data,
                                                   outcome = outcome, 
                                                   exposures = exposures,
                                                   adjustment_sets = step_adj_set,
                                                   outcome_delay = outcome_delay,
                                                   family = family,
                                                   trimming = trim_val,
                                                   wtype = wtype,
                                                   logit_sd_caliper = ratio,
                                                   adj_mode = adj_method,
                                                   asm = asm
                                                  )

                                    #save
                                    was_result[[glue::glue("was_{iwas}")]] <- was
                                    iwas <- iwas + 1

                                }
                            }

                        }
                    }                  
                  } else {
                        #raw effect or ra adjust
                        if (verbose){
                          message(glue::glue("\t\tEstimation method: {adj_method}"))
                        }
                        #runwas
                        was <- run_was(dt = data,
                                       outcome = outcome, 
                                       exposures = exposures,
                                       adjustment_sets = step_adj_set,
                                       outcome_delay = outcome_delay,
                                       family = family,
                                       trimming = 0,
                                       wtype = "OLS",
                                       adj_mode = adj_method
                                      )

                        #save
                        was_result[[glue::glue("was_{iwas}")]] <- was
                        iwas <- iwas + 1
                  }

              }
              #save
              outcome_result[["cov_subset"]] <- cov_subset
              outcome_result[["step_adj_set"]] <- step_adj_set
              outcome_result[["was_result"]] <- (bind_rows(was_result) 
                                                 %>% mutate(covsel = asm)
                                                 %>% filter(!is.na(p))
                                                 %>% group_by(covsel, adj_mode, wtype, trimming)
                                                 %>% mutate(pbonf= p.adjust(p, method='bonferroni' ),
                                                            pfdr = p.adjust(p, method = 'fdr')
                                                           )
                                                 %>% ungroup()
                                                )
              all_result[[glue::glue("{outcome}_{asm}")]] <- outcome_result

            }
        }
        else{
            message("Not implemented")
        }



    }#end outcome
                                           
                                           
    return(all_result)
}

compute_ps_weights <- function(dt, wtype, asm, ps_formula, exposure){
        #different weigt computations
    if (wtype %in% c("ATE", "ATE_stab", "ATT", "ATO")){
        if (asm != "kb_transfer"){
            #fit ps model
            modT <- glm(ps_formula, data = dt, family = "binomial")
            probT <- predict(modT, type = "response")
        } else {
            #get precomputed PS
            probT <- boot::inv.logit(dt[,glue::glue("{exposure}_logitps")])
        }


        #compute weights
        if (wtype == 'ATT'){
            dt$weights <- ifelse(c(dt[exposure] == 1), 1, probT / (1 - probT))

        }
        else if (wtype == "ATE"){
            dt$weights <- 1/ifelse(c(dt[exposure] == 1), probT, 1 - probT)

        }
        else if (wtype == "ATE_stab"){
            #compute preference score
            proportion <- sum(dt[exposure])/nrow(dt)
            probT[probT > 0.9999999] <- 0.9999999
            pref_score <- exp(log(probT/(1 - probT)) - log(proportion/(1 - proportion)))
            probT <- pref_score/(pref_score + 1)
            dt$weights <- 1/ifelse(c(dt[exposure] == 1), probT, 1 - probT)

        }
        else if (wtype == "ATO"){
    #                 message("TODO ATO W")
            dt$weights <- 1/ifelse(c(dt[exposure] == 1), probT, 1 - probT)
        }
    } else if (wtype %in% c("ATE_CBPS", "ATT_CBPS")){
        stopifnot(asm != "kb_transfer")
        #compute weights using CBPS which optimize covariate balance & assignement model (with 'over', or not if 'exact')
        if (wtype == 'ATT_CBPS'){
            modT <- CBPS::CBPS(ps_formula, data= dt, standardize=TRUE, method="over", ATT=1)
            probT <- modT$fitted.values
            dt$weights <- modT$weights

        }
        else if (wtype == "ATE_CBPS"){

            modT <- CBPS::CBPS(ps_formula, data= dt, standardize=TRUE, method="over", ATT=0)
            probT <- modT$fitted.values
            dt$weights <- modT$weights

        }


    } else {
        stopifnot(FALSE)
    }
    # calculate the logit of the propensity score
    dt$logitps <-  -log(1/probT - 1)
    dt$ps_score <- probT
    return(dt)
}
                                           
                                           
fit_model <- function(exposure,
                      outcome,
                      dt,
                      family = "binomial",
                      outcome_delay = NULL,
                      adjustment_sets = list(),
                      adj_mode = "raw",
                      wtype = "ATE",
                      trimming = 0,
                      logit_sd_caliper = 4,
                      robust_variance = T,
                      asm = "None",
                      out_spec_dre = F
                      ) {
    
  stopifnot(length(unique(dt$.imp)) == 1)
  log_info(glue::glue("set: {unique(dt$.imp)};outcome: {outcome};expo: {exposure};covsel_mod: {asm};weight: {wtype};trimming: {trimming}"))

  #default triming values
  n_trim_c <- 0
  n_trim_t <- 0
  n_trim_c_o <- 0
  n_trim_t_o <- 0
  
  #get adjustment set
  adjustment_set <- adjustment_sets[exposure][[1]]
    
  #split args
  wtype_splitted <- str_split(wtype, "_")[[1]]


  if (length(adjustment_set) > 0 & adj_mode != "raw"){
    #if method needs compute PS (everything except ra)
    #adjustment using PS model
    if (adj_mode %in% c("ipw", "ipw.ra", "matching", "dr")){
        ps_formula <- arsenal::formulize(exposure, adjustment_set)
        
        #IPW                                
        if (adj_mode %in% c('ipw', 'ipw.ra', 'dr', 'matching')){  

            dt <- compute_ps_weights(dt = dt, wtype = wtype, asm = asm, ps_formula = ps_formula, exposure= exposure)
            probT <- dt$ps_score

            
            #apply trimming of population or trimming of weights
            if (trimming > 0){
                
                if (logit_sd_caliper == 0){
                    #trim population
                    #exclude patients above PS 100 - nth percentile of controls
                    max_ps <- quantile(probT[dt[exposure] == 0], p=(100-trimming)/100)            
                    #exclude patients below PS nth percentile of treated
                    min_ps <- quantile(probT[dt[exposure] == 1], p=(trimming)/100)
                } else if (logit_sd_caliper == 1){
                    #trim population
                    #exclude patients above PS 100 - nth percentile
                    max_ps <- quantile(probT, p=(100-trimming)/100)            
                    #exclude patients below PS nth percentile
                    min_ps <- quantile(probT, p=(trimming)/100)
                    
                } else if (logit_sd_caliper == 2){
                    #trim population
                    #exclude patients above X PS 
                    max_ps <- (100-trimming)/100          
                    #exclude patients below X PS 
                    min_ps <- (trimming)/100
                    
                    
                } else {
                    stopifnot(FALSE)
                }


                trimmed_treated <- (dt[exposure] == 1) & ((probT > max_ps) | (probT < min_ps))
                trimmed_control <- (dt[exposure] == 0) & ((probT > max_ps) | (probT < min_ps))
                #log
                n_trim_c <- sum(trimmed_control)
                n_trim_t <- sum(trimmed_treated)
                n_trim_c_o <- sum(trimmed_control & dt[outcome] == 1)
                n_trim_t_o <- sum(trimmed_treated & dt[outcome] == 1)
                #trim
                trimmed <- c(trimmed_treated | trimmed_control)
                dt <- dt[!trimmed,]
                
                
                #reestimate PS: usefull if trimming
                dt <- compute_ps_weights(dt = dt, wtype = wtype, asm = asm, ps_formula = ps_formula, exposure= exposure)

                
                
            } else {
                # if keep all population, winsorize extreme weights
                #trim weights 1, 99 percentiles
                #trim extreme values for stability
                low_limit <- quantile(dt$weights, p = 0.01)
                dt$weights <-if_else(dt$weights < low_limit, low_limit, dt$weights)
                #now for the high values, retaining the lower trims
                high_limit <- quantile(dt$weights, p = 0.99)
                dt$weights <-if_else(dt$weights > high_limit, high_limit, dt$weights)
            }
        
        
        }
        #MATCHING
        if (adj_mode == "matching"){
            
            if (wtype_splitted[[1]] == "ATT"){
                #if kb_tranfser --> distance = precomputed logit PS
                if (asm == "kb_transfer"){
                    distance <- dt[,glue::glue("{exposure}_logitps")]
                } else {
                    #glm / randomforest / CBPS
                    distance <- dt$logitps
                }

                
                #match data
                mod_match <- MatchIt::matchit(ps_formula,
                                              method = "nearest", 
                                              distance = distance,
                                              link = "linear.logit",
                                              data =  dt %>% select(-weights),
                                              estimand = "ATT",
                                              caliper = 0.2,
                                              replace= F,
                                              ratio=4)
                
            } else {
                message("not implemented")
                stopifnot(FALSE)
            }
            #log
            n_trim_c <- n_trim_c + mod_match$nn["Unmatched", "Control"] + mod_match$nn["Discarded", "Control"]
            n_trim_t <- n_trim_t + mod_match$nn["Unmatched", "Treated"] + mod_match$nn["Discarded", "Treated"]
            
            n_trim_c_o <- NA
            n_trim_t_o <- NA
            
            
            
            #get match data
            dt <- MatchIt::match.data(mod_match)
            

        }
        
        #get balance diagnostics after trimming or matching
        no_interaction_set <- adjustment_set[!sapply(adjustment_set, function(col) grepl(":", col, fixed = TRUE))]
        no_interaction_form <- arsenal::formulize(exposure, no_interaction_set)


        bal_diag <- get_balance_diag(dt = dt,
                                     formula = no_interaction_form,
                                     weigth_var = "weights",
                                     method = ifelse(adj_mode %in% c("ipw", "ipw.ra", "dr"), "weighting", "matching"),
                                     estimand = ifelse(wtype_splitted[[1]] == "ATT", "ATT" , "ATE" )) #todo ATO?

        #get forced balanced PS model
        if (bal_diag$n_std.diff$n_unbal > 0){
          log_info(glue::glue("N Unbalanced covariates :{bal_diag$n_std.diff$n_unbal}"))
        }

                                                     
    } else {
      #method doesn't require PS computation
        if (adj_mode !="ra"){
            message("Adj set ??")
            message(paste(adjustment_set))
        }
        #should always have default cov
        stopifnot(adj_mode == "ra")
        bal_diag = list(n_std.diff.freq_bal= NA,
                        n_std.diff.n_unbal = NA,
                        n_std.diff.n_cov = NA,
                        over20pc = NA)
        
    }
    #if method is raw or no adj cov set
  } else {
    if (adj_mode !="raw"){
      message("Adj set ??")
      message(paste(adjustment_set))
    }
    #should always have default cov
    stopifnot(adj_mode == "raw")
    bal_diag = list(n_std.diff.freq_bal= NA,
                    n_std.diff.n_unbal = NA,
                    n_std.diff.n_cov = NA,
                    over20pc = NA)


  }
  #get counts
  counts <- get_counts(dt, outcome, exposure)
  #fit models only if min count by cell > 5
  if (!any(counts < 5)){
    
    if (family == "binomial"){
      if (adj_mode == "raw"){
          form <- as.formula(glue::glue('{outcome} ~ `{exposure}`'))

          mod <- glm(form, data = dt, family = binomial())
      }
      else if (adj_mode == "ra" & length(adjustment_set) > 0){
          form <- as.formula(glue::glue('{outcome} ~ `{exposure}` + {paste(adjustment_set, collapse = "+")}'))
          mod <- glm(form, data = dt, family = binomial())
      }
      else if (adj_mode == "ipw" & length(adjustment_set) > 0){
          #ps adjusted OR
          if (robust_variance){
              form <- as.formula(glue::glue('{outcome} ~ {exposure}'))
              
              
              mod <- PSweight::PSweight(ps.estimate = dt$ps_score,                                        
                                        yname = outcome, 
                                        zname = exposure,
                                        data = dt,
                                        delta = 0, #trimming value
                                        augmentation = FALSE, 
                                        out.formula = form,
                                        family = 'binomial', 
                                        weight = ifelse(wtype == "ATO", "overlap",
                                                        ifelse(wtype_splitted[[1]] == "ATE", "IPW", "treated")
                                                       )
                                       )
         
              res <- as.data.frame(summary(mod, type = "OR")$estimates) %>% mutate(term = exposure)
              colnames(res) <- c('estimate' , 'std.error', 'statistic',  'conf.low', 'conf.high', 'p.value', 'term')
              res <- res %>% mutate_at(c("estimate", "conf.low", "conf.high"), exp)
              
          } else {
              form <- as.formula(glue::glue('{outcome} ~ {exposure}'))
              mod <- glm(form, data = dt, family = binomial(), weights = weights)

          }
      }

      else if (adj_mode == "matching"){
          form <- as.formula(glue::glue('{outcome} ~ `{exposure}`', col = exposure))
          mod <- glm(form, data = dt, family = binomial(), weights = weights)
          mod <- lmtest::coeftest(mod, vcov. = sandwich::vcovCL, cluster = ~subclass)
      }
        
      else if (adj_mode == "dr"){
          
          if (out_spec_dre == T){
              #use different set for dre
              outcome_adj_set <-  adjustment_sets[glue::glue("{outcome}_{asm}")][[1]]
              out_form <- arsenal::formulize(outcome, outcome_adj_set)
          } else {
              out_form <- arsenal::formulize(outcome, adjustment_set)
          }

          
          mod <- PSweight::PSweight(ps.formula = ps_formula,
                                    yname = outcome, 
                                    zname = exposure,
                                    data = dt,
                                    delta = 0, #trimming value
                                    augmentation = TRUE, 
                                    out.formula = out_form,
                                    family = 'binomial', 
                                    weight = ifelse(wtype == "ATO", "overlap",
                                                    ifelse(wtype_splitted[[1]] == "ATE", "IPW", "treated")
                                                   )
                                   )
         
          res <- as.data.frame(summary(mod, type = "OR")$estimates) %>% mutate(term = exposure)
          colnames(res) <- c('estimate' , 'std.error','statistic',  'conf.low', 'conf.high', 'p.value', 'term')
          res <- res %>% mutate_at(c("estimate", "conf.low", "conf.high"), exp)
      }        
        
    if ((adj_mode != "dr") & ((adj_mode != "ipw") & (robust_variance == T))){
        res <- broom::tidy(mod, exponentiate=T, conf.int=T)
        if (adj_mode == "matching"){
            #tidy doesn't exponentiate coeftest objects
            res <- res %>% mutate_at(c('estimate', 'conf.low', 'conf.high'), exp)
        }
    }
        
    est <- res[res$term == exposure, "estimate"][[1]]
    std <- res[res$term == exposure, "std.error"][[1]]

    ciInf <- res[res$term == exposure, "conf.low"][[1]]
    ciSup <- res[res$term == exposure, "conf.high"][[1]]
    p <- res[res$term == exposure, "p.value"][[1]]


    }
    else if (family == "cox"){

      if (adj_mode == "raw"){
        form.raw = as.formula(glue::glue('survival::Surv({outcome_delay}, {outcome},type="right") ~ `{exposure}`', exposure = exposure))
        res_cox <- survival::coxph(form.raw, data = dt)
      }
      else if (adj_mode == "ra" & length(adjustment_set) > 0){
          form.adjust = as.formula(glue::glue('survival::Surv({outcome_delay}, {outcome},type="right") ~ `{exposure}`+ {paste(adjustment_set, collapse = "+")}', exposure = exposure))
          res_cox <- survival::coxph(form.adjust, data = dt)
      }
      else if (adj_mode == "ipw" & length(adjustment_set) > 0){
        form.adjust = as.formula(glue::glue('survival::Surv({outcome_delay}, {outcome},type="right") ~ `{exposure}`', exposure = exposure))
        #ps adjusted HR
        res_cox <- survival::coxph(form.adjust, data = dt, weights = weights)
      }

      else if (adj_mode == "matching"){    
          cat("Not implemented")
          stopifnot(FALSE)
      }

      summa <- summary(res_cox)
      coef <- as.data.frame(summa$coefficients)
      confint <- as.data.frame(summa$conf.int)
      p = coef$`Pr(>|z|)`[1]
      est = confint$`exp(coef)`[1]
      std = NA
      ciInf = confint$`lower .95`[1]
      ciSup = confint$`upper .95`[1]

    }
  } else {
    #return na
    message(glue::glue("\t\t\t\tCounts less than 5 for {outcome} by {exposure}"))
    p = NA
    est = NA
    std = NA
    ciInf = NA
    ciSup = NA
  }


  
  return(data.frame(exposure = exposure,
                    outcome = outcome,
                    est = est,
                    std = std,
                    ci_inf=ciInf,
                    ci_sup=ciSup,
                    p =p,
                    counts,
                    bal_diag,
                    n_trim_no.xp= n_trim_c, 
                    n_trim_xp= n_trim_t,
                    n_trim_ev_no.xp = n_trim_c_o,
                    n_trim_ev_xp = n_trim_t_o,
                    est_type = ifelse(family == "binomial", "OR", "HR"),
                    adj_mode = adj_mode,
                    wtype = wtype,
                    trimming = trimming/100,
                    logit_sd_caliper = logit_sd_caliper,
                    imp = unique(dt$.imp),
                    stringsAsFactors = F
                    )
         )
  }


run_was <- function(dt,
                    outcome, 
                    exposures,
                    adjustment_sets = list(),
                    outcome_delay = 'time_death',
                    family = 'binomial',
                    trimming = 0,
                    wtype = "ATE",
                    logit_sd_caliper = 4,
                    adj_mode = NULL,
                    asm = "None"

                      ) {

    
    fit.list <- setNames(vector("list", length(unique(dt$.imp))),
                         unique(dt$.imp))
    
    for (i in unique(dt$.imp)) {
        

          was_res <- parallel::mclapply(exposures,
                                      purrr::possibly(fit_model, NULL, quiet=FALSE), 
                                      dt = dt %>% filter(.imp==i),
                                      family = family,
                                      outcome = outcome,
                                      outcome_delay = outcome_delay,
                                      adj_mode = adj_mode,
                                      adjustment_sets = adjustment_sets,
                                      trimming = trimming,
                                      wtype = wtype,
                                      logit_sd_caliper = logit_sd_caliper,
                                      asm = asm,
                                      mc.cores = 1

                                      )
        

          fit.list[[i]] <- was_res
        }
    
    was_res <- Reduce(c, fit.list)
    was_res <- bind_rows(was_res)

    return(was_res)
  }


univ_selection <- function(voi,
                           dt,
                           family = "binomial",
                           candidates = c(),
                           default_covariates=c(),
                           univ_threshold =0.2, 
                           top_n=FALSE,
                           join_type = "union"
                          ){
  
  candidates <- candidates[candidates != voi]
  candidates <- valid_candidates(dt, voi, candidates)

  adj_set <- run_was(dt = dt,
                     outcome = voi,
                     exposures = candidates,
                     family = family,
                     adj_mode = "raw"
                     )

  #select based on p value threshold, top_n largest association
  if (top_n){
    #10 ev. per adj. var
    top_n <- min(table(dt[,voi])) %/% 10

  } else {
    top_n <- length(candidates)
  }
  adj_set <- (adj_set 
               %>% select(exposure, p, est) 
               %>% filter(p <= univ_threshold) 
               %>% mutate(order = abs(est)) 
               %>% arrange(desc(order)) 
               %>% head(top_n)
              )$exposure
  
  if (join_type == "union"){
    adj_set <- union(default_covariates, adj_set)    
  } else if (join_type == "intersect") {
    adj_set <- intersect(default_covariates, adj_set)
  }
  return(adj_set)
}


valid_candidates <- function(dt, voi, candidates, thr = 5){

    candidates <- candidates[candidates != voi]
    
    if (length(candidates)!=0){
        
      binary <- get_binary_cols(dt[,candidates])
      
      if (length(binary) != 0){
        continuous <- candidates[!(candidates %in% binary)]

        binary <- (dt
                   %>% select(!!as.symbol(voi), binary )
                   %>% tidyr::pivot_longer(., cols =  binary )
                   %>% mutate(value = ifelse(value == 0, 0, 1))
                   %>% filter(value == 1)
                   %>% group_by(!!as.symbol(voi), name)
                   %>% summarise(tot = n() , .groups = 'keep')
                   %>% ungroup()
                   %>% group_by(name)
                   %>% summarise(tot = min(tot), include = min(tot) >= thr, .groups = 'keep')
                   %>% filter(include)
                   %>% select(name)
                  )$name
          
        candidates <- c(binary, continuous)
      }

      
    }
    return(candidates)
  
}
                                                     
lasso_selection <- function(voi,
                            dt,
                            candidates = c(),
                            default_covariates=c(),
                            family = "binomial",
                            outcome_delay = "",
                            join_type = "union",
                            scope = 1,
                            adaptative = TRUE,
                            nfold = 5,
                            size_threshold = 0
                           ){
    
    n_obs <-  dim(dt)[[1]] / length(unique(dt$.imp))
    nfold <- case_when(n_obs > 5000 ~ 3,
                       n_obs > 1000 ~ 5,
                       n_obs > 500 ~ 10,
                       T ~ 20
                      )
    
    
    fit.list <- setNames(vector("list", length(unique(dt$.imp))),
                         unique(dt$.imp))

    for (i in unique(dt$.imp)) {
        
        log_info(glue::glue("lasso on {voi}; ds: {i}"))


        cov_subset <- lasso_selection_(voi = voi,
                                       dt %>% filter(.imp == i),
                                       candidates = candidates,
                                       default_covariates = default_covariates,
                                       family = family,
                                       outcome_delay = outcome_delay,
                                       join_type = join_type,
                                       scope = scope,
                                       adaptative = adaptative,
                                       nfold = nfold,
                                       size_threshold = size_threshold
                                      )

        fit.list[[i]] <- cov_subset
        }
    
    cov_subset <- Reduce(c, fit.list)
    cov_subset <- as.vector((as.data.frame(table(cov_subset)) %>% filter(Freq >= length(unique(dt$.imp))/2))$cov_subset)
    
    return(cov_subset)

}



lasso_selection_ <- function(voi,
                             dt,
                             candidates = c(),
                             default_covariates=c(),
                             family = "binomial",
                             outcome_delay = "",
                             join_type = "union",
                             scope = 1,
                             adaptative = TRUE,
                             nfold = 5,
                             size_threshold = 0
                              ){
    

  

    candidates <- union(default_covariates, candidates)
    candidates <- valid_candidates(dt, voi, candidates)

    if (length(candidates)!=0){
      if (family == "binomial"){
          dt <- dt[colnames(dt) %in% c(voi, candidates)]
          
          if (adaptative){
              ridge_cv <- glmnet::cv.glmnet(y=dt[[voi]], 
                                            x=as.matrix(dt[, candidates]),
                                            type.measure = "deviance",
                                            nfold = nfold, 
                                            family='binomial',
                                            alpha = 0)
              
              ridge_coef <- coef(ridge_cv, s = ridge_cv$lambda.min)
              ridge_coef <- as.numeric(ridge_coef)[-1]
              mod_cv <- glmnet::cv.glmnet(y=dt[[voi]], 
                                          x=as.matrix(dt[, candidates]),
                                          type.measure = "deviance", 
                                          nfold = nfold, 
                                          family='binomial', 
                                          alpha = 1,
                                          penalty.factor = 1 / abs(ridge_coef),
                                          parallel = TRUE

                                         )

          }
          mod_cv <- glmnet::cv.glmnet(y=dt[[voi]], 
                                      x=as.matrix(dt[, candidates]),
                                      type.measure = "deviance",
                                      nfold = nfold, 
                                      family='binomial',
                                      alpha = 1,
                                      parallel = TRUE

                                     )
          myCoefs <- as.data.frame(as.matrix(coef(mod_cv, s="lambda.min")))  %>% slice(-1)
          adj_set <- row.names(myCoefs)[which(abs(myCoefs) > size_threshold)]

      }
        
      else if (family == "cox"){
          formula = as.formula(glue::glue('survival::Surv({outcome_delay}, {voi},type="right") ~ {paste(candidates, collapse = "+")}'))

          message("not implemented")
          stopifnot(FALSE)
    }
        
    
    if (join_type == "union"){
          adj_set <- union(default_covariates, adj_set)
    } else if (join_type == "intersect") {
          adj_set <- intersect(default_covariates, adj_set)
    
    } else if (join_type == "isempty") {
        if (length(adj_set) == 0){
            adj_set <- default_covariates
        }
    }
        }
    
    stopifnot(length(adj_set) != 0)
  
    return(adj_set)
}

                                                     
                                                     
step_aic_selection <- function(voi,
                               dt,
                               candidates = c(),
                               default_covariates=c(),
                               family = "binomial",
                               outcome_delay = "",
                               join_type = "union",
                               scope = 1
                              ){
  
    if (scope == 1){
      scope_form <- as.formula(glue::glue("scope = . ~ ."))
    } else {
      scope_form <- as.formula(glue::glue("scope = . ~ .^{scope}"))

    }
    candidates <- union(default_covariates, candidates)
    candidates <- valid_candidates(dt, voi, candidates)

    if (length(candidates)!=0){
      if (family == "binomial"){
          formula <- arsenal::formulize(y = voi, x = candidates)
          dt <- dt[colnames(dt) %in% c(voi, candidates)]
          fit <- glm(formula, data = dt, family ="binomial")        
      }
      else if (family == "cox"){
          formula = as.formula(glue::glue('survival::Surv({outcome_delay}, {voi},type="right") ~ {paste(candidates, collapse = "+")}'))

          dt <- dt[colnames(dt) %in% c(voi, outcome_delay, candidates)]
          fit <- survival::coxph(formula, data = dt )
      }
      
      fit.step <- MASS::stepAIC(fit, trace=0, direction = "both", scope = scope_form)
      adj_set <- names(coef(fit.step))[-1]

      if (join_type == "union"){
        adj_set <- union(default_covariates, adj_set)    
      } else if (join_type == "intersect") {
        adj_set <- intersect(default_covariates, adj_set)
      }
    } else {
      adj_set <- default_covariates
    }
    stopifnot(length(adj_set) != 0)
  
    return(adj_set)
}




get_adjustment_sets <- function(dt,
                                exposures,
                                candidates,
                                method = "univariate",
                                outcome = "",
                                default_covariates=c(),
                                univ_threshold =0.2, 
                                top_n=FALSE,
                                family = "binomial",
                                outcome_delay = "",
                                join_type = "union",
                                scope = 1
                               ){

    candidates <- candidates[candidates != outcome]

    if (method == "univariate"){
      adjustment_sets <- parallel::mclapply(exposures,
                                  univ_selection, 
                                  dt = dt,
                                  family = family,
                                  candidates = candidates,
                                  default_covariates=default_covariates,
                                  univ_threshold =univ_threshold, 
                                  top_n=top_n,
                                  join_type = join_type,
                                  mc.cores = 1
                                  )

    }
    else if (method == 'stepAIC'){
      adjustment_sets <-  parallel::mclapply(exposures,
                                  purrr::possibly(step_aic_selection, NULL, quiet=FALSE), 
                                  dt = dt,
                                  candidates= candidates,
                                  default_covariates=default_covariates,
                                  family = family,
                                  outcome_delay = "",
                                  join_type = join_type,
                                  scope = scope,
                                  mc.cores = 1
                                  )

    }
    
    else if (method == 'lasso'){
      adjustment_sets <-  parallel::mclapply(exposures,
                                  purrr::possibly(lasso_selection, NULL, quiet=FALSE), 
                                  dt = dt,
                                  candidates= candidates,
                                  default_covariates=default_covariates,
                                  family = family,
                                  outcome_delay = "",
                                  join_type = join_type,
                                  scope = 1,
                                  mc.cores = 1
                                  )

    }
    else{
        message("Not implemented")
    }
    
    names(adjustment_sets) <- exposures
    adjustment_sets <- adjustment_sets[!sapply(adjustment_sets, is.null)]

    return(adjustment_sets)
}

get_balance_diag <- function(dt, formula, weigth_var, method, estimand, threshold = 0.1){
    

    #check balance
    bal.table <- cobalt::bal.tab(formula,
                                 data = dt, 
                                 weights = weigth_var,  
                                 binary = "std", 
                                 continuous = "std",
                                 method = method,
                                 estimand = estimand)



    n_std.diff <- (bal.table$Balance
                   %>% mutate(over_20pc = abs(Diff.Adj) > threshold)
                   %>% summarise(freq_bal = ((n() - sum(over_20pc)) / n()),
                                 n_unbal = sum(over_20pc),
                                 n_cov = n()
                                )
                 )

    over20pc <- (bal.table$Balance 
                %>% mutate(cov = rownames(.)) 
                %>% filter(abs(Diff.Adj) > threshold) 
                %>% mutate(std_diff = str_c(cov, " (", round(Diff.Adj,2), ")"))
               )$std_diff %>% paste(., collapse=", ")
                   
                   
    return(list(n_std.diff = n_std.diff, over20pc = over20pc))
}


get_freq_cov <- function(cohort,  cov_list, thr = 20, short_list = c()){
    freq_cov <- (cohort
                 %>% select_at(cov_list)
                 %>% summarise_all(sum)
                 %>% t() %>% data.frame() %>% rename(., n=1)
                 %>% mutate(rname = rownames(.))
                 %>% arrange(desc(n))
                 %>% filter(n >= thr)
                )$rname
    
    if (length(short_list)>0){
        freq_cov <- freq_cov[freq_cov %in% short_list]
    }

    return(freq_cov)
    
}
                                                     
                                                     
                                                     
                                                     
save_all_results <- function(out_dir, exp_name, all_results, code2label){
    
    
    
    was_table <- (do.call(dplyr::bind_rows, lapply( all_results, function (x) x[[3]]))
                    %>% arrange(exposure, outcome, covsel, wtype, trimming, logit_sd_caliper)   
                    %>% mutate(
                        atc5_lab = recode(exposure, !!!df_to_namedlist(code2label %>% filter(type == "drug"))),
                        atc2_lab = substring(exposure, 1, 3),
                        atc2_lab = recode(atc2_lab, !!!df_to_namedlist(code2label %>% filter(type == "drug"))),
                        tot = ev_xp + no.ev_xp + ev_no.xp + no.ev_no.xp,
                        n_trimmed = n_trim_no.xp + n_trim_xp,
                        tot = tot + n_trimmed,
                        or_pop_pc = round( 100*(tot - n_trimmed)/tot, 1),
                        or_treated_pop_pc  = round( 100*(ev_xp + no.ev_xp)/(n_trim_xp + ev_xp + no.ev_xp), 1),
                        covsel = case_when(adj_mode == 'raw' ~ "None",
                                                   TRUE ~ covsel
                                                  )
                    )

                    #keep only one raw measure by cov selection method
                    %>% group_by(exposure, outcome, covsel, imp)
                    %>% filter(covsel != 'None' | covsel == 'None' & row_number() == 1)
                    %>% ungroup()
                    )



    all_cov <- (cov_to_df2(all_results)
                %>% mutate(
                    exp2 = exp,
                    exp = recode(exp, !!!df_to_namedlist(code2label %>% filter(type == "drug"))),
                    mod = case_when(grepl("sq_", cov) ~ str_sub(cov, 1, 2),
                                       grepl("qt_", cov) ~ paste0("Q" , str_sub(cov, -2L, -1L)),
                                       grepl("log_", cov) ~ str_sub(cov, 1, 3),
                                       TRUE ~ ""
                                      ),
                    mod = ifelse(mod != "", paste0(" (" , mod,")"), mod),
                    cov2 = cov,
                    cov = case_when(grepl("sq_", cov) ~ str_sub(cov, 4, -1L),
                                    grepl("qt_", cov) ~ str_sub(cov, 4, -3L),
                                    grepl("log_", cov) ~ str_sub(cov, 5, -1L),
                                    TRUE ~ cov
                                   ),
                    cov = recode(cov, !!!df_to_namedlist(code2label %>% filter(type %in% c("bio", "pheno", "physio")))),
                    cov = paste0(cov,  mod)

                )
                 %>% arrange(exp, method, cov)
                 %>% select(exp, method, cov, cov2, exp2)

                )


    was_table %>% write_csv(path = glue::glue("{out_dir}/{exp_name}_medwas_data.csv"))
    all_cov %>% write_csv(path = glue::glue("{out_dir}/{exp_name}_all_cov.csv"))

    tmp <-    (all_cov
               %>% pivot_wider(., id_cols = exp,
                               names_from = method,
                               values_from = cov,
                               values_fn = list(cov = function(x) str_c(x, collapse=", \n"))
                                )
                %>% knitr::kable(format='html')
                %>% readr::write_file(path = glue::glue("{out_dir}/{exp_name}_all_cov.html"))
                )
}

               
               
group_explore_was <- function(outcome, 
                              outcome_delay,
                              direction, 
                              adj_set_method, 
                              was_method, 
                              weights, 
                              trimming, 
                              logit_sd_caliper,
                              data, 
                              exposures, 
                              candidate_adjust, 
                              default_covariates,
                              family,
                              out_dir,
                              code2label,
                              knowledge=list(),
                              grouping_var = c(),
                              exp_name = "main",
                              transfer_knowledge = TRUE,
                              update = TRUE,
                              verbose = FALSE){
    stopifnot("out_dir" != "")
    
    all_names <- c(exp_name)
    
    
    #overall was
    if (update){
        #learn cov adj set
        all_results <- explore_was_space(outcome = outcome, 
                                         outcome_delay = outcome_delay,
                                         direction = direction, 
                                         adj_set_method = adj_set_method, 
                                         was_method = was_method, 
                                         weights = weights, 
                                         trimming = trimming, 
                                         logit_sd_caliper = logit_sd_caliper,
                                         data = data, 
                                         exposures = exposures, 
                                         candidate_adjust = candidate_adjust, 
                                         default_covariates = default_covariates,
                                         family = family,
                                         knowledge=knowledge,
                                         verbose = verbose
                                        )
        if (transfer_knowledge){
            #set cov adj set for subgroup analysis
            for (out in outcome){
                for (asm in adj_set_method){
                    knowledge[[glue::glue("{out}_{asm}")]]$step_adj_set <- all_results[[glue::glue("{outcome}_{asm}")]]$step_adj_set
                    knowledge[[glue::glue("{out}_{asm}")]]$cov_subset <- all_results[[glue::glue("{outcome}_{asm}")]]$cov_subset


                }
            }
            if (verbose){
                tmp <- paste(names(knowledge), collapse ="|")
                message(glue::glue("added knowledge for following outcome / cov sel method pair {tmp}"))
            }
        }


        
        save_all_results(out_dir, exp_name, all_results, code2label)
        

        

    }


    #group was
    if (length(grouping_var) > 0){
        
        group_data <- data %>% group_by_at(grouping_var)
        data <- NULL

        gk <- group_keys(group_data)
        gk <- data.frame( Map(paste, names(gk), gk, sep = ':'))

        group_data <- group_split(group_data)
        if (verbose){
            message(glue::glue("{length(group_data)} SUBGROUP ANALYSIS"))
        }
        for (igroup in 1:length(group_data)){
            data <- group_data[[igroup]] %>% as.data.frame(.)
            group_name <- str_c(as.vector(gk[igroup,]), collapse = "__")
            group_name <- glue::glue("{exp_name}___{group_name}")
            
            if (verbose){
                message(glue::glue("SUBGROUP: ** {group_name}:{dim(data)[[1]]} **"))
            }
            all_names <- c(all_names, group_name)

            if (update){
                all_results <- explore_was_space(outcome = outcome, 
                                                 outcome_delay = outcome_delay,
                                                 direction = direction, 
                                                 adj_set_method = adj_set_method, 
                                                 was_method = was_method, 
                                                 weights = weights, 
                                                 trimming = trimming, 
                                                 logit_sd_caliper = logit_sd_caliper,
                                                 data = data, 
                                                 exposures = exposures, 
                                                 candidate_adjust = candidate_adjust, 
                                                 default_covariates = default_covariates,
                                                 family = family,
                                                 knowledge=knowledge,
                                                 verbose = verbose
                                                )

                save_all_results(out_dir, exp_name=group_name, all_results, code2label)
            }
        }
    }
    
    #load medwas
    acc <- list()
    for (fn in all_names){
        acc[[fn]] <- (read_csv(file = glue::glue("{out_dir}/{fn}_medwas_data.csv"))
                      %>% mutate(groupname = fn)
                      %>% separate("groupname", c("group", "subgroup"), "___", extra = "drop")
                      %>% replace_na(list(subgroup= "all"))                     
                     )
        
        if ("matching_ratio" %in% colnames(acc[[fn]])){
            acc[[fn]] <- acc[[fn]] %>% rename(logit_sd_caliper = matching_ratio)

        }

    }
    acc <- do.call(rbind, acc)
    
    #pool
     
    acc <- (acc
                 %>% group_by(group, subgroup, exposure, outcome, covsel, adj_mode, trimming, wtype, logit_sd_caliper) 
                 %>% select(ev_no.xp, ev_xp, no.ev_no.xp, no.ev_xp, n_std.diff.freq_bal, n_std.diff.n_unbal,
                            n_std.diff.n_cov, n_trim_no.xp, n_trim_xp, n_trim_ev_no.xp, n_trim_ev_xp, tot, n_trimmed, or_pop_pc, or_treated_pop_pc)
                 %>% summarise_all(mean)
                 %>% left_join((acc 
                                %>% group_by(group, subgroup, exposure, outcome, covsel, adj_mode, trimming, wtype, logit_sd_caliper) 
                                %>% do(was_pool(Q = log(.$est), U = .$std, n = .$tot))
                               ), on = c("group", "subgroup", "exposure", "outcome", "covsel", "adj_mode", "trimming", "wtype", "logit_sd_caliper")
                              )
                 %>% left_join((acc
                                 %>% group_by(group, subgroup, exposure, outcome, covsel, adj_mode, trimming, wtype, logit_sd_caliper)
                                 %>% select(over20pc)
                                 %>%  slice(which.max(nchar(as.character(over20pc))))
                                ), on = c("group", "subgroup", "exposure", "outcome", "covsel", "adj_mode", "trimming", "wtype", "logit_sd_caliper")
                              )
                 %>% left_join((acc
                                 %>% group_by(group, subgroup, exposure, outcome, covsel, adj_mode, trimming, wtype, logit_sd_caliper) 
                                 %>% select(atc2_lab, atc5_lab)
                                 %>% summarise_all(unique)
                                 ), on = c("group", "subgroup", "exposure", "outcome", "covsel", "adj_mode", "trimming", "wtype", "logit_sd_caliper")
                              )
                 %>% left_join((acc
                                 %>% group_by(group, subgroup, exposure, outcome, covsel, adj_mode, trimming, wtype, logit_sd_caliper) 
                                 %>% summarise(n_imp= n())
                                 ), on = c("group", "subgroup", "exposure", "outcome", "covsel", "adj_mode", "trimming", "wtype", "logit_sd_caliper")
                              )
            )
    
    acc <- (acc
            %>% group_by(subgroup, outcome, covsel, adj_mode, trimming, wtype, logit_sd_caliper) 
            %>% mutate(
                        pbonf= p.adjust(p, method='bonferroni' ),
                        pfdr = p.adjust(p, method = 'fdr')
                       )
            %>% ungroup()
           )
    
    
    return(acc)


}
               
               
was_pool <- function(Q, U, n, level = 0.95, exponentiate = T){
    if (exponentiate){
        trans <- exp
    } else{
        trans <- identity
    }
    res <- (as.data.frame(mice::pool.scalar(Q = Q, U =U, n =n, k = 1)) 
            %>% slice(1)
            %>% mutate(est = qbar,
                       statistic = qbar / t,
                       p = 2 * (1 -pt(abs(statistic), pmax(df, 0.001))),
                       ci_inf = qbar + qt((1 - level) / 2, df) * t,
                       ci_sup = qbar + qt(1- (1 - level) / 2, df) * t
                      )
            %>% mutate_at(c("est", "ci_inf", "ci_sup"), trans)
            %>% select(c("est","ci_inf", "ci_sup", "p", "fmi", "df", "b", "t", "ubar")) 

           )
    return(res)
}
               
make_kb_transfer <- function(cov_df, 
                             outcome,
                             adj_mode,
                             hyps,
                             method_name = "kb_transfer"
                            ){
    #transfer knwoledge from DS 1 learned with LASSO to DS2
    kb_transfer <- list()
    
    #add outcome associated covariate
    kb_transfer[[glue::glue("{outcome}_{method_name}")]][["cov_subset"]] <- (cov_df %>% filter(exp2 == glue::glue("{outcome}_{adj_mode}"), method == glue::glue("{outcome}_{adj_mode}")))$cov2

    #add adjustment set for each exposition hypothesis
    for (hyp in hyps){
        kb_transfer[[glue::glue("{outcome}_{method_name}")]][["step_adj_set"]][[hyp]] <- (cov_df %>% filter(exp2 == hyp, method == glue::glue("{outcome}_{adj_mode}")))$cov2

    }

    return(kb_transfer)
}

precomputed_ps <- function(dt,
                           held_out_centers, 
                           outcome,
                           kb_transfer){
    
    
    
    #subset training obs
    train_cohort <- dt %>% filter(!hospital %in% held_out_centers)
    
    #outcome model
    adjustment_set <- kb_transfer[[glue::glue("{outcome}_kb_transfer")]][["cov_subset"]]
    ps_formula <- arsenal::formulize(outcome, adjustment_set)
    #fit model
    modT <- glm(ps_formula,
                data = train_cohort %>% mutate(weights = 1 /length(unique(train_cohort$.imp))),
                family = "binomial",
                weights = weights)

    #predict for all obs & get logit
    probT <- predict(modT, newdata = dt, type = "response")
    logitps <- -log(1/probT - 1)
    dt[[glue::glue("{outcome}_logitps")]] <-  logitps
    
    
    kb_transfer[[glue::glue("{outcome}_kb_transfer")]][["cov_subset"]] <- c(glue::glue("{outcome}_logitps"))
    
    
    #iter exposure
    transfered_adj_set <- kb_transfer[[glue::glue("{outcome}_kb_transfer")]][["step_adj_set"]]
    for (voi in names(transfered_adj_set)){
        adjustment_set <- transfered_adj_set[[voi]]
        
        ps_formula <- arsenal::formulize(voi, adjustment_set)

        #fit model
        modT <- glm(ps_formula,
                    data = train_cohort %>% mutate(weights = 1 /length(unique(train_cohort$.imp))),
                    family = "binomial",
                    weights = weights)
        
        #predict for all obs & get logit
        probT <- predict(modT, newdata = dt, type = "response")
        logitps <- -log(1/probT - 1)

        dt[[glue::glue("{voi}_logitps")]] <- logitps
        
        #replace var by PS col
        transfered_adj_set[[voi]] <- c(glue::glue("{voi}_logitps"))
        
    }
    kb_transfer[[glue::glue("{outcome}_kb_transfer")]][["step_adj_set"]] <- transfered_adj_set

    return(list(dt, kb_transfer))
}