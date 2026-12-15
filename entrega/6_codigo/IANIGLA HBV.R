glacio_hydrological_hbv <- function(basin,
                                    tair,
                                    precip,
                                    pet,
                                    param_snow,
                                    param_ice,
                                    param_soil,
                                    param_route,
                                    param_route_ice,
                                    param_tf,
                                    init_snow = 0,
                                    init_ice = 20,
                                    init_soil = 0,
                                    init_route = c(0, 0, 0),
                                    init_route_ice = 0
){
  n_it <- nrow(basin)
  
  # create output lists
  snow_module   <- list()
  ice_module    <- list()
  soil_module   <- list()
  route_module  <- list()
  route_ice_mod <- list()
  tf_module     <- list()
  
  # snow and soil module in every elevation band
  for(i in 1:n_it){
    snow_module[[ i ]] <-
      SnowGlacier_HBV(model = 1, inputData = cbind(tair[ , i], precip[ , i]),
                      initCond =  c(init_snow, 2), param = param_snow)
    
    ice_module[[ i ]] <-
      SnowGlacier_HBV(model = 1, inputData = cbind(tair[ , i], precip[ , i]),
                      initCond =  c(init_ice, 1, basin[i, 'rel_ice']), param = param_ice)
    
    soil_module[[ i ]] <-
      Soil_HBV(model = 1, inputData = cbind(snow_module[[i]][ , 5] , pet[ , i]),
               initCond = c(init_soil, basin[i, 'rel_soil']), param = param_soil )
    
  } # end for
  
  # get total soil discharge
  soil_disch <- lapply(X = 1:n_it, FUN = function(x){
    out <- soil_module[[x]][ , 1]
  })
  soil_disch <- Reduce(f = `+`, x = soil_disch)
  
  # get swe and total ice melt for all glacier area
  ice_disch <- lapply(X = 1:n_it, FUN = function(x){
    out <- ice_module[[x]][ , 9]
  })
  ice_disch <- Reduce(f = `+`, x = ice_disch)
  
  ice_swe   <- lapply(X = 1:n_it, FUN = function(x){
    out <- ice_module[[x]][ , 3] *  (basin[x, 'rel_ice'] / sum(basin[ , 'rel_ice']) )
  })
  ice_swe <- Reduce(f = `+`, x = ice_swe)
  
  # get total Prain, Psnow and SWE
  # total rainfall
  pp_rain <- lapply(1:n_it, function(x){
    snow_module[[x]][,1] * basin[x,'rel_soil'] +   # rainfall on soil/snow area
      ice_module[[x]][,1]  * basin[x,'rel_ice']      # rainfall on glacier area
  })
  pp_rain <- Reduce(`+`, pp_rain)
  
  # total snowfall
  pp_snow <- lapply(1:n_it, function(x){
    snow_module[[x]][,2] * basin[x,'rel_soil'] + 
      ice_module[[x]][,2]  * basin[x,'rel_ice']
  })
  pp_snow <- Reduce(`+`, pp_snow)
  
  # total SWE
  swe <- lapply(1:n_it, function(x){
    snow_module[[x]][,3] * basin[x,'rel_soil'] + 
      ice_module[[x]][,3]  * basin[x,'rel_ice']
  })
  swe <- Reduce(`+`, swe)
  
  # route module
  route_module <- Routing_HBV(model = 1, lake = F, inputData = as.matrix(soil_disch),
                              initCond = init_route, param = param_route )
  
  route_ice    <- Glacier_Disch(model = 1, inputData = cbind(ice_swe, ice_disch),
                                initCond = init_route_ice, param = param_route_ice  )
  
  # transfer function
  tf_soil <- round(
    UH(model = 1, Qg = route_module[ , 1], param = param_tf), 4  )
  
  tf_ice  <- round(
    UH(model = 1, Qg = route_ice[ , 1], param = param_tf), 4  )
  
  tf_out  <- tf_soil + tf_ice
  
  return( cbind(total = tf_out, soil = tf_soil, glacier = tf_ice, pp_rain = pp_rain, pp_snow = pp_snow, swe = swe) )
  
}