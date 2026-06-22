#================================================================
# PROJET : Modélisation VAR-GARCH des données macroéconomiques
#          Burkina Faso, Mali et Niger (Zone UEMOA)
#================================================================
# 1. CHARGEMENT DES PACKAGES
#----------------------------------------------------------------
install.packages("WDI")
install.packages("vars")
install.packages("rmgarch")
#  Parti A modele VAR
library(vars)      # Estimation VAR, IRF, FEVD
library(urca)      # Tests de racine unité et cointégration
library(tseries)   # Tests complémentaires
library(ggplot2)   # Graphiques
library(reshape2)  # Manipulation des données
library(WDI)       # Données Banque Mondiale
library(rugarch)   # Modèles GARCH
library(rmgarch)   # GARCH multivarié
# 2. CHARGEMENT ET PRÉPARATION DES DONNÉES
#----------------------------------------------------------------
# Téléchargement depuis la Banque Mondiale
raw_data <- WDI(
  country   = c("BF", "ML", "NE"),
  indicator = c(
    "FP.CPI.TOTL.ZG",    # Inflation
    "NY.GDP.MKTP.KD.ZG", # Croissance PIB
    "FM.LBL.BMNY.GD.ZS"  # Masse monétaire M2
  ),
  start = 1990,
  end   = 2023
)
## Visualisation 
view(raw_data)
str(raw_data)
head(raw_data)

# Renommage correct des colonnes
names(raw_data)[names(raw_data) == "FP.CPI.TOTL.ZG"] <- "inflation"
names(raw_data)[names(raw_data) == "NY.GDP.MKTP.KD.ZG"] <- "pib"
names(raw_data)[names(raw_data) == "FM.LBL.BMNY.GD.ZS"] <- "m2"

# Séparation par pays
bf <- subset(raw_data, iso2c == "BF", select = c("year","inflation","pib","m2"))
ml <- subset(raw_data, iso2c == "ML", select = c("year","inflation","pib","m2"))
ne <- subset(raw_data, iso2c == "NE", select = c("year","inflation","pib","m2"))

# Tri par année
bf <- bf[order(bf$year), ]
ml <- ml[order(ml$year), ]
ne <- ne[order(ne$year), ]

# Calcul des moyennes pour les 3 pays
data <- data.frame(
  inflation = rowMeans(cbind(bf$inflation, ml$inflation, ne$inflation), na.rm = TRUE),
  pib       = rowMeans(cbind(bf$pib, ml$pib, ne$pib), na.rm = TRUE),
  m2        = rowMeans(cbind(bf$m2, ml$m2, ne$m2), na.rm = TRUE)
)

# Conversion en série temporelle
data_ts <- ts(data, start = 1990, frequency = 1)

# Configuration de la fenêtre (2 lignes, 2 colonnes)
par(mfrow = c(2, 2), bg = "white")

# Graphique Inflation
plot(data_ts[, "inflation"], main = "Inflation Moyenne", col = "blue", lwd = 2, ylab = "%")

# Graphique PIB
plot(data_ts[, "pib"], main = "Croissance PIB Moyenne", col = "red", lwd = 2, ylab = "%")

# Graphique Masse Monétaire
plot(data_ts[, "m2"], main = "Masse Monétaire M2 Moyenne", col = "green", lwd = 2, ylab = "%")

# Construction du tableau VAR avec moyenne des 3 pays
data <- data.frame(
  inflation = rowMeans(cbind(bf$inflation, ml$inflation, ne$inflation), na.rm = TRUE),
  pib       = rowMeans(cbind(bf$pib,       ml$pib,       ne$pib),       na.rm = TRUE),
  m2        = rowMeans(cbind(bf$m2,        ml$m2,        ne$m2),        na.rm = TRUE)
)

# Conversion en série temporelle
data <- ts(data, start = 1990, frequency = 1)
colnames(data) <- c("inflation", "pib", "m2")
print(head(data, 10))
# Graphique des séries
par(mfrow = c(2, 2), bg = "white")

# Inflation
plot(data[, "inflation"], type = "l",
     col  = "#D4AF37",    # jaune or
     lwd  = 2,
     main = "Inflation (moyenne UEMOA)",
     xlab = "Temps",
     ylab = "%",
     col.main = "#C0392B")  # titre en rouge

# PIB
plot(data[, "pib"], type = "l",
     col  = "#D4AF37",
     lwd  = 2,
     main = "Croissance PIB (moyenne UEMOA)",
     xlab = "Temps",
     ylab = "%",
     col.main = "#C0392B")

# Masse monétaire M2
plot(data[, "m2"], type = "l",
     col  = "#D4AF37",
     lwd  = 2,
     main = "Masse monétaire M2 (moyenne UEMOA)",
     xlab = "Temps",
     ylab = "% du PIB",
     col.main = "#C0392B")

par(mfrow = c(1, 1))

# 3. TESTS DE RACINE UNITÉ
#----------------------------------------------------------------
cat("\n=== TESTS DE RACINE UNITÉ ===\n")

test_racine_unite <- function(serie, nom) {
  # ADF test
  adf_test <- ur.df(serie, type = "trend", selectlags = "BIC")
  cat("\n", nom, ":\n")
  cat("  ADF statistique :", round(adf_test@teststat[1], 3), "\n")
  cat("  Valeurs critiques (5%) :", round(adf_test@cval[1, 2]), "\n")
  
  # KPSS test
  kpss_test <- kpss.test(serie, null = "Trend")
  cat("  KPSS statistique :", round(kpss_test$statistic, 3), "\n")
  cat("  p-value KPSS :", round(kpss_test$p.value, 3), "\n")
}
for(i in 1:3) {
  test_racine_unite(data[, i],paste0("d_", colnames(data)[i]))
}

# Différenciation si nécessaire
data_diff <- diff(data)
cat("\n=== TESTS SUR LES DIFFÉRENCES ===\n")
for(i in 1:3) {
  test_racine_unite(data_diff[, i], paste0("d", colnames(data)[i]))
}
  
 # 4. SÉLECTION DU NOMBRE DE RETARDS 
  #----------------------------------------------------------------
  cat("\n=== SÉLECTION DU NOMBRE DE RETARDS ===\n")
  
  lag_selection <- VARselect(data_diff, lag.max = 8, type = "const")
  print(lag_selection)
  
  cat("\nMeilleur retard selon :\n")
  cat("  AIC :", lag_selection$selection[1], "\n")
  cat("  HQ  :", lag_selection$selection[2], "\n")
  cat("  SC  :", lag_selection$selection[3], "\n")
  cat("  FPE :", lag_selection$selection[4], "\n")
  
  # Choix du retard optimal
  p_opt <- 2
  
  # 5. ESTIMATION DU VAR
  #----------------------------------------------------------------
  cat("\n=== ESTIMATION DU VAR(p=", p_opt, ") ===\n", sep = "")
  
  var_model <- VAR(data_diff, p = p_opt, type = "const")
  summary(var_model)
  
  cat("\nCoefficients estimés :\n")
  print(coef(var_model))
  
  # 6. DIAGNOSTIC DU MODÈLE
  #----------------------------------------------------------------
  cat("\n=== DIAGNOSTIC DU MODÈLE ===\n")
  
  # Test d'autocorrélation des résidus (Portmanteau)
  serial_test <- serial.test(var_model, lags.pt = 10, type = "PT.asymptotic")
  print(serial_test)
  
  # Test de normalité
  norm_test <- normality.test(var_model)
  print(norm_test)
  
  # Test d'hétéroscédasticité (ARCH)
  arch_test <- arch.test(var_model, lags.multi = 5)
  print(arch_test)
  #Etape preliminaire
par(ask=FALSE)
  # Graphiques des résidus
  plot(var_model)
  

  # 7. TEST DE CAUSALITÉ DE GRANGER
  #----------------------------------------------------------------
  cat("\n=== TEST DE CAUSALITÉ DE GRANGER ===\n")
  
  causality_inf <- causality(var_model, cause = "inflation")
  print(causality_inf)
  
  causality_pib <- causality(var_model, cause = "pib")
  print(causality_pib)
  
  causality_m2 <- causality(var_model, cause = "m2")
  print(causality_m2)
  
   # 8. FONCTIONS DE RÉPONSE IMPULSIONNELLE (IRF)
  #----------------------------------------------------------------
  cat("\n=== FONCTIONS DE RÉPONSE IMPULSIONNELLE ===\n")
  
  # IRF avec décomposition de Cholesky
  irf_chol <- irf(var_model,
                  impulse  = "inflation",
                  response = c("pib", "m2"),
                  n.ahead  = 20,
                  ortho    = TRUE,
                  boot     = TRUE,
                  runs     = 500
 

# 2. On définit une zone propre (1 ligne, 2 colonnes pour pib et m2)
par(mfrow = c(1, 2))

# 3. On lance le graphique avec des titres clairs
plot(irf_chol, main = "Réponse aux chocs d'inflation", mar = c(4, 4, 2, 1), xlab = "Horizons (Années)", ylab = "Réponse")


  # IRF généralisées
  irf_gen <- irf(var_model,
                 impulse  = "inflation",
                 response = c("pib", "m2"),
                 n.ahead  = 20,
                 ortho    = FALSE,
                 boot     = TRUE,
                 runs     = 500)
  plot(irf_gen)
  
  # Comparaison des ordres
  # Ordre 1 : inflation, pib, m2
  irf_ord1 <- irf(var_model,
                  impulse  = "inflation",
                  response = "pib",
                  n.ahead  = 20,
                  ortho    = TRUE)
  # Ordre 2 : m2, pib, inflation (inverse)
  data_reordered  <- data_diff[, c("m2", "pib", "inflation")]
  var_reordered   <- VAR(data_reordered, p = p_opt, type = "const")
  irf_ord2        <- irf(var_reordered,
                         impulse  = "m2",
                         response = "pib",
                         n.ahead  = 20,
                         ortho    = TRUE)
  
  
  
  # 9. DÉCOMPOSITION DE LA VARIANCE (FEVD)
  #----------------------------------------------------------------
  cat("\n=== DÉCOMPOSITION DE LA VARIANCE ===\n")
  
  fevd_result <- fevd(var_model, n.ahead = 10)
  print(fevd_result)
  plot(fevd_result)
  
  # Graphique avec couleurs personnalisées
  
  # Réinitialisation graphique
  dev.off()
  par(mar = c(3, 3, 3, 3))
  
  # Graphique
  plot(fevd_result,
       col  = c("#D4AF37",   # jaune or  → inflation
                "#C0392B",   # rouge     → pib
                "#000000"),  # noir      → m2
       lwd  = 2,
       main = "Décomposition de la Variance (FEVD) - Zone UEMOA")
  
  # 10. PRÉVISION
  #----------------------------------------------------------------
  cat("\n=== PRÉVISION ===\n")
  
  forecast <- predict(var_model, n.ahead = 8, ci = 0.95)
  print(forecast)
  
  par(mfrow = c(2, 2))
  plot(forecast)
  par(mfrow = c(1, 1))
  
  fanchart(forecast)
  
  # 11. TEST DE COINTÉGRATION DE JOHANSEN
  #----------------------------------------------------------------
  cat("\n=== TEST DE COINTÉGRATION DE JOHANSEN ===\n")
  
  johansen_test <- ca.jo(data, type = "trace", ecdet = "const", K = p_opt)
  summary(johansen_test)
  
  # 12. ESTIMATION VECM SI NÉCESSAIRE
  #----------------------------------------------------------------
  if(johansen_test@teststat[1] > johansen_test@cval[1, 2]) {
    cat("\nPrésence de cointégration - Estimation d'un VECM\n")
    
    vecm_model     <- cajorls(johansen_test, r = 1)
    print(vecm_model)
    
    var_from_vecm  <- vec2var(johansen_test, r = 1)
    irf_vecm       <- irf(var_from_vecm, n.ahead = 20)
    plot(irf_vecm)
  }
  
  
  # 13. MODÈLE GARCH SUR LES RÉSIDUS DU VAR
  #----------------------------------------------------------------
  cat("\n=== MODÈLE GARCH SUR LES RÉSIDUS ===\n")
  
  # Extraction des résidus du VAR
  residus <- residuals(var_model)
  
  # Spécification et estimation GARCH(1,1) pour chaque variable
  for(var_name in colnames(residus)) {
    cat("\n--- GARCH pour :", var_name, "---\n")
    
    spec <- ugarchspec(
      variance.model     = list(model = "sGARCH",
                                garchOrder = c(1, 1)),
      mean.model         = list(armaOrder = c(0, 0),
                                include.mean = TRUE),
      distribution.model = "norm"
    )
    
    fit <- ugarchfit(spec = spec, data = residus[, var_name])
    print(fit)
    
    # Réinitialisation graphique
    dev.off()
    par(mar  = c(3, 3, 3, 3),
        bg   = "white")
    
    # Graphique volatilité conditionnelle
    plot(fit, which = 3,
         col  = "#D4AF37")   # jaune or pour la courbe principale
    # Graphique résidus standardisés
    plot(fit, which = 10,
         col  = "#C0392B")   # rouge pour les résidus
  }
  # /////////////////////////////////////////////////////////////////////////////
  # Partie B modele GARCH
  library(rugarch)
  library(FinTS)
  # ETAPE 1 : STATISTIQUES DESCRIPTIVES DES SÉRIES
  #================================================================
  cat("\n=== STATISTIQUES DESCRIPTIVES ===\n")
  
  # Conversion en dataframe pour faciliter le travail
  series_list <- list(
    inflation = as.numeric(data[, "inflation"]),
    pib       = as.numeric(data[, "pib"]),
    m2        = as.numeric(data[, "m2"])
  )
  
  for(nom in names(series_list)) {
    cat("\n--- Série :", nom, "---\n")
    cat("  Moyenne   :", round(mean(series_list[[nom]], na.rm = TRUE), 4), "\n")
    cat("  Variance  :", round(var(series_list[[nom]],  na.rm = TRUE), 4), "\n")
    cat("  Asymétrie :", round(skewness(series_list[[nom]], na.rm = TRUE), 4), "\n")
    cat("  Kurtosis  :", round(kurtosis(series_list[[nom]],  na.rm = TRUE), 4), "\n")
  }
  #================================================================
  # ETAPE 2 : VISUALISATION DES SÉRIES BRUTES
  #================================================================
  cat("\n=== VISUALISATION DES SÉRIES ===\n")
  
  dev.off()
  par(mfrow = c(3, 1), mar = c(3, 3, 3, 1))
  
  # Inflation
  plot(as.numeric(data[, "inflation"]),
       type = "l",
       col  = "#D4AF37",
       lwd  = 2,
       main = "Inflation - Zone UEMOA (BF, ML, NE)",
       xlab = "Temps",
       ylab = "%",
       col.main = "#C0392B")
  
  # PIB
  plot(as.numeric(data[, "pib"]),
       type = "l",
       col  = "#D4AF37",
       lwd  = 2,
       main = "Croissance PIB - Zone UEMOA (BF, ML, NE)",
       xlab = "Temps",
       ylab = "%",
       col.main = "#C0392B")
  
  # M2
  plot(as.numeric(data[, "m2"]),
       type = "l",
       col  = "#D4AF37",
       lwd  = 2,
       main = "Masse monétaire M2 - Zone UEMOA (BF, ML, NE)",
       xlab = "Temps",
       ylab = "% du PIB",
       col.main = "#C0392B")
  
  par(mfrow = c(1, 1))
  
  #================================================================
  # ETAPE 3 : TESTS DE RACINE UNITÉ AVANT GARCH
  #================================================================
  cat("\n=== TESTS DE RACINE UNITÉ ===\n")
  
  for(nom in names(series_list)) {
    cat("\n--- Série :", nom, "---\n")
    adf <- ur.df(series_list[[nom]], type = "trend", selectlags = "BIC")
    cat("  ADF statistique    :", round(adf@teststat[1], 3), "\n")
    cat("  Valeur critique 5% :", round(adf@cval[1, 2], 3), "\n")
  }
  
  #================================================================
  # ETAPE 4 : TEST ARCH AVANT ESTIMATION GARCH
  #================================================================
  cat("\n=== TESTS ARCH ===\n")
  
  for(nom in names(series_list)) {
    cat("\n--- Test ARCH pour :", nom, "---\n")
    arch <- ArchTest(series_list[[nom]], lags = 5)
    cat("  Chi-squared :", round(arch$statistic, 4), "\n")
    cat("  p-value     :", round(arch$p.value,   4), "\n")
    if(arch$p.value < 0.05) {
      cat("  → Effets ARCH détectés : GARCH justifié ✓\n")
    } else {
      cat("  → Pas d effets ARCH détectés\n")
    }
  }
  
  #================================================================
  # ETAPE 5 : ESTIMATION GARCH(1,1) POUR CHAQUE SÉRIE
  #================================================================
  cat("\n=== ESTIMATION GARCH(1,1) ===\n")
  
  # Spécification GARCH(1,1)
  spec_garch <- ugarchspec(
    variance.model     = list(model      = "sGARCH",
                              garchOrder = c(1, 1)),
    mean.model         = list(armaOrder    = c(0, 0),
                              include.mean = TRUE),
    distribution.model = "norm"
  )
  
  # Stocker les résultats
  fits <- list()
  
  for(nom in names(series_list)) {
    cat("\n--- GARCH(1,1) pour :", nom, "---\n")
    fits[[nom]] <- ugarchfit(spec = spec_garch,
                             data = series_list[[nom]])
    print(fits[[nom]])
  }
  
  #================================================================
  # ETAPE 6 : VOLATILITÉ CONDITIONNELLE
  #================================================================
  cat("\n=== VOLATILITÉ CONDITIONNELLE ===\n")
  
  couleurs <- c(inflation = "#D4AF37",   # jaune or
                pib       = "#C0392B",   # rouge
                m2        = "#000000")   # noir
  
  for(nom in names(series_list)) {
    
   
    dev.off()
    par(mar = c(3, 3, 3, 3))
    vol <- sigma(fits[[nom]])
    
    plot(vol,
         type = "l",
         col  = couleurs[nom],
         lwd  = 2,
         main = paste("Volatilité conditionnelle GARCH(1,1) -", nom),
         xlab = "Temps",
         ylab = "Volatilité",
         col.main = "#C0392B")
  }
  
  #================================================================
  # ETAPE 7 : DIAGNOSTIC DU MODÈLE GARCH
  #================================================================
  cat("\n=== DIAGNOSTIC GARCH ===\n")
  
  for(nom in names(series_list)) {
    cat("\n--- Diagnostic pour :", nom, "---\n")
    
    # Test de Ljung-Box sur résidus standardisés
    resid_std <- residuals(fits[[nom]], standardize = TRUE)
    lb_test   <- Box.test(resid_std, lag = 10, type = "Ljung-Box")
    cat("  Ljung-Box p-value :", round(lb_test$p.value, 4), "\n")
    
    # Test ARCH sur résidus standardisés
    arch_resid <- ArchTest(resid_std, lags = 5)
    cat("  ARCH test p-value :", round(arch_resid$p.value, 4), "\n")
    
    if(arch_resid$p.value > 0.05) {
      cat("  → Modèle GARCH bien spécifié ✓\n")
    } else {
      cat("  → Effets ARCH résiduels → envisager GARCH(1,2) ou EGARCH\n")
    }
  }
  
  #================================================================
  # ETAPE 8 : PRÉVISION DE LA VOLATILITÉ
  #================================================================
  cat("\n=== PRÉVISION DE LA VOLATILITÉ ===\n")
  
  for(nom in names(series_list)) {
    cat("\n--- Prévision pour :", nom, "---\n")
    
    forecast_garch <- ugarchforecast(fits[[nom]], n.ahead = 8)
    print(forecast_garch)
    
    # Graphique prévision
    dev.off()
    par(mar = c(3, 3, 3, 3)) 
    
    plot(forecast_garch,
         which = 3,
         col   = couleurs[nom])
    
    