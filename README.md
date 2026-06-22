# Sahel_Inflation_Volatility_VAR_GARCH_Analysis
# Inflation_Dynamics_VAR_GARCH_Sahel

## Modélisation de la dynamique de l'inflation et de sa volatilité : une approche hybride VAR-GARCH appliquée aux économies du Sahel

---

## Résumé

Ce projet analyse les déterminants de l'inflation et de sa volatilité dans les économies du Sahel (Burkina Faso, Mali et Niger) sur la période 1990-2023. L'étude combine un modèle VAR (Vector AutoRegression) pour analyser les interactions dynamiques entre les variables macroéconomiques et un modèle GARCH pour modéliser la volatilité conditionnelle de l'inflation.

---

## Méthodologie & Données

### Source des données
Banque Mondiale (World Development Indicators)  
Période : 1990-2023  
Moyenne régionale Burkina Faso – Mali – Niger  

### Variables étudiées
- Inflation (%)
- Croissance du PIB réel (%)
- Masse monétaire M2 (% du PIB)

### Approche Économétrique

**Synthèse méthodologique ( :**  
Les données sont d’abord explorées et testées pour leur stationnarité afin d’assurer leur validité économétrique. Un modèle VAR est ensuite estimé pour capturer les dynamiques d’interdépendance entre les variables macroéconomiques, enrichi par des analyses de causalité, de réponse impulsionnelle et de prévision. Enfin, la dynamique de volatilité de l’inflation est modélisée à l’aide d’un modèle GARCH afin de mettre en évidence la persistance et l’intensité des chocs inflationnistes.

---

## Résultats Clés

- Les séries macroéconomiques présentent des dynamiques interdépendantes.  
- La croissance du PIB influence significativement l'évolution future de l'inflation.  
- Une relation de long terme existe entre les variables macroéconomiques étudiées.  
- L'inflation présente une volatilité persistante justifiant l'utilisation d'un modèle GARCH.  
- Les chocs inflationnistes peuvent avoir des effets durables sur les économies sahéliennes.  

---

## Graphiques Principaux

- Évolution de l'inflation (1990-2023)  
- Évolution du PIB réel  
- Évolution de la masse monétaire M2  
- Réponses impulsionnelles (IRF)  
- Décomposition de la variance (FEVD)  
- Prévisions VAR  
- Volatilité conditionnelle GARCH  

---

## Structure du Projet

/data        → Données WDI  
/scripts     → Codes R des modèles VAR et GARCH  
/figures     → Graphiques et visualisations  
/results     → Résultats économétriques  
/report      → Rapport complet  

---

## Outils Utilisés

R  
vars  
tseries  
urca  
forecast  
rugarch  
ggplot2  
tidyverse  

---

## Auteur

Imane Salamata Wend-Kuni Zougmore  

Master en Statistique Économique  
Université Thomas Sankara  

---

## Mots-clés

Inflation, VAR, GARCH, Volatilité, Macroéconomie, Sahel, Burkina Faso, Mali, Niger, Causalité de Granger, Cointégration, Prévision économique.
