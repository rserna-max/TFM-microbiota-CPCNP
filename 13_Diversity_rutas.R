# 13_Diversity_rutas.R
# Analisis de diversidad funcional alfa y beta de las muestras basales de la rama experimental
# sigue la misma estructura que el script 06_Diversity.R pero con los datos de abundancia (CPM) de las rutas de HUMAnN
# Alfa diversidad, se mira riqueza, shannon, simpson, pielou, comparadas con test de wilcoxon
# Beta diversidad, distancia de Bray-Curtis, PCoA, PERMANOVA ajustada por batch betadisper

# Antes de ejecutar     -> conda activate r_TFM
# Uso                   -> Rscript 13_Diversity_rutas.R

#######################################################################

# libraries ----

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(phyloseq)
  library(microbiome)
  library(vegan) # se carga despues de microbiome porque los dos tienen una funcion diversity() y se usa la de vegan
})

# 1. Paths y parametros ----

rutas_file <- "~/TFM/humann/tablas_finales/todas_pathabundance_cpm.tsv" # tabla de rutas en CPM
metadata_file <- "~/TFM/databases/NADIMII_BBDD_paperrevision_CORREGIDA_Bis_New_V2_recod_5y.txt" # metadata
salida_dir <- "~/TFM/diversidad_funcional"

figuras_dir <- file.path(salida_dir, "figuras")
dir.create(figuras_dir, showWarnings = FALSE, recursive = TRUE)

deteccion <- 1 # cutoff para la abundancia (1 CPM)
prevalencia <- 0.1 # cutoff para la prevalencia (10%)

variables <- c("Batch_pre", "Sex", "BMI_recod_cat", "age_cat_old", "smoking_recod_ever",
               "pCR_analysis", "PFS_18m", "OS_24m", "Colitis_neo") # variables que se van a analizar (Batch + clinicas + outcomes + toxicidad)

# 2. Datos ----
rutas <- read.delim(rutas_file, row.names = 1, check.names = FALSE, quote = "") # usamos el quote porque algunos nombres de rutas llevan comillas

# Se decide eliminar la informacion estartificada por taxon y solo nos quedamos con el total de la ruta
# que son las filas que no contienen "|", además de eliminar los datos de genefamilies sin mapear (UNMAPPED)
# y sin integrar ("UNINTEGRATED")
rutas <- rutas[!grepl("|", rownames(rutas), fixed = TRUE) &
                 !rownames(rutas) %in% c("UNMAPPED", "UNINTEGRATED"),]

# Los nombres de los pathways siguen una estructura fija que es: "Codigo: Descripcion"
# se decide nombrar la fila con el codigo y guardar la descripcion
rownames(rutas) <- sub(": .*", "", rownames(rutas)) # Extraemos el codigo

# Extraemos el ID de las muestras EJ: 00100081B -> s_00100081
colnames(rutas) <- sub("B?_Abundance.*", "", colnames(rutas)) # se sustituye B_Abundance o _Abundance
colnames(rutas) <- sprintf("s_%08d", as.integer(colnames(rutas))) # se asegura de la estructura de 8 digitos con 0 a al izquierda si faltan digitos y el prefijo "s_"

# Arreglo de formato para el metadaata
metadata <- read.delim(metadata_file, check.names = FALSE, na.strings = c("NA", "", "-"))
metadata$PatientID  <- sprintf("s_%08d", as.integer(metadata$PatientID)) # Dejar ID de muestras con el formato adecuado (8 digitos, y si hay menos se añaden 0 a la izquiera y siempre prefijo "s_")
metadata$Colitis_neo <- ifelse(metadata$Colitis_in_neo == 1, "Yes", "No")
# Solo cogemos los pacinetes de la rama experimental con muestra secuenciada
metadata <- metadata[metadata$Arm == "Experimental" &
                       metadata$PatientID %in% colnames(rutas),]
rownames(metadata) <- metadata$PatientID
rutas <- rutas[, metadata$PatientID]

# Factorizar variables a emplear
metadata[variables] <- lapply(metadata[variables], factor)

print(paste("Hay ", nrow(metadata), " pacientes con muestras secuenciadas"))
print(summary(metadata[variables]))

# Vamos a calcular los procentajes de cada ruta en funcion de sus CPM habiendo eliminado ya UNMAPPED y UNINTEGRATED
rutas_rel <- sweep(rutas, 2, colSums(rutas), "/")

# 3. Diversidad alfa ----

# Calculamos todos los parametros antes de hacer el filtrado de prevalenia y deteccion
# vamos a emplear el paquete vegan 
alfa <- data.frame(
  Richness = specnumber(t(rutas_rel)),
  Shannon = diversity(t(rutas_rel), "shannon"),
  Simpson = diversity(t(rutas_rel), "simpson")
)
alfa$Pielou <- alfa$Shannon / log(alfa$Richness)

metricas <- colnames(alfa)
print(summary(alfa))
write.csv(alfa, file.path(salida_dir, "alfa_rutas_por_muestra.csv"))

# Test de Wilcoxon para cada variable y para cada metrica
datos_alfa <- cbind(metadata[variables], alfa)
# Bucle for para aplicar el test recorriendo las variables y otro recorriendo las metricas
alfa_tests <- data.frame()
# Por variable
for (variable in variables) {
  # Por metrica
  for (metrica in metricas) {
    # Prueba de wilcoxon
    prueba <- wilcox.test(
      datos_alfa[[metrica]] ~ datos_alfa[[variable]],
      exact = FALSE
    )
    # Rellenamos una fila con el resultado
    new_row <- data.frame(
      Metrica = metrica,
      Variable = variable,
      p = prueba$p.value
    )
    # Se añade la fila a la tabla de resultados
    alfa_tests <- rbind(alfa_tests, new_row)
  }
}
# Guardar resultados de los test
write.csv(alfa_tests, file.path(salida_dir, "alfa_rutas_tests.csv"), row.names = FALSE)

# 4. Diversidad Beta ----

# Hacemos el filtrado de abundancia y prevalencia empleando los CPM originales  no las proporciones reclaculadas
ps_cpm <- phyloseq(otu_table(as.matrix(rutas), taxa_are_rows = TRUE),
                   sample_data(metadata))
rutas_filtradas <- taxa_names(core(ps_cpm, detection = deteccion, prevalence = prevalencia))
print(paste("Rutas tras el filtrado: ", length(rutas_filtradas)))
print(paste("Rutas eliminadas con ese filtrado: ", (nrow(rutas) - length(rutas_filtradas))))

# Objeto phyloseq con las rutas filtradas y los valores reescalados
ps <- phyloseq(otu_table(as.matrix(rutas_rel[rutas_filtradas,]), taxa_are_rows = TRUE),
               sample_data(metadata))

# Distancia de Bray-Curtis y PCoA
bray <- phyloseq::distance(ps, "bray")
pcoa_bray <- ordinate(ps, "PCoA", bray)
varianza <- round(pcoa_bray$values$Relative_eig * 100, 1)

# PERMANOVA y betadisper para una variable
test_beta <- function(v) {
  # Primero filtramos las muestras con dato disponible
  con_dato <- rownames(metadata)[!is.na(metadata[[v]]) & !is.na(metadata$Batch_pre)]
  meta_v <- metadata[con_dato, ]
  dist_v <- as.dist(as.matrix(bray)[con_dato, con_dato])
  # La variable batch se analiza por separado y para el resto se ajusta precisamente por Batch
  modelo <- if (v == "Batch_pre") "dist_v ~ Batch_pre" else paste("dist_v ~ Batch_pre +", v)
  set.seed(123) # fijamos semilla de aleatoriedad
  permanova <- adonis2(as.formula(modelo), data = meta_v,
                       permutations = 999,
                       by = "margin")
  # Ahora hacemos el test de betadisper para ver si la dispersion de los grupos es comprable
  dispersion <- anova(betadisper(dist_v, meta_v[[v]], bias.adjust = TRUE))
  data.frame(Variable = v, Modelo = sub("dist_v ", "", modelo), n = nrow(meta_v),
             R2 = permanova[v, "R2"], F = permanova[v, "F"], p = permanova[v, "Pr(>F)"],
             p_betadisper = dispersion[1, "Pr(>F)"])
}

# Generamos y guardamos los resultados con un bucle for como antes
beta_tests <- data.frame()

for (variable in variables) {
  # Ejecutamos la funcion que hemos creado
  resultado <- test_beta(variable)
  # Añadimos el resultado a la tabla
  beta_tests <- rbind(beta_tests, resultado)
}

# Guardamos los resutlados
write.csv(beta_tests, file.path(salida_dir, "beta_rutas_tests.csv"), row.names = FALSE)

# 5. Figuras ----

# Colores a emplear
colores <- c("#404969", "#ff7f50")

# Estetica del panel
tema <- theme_classic(base_size = 14) +
  theme(panel.border = element_rect(color = "black", fill = NA),
        plot.title = element_text(face = "bold", hjust = 0.5),
        axis.text = element_text(color = "black"))

# Titulo de cada variable
titulos <- c(Batch_pre = "Tanda NGS", Sex = "Sexo", BMI_recod_cat = "BMI", age_cat_old = "Edad",
             smoking_recod_ever = "Tabaquismo", pCR_analysis = "Respuesta patologica",
             PFS_18m = "PFS 18 meses", OS_24m = "OS 24 meses", Colitis_neo = "Colitis")

quitar_guiones <- function(x) gsub("_", " ", x)

for (v in variables) {
  
  # Alfa diversidad, un boxplot por metrica, con el p-valor nominal encima
  datos_v <- datos_alfa[!is.na(datos_alfa[[v]]), ] %>%
    pivot_longer(all_of(metricas), names_to = "Metrica", values_to = "Valor")
  
  tests_v <- alfa_tests[alfa_tests$Variable == v, ]
  etiquetas <- setNames(paste0(quitar_guiones(tests_v$Metrica),
                               "\np = ", signif(tests_v$p, 2)),
                        tests_v$Metrica)
  
  fig_alfa <- ggplot(datos_v, aes(x = .data[[v]], y = Valor, fill = .data[[v]])) +
    geom_boxplot(alpha = 0.8, outlier.shape = NA) +
    geom_point(position = position_jitter(width = 0.15, height = 0), alpha = 0.6) +
    facet_wrap(~ factor(Metrica, levels = metricas), scales = "free_y", nrow = 1,
               labeller = as_labeller(etiquetas)) +
    scale_fill_manual(values = colores, labels = quitar_guiones) +
    labs(title = titulos[v], x = NULL, y = NULL, fill = NULL) +
    tema +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "bottom")
  
  ggsave(file.path(figuras_dir, paste0("alfa_rutas_", v, ".png")), fig_alfa, width = 12, height = 5, dpi = 300)
  
  # Beta diversidad, PCoA con el resultado de la PERMANOVA
  beta_v <- beta_tests[beta_tests$Variable == v, ]
  
  fig_beta <- plot_ordination(ps, pcoa_bray, color = v) +
    geom_point(size = 3, alpha = 0.85) +
    stat_ellipse(linewidth = 0.8) +
    scale_color_manual(values = colores, labels = quitar_guiones, na.translate = FALSE) +
    labs(title = titulos[v],
         subtitle = paste0("PERMANOVA: R2 = ", round(beta_v$R2, 3), ", p = ", signif(beta_v$p, 2)),
         x = paste0("PCoA1 (", varianza[1], "%)"), y = paste0("PCoA2 (", varianza[2], "%)"), color = NULL) +
    tema
  
  ggsave(file.path(figuras_dir, paste0("beta_rutas_", v, ".png")), fig_beta, width = 7, height = 5, dpi = 300)
}

# Versiones de R y de los paquetes
sessionInfo()