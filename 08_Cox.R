# 08_Cox.R
#
# Analisis de supervivencia (PFS) de todas las especies que superan el filtrado de deteccion
# y prevalencia (el mismo que en 07_ANCOMBC2.R). Para cada especie se estratifica a
# los pacientes por deteccion y/o por la mediana de la abundancia de la bacteria
# y se ajusta un modelo COX ajustado por batch
#
# Antes de usar:     -> conda activate r_TFM
# Uso                -> Rscript 08_Cox.R

##############################################################################

# Libraries ----
library(survival)
library(phyloseq)
library(microbiome)

# 1. Paths y parametros ----
especies_file <- "~/TFM/diversidad/combined_relab_metaphlan_species.tsv" # tabla taxonomica combinada
metadata_file <- "~/TFM/databases/NADIMII_BBDD_paperrevision_CORREGIDA_Bis_New_V2_recod_5y.txt" # metadata

salida_dir <- "~/TFM/supervivencia"

# crear directorio de salida si no existe
dir.create(salida_dir, showWarnings = FALSE, recursive = TRUE)

# Variables a emplear
col_tiempo <- "PFS_month" 
col_evento <- "PFS_status"

deteccion <- 0.001 # cutoff para la abundancia relativa (0.1%)
prevalencia <- 0.1 # cutoff para la prevalencia (10%)
alfa <- 0.05 # nivel de significacion para el p ajustado
min_grupo <- 5 # numero de pacientes minimo por grupo para poder usar un cutoff

# 2. Datos ----

# Tabla de abundancias
especies <- read.delim(especies_file, row.names = 1, check.names = FALSE)
especies <- especies[grepl("k__Bacteria", rownames(especies)),] / 100
rownames(especies) <- sub(".*s__", "", rownames(especies)) # nos quedamos con el nombre de la especie

# Arreglo de formato para el metadaata
metadata <- read.delim(metadata_file, check.names = FALSE, na.strings = c("NA", "", "-"))
metadata$PatientID  <- sprintf("s_%08d", as.integer(metadata$PatientID)) # Dejar ID de muestras con el formato adecuado (8 digitos, y si hay menos se añaden 0 a la izquiera y siempre prefijo "s_")

# Solo cogemos los pacinetes de la rama experimental con muestra secuenciada
metadata <- metadata[metadata$Arm == "Experimental" &
                       metadata$PatientID %in% colnames(especies),]
rownames(metadata) <- metadata$PatientID
especies <- especies[, metadata$PatientID]

# Comprobar que las columnas especificadas existen
if (all(c(col_tiempo, col_evento) %in% colnames(metadata))) {
  print("Las variables de supervivencia libre de progresión estan contenidas en metadata")
} else {
  print("CUIDADO: alguna de las variables de supervivencia libre de progresión no aparece en metadata")
}

# Filtrado de especies por deteccion y prevalencia, igual que en 07_ANCOMBC2.R
ps <- phyloseq(otu_table(as.matrix(especies), taxa_are_rows = TRUE),
               sample_data(metadata))
ps <- core(ps, detection = deteccion, prevalence = prevalencia)
print(paste("Especies tras el filtrado:", ntaxa(ps)))

especies <- as(otu_table(ps), "matrix")

# 3. Puntos de corte ----
# El objetivo es estratificar nuestra cohorte de estudio en dos grupos siendo el
# primer grupo el de referencia. Vamos a emplear dos puntos de corte:
# det -> No se detecta (abundancia ==0) vs Detectada
# med -> Baja (<= mediana) vs Alta (> mediana)
# Para ello vamos a hacer una funcion que contempla la posibilidad de que 
# haya bacterias que por su distribucion no puedan tener estos dos puntos de corte 
# en cuyo caso devuelve NULL

cortar <- function(abundancia, corte) {
  if (corte == "det") {
    grupo <- factor(ifelse(abundancia > 0, "Detectada", "No detectada"),
                    levels = c("No detectada", "Detectada"))
  } else {
    # vamos a especificar que pasa si la mediana es 0 que seria la situacion anterior
    if (median(abundancia) == 0) return(NULL)
    grupo <- factor(ifelse(abundancia > median(abundancia), "Alta", "Baja"),
                    levels = c("Baja", "Alta"))
  }
  if (min(table(grupo)) < min_grupo) return(NULL)
  grupo
}

# 4. Modelos de Cox ----
resultados <- data.frame()

for (especie in rownames(especies)) {
  abundancia <- as.numeric(especies[especie,])
  
  for (corte in c("det", "med")) {
    grupo <- cortar(abundancia, corte)
    if (is.null(grupo)) next # punto de corte no valido para esta especie
    datos <- data.frame(tiempo = metadata[[col_tiempo]], evento = metadata[[col_evento]],
                        grupo = grupo, Batch_pre = factor(metadata$Batch_pre))
    datos <- na.omit(datos)
    n <- table(datos$grupo)
    eventos <- tapply(datos$evento, datos$grupo, sum)
    # LogRank Test
    p_logrank <- survdiff(Surv(tiempo, evento) ~ grupo, data = datos)$pvalue
    
    # Modelo Cox
    # Si un grupo no tiene eventos el HR no se puede estimar (NA), pero el p si es valido
    modelo <- suppressWarnings(coxph(Surv(tiempo, evento) ~ grupo + Batch_pre, data = datos))
    modelo_batch <- coxph(Surv(tiempo, evento) ~ Batch_pre, data = datos)
    p_cox <- anova(modelo_batch, modelo)[["Pr(>|Chi|)"]][2] # p del grupo ajustado por batch
    if (min(eventos) > 0) {
      hr <- summary(modelo)$conf.int[1, c("exp(coef)", "lower .95", "upper .95")] # fila 1 = grupo
    } else {
      hr <- c(NA, NA, NA)
    }
    
    resultados <- rbind(resultados, data.frame(
      Especie = especie,
      Corte = corte,
      Comparacion = paste(levels(grupo)[2], "vs", levels(grupo)[1]),
      N = paste(n[2], "vs", n[1]), # pacientes por grupo, en el orden de Comparacion
      Eventos = paste(eventos[2], "vs", eventos[1]),
      HR = hr[[1]],
      IC95_inf = hr[[2]],
      IC95_sup = hr[[3]],
      p_cox = p_cox,
      p_logrank = p_logrank,
      row.names = NULL))
  }
}

# 5. Correccion por comparaciones multiples (Benjamini-Hochberg) ----
# Se corrige por separado en cada punto de corte
resultados$p_cox_ajustado <- ave(resultados$p_cox, resultados$Corte,
                                 FUN = function(p) p.adjust(p, method = "BH"))
resultados$Significativa <- resultados$p_cox_ajustado < alfa

print("Especies analizadas con cada punto de corte:")
print(table(resultados$Corte))
print(paste("Resultados con p ajustado <", alfa, ":", sum(resultados$Significativa)))

# 6. Guardar resultados ----
resultados <- resultados[order(resultados$p_cox),]
write.csv(resultados, file.path(salida_dir, "COX_PFS_todas.csv"), row.names = FALSE)

# Versiones de R y de los paquetes
sessionInfo()
