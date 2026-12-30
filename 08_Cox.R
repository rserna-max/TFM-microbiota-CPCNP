# 08_COX.R
#
# Analisis de supervivencia (PFS) de las especies con q (p value ajustado) < 0.05 en ANCOM-BC2
# (tnato significativas para pCR como para PFS). Para cada espcies se estratifica a
# los pacientes por deteccion y/o por la mediana de la abundancia de la bacteria
# y se ajusta un modelo COX ajustado por batch
#
# Antes de usar:     -> conda activate r_TFM
# Uso                -> Rscript 08_COX.R

##############################################################################

# Libraries ----

library(survival)

# 1. Paths y parametros ----
especies_file <- "~/TFM/diversidad/combined_relab_metaphlan_species.tsv" # tabla taxonomica combinada
metadata_file <- "~/TFM/databases/NADIMII_BBDD_paperrevision_CORREGIDA_Bis_New_V2_recod_5y.txt" # metadata

ancom_dir <- "~/TFM/abundancia_diferencial_taxonomico" # resultados del script 07
salida_dir <- "~/TFM/supervivencia"

# crear directorio de salida si no existe
dir.create(salida_dir, showWarnings = FALSE, recursive = TRUE)

# Variables a emplear
col_tiempo <- "PFS_month" 
col_evento <- "PFS_status"

variables <- c("pCR_analysis", "PFS_18m")
alfa <- 0.05 # cutoff para el p nominal del ancom-bc2
min_grupo <- 5 # numero de pacientes minimo por grupo para poder usar un cutoff

# 2. Datos ----

# Tabla de abundancias
especies <- read.delim(especies_file, row.names = 1, check.names = FALSE)
especies <- especies[grepl("k__Bacteria", rownames(especies)),]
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

# Selección de especies con q < 0.05 de ancombc2 an alguna de las comparaciones
seleccion <- data.frame()
for (v in variables) {
  ancom <- read.csv(file.path(ancom_dir, paste0("ANCOMBC2_", v, ".csv")))
  ancom <- ancom[which(ancom$p_adjustado < alfa),]
  if (nrow(ancom) > 0) seleccion <- rbind(seleccion, data.frame(Especie = ancom$Especie,
                                                                Variable = v))
}

if (nrow(seleccion) == 0) stop("Ninguna especie con p < ", alfa)
# Si una especie sale en las dos comparaciones se deja en una sola fila
seleccion <- aggregate(Variable ~ Especie, seleccion, paste, collapse = " + ")
print(paste("Especies seleccionadas:", nrow(seleccion)))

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

for (i in 1:nrow(seleccion)) {
  especie <- seleccion$Especie[i]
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
    if (min(eventos) > 0) {
      modelo <- coxph(Surv(tiempo, evento) ~ grupo + Batch_pre, data = datos)
      modelo_batch <- coxph(Surv(tiempo, evento) ~ Batch_pre, data = datos)
      cox <- summary(modelo)
      hr <- cox$conf.int[1, c("exp(coef)", "lower .95", "upper .95")] # fila 1 = grupo
      p_cox <- anova(modelo_batch, modelo)[["Pr(>|Chi|)"]][2] # p del grupo ajustado por batch
    } else {
      hr <- c(NA, NA, NA)
      p_cox <- NA
    }
    
    resultados <- rbind(resultados, data.frame(
      Especie = especie,
      Seleccionada_por = seleccion$Variable[i],
      Corte = corte,
      Comparacion = paste(levels(grupo)[2], "vs", levels(grupo)[1]),
      HR = hr[[1]],
      IC95_inf = hr[[2]],
      IC95_sup = hr[[3]],
      p_cox = p_cox,
      p_logrank = p_logrank,
      row.names = NULL))
  }
}

# 5. Guardar resultados
if (nrow(resultados) > 0) resultados <- resultados[order(resultados$p_logrank),]
write.csv(resultados, file.path(salida_dir, "COX_PFS.csv"), row.names = FALSE)

# Versiones de R y de los paquetes
sessionInfo()
