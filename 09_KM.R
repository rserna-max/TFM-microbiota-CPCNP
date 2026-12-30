# 09_KM.R
#
# Funcion para representar la curva de Kaplan-Meier de una especie que se especifique
# tanto para PFS como para OS (a especificar), con HR labeled en el grafico ajustado por Batch
#    Supervivencia -> "PFS" u "OS"
#    especie       -> nombre de la especie (como en la tabla de 08_Cox.R) Ej: "Akkermansia_muciniphila"
#    corte         -> "det" (deteccion) "med" (mediana) o "ter" (terciles)
# Antes de usar:     -> conda activate r_TFM
# Uso                -> Rscript 09_KM.R <supervivencia> <especie> <corte> Ej: Rscript 09_KM.R PFS Akkermansia_muciniphila det

##############################################################################################################################

# Libraries ----

library(survival)
library(survminer)
library(ggplot2)
library(ggpubr)

# Paths y parametros
especies_file <- "~/TFM/diversidad/combined_relab_metaphlan_species.tsv" # tabla taxonomica combinada
metadata_file <- "~/TFM/databases/NADIMII_BBDD_paperrevision_CORREGIDA_Bis_New_V2_recod_5y.txt" # metadata
salida_dir <- "~/TFM/supervivencia/figuras"

dir.create(salida_dir, showWarnings = FALSE, recursive = TRUE) # crear directorio de salida si no existe

# Columnas de metadata que hacen falta 
columnas <- list(PFS = c(tiempo = "PFS_month", evento = "PFS_status"),
                 OS  = c(tiempo = "OS_month",  evento = "OS_status"))

titulos_y <- c(PFS = "Supervivencia libre de progresion", OS = "Supervivencia global")

meses_max <- 60 # segumiento de los pacientes de esta cohorte (final del eje x)
colores <- c("#404969", "#ff7f50") # Si hay dos grupos
colores_ter <- c("#404969", "#8fb8a8", "#ff7f50") # terciles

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

# 3. Puntos de corte ----

# Divide a los pacientes en grupos. El primer nivel es la referencia del HR
cortar <- function(abundancia, corte) {
  if (corte == "det") {
    grupo <- factor(ifelse(abundancia > 0, "Detectada", "No detectada"),
                    levels = c("No detectada", "Detectada"))
  } else if (corte == "med") {
    grupo <- factor(ifelse(abundancia > median(abundancia), "Alta", "Baja"),
                    levels = c("Baja", "Alta"))
  } else if (corte == "ter") {
    q <- quantile(abundancia, c(1/3, 2/3))
    grupo <- factor(ifelse(abundancia > q[2], "Alta", ifelse(abundancia > q[1], "Media", "Baja")),
                    levels = c("Baja", "Media", "Alta"))
  } else {
    stop("El corte tiene que ser det, med o ter")
  }
  # Si hay especies en las que algun tercile cae en 0 o con pocos pacientes
  if (min(table(grupo)) == 0) stop("Con el corte ", corte, " algun grupo se queda sin pacientes")
  if (min(table(grupo)) < 5) warning("Hay algun grupo con menos de 5 pacientes")
  grupo
}

# Formato de los p values (por si hay valores muy bajos)
formato_p <- function(p) ifelse(p < 0.001, "p < 0.001", paste("p =", signif(p, 2)))

# 4. Funcion para la generacion de la KM curve ----
crear_KM <- function(supervivencia, especie, corte) {
  # comprobar las opciones de entrada de la funcion
  if (!supervivencia %in% names(columnas)) stop("La supervivencia tiene que ser PFS u OS")
  if (!especie %in% rownames(especies)) stop("Revisar el nombre de la especie o de las especies presentes en la tabla")
  cols <- columnas[[supervivencia]]
  datos <- data.frame(tiempo = metadata[[cols["tiempo"]]],
                      evento = metadata[[cols["evento"]]],
                      grupo = cortar(as.numeric(especies[especie,]), corte), Batch_pre = factor(metadata$Batch_pre))
  datos <- na.omit(datos)
  grupos <- levels(datos$grupo)
  
  # Kaplan-Meier
  fit <- survfit(Surv(tiempo, evento) ~ grupo, data = datos)
  p_logrank <- survdiff(Surv(tiempo, evento) ~ grupo, data = datos)$pvalue
  
  modelo <- coxph(Surv(tiempo, evento) ~ grupo + Batch_pre, data = datos)
  modelo_batch <- coxph(Surv(tiempo, evento) ~ Batch_pre, data = datos)
  p_cox <- anova(modelo_batch, modelo)[["Pr(>|Chi|)"]][2] # p del grupo ajustado por batch
  hr <- summary(modelo)$conf.int
  hr <- hr[grepl("^grupo", rownames(hr)), , drop = FALSE] # se quita la fila del batch
  
  # Si en algun grupo no hay eventos el HR sale artificialmente muy alto o casi 0
  if (any(hr[, "exp(coef)"] > 999 | hr[, "exp(coef)"] < 0.001)) {
    texto_hr <- "HR no estimable"
  } else {
    hr[] <- sprintf("%.2f", hr)
    texto_hr <- paste0("HR ", hr[, "exp(coef)"], " (IC 95%, ",
                       hr[, "lower .95"], "–", hr[, "upper .95"], ")")
    # Como con terciles hay dos HR hay que tenerlo en cuenta
    if (corte == "ter") texto_hr <- paste0(grupos[-1], " vs ", grupos[1], ": ", texto_hr)
    texto_hr <- paste(c(texto_hr, paste("Cox", formato_p(p_cox))), collapse = "\n")
  }
  
  # Curva
  
  KM <- ggsurvplot(
    fit,
    data = datos,
    title = gsub("_", " ", especie),
    legend.labs = grupos,
    palette = if (corte == "ter") colores_ter else colores,
    size = 1.5,
    conf.int = FALSE,
    xlab = "Tiempo (meses)",
    ylab = titulos_y[[supervivencia]],
    xlim = c(0, meses_max),
    break.time.by = 12,
    font.main = c(22, "bold.italic", "black"),
    risk.table = TRUE,
    risk.table.col = "black",
    risk.table.fontsize = 6,
    risk.table.title = "Pacientes en riesgo",
    risk.table.y.text = TRUE,
    risk.table.y.text.col = TRUE,
    tables.theme = theme_void() +
      theme(plot.title = element_text(size = 18, face = "plain", hjust = 0),
            axis.text.y = element_text(color = "black", size = 14, hjust = 1),
            axis.text.x = element_blank(),
            axis.title.x = element_blank(),
            axis.title.y = element_blank(),
            plot.margin = margin(5, 5, 5, 5))
  )
  
  # Leyenda, ejes y texto
  KM$plot <- KM$plot +
    annotate("text", x = meses_max * 0.35, y = 0.03, hjust = 0, vjust = 0, size = 5.5, fontface = "italic",
             label = paste0("Log-Rank ", formato_p(p_logrank), "\n", texto_hr)) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, 1)) +
    theme(legend.position = "inside",
          legend.position.inside = c(0.15, 0.13),
          legend.background = element_rect(fill = "transparent", color = NA),
          legend.key = element_blank(),
          legend.title = element_blank(),
          legend.text = element_text(color = "black", size = 16),
          axis.title = element_text(size = 20, face = "plain"),
          axis.text = element_text(size = 18, face = "plain"))
  
  # Se unen la curva y la tabla de pacientes en riesgo para poder usar ggsave)
  # align = "v" hace que los numeros queden debajo de sus meses
  alto_tabla <- if (corte == "ter") 0.24 else 0.2
  fig <- ggarrange(KM$plot, KM$table, ncol = 1, heights = c(1 - alto_tabla, alto_tabla), align = "v")
  ggsave(file.path(salida_dir, paste0("KM_", supervivencia, "_", especie, "_", corte, ".png")),
         fig, width = 8, height = 7, dpi = 300, bg = "white")
  
}

# 5. Hacer la KM con los datos indicados en la terminal
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 3) crear_KM(args[1], args[2], args[3])
