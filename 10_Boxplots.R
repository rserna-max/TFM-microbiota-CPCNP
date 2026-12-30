# 10_Boxplots.R
#
# Boxplots de la abudnacia relativa de ls especies con q (p ajustado) < 0.05 en ANCOM-BC2
# tanto para pCR como para PFS_18m comparando respuesta patologica completa vs no completa
#
# Antes de usar:     -> conda activate r_TFM
# Uso                -> Rscript 10_Boxplots.R

##############################################################################

# Libraries ----

library(ggplot2)


# Paths y parametros
especies_file <- "~/TFM/diversidad/combined_relab_metaphlan_species.tsv" # tabla taxonomica combinada
metadata_file <- "~/TFM/databases/NADIMII_BBDD_paperrevision_CORREGIDA_Bis_New_V2_recod_5y.txt" # metadata
ancom_dir <- "~/TFM/abundancia_diferencial_taxonomico"
salida_dir <- "~/TFM/abundancia_diferencial_taxonomico/boxplots"

dir.create(salida_dir, showWarnings = FALSE, recursive = TRUE) # crear directorio de salida si no existe
variables <- c("pCR_analysis", "PFS_18m")
alfa <- 0.05 # cutoff para el p nominal del ancom-bc2
colores <- c("Completa" = "#404969", "No completa" = "#ff7f50")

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
                       metadata$PatientID %in% colnames(especies) &
                       !is.na(metadata$pCR_analysis),]
rownames(metadata) <- metadata$PatientID
especies <- especies[, metadata$PatientID]

# Grupos para comparar
respuesta <- factor(metadata$pCR_analysis, levels = c("Complete", "Non_complete"),
                    labels = c("Completa", "No completa"))

# Selección de especies con q < 0.05 de ancombc2 an alguna de las comparaciones
seleccion <- c()
for (v in variables) {
  ancom <- read.csv(file.path(ancom_dir, paste0("ANCOMBC2_", v, ".csv")))
  seleccion <- c(seleccion, ancom$Especie[which(ancom$p_adjustado < alfa)])
}
seleccion <- unique(seleccion) # por si una especie sale en las dos comparaciones
if (length(seleccion) == 0) stop("Ninguna especie con p < ", alfa)
print(paste("Especies seleccionadas:", length(seleccion)))

# 3. Boxplots ----

for (especie in seleccion) {
  datos <- data.frame(Respuesta = respuesta,
                      Abundancia = as.numeric(especies[especie,]))
  
  # Test de Mann-Whitney
  p <- wilcox.test(Abundancia ~ Respuesta, data = datos, exact = FALSE)$p.value
  texto_p <- ifelse(p < 0.001, "p < 0.001", paste("p =", signif(p, 2)))
  
  fig <- ggplot(datos, aes(x = Respuesta, y = Abundancia, fill = Respuesta)) +
    geom_boxplot(alpha = 0.8, outlier.shape = NA) +
    geom_point(position = position_jitter(width = 0.15, height = 0, seed = 123),
               alpha = 0.6) +
    annotate("text", x = 1.5, y = Inf, vjust = 1.8, size = 5, label = paste("Mann-Whitney,", texto_p)) +
    scale_y_sqrt(limits = c(0, NA), expand = expansion(mult = c(0.05, 0.15))) +
    scale_fill_manual(values = colores) +
    labs(title = gsub("_", " ", especie), x = "Respuesta patologica", y = "Abundancia relativa (%) en escala raiz") +
    theme_classic(base_size = 14) +
    theme(panel.border = element_rect(color = "black", fill = NA),
          plot.title = element_text(face = "bold.italic", hjust = 0.5),
          axis.text = element_text(color = "black"),
          legend.position = "none")
  
  # Guardar grafico
  ggsave(file.path(salida_dir, paste0("boxplot_", especie, ".png")), fig, width = 5, height = 5, dpi = 300)
}

# Versiones de R y de los paquetes
sessionInfo()
