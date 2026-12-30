# 11_Colitis.R
#
# Analisis exploratorio, especies de la muestra basal con distinta abundancia segun
# si el paciente ha experimentado efectos adversos inmuno-relacionados de colitis
# durante la neoadyuvancia. Se hace un Mann-Whitney por especie para evaluar diferencias
#
# Antes de usar:     -> conda activate r_TFM
# Uso                -> Rscript 11_Colitis.R

##############################################################################

# Libraries ----
library(ggplot2)
library(microbiome)
library(phyloseq)

# 1. Paths y parametros
especies_file <- "~/TFM/diversidad/combined_relab_metaphlan_species.tsv" # tabla taxonomica combinada
metadata_file <- "~/TFM/databases/NADIMII_BBDD_paperrevision_CORREGIDA_Bis_New_V2_recod_5y.txt" # metadata
salida_dir <- "~/TFM/Colitis"

dir.create(salida_dir, showWarnings = FALSE, recursive = TRUE) # crear directorio de salida si no existe
deteccion <- 0.001 # cutoff para la abundancia relativa (0.1%)
prevalencia <- 0.1 # cutoff para la prevalencia (10%)
alfa <- 0.05 # nivel de significacion para el p-value
columna_p <- "p" # criterio de seleccion de las bacterias a representar con boxplots ("p" para p nominal | "p_ajustado" para p ajustado)
colores <- c("No" = "#404969", "Si" = "#ff7f50")

# 2. Datos ----

# Tabla de abundancias
especies <- read.delim(especies_file, row.names = 1, check.names = FALSE)
especies <- especies[grepl("k__Bacteria", rownames(especies)),] / 100 # Se pasa a tanto por 1
rownames(especies) <- sub(".*s__", "", rownames(especies)) # nos quedamos con el nombre de la especie

# Arreglo de formato para el metadaata
metadata <- read.delim(metadata_file, check.names = FALSE, na.strings = c("NA", "", "-"))
metadata$PatientID  <- sprintf("s_%08d", as.integer(metadata$PatientID)) # Dejar ID de muestras con el formato adecuado (8 digitos, y si hay menos se añaden 0 a la izquiera y siempre prefijo "s_")

# Solo cogemos los pacinetes de la rama experimental con muestra secuenciada
metadata <- metadata[metadata$Arm == "Experimental" &
                       metadata$PatientID %in% colnames(especies),]
rownames(metadata) <- metadata$PatientID
especies <- especies[, metadata$PatientID]

# Vamos a realizar el filtrado de especies por los cutoff predefinidos de prevalencia
# y abundancia empleando el paquete phyloseq

# Construimos el objeto phyloseq
ps <- phyloseq(otu_table(as.matrix(especies), taxa_are_rows = TRUE),
               sample_data(metadata))
# filtrado de deteeccion y prevalencia
ps <- core(ps, detection = deteccion, prevalence = prevalencia)
print(paste("Especies tras el filtrado: ", ntaxa(ps)))
print(paste("Esepcies eliminadas con este filtrado: ", (nrow(especies) - ntaxa(ps))))

especies <- as(otu_table(ps), "matrix")

# Quitar pacientes sin dato de colitis
con_dato <- !is.na(metadata$Colitis_in_neo)
metadata <- metadata[con_dato,]
especies <- especies[, con_dato]
colitis <- factor(metadata$Colitis_in_neo, levels = c(0, 1), labels = c("No", "Si"))

# 3. Mann-Whitney por especie ----
tabla <- data.frame()

for (especie in rownames(especies)) {
  abundancia <- as.numeric(especies[especie,])
  con_colitis <- abundancia[colitis == "Si"]
  sin_colitis <- abundancia[colitis == "No"]
  
  test <- wilcox.test(con_colitis, sin_colitis, exact = FALSE)
  # Guardar datos
  tabla <- rbind(tabla, data.frame(
    Especie = especie,
    Detectada_colitis = sum(con_colitis > 0), # Numero de pacieentes con la especie
    Detectada_no_colitis = sum(sin_colitis > 0),
    Mediana_colitis = median(con_colitis),  # mediana de la abundancia relativa
    mediana_no_colitis = median(sin_colitis),
    p = test$p.value
  ))
}

# Ajustar p value por el numero de especies(uso Benjamini-Hochberg)
tabla$p_ajustado <- p.adjust(tabla$p, method = "BH")
tabla <- tabla[order(tabla$p),]

# Guardar resutlados 
write.csv(tabla, file.path(salida_dir, "MannWhitney_colitis.csv"), row.names = FALSE)

# 4. Boxplots de las especies significativas ----
seleccion <- tabla[tabla[[columna_p]] < alfa,]
if (nrow(seleccion) == 0) {
  print(paste("Ninguna especie con ", columna_p, "<", alfa, "por lo que no se genera figura"))
} else {
    # Tabla en formato largo
  datos <- data.frame()
  for(especie in seleccion$Especie) {
    datos <- rbind(datos, data.frame(Especie = especie,
                                     Colitis = colitis,
                                     Abundancia = as.numeric(especies[especie,]) * 100))
  }
  # ordenar paneles de menor a mayor p
  datos$Especie <- factor(datos$Especie, levels = seleccion$Especie)
  # p value de cada comparacion
  textos <- data.frame(Especie = factor(seleccion$Especie, levels = seleccion$Especie),
                       texto = paste("p =", signif(seleccion[[columna_p]], 2)))
  columnas <- min(4, nrow(seleccion))
  filas <- ceiling(nrow(seleccion)/columnas)
  
  fig <- ggplot(datos, aes(x = Colitis, y = Abundancia)) +
    geom_boxplot(aes(fill = Colitis), alpha = 0.8, outlier.shape = NA) +
    geom_point(position = position_jitter(width = 0.15, height = 0, seed = 123),
               alpha =0.6) +
    geom_text(data = textos, aes(label = texto), x = 1.5, y = Inf, vjust = 1.8, size = 4) +
    facet_wrap(~ Especie, ncol = columnas, scales = "free_y",
               labeller = as_labeller(function(x) gsub("_", " ", x))) +
    scale_y_sqrt(limits = c(0, NA), expand = expansion(mult = c(0.05, 0.2))) +
    scale_x_discrete(labels = c("No" = "No", "Si" = "Si")) +
    scale_fill_manual(values = colores) +
    labs(x = "Colitis en neoadyuvancia", y = "Abundancia relativa (%) en escala raiz") +
    theme_classic(base_size = 14) +
    theme(panel.border = element_rect(color = "black", fill = NA),
          strip.background = element_blank(),
          strip.text = element_text(face = "bold.italic", size = 10),
          axis.text = element_text(color = "black"),
          legend.position = "none")
  # Guardar grafico
  ggsave(file.path(salida_dir, "boxplots_colitis.png"), fig,
         width = max(4, 3.2 * columnas), height = 3.2 * filas + 0.6, dpi = 300, limitsize = FALSE)
}

# Versiones de R y de los paquetes
sessionInfo()