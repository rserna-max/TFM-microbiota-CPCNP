# 07_ANCOMBC2.R
#
# Analisis de abundancia diferencial de especies con ANCOM-BC2, ajustado por el batch de secuenciacion
# Se adapta a partir del tutorial del paquete correspondiente:
# https://github.com/FrederickHuangLin/ANCOMBC/blob/devel/vignettes/ANCOMBC2.Rmd

# Antes de usar:     -> conda activate ancombc_TFM
# Uso:               -> Rscript 07_ANCOMBC2.R

###################################################################################

# Libraries ----
library(ANCOMBC)
library(ggplot2)
library(phyloseq)
library(microbiome)
library(ggrepel)

# 1. Paths y parametros ----
especies_file <- "~/TFM/diversidad/combined_relab_metaphlan_species.tsv" # tabla taxonomica combinada
metadata_file <- "~/TFM/databases/NADIMII_BBDD_paperrevision_CORREGIDA_Bis_New_V2_recod_5y.txt" # metadata
salida_dir <- "~/TFM/abundancia_diferencial_taxonomico"

dir.create(salida_dir, showWarnings = FALSE, recursive = TRUE) # crear directorio de salida si no existe

deteccion <- 0.001 # cutoff para la abundancia relativa (0.1%)
prevalencia <- 0.1 # cutoff para la prevalencia (10%)
alfa <- 0.05 # nivel de significacion para el p-value

variables <- c("pCR_analysis", "PFS_18m") # Variables respuesta a analizar
# se han descartado OS_24m y Colitis porque generan grupos mas desbalanceados

# 2. Datos ----

# Tabla de abundancias
especies <- read.delim(especies_file, row.names = 1, check.names = FALSE)
especies <- especies[grepl("k__Bacteria", rownames(especies)),] /100 # Se pasa a tanto por 1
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

# 3. ANCOM-BC2 ----

# Hacemos un bucle para pasar por cada variable
for (v in variables) {
  # primero se filtran las muestras con dato
  meta_v <- metadata[!is.na(metadata[[v]]) & !is.na(metadata$Batch_pre) ,
                     c("Batch_pre", v)]
  # Factorizar variable de interes y de ajuste
  meta_v$Batch_pre <- factor(meta_v$Batch_pre)
  meta_v[[v]] <- factor(meta_v[[v]])
  # En este caso como no se indica se coge la categoria de interes en orden
  # afabetico que coincide que en ambas avriables es la categoria de buen
  # pronostico: pCR (Complete vs Non-complete) PFS (Large PFS vs Poor PFS)
  
  # fijamos semilla de aleatoriedad
  set.seed(123)
  # analisis de abundancia diferencial con ancom-bc2
  resultado <- ancombc2(
    data = as.matrix(especies[, rownames(meta_v)]),
    meta_data = meta_v,
    fix_formula = paste("Batch_pre +", v), # variable de interes ajustada por batch
    group = v,
    p_adj_method = "holm", # correccion por el numero de especies
    pseudo_sens = FALSE, # esta prueba esta pensada para conteos
    prv_cut = 0,
    lib_cut = 0, # se dejan estas dos opciones en 0 porque ya esta todo filtrado
    struc_zero = FALSE, # no se buscan especies aisentes en todo un grupo
    alpha = alfa,
    n_cl = 18 # numero de hilo (dispongo de 20, dejo 2 para el SO)
  )
  
  # Vamos a elaborar una tabla resumen de los resultados
  sufijo <- paste0(v, levels(meta_v[[v]])[2])
  res <- resultado$res
  tabla <- data.frame(
    Especie = res$taxon,
    LFC = res[[paste0("lfc_", sufijo)]], # log fold change con respecto a la referencia
    SE = res[[paste0("se_", sufijo)]], # error estandar
    p = res[[paste0("p_", sufijo)]], # p value nominal
    p_adjustado = res[[paste0("q_", sufijo)]], # p avlue ajustado
    Significativa = res[[paste0("diff_", sufijo)]]
  )
  tabla <- tabla[order(tabla$p),]
  
  # Guardar resultados
  write.csv(tabla, file.path(salida_dir, paste0("ANCOMBC2_", v, ".csv")), row.names = FALSE)
  
  # 4. Volcano plot ----
  # Arreglar etiquetas de los grupos
  grupos <- gsub("_", " ", levels(meta_v[[v]]))
  
  # Figura
  fig <- ggplot(tabla, aes(x = LFC, y = -log10(p), color = Significativa)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
    geom_point(size = 2.5, alpha = 0.8) +
        geom_text_repel(data = tabla[tabla$Significativa, ], aes(label = gsub("_", " ", Especie)),
                    size = 3, fontface = "italic", show.legend = FALSE,
                    box.padding = 0.5, max.overlaps = Inf, seed = 123) +
    scale_color_manual(values = c("FALSE" = "#404969", "TRUE" = "#ff7f50"),
                       labels = c("FALSE" = "No", "TRUE" = "Si")) +
    scale_x_continuous(expand = expansion(mult = 0.15)) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
    labs(title = paste(grupos[2], "vs", grupos[1]), x = "Log fold change (ln)", y = "-log10(p nominal)",
         color = paste("p ajustado <", alfa)) +
    theme_classic(base_size = 14) +
    theme(panel.border = element_rect(color = "black", fill = NA),
          plot.title = element_text(face = "bold", hjust = 0.5))
  # Guardar grafico
  ggsave(file.path(salida_dir, paste0("ANCOMBC2_", v, ".png")), fig, width = 8, height = 6, dpi = 300)
}

# Versiones de R y de los paquetes
sessionInfo()
