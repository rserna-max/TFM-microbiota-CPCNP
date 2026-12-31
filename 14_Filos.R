# 14_Filos.R
#
# Descriptiva del perfil taxonomico de las 55 muestras basales:
#    - figura de barras apiladas con la abundancia relativa de los filos en cada paciente
#    - tabla resumen por filo y tabla con las especies bacterianas mas abundantes (anexo)
#
# Antes de usar:     -> conda activate r_TFM
#                    -> haber generado la tabla de especies con 05_Extract_taxones.R
# Uso                -> Rscript 14_Filos.R

##############################################################################

# Libraries ----
library(ggplot2)

# 1. Paths y parametros ----
especies_file <- "~/TFM/diversidad/combined_relab_metaphlan_species.tsv" # tabla taxonomica combinada
salida_dir <- "~/TFM/perfil_taxonomico"

dir.create(salida_dir, showWarnings = FALSE, recursive = TRUE) # crear directorio de salida si no existe

n_filos <- 5 # filos que se muestran en la figura, el resto se agrupa en "Otros"
n_especies <- 20 # especies que se guardan en la tabla del anexo

# 2. Datos ----
especies <- read.delim(especies_file, row.names = 1, check.names = FALSE) # abundancias en %
taxonomia <- rownames(especies)
bacterias <- grepl("k__Bacteria", taxonomia)
print(paste("Muestras:", ncol(especies), "- Especies:", nrow(especies), "- Bacterias:", sum(bacterias)))

# Filo de cada especie
filo <- sub(".*p__([^|]+).*", "\\1", taxonomia)
# La base de MetaPhlAn usa a la vez Firmicutes y Bacillota, que son dos nombres del mismo filo
filo[filo == "Bacillota"] <- "Firmicutes"

# 3. Abundancia por filo ----
filos <- rowsum(especies[bacterias,], filo[bacterias]) # filas = filos, columnas = pacientes

resumen <- data.frame(Filo = rownames(filos),
                      Media = rowMeans(filos),
                      Mediana = apply(filos, 1, median),
                      Minimo = apply(filos, 1, min),
                      Maximo = apply(filos, 1, max),
                      Pacientes = rowSums(filos > 0)) # pacientes en los que se detecta
resumen <- resumen[order(-resumen$Media),]
write.csv(resumen, file.path(salida_dir, "filos_resumen.csv"), row.names = FALSE)
print(resumen, row.names = FALSE, digits = 3)

# 4. Especies bacterianas mas abundantes ----
bact <- especies[bacterias,]
top <- data.frame(Especie = gsub("_", " ", sub(".*s__", "", rownames(bact))),
                  Filo = filo[bacterias],
                  Media = rowMeans(bact),
                  Mediana = apply(bact, 1, median),
                  Maximo = apply(bact, 1, max),
                  Pacientes = rowSums(bact > 0))
top <- head(top[order(-top$Media),], n_especies)
write.csv(top, file.path(salida_dir, "especies_mas_abundantes.csv"), row.names = FALSE)

# 5. Figura ----
principales <- resumen$Filo[1:n_filos]

# "Otros" es lo que falta hasta el total de la muestra: los demas filos bacterianos, arqueas y eucariotas
figura <- rbind(filos[principales,], Otros = colSums(especies) - colSums(filos[principales,]))

# Pacientes ordenados de mayor a menor abundancia del filo principal
orden <- colnames(figura)[order(-unlist(figura[principales[1],]))]

datos <- data.frame(Paciente = factor(rep(colnames(figura), each = nrow(figura)), levels = orden),
                    Filo = factor(rep(rownames(figura), ncol(figura)), levels = rev(rownames(figura))),
                    Abundancia = unlist(figura))

colores <- c("#404969", "#ff7f50", "#8fb8a8", "#f2c14e", "#9b5d73", "grey75")
names(colores) <- c(principales, "Otros")

fig <- ggplot(datos, aes(x = Paciente, y = Abundancia, fill = Filo)) +
  geom_col(width = 0.9) +
  scale_fill_manual(values = colores, breaks = names(colores)) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(x = paste0("Pacientes (n = ", ncol(figura), ")"), y = "Abundancia relativa (%)", fill = NULL) +
  theme_classic(base_size = 14) +
  theme(axis.text = element_text(color = "black"),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank())

ggsave(file.path(salida_dir, "filos_por_paciente.png"), fig, width = 10, height = 5, dpi = 300)

# Versiones de R y de los paquetes
sessionInfo()
