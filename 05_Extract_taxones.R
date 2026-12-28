# 05_Extract_taxones.R
# Une los perfiles de metaphlan de las 55 muestras analizadas en una sola tabla
# (taxones en filas y muestras en columnas) con la abundancia relativa en %

# Antes de ejecutar    -> conda activate r_TFM
# Uso                  -> Rscript 05_Extract_taxones.R

###############################################################################

# 1. Funcion  ---- 
# Se construye una función que lee los perfiles y se queda con el nivel taxonomico
# especificado y los junta en una tabla
generar_tsv_taxonomico <- function(base_dir,               # directorio con los perfiles de metaphlan
                                   output_name,            # fichero de salida
                                   nivel_filtrado = "|s__", # nivel taxonomico que se conserva (por defecto especie)
                                   eliminar_nivel = "|t__") { # nivel taxonomico que se quita ("" para no quitar ninguno)
  # Lista con una tabla por muestra
  lista_muestras <- list()

  # Busca todos los ficheros de perfilado taxonomico
  ficheros <- list.files(base_dir, pattern = "_mpa\\.metaphlan_profile\\.txt$", full.names = TRUE)
  
  # Bucle por cada fichero de perfilado taxonomico encontrado
  for (fichero in ficheros) {

    # Extrae el ID de la muestra, cogiendo el texto antes del primer "_"
    sample_id <- strsplit(basename(fichero), "_")[[1]][1]
    
    # Leer fichero taxonmico
    df <- read.delim(fichero, skip = 4, check.names = FALSE) # se eliminan las primeras 4 filas que son comentarios
    colnames(df)[1] <- "Taxon" # Se renombra la primera columna
    
    # Se conserva el nivel especificado y se quita el nivel especificado si lo hay
    df <- df[grepl(nivel_filtrado, df$Taxon, fixed = TRUE),]
    if (eliminar_nivel != "") {
        df <- df[!grepl(eliminar_nivel, df$Taxon, fixed = TRUE),]
    }

    # El ID de las muestras deben de llevar el prefijo "s_" para coincidir con el ID que tienen en el metadata
    df <- df[, c("Taxon", "relative_abundance")] # Nos quedamos con las columnas de interes
    colnames(df)[2] <- paste0("s_", sample_id)
    lista_muestras[[sample_id]] <- df
  }

  # Junta todas las muestras por el nombre del taxon
  tabla <- lista_muestras[[1]] # Emepzamos cogiendo la primera muestra

  # Con un bucle vamos añadiendo el resto de muestras
  for (muestra in lista_muestras[-1]) {
    tabla <- merge(tabla, muestra, by = "Taxon", all = TRUE)
  }
  
  #Sustituimos los valores NA por 0
  tabla[is.na(tabla)] <- 0

  # Guardamos la tabla generada
  write.table(tabla, output_name, sep = "\t", quote = FALSE, row.names = FALSE)

  print(paste("Tabla:", output_name))
  print(paste("Con ", ncol(tabla) - 1, " muestras y ", nrow(tabla), " taxones"))

}

# 2. Paths ----
perfiles_dir <- "~/TFM/taxprofiler/results/metaphlan/mpa"
salida_dir <- "~/TFM/diversidad"

# Crear directorio de salida si no existe
dir.create(salida_dir, showWarnings = FALSE, recursive = TRUE)

# 3. Generar la tabla de especies (hasta s_ y sin t__) empleando la funcion  ----
generar_tsv_taxonomico(
    base_dir = perfiles_dir,
    output_name = file.path(salida_dir, "combined_relab_metaphlan_species.tsv")
)

# 4. Generar la tabla de SGB (filas con t__), para la diversidad de Faith ----
  generar_tsv_taxonomico(
    base_dir = perfiles_dir,
    output_name = file.path(salida_dir, "combined_relab_metaphlan_sgb.tsv"),
    nivel_filtrado = "|t__",
    eliminar_nivel = ""
  )