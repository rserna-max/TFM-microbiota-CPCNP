#!/bin/bash

# 04_calidad.sh
# Las cuatro tandas de nf-core/taxprofiler escriben sus resutlados en la misma carpeta de resultados, el informe
# que figura en ella solo corresponde a la ultima tanda, asi que este script se elabora para generar un informe
# global con las 55 muestras

# REquisitos: MultiQC version 1.35, instalado en el entorno conda 'multiqc'
# Antes de ejecutar      -> conda activate multiqc
# Uso                    -> bash 04_calidad.sh

#############################################################################

# Para que el script se detenga si algun comando falla
set -e

# 1. Paths
TFM="$HOME/TFM" # Para simplificar las rutas
SALIDA="$TFM/taxprofiler/qc_global"

cd "$TFM/taxprofiler/results"

# 2. Comprobar que tenemos todos los ficheros de las 55 muestras
echo "Ficheros con las lecturas limpias (debe de haber 110): $(ls analysis_ready_fastqs/*.fastq.gz | wc -l)"
echo "Perfiles de MetaPhlAn (debe de haber 55): $(ls metaphlan/mpa/*_profile.txt | wc -l)"

# 3. MultiQC global, busca en la carpeta los ficheros que reconoce y los junta en un solo informe
# uso --ignore para que ignore la carpeta de mutiqc que como hemos dicho solo contiene el informe de la ultima tanda
# y --force para sobreescribir el informe si ya existe

multiqc . \
    --ignore "multiqc/" \
    --outdir "$SALIDA" \
    --filename multiqc_55_muestras \
    --muestras

echo "Informe guardado en $SALIDA"