#!/bin/bash

# 02_humann.sh
# Se ejecuta el perfilado funcional (familias génicas y rutas metabólicas) con HUMAnN 3.9 en un entorno de conda (metaphlan4).
# Las muestras se analizan una a una, a partir de las lecturas limpias y los perfiles taxonomicos generados por MetaPhlAn

# Requisitos: HUMAnN version 3.9
# Antes de ejecutar    -> conda activate metaphlan4
# Uso                  -> bash 02_humann.sh

###############################################################################

# Para que el script se pare si algun comando falla
set -e

# 1. Paths
TFM="$HOME/TFM" # Para simplificr las rutas
TAXPROFILER="$TFM/taxprofiler/results"  TFM/taxprofiler/results/metaphlan/mpa
BASES="$HOME/humann_databases"    revisar!!!
SALIDA="$TFM/humann/results"      revisar!!!

mkdir -p "$SALIDA"

# 2. Bucle para cada muestra (empleando como referencia cada R1 de las lecturas limpias)
for R1 in "$TAXPROFILER"/analysis_ready_fastqs/*.unmapped_1.fastq.gz; do

    # 2.1 Sacamos el nombre de la muestra
    MUESTRA=$(basename "$R1" .unmapped_1.fastq.gz) # Nombre eliminando ruta y sufijo
    R2="$TAXPROFILER/analysis_ready_fastqs/${MUESTRA}.unmapped_2.fastq.gz"
    PERFIL="$TAXPROFILER/metaphlan/mpa/${MUESTRA}_mpa.metaphlan_profile.txt"

    # 2.2 Por si se para el proceso y se relanza, pasar la muestras que ya tienen hecha la tabla
    if [ -f "$SALIDA/${MUESTRA}_pathcoverage.tsv" ]; then
        echo "$MUESTRA ya está hecha"
        continue
    fi

    # En el caso de que se quedaran los temporales
    rm -rf "$SALIDA/${MUESTRA}_humann_temp"*
    
    # 2.3 Humann solo acepta un FASTQ por muestra, por lo que fusionamos R1 y R2
    # Empezamos analisis de una mmuestra
    echo "Se comienza a hacer el perfilado funcional de: $MUESTRA a las $(date '+%H:%M del %d/%m')"
    cat "$R1" "$R2" > "$SALIDA/${MUESTRA}_cat.fastq.gz"

    # 2.4 Ejecución de HUMANN
    humann \
        --input "$SALIDA/${MUESTRA}_cat.fastq.gz" \
        --output "$SALIDA" \
        --output-basename "$MUESTRA" \
        --threads 18 \
        --nucleotide-database "$BASES/chocophlan" \
        --taxonomic-profile "$PERFIL" \
        --o-log "$SALIDA/${MUESTRA}.log" \
        --remove-temp-output
    
    # 2.5 Eliminacion del FASTQ concatenado
    rm -rf "$SALIDA/${MUESTRA}_cat.fastq.gz"

echo "HUMAnN terminado a las $(date '+%H:%M del %d/%m')"
