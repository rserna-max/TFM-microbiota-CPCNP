#!/bin/bash

# 03_unir_tablas_funcional.sh
# HUMAnN genera tres tablas por muestra (genefamilies, pathabundance y pathcoverage).
# Este script junta todas las de las muestras para cada tipo de tabla y normaliza las 
# abundancias a CPM para poder comparar muestras entre sí.

# Requisitos: HUMAnN version 3.9 con el entorno de conda "metaphlan4"
# Antes de usar              -> conda activate metaphlan4
# Uso                        -> bash 03_unir_tablas_funcional.sh

######################################################################################

# Para que el script se detenga si algun comando falla
set -e

# 1. Paths
TFM="$HOME/TFM" # Para simplificar las rutas
ENTRADA="$TFM/humann/results"
SALIDA="$TFM/humann/tablas_finales"

mkdir -p "$SALIDA"

# 2. Unir las tablas de todas las muestras (--file_name elige los ficheros que contienen ese texto en el nombre)
for TIPO in genefamilies pathabundance pathcoverage; do
    humann_join_tables \
        --input "$ENTRADA" \
        --output "$SALIDA/todas_${TIPO}.tsv" \
        --file_name "$TIPO"
done

# 3. Normaliazr a CPM (copias por millon) de esta manera se normalizan las muestras por su profundidad de secuenciacion
# pathcoverage no se normaliza porque no son datos de abundancia
for TIPO in genefamilies pathabundance; do
    humann_renorm_table \
        --input "$SALIDA/todas_${TIPO}.tsv" \
        --output "$SALIDA/todas_${TIPO}_cpm.tsv" \
        --units cpm \
        --update-snames
done
