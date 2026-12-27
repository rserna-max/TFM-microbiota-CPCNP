#!/bin/bash

# 01_taxprofiler.sh
# Se ejecuta el control de calidad, descontaminacion (eliminación de lectuas hmanas) y perfilado taxonómico
# empleando el workflow nf-core/taxprofiler. Las 55 muestras basales se analizan en 4 tandas por motivos 
# de espacio disponible en el disco de la workstation

# Requisitos: Nextflow 26.10.0 instalado en entorno de conda nf)
# Antes de ejecutar -> conda activate nf
# Uso ->     bash 01_taxprofiler.sh <tanda>
# Ejemplo -> bash 01_taxprofiler.sh A

# Las columnas de la samplesheet que espera son:
# sample,batch,run_accession,instrument_platform,fastq_1,fastq_2,fasta

##############################################

# Para que el script se pare si algun comando falla
set -e

# 1. Paths y tanda
TFM="$HOME/TFM" # para simplificar las rutas
TANDA="$1"
SAMPLESHEET="$TFM/samplesheet_${TANDA}.csv"

if [ -z "$TANDA" ]; then
    echo "Falta poner la tanda. Ejemplo: bash 01_taxprofiler.sh A"
    exit 1
fi

# 2. La samplesheet que va con las 55 muestras va a ser filtrada por la columna 2 (batch) en funcion de la tanda indicada
# tras el filtrado de las muestras, se elimina esa columna para que la cabecera del fichero sea la aceptada por el workflow
awk -F ',' -v tanda="$TANDA" 'NR == 1 || $2 == tanda' "$TFM/samplesheet.csv" | cut -d ',' -f 1,3- > "$SAMPLESHEET"

# Numero de muesrtas (lineas del fcichero filtrado)
N_muestras=$(( $(wc -l < "$SAMPLESHEET") - 1 ))

echo "Tanda $TANDA: $N_muestras muestras"

# 3. Cada tanda se ejecuta en su propio directorio
mkdir -p "$TFM/taxprofiler/$TANDA"
cd "$TFM/taxprofiler/$TANDA"

echo "Empezando a las $(date '+%H:%M del %d/%m')"

# 4. Ejecucion del workflow nf-core/taxprofiler (empleando apptainer como manejador de contenedores)
time nextflow run nf-core/taxprofiler -r 2.0.1 \
    -profile apptainer \
    -c "$TFM/taxprofiler.config" \
    --input "$SAMPLESHEET" \
    --databases "$TFM/databases.csv" \
    --outdir "$TFM/taxprofiler/results" \
    --perform_shortread_qc \
    --perform_shortread_hostremoval \
    --hostremoval_reference "$TFM/db/hg38.fa" \
    --shortread_hostremoval_index "$TFM/db/hg38_bt2" \
    --run_metaphlan \
    --save_analysis_ready_fastqs \
    -with-trace trace.txt

echo "Tanda $TANDA terminada a las $(date '+%H:%M del %d/%m')"

# Después de cada tanda se comprueban los resutlados y se eliminan los resultados
# y se borran los ficheros intermedios para liberar espacio con
# rm -rf ~/TFM/taxprofiler/<tanda>/work