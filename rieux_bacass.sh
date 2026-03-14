#!/bin/bash
# ==============================================================================
# Rieux BACASS Pipeline
# Autor: Thiago Parente
# Descricao: Wrapper automatizado para nf-core/bacass com QC avancado,
#            extracao de parametros, execucao nativa do NanoPlot (Elite) 
#            e mapeamento final via SLURM Job Arrays paralelos.
# Atualizacao: 2026_03_12
# ==============================================================================

# --- Cores para o Terminal ---
GREEN='\033[0;32m'
BLUE='\033[0;34m'
RED='\033[0;31m'
NC='\033[0m'

# --- Funcao de Ajuda (Help) ---
show_help() {
    echo -e "${BLUE}Uso:${NC} rieux_bacass --input <DIRETORIO> [opcoes]"
    echo ""
    echo -e "${RED}AVISO: EXECUCAO CONTINUA${NC}"
    echo -e "Como este pipeline gerencia o Nextflow no no de login, ele ${RED}DEVE${NC} ser executado"
    echo -e "dentro de uma sessao de terminal virtual (ex: ${GREEN}screen${NC} ou ${GREEN}tmux${NC})."
    echo -e "Se voce iniciar o script no terminal normal e a conexao cair, o pipeline sera abortado!"
    echo ""
    echo -e "${GREEN}Parametros Obrigatorios:${NC}"
    echo "  -i, --input      Caminho absoluto para a pasta com os FASTQs (raiz ou subpastas)."
    echo ""
    echo -e "${GREEN}Parametros Opcionais (com valores padrao):${NC}"
    echo "  -o, --outdir     Pasta de saida (Padrao: resultados_bacass_DATA_HORA dentro do input)."
    echo "  -q, --minqual    Q-Score minimo para a montagem (Padrao: 15)."
    echo "  -l, --minlen     Tamanho minimo da read (bp) para a montagem (Padrao: 500)."
    echo "  -m, --model      Modelo basecalling Nanopore (Padrao: r1041_e82_400bps_sup_v4.3.0)."
    echo "  -h, --help       Mostra esta tela de ajuda."
    echo ""
    echo -e "${BLUE}Nota sobre Recursos:${NC} O script usa o no FAT para processamento paralelo pesado."
}

# --- Inicializacao de Variaveis ---
INPUT_DIR=""
OUTPUT_DIR=""
MIN_QUAL="15"
MIN_LEN="500"
NANOPORE_MODEL="r1041_e82_400bps_sup_v4.3.0"

# --- Parsing de Argumentos ---
if [[ "$#" -eq 0 ]]; then
    show_help
    exit 1
fi

while [[ "$#" -gt 0 ]]; do
    case $1 in
        -i|--input) INPUT_DIR="$2"; shift ;;
        -o|--outdir) OUTPUT_DIR="$2"; shift ;;
        -q|--minqual) MIN_QUAL="$2"; shift ;;
        -l|--minlen) MIN_LEN="$2"; shift ;;
        -m|--model) NANOPORE_MODEL="$2"; shift ;;
        -h|--help) show_help; exit 0 ;;
        *) echo -e "${RED}Erro: Parametro desconhecido: $1${NC}"; show_help; exit 1 ;;
    esac
    shift
done

# --- Validacoes e Caminhos Absolutos ---
if [[ -z "$INPUT_DIR" || ! -d "$INPUT_DIR" ]]; then
    echo -e "${RED}Erro: O diretorio de input fornecido e invalido ou nao existe.${NC}"
    exit 1
fi

# CORRECAO: Forca a conversao para o caminho absoluto verdadeiro
INPUT_DIR=$(readlink -f "$INPUT_DIR")

RUN_ID=$(date +"%Y%m%d_%H%M%S")

if [[ -z "$OUTPUT_DIR" ]]; then
    OUTPUT_DIR="${INPUT_DIR}/resultados_bacass_${RUN_ID}"
else
    # Se o usuario forneceu um outdir, garante que tambem seja absoluto
    OUTPUT_DIR=$(readlink -f "$OUTPUT_DIR")
fi

MAX_CPUS=120
MAX_MEM='240GB'
SCRATCH_DIR="/scratch/$USER/bacass_run_$RUN_ID"

echo -e "${BLUE}==============================================================================${NC}"
echo -e "${GREEN} INICIANDO RIEUX BACASS PIPELINE${NC}"
echo -e "${BLUE}==============================================================================${NC}"
echo " Input:      $INPUT_DIR"
echo " Output:     $OUTPUT_DIR"
echo " Min Qual:   $MIN_QUAL"
echo " Min Len:    $MIN_LEN"
echo " Modelo:     $NANOPORE_MODEL"
echo -e "${BLUE}==============================================================================${NC}"

mkdir -p "$SCRATCH_DIR/merged_fastqs"

# ==============================================================================
# ESTAGIO 1: SAMPLESHEET E NEXTFLOW
# ==============================================================================
echo "-> Criando samplesheet..."
SAMPLESHEET="$SCRATCH_DIR/samplesheet.csv"
echo "ID,R1,R2,LongFastQ,Fast5,GenomeSize" > "$SAMPLESHEET"

if ls "$INPUT_DIR"/*.fastq.gz >/dev/null 2>&1; then
    SAMPLE_ID=$(basename "$INPUT_DIR")
    MERGED_FILE="$SCRATCH_DIR/merged_fastqs/${SAMPLE_ID}_merged.fastq.gz"
    cat "$INPUT_DIR"/*.fastq.gz > "$MERGED_FILE"
    echo "${SAMPLE_ID},,,${MERGED_FILE},," >> "$SAMPLESHEET"
else
    for BARCODE_PATH in "$INPUT_DIR"/*/; do
        [ -e "$BARCODE_PATH" ] || continue
        SAMPLE_ID=$(basename "$BARCODE_PATH")
        [[ "$SAMPLE_ID" == resultados_bacass* ]] && continue
        if ls "$BARCODE_PATH"/*.fastq.gz >/dev/null 2>&1; then
            MERGED_FILE="$SCRATCH_DIR/merged_fastqs/${SAMPLE_ID}_merged.fastq.gz"
            cat "$BARCODE_PATH"/*.fastq.gz > "$MERGED_FILE"
            echo "${SAMPLE_ID},,,${MERGED_FILE},," >> "$SAMPLESHEET"
        fi
    done
fi

echo "-> Iniciando nf-core/bacass no no FAT..."
module load nextflow
export NXF_SINGULARITY_CACHEDIR="/opt/share/nf-core-pipelines/nf-core-bacass/2_5_0/singularity-images"
export NXF_WORK="$SCRATCH_DIR/work"

echo "process { queue = 'fat' }" > "$SCRATCH_DIR/custom_fat.config"

nextflow run /opt/share/nf-core-pipelines/nf-core-bacass/2_5_0 \
    -profile singularity \
    -c "$SCRATCH_DIR/custom_fat.config" \
    --input "$SAMPLESHEET" \
    --assembler 'dragonflye' \
    --assembly_type 'long' \
    --dragonflye_args "--model ${NANOPORE_MODEL} --medaka 1 --minqual ${MIN_QUAL} --minreadlen ${MIN_LEN} --keep" \
    --polish_method 'medaka' \
    --annotation_tool 'prokka' \
    --skip_busco true \
    --skip_kraken2 true \
    --skip_kmerfinder true \
    --skip_fastqc true \
    --skip_fastp true \
    --skip_pycoqc true \
    --max_cpus "$MAX_CPUS" \
    --max_memory "$MAX_MEM" \
    --outdir "$SCRATCH_DIR/output"

if [ -d "$SCRATCH_DIR/output" ]; then
    echo "-> Sincronizando resultados brutos..."
    mkdir -p "$OUTPUT_DIR"
    cp -ru "$SCRATCH_DIR/output/." "$OUTPUT_DIR/"
fi

# ==============================================================================
# ESTAGIO 2: ORGANIZACAO BASICA DE DIRETORIOS
# ==============================================================================
echo -e "${BLUE}==============================================================================${NC}"
echo -e "${GREEN} ORGANIZANDO DIRETORIOS E PREPARANDO ARRAYS${NC}"
echo -e "${BLUE}==============================================================================${NC}"

PROKKA_DIR="$OUTPUT_DIR/Prokka"
MEDAKA_DIR="$OUTPUT_DIR/Medaka"
OUTPUT_ROOT="$OUTPUT_DIR/resultados_por_barcode"
INFO_DIR="$OUTPUT_ROOT/INFO"
USED_NANOPLOT_DIR="$OUTPUT_DIR/QC_longreads/NanoPlot_used_reads"

mkdir -p "$INFO_DIR"
mkdir -p "$USED_NANOPLOT_DIR"

[ -f "$OUTPUT_DIR/multiqc/multiqc_report.html" ] && cp "$OUTPUT_DIR/multiqc/multiqc_report.html" "$INFO_DIR/"
[ -f "$OUTPUT_DIR/QUAST/report/transposed_report.tsv" ] && cp "$OUTPUT_DIR/QUAST/report/transposed_report.tsv" "$INFO_DIR/"

NANOPLOT_IMG=$(ls /opt/share/nf-core-pipelines/singularity_dir/*nanoplot*.img 2>/dev/null | head -n 1)

BARCODE_LIST="$INFO_DIR/lista_barcodes_array.txt"
> "$BARCODE_LIST"

for dir in "$PROKKA_DIR"/barcode*/; do
    [ -e "$dir" ] || continue
    barcode=$(basename "$dir")
    DEST_DIR="$OUTPUT_ROOT/$barcode"
    mkdir -p "$DEST_DIR"

    for ext in gbk tsv faa gff; do
        [ -f "$dir${barcode}.${ext}" ] && cp "$dir${barcode}.${ext}" "$DEST_DIR/"
    done
    [ -f "$MEDAKA_DIR/${barcode}_polished_genome.fa" ] && cp "$MEDAKA_DIR/${barcode}_polished_genome.fa" "$DEST_DIR/"
    
    echo "$DEST_DIR" >> "$BARCODE_LIST"
done

NUM_SAMPLES=$(wc -l < "$BARCODE_LIST" | awk '{print $1}')
if [ "$NUM_SAMPLES" -eq 0 ]; then
    echo "Nenhuma amostra encontrada. Abortando."
    exit 0
fi

mkdir -p "$OUTPUT_DIR/logs_slurm"

# ==============================================================================
# ESTAGIO 3: JOB ARRAYS (NANOPLOT + MAP + SUMMARY INDIVIDUAL)
# ==============================================================================
echo -e "${BLUE}==============================================================================${NC}"
echo -e "${GREEN} SUBMETENDO JOB ARRAYS (NANOPLOT, MAP E SUMARIOS)${NC}"
echo -e "${BLUE}==============================================================================${NC}"

ARRAY_SCRIPT="$OUTPUT_DIR/automap_array.sbatch"
cat << 'EOF' > "$ARRAY_SCRIPT"
#!/bin/bash
#SBATCH --job-name=Rx_MapPlot
#SBATCH --partition=fat
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=logs_slurm/array_%A_%a.log
#SBATCH --error=logs_slurm/array_%A_%a.err

OUTPUT_DIR=$1
BARCODE_LIST=$2
INFO_DIR=$3
NANOPORE_MODEL=$4
SCRATCH_DIR_MASTER=$5
TAB=$'\t'

NANOPLOT_IMG=$(ls /opt/share/nf-core-pipelines/singularity_dir/*nanoplot*.img 2>/dev/null | head -n 1)

BARCODE_PATH=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$BARCODE_LIST")
BARCODE=$(basename "$BARCODE_PATH")
REF_GENOME="${BARCODE_PATH}/${BARCODE}_polished_genome.fa"
LOG_FILE=$(ls ${OUTPUT_DIR}/Dragonflye/${BARCODE}*dragonflye.log ${OUTPUT_DIR}/Dragonflye/${BARCODE}/dragonflye.log 2>/dev/null | head -n 1)

if [[ ! -f "${REF_GENOME}" || -z "${LOG_FILE}" ]]; then exit 1; fi

DRAGONFLYE_WORK_DIR=$(grep "Changing into folder" "${LOG_FILE}" | awk '{print $5}')
ELITE_FASTQ="${DRAGONFLYE_WORK_DIR}/READS.fq.gz"

if [[ -z "$DRAGONFLYE_WORK_DIR" || ! -f "$ELITE_FASTQ" ]]; then exit 1; fi

# ======================================================
# RESGATE DOS FASTQS E NANOPLOT
# ======================================================
cp "$ELITE_FASTQ" "${BARCODE_PATH}/${BARCODE}_reads_assembled.fq.gz"
if [[ -f "$SCRATCH_DIR_MASTER/merged_fastqs/${BARCODE}_merged.fastq.gz" ]]; then
    cp "$SCRATCH_DIR_MASTER/merged_fastqs/${BARCODE}_merged.fastq.gz" "${BARCODE_PATH}/${BARCODE}_original_merged.fastq.gz"
fi

USED_NANOPLOT_DIR="${OUTPUT_DIR}/QC_longreads/NanoPlot_used_reads/${BARCODE}"
mkdir -p "$USED_NANOPLOT_DIR"

if [[ -n "$NANOPLOT_IMG" ]]; then
    singularity exec -B /opt/share/extra_storage "$NANOPLOT_IMG" NanoPlot -t 12 --fastq "${BARCODE_PATH}/${BARCODE}_reads_assembled.fq.gz" --outdir "$USED_NANOPLOT_DIR"
fi

# Busca robusta do NanoPlot Bruto (preparada para 1 ou multiplas amostras)
RAW_STATS=$(find "${OUTPUT_DIR}/QC_longreads/NanoPlot" -type f \( -name "${BARCODE}.txt" -o -name "*${BARCODE}*NanoStats.txt" \) 2>/dev/null | head -n 1)
[[ -z "$RAW_STATS" ]] && RAW_STATS=$(find "${OUTPUT_DIR}/QC_longreads/NanoPlot" -type f -path "*/${BARCODE}*/*" -name "NanoStats.txt" 2>/dev/null | head -n 1)
[[ -z "$RAW_STATS" ]] && RAW_STATS=$(find "${OUTPUT_DIR}/QC_longreads/NanoPlot" -type f -name "NanoStats.txt" 2>/dev/null | head -n 1)

RAW_HTML=$(find "${OUTPUT_DIR}/QC_longreads/NanoPlot" -type f -name "*${BARCODE}*report.html" 2>/dev/null | head -n 1)
[[ -z "$RAW_HTML" ]] && RAW_HTML=$(find "${OUTPUT_DIR}/QC_longreads/NanoPlot" -type f -path "*/${BARCODE}*/*" -name "NanoPlot-report.html" 2>/dev/null | head -n 1)
[[ -z "$RAW_HTML" ]] && RAW_HTML=$(find "${OUTPUT_DIR}/QC_longreads/NanoPlot" -type f -name "NanoPlot-report.html" 2>/dev/null | head -n 1)

RAW_READS="NA"; RAW_MED_LEN="NA"; RAW_MED_QUAL="NA"
if [[ -n "$RAW_STATS" && -f "$RAW_STATS" ]]; then
    RAW_READS=$(grep "Number of reads:" "$RAW_STATS" | awk -F':' '{print $2}' | tr -d ' ,')
    RAW_MED_LEN=$(grep "Median read length:" "$RAW_STATS" | awk -F':' '{print $2}' | tr -d ' ,')
    RAW_MED_QUAL=$(grep "Median read quality:" "$RAW_STATS" | awk -F':' '{print $2}' | tr -d ' ,')
fi

if [[ -n "$RAW_HTML" && -f "$RAW_HTML" ]]; then
    cp "$RAW_HTML" "${BARCODE_PATH}/NanoPlot-report_reads_brutas.html"
fi

[ -f "$USED_NANOPLOT_DIR/NanoPlot-report.html" ] && cp "$USED_NANOPLOT_DIR/NanoPlot-report.html" "${BARCODE_PATH}/NanoPlot-report_reads_usadas.html"

# ======================================================
# EXTRACAO DE METRICAS E MAPEAMENTO
# ======================================================
ACTUAL_MINLEN=$(grep "Running: nanoq" "$LOG_FILE" | sed -n 's/.*--min-len \([0-9]*\).*/\1/p' | head -n 1)
ACTUAL_MINQUAL=$(grep "Running: nanoq" "$LOG_FILE" | sed -n 's/.*--min-qual \([0-9]*\).*/\1/p' | head -n 1)
ACTUAL_MINLEN=${ACTUAL_MINLEN:-"NA"}
ACTUAL_MINQUAL=${ACTUAL_MINQUAL:-"NA"}

USED_READS="NA"; USED_MED_LEN="NA"; USED_MED_QUAL="NA"
if [[ -f "$USED_NANOPLOT_DIR/NanoStats.txt" ]]; then
    USED_READS=$(grep "Number of reads:" "$USED_NANOPLOT_DIR/NanoStats.txt" | awk -F':' '{print $2}' | tr -d ' ,')
    USED_MED_LEN=$(grep "Median read length:" "$USED_NANOPLOT_DIR/NanoStats.txt" | awk -F':' '{print $2}' | tr -d ' ,')
    USED_MED_QUAL=$(grep "Median read quality:" "$USED_NANOPLOT_DIR/NanoStats.txt" | awk -F':' '{print $2}' | tr -d ' ,')
fi

echo -e "NANOSTATS${TAB}${BARCODE}${TAB}${ACTUAL_MINLEN}${TAB}${ACTUAL_MINQUAL}${TAB}${NANOPORE_MODEL}${TAB}${RAW_READS}${TAB}${RAW_MED_LEN}${TAB}${RAW_MED_QUAL}${TAB}${USED_READS}${TAB}${USED_MED_LEN}${TAB}${USED_MED_QUAL}" > "${INFO_DIR}/metricas_temp_${SLURM_ARRAY_TASK_ID}.txt"

module load minimap2/2.28
module load samtools/1.22.1

minimap2 -t 12 -ax map-ont ${REF_GENOME} "${BARCODE_PATH}/${BARCODE}_reads_assembled.fq.gz" \
    | samtools view -@ 4 -bS - \
    | samtools sort -@ 4 -m 4G -o ${BARCODE_PATH}/${BARCODE}.sorted.bam -

samtools index -@ 4 ${BARCODE_PATH}/${BARCODE}.sorted.bam

REPORT_FILE="${BARCODE_PATH}/${BARCODE}.flagstat.txt"
samtools flagstat ${BARCODE_PATH}/${BARCODE}.sorted.bam > ${REPORT_FILE}
samtools coverage ${BARCODE_PATH}/${BARCODE}.sorted.bam >> ${REPORT_FILE}

mapped_perc=$(grep "mapped (" "$REPORT_FILE" | head -n 1 | sed 's/.*(\([0-9.]*\)%.*/\1/')
primary_perc=$(grep "primary mapped (" "$REPORT_FILE" | head -n 1 | sed 's/.*(\([0-9.]*\)%.*/\1/')
coverage_data=$(grep -A 1 "#rname" "$REPORT_FILE" | tail -n 1)

cov_val=$(echo "$coverage_data" | awk '{print $6}')
depth_val=$(echo "$coverage_data" | awk '{print $7}')
baseq_val=$(echo "$coverage_data" | awk '{print $8}')
mapq_val=$(echo "$coverage_data" | awk '{print $9}')

echo -e "MAPSTATS${TAB}${BARCODE}${TAB}${mapped_perc}${TAB}${primary_perc}${TAB}${cov_val}${TAB}${depth_val}${TAB}${baseq_val}${TAB}${mapq_val}" >> "${INFO_DIR}/metricas_temp_${SLURM_ARRAY_TASK_ID}.txt"

# ======================================================
# GERACAO DO <BARCODE>_SUMMARY.TSV INDIVIDUAL
# ======================================================
BASE_SUMMARY="${INFO_DIR}/transposed_report.tsv"
BARCODE_SUMMARY="${BARCODE_PATH}/${BARCODE}_summary.tsv"
if [[ -f "$BASE_SUMMARY" ]]; then
    echo -e "Assembly${TAB}# contigs${TAB}Largest contig${TAB}Total length${TAB}N50${TAB}Min_Read_Len${TAB}Min_Q_Score${TAB}Model${TAB}Reads_Brutas${TAB}Len_Brutas${TAB}Qual_Brutas${TAB}Reads_Usadas${TAB}Len_Usadas${TAB}Qual_Usadas${TAB}Reads_Mapeadas_(%)${TAB}Primary_Mapped_(%)${TAB}Cov_MajorContig${TAB}Depth_MajorContig${TAB}BaseQ_MajorContig${TAB}MapQ_MajorContig" > "$BARCODE_SUMMARY"
    
    QUAST_LINE=$(grep "^${BARCODE}_polished_genome" "$BASE_SUMMARY" | cut -f1,14,15,16,18)
    if [[ -n "$QUAST_LINE" ]]; then
        echo -e "${QUAST_LINE}${TAB}${ACTUAL_MINLEN}${TAB}${ACTUAL_MINQUAL}${TAB}${NANOPORE_MODEL}${TAB}${RAW_READS}${TAB}${RAW_MED_LEN}${TAB}${RAW_MED_QUAL}${TAB}${USED_READS}${TAB}${USED_MED_LEN}${TAB}${USED_MED_QUAL}${TAB}${mapped_perc}${TAB}${primary_perc}${TAB}${cov_val}${TAB}${depth_val}${TAB}${baseq_val}${TAB}${mapq_val}" >> "$BARCODE_SUMMARY"
    fi
fi
EOF

# ==============================================================================
# ESTAGIO 4: MERGE FINAL (RECONSTRUCAO DO ALL_SAMPLES_SUMMARY.TSV)
# ==============================================================================
MERGE_SCRIPT="$OUTPUT_DIR/automap_merge.sbatch"
cat << 'EOF' > "$MERGE_SCRIPT"
#!/bin/bash
#SBATCH --job-name=Rx_Merge
#SBATCH --partition=fat
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=logs_slurm/merge_%j.log

OUTPUT_DIR=$1
INFO_DIR=$2
SCRATCH_DIR_MASTER=$3
TAB=$'\t'

TABLE_MAP="${INFO_DIR}/tabela_metricas_mapeamento_elite.tsv"
echo -e "Amostra${TAB}Reads_Mapeadas_(%)${TAB}Primary_Mapped_(%)${TAB}Cov_MajorContig${TAB}Depth_MajorContig${TAB}BaseQ_MajorContig${TAB}MapQ_MajorContig" > "$TABLE_MAP"
cat ${INFO_DIR}/metricas_temp_*.txt | grep "^MAPSTATS" | awk -F'\t' -v OFS='\t' '{print $2,$3,$4,$5,$6,$7,$8}' >> "$TABLE_MAP" 2>/dev/null

cat ${INFO_DIR}/metricas_temp_*.txt | grep "^NANOSTATS" > "${INFO_DIR}/todas_nanostats.txt" 2>/dev/null

BASE_SUMMARY="${INFO_DIR}/transposed_report.tsv"
ALL_SUMMARY="${INFO_DIR}/all_samples_summary.tsv"

if [[ -f "$BASE_SUMMARY" ]]; then
    echo -e "Assembly${TAB}# contigs${TAB}Largest contig${TAB}Total length${TAB}N50${TAB}Min_Read_Len${TAB}Min_Q_Score${TAB}Model${TAB}Reads_Brutas${TAB}Len_Brutas${TAB}Qual_Brutas${TAB}Reads_Usadas${TAB}Len_Usadas${TAB}Qual_Usadas${TAB}Reads_Mapeadas_(%)${TAB}Primary_Mapped_(%)${TAB}Cov_MajorContig${TAB}Depth_MajorContig${TAB}BaseQ_MajorContig${TAB}MapQ_MajorContig" > "$ALL_SUMMARY"
    
    tail -n +2 "$BASE_SUMMARY" | while IFS=$'\t' read -r line; do
        QUAST_METRICS=$(echo "$line" | cut -f1,14,15,16,18)
        
        RAW_SAMPLE_NAME=$(echo "$line" | awk -F'\t' '{print $1}')
        PURE_BARCODE=$(echo "$RAW_SAMPLE_NAME" | sed 's/_polished_genome.*//')
        
        NANO_PARAMS=$(grep "^NANOSTATS${TAB}${PURE_BARCODE}${TAB}" "${INFO_DIR}/todas_nanostats.txt" 2>/dev/null | cut -f3-11)
        NANO_PARAMS=${NANO_PARAMS:-"NA${TAB}NA${TAB}NA${TAB}NA${TAB}NA${TAB}NA${TAB}NA${TAB}NA${TAB}NA"}
        
        MAP_PARAMS=$(grep "^${PURE_BARCODE}${TAB}" "$TABLE_MAP" 2>/dev/null | cut -f2-7)
        MAP_PARAMS=${MAP_PARAMS:-"NA${TAB}NA${TAB}NA${TAB}NA${TAB}NA${TAB}NA"}
        
        echo -e "${QUAST_METRICS}${TAB}${NANO_PARAMS}${TAB}${MAP_PARAMS}" >> "$ALL_SUMMARY"
    done
fi

# Limpeza
rm -f ${INFO_DIR}/metricas_temp_*.txt
rm -f "${INFO_DIR}/todas_nanostats.txt"
echo "Limpando rascunho temporario do Nextflow..."
rm -rf "$SCRATCH_DIR_MASTER"
echo "Processo TOTAL concluido com sucesso."
EOF

cd "$OUTPUT_DIR"

ARRAY_JOB_ID=$(sbatch --parsable --array=1-${NUM_SAMPLES} automap_array.sbatch "$OUTPUT_DIR" "$BARCODE_LIST" "$INFO_DIR" "$NANOPORE_MODEL" "$SCRATCH_DIR" | awk '{print $1}')

sbatch --dependency=afterany:${ARRAY_JOB_ID} automap_merge.sbatch "$OUTPUT_DIR" "$INFO_DIR" "$SCRATCH_DIR"

echo -e "${GREEN}SUCESSO! Os arrays de processamento e merge foram enviados para a fila do Rieux.${NC}"
echo -e "Para acompanhar em tempo real, use o comando: squeue -u \$USER"
echo -e "${BLUE}==============================================================================${NC}"
