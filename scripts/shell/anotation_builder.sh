#!/bin/bash
# chmod +x anotation_builder.sh

# Para a execução se algum comando falhar
set -e

SOURCE_CONTIGS_PATH="../Metschnikowia_target/SPAdes_results/trimmomatic_reads_isolate/clean_contigs.fasta" 
LOCAL_CONTIGS_FOLDER="./contigs"
OUTPUT_DIR="results"
THREADS=16
LOCAL_CONTIGS_PATH="./contigs/clean_contigs.fasta"

if [ -d $LOCAL_CONTIGS_FOLDER ]; then
    echo "Contigs encontrados no diretório local."
else
    echo "Criando diretórios locais."
    
    mkdir -p $LOCAL_CONTIGS_FOLDER
    mkdir -p $OUTPUT_DIR

    echo "Buscando contigs."
    cp $SOURCE_CONTIGS_PATH $LOCAL_CONTIGS_FOLDER
    
    echo "Limpando títulos do fasta."
    sed -i 's/ .*//' "${LOCAL_CONTIGS_FOLDER}"/clean_contigs.fasta # Remover os espaços dos titulos dos contigs

    echo "Filtrando contigs menores que 1000pb."
    seqtk seq -L 1000 "${LOCAL_CONTIGS_FOLDER}"/clean_contigs.fasta > "${LOCAL_CONTIGS_FOLDER}"/high_contigs.fasta

    echo "Removendo contig mitocondrial."
    mito_contig_id=$(head -n 1 "../Metschnikowia_target/mtDNA_processing_results/contigs/found_mito_contig.fasta" | sed 's/^>//' | awk '{print $1}')
    seqkit grep -v -p $mito_contig_id "${LOCAL_CONTIGS_FOLDER}"/high_contigs.fasta > "${LOCAL_CONTIGS_FOLDER}"/read_to_mask_contigs.fasta

    rm "${LOCAL_CONTIGS_FOLDER}"/high_contigs.fasta
fi

if [ -d ./RM_* ]; then
    echo "Repetições já foram encontradas."
else
    echo "Construindo o índice do genoma."
    BuildDatabase -name genoma_db "${LOCAL_CONTIGS_FOLDER}"/read_to_mask_contigs.fasta

    echo "Buscando por repetições."
    RepeatModeler -database genoma_db -engine ncbi -threads $THREADS
fi

if [ -f "${LOCAL_CONTIGS_FOLDER}/read_to_mask_contigs.fasta.masked" ]; then
    echo "Arquivo de contigs mascarados encontrado."
else
    echo "Mascarando o genoma (Soft-masking)."

    RepeatMasker -lib "./RM_*/consensi.fa" -pa $THREADS -xsmall -gff "${LOCAL_CONTIGS_FOLDER}"/read_to_mask_contigs.fasta
    # Muita atenção com o comando acima. Caso ele acuse falta do algum arquivo .h5, 
    # é preciso executar o script de dowload que fica dentro da pasta uttils do famdb no ambiente conda.
    # E então, mover os arquivos .h5 para a raiz da pasta do projeto famdb.
fi


if [ -d "./output" ]; then
    echo "Resultados de anotação estrutural já encontrados."
else
    echo "================================================"
    echo "Iniciando snakemake."

    snakemake --cores 8 --use-singularity \
        --snakefile /home/italofaria/programs/BRAKER4/Snakefile \
        --singularity-prefix .singularity_cache \
        --singularity-args "-B /home -B /home/italofaria/programs/BRAKER4/tmp_braker" \
        --latency-wait 120 \
        --restart-times 3

    echo "Anotação concluida com sucesso!"
    echo "Relatório e resultados disponiveis em: ./output..."
fi


if [ -d "${OUTPUT_DIR}/tRNAscan_results" ]; then
    echo "Resultados de tRNAs identificados já encontrados."
else
    echo "================================================"
    echo "Iniciando identificação de tRNAs. (tRNAscan-SE)"

    mkdir "${OUTPUT_DIR}/tRNAscan_results"

    tRNAscan-SE -E \
        -o "${OUTPUT_DIR}/tRNAscan_results/tRNAs_saida.txt" \
        -f "${OUTPUT_DIR}/tRNAscan_results/tRNAs_estrutura.txt" \
        -m "${OUTPUT_DIR}/tRNAscan_results/tRNAs_resumo.stats" \
        "${LOCAL_CONTIGS_FOLDER}/read_to_mask_contigs.fasta"
fi


if [ -d "${OUTPUT_DIR}/interproscan_results" ]; then
    echo "Resultados de anotação funcional já encontrados."
else

    if [ ! -f "./output/Metschnikowioa_Sample/results/braker.aa.gz" ] && [ ! -f "./output/Metschnikowioa_Sample/results/braker.aa" ]; then
        echo "Sequências de proteinas não encontradas."
    else

        if [ ! -f "./output/Metschnikowioa_Sample/results/braker.aa" ]; then
            echo "Descompactando arquivo de proteinas: braker.aa.gz"
            gzip -dk "./output/Metschnikowioa_Sample/results/braker.aa.gz"
        fi

        echo "================================================"
        echo "Iniciando anotação funcional. (interproscan)"

        mkdir "${OUTPUT_DIR}/interproscan_results"

        interproscan -i "output/Metschnikowioa_Sample/results/braker.aa" \
            -goterms -pa -cpu $THREADS -T "${OUTPUT_DIR}/interproscan_results" \
            -f TSV,GFF3 -b "${OUTPUT_DIR}/interproscan_results/protscan"

    fi
fi