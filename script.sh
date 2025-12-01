#!/bin/bash

# AGATCGGAAGAGCA CACGTCTGAACTCCAGTCA

afor="CTGCCTGCCTGCCTGCA"
cfor="CTGCCTGCCTGCCTGCC"
gfor="CTGCCTGCCTGCCTGCG"

# CTGTA GGCACCATCAAT

for file in ./rawFastq/*Afor_*_R1_001.fastq.gz ; do
	output=$(basename $file)
	echo $output
	info=${output%_S*_R1_001.fastq.gz}
	fa=${output/.fastq.gz/.fasta}
	cutadapt -j 24 -a "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA" -n 5 -e 0.2 -O 6 --max-n 0 -o ./trimmed/1.$fa --info-file ./infoFile/$info.1.txt $file --quiet --fasta
	cutadapt -j 24 -a "CTGTAGGCACCATCAAT" -n 5 -e 0.2 -O 4 --discard-untrimmed --max-n 0 -o ./trimmed/2.$fa --info-file ./infoFile/$info.2.txt ./trimmed/1.$fa --quiet --fasta
	cutadapt -j 24 -g $afor -n 1 -e 0.2 -O 6 --discard-untrimmed --max-n 0 -o ./trimmed/3.$fa --info-file ./infoFile/$info.3.txt ./trimmed/2.$fa --quiet --fasta
    cat ./trimmed/3.$fa | grep -v '^>' | sort | grep -v '^[[:space:]]*$' > ./sorted/sorted.3.${fa/.fasta/.seq}
	echo
done

for file in ./rawFastq/*Cfor_*_R1_001.fastq.gz ; do
	output=$(basename $file)
	echo $output
	info=${output%_S*_R1_001.fastq.gz}
	fa=${output/.fastq.gz/.fasta}s
	cutadapt -j 24 -a "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA" -n 5 -e 0.2 -O 6 --max-n 0 -o ./trimmed/1.$fa --info-file ./infoFile/$info.1.txt $file --quiet --fasta
	cutadapt -j 24 -a "CTGTAGGCACCATCAAT" -n 5 -e 0.2 -O 4 --discard-untrimmed --max-n 0 -o ./trimmed/2.$fa --info-file ./infoFile/$info.2.txt ./trimmed/1.$fa --quiet --fasta
	cutadapt -j 24 -g $cfor -n 1 -e 0.2 -O 6 --discard-untrimmed --max-n 0 -o ./trimmed/3.$fa --info-file ./infoFile/$info.3.txt ./trimmed/2.$fa --quiet --fasta
    cat ./trimmed/3.$fa | grep -v '^>' | sort | grep -v '^[[:space:]]*$' > ./sorted/sorted.3.${fa/.fasta/.seq}
	echo
done

for file in ./rawFastq/*Gfor_*_R1_001.fastq.gz ; do
	output=$(basename $file)
	echo $output
	info=${output%_S*_R1_001.fastq.gz}
	fa=${output/.fastq.gz/.fasta}
	cutadapt -j 24 -a "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA" -n 5 -e 0.2 -O 6 --max-n 0 -o ./trimmed/1.$fa --info-file ./infoFile/$info.1.txt $file --quiet --fasta
	cutadapt -j 24 -a "CTGTAGGCACCATCAAT" -n 5 -e 0.2 -O 4 --discard-untrimmed --max-n 0 -o ./trimmed/2.$fa --info-file ./infoFile/$info.2.txt ./trimmed/1.$fa --quiet --fasta
	cutadapt -j 24 -g $gfor -n 1 -e 0.2 -O 6 --discard-untrimmed --max-n 0 -o ./trimmed/3.$fa --info-file ./infoFile/$info.3.txt ./trimmed/2.$fa --quiet --fasta
    cat ./trimmed/3.$fa | grep -v '^>' | sort | grep -v '^[[:space:]]*$' > ./sorted/sorted.3.${fa/.fasta/.seq}
	echo
done

