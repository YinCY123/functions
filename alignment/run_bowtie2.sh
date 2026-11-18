#!/bin/bash

dir=$1
pattern=$2
outdir=$3
index=$4
ncores=$5

r1_files=( $(find $dir -type f -regextype posix-extended -regex "$pattern" ) )

for r1 in "${r1_files[@]}"
do
	r2=${r1/1./2.}

	filename=$( basename "$r1" )
	sample_name=${filename%%.*}

	echo "===================="
	echo "Processing pair-end fastq files: "
	echo -e "\tRead 1: $r1"
	echo -e "\tRead 2: $r2"
	echo "===================="

	bowtie2 \
		--local \
		--very-sensitive \
		-p $ncores \
		-x $index \
		-1 $r1 \
		-2 $r2 \
		2> ${sample_name}_bowtie2_summary.log | samtools view -b -@ $ncores - | samtools sort -@ $ncores -o "$outdir/${sample_name}_sorted.bam" -

	echo "$sample_name has been processed successfully..."
done
