#!/bin/bash

dir=$1
pattern=$2
outdir=$3
ncores=$4

readarray -d '' samples < <( find $dir -type f -regextype posix-extended -regex "$pattern" -print0 )
#samples=( $( find $dir -type f -regextype posix-extended -regex "$pattern" ) )

for r1 in "${samples[@]}"
do
	r2=${r1/1\./2\.}
	filename=$(basename "$r1")
	sample_name="${filename%%.*}"

	echo "========================================"
	echo "Processing pair:"
	echo "Read 1: $r1"
	echo "Read 2: $r2"
	echo "Output prefix: ${sample_name}_trimmed"
	echo "========================================"

	fastp \
		-i "$r1" \
		-I "$r2" \
		-o "$outdir/${sample_name}_trimmed_R1.fastq.gz" \
		-O "$outdir/${sample_name}_trimmed_R2.fastq.gz" \
		--detect_adapter_for_pe \
		-w $ncores \
		-h "${sample_name}_fastp_report.html" \
		-j "${sample_name}_fastp_report.json"


	echo "$sample_name has been processed..."	
done
