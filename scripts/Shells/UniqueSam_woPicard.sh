#!/bin/bash

# usage: UniqueSam_woPicard.sh <in.sam[.gz]> <out.sam.gz> <threads> [mapper]
#
# mapper: name of the mapper (bwa, minimap, bowtie2, any other name: NH:i:1), it selects the
#         filter for uniquely mapped alignments. Only without it the mapper is guessed from the
#         path of the input.

in=$1
out=$2
threads=$3
mapper="${4:-}"

if [[ "$1" == *.gz* ]]
then
    samtools view -H <(zcat $in) | grep '@HD' | pigz -p $threads -f > $out
    samtools view -H <(zcat $in) | grep '@SQ' | sort -t$'\t' -k1,1 -k2,2V | pigz -p $threads -f >> $out
    samtools view -H <(zcat $in) | grep '@RG' | pigz -p $threads -f >> $out
    samtools view -H <(zcat $in) | grep '@PG' | pigz -p $threads -f >> $out
else
    samtools view -H <(cat $in)|grep '@HD' | pigz -p $threads -f > $out
    samtools view -H <(cat $in)|grep '@SQ' | sort -t$'\t' -k1,1 -k2,2V |pigz -p $threads -f >> $out
    samtools view -H <(cat $in)|grep '@RG' | pigz -p $threads -f >> $out
    samtools view -H <(cat $in)|grep '@PG' | pigz -p $threads -f >> $out
fi

# The mapper named by the caller decides. The path is only a guess: any directory, condition or
# sample name with bwa or minimap in it would select the wrong filter.
if [[ -z "$mapper" ]]
then
    if [[ "$1" == *bwa* ]]
    then
        mapper=bwa
    elif [[ "$1" == *minimap* ]]
    then
        mapper=minimap
    elif [[ "$1" == *bowtie2* ]]
    then
        mapper=bowtie2
    fi
fi

if [[ "$1" == *.gz* ]]
then
    reader=zcat
else
    reader=cat
fi

# alignments of uniquely mapped reads, read from stdin without header
keep_unique() {
    if [[ "$mapper" == *bwa* ]]
    then
        grep -v -e $'\t''XA:Z:' -e $'\t''SA:Z:'
    elif [[ "$mapper" == *minimap* ]]
    then
        perl -wlane 'print if $F[4] >=60'
    elif [[ "$mapper" == *bowtie2* ]]
    then
        # bowtie2 writes no NH tag. A read is unique if it is aligned (AS:i) and
        # bowtie2 found no second alignment for it (no XS:i).
        grep -e $'\t''AS:i:' | grep -v -e $'\t''XS:i:'
    else
        grep -w -P "NH:i:1|tp:A:P"
    fi
}

$reader $in | grep -v "^@" | keep_unique | pigz -p $threads -f >> $out
