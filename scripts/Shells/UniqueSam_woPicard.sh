#!/bin/bash

# usage: UniqueSam_woPicard.sh <in.sam[.gz]> <out.sam.gz> <threads> [mapper] [pairs|reads]
#
# mapper: name of the mapper (bwa, minimap, bowtie2, any other name: NH:i:1), it selects the
#         filter for uniquely mapped alignments. Only without it the mapper is guessed from the
#         path of the input.
# pairs:  paired-end data, a pair is unique only when both mates are: alignments of reads whose
#         mate is not left by the filter (multi-mapped, unmapped or not in the file) are removed
#         as well, the output holds complete pairs only. A mate is there with its primary
#         alignment: a secondary or supplementary alignment that the filter leaves stays with
#         a complete pair and is removed with an incomplete one.
# reads:  every alignment is decided on its own (default; single-end data, and paired-end data
#         when the pairs are not to be kept together).

in=$1
out=$2
threads=$3
mapper="${4:-}"
mode="${5:-}"

# a caller without mapper name may give the mode as fourth argument
if [[ -z "$mode" ]] && [[ "$mapper" == pairs || "$mapper" == reads ]]
then
    mode=$mapper
    mapper=""
fi
mode="${mode:-reads}"
if [[ "$mode" != pairs && "$mode" != reads ]]
then
    echo "ERROR: UniqueSam_woPicard.sh: fifth argument has to be pairs or reads, got '$mode'" >&2
    exit 1
fi

if [[ "$1" == *.gz* ]]
then
    samtools view -H <(zcat $in) | grep '^@HD' | pigz -p $threads -f > $out
    samtools view -H <(zcat $in) | grep '^@SQ' | sort -t$'\t' -k1,1 -k2,2V | pigz -p $threads -f >> $out
    samtools view -H <(zcat $in) | grep '^@RG' | pigz -p $threads -f >> $out
    samtools view -H <(zcat $in) | grep '^@PG' | pigz -p $threads -f >> $out
else
    samtools view -H <(cat $in)|grep '^@HD' | pigz -p $threads -f > $out
    samtools view -H <(cat $in)|grep '^@SQ' | sort -t$'\t' -k1,1 -k2,2V |pigz -p $threads -f >> $out
    samtools view -H <(cat $in)|grep '^@RG' | pigz -p $threads -f >> $out
    samtools view -H <(cat $in)|grep '^@PG' | pigz -p $threads -f >> $out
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

# the same stream every time it is called; returns the exit status of the reader
unique_alignments() {
    $reader $in | grep -v "^@" | keep_unique
    return ${PIPESTATUS[0]}
}

# stops the script when a command of a pipe failed: what could not be done, the names of the
# commands of the pipe, then the exit status of each of them
check_pipe() {
    local what=$1 parts=$2 s
    shift 2
    for s in "$@"
    do
        if [[ "$s" -ne 0 ]]
        then
            echo "ERROR: UniqueSam_woPicard.sh: $what (exit status of $parts: $*)" >&2
            exit 1
        fi
    done
}

if [[ "$mode" == reads ]]
then
    # not the status of pigz alone: an input that cannot be read to its end (truncated, no
    # gzip, missing) must not leave a partial file with exit status 0
    unique_alignments | pigz -p $threads -f >> $out
    check_pipe "could not write the unique alignments of $in to $out" "read, pigz" "${PIPESTATUS[@]}"
    exit 0
fi

# Paired-end data: the unique alignments are read twice and keep their order. The first pass
# takes read name, mate (1, 2; 3 for a secondary or supplementary alignment of a mate, which
# does not stand for the mate; 0 for an unmapped read or one that is neither first nor second
# mate) and the number of the line. Sorted by name, the lines of a name without a primary
# alignment of both mates are the ones to remove, as is every line of an unmapped read. Their
# numbers, sorted, are skipped in the second pass. Read names are compared as text: awk takes
# two fields that both look like numbers (7 and 7.0, integers above 15 digits) as numbers.
# Memory: the buffers of sort (temporary files next to the output) and the lines of one read
# name, however large the input is.
tmpd=$(mktemp -d "${out}.XXXXXX") || exit 1
trap 'rm -rf "$tmpd"' EXIT
tab=$'\t'

# Only name and flag go to awk (cut), a flag is decoded once, and awk and sort compare bytes
# (LC_ALL=C): the two awk calls are the slow part of this pass.
unique_alignments \
    | LC_ALL=C cut -f 1,2 \
    | LC_ALL=C awk -F '\t' '{f = $2; if (!(f in mateof)) {m = 0; if (int(f / 4) % 2 == 0) {a = int(f / 64) % 2; b = int(f / 128) % 2; if (a && !b) m = 1; else if (b && !a) m = 2; if (m && (int(f / 256) % 2 || int(f / 2048) % 2)) m = 3}; mateof[f] = m}; printf "%s\t%d\t%.0f\n", $1, mateof[f], NR}' \
    | LC_ALL=C sort -t "$tab" -k1,1 -S 1G -T "$tmpd" \
    | LC_ALL=C awk -F '\t' '
        function flush(    i) {
            for (i = 1; i <= n; i++) if (mate[i] == 0 || !(first && second)) print line[i]
            n = 0; first = 0; second = 0
        }
        NR > 1 && ($1 "") != name {flush()}
        {name = $1 ""; n++; mate[n] = $2 + 0; line[n] = $3; if (mate[n] == 1) first = 1; else if (mate[n] == 2) second = 1}
        END {if (NR > 0) flush()}' \
    | LC_ALL=C sort -n -S 1G -T "$tmpd" > "$tmpd/drop"
check_pipe "could not work out the complete pairs of $in" "read, cut, mates, sort, pairs, sort" "${PIPESTATUS[@]}"

unique_alignments \
    | LC_ALL=C awk -v drop="$tmpd/drop" '
        function next_drop() {if ((getline skip < drop) > 0) skip = skip + 0; else skip = 0}
        BEGIN {next_drop()}
        NR == skip {next_drop(); next}
        {print}' \
    | pigz -p $threads -f >> $out
check_pipe "could not write the complete pairs of $in to $out" "read, filter, pigz" "${PIPESTATUS[@]}"
echo "paired-end: alignments of uniquely mapped reads removed because the mate is not uniquely mapped (or the read itself is unmapped): $(wc -l < "$tmpd/drop")" >&2
