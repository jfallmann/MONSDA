rule themall:
    input: expand("BED/{combo}/{file}_anno_seq_{type}_merged.bed.gz", combo=combo, file=samplecond(SAMPLES, config), type=['sorted','unique'])

checklist = list()
checklist2 = list()
for file in samplecond(SAMPLES, config):
    for type in ['sorted','unique']:
        checklist.append(os.path.isfile(os.path.abspath(os.path.join('TRACKS', scombo, file+'_mapped_'+type+'.bed.gz'))) and not os.path.islink(os.path.abspath(os.path.join('TRACKS', scombo, file+'_mapped_'+type+'.bed.gz'))))
        checklist2.append(os.path.isfile(os.path.abspath(os.path.join('PEAKS', scombo, file+'_mapped_'+type+'.bed.gz'))) and not os.path.islink(os.path.abspath(os.path.join('PEAKS', scombo, file+'_mapped_'+type+'.bed.gz'))))

if all(checklist):
    rule BamToBed:
        input:  expand("TRACKS/{scombo}/{{file}}_mapped_{{type}}.bed.gz", scombo=scombo)
        output: "BED/{combo}/{file}_mapped_{type}.bed.gz"
        log:    "LOGS/{combo}/{file}/PEAKS/bedtools/linkbed{type}.log"
        conda:  "base.yaml"
        container: "oras://jfallmann/monsda:base"
        threads: 1
        params: abs = lambda wildcards, input: os.path.abspath(input[0])
        shell:  "ln -s {params.abs} {output}"
elif all(checklist2):
    rule BamToBed:
        input:  expand("PEAKS/{scombo}/{{file}}_mapped_{{type}}.bed.gz", scombo=scombo)
        output: "BED/{combo}/{file}_mapped_{type}.bed.gz"
        log:    "LOGS/{combo}/{file}/PEAKS/bedtools/linkbed{type}.log"
        conda:  "base.yaml"
        container: "oras://jfallmann/monsda:base"
        threads: 1
        params: abs = lambda wildcards, input: os.path.abspath(input[0])
        shell:  "ln -s {params.abs} {output}"
else:
    if not stranded or stranded == 'fr':
        rule BamToBed:
            input:  expand("MAPPED/{scombo}/{{file}}_mapped_sorted.bam", scombo=scombo),
                    expand("MAPPED/{scombo}/{{file}}_mapped_sorted_unique.bam", scombo=scombo)
            output: "BED/{combo}/{file}_mapped_sorted.bed.gz",
                    "BED/{combo}/{file}_mapped_unique.bed.gz"
            log:    "LOGS/{combo}/{file}/PEAKS/bedtools/createbed.log"
            conda:  "bedtools.yaml"
            container: "oras://jfallmann/monsda:bedtools"
            threads: 1
            shell:  "bedtools bamtobed -split -i {input[0]} |sed 's/ /\\_/g'|perl -wl -a -F\'\\t\' -n -e '$F[0] =~ s/\\s/_/g;if($F[3]=~/\\/2$/){{if ($F[5] eq \"+\"){{$F[5] = \"-\"}}elsif($F[5] eq \"-\"){{$F[5] = \"+\"}}}} print join(\"\t\",@F[0..$#F])' |gzip > {output[0]} 2> {log} && bedtools bamtobed -split -i {input[1]} |sed 's/ /\\_/g'|perl -wl -a -F\'\\t\' -n -e '$F[0] =~ s/\\s/_/g;if($F[3]=~/\\/2$/){{if ($F[5] eq \"+\"){{$F[5] = \"-\"}}elsif($F[5] eq \"-\"){{$F[5] = \"+\"}}}} print join(\"\t\",@F[0..$#F])' |gzip > {output[1]} 2>> {log}"
    elif stranded and stranded == 'rf':
        rule BamToBed:
            input:  expand("MAPPED/{scombo}/{{file}}_mapped_sorted.bam", scombo=scombo),
                    expand("MAPPED/{scombo}/{{file}}_mapped_sorted_unique.bam", scombo=scombo)
            output: "BED/{combo}/{file}_mapped_sorted.bed.gz",
                    "BED/{combo}/{file}_mapped_unique.bed.gz"
            log:    "LOGS/{combo}/{file}/PEAKS/bedtools/createbed.log"
            conda:  "bedtools.yaml"
            container: "oras://jfallmann/monsda:bedtools"
            threads: 1
            shell:  "bedtools bamtobed -split -i {input[0]} |sed 's/ /\\_/g'|perl -wl -a -F\'\\t\' -n -e '$F[0] =~ s/\\s/_/g;if($F[3]=~/\\/1$/){{if ($F[5] eq \"+\"){{$F[5] = \"-\"}}elsif($F[5] eq \"-\"){{$F[5] = \"+\"}}}} print join(\"\t\",@F[0..$#F])' |gzip > {output[0]} 2> {log} && bedtools bamtobed -split -i {input[1]} |sed 's/ /\\_/g'|perl -wl -a -F\'\\t\' -n -e '$F[0] =~ s/\\s/_/g;if($F[3]=~/\\/1$/){{if ($F[5] eq \"+\"){{$F[5] = \"-\"}}elsif($F[5] eq \"-\"){{$F[5] = \"+\"}}}} print join(\"\t\",@F[0..$#F])' |gzip > {output[1]} 2>> {log}"

rule AnnotateBed:
    input:  rules.BamToBed.output
    output: "BED/{combo}/{file}_anno_{type}.bed.gz"
    log:    "LOGS/{combo}/{file}/PEAKS/bedtools/annobeds_{type}.log"
    conda:  "perl.yaml"
    container: "oras://jfallmann/monsda:perl"
    threads: 1
    params: bins=BINS,
            anno = lambda wildcards: tool_params(wildcards.file, None, config, 'ANNOTATE').get('ANNOTATION', ""),
            annop = lambda wildcards: tool_params(wildcards.file, None, config, 'ANNOTATE')['OPTIONS'].get('ANNOTATE', ""),
            annof = lambda wildcards: tool_params(wildcards.file, None, config, 'ANNOTATE').get('ANNOFEATURE', "")
    shell:  "perl {params.bins}/Universal/AnnotateBed.pl -b {input[0]} -a {params.anno} {params.annof} {params.annop} 2> {log} |gzip > {output[0]}"

rule UnzipGenome:
    input:  ref = REFERENCE,
    output: fa = expand("{ref}.fa", ref=REFERENCE.replace('.fa.gz', '').replace('.fa.bgz', '').removesuffix('.fa')),
            fai = expand("{ref}.fa.fai", ref=REFERENCE.replace('.fa.gz', '').replace('.fa.bgz', '').removesuffix('.fa')),
            fas = expand("{ref}.chrom.sizes", ref=REFERENCE.replace('.fa.gz', '').replace('.fa.bgz', '').removesuffix('.fa'))
    log:    expand("LOGS/{combo}/PEAKS/bedtools/indexfa.log", combo=combo)
    conda:  "samtools.yaml"
    container: "oras://jfallmann/monsda:samtools"
    threads: 1
    params: bins = BINS
    shell:  "set +o pipefail; gzip -cdfq {input[0]} |perl -F\\\\040 -wane 'if($_ =~ /^>/){{$F[0] = $F[0] =~ /^>chr/ ? $F[0] : \">chr\".substr($F[0],1);chomp($F[0]);print \"\\n\".$F[0].\"\\n\"}} else{{($line=$_)=~s/\\r[\\n]*/\\n/gm; chomp($line=$_); print $line}}' |tail -n+2 > {output.fa} && {params.bins}/Preprocessing/indexfa.sh {output.fa} 2> {log} && cut -f1,2 {output.fai} > {output.fas}"

rule UnzipGenome_no_us:
    input:  ref = REFERENCE,
    output: fa = expand("{ref}_us.fa", ref=REFERENCE.replace('.fa.gz', '').replace('.fa.bgz', '').removesuffix('.fa')),
            fai = expand("{ref}_us.fa.fai", ref=REFERENCE.replace('.fa.gz', '').replace('.fa.bgz', '').removesuffix('.fa')),
            fas = expand("{ref}_us.chrom.sizes", ref=REFERENCE.replace('.fa.gz', '').replace('.fa.bgz', '').removesuffix('.fa'))
    log:    expand("LOGS/{combo}/PEAKS/bedtools/indexfa.log", combo=combo)
    conda:  "samtools.yaml"
    container: "oras://jfallmann/monsda:samtools"
    threads: 1
    params: bins = BINS
    shell:  "set +o pipefail; gzip -cdfq {input[0]} |perl -F\\\\040 -wane 'if($_ =~ /^>/){{$F[0] = $F[0] =~ /^>chr/ ? $F[0] : \">chr\".substr($F[0],1))=~ s/\\_/\\./g;chomp($F[0]);print \"\\n\".$F[0].\"\\n\"}} else{{($line=$_)=~s/\\r[\\n]*/\\n/gm; chomp($line=$_); print $line}}' |tail -n+2 > {output.fa} && {params.bins}/Preprocessing/indexfa.sh {output.fa} 2> {log} && cut -f1,2 {output.fai} > {output.fas}"
    

rule AddSequenceToBed:
    input:  bd = rules.AnnotateBed.output,
            fa = expand("{ref}.fa", ref=REFERENCE.replace('.fa.gz', '').replace('.fa.bgz', '').removesuffix('.fa')),
    output: bed = "BED/{combo}/{file}_anno_seq_{type}.bed.gz",
            bt = temp("BED/{combo}/{file}_bed_chr_{type}.tmp"),
            bs = temp("BED/{combo}/{file}_bed_seq_{type}.tmp")
    log:    "LOGS/{combo}/{file}/PEAKS/bedtools/seq2bed{type}.log"
    conda:  "bedtools.yaml"
    container: "oras://jfallmann/monsda:bedtools"
    threads: 1
    params: bins=BINS,
            sortmem = get_sortmem
    shell:  "export LC_ALL=C; zcat {input.bd} | perl -wlane '$F[0] = $F[0] =~ /^chr/ ? $F[0] : \"chr\".$F[0]; print join(\"\\t\",@F[0..5])' > {output.bt} && bedtools getfasta -fi {input.fa} -bed {output.bt} -name+ -tab -s -fullHeader -fo {output.bs} && cut -d$'\t' -f2 {output.bs}|sed 's/t/u/ig'|paste -d$'\t' <(zcat {input.bd}) - |sort --parallel={threads} -S {params.sortmem}G -T TMP -t$'\t' -k1,1 -k2,2n |gzip > {output.bed}"

rule MergeAnnoBed:
    input:  rules.AddSequenceToBed.output
    output: "BED/{combo}/{file}_anno_seq_{type}_merged.bed.gz"
    log:    "LOGS/{combo}/{file}/PEAKS/bedtools/mergebeds_{type}.log"
    conda:  "bedtools.yaml"
    container: "oras://jfallmann/monsda:bedtools"
    threads: 1
    params: sortmem = get_sortmem
    shell:  "export LC_ALL=C; zcat {input[0]}|perl -wlane 'print join(\"\t\",@F[0..6],$F[-3],$F[-2])' |bedtools merge -s -c 7,8,9 -o distinct -delim \"|\" |sort --parallel={threads} -S {params.sortmem}G -T TMP -t$'\t' -k1,1 -k2,2n|gzip > {output[0]}"
