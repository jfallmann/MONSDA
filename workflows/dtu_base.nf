//DTU shared processes

process salmon_quant{
    conda "$COUNTENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$COUNTENV"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'copyNoFollow',
    saveAs: {filename ->
        if (filename.indexOf(".log") >0)        "LOGS/${SCOMBO}/${CONDITION}/DTU/salmon/${file(filename).getName()}"
        else                                    "DTU/${SCOMBO}/salmon/${CONDITION}/"+"${filename.replaceAll(/trimmed./,"")}"
    }

    input:
    path reads

    output:
    path "*.gz", emit: counts
    path "*.log", emit: logs

    script:

    idx = reads[0]
    if (DTUPAIRED == 'paired'){
        if (DTUSTRANDED == 'fr' || DTUSTRANDED == 'ISF'){
            stranded = '-l ISF'
        }else if (DTUSTRANDED == 'rf' || DTUSTRANDED == 'ISR'){
            stranded = '-l ISR'
        }else{
            stranded = '-l IU'
        }
        rs = reads[1..2].sort { a,b -> a[0] <=> b[0] == 0 ? (a[1..-1] as int) <=> (b[1..-1] as int) : a[0] <=> b[0] }
        r1 = rs[0]
        r2 = rs[1]
        fn = file(r1).getSimpleName().replaceAll(/\Q_R1_trimmed\E/,"")
        lf = "salmon_"+fn+".log"
        of = fn+"/quant.sf"
        oz = fn+"/quant.sf.gz"
        ol = fn+"_counts.gz"
        """
        $COUNTBIN quant -p ${task.cpus} -i $idx $stranded -o $fn $COUNTPARAMS -1 $r1 -2 $r2 &>> $lf && gzip $of && ln -fs $oz $ol
        """
    }else{
        if (DTUSTRANDED == 'fr' || DTUSTRANDED == 'SF'){
            stranded = '-l SF'
        }else if (DTUSTRANDED == 'rf' || DTUSTRANDED == 'SR'){
            stranded = '-l SR'
        }else{
            stranded = '-l U'
        }
        read = reads[1]
        fn = file(reads[1]).getSimpleName().replaceAll(/\Q_trimmed\E/,"")
        lf = "salmon_"+fn+".log"
        of = fn+"/quant.sf"
        oz = fn+"/quant.sf.gz"
        ol = fn+"_counts.gz"
        """
        $COUNTBIN quant -p ${task.cpus} -i $idx $stranded -o $fn $COUNTPARAMS -r $read &>> $lf && gzip $of && ln -fs $oz $ol
        """
    }
}

process decompress_annotation_dtu{
    conda "$COUNTENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$COUNTENV"
    cpus 1
	cache 'lenient'

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf("log") > 0)        "LOGS/${SCOMBO}/DTU/"+"${COUNTENV}"+"/decompress_annotation.log"
    }

    input:
    path anno

    output:
    path "annotation.gtf", emit: anno_plain
    path "log", emit: log

    script:
    """
    zcat -f $anno > annotation.gtf 2> log; if [ ! -s annotation.gtf ]; then echo "ERROR: decompressed annotation from $anno is empty, check source file and filesystem" >> log; exit 1; fi
    """
}

process decompress_genome_dtu{
    conda "$COUNTENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$COUNTENV"
    cpus 1
	cache 'lenient'

    input:
    path genome

    output:
    path "genome.fa", emit: genome_plain

    script:
    """
    zcat -f $genome > genome.fa; if [ ! -s genome.fa ]; then echo "ERROR: decompressed genome from $genome is empty, check source file and filesystem" >&2; exit 1; fi
    """
}

process oarfish_dtu_quant{
    conda "$COUNTENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$COUNTENV"
    cpus THREADS
	cache 'lenient'

    publishDir "${workflow.workDir}/../" , mode: 'copyNoFollow',
    saveAs: {filename ->
        if (filename.indexOf(".log") >0)        "LOGS/${SCOMBO}/${CONDITION}/DTU/"+"${COUNTENV}"+"/${file(filename).getName()}"
        else                                    "DTU/${SCOMBO}/"+"${COUNTENV}"+"/${CONDITION}/${file(filename).getName()}"
    }

    input:
    path fls

    output:
    path "*.gz", includeInputs:false, emit: counts
    path "*.log", emit: logs

    script:
    anno = fls[0]
    genomefa = fls[1]
    bam = fls[2]
    fn = file(bam).getSimpleName().replaceAll(/\Q_mapped_sorted\E/,"")
    lf = "${COUNTENV}_"+fn+".log"
    prefix = fn+"/"+COUNTENV
    oz = fn+"/quant.sf.gz"
    ol = fn+"_counts.gz"
    """
    mkdir -p $fn; : > $lf; if [ ! -s $anno ]; then echo "ERROR: decompressed annotation $anno is empty, check source file and filesystem" >> $lf; exit 1; fi; samtools collate -@ ${task.cpus} -o namecollated.bam $bam &>> $lf; $COUNTBIN --threads ${task.cpus} --genome-alignments namecollated.bam --annotation $anno --genome-fasta $genomefa $COUNTPARAMS --output $prefix &>> $lf && rm -f namecollated.bam && python3 $BINS/Analysis/oarfish_to_salmon.py -i ${prefix}.quant -o $oz &>> $lf && ln -fs $oz $ol
    """
}

// The significant genes and transcripts, as the rules filter_significant_drimseq and
// filter_significant_spit of Snakemake
process filter_significant_dtu{
    conda "$DTUENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$DTUENV"
    cpus 1
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename == "log")        "LOGS/${SCOMBO}/DTU/"+"$DTUENV".split('_')[0]+"/filter_significant.log"
        else                          "DTU/${SCOMBO}/Tables/${filename}"
    }

    input:
    path tabs
    val pcolumn

    output:
    path "Sig*_table_*", emit: sigtbls
    path "log", emit: log

    script:
    """
    shopt -s nullglob; for i in *_table_genes.tsv.gz *_table_transcripts.tsv.gz; do if [[ -s \"\${i}\" ]];then python3 $BINS/Analysis/filter_significant.py --effect-column lfc --adjusted-p-column $pcolumn --p-cutoff $PVAL --lfc-cutoff $LFC --input \"\${i}\" --output-sig Sig_\${i} --output-up SigUP_\${i} --output-down SigDOWN_\${i}; else touch Sig_\${i} SigUP_\${i} SigDOWN_\${i}; fi;done 2> log
    """
}

process create_summary_snippet{
    conda "$DTUENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$DTUENV"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf(".Rmd") > 0)         "REPORTS/SUMMARY/RmdSnippets/${SCOMBO}.Rmd"                               
        else if (filename.indexOf("log") > 0)        "LOGS/${SCOMBO}/DTU/salmon/create_summary_snippet.log"
    }

    input:
    path de

    output:
    path "*.Rmd", emit: snps
    path "log", emit: log

    script:
    inlist = de.toString()
    // inlist = de.toList()  // { $workflow.projectDir += "$it.code,"  }
    """
    touch log; python3 $BINS/Analysis/RmdCreator.py --files $inlist --dir DTU/$SCOMBO --output out.Rmd --env $DTUENV --loglevel DEBUG 2>> log
    """
}

process terminus_collapse{
    conda "terminus.yaml"
    container "oras://jfallmann/monsda:terminus"
    cpus THREADS
	cache 'lenient'

    publishDir "${workflow.workDir}/../" , mode: 'copyNoFollow',
    saveAs: {filename ->
        if (filename.indexOf(".log") >0)        "LOGS/${SCOMBO}/${CONDITION}/DTU/terminus/${file(filename).getName()}"
        else                                    "DTU/${SCOMBO}/terminus/${file(filename).getName()}"
    }

    input:
    path counts

    output:
    path "*.gz", emit: counts
    path "*.log", emit: logs

    script:
    lf = "terminus_collapse.log"
    """
    mkdir -p termdirs; for f in *_counts.gz; do b=\${f%_counts.gz}; mkdir -p termdirs/\$b; zcat \$f > termdirs/\$b/quant.sf; done 2> $lf; dirs=\$(ls -d termdirs/*); for d in \$dirs; do terminus group $RUNTERMINUS -d \$d -o termout &>> $lf; done; terminus collapse -d \$dirs -o termout &>> $lf; for d in \$dirs; do b=\$(basename \$d); gzip -c termout/\$b/quant.sf > \${b}_counts.gz; done 2>> $lf
    """
}
