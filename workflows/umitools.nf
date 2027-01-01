DEDUPENV=get_always('DEDUPENV')
DEDUPBIN=get_always('DEDUPBIN')

WHITELISTPARAMS = get_always('umitools_params_WHITELIST') ?: ''
EXTRACTPARAMS = get_always('umitools_params_EXTRACT') ?: ''

process whitelist{
    conda "$DEDUPENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$DEDUPENV"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf("_whitelist") > 0)         "DEDUP_FASTQ/${COMBO}/${CONDITION}/${filename}"
        else if (filename.indexOf("log") > 0)           "LOGS/${COMBO}/${CONDITION}/DEDUP/umitools/whitelist.log"
        else null
    }

    input:
    path samples
        
    output:
    path "*_whitelist", emit: wl

    script:    
    if (WHITELISTPARAMS == ''){    
        smpls = sort_reads(samples)
        outf = file_stem(smpls[0]).replaceAll(/_R1$/,"")+"_dummy_whitelist"
        """
        touch $outf
        """
    } else {
        if (DEDUPPAIRED == 'paired'){
            smpls = sort_reads(samples)
            r1 = smpls[0]
            r2 = smpls[1]
            outf = file_stem(smpls[0]).replaceAll(/_R1$/,"")+"_whitelist"
            """
                mkdir tmp && $DEDUPBIN whitelist $WHITELISTPARAMS --temp-dir tmp --log=wl.log --stdin=$r1 --read2-in=$r2 --stdout=$outf
            """
        }
        else{
            outf = file_stem(samples)+"_whitelist"
            """
                mkdir tmp && $DEDUPBIN whitelist $WHITELISTPARAMS --temp-dir tmp --log=wl.log --stdin=$samples --stdout=$outf
            """
        }
    }
}

process extract_fq{
    conda "$DEDUPENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$DEDUPENV"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf("_dedup.fastq.gz") > 0)      "DEDUP_FASTQ/${COMBO}/${CONDITION}/${filename}"
        else if (filename.indexOf("log") > 0)             "LOGS/${COMBO}/${CONDITION}/DEDUP/umitools/extract.log"
        else null
    }

    input:
    path wl
    path samples
        
    output:
    path "*_dedup.fastq.gz", emit: extract
    path "ex.log", emit: logs

    script:
    if (EXTRACTPARAMS == ''){
        if (DEDUPPAIRED == 'paired'){
            smpls = sort_reads(samples)
            r1 = smpls[0]
            r2 = smpls[1]
            outf = file_stem(smpls[0])+"_dedup.fastq.gz"
            outf2 = file_stem(smpls[1])+"_dedup.fastq.gz"
            """
                echo 'EXTRACT unset, linking input fastq(s) as-is' > ex.log
                ln -sf \$(readlink -f $r1) $outf
                ln -sf \$(readlink -f $r2) $outf2
            """
        }
        else{
            outf = file_stem(samples)+"_dedup.fastq.gz"
            """
                echo 'EXTRACT unset, linking input fastq(s) as-is' > ex.log
                ln -sf \$(readlink -f $samples) $outf
            """
        }
    }
    else if (DEDUPPAIRED == 'paired'){
        smpls = sort_reads(samples)
        r1 = smpls[0]
        r2 = smpls[1]
        outf = file_stem(smpls[0])+"_dedup.fastq.gz"
        outf2 = file_stem(smpls[1])+"_dedup.fastq.gz"
        if (!!(wl =~ /dummy_whitelist/)){
            """
                mkdir tmp && $DEDUPBIN extract $EXTRACTPARAMS --temp-dir tmp --log=ex.log --stdin=$r1 --read2-in=$r2 --stdout=$outf --read2-out=$outf2
            """
        }
        else{
            """
                mkdir tmp && $DEDUPBIN extract $EXTRACTPARAMS --whitelist=$wl --temp-dir tmp --log=ex.log --stdin=$r1 --read2-in=$r2 --stdout=$outf --read2-out=$outf2
            """
        }
    }
    else{
        outf = file_stem(samples)+"_dedup.fastq.gz"
        if (!!(wl =~ /dummy_whitelist/)){
            """
                mkdir tmp && $DEDUPBIN extract $EXTRACTPARAMS --temp-dir tmp --log=ex.log --stdin=$samples --stdout=$outf
            """
        }
        else{        
            """
                mkdir tmp && $DEDUPBIN extract $EXTRACTPARAMS --whitelist=$wl --temp-dir tmp --log=ex.log --stdin=$samples --stdout=$outf
            """
        }
    }
}

workflow DEDUPEXTRACT{
    take: 
    collection

    main:
    //SAMPLE CHANNELS
    if ( PREDEDUP == 'enabled' ){ 
        if (DEDUPPAIRED == 'paired'){
            whitelist(reads_for_mode(samples_ch, DEDUPPAIRED).collate( 2 ))
            extract_fq(whitelist.out.wl, reads_for_mode(samples_ch, DEDUPPAIRED).collate( 2 ))
        } else{                
            whitelist(reads_for_mode(samples_ch, DEDUPPAIRED).collate( 1 ))
            extract_fq(whitelist.out.wl, reads_for_mode(samples_ch, DEDUPPAIRED).collate( 1 ))
        }
    }else{
        if (DEDUPPAIRED == 'paired'){
            whitelist(reads_for_mode(collection, DEDUPPAIRED).collate(2))
            extract_fq(whitelist.out.wl, reads_for_mode(collection, DEDUPPAIRED).collate( 2 ))
        } else{
            whitelist(reads_for_mode(collection, DEDUPPAIRED).collate( 1 ))
            extract_fq(whitelist.out.wl, reads_for_mode(collection, DEDUPPAIRED).collate( 1 ))
        }
    }

    emit:    
    extract = extract_fq.out.extract
    logs = extract_fq.out.logs
}