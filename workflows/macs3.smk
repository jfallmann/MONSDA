from MONSDA.Params import peak_hub_id, peak_track_calls, peak_control_bam, peak_idr, peak_chipqc, peak_bam_format

PEAKBIN, PEAKENV = env_bin_from_config(config, 'PEAKS')
# one sample pool decides who is a control and which control an IP gets
PEAKPOOL = config.get('SAMPLES', get_samples_postprocess(config, 'PEAKS'))
# samples of conditions without a PEAKS entry for this tool are not called, they are only
# searched for the control of a sample of another condition
PEAKCONTROLPOOL = PEAKPOOL + config.get('CONTROLSAMPLES', [])
PEAKSAMPLES = set_pairing(PEAKPOOL, config, PEAKCONTROLPOOL)
# IDR between the replicates of a group, opt-in with "IDR": true at the top level of PEAKS
PEAKIDR = peak_idr(config)
# ChIP QC, opt-in with "CHIPQC": true at the top level of PEAKS, its targets are set in peakqc.smk
PEAKCHIPQC = peak_chipqc(config)

log.info('PEAKSAMPLES: '+str(PEAKSAMPLES))

if ANNOPEAK is not None:
    if not rundedup:
        rule themall:
            input:  expand("TRACKS/PEAKS/{combo}/{file}_peak_{type}.fw.bw.trackdone", combo=combo, file=samplecond(PEAKSAMPLES, config), type=['sorted', 'sorted_unique']),
                    expand("TRACKS/PEAKS/{combo}/{file}_peak_{type}.re.bw.trackdone", combo=combo, file=samplecond(PEAKSAMPLES, config), type=['sorted', 'sorted_unique']),
                    expand("PEAKS/{combo}/{file}_peak_{type}.fw.bedg.gz", combo=combo, file=samplecond(PEAKSAMPLES, config), type=['sorted', 'sorted_unique']),
                    expand("PEAKS/{combo}/{file}_peak_{type}.re.bedg.gz", combo=combo, file=samplecond(PEAKSAMPLES, config), type=['sorted', 'sorted_unique']),
                    expand("PEAKS/{combo}/{file}_peak_{type}.bed.gz", combo=combo, file=samplecond(PEAKSAMPLES, config), type=['sorted', 'sorted_unique']),
                    expand("PEAKS/{combo}/{file}_peak_seq_{type}.bed.gz", combo=combo, file=samplecond(PEAKSAMPLES, config), type=['sorted', 'sorted_unique']),
                    expand("PEAKS/{combo}/{file}_peak_anno_{type}.bed.gz", combo=combo, file=samplecond(PEAKSAMPLES, config), type=['sorted', 'sorted_unique']),
                    expand("PEAKS/{combo}/CONSENSUS/consensus_{type}.{ext}", combo=combo, type=['sorted', 'sorted_unique'], ext=['bed.gz', 'saf', 'gtf.gz', 'boolean.tsv.gz']),
                    expand("PEAKS/{combo}/IDR/idr_{type}_mqc.tsv", combo=combo, type=['sorted', 'sorted_unique'] if PEAKIDR else []),
                    expand("PEAKS/{combo}/peak_summary.tsv", combo=combo),
                    lambda wildcards: PEAKQCTARGETS if PEAKCHIPQC else []
    else:
        rule themall:
            input:  expand("TRACKS/PEAKS/{combo}/{file}_peak_{type}.fw.bw.trackdone", combo=combo, file=samplecond(PEAKSAMPLES, config), type=['sorted', 'sorted_unique', 'sorted_dedup', 'sorted_unique_dedup']),
                    expand("TRACKS/PEAKS/{combo}/{file}_peak_{type}.re.bw.trackdone", combo=combo, file=samplecond(PEAKSAMPLES, config), type=['sorted', 'sorted_unique', 'sorted_dedup', 'sorted_unique_dedup']),
                    expand("PEAKS/{combo}/{file}_peak_{type}.fw.bedg.gz", combo=combo, file=samplecond(PEAKSAMPLES, config), type=['sorted', 'sorted_unique', 'sorted_dedup', 'sorted_unique_dedup']),
                    expand("PEAKS/{combo}/{file}_peak_{type}.re.bedg.gz", combo=combo, file=samplecond(PEAKSAMPLES, config), type=['sorted', 'sorted_unique', 'sorted_dedup', 'sorted_unique_dedup']),
                    expand("PEAKS/{combo}/{file}_peak_{type}.bed.gz", combo=combo, file=samplecond(PEAKSAMPLES, config), type=['sorted', 'sorted_unique', 'sorted_dedup', 'sorted_unique_dedup']),
                    expand("PEAKS/{combo}/{file}_peak_seq_{type}.bed.gz", combo=combo, file=samplecond(PEAKSAMPLES, config), type=['sorted', 'sorted_unique', 'sorted_dedup', 'sorted_unique_dedup']),
                    expand("PEAKS/{combo}/{file}_peak_anno_{type}.bed.gz", combo=combo, file=samplecond(PEAKSAMPLES, config), type=['sorted', 'sorted_unique', 'sorted_dedup', 'sorted_unique_dedup']),
                    expand("PEAKS/{combo}/CONSENSUS/consensus_{type}.{ext}", combo=combo, type=['sorted', 'sorted_unique', 'sorted_dedup', 'sorted_unique_dedup'], ext=['bed.gz', 'saf', 'gtf.gz', 'boolean.tsv.gz']),
                    expand("PEAKS/{combo}/IDR/idr_{type}_mqc.tsv", combo=combo, type=['sorted', 'sorted_unique', 'sorted_dedup', 'sorted_unique_dedup'] if PEAKIDR else []),
                    expand("PEAKS/{combo}/peak_summary.tsv", combo=combo),
                    lambda wildcards: PEAKQCTARGETS if PEAKCHIPQC else []

else:
    if not rundedup:
        rule themall:
            input:  expand("TRACKS/PEAKS/{combo}/{file}_peak_{type}.fw.bw.trackdone", combo=combo, file=samplecond(PEAKSAMPLES, config), type=['sorted', 'sorted_unique']),
                    expand("TRACKS/PEAKS/{combo}/{file}_peak_{type}.re.bw.trackdone", combo=combo, file=samplecond(PEAKSAMPLES, config), type=['sorted', 'sorted_unique']),
                    expand("PEAKS/{combo}/{file}_peak_{type}.fw.bedg.gz", combo=combo, file=samplecond(PEAKSAMPLES, config), type=['sorted', 'sorted_unique']),
                    expand("PEAKS/{combo}/{file}_peak_{type}.re.bedg.gz", combo=combo, file=samplecond(PEAKSAMPLES, config), type=['sorted', 'sorted_unique']),
                    expand("PEAKS/{combo}/{file}_peak_{type}.bed.gz", combo=combo, file=samplecond(PEAKSAMPLES, config), type=['sorted', 'sorted_unique']),
                    expand("PEAKS/{combo}/{file}_peak_seq_{type}.bed.gz", combo=combo, file=samplecond(PEAKSAMPLES, config), type=['sorted', 'sorted_unique']),
                    expand("PEAKS/{combo}/CONSENSUS/consensus_{type}.{ext}", combo=combo, type=['sorted', 'sorted_unique'], ext=['bed.gz', 'saf', 'gtf.gz', 'boolean.tsv.gz']),
                    expand("PEAKS/{combo}/IDR/idr_{type}_mqc.tsv", combo=combo, type=['sorted', 'sorted_unique'] if PEAKIDR else []),
                    expand("PEAKS/{combo}/peak_summary.tsv", combo=combo),
                    lambda wildcards: PEAKQCTARGETS if PEAKCHIPQC else []
    else:
        rule themall:
            input:  expand("TRACKS/PEAKS/{combo}/{file}_peak_{type}.fw.bw.trackdone", combo=combo, file=samplecond(PEAKSAMPLES, config), type=['sorted', 'sorted_unique', 'sorted_dedup', 'sorted_unique_dedup']),
                    expand("TRACKS/PEAKS/{combo}/{file}_peak_{type}.re.bw.trackdone", combo=combo, file=samplecond(PEAKSAMPLES, config), type=['sorted', 'sorted_unique', 'sorted_dedup', 'sorted_unique_dedup']),
                    expand("PEAKS/{combo}/{file}_peak_{type}.fw.bedg.gz", combo=combo, file=samplecond(PEAKSAMPLES, config), type=['sorted', 'sorted_unique', 'sorted_dedup', 'sorted_unique_dedup']),
                    expand("PEAKS/{combo}/{file}_peak_{type}.re.bedg.gz", combo=combo, file=samplecond(PEAKSAMPLES, config), type=['sorted', 'sorted_unique', 'sorted_dedup', 'sorted_unique_dedup']),
                    expand("PEAKS/{combo}/{file}_peak_{type}.bed.gz", combo=combo, file=samplecond(PEAKSAMPLES, config), type=['sorted', 'sorted_unique', 'sorted_dedup', 'sorted_unique_dedup']),
                    expand("PEAKS/{combo}/{file}_peak_seq_{type}.bed.gz", combo=combo, file=samplecond(PEAKSAMPLES, config), type=['sorted', 'sorted_unique', 'sorted_dedup', 'sorted_unique_dedup']),
                    expand("PEAKS/{combo}/CONSENSUS/consensus_{type}.{ext}", combo=combo, type=['sorted', 'sorted_unique', 'sorted_dedup', 'sorted_unique_dedup'], ext=['bed.gz', 'saf', 'gtf.gz', 'boolean.tsv.gz']),
                    expand("PEAKS/{combo}/IDR/idr_{type}_mqc.tsv", combo=combo, type=['sorted', 'sorted_unique', 'sorted_dedup', 'sorted_unique_dedup'] if PEAKIDR else []),
                    expand("PEAKS/{combo}/peak_summary.tsv", combo=combo),
                    lambda wildcards: PEAKQCTARGETS if PEAKCHIPQC else []

include: "manipulate_genome.smk"
include: "peakfilter.smk"
include: "peakconsensus.smk"
include: "peakidr.smk"
include: "peaksummary.smk"
include: "peakqc.smk"

# peaks are called on the filtered BAMs; the control is an input, so that it is filtered as well.
# The format (BAMPE for paired-end reads) is that of the sample, a run covers all conditions.
# The files MACS wrote in an earlier run are removed first, they are no declared outputs and
# would stop gzip or stay next to the new ones (narrowPeak next to broadPeak).
# A control without reads is like no control: the IP is called without -c. The log and the
# error stream of the job say so, and the summary of the run (peaksummary.smk) names the sample.
# What counts as "without reads" is what MACS counts for the format: with BAM any alignment
# of the file, with BAMPE the fragments, the first mates of proper pairs (samtools view -f 3
# -F 2956, see peaksummary.smk). MACS ends with an error on a BAMPE file without fragments
# (ZeroDivisionError), also if the file holds alignments; such an IP is not called and such a
# control is left out, as for a file without alignments, and the summary says the same.
# MACS that cannot build its model (too few paired peaks, a weak IP) ends with an error, and so
# does the rule: an empty peak file would hide that FINDPEAKS needs --nomodel --extsize <n>.
# The log and the error stream get a line that says so.
rule FindPeaks:
    input:  bam = expand("PEAKS/{combo}/FILTERED/{{file}}_mapped_{{type}}.bam", combo=combo),
            control = lambda wildcards: peak_control_bam(wildcards.file, wildcards.type, config, PEAKCONTROLPOOL, bamdir=PEAKFILTERDIR) or []
    output: peak = "PEAKS/{combo}/{file}_peak_{type}.bed.gz"
    log:    "LOGS/{combo}/{file}/PEAKS/macs3/findpeaks_macs_{type}.log"
    conda:  ""+PEAKENV+".yaml"
    container: "oras://jfallmann/monsda:"+PEAKENV+""
    threads: 1
    params: pairing = lambda wildcards: get_pairing(wildcards.file, wildcards.type, config, PEAKCONTROLPOOL, bamdir=PEAKFILTERDIR),
            ppara = lambda wildcards: tool_params(wildcards.file, None, config, "PEAKS", PEAKENV).get('OPTIONS', {}).get('FINDPEAKS', ""),
            peak = PEAKBIN,
            outdir = lambda wildcards, output: os.path.dirname(output.peak),
            outname = lambda wildcards: os.path.basename(wildcards.file)+'_peak_'+wildcards.type,
            peakext = lambda wildcards: 'broadPeak' if '--broad' in str(tool_params(wildcards.file, None, config, "PEAKS", PEAKENV).get('OPTIONS', {}).get('FINDPEAKS', "")).split() else 'narrowPeak',
            mapmode = lambda wildcards: peak_bam_format(wildcards.file, wildcards.type, config, PEAKENV, PEAKCONTROLPOOL)
    shell:  "export LC_ALL=C; export MACS3_NUM_THREADS={threads}; : > {log}; "
            "rm -f {params.outdir}/{params.outname}_peaks.* {params.outdir}/{params.outname}_summits.bed 2>> {log}; "
            "what=reads; counted=\"\"; note=\"\"; if [[ \"{params.mapmode}\" == BAMPE ]]; then what=fragments; counted=\"-f 3 -F 2956\"; note=\" of fragments (first mates of proper pairs, the format is BAMPE)\"; fi; "
            "first=$(samtools view $counted {input.bam} | head -c 1 | tr '\\0\\n' __) || [[ -n $first ]]; if [[ -n $first ]]; then "
            "control=\"{params.pairing}\"; "
            "if [[ -n \"{input.control}\" ]]; then cfirst=$(samtools view $counted {input.control} | head -c 1 | tr '\\0\\n' __) || [[ -n $cfirst ]]; if [[ -z $cfirst ]]; then "
            "echo \"WARNING: control {input.control} has no $what, calling {input.bam} WITHOUT control\" | tee -a {log} >&2; control=\"\"; fi; fi; "
            "if {params.peak} callpeak -t {input.bam} $control --outdir {params.outdir} -n {params.outname} -f {params.mapmode} {params.ppara} 2>> {log}; then "
            "gzip -f {params.outdir}/{params.outname}_peaks.{params.peakext} 2>> {log} "
            "&& ln -sfn {params.outname}_peaks.{params.peakext}.gz {output.peak} 2>> {log} || exit 1; "
            "else if grep -q 'Process for pairing-model is terminated' {log}; then "
            "echo \"ERROR: {params.peak} could not build its model for {input.bam}, too few paired peaks (see above). Set the fragment size with --nomodel --extsize <n> in the tool option FINDPEAKS\" | tee -a {log} >&2; fi; "
            "exit 1; fi; "
            "else gzip < /dev/null > {output.peak}; echo \"File {input.bam} empty\"\"$note\" >> {log}; fi"


rule AddSequenceToPeak:
    input:  pk = rules.FindPeaks.output.peak,
            fa = rules.UnzipGenome.output.fa,
            fai = rules.UnzipGenome.output.fai
    output: peak = "PEAKS/{combo}/{file}_peak_seq_{type}.bed.gz",
            pt = temp("PEAKS/{combo}/{file}_peak_chr_{type}.tmp"),
            ps = temp("PEAKS/{combo}/{file}_peak_seq_{type}.tmp")
    log:    "LOGS/{combo}/{file}/PEAKS/macs3/seq2peaks_{type}.log"
    conda:  "bedtools.yaml"
    container: "oras://jfallmann/monsda:bedtools"
    threads: 1
    params: bins=BINS,
            sortmem = get_sortmem
    shell:  "export LC_ALL=C; first=$(zcat {input.pk} | head -c 1 | tr '\\0\\n' __) || [[ -n $first ]]; if [[ -n $first ]] ;then python3 {params.bins}/Universal/PeakSequence.py prepare -b {input.pk} -f {input.fai} > {output.pt} 2> {log} && bedtools getfasta -fi {input.fa} -bed {output.pt} -name -tab -s -fo {output.ps} 2>> {log} && touch {output.ps} && python3 {params.bins}/Universal/PeakSequence.py merge -b {input.pk} -s {output.ps} 2>> {log} |sort --parallel={threads} -S {params.sortmem}G -T TMP -t$'\t' -k1,1 -k2,2n |gzip  > {output.peak}; else gzip < /dev/null > {output.peak} && touch {output.pt} {output.ps}; fi"  # NEED TO GET RID OF SPACES AND WHATEVER IN HEADER

if ANNOPEAK is not None:
    rule AnnotatePeak:
        input:  "PEAKS/{combo}/{file}_peak_seq_{type}.bed.gz"
        output: "PEAKS/{combo}/{file}_peak_anno_{type}.bed.gz"
        log:    "LOGS/{combo}/{file}/PEAKS/macs3/annotatepeaks_{type}.log"
        conda:  "perl.yaml"
        container: "oras://jfallmann/monsda:perl"
        threads: 1
        params: bins=BINS,
                anno = ANNOTATION
        shell:  "perl {params.bins}/Universal/AnnotateBed.pl -b {input} -a {params.anno} 2> {log} |gzip > {output}"

    rule PeakToBedg:
        input:  pk = "PEAKS/{combo}/{file}_peak_{type}.bed.gz",
                pa = rules.AnnotatePeak.output,
                sizes = expand("{ref}.chrom.sizes", ref=REFERENCE.replace('.fa.gz', '').replace('.fa.bgz', '').removesuffix('.fa'))
        output: fw = "PEAKS/{combo}/{file}_peak_{type}.fw.bedg.gz",
                re = "PEAKS/{combo}/{file}_peak_{type}.re.bedg.gz",
                tfw = temp("PEAKS/{combo}/{file}_peak_{type}.fw.tmp.gz"),
                tre = temp("PEAKS/{combo}/{file}_peak_{type}.re.tmp.gz"),
        log:    "LOGS/{combo}/{file}/PEAKS/macs3/peak2bedg_{type}.log"
        conda:  "perl.yaml"
        container: "oras://jfallmann/monsda:perl"
        threads: 1
        params: bins=BINS,
                sortmem = get_sortmem
        shell:  "perl {params.bins}/Universal/Bed2Bedgraph.pl -f {input.pk} -c {input.sizes} -p score -x {output.tfw} -y {output.tre} -a track 2>> {log} && zcat {output.tfw}|sort --parallel={threads} -S {params.sortmem}G -T TMP -t$'\t' -k1,1 -k2,2n  |gzip > {output.fw} 2>> {log} &&  zcat {output.tre}|sort --parallel={threads} -S {params.sortmem}G -T TMP -t$'\t' -k1,1 -k2,2n |gzip > {output.re} 2>> {log}"

else:
    rule PeakToBedg:
        input:  pk = "PEAKS/{combo}/{file}_peak_{type}.bed.gz",
                sizes = expand("{ref}.chrom.sizes", ref=REFERENCE.replace('.fa.gz', '').replace('.fa.bgz', '').removesuffix('.fa'))
        output: fw = "PEAKS/{combo}/{file}_peak_{type}.fw.bedg.gz",
                re = "PEAKS/{combo}/{file}_peak_{type}.re.bedg.gz",
                tfw = temp("PEAKS/{combo}/{file}_peak_{type}.fw.tmp.gz"),
                tre = temp("PEAKS/{combo}/{file}_peak_{type}.re.tmp.gz"),
        log:    "LOGS/{combo}/{file}/PEAKS/macs3/peak2bedg_{type}.log"
        conda:  "perl.yaml"
        container: "oras://jfallmann/monsda:perl"
        threads: 1
        params: bins=BINS,
                sortmem = get_sortmem
        shell:  "perl {params.bins}/Universal/Bed2Bedgraph.pl -f {input.pk} -c {input.sizes} -p score -x {output.tfw} -y {output.tre} -a track 2>> {log} && zcat {output.tfw}|sort --parallel={threads} -S {params.sortmem}G -T TMP -t$'\t' -k1,1 -k2,2n  |gzip > {output.fw} 2>> {log} &&  zcat {output.tre}|sort --parallel={threads} -S {params.sortmem}G -T TMP -t$'\t' -k1,1 -k2,2n |gzip > {output.re} 2>> {log}"

### This step normalized the bedg files for comparison in the browser
rule NormalizeBedg:
    input:  fw = rules.PeakToBedg.output.fw,
            re = rules.PeakToBedg.output.re
    output: fw = "PEAKS/{combo}/{file}_peak_{type}.fw.norm.bedg.gz",
            re = "PEAKS/{combo}/{file}_peak_{type}.re.norm.bedg.gz"
    log:    "LOGS/{combo}/{file}/PEAKS/macs3/ucscpeaknormalizebedgraph_{type}.log"
    conda:  "perl.yaml"
    container: "oras://jfallmann/monsda:perl"
    threads: 1
    params: sortmem = get_sortmem
    shell: "export LC_ALL=C; fwfirst=$(zcat {input.fw} | head -c 1 | tr '\\0\\n' __) || [[ -n $fwfirst ]]; refirst=$(zcat {input.re} | head -c 1 | tr '\\0\\n' __) || [[ -n $refirst ]]; if [[ -n $fwfirst ]] ;then zcat {input.fw} | scale=$(bc <<< \"scale=6;$(zcat {input.fw}|cut -f4|perl -wne '{{$x+=$_;}}END{{if ($x == 0){{$x=1}} print $x}}')/1000000\") perl -wlane '$sc=$ENV{{scale}};print join(\"\t\",@F[0..$#F-1]),\"\t\",$F[-1]/$sc' | sort --parallel={threads} -S {params.sortmem}G -T TMP -t$'\t' -k1,1 -k2,2n |gzip > {output.fw} 2> {log}; else gzip < /dev/null > {output.fw}; echo \"File {input.fw} empty\" >> {log}; fi && if [[ -n $refirst ]] ;then zcat {input.re} | scale=$(bc <<< \"scale=6;$(zcat {input.re}|cut -f4|perl -wne '{{$x+=$_;}}END{{if ($x == 0){{$x=1}} print $x}}')/1000000\") perl -wlane '$sc=$ENV{{scale}};print join(\"\t\",@F[0..$#F-1]),\"\t\",$F[-1]/$sc' | sort --parallel={threads} -S {params.sortmem}G -T TMP -t$'\t' -k1,1 -k2,2n |gzip > {output.re} 2> {log}; else gzip < /dev/null > {output.re}; echo \"File {input.re} empty\" >> {log}; fi"


### This step generates bigwig files for peaks which can then be copied to a web-browsable directory and uploaded to TRACKS via the track field
rule PeakToTRACKS:
    input:  fw = rules.NormalizeBedg.output.fw,
            re = rules.NormalizeBedg.output.re,
            sizes = expand("{ref}.chrom.sizes", ref=REFERENCE.replace('.fa.gz', '').replace('.fa.bgz', '').removesuffix('.fa'))
    output: fw = "TRACKS/PEAKS/{combo}/{file}_peak_{type}.fw.bw",
            re = "TRACKS/PEAKS/{combo}/{file}_peak_{type}.re.bw",
            tfw = temp("TRACKS/PEAKS/{combo}/{file}_{type}fw_tmp"),
            tre = temp("TRACKS/PEAKS/{combo}/{file}_{type}re_tmp")
    log:    "LOGS/{combo}/{file}/PEAKS/macs3/peak2ucsc_{type}.log"
    conda:  "ucsc.yaml"
    container: "oras://jfallmann/monsda:ucsc"
    threads: 1
    shell:  "export LC_ALL=C; fwfirst=$(zcat {input.fw} | head -c 1 | tr '\\0\\n' __) || [[ -n $fwfirst ]]; refirst=$(zcat {input.re} | head -c 1 | tr '\\0\\n' __) || [[ -n $refirst ]]; if [[ -n $fwfirst ]] ;then zcat {input.fw} > {output.tfw} && bedGraphToBigWig {output.tfw} {input.sizes} {output.fw} 2> {log}; else touch {output.tfw}; gzip < /dev/null > {output.fw}; echo \"File {input.fw} empty\" >> {log}; fi && if [[ -n $refirst ]] ;then zcat {input.re} > {output.tre} && bedGraphToBigWig {output.tre} {input.sizes} {output.re} 2>> {log}; else touch {output.tre}; gzip < /dev/null > {output.re}; echo \"File {input.re} empty\" >> {log}; fi"

# One hub for all conditions of the run. A single job writes it, with the samples in sorted
# order, so the hub files do not depend on the order in which the peaks were called.
PEAKTYPES = ['sorted', 'sorted_unique', 'sorted_dedup', 'sorted_unique_dedup'] if rundedup else ['sorted', 'sorted_unique']
PEAKHUB = peak_hub_id(PEAKPOOL, config)

rule GenerateTrack:
    input:  fw = expand(rules.PeakToTRACKS.output.fw, combo=combo, file=samplecond(PEAKSAMPLES, config), type=PEAKTYPES),
            re = expand(rules.PeakToTRACKS.output.re, combo=combo, file=samplecond(PEAKSAMPLES, config), type=PEAKTYPES)
    output: fw = expand("TRACKS/PEAKS/{combo}/{file}_peak_{type}.fw.bw.trackdone", combo=combo, file=samplecond(PEAKSAMPLES, config), type=PEAKTYPES),
            re = expand("TRACKS/PEAKS/{combo}/{file}_peak_{type}.re.bw.trackdone", combo=combo, file=samplecond(PEAKSAMPLES, config), type=PEAKTYPES),
            hub = expand("TRACKS/PEAKS/{combo}/{hubfile}.txt", combo=combo, hubfile=['trackdb', 'genomes', 'hub'])
    log:    expand("LOGS/{combo}/{file}/PEAKS/macs3/peaktrack_{type}.log", combo=combo, file=samplecond(PEAKSAMPLES, config), type=PEAKTYPES)
    conda:  "base.yaml"
    container: "oras://jfallmann/monsda:base"
    threads: 1
    params: calls = peak_track_calls(samplecond(PEAKSAMPLES, config), PEAKTYPES, combo, 'macs3', os.path.abspath(BINS), REFDIR, PEAKHUB)
    shell: "rm -f {output.hub}; {params.calls}"
