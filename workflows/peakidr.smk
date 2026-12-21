from MONSDA.Params import get_idr_pairs, peak_idr_names, peak_idr_filetype, peak_idr_options

# IDR between the replicates of the PEAKS step, included by the templates of the MACS tools,
# which set PEAKIDR, PEAKPOOL, PEAKCONTROLPOOL and PEAKENV. Opt-in with "IDR": true at the top
# level of PEAKS. An include is copied into the generated workflow as it is, so the condition
# is part of this file and not of the including template.
# Replicates are the IP samples of one group of SETTINGS.GROUPS, as for the consensus peak set.
# Every pair of a group is one idr call on the published peak files of the two samples, ranked
# by signal.value, with the tool option IDR as extra arguments. Controls and samples without a
# group are in no pair.
# {pair} is <group>/<a>_vs_<b> with the labels of the two samples, the result of a pair is
# PEAKS/{combo}/IDR/<group>/<a>_vs_<b>_{type}.idr.txt.gz, next to it the log that idr writes.
# idr stops if fewer than 20 peaks are left after merging the two samples. A pair with a sample
# of fewer than 20 peaks, or one that idr refuses for that reason, is skipped: a line in the
# log, an empty result and a row of zeros in the table. The same for a pair of one sample with
# narrow and one with broad peaks, idr takes one file type.
# One table per BAM type for MultiQC: pair, peaks tested (the peaks of the result) and peaks
# passing IDR 0.05. Column 5 of the result is the scaled IDR min(int(-125 log2 IDR), 1000),
# 540 and above is an IDR of at most 0.05.
# IDR is meant for narrow peaks called with a relaxed threshold (e.g. -p 1e-3 in FINDPEAKS),
# on stringent calls and on broad peaks the numbers are of limited use. It does not change the
# consensus peak set.
if PEAKIDR:
    PEAKIDRPAIRS = peak_idr_names(get_idr_pairs(PEAKPOOL, config, PEAKCONTROLPOOL))

    if PEAKIDRPAIRS:
        log.info('PEAKIDR: pairs: '+str(sorted(PEAKIDRPAIRS)))

        rule PeakIDR:
            input:  a = lambda wildcards: expand("PEAKS/{combo}/{file}_peak_{type}.bed.gz", combo=combo, file=PEAKIDRPAIRS[wildcards.pair][0], type=wildcards.type),
                    b = lambda wildcards: expand("PEAKS/{combo}/{file}_peak_{type}.bed.gz", combo=combo, file=PEAKIDRPAIRS[wildcards.pair][1], type=wildcards.type)
            output: idr = "PEAKS/{combo}/IDR/{pair}_{type}.idr.txt.gz",
                    ilog = "PEAKS/{combo}/IDR/{pair}_{type}.idr.log",
                    txt = temp("PEAKS/{combo}/IDR/{pair}_{type}.idr.txt")
            log:    "LOGS/{combo}/PEAKS/"+PEAKENV+"/IDR/{pair}_{type}.log"
            conda:  "idr.yaml"
            container: "oras://jfallmann/monsda:idr"
            threads: 1
            wildcard_constraints:
                    pair = '|'.join(re.escape(x) for x in sorted(PEAKIDRPAIRS, key=len, reverse=True)),
                    type = 'sorted|sorted_unique|sorted_dedup|sorted_unique_dedup'
            params: ptype = lambda wildcards: peak_idr_filetype(PEAKIDRPAIRS[wildcards.pair], config, PEAKENV),
                    opts = lambda wildcards: peak_idr_options(PEAKIDRPAIRS[wildcards.pair], config, PEAKENV)
            shell:  "export LC_ALL=C; na=$(zcat {input.a} | wc -l); nb=$(zcat {input.b} | wc -l); skip=\"\"; "
                    "echo \"IDR of {wildcards.pair}: $na peaks in {input.a}, $nb peaks in {input.b}\" > {log}; "
                    "if [[ -z \"{params.ptype}\" ]]; then skip=\"one sample has narrow and one has broad peaks\"; "
                    "elif [[ \"$na\" -lt 20 || \"$nb\" -lt 20 ]]; then skip=\"fewer than 20 peaks in a sample\"; "
                    "elif idr --samples {input.a} {input.b} --input-file-type {params.ptype} --rank signal.value --output-file {output.txt} --log-output-file {output.ilog} {params.opts} >> {log} 2>&1; then :; "
                    "elif grep -q \"at least 20 peaks\" {log}; then skip=\"fewer than 20 peaks left after merging the two samples\"; "
                    "else exit 1; fi; "
                    "if [[ -n \"$skip\" ]]; then echo \"IDR skipped for {wildcards.pair}: $skip\" | tee -a {output.ilog} >> {log}; : > {output.txt}; fi; "
                    "gzip -c {output.txt} > {output.idr}"

    else:
        log.warning('PEAKIDR: IDR is switched on, but no group of SETTINGS GROUPS has two IP samples, the tables stay empty')

    rule PeakIDRSummary:
        input:  idr = expand("PEAKS/{combo}/IDR/{pair}_{{type}}.idr.txt.gz", combo=combo, pair=sorted(PEAKIDRPAIRS))
        output: tab = "PEAKS/{combo}/IDR/idr_{type}_mqc.tsv"
        log:    "LOGS/{combo}/PEAKS/"+PEAKENV+"/peakidr_{type}.log"
        conda:  "base.yaml"
        container: "oras://jfallmann/monsda:base"
        threads: 1
        shell:  "export LC_ALL=C; "
                "printf '%s\\n' \"# id: 'peak_idr_{wildcards.type}'\" \"# section_name: 'IDR between replicates ({wildcards.type})'\" \"# description: 'Peaks of two replicates of one group that overlap (peaks tested) and those of them with an IDR of at most 0.05, peaks ranked by signal value.'\" \"# plot_type: 'table'\" > {output.tab} 2> {log}; "
                "printf 'pair\\tpeaks_tested\\tpeaks_passing_idr_0.05\\n' >> {output.tab}; "
                "for f in {input.idr}; do zcat \"$f\" | awk -v pair=\"$(basename \"$f\" _{wildcards.type}.idr.txt.gz)\" 'BEGIN{{n=0; k=0}} {{n++; if ($5 >= 540) k++}} END{{printf \"%s\\t%d\\t%d\\n\", pair, n, k}}' >> {output.tab} 2>> {log}; done"
