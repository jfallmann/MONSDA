from MONSDA.Params import peak_labels, peak_groups, peak_minreps

# Consensus peak set of the PEAKS step, included by the templates of the MACS tools, which
# set PEAKENV and PEAKSAMPLES. One set per BAM type from the peaks of the IP samples of all
# conditions of the sub-workflow; controls are not in PEAKSAMPLES and never part of it.
# The peaks of all samples are merged, a merged interval is kept if in at least one group
# min(minreps, size of the group) samples support it. Groups are the labels of
# SETTINGS.GROUPS as in the DE step, samples without a group form one group together.
# minreps comes from the tool option CONSENSUS ("minreps=3"), default 2.
# The columns of the boolean table are named by the label of the sample: its key with the
# condition, '/' and everything else but letters, digits and '_' replaced by '_'.
# Every IP sample is passed, also one without peaks: the size of its group counts.
PEAKIPS = sorted(set(samplecond(PEAKSAMPLES, config)))
PEAKLABELS = peak_labels(PEAKIPS)
PEAKGROUPS = [x.replace(',', '_') for x in peak_groups(PEAKIPS, config)]
PEAKMINREPS = peak_minreps(PEAKIPS, config, PEAKENV)

log.info('PEAKCONSENSUS: minreps '+str(PEAKMINREPS)+', samples and groups: '+str(list(zip(PEAKLABELS, PEAKGROUPS))))

rule PeakConsensus:
    input:  peaks = expand("PEAKS/{combo}/{file}_peak_{{type}}.bed.gz", combo=combo, file=PEAKIPS)
    output: bed = "PEAKS/{combo}/CONSENSUS/consensus_{type}.bed.gz",
            saf = "PEAKS/{combo}/CONSENSUS/consensus_{type}.saf",
            gtf = "PEAKS/{combo}/CONSENSUS/consensus_{type}.gtf.gz",
            tab = "PEAKS/{combo}/CONSENSUS/consensus_{type}.boolean.tsv.gz"
    log:    "LOGS/{combo}/PEAKS/"+PEAKENV+"/peakconsensus_{type}.log"
    conda:  "base.yaml"
    container: "oras://jfallmann/monsda:base"
    threads: 1
    params: bins = BINS,
            peaks = lambda wildcards, input: ','.join(input.peaks),
            samples = ','.join(PEAKLABELS),
            groups = ','.join(PEAKGROUPS),
            minreps = PEAKMINREPS,
            prefix = lambda wildcards, output: output.bed[:-len('.bed.gz')]
    shell:  "python3 {params.bins}/Analysis/PeakConsensus.py --peaks={params.peaks:q} --samples={params.samples:q} --groups={params.groups:q} --minreps {params.minreps} --prefix {params.prefix:q} 2> {log}"
