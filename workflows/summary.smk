outdir = "REPORTS/SUMMARY"
logdir = "LOGS/REPORTS/SUMMARY/SUMMARY/summary"

# The snippets the analyses have written for the combinations of the config, those that are
# there when this workflow starts: an analysis without a snippet stops nothing
snippets = sorted({x for combi in config.get('SUMMARYCOMBOS') or [''] for x in glob.glob(os.path.join(outdir, 'RmdSnippets', combi, '*.Rmd'))})
# the figures they show are part of the report, a changed one is a new report
figures = sorted({json.loads(x) for snippet in snippets for x in re.findall(r'(?m)^show_figure\((".+")\)$', open(snippet).read())})
missing = [x for x in figures if not os.path.isfile(x)]
if missing:
    sys.exit('ERROR: figures of the summary report are missing: ' + ', '.join(missing))
# { and < have a meaning in a file name of Snakemake: such a figure is shown, but it is no input
figures = [x for x in figures if not re.search('[{<]', x)]

rule themall:
    input:  os.path.join(outdir, 'SUMMARY.html')

rule assemble_rmd:
    input:  snippets
    output: os.path.join(outdir, 'summary.Rmd')
    log:    os.path.join(logdir, 'assemble_rmd.log')
    params: bins = BINS
    shell:  "python3 {params.bins}/Analysis/SummaryReport.py --snippets {input} --output {output} 2> {log}"

rule make_rmd:
    input:  rmd = rules.assemble_rmd.output,
            figs = figures
    output: rules.themall.input
    log:    os.path.join(logdir, 'make_rmd.log')
    conda:  "summary.yaml"
    container: "oras://jfallmann/monsda:summary"
    params: root = os.path.abspath(os.curdir)
    shell:  "Rscript --vanilla -e \"rmarkdown::render('{input.rmd}', params=list(root='{params.root}'), output_file='SUMMARY.html', quiet=TRUE)\" 2> {log}"
