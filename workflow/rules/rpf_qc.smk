# The Ribo-seq QC panel, per experiment: from pitstop.smk's <sample>.human.qc.tsv
# (reads per read length, P-site region and 5' end phase), the footprint length
# distribution, the P-site region and the 5' end phase in the CDS, per read
# length, in the config qc_read_lengths window (wider than the counted
# read_lengths). In results/rpf_qc/<exp>/:
#   <exp>_rpf_qc.{pdf,png}  the three plots in a row, a line or dot per library
# The spike-in QC, all Ribo-seq libraries of the run in one, from pitstop.smk's
# <sample>.{human,yeast}.stats.tsv: per library the footprints pitstop counted
# (reads_assigned), human and spike-in, and the spike-in % of their sum. In
# results/rpf_qc/:
#   spike_in.tsv         experiment, sample, condition, rep, human, spike_in, spike_in_percent
#   spike_in.{pdf,png}   the footprints (log scale) and the spike-in %, a row per library

RPF_QC_DIR = f"{RESULTS_DIR}/rpf_qc"
RPF_QC_OUT = f"{RPF_QC_DIR}/{{exp}}"
RPF_QC_LOG = f"{LOG_DIR}/rpf_qc/{{exp}}"


def rpf_qc_tables(wc):
    """An experiment's pitstop qc tables, in samples.csv's order."""
    return expand(f"{PITSTOP_OUT}.human.qc.tsv", exp=wc.exp, sample=samples_of(wc.exp, "ribo"))


def rpf_qc_libraries(wc, input):
    """plot_rpf_qc.py's --lib arguments: per library its sample id, condition and qc table."""
    return " ".join(f"--lib {s} {SAMPLES.at[s, 'condition']} {qc}"
                    for s, qc in zip(samples_of(wc.exp, "ribo"), input.qc))


rule rpf_qc_plot:
    input:
        qc=rpf_qc_tables,
        script=workflow.source_path("../scripts/plot_rpf_qc.py"),
    output:
        pdf=f"{RPF_QC_OUT}/{{exp}}_rpf_qc.pdf",
        png=f"{RPF_QC_OUT}/{{exp}}_rpf_qc.png",
    wildcard_constraints:
        exp=EXPERIMENT_RE,
    params:
        lo=config["qc_read_lengths"][0],
        hi=config["qc_read_lengths"][1],
        libraries=rpf_qc_libraries,
    log:
        f"{RPF_QC_LOG}.log",
    conda:
        "../envs/rpf_qc.yaml"
    shell:
        "python {input.script} {output.pdf} {wildcards.exp} {params.lo} {params.hi} {params.libraries} > {log} 2>&1"


def spike_in_libraries(wc, input):
    """plot_spike_in.py's --lib arguments: per library its experiment, sample id, condition, rep and stats tables."""
    libs = [(exp, s) for exp in EXPERIMENT_NAMES for s in samples_of(exp, "ribo")]
    return " ".join(f"--lib {exp} {s} {SAMPLES.at[s, 'condition']} {SAMPLES.at[s, 'rep']} {human} {spike_in}"
                    for (exp, s), human, spike_in in zip(libs, input.human, input.spike_in))


rule spike_in_qc_plot:
    input:
        human=[f"{PITSTOP_DIR}/{exp}/{s}.human.stats.tsv" for exp in EXPERIMENT_NAMES for s in samples_of(exp, "ribo")],
        spike_in=[f"{PITSTOP_DIR}/{exp}/{s}.yeast.stats.tsv" for exp in EXPERIMENT_NAMES for s in samples_of(exp, "ribo")],
        script=workflow.source_path("../scripts/plot_spike_in.py"),
    output:
        tsv=f"{RPF_QC_DIR}/spike_in.tsv",
        pdf=f"{RPF_QC_DIR}/spike_in.pdf",
        png=f"{RPF_QC_DIR}/spike_in.png",
    params:
        libraries=spike_in_libraries,
    log:
        f"{LOG_DIR}/rpf_qc/spike_in.log",
    conda:
        "../envs/rpf_qc.yaml"
    shell:
        "python {input.script} {output.tsv} {output.pdf} {params.libraries} > {log} 2>&1"
