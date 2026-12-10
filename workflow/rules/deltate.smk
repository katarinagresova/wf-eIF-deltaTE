# The deltaTE model (Chothani et al. 2019), per experiment: DESeq2 on its
# Ribo-seq and RNA-seq libraries together, the change in translational
# efficiency being the interaction of condition (config conditions: reference
# -> treatment) and assay (RNA-seq -> Ribo-seq); each assay is also fitted
# alone. Inputs: pitstop.smk's quants (PITSTOP_QUANT: human for the model,
# yeast for the spike-in size factors) and rna_correction.smk's
# (RNA_CORRECTION_QUANT). Each library's assay and condition come from
# samples.csv. In results/deltaTE/<exp>/:
#   sampleTable.tsv, counts.tsv, length.tsv, spike_in_reads.tsv
#                                deltate_inputs.py: the libraries as DESeq2's
#                                input, the spike-in reads per Ribo-seq library
#   deseq_res_<model>.tsv        deseq2.R: deltaTE_<norm> (the change in TE),
#   plots/MAplot_diff_*.pdf      diffribo_<norm>, difftotal_autonorm
# <norm>: yeastnorm, the Ribo-seq size factors from the spike-in; autonorm,
# estimated within the Ribo-seq libraries (RNA-seq: autonorm only).
# A Ribo-seq-only experiment with both conditions (DIFFRIBO_EXPERIMENTS) gets
# the Ribo-seq model alone, diffribo_<norm>, from the same scripts, on every CDS
# pitstop counted (no RNA-seq, so no expression filter).

# [reference, treatment]
DELTATE_CONDITIONS = [config["conditions"]["reference"], config["conditions"]["treatment"]]


def _deltate_experiments(samples):
    """The experiments run with both conditions in both assays: only these get
    the deltaTE model (and a place in the master table); the others (e.g. the
    harringtonine experiments with plusAux only) are aligned and quantified
    only. A condition other than the two is an error. The scripts take each
    library's assay and condition from samples.csv, never from its name
    (wf-riboseq-align checks read_type and sample_id)."""
    run = samples[samples["experiment"].isin(EXPERIMENT_NAMES)]
    other = sorted(set(run["condition"]) - set(DELTATE_CONDITIONS))
    if other:
        raise ValueError(f"{config['samples']}: conditions {other}, config conditions are {DELTATE_CONDITIONS}")
    return [exp for exp in EXPERIMENT_NAMES
            if all(set(run.loc[(run["experiment"] == exp) & (run["read_type"] == t), "condition"])
                   == set(DELTATE_CONDITIONS) for t in ("ribo", "rna"))]


DELTATE_EXPERIMENTS = _deltate_experiments(SAMPLES)
# the deltaTE rules' {exp} constraint
DELTATE_RE = "|".join(map(re.escape, DELTATE_EXPERIMENTS))
# the experiments run without RNA-seq but with both conditions in the Ribo-seq:
# the Ribo-seq model alone (diffribo_deseq2); not in the master table
DIFFRIBO_EXPERIMENTS = [exp for exp in EXPERIMENT_NAMES if exp not in RNA_EXPERIMENTS
                        and set(SAMPLES.loc[samples_of(exp, "ribo"), "condition"]) == set(DELTATE_CONDITIONS)]
DIFFRIBO_RE = "|".join(map(re.escape, DIFFRIBO_EXPERIMENTS))


DELTATE_DIR = f"{RESULTS_DIR}/deltaTE"
DELTATE_OUT = f"{DELTATE_DIR}/{{exp}}"
DELTATE_LOG = f"{LOG_DIR}/deltaTE/{{exp}}"
# deseq2.R's models: deseq_res_<model>.tsv, plots/MAplot_diff_<plot>.pdf
DELTATE_MODELS = {"deltaTE_yeastnorm": "deltaTE_yeastnorm", "deltaTE_autonorm": "deltaTE_autonorm",
                  "diffribo_yeastnorm": "ribo_yeastnorm", "diffribo_autonorm": "ribo_autonorm",
                  "difftotal_autonorm": "total_autonorm"}
DIFFRIBO_MODELS = ["diffribo_yeastnorm", "diffribo_autonorm"]


def deltate_quants(path, read_type, **wildcards):
    """An experiment's quants of one read type, in samples.csv's order."""
    return lambda wc: expand(path, exp=wc.exp, sample=samples_of(wc.exp, read_type), **wildcards)


def deltate_libraries(wc, input):
    """deltate_inputs.py's --ribo / --rna arguments: per library its sample id,
    condition and quant(s)."""
    args = [x for s, human, yeast in zip(samples_of(wc.exp, "ribo"), input.human, input.yeast)
            for x in ("--ribo", s, SAMPLES.at[s, "condition"], human, yeast)]
    args += [x for s, quant in zip(samples_of(wc.exp, "rna"), input.rna)
             for x in ("--rna", s, SAMPLES.at[s, "condition"], quant)]
    return " ".join(args)


rule deltate_inputs:
    input:
        human=deltate_quants(PITSTOP_QUANT, "ribo", species="human"),
        yeast=deltate_quants(PITSTOP_QUANT, "ribo", species="yeast"),
        rna=deltate_quants(RNA_CORRECTION_QUANT, "rna"),
        script=workflow.source_path("../scripts/deltate_inputs.py"),
    output:
        [f"{DELTATE_OUT}/{x}.tsv" for x in ("sampleTable", "counts", "length", "spike_in_reads")],
    wildcard_constraints:
        exp="|".join(map(re.escape, DELTATE_EXPERIMENTS + DIFFRIBO_EXPERIMENTS)),
    params:
        dir=DELTATE_OUT,
        libraries=deltate_libraries,
    log:
        f"{DELTATE_LOG}.inputs.log",
    conda:
        "../envs/python.yaml"
    shell:
        "python {input.script} {params.dir} {params.libraries} > {log} 2>&1"


rule deltate_deseq2:
    input:
        tables=rules.deltate_inputs.output,
        script=workflow.source_path("../scripts/deseq2.R"),
    output:
        results=[f"{DELTATE_OUT}/deseq_res_{model}.tsv" for model in DELTATE_MODELS],
        plots=[f"{DELTATE_OUT}/plots/MAplot_diff_{plot}.pdf" for plot in DELTATE_MODELS.values()],
    wildcard_constraints:
        exp=DELTATE_RE,
    params:
        dir=DELTATE_OUT,
        conditions=" ".join(DELTATE_CONDITIONS),
    log:
        f"{DELTATE_LOG}.deseq2.log",
    conda:
        "../envs/deseq2.yaml"
    shell:
        "Rscript --no-environ {input.script} {params.dir} {params.conditions} > {log} 2>&1"


# deseq2.R on a Ribo-seq-only experiment: the Ribo-seq models only
rule diffribo_deseq2:
    input:
        tables=rules.deltate_inputs.output,
        script=workflow.source_path("../scripts/deseq2.R"),
    output:
        results=[f"{DELTATE_OUT}/deseq_res_{model}.tsv" for model in DIFFRIBO_MODELS],
        plots=[f"{DELTATE_OUT}/plots/MAplot_diff_{DELTATE_MODELS[model]}.pdf" for model in DIFFRIBO_MODELS],
    wildcard_constraints:
        exp=DIFFRIBO_RE,
    params:
        dir=DELTATE_OUT,
        conditions=" ".join(DELTATE_CONDITIONS),
    log:
        f"{DELTATE_LOG}.deseq2.log",
    conda:
        "../envs/deseq2.yaml"
    shell:
        "Rscript --no-environ {input.script} {params.dir} {params.conditions} > {log} 2>&1"
