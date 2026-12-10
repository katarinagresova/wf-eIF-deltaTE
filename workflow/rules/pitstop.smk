# Ribo-seq quantification with pitstop quant (ribokit before 0.4.0;
# envs/pitstop.yaml pins its commit), per Ribo-seq library: P-site offsets
# from the reads on the human transcripts, then reads per human CDS, and per
# spike-in (yeast) CDS with the human offsets. Inputs: align.smk's split
# human / spike-in BAMs, the experiment's RNA-seq-filtered GTF (rnaseq.smk; an
# experiment without RNA-seq: the whole collapsed GTF), and the genome fastas
# and spike-in GTF of config references:. Only reads of config read_lengths
# count, the same window in every library; the read lengths of config
# qc_read_lengths (which contains read_lengths) get offsets and a qc.tsv
# region too, and change no count. In results/pitstop/<exp>/, per library and
# species (human, yeast):
#   <sample>.<species>.quant.tsv     reads and ritpm per CDS (Name Length
#                                    EffectiveLength ritpm NumReads)
#   <sample>.<species>.offsets.tsv   P-site offsets per read length (qc_read_lengths) and phase
#                                    (yeast: the human ones it used)
#   <sample>.<species>.ties.tsv      transcripts with identical CDSs, grouped
#   <sample>.<species>.stats.tsv     annotation, read and fit counts
#   <sample>.<species>.psites.tsv    read, Name (CDS), psite (0-based transcript position of the
#                                    P-site's first nt), length -- one row per alignment assigned
#                                    to a CDS
#   <sample>.<species>.qc.tsv        reads per read length, P-site region (5UTR, CDS, 3UTR; NA
#                                    outside qc_read_lengths) and 5' end phase in the CDS, every
#                                    read once (for QC plots)
# Later steps read the quants (PITSTOP_QUANT). pitstop fails by itself if its
# fit does not converge.

import re

for _key in ("read_lengths", "qc_read_lengths"):
    _w = config[_key]
    if not (isinstance(_w, list) and len(_w) == 2 and all(isinstance(x, int) for x in _w) and _w[0] <= _w[1]):
        raise ValueError(f"config {_key}: needs [lo, hi]; got {_w}")
_rl, _qrl = config["read_lengths"], config["qc_read_lengths"]
if _qrl[0] > _rl[0] or _qrl[1] < _rl[1]:
    raise ValueError(f"config qc_read_lengths {_qrl} must contain read_lengths {_rl}")

PITSTOP_DIR = f"{RESULTS_DIR}/pitstop"
PITSTOP_OUT = f"{PITSTOP_DIR}/{{exp}}/{{sample}}"
PITSTOP_QUANT = f"{PITSTOP_OUT}.{{species}}.quant.tsv"
PITSTOP_CONSTRAINTS = dict(
    exp=EXPERIMENT_RE,
    sample="|".join(map(re.escape, RIBO_SAMPLES)),
)
PITSTOP_LOG = f"{LOG_DIR}/pitstop/{{exp}}/{{sample}}"
PITSTOP_CMD = f"pitstop quant --read-lengths {_rl[0]}-{_rl[1]} --qc-read-lengths {_qrl[0]}-{_qrl[1]} "


def pitstop_human_gtf(wc):
    """The experiment's RNA-seq-filtered GTF; without RNA-seq there is no filter: the collapsed GTF."""
    return RNASEQ_GTF.format(exp=wc.exp) if wc.exp in RNA_EXPERIMENTS else COLLAPSED_GTF


rule pitstop_human_morfs:
    input:
        bam=f"{ALIGN_DIR}/split_bam/transcriptome/human/{{sample}}.bam",
        fasta=config["references"]["human_genome_fa"],
        gtf=pitstop_human_gtf,
    output:
        quant=f"{PITSTOP_OUT}.human.quant.tsv",
        offsets=f"{PITSTOP_OUT}.human.offsets.tsv",
        ties=f"{PITSTOP_OUT}.human.ties.tsv",
        stats=f"{PITSTOP_OUT}.human.stats.tsv",
        psites=f"{PITSTOP_OUT}.human.psites.tsv",
        qc=f"{PITSTOP_OUT}.human.qc.tsv",
    wildcard_constraints:
        **PITSTOP_CONSTRAINTS,
    params:
        prefix=f"{PITSTOP_OUT}.human",
    log:
        f"{PITSTOP_LOG}.human_morfs.log",
    conda:
        "../envs/pitstop.yaml"
    shell:
        PITSTOP_CMD + "--bam {input.bam} --gtf {input.gtf} --fasta {input.fasta} "
        "--out-prefix {params.prefix} > {log} 2>&1"


rule pitstop_yeast_morfs:
    input:
        bam=f"{ALIGN_DIR}/split_bam/transcriptome/spike_in/{{sample}}.bam",
        fasta=config["references"]["yeast_genome_fa"],
        gtf=config["references"]["yeast_gtf"],
        offsets=rules.pitstop_human_morfs.output.offsets,
    output:
        quant=f"{PITSTOP_OUT}.yeast.quant.tsv",
        offsets=f"{PITSTOP_OUT}.yeast.offsets.tsv",
        ties=f"{PITSTOP_OUT}.yeast.ties.tsv",
        stats=f"{PITSTOP_OUT}.yeast.stats.tsv",
        psites=f"{PITSTOP_OUT}.yeast.psites.tsv",
        qc=f"{PITSTOP_OUT}.yeast.qc.tsv",
    wildcard_constraints:
        **PITSTOP_CONSTRAINTS,
    params:
        prefix=f"{PITSTOP_OUT}.yeast",
    log:
        f"{PITSTOP_LOG}.yeast_morfs.log",
    conda:
        "../envs/pitstop.yaml"
    shell:
        PITSTOP_CMD + "--bam {input.bam} --gtf {input.gtf} --fasta {input.fasta} --offsets {input.offsets} "
        "--out-prefix {params.prefix} > {log} 2>&1"
