# Ground truth per sample.
#  microbench: competitive mapping against the panel of all truth genomes of the family
#  cami2_gut, cami3_gut : exact read origin from CAMISIM's reads_mapping.tsv.gz


def expected_species(sample):
    if sample in MONO:
        return [MONO[sample]["species_taxid"]]
    if sample in MIX:
        return [MONO[s]["species_taxid"] for s in MIX[sample]]
    comp = MOCKS[sample]["composition"]
    return sorted({r["species_taxid"] for r in read_tsv(os.path.join(CFG, "truth", f"{comp}.tsv"))})


rule truth_panel_map:
    input:
        fq=lambda wc: fastq(wc.sample),
        mmi=f"{W}/refdb/{{family}}/panel/minimap2.mmi",
    output:
        f"{W}/truth/{{family}}/{{sample}}.paf.gz",
    params:
        preset=lambda wc: preset(wc.family),
    threads: T
    resources:
        mem_mb=mem("minimap2", 12000),
    conda:
        env("minimap2")
    shell:
        "minimap2 -x {params.preset} -t {threads} -N 10 {input.mmi} {input.fq} 2> /dev/null | gzip -1 > {output}"


rule truth_microbench:
    input:
        paf=f"{W}/truth/microbench/{{sample}}.paf.gz",
        panel=f"{W}/refdb/microbench/panel/genomes.tsv",
        fq=lambda wc: fastq(wc.sample),
    output:
        f"{W}/truth/microbench/{{sample}}.tsv",
    params:
        expected=lambda wc: " ".join(expected_species(wc.sample)),
        amb=config.get("ambiguous_min_reads", 5),
    conda:
        env("eval")
    shell:
        "python3 {SCRIPTS}/truth_microbench.py --paf {input.paf} --panel {input.panel} --expected {params.expected} "
        "--sample {wildcards.sample} --fastq {input.fq} --ambiguous-min-reads {params.amb} --out {output}"


rule truth_cami:
    input:
        fq=lambda wc: fastq(f"{wc.cfam}_gut_{wc.i}"),
        mapping=f"{W}/data/{{cfam}}/{{cfam}}_gut_{{i}}.reads_mapping.tsv.gz",
        genomes=f"{W}/refdb/{{cfam}}_gut/truth_genomes.tsv",
    output:
        f"{W}/truth/{{cfam}}_gut/{{cfam}}_gut_{{i}}.tsv",
    wildcard_constraints:
        cfam="cami2|cami3",
        i="[0-9]+",
    conda:
        env("eval")
    shell:
        "python3 {SCRIPTS}/truth_cami.py --fastq {input.fq} --mapping {input.mapping} --truth-genomes {input.genomes} "
        "--sample {wildcards.cfam}_gut_{wildcards.i} --out {output}"


rule truth_custom:
    """User-supplied truth for the 'custom' family (e.g. CAMI III once its gold standard is public).
    The custom family has no truth genome set, so it only runs with scenario 'prod'."""
    input:
        lambda wc: CUSTOM["truth"][wc.sample],
    output:
        f"{W}/truth/custom/{{sample}}.tsv",
    shell:
        "cp {input} {output}"
