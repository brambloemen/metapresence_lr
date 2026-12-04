# Evaluation of all arms against the truth, plus a copy of the small result tables
# into the repository (benchmark/results/<run_name>/).


def all_parsed():
    return [p for fam in FAMILIES for sc in SCENARIOS for p in parsed_targets(fam, sc)]


def all_truth():
    return [p for fam in FAMILIES for p in truth_targets(fam)]


rule evaluate:
    input:
        parsed=all_parsed(),
        truth=all_truth(),
    output:
        expand(f"{W}/eval/{{f}}.tsv", f=["presence_default", "presence_calibrated", "pr_curves", "aupr",
                                          "recall_by_abundance", "abundance_error", "resources"]),
    params:
        calib=" ".join(f"{fam}='{FAM[fam]['calibration']}'" for fam in FAMILIES),
        extra=" ".join(f"{fam}={n}='{rx}'" for fam, d in config.get("extra_splits", {}).items() if fam in FAMILIES
                       for n, rx in d.items()),
    conda:
        env("eval")
    shell:
        "python3 {SCRIPTS}/evaluate.py --parsed {input.parsed} --truth {input.truth} --calibration {params.calib} "
        "--extra-split {params.extra} "
        "--parsed-root {W}/parsed --benchmarks {W}/benchmarks --outdir {W}/eval"


rule export_results:
    input:
        rules.evaluate.output,
        truth=all_truth(),
        genomes=[f"{W}/refdb/{fam}/{sc}/genomes.tsv" for fam in FAMILIES for sc in SCENARIOS if sc != "prod"],
    output:
        directory(f"results/{config.get('run_name', 'run')}"),
    params:
        mix=[f"{W}/data/microbench/{m}.composition.tsv" for m in MB.get("mixtures", [])] if MB else [],
    shell:
        """
        mkdir -p {output}/truth {output}/refdb
        cp {W}/eval/*.tsv {output}/
        for f in {input.truth}; do cp $f {output}/truth/; s=${{f%.tsv}}.summary.tsv; [ -e $s ] && cp $s {output}/truth/ || true; done
        for f in {input.genomes}; do d=$(basename $(dirname $(dirname $f)))_$(basename $(dirname $f)); cp $f {output}/refdb/$d.genomes.tsv; done
        for f in {params.mix}; do cp $f {output}/truth/; done
        """
