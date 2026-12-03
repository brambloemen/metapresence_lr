# Production databases (HPC, scenario "prod"): every tool runs on its own published database.
# Metapresence uses one representative genome per species extracted from the KAPTAIN KMA database,
# so Metapresence and KAPTAIN search identical sequences. Large downloads are local rules (head node);
# set production.<tool>.path to reuse a database that is already on the cluster.
localrules: prod_kaptain_download, prod_kraken2_download, prod_sylph_download, prod_gtdb_metadata, prod_metabuli_download


def _prod(tool, key, default=None):
    return PRODCFG.get(tool, {}).get(key, default)


def _link_or_fetch(tool, fetch_cmd):
    """Shell snippet: symlink an existing DB directory (production.<tool>.path) or run the download."""
    path = _prod(tool, "path")
    if path:
        return f'for f in {path}/*; do ln -sfn "$f" "$d/"; done'
    return fetch_cmd


rule prod_kaptain_download:
    output:
        name=f"{PROD}/kaptain/kma_db.name",
        lookup=f"{PROD}/kaptain/kma_db_lookup.tsv",
    params:
        fetch=lambda wc: _link_or_fetch("kaptain",
            f"curl -sS --fail --retry 5 -C - -o $d/kma_db.tar.gz {_prod('kaptain', 'db_url', 'https://zenodo.org/records/17435876/files/kma_db.tar.gz')} && "
            f"tar -xzf $d/kma_db.tar.gz -C $d && rm $d/kma_db.tar.gz && "
            f"curl -sS --fail --retry 5 -o $d/kma_db_lookup.tsv {_prod('kaptain', 'lookup_url', 'https://zenodo.org/records/17435876/files/kma_db_lookup.tsv')}"),
    conda:
        env("data")
    shell:
        """
        d=$(dirname {output.name}); mkdir -p $d
        {params.fetch}
        # normalise the KMA prefix to kma_db.* whatever the tarball's layout
        n=$(find -L $d -name '*.name' ! -path '*/kma_db.name' | head -1)
        if [ ! -e $d/kma_db.name ] && [ -n "$n" ]; then p=${{n%.name}}; for f in $p.*; do ln -sfn $f $d/kma_db.${{f##*.}}; done; fi
        [ -e {output.lookup} ] || ln -sfn $(find -L $d -name '*lookup*.tsv' | head -1) {output.lookup}
        test -e {output.name}
        """


rule prod_kaptain_tables:
    input:
        lookup=f"{PROD}/kaptain/kma_db_lookup.tsv",
        tax=f"{TAXDUMP}/nodes.dmp",
    output:
        genomes=f"{PROD}/kaptain/genomes.tsv",
        reps=f"{PROD}/metapresence/representatives.txt",
    resources:
        mem_mb=16000,
    conda:
        env("eval")
    shell:
        "python3 {SCRIPTS}/production_tables.py kaptain --taxdump {TAXDUMP} --lookup {input.lookup} "
        "--representatives {output.reps} --out {output.genomes}"


rule prod_metapresence_reference:
    input:
        name=f"{PROD}/kaptain/kma_db.name",
        lookup=f"{PROD}/kaptain/kma_db_lookup.tsv",
        reps=f"{PROD}/metapresence/representatives.txt",
        genomes=f"{PROD}/kaptain/genomes.tsv",
    output:
        fa=f"{PROD}/metapresence/all.fa",
        bins=f"{PROD}/metapresence/bins.tsv",
        genomes=f"{PROD}/metapresence/genomes.tsv",
    resources:
        mem_mb=32000,
        runtime=1440,
    conda:
        env("kaptain")
    shell:
        """
        python3 {SCRIPTS}/kma_extract_genomes.py --kma-db $(dirname {input.name})/kma_db --lookup {input.lookup} \
          --representatives {input.reps} --out-fasta {output.fa} --out-bins {output.bins}
        cp {input.genomes} {output.genomes}
        """


rule prod_minimap2_index:
    input:
        f"{PROD}/metapresence/all.fa",
    output:
        f"{PROD}/metapresence/minimap2.mmi",
    params:
        preset=config.get("production_index_preset", "map-ont"),
        split=_prod("metapresence", "index_batch", "32G"),
    threads: T
    resources:
        mem_mb=mem("minimap2_index_prod", 120000),
        runtime=2880,
    benchmark:
        f"{W}/benchmarks/build/production/minimap2.tsv"
    conda:
        env("minimap2")
    shell:
        "minimap2 -x {params.preset} -I {params.split} -t {threads} -d {output} {input}"


rule prod_kraken2_download:
    output:
        f"{PROD}/kraken2/hash.k2d",
    params:
        fetch=lambda wc: _link_or_fetch("kraken2",
            f"curl -sS --fail --retry 5 {_prod('kraken2', 'url', 'https://genome-idx.s3.amazonaws.com/kraken/k2_pluspf_20261022.tar.gz')} | tar -xzf - -C $d"),
    conda:
        env("data")
    shell:
        """
        d=$(dirname {output}); mkdir -p $d
        {params.fetch}
        test -e {output}
        """


rule prod_sylph_download:
    output:
        f"{PROD}/sylph/{{db}}",
    wildcard_constraints:
        db=r"[^/]+\.syldb",
    params:
        url=lambda wc: [u for u in _prod("sylph", "urls", []) if u.endswith("/" + wc.db)][0],
        path=_prod("sylph", "path", ""),
    conda:
        env("data")
    shell:
        """
        if [ -n "{params.path}" ] && [ -e {params.path}/{wildcards.db} ]; then ln -sfn {params.path}/{wildcards.db} {output};
        else curl -sS --fail --retry 5 -o {output} {params.url}; fi
        """


rule prod_gtdb_metadata:
    output:
        f"{PROD}/sylph/meta/{{f}}",
    params:
        url=lambda wc: [u for u in _prod("sylph", "gtdb_metadata_urls", []) if u.endswith("/" + wc.f)][0],
    conda:
        env("data")
    shell:
        "curl -sS --fail --retry 5 -o {output} {params.url}"


rule prod_sylph_tables:
    input:
        meta=[f"{PROD}/sylph/meta/{os.path.basename(u)}" for u in _prod("sylph", "gtdb_metadata_urls", [])],
        summaries=SUMMARIES,
        tax=f"{TAXDUMP}/nodes.dmp",
    output:
        f"{PROD}/sylph/genomes.tsv",
    resources:
        mem_mb=16000,
    conda:
        env("eval")
    shell:
        "python3 {SCRIPTS}/production_tables.py sylph --taxdump {TAXDUMP} --gtdb-metadata {input.meta} "
        "--assembly-summaries {input.summaries} --out {output}"


rule prod_metabuli_download:
    output:
        f"{PROD}/metabuli/db.done",
    params:
        fetch=lambda wc: _link_or_fetch("metabuli",
            f"curl -sS --fail --retry 5 {_prod('metabuli', 'url', '')} | tar -xzf - -C $d --strip-components=1"),
    conda:
        env("data")
    shell:
        """
        d=$(dirname {output}); mkdir -p $d
        {params.fetch}
        touch {output}
        """
