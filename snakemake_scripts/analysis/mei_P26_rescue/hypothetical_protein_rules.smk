# ---------------------------------------------------------------------------
# Hypothetical wMel proteins that are up in MeiP26 ovaries, added 2026-11-20
#   20_hypo_select.py   significant-up hypothetical loci (+ robustness flags) -> hits.tsv/.faa
#   InterProScan, eggNOG-mapper   sequence annotation, whole wMel proteome (cheap, reusable)
#   ColabFold + Foldseek          structure and structural homology, hits only
#   21_hypo_context.py  neighbouring genes, mobile-element / co-up neighbours
#   23_hypo_t4seeker.py T4Seeker T4SE score for the whole wMel proteome (scaler is fit on the input set)
#   25-26_hypo_af_*.py  ColabFold complexes for one focus protein (homodimer, T4SS/IS/host partners,
#                       shuffled and unrelated controls) -> hypo_af_all (GPU, not in hypo_all)
#   22_hypo_merge.py    one evidence table (also pulls rescue_secretion's class and euk_domain,
#                       C-terminal charge features and external T4SE predictor tables)
#
# snakemake --executor slurm --default-resources slurm_partition=medium -j 4 hypo_all
#
# Tools that need data or GPUs are set in config.yaml (hypo_* keys); a rule with
# an unset path stops with a message saying which key to fill.
# ---------------------------------------------------------------------------
HYPO_DIR = f"{RESCUE_DIR}/hypothetical"
HYPO_ENV = config.get("hypo_env", "/private/groups/russelllab/jodie/miniforge3/envs/hypo")
FOLDSEEK_DBS = config.get("hypo_foldseek_dbs") or {}
T4SE_TABLES = dict(config.get("hypo_t4se_tables") or {})
if config.get("t4seeker_dir"):
    T4SE_TABLES["t4seeker"] = f"{HYPO_DIR}/t4seeker/t4seeker_wmel.tsv"
CONDA_SH = "source /private/groups/russelllab/jodie/miniforge3/etc/profile.d/conda.sh"

rule hypo_all:
    input:
        f"{HYPO_DIR}/hypothetical_evidence.tsv",
        f"{HYPO_DIR}/hits_cds.fna",

# wMel proteome keyed by locus tag (headers cut to the locus tag so the annotation
# tools return it unchanged).
rule hypo_proteome_faa:
    output: f"{HYPO_DIR}/wmel_proteome.faa"
    params: gtf = WMEL_GFF, faa = WMEL_FAA, de_dir = RESCUE_DIR, outdir = HYPO_DIR
    log: "logs/rescue/hypo_proteome_faa.log"
    resources: slurm_partition = "medium", mem_mb = 4000, runtime = hms_to_minutes("0:10:00")
    shell:
        """
        exec > {log} 2>&1
        {CONDA_SH}
        conda activate {SCANPY_ENV}
        {SCANPY_ENV}/bin/python {RESCUE_SCRIPTS}/11_wolbachia_secretion.py \\
            --gtf {params.gtf} --de_dir {params.de_dir} --outdir {params.outdir} \\
            --proteins {params.faa} --write_faa {output}.tmp
        sed '/^>/ s/|.*//' {output}.tmp > {output} && rm {output}.tmp
        """

rule hypo_select:
    input:
        de = rules.rescue_de.output.wmel,
        checked = rules.rescue_wolbachia_followup.output[2],
        faa = rules.hypo_proteome_faa.output,
    output:
        hits = f"{HYPO_DIR}/hits.tsv",
        by_tissue = f"{HYPO_DIR}/hits_by_tissue.tsv",
        up = f"{HYPO_DIR}/up_loci.txt",
        faa = f"{HYPO_DIR}/hits.faa",
    params:
        outdir = HYPO_DIR, contrast = config.get("hypo_contrast", "MeiP26_vs_OreR"),
        fdr = config.get("hypo_fdr", 0.05),
        regex = config.get("hypo_product_regex", "hypothetical|DUF|uncharacteri[sz]ed"),
    log: "logs/rescue/hypo_select.log"
    resources: slurm_partition = "medium", mem_mb = 4000, runtime = hms_to_minutes("0:10:00")
    shell:
        """
        exec > {log} 2>&1
        {CONDA_SH}
        conda activate {SCANPY_ENV}
        {SCANPY_ENV}/bin/python {RESCUE_SCRIPTS}/20_hypo_select.py \\
            --de {input.de} --checked {input.checked} --proteome_faa {input.faa} \\
            --outdir {params.outdir} --contrast {params.contrast} --fdr {params.fdr} \\
            --regex "{params.regex}"
        """

rule hypo_interproscan:
    input: rules.hypo_proteome_faa.output
    output: f"{HYPO_DIR}/interproscan/wmel_proteome.tsv"
    params:
        ipr = config.get("interproscan_dir", ""),
        apps = f"--applications {config['interproscan_apps']}" if config.get("interproscan_apps") else "",
        tmp = f"{HYPO_DIR}/interproscan/tmp",
    threads: 16
    log: "logs/rescue/hypo_interproscan.log"
    resources: slurm_partition = "medium", mem_mb = 32000, runtime = hms_to_minutes("4:00:00")
    shell:
        """
        exec > {log} 2>&1
        if [ -z "{params.ipr}" ]; then echo "ERROR: set interproscan_dir in config.yaml"; exit 1; fi
        mkdir -p {params.tmp}
        {params.ipr}/interproscan.sh -i {input} -f tsv -o {output} -dp \\
            -cpu {threads} -T {params.tmp} {params.apps}
        """

rule hypo_eggnog:
    input: rules.hypo_proteome_faa.output
    output: f"{HYPO_DIR}/eggnog/wmel.emapper.annotations"
    params: data = config.get("eggnog_data_dir", ""), outdir = f"{HYPO_DIR}/eggnog"
    threads: 16
    log: "logs/rescue/hypo_eggnog.log"
    resources: slurm_partition = "medium", mem_mb = 32000, runtime = hms_to_minutes("2:00:00")
    shell:
        """
        exec > {log} 2>&1
        if [ -z "{params.data}" ]; then echo "ERROR: set eggnog_data_dir in config.yaml"; exit 1; fi
        {CONDA_SH}
        conda activate {HYPO_ENV}
        emapper.py -i {input} --itype proteins -o wmel --output_dir {params.outdir} \\
            --data_dir {params.data} --cpu {threads} --override
        """

# Hits only (a handful of proteins). Rank-1 model per protein is copied to
# <id>.pdb and its scores to <id>.json so Foldseek and the merge see clean names.
rule hypo_colabfold:
    input: rules.hypo_select.output.faa
    output:
        pdb = directory(f"{HYPO_DIR}/colabfold/rank1_pdb"),
        scores = directory(f"{HYPO_DIR}/colabfold/rank1_scores"),
    params:
        bin = config.get("colabfold_bin", "colabfold_batch"),
        extra = config.get("colabfold_extra", ""),
        raw = f"{HYPO_DIR}/colabfold/raw",
    log: "logs/rescue/hypo_colabfold.log"
    resources:
        slurm_partition = config.get("colabfold_partition", "gpu"),
        slurm_extra = "'--gres=gpu:1'",
        mem_mb = 64000, runtime = hms_to_minutes("4:00:00")
    shell:
        """
        exec > {log} 2>&1
        mkdir -p {output.pdb} {output.scores} {params.raw}
        if [ -s {input} ]; then
            {params.bin} {params.extra} {input} {params.raw}
            for f in {params.raw}/*_unrelaxed_rank_001_*.pdb; do
                id=$(basename $f | sed 's/_unrelaxed_rank_001.*//')
                cp $f {output.pdb}/$id.pdb
                cp {params.raw}/${{id}}_scores_rank_001_*.json {output.scores}/$id.json
            done
        else
            echo "no hit proteins, nothing to fold"
        fi
        """

# Pre-build each database once: foldseek databases PDB / Alphafold/Swiss-Prot / Alphafold/Proteome.
# Permissive by default (config hypo_foldseek_evalue / hypo_foldseek_sens): weak hits are kept and
# judged by prob and alntmscore in the merged table. --alignment-type 1 (3Di+AA with TM-align)
# is what fills alntmscore.
rule hypo_foldseek:
    input: rules.hypo_colabfold.output.pdb
    output: f"{HYPO_DIR}/foldseek/{{db}}.m8"
    params:
        db = lambda wc: FOLDSEEK_DBS[wc.db],
        tmp = f"{HYPO_DIR}/foldseek/tmp_{{db}}",
        evalue = config.get("hypo_foldseek_evalue", 10),
        sens = config.get("hypo_foldseek_sens", 9.5),
        maxseqs = config.get("hypo_foldseek_max_seqs", 1000),
    threads: 16
    log: "logs/rescue/hypo_foldseek_{db}.log"
    resources: slurm_partition = "medium", mem_mb = 64000, runtime = hms_to_minutes("2:00:00")
    shell:
        """
        exec > {log} 2>&1
        {CONDA_SH}
        conda activate {HYPO_ENV}
        if ls {input}/*.pdb >/dev/null 2>&1; then
            rm -rf {params.tmp}
            foldseek easy-search {input} {params.db} {output} {params.tmp} \\
                -e {params.evalue} -s {params.sens} --max-seqs {params.maxseqs} \\
                --alignment-type 1 --threads {threads} \\
                --format-output "query,target,fident,alnlen,evalue,bits,alntmscore,prob,theader"
        else
            : > {output}
        fi
        """

# T4Seeker (Li lab, github.com/lijingtju/T4Seeker): clone it, set t4seeker_dir / t4seeker_env.
# Runs on the WHOLE proteome because its feature scaler is fit on the input set. Scores are
# uncalibrated (~40% of wMel is called Y at 0.5), so read p_t4se_pctile, not the Y/N call.
rule hypo_t4seeker:
    input: rules.hypo_proteome_faa.output
    output: f"{HYPO_DIR}/t4seeker/t4seeker_wmel.tsv"
    params:
        repo = config.get("t4seeker_dir", ""),
        env = config.get("t4seeker_env", HYPO_ENV),
    threads: 8
    log: "logs/rescue/hypo_t4seeker.log"
    resources: slurm_partition = "medium", mem_mb = 32000, runtime = hms_to_minutes("1:00:00")
    shell:
        """
        exec > {log} 2>&1
        if [ -z "{params.repo}" ]; then echo "ERROR: set t4seeker_dir in config.yaml"; exit 1; fi
        {CONDA_SH}
        conda activate {params.env}
        export OMP_NUM_THREADS={threads}
        python {RESCUE_SCRIPTS}/23_hypo_t4seeker.py --repo {params.repo} --fasta {input} --out {output}
        """

# Nucleotide CDS (strand-corrected, with stop) for the hits and for the whole wMel proteome.
rule hypo_cds_fna:
    input:
        hits = rules.hypo_select.output.hits,
    output:
        hits = f"{HYPO_DIR}/hits_cds.fna",
        allcds = f"{HYPO_DIR}/wmel_cds.fna",
    params: gtf = WMEL_GFF, genome = config["wmel_genome"]
    log: "logs/rescue/hypo_cds_fna.log"
    resources: slurm_partition = "medium", mem_mb = 4000, runtime = hms_to_minutes("0:10:00")
    shell:
        """
        exec > {log} 2>&1
        {CONDA_SH}
        conda activate {SCANPY_ENV}
        {SCANPY_ENV}/bin/python {RESCUE_SCRIPTS}/24_hypo_cds_fna.py --gtf {params.gtf} \\
            --genome {params.genome} --loci {input.hits} --out {output.hits}
        {SCANPY_ENV}/bin/python {RESCUE_SCRIPTS}/24_hypo_cds_fna.py --gtf {params.gtf} \\
            --genome {params.genome} --out {output.allcds}
        """

rule hypo_context:
    input:
        hits = rules.hypo_select.output.hits,
        up = rules.hypo_select.output.up,
    output: f"{HYPO_DIR}/hits_context.tsv"
    params: gtf = WMEL_GFF, window = config.get("hypo_context_window", 5)
    log: "logs/rescue/hypo_context.log"
    resources: slurm_partition = "medium", mem_mb = 4000, runtime = hms_to_minutes("0:10:00")
    shell:
        """
        exec > {log} 2>&1
        {CONDA_SH}
        conda activate {SCANPY_ENV}
        {SCANPY_ENV}/bin/python {RESCUE_SCRIPTS}/21_hypo_context.py --gtf {params.gtf} \\
            --hits {input.hits} --up_loci {input.up} --window {params.window} --out {output}
        """

rule hypo_merge:
    input:
        hits = rules.hypo_select.output.hits,
        secretion = rules.rescue_secretion.output.all_loci,
        interpro = rules.hypo_interproscan.output,
        eggnog = rules.hypo_eggnog.output,
        scores = rules.hypo_colabfold.output.scores,
        context = rules.hypo_context.output,
        foldseek = expand(f"{HYPO_DIR}/foldseek/{{db}}.m8", db=list(FOLDSEEK_DBS)),
        proteome = rules.hypo_proteome_faa.output,
        t4se = list(T4SE_TABLES.values()),
    output: f"{HYPO_DIR}/hypothetical_evidence.tsv"
    params:
        fs = " ".join(f"{db}={HYPO_DIR}/foldseek/{db}.m8" for db in FOLDSEEK_DBS),
        t4se = " ".join(f"{k}={v}" for k, v in T4SE_TABLES.items()),
    log: "logs/rescue/hypo_merge.log"
    resources: slurm_partition = "medium", mem_mb = 4000, runtime = hms_to_minutes("0:10:00")
    shell:
        """
        exec > {log} 2>&1
        {CONDA_SH}
        conda activate {SCANPY_ENV}
        {SCANPY_ENV}/bin/python {RESCUE_SCRIPTS}/22_hypo_merge.py --hits {input.hits} \\
            --secretion {input.secretion} --interpro {input.interpro} --eggnog {input.eggnog} \\
            --scores_dir {input.scores} --context {input.context} \\
            --foldseek {params.fs} --t4se {params.t4se} \\
            --proteome_faa {input.proteome} --out {output}
        """


# ---------------------------------------------------------------------------
# AlphaFold complexes for one focus protein (target: hypo_af_all; runs on GPU)
#   homodimer, T4SS (VirD4/VirB) and mobile-element-neighbour partners, optional host
#   proteins (hypo_af_host_fasta), each with a shuffled control, plus unrelated wMel proteins.
#   Output: alphafold_complexes/complex_scores.tsv. Re-running resumes: ColabFold skips
#   finished complexes. Only the focus's own monomer model is needed from earlier rules.
# ---------------------------------------------------------------------------
AF_FOCUS = config.get("hypo_af_focus", "WD_RS04565")
AF_DIR = f"{HYPO_DIR}/alphafold_complexes"

rule hypo_af_all:
    input:
        f"{AF_DIR}/complex_scores.tsv",
        f"{AF_DIR}/monomer_plddt.tsv",

rule hypo_af_build:
    input:
        faa = rules.hypo_proteome_faa.output,
        context = rules.hypo_context.output,
    output:
        fasta = f"{AF_DIR}/complexes.fasta",
        manifest = f"{AF_DIR}/manifest.tsv",
    params:
        gtf = WMEL_GFF, focus = AF_FOCUS,
        regex = config.get("hypo_af_partner_regex", "VirD4|VirB|type IV secretion|type IV coupling"),
        extra = ",".join(config.get("hypo_af_extra_partners") or []),
        host = f"--host_fasta {config['hypo_af_host_fasta']}" if config.get("hypo_af_host_fasta") else "",
        n_unrel = config.get("hypo_af_n_unrelated", 5),
    log: "logs/rescue/hypo_af_build.log"
    resources: slurm_partition = "medium", mem_mb = 4000, runtime = hms_to_minutes("0:10:00")
    shell:
        """
        exec > {log} 2>&1
        {CONDA_SH}
        conda activate {SCANPY_ENV}
        {SCANPY_ENV}/bin/python {RESCUE_SCRIPTS}/25_hypo_af_build.py --gtf {params.gtf} \\
            --proteome_faa {input.faa} --context {input.context} --focus {params.focus} \\
            --partner_regex "{params.regex}" --extra_partners "{params.extra}" {params.host} \\
            --n_unrelated {params.n_unrel} --out_fasta {output.fasta} --out_tsv {output.manifest}
        """

# A flag file, not a directory output: Snakemake deletes declared outputs of a failed job,
# which would throw away the complexes that finished.
rule hypo_af_multimer:
    input: rules.hypo_af_build.output.fasta
    output: f"{AF_DIR}/multimer.done"
    params:
        bin = config.get("colabfold_bin", "colabfold_batch"),
        extra = config.get("hypo_af_extra", "--num-seeds 3 --num-recycle 6"),
        raw = f"{AF_DIR}/raw",
    log: "logs/rescue/hypo_af_multimer.log"
    resources:
        slurm_partition = config.get("colabfold_partition", "gpu"),
        slurm_extra = "'--gres=gpu:1'",
        mem_mb = 64000, runtime = hms_to_minutes(config.get("hypo_af_runtime", "12:00:00"))
    shell:
        """
        exec > {log} 2>&1
        mkdir -p {params.raw}
        {params.bin} {params.extra} {input} {params.raw}
        touch {output}
        """

rule hypo_af_score:
    input:
        done = rules.hypo_af_multimer.output,
        manifest = rules.hypo_af_build.output.manifest,
        monomer = rules.hypo_colabfold.output.scores,
    output:
        scores = f"{AF_DIR}/complex_scores.tsv",
        monomer = f"{AF_DIR}/monomer_plddt.tsv",
    params: raw = f"{AF_DIR}/raw", focus = AF_FOCUS
    log: "logs/rescue/hypo_af_score.log"
    resources: slurm_partition = "medium", mem_mb = 8000, runtime = hms_to_minutes("0:20:00")
    shell:
        """
        exec > {log} 2>&1
        {CONDA_SH}
        conda activate {SCANPY_ENV}
        {SCANPY_ENV}/bin/python {RESCUE_SCRIPTS}/26_hypo_af_score.py --manifest {input.manifest} \\
            --raw {params.raw} --monomer_json {input.monomer}/{params.focus}.json \\
            --out {output.scores} --out_monomer {output.monomer}
        """
