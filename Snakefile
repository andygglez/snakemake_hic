configfile:"config/config.yaml"

fastq_suffix = '.gz' if config['general']['gzipped'] else ''

rule all:
    input:
        # bwa_index = expand("output/alignment/bwa_index/"+config['general']['organism']+"/"+config['general']['organism']+".{ext}", ext=['amb', 'ann', 'bwt', 'pac', 'sa']),
        bwa_index = "output/alignment/bwa_index/"+config['general']['organism']+"/"+config['general']['organism']+".fa",
        alignment_bam = expand("output/alignment/bam/{sample}.bam", sample=config['inputs']['samples']),
        pairs = expand("output/pairs/{sample}.dedup.pairs.gz", sample=config['inputs']['samples']),
        mcools = expand("output/cool/{sample}.mcool", sample=config['inputs']['samples']),
        loops = expand("output/loops/{sample}.dots.bed", sample=config['inputs']['samples']),
        cis_expected = expand("output/cis_expected/{sample}.cis.exp.100000.tsv", sample=config['inputs']['samples']),
        trans_expected = expand("output/trans_expected/{sample}.trans.tsv", sample=config['inputs']['samples']),
        cis_eigenvectors = expand("output/cis_eig/{sample}.100000.cis.vecs.tsv", sample=config['inputs']['samples']),
        saddle_plots = expand("output/saddle_plots/{sample}.saddle.png", sample=config['inputs']['samples']),
        contacts_distance_fig = expand("output/contacts_distance/{sample}.png", sample=config['inputs']['samples']),
        insulation_results = expand("output/insulation/{sample}log2.ins.bigWig", sample=config['inputs']['samples']),
        multiqc_report = "output/QC/multiqc_report.html"
        
rule bwa_index:
    input:
        ref_genome = config['references']['reference_genome']
    output:
        # bwa_index = expand("output/alignment/bwa_index/"+config['general']['organism']+"/"+config['general']['organism']+".{ext}", ext=['amb', 'ann', 'bwt', 'pac', 'sa'])
        bwa_index = "output/alignment/bwa_index/"+config['general']['organism']+"/"+config['general']['organism']+".fa"
    params:
        organism = config['general']['organism']
    shell:
        """
            mkdir -p output/alignment/bwa_index/{params.organism} \
        &&  /home/andygg98/environments/bwamem2/bin/bwa-mem2 index -p output/alignment/bwa_index/{params.organism}/{params.organism} {input.ref_genome} \
        &&  cp {input.ref_genome} output/alignment/bwa_index/{params.organism}
        """

rule bwa_mem_alignment:
    input:
        reads = [config['inputs']['sample_folder']+'/'+"{sample}R1.fastq"+fastq_suffix, config['inputs']['sample_folder']+'/'+"{sample}R2.fastq"+fastq_suffix] if config['general']['single/pair-ended']=='pe' else config['inputs']['sample_folder']+'/'+"{sample}.fastq"+fastq_suffix,
        # bwa_index = expand("output/alignment/bwa_index/"+config['general']['organism']+"/"+config['general']['organism']+".{ext}", ext=['amb', 'ann', 'bwt', 'pac', 'sa'])
        bwa_index = "output/alignment/bwa_index/"+config['general']['organism']+"/"+config['general']['organism']+".fa"
    output:
        bam = "output/alignment/bam/{sample}.bam",
        bam_flagstat = "output/QC/{sample}.flagstat.txt"
    params:
        bwa_index = "output/alignment/bwa_index/"+config['general']['organism']+"/"+config['general']['organism'],
        alignment_threads = config['alignment']['threads'],
    shell:
        """
        mkdir -p output/QC \
        &&  /home/andygg98/environments/bwamem2/bin/bwa-mem2 mem -SP -t {params.alignment_threads} {params.bwa_index} {input.reads} | samtools view -bhS - > {output.bam} \
        &&  samtools flagstat {output.bam} > {output.bam_flagstat}
        """

if config['general']['restrict']:
    rule pairing:
        input:
            bam = "output/alignment/bam/{sample}.bam"
        output:
            pairs_dedup = "output/pairs/{sample}.dedup.pairs.gz",
        params:
            chromSizes = config['references']['chromSizes'],
            filtering_threads = config['alignment']['threads'],
            chrom_list = config['references']['chrom_list'],
            rest_enz = config['references']['restriction_enzyme'],
            organism=config['general']['organism']
        shell:
            """
            mkdir -p output/pairs \
            && samtools view -h {input.bam} \
            | /home/andygg98/environments/pairtools/bin/pairtools parse -c {params.chromSizes} --assembly {params.organism} \
                                    --nproc-in {params.filtering_threads} --nproc-out {params.filtering_threads} \
                                    --drop-sam --drop-seq \
            | /home/andygg98/environments/pairtools/bin/pairtools sort --nproc {params.filtering_threads} \
            | /home/andygg98/environments/pairtools/bin/pairtools select True --chrom-subset {params.chrom_list} \
            | /home/andygg98/environments/pairtools/bin/pairtools restrict -f {params.rest_enz} \
            | /home/andygg98/environments/pairtools/bin/pairtools dedup --mark-dups \
            | /home/andygg98/environments/pairtools/bin/pairtools select --chrom-subset {params.chrom_list} '((pair_type=="UU" or pair_type=="RU" or pair_type=="UR"))' --output {output.pairs_dedup}
            """
else:
    rule pairing:
        input:
            bam = "output/alignment/bam/{sample}.bam"
        output:
            pairs_dedup = "output/pairs/{sample}.dedup.pairs.gz",
        params:
            chromSizes = config['references']['chromSizes'],
            filtering_threads = config['alignment']['threads'],
            chrom_list = config['references']['chrom_list'],
            organism=config['general']['organism']
        shell:
            """
            mkdir -p output/pairs \
            && samtools view -h {input.bam} \
            | /home/andygg98/environments/pairtools/bin/pairtools parse -c {params.chromSizes} --assembly {params.organism} \
                                    --nproc-in {params.filtering_threads} --nproc-out {params.filtering_threads} \
                                    --drop-sam --drop-seq \
            | /home/andygg98/environments/pairtools/bin/pairtools sort --nproc {params.filtering_threads} \
            | /home/andygg98/environments/pairtools/bin/pairtools select True --chrom-subset {params.chrom_list} \
            | /home/andygg98/environments/pairtools/bin/pairtools dedup --mark-dups \
            | /home/andygg98/environments/pairtools/bin/pairtools select --chrom-subset {params.chrom_list} '((pair_type=="UU" or pair_type=="RU" or pair_type=="UR"))' --output {output.pairs_dedup}
            """

rule cool:
    input:
        pairs_dedup = "output/pairs/{sample}.dedup.pairs.gz",
    output:
        mcool_file = "output/cool/{sample}.mcool"
    params:
        filtering_threads = config['alignment']['threads'],
        organism=config['general']['organism'],
        chromSizes = config['references']['chromSizes'],
        blacklist = config['references']['blacklist']
    shell:
        """
        mkdir -p output/cool \
        && /home/andygg98/environments/cooler/bin/cooler cload pairs --assembly {params.organism} -c1 2 -p1 3 -c2 4 -p2 5 {params.chromSizes}:1000 {input.pairs_dedup} output/cool/{wildcards.sample}.cool \
        && /home/andygg98/environments/cooler/bin/cooler balance output/cool/{wildcards.sample}.cool -p {params.filtering_threads} --blacklist {params.blacklist} \
        && /home/andygg98/environments/cooler/bin/cooler zoomify --nproc {params.filtering_threads} --out {output.mcool_file} --resolutions 1000,5000,10000,25000,50000,100000,250000,500000,1000000,2500000 --balance --balance-args "--nproc {params.filtering_threads} --max-iters 1000" output/cool/{wildcards.sample}.cool
        """

rule call_loops:
    input:
        mcool_file = "output/cool/{sample}.mcool"
    output:
        loops = "output/loops/{sample}.dots.bed"
    params:
        processors = config['alignment']['threads'],
        assembly_arms = config['references']['assembly_arms']
    shell:
        """
        mkdir -p output/loops \
        && /home/andygg98/environments/cooltools/bin/python scripts/call.loops.py \
                        --cooler {input.mcool_file} \
                        --resolution 25000 \
                        --assembly_arms {params.assembly_arms} \
                        --processors {params.processors} \
                        --out_expected_path {output.loops}
        """

rule cis_expected:
    input:
        mcool_file = "output/cool/{sample}.mcool"
    output:
        cis_expected100000 = "output/cis_expected/{sample}.cis.exp.100000.tsv"
    params:
        processors = config['alignment']['threads'],
        assembly_arms = config['references']['assembly_arms']
    shell:
        """
            /home/andygg98/environments/cooltools/bin/cooltools expected-cis \
                                                --smooth --aggregate-smoothed \
                                                -o output/cis_expected/{wildcards.sample}.cis.exp.all.tsv \
                                                --view {params.assembly_arms} \
                                                -p {params.processors} {input.mcool_file}::/resolutions/100000 \
        &&  grep -v chrY output/cis_expected/{wildcards.sample}.cis.exp.all.tsv > {output.cis_expected100000}
        """

# mkdir -p output/cis_expected \
#         && /home/andygg98/environments/cooltools/bin/cooltools expected-cis \
#                         --view {params.assembly_arms} \
#                         -p {params.processors} \
#                         --smooth --aggregate-smoothed \
#                         -o {output.cis_expected} \
#                         {input.mcool_file}::/resolutions/10000

rule trans_expected:
    input:
        mcool_file = "output/cool/{sample}.mcool"
    output:
        trans_expected = "output/trans_expected/{sample}.trans.tsv"
    params:
        processors = config['alignment']['threads'],
        assembly_arms = config['references']['assembly_arms']
    shell:
        """
        mkdir -p output/trans_expected \
        && /home/andygg98/environments/cooltools/bin/cooltools expected-trans \
                        --view {params.assembly_arms} \
                        -p {params.processors} \
                        -o {output.trans_expected} \
                        {input.mcool_file}::/resolutions/100000
        """

rule cis_eig:
    input:
        mcool_file = "output/cool/{sample}.mcool"
    output:
        eigenvector_tsv100000 = "output/cis_eig/{sample}.100000.cis.vecs.tsv",
        eigenvector_bw100000 = "output/cis_eig/{sample}.all.cis.bw"
    params:
        phasing_track=f"/project/rrg-majewski-ab/andygg98/references/{config['general']['organism']}/gc_phasing_tracks/"
    shell:
        """
            /home/andygg98/environments/cooltools/bin/cooltools eigs-cis \
                            --phasing-track {params.phasing_track}/100000.gc \
                            -o output/cis_eig/{wildcards.sample}.all {input.mcool_file}::/resolutions/100000 \
                            --bigwig \
        &&  grep -v chrY output/cis_eig/{wildcards.sample}.all.cis.vecs.tsv > {output.eigenvector_tsv100000}
        """

# """
# mkdir -p output/cis_eig \
# && /home/andygg98/environments/cooltools/bin/python scripts/create.cis.eigenvectors.py \
#                 --cooler {input.mcool_file} \
#                 --resolution 10000 \
#                 --assembly_arms {params.assembly_arms} \
#                 --reference_genome {params.ref_genome} \
#                 --out_expected_path output/cis_eig/{wildcards.sample}.cis.eigenvector.bedGraph \
# && bedtools sort -i output/cis_eig/{wildcards.sample}.cis.eigenvector.bedGraph > {output.eigenvector_bedGraph} \
# && rm output/cis_eig/{wildcards.sample}.cis.eigenvector.bedGraph \
# && bedGraphToBigWig {output.eigenvector_bedGraph} {params.chromSizes} {output.eigenvector_bigwig}
# """


rule saddle_plot:
    input:
        mcool_file = "output/cool/{sample}.mcool",
        cis_expected100000 = "output/cis_expected/{sample}.cis.exp.100000.tsv",
        eigenvector_tsv100000 = "output/cis_eig/{sample}.100000.cis.vecs.tsv"
    output:
        saddle_plots = "output/saddle_plots/{sample}.saddle.png"
    params:
        assembly_arms = config['references']['assembly_arms'],
    shell:
        """
        mkdir -p output/saddle_plots \
        &&  grep -v chrY {params.assembly_arms} > output/{wildcards.sample}.assembly.arms.Yfiltered.bed \
        &&  /home/andygg98/environments/cooltools/bin/python scripts/create.saddle.plot.py \
                                --cooler {input.mcool_file} \
                                --resolution 100000 \
                                --cis_expected {input.cis_expected100000} \
                                --assembly_arms output/{wildcards.sample}.assembly.arms.Yfiltered.bed \
                                --cis_eig {input.eigenvector_tsv100000} \
                                --save_path {output.saddle_plots}
        """

rule contacts_distance:
    input:
        mcool_file = "output/cool/{sample}.mcool",
        cis_expected100000 = "output/cis_expected/{sample}.cis.exp.100000.tsv"
    output:
        contacts_distance_fig = "output/contacts_distance/{sample}.png"
    params:
        assembly_arms = config['references']['assembly_arms'],
    shell:
        """
        mkdir -p output/contacts_distance \
        && /home/andygg98/environments/cooltools/bin/python scripts/contacts.distance.py \
                            --cooler {input.mcool_file} \
                            --resolution 100000 \
                            --cis_expected {input.cis_expected100000} \
                            --assembly_arms {params.assembly_arms} \
                            --save_path {output.contacts_distance_fig}
        """

rule insulation:
    input:
        mcool_file = "output/cool/{sample}.mcool",
    output:
        insulation_results = "output/insulation/{sample}log2.ins.bigWig"
    params:
        chromSizes = config['references']['chromSizes'],
    shell:
        """
            mkdir -p output/insulation \
        &&  /home/andygg98/environments/cooltools/bin/python scripts/insulation.analysis.py \
                            --cooler {input.mcool_file} \
                            --resolution 1000 \
                            --chromSizes {params.chromSizes} \
                            --save_path output/insulation/{wildcards.sample}
        """

rule QC:
    input:
        bam_flagstat = expand("output/QC/{sample}.flagstat.txt", sample=config['inputs']['samples'])
    output:
        multiqc_report = "output/QC/multiqc_report.html",
    params:
        sample_folder = config['inputs']['sample_folder'],
        fastqc_threads = config['alignment']['threads'],
    shell:
        """
            fastqc -t {params.fastqc_threads} {params.sample_folder}/* -o output/QC/ \
        &&  multiqc output/QC/* -o output/QC/
        """



# CREATE LOCAL INSTANCE OF HiGlass
# higlass-manage start --no-public-data --media-dir $(pwd)

# Add files
# higlass-manage ingest --no-upload <mcool> --project-name Andy
# higlass-manage ingest --no-upload file.bigWig

# Run it on an IP:8989
# Go to localhost:8989

# https://docs.higlass.io/data_preparation.html