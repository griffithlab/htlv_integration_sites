### Example of an HTLV-1 integration site analysis

Short hand sample names: "P-17", "P-19"

#### High level questions

Get integration site identities and counts for each data set

#### Samples in each batch

- Dec 2026 Batch: "P-17", "P-19"

#### Set ENVs

If needed update the following in `envs.txt` so they can be sourced when needed

```bash

export WORKING_DIR=/storage1/fs1/mgriffit/Active/ratner_p01/integration_site_analysis/htlv_Dec2026/

export FASTQ_NAMES=("LIB181064_25F73VLT4_S194_L001_" "LIB181065_25F73VLT4_S195_L001_")

export PAIRS=("R1" "R2")

export SEQS=("TTAGTACACA" "ACACATGATT" "AATCATGTGT" "TGTGTACTAA" "TGACAATGAC" "CAGTAACAGT" "ACTGTTACTG" "GTCATTGTCA")


```

#### Download the data
Downloaded via Globus. Relevant GTAC RUN IDs: SR013213

 
#### Get the file base names:

```bash
cd $WORKING_DIR
ls -1 fastqs/* | perl -ne 'chomp; if ($_ =~ /(.*)\_\S+\_\S+\.fastq\.gz$/){print "$1_\n"}' | sort | uniq -c 
ls -1 fastqs/*| perl -ne 'chomp; if ($_ =~ /(.*)\_\S+\_\S+\.fastq\.gz$/){print "$1_\n"}' | sort | uniq 

```

#### Investigate the four supplied possible integration characteristic sequences:
Search for the characteristic sequences provided by the data creators. To be comprehensive search every read for the sequence, its reverse, its complement, and its reverse complement as below:

- Seq1=TTAGTACACA / Seq1-rev=ACACATGATT / Seq1-comp=AATCATGTGT / Seq1-rev-comp=TGTGTACTAA
- Seq2=TGACAATGAC / Seq2-rev=CAGTAACAGT / Seq2-comp=ACTGTTACTG / Seq2-rev-comp=GTCATTGTCA

```bash

cd $WORKING_DIR
for FASTQ_NAME in "${FASTQ_NAMES[@]}"; do
  echo -e "\n${FASTQ_NAME}"
  for PAIR in "${PAIRS[@]}"; do
    for SEQ in "${SEQS[@]}"; do
      ANSWER=$(zcat fastqs/${FASTQ_NAME}${PAIR}_001.fastq.gz | head -n 10000000 | awk 'NR % 4 == 2' | grep $SEQ | wc -l)
      echo "$FASTQ_NAME $PAIR $SEQ $ANSWER"
    done
  done
done
```

Based on this analysis it seems that for these data in the RAW read sequences we only really see:
- the "GTCATTGTCA" sequence in Read 1 files (Seq2-rev-comp above)
- the "TGACAATGAC" sequence in Read 2 files (Seq2 above)

####
Summarize the total read counts for each fastq file

```bash
cd $WORKING_DIR
for f in fastqs/*.fastq.gz; do
    echo -n "$f: "
    zcat "$f" | wc -l | awk '{print $1/4}'
done
```

#### Create unique read lists of these read identities (reads containing one of the two integration characteristic sequences) and store them for later use

```bash
cd $WORKING_DIR
mkdir readlists
for FASTQ_NAME in "${FASTQ_NAMES[@]}"; do
    echo -e "\nProcessing FASTQ: $FASTQ_NAME"
    SAMPLE=$(echo $FASTQ_NAME | awk -F_ '{print $1}')
    echo "Will name output using sample name: $SAMPLE"
    zcat fastqs/${FASTQ_NAME}R1_001.fastq.gz | awk 'NR % 4 == 1 {read_name = substr($1, 2)} NR % 4 == 2 {print read_name, $0}' | grep -P 'GTCATTGTCA' | cut -f 1 -d ' ' | sort | uniq > readlists/${SAMPLE}_R1_ltr_integration_seq_read_ids.txt
    zcat fastqs/${FASTQ_NAME}R2_001.fastq.gz | awk 'NR % 4 == 1 {read_name = substr($1, 2)} NR % 4 == 2 {print read_name, $0}' | grep -P 'TGACAATGAC' | cut -f 1 -d ' ' | sort | uniq > readlists/${SAMPLE}_R2_ltr_integration_seq_read_ids.txt
    cat readlists/${SAMPLE}_R1_ltr_integration_seq_read_ids.txt readlists/${SAMPLE}_R2_ltr_integration_seq_read_ids.txt | sort | uniq > readlists/${SAMPLE}_ltr_integration_seq_read_ids.txt
    rm readlists/${SAMPLE}_R1_ltr_integration_seq_read_ids.txt readlists/${SAMPLE}_R2_ltr_integration_seq_read_ids.txt
done
```

#### Reference sequences and read alignment

GRCh38 reference copied from: `/storage1/fs1/bga/Active/gmsroot/gc2560/core/GRC-human-build38_human_95_38_U2AF1_fix/all_sequences.fa`
HTLV-1 reference obtained from: `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/863/585/GCF_000863585.1_ViralProj15434/GCF_000863585.1_ViralProj15434_genomic.fna.gz`

GRCh38 and HTLV-1 references catted together and BWA index and alignment done with BWA version 0.7.17-r1198-dirty (bryanfisk/bwa:latest)

A. First create an alignment script for each sample so they can be submitted non-interactively
```bash

source $WORKING_DIR/git/htlv_integration_sites/envs.txt
cd $WORKING_DIR
mkdir -p "$WORKING_DIR/scripts/align" "$WORKING_DIR/logs/align" "$WORKING_DIR/bams"

echo "${FASTQ_NAMES[@]}"

for FASTQ_NAME in "${FASTQ_NAMES[@]}"; do
    SAMPLE=${FASTQ_NAME%%_*}      # same as awk -F_ '{print $1}'
    SCRIPT="$WORKING_DIR/scripts/align/${SAMPLE}.align.sh"

    cat > "$SCRIPT" <<EOF
#!/bin/bash
set -euo pipefail

/usr/local/bwa/bwa mem -K 40000000 -t 16 -Y $WORKING_DIR/references/GRCh38+HTLV-1.fa $WORKING_DIR/fastqs/${FASTQ_NAME}R1_001.fastq.gz $WORKING_DIR/fastqs/${FASTQ_NAME}R2_001.fastq.gz 2> $WORKING_DIR/logs/align/${SAMPLE}.alignment.stderr | samtools view -o $WORKING_DIR/bams/${SAMPLE}.bam -Shb /dev/stdin 2> $WORKING_DIR/logs/align/${SAMPLE}.samtools.stderr
EOF
    chmod +x "$SCRIPT"
done
```

B. Now submit each alignment job non-interactively
```bash
for SCRIPT in "$WORKING_DIR"/scripts/align/*.align.sh; do
    SAMPLE=$(basename "$SCRIPT" .align.sh)
    echo "Submitting $SAMPLE"

    LSF_DOCKER_PRESERVE_ENVIRONMENT=true bsub -J "${SAMPLE}_align" -oo "$WORKING_DIR/logs/align/${SAMPLE}.lsf.out" -eo "$WORKING_DIR/logs/align/${SAMPLE}.lsf.err" \
        -M 64000000 -G compute-mgriffit -n 16 -R 'select[mem>64000] rusage[mem=64000]' -q general -a 'docker(bryanfisk/bwa:latest)' /bin/bash "$SCRIPT"
done

```


#### Sort and index BAMs
Alignments converted to bam, sorted, and indexed with samtools version 1.11

```bash
isub -i 'bryanfisk/bwa:latest' -m 32 -n 2 -q general-interactive
source $WORKING_DIR/git/htlv_integration_sites/envs.txt
cd $WORKING_DIR

for FASTQ_NAME in "${FASTQ_NAMES[@]}"; do
    SAMPLE=$(echo $FASTQ_NAME | awk -F_ '{print $1}')
    echo "Will name output using sample name: $SAMPLE"
    samtools sort -o $WORKING_DIR/bams/${SAMPLE}.sorted.bam -O BAM $WORKING_DIR/bams/${SAMPLE}.bam
    samtools index $WORKING_DIR/bams/${SAMPLE}.sorted.bam
done

exit
```

#### Duplicate marking step
Duplicates marked with picard version 2.22.8

```bash
mkdir $WORKING_DIR/tools
mkdir $WORKING_DIR/metrics_files
cd $WORKING_DIR/tools
wget https://github.com/broadinstitute/picard/releases/download/2.22.8/picard.jar

isub -i 'bryanfisk/bwa:latest' -m 32 -n 2 -q general-interactive
source $WORKING_DIR/git/htlv_integration_sites/envs.txt
cd $WORKING_DIR

for FASTQ_NAME in "${FASTQ_NAMES[@]}"; do
    SAMPLE=$(echo $FASTQ_NAME | awk -F_ '{print $1}')
    echo "Will name output using sample name: $SAMPLE"
    java -Xmx16g -jar $WORKING_DIR/tools/picard.jar MarkDuplicates I=$WORKING_DIR/bams/${SAMPLE}.sorted.bam O=$WORKING_DIR/bams/${SAMPLE}.markedsorted.bam M=$WORKING_DIR/metrics_files/${SAMPLE}.markdup.metrics
    samtools index $WORKING_DIR/bams/${SAMPLE}.markedsorted.bam
done

exit
```

#### Flagstat step
Run samtools flagstats on dup marked BAMs

```bash
isub -m 32 -q general-interactive
source $WORKING_DIR/git/htlv_integration_sites/envs.txt
cd $WORKING_DIR

for FASTQ_NAME in "${FASTQ_NAMES[@]}"; do
    SAMPLE=$(echo $FASTQ_NAME | awk -F_ '{print $1}')
    echo "Will name output using sample name: $SAMPLE"
    samtools flagstat $WORKING_DIR/bams/${SAMPLE}.markedsorted.bam > $WORKING_DIR/metrics_files/${SAMPLE}.flagstat.metrics
done

exit
```


#### LTR integration site read filtering of BAM

Produce a version of the duplicate marked BAM that is limited to only those alignments involving reads that contained the characterstic integration site sequence (TGACAATGAC) identified above

```bash

isub -m 32 -q general-interactive
source $WORKING_DIR/git/htlv_integration_sites/envs.txt

cd $WORKING_DIR
mkdir tmp
rm -f tmp/*

for FASTQ_NAME in "${FASTQ_NAMES[@]}"; do
    SAMPLE=$(echo $FASTQ_NAME | awk -F_ '{print $1}')

    echo -e "\nProducing integration site read list filtered BAM for $SAMPLE"
    echo "samtools view -H bams/${SAMPLE}.markedsorted.bam > tmp/${SAMPLE}.markedsorted.bam.header"
    samtools view -H bams/${SAMPLE}.markedsorted.bam > tmp/${SAMPLE}.markedsorted.bam.header

    echo "samtools view bams/${SAMPLE}.markedsorted.bam | grep -F -f readlists/${SAMPLE}_ltr_integration_seq_read_ids.txt > tmp/${SAMPLE}.markedsorted_ltr_integration_seq_reads.sam"
    samtools view bams/${SAMPLE}.markedsorted.bam | grep -F -f readlists/${SAMPLE}_ltr_integration_seq_read_ids.txt > tmp/${SAMPLE}.markedsorted_ltr_integration_seq_reads.sam

    echo "cat tmp/${SAMPLE}.markedsorted.bam.header tmp/${SAMPLE}.markedsorted_ltr_integration_seq_reads.sam | samtools view -Sb - > tmp/${SAMPLE}.markedsorted_ltr_integration_seq_reads.bam"
    cat tmp/${SAMPLE}.markedsorted.bam.header tmp/${SAMPLE}.markedsorted_ltr_integration_seq_reads.sam | samtools view -Sb - > tmp/${SAMPLE}.markedsorted_ltr_integration_seq_reads.bam

    echo "samtools sort tmp/${SAMPLE}.markedsorted_ltr_integration_seq_reads.bam -o bams/${SAMPLE}.markedsorted_ltr_integration_seq_reads.bam"
    samtools sort tmp/${SAMPLE}.markedsorted_ltr_integration_seq_reads.bam -o bams/${SAMPLE}.markedsorted_ltr_integration_seq_reads.bam

    echo "samtools index bams/${SAMPLE}.markedsorted_ltr_integration_seq_reads.bam"
    samtools index bams/${SAMPLE}.markedsorted_ltr_integration_seq_reads.bam
done

```

#### identify reads involving a primary or supplementary alignment to the virus sequence (`NC_001436.1`)

```bash
isub -m 32 -q general-interactive
source $WORKING_DIR/git/htlv_integration_sites/envs.txt

cd $WORKING_DIR

for FASTQ_NAME in "${FASTQ_NAMES[@]}"; do
    SAMPLE=$(echo $FASTQ_NAME | awk -F_ '{print $1}')

    echo -e "\nProcessing sample: $SAMPLE"
    echo "Obtaining reads with supplemetary alignments to the virus"
    echo "samtools view -f 2048 bams/${SAMPLE}.markedsorted_ltr_integration_seq_reads.bam 'NC_001436.1' | cut -f 1 | sort | uniq > readlists/${SAMPLE}_supplementary_virus_hit_read_ids.txt"
    samtools view -f 2048 bams/${SAMPLE}.markedsorted_ltr_integration_seq_reads.bam 'NC_001436.1' | cut -f 1 | sort | uniq > readlists/${SAMPLE}_supplementary_virus_hit_read_ids.txt
    wc -l readlists/${SAMPLE}_supplementary_virus_hit_read_ids.txt

    echo -e "\nObtaining reads with primary alignments to the virus"
    echo "samtools view -F 256 bams/${SAMPLE}.markedsorted_ltr_integration_seq_reads.bam 'NC_001436.1' | cut -f 1 | sort | uniq > readlists/${SAMPLE}_primary_virus_hit_read_ids.txt"
    samtools view -F 256 bams/${SAMPLE}.markedsorted_ltr_integration_seq_reads.bam 'NC_001436.1' | cut -f 1 | sort | uniq > readlists/${SAMPLE}_primary_virus_hit_read_ids.txt
    wc -l readlists/${SAMPLE}_primary_virus_hit_read_ids.txt

    echo -e "\nCreating a unique list of reads with either supplementary or primary alignments to the virus"
    echo "cat readlists/${SAMPLE}_supplementary_virus_hit_read_ids.txt readlists/${SAMPLE}_primary_virus_hit_read_ids.txt | sort | uniq > readlists/${SAMPLE}_virus_hit_read_ids.txt"
    cat readlists/${SAMPLE}_supplementary_virus_hit_read_ids.txt readlists/${SAMPLE}_primary_virus_hit_read_ids.txt | sort | uniq > readlists/${SAMPLE}_virus_hit_read_ids.txt
    wc -l readlists/${SAMPLE}_virus_hit_read_ids.txt
    echo -e "\n"
done
exit
```


#### Use the viral alignment read list to produce filtered BAM files with only those reads that have such alignments

```bash
isub -m 32 -q general-interactive
source $WORKING_DIR/git/htlv_integration_sites/envs.txt

cd $WORKING_DIR

for FASTQ_NAME in "${FASTQ_NAMES[@]}"; do
    SAMPLE=$(echo $FASTQ_NAME | awk -F_ '{print $1}')
    echo -e "\nProducing viral read list filtered BAM for $SAMPLE"
    echo "samtools view -H bams/${SAMPLE}.markedsorted_ltr_integration_seq_reads.bam > tmp/${SAMPLE}.markedsorted_ltr_integration_seq_reads.bam.header"
    samtools view -H bams/${SAMPLE}.markedsorted_ltr_integration_seq_reads.bam > tmp/${SAMPLE}.markedsorted_ltr_integration_seq_reads.bam.header

    echo "samtools view bams/${SAMPLE}.markedsorted_ltr_integration_seq_reads.bam | grep -F -f readlists/${SAMPLE}_virus_hit_read_ids.txt > tmp/${SAMPLE}.markedsorted.viralreads.sam"
    samtools view bams/${SAMPLE}.markedsorted_ltr_integration_seq_reads.bam | grep -F -f readlists/${SAMPLE}_virus_hit_read_ids.txt > tmp/${SAMPLE}.markedsorted.viralreads.sam

    echo "cat tmp/${SAMPLE}.markedsorted_ltr_integration_seq_reads.bam.header tmp/${SAMPLE}.markedsorted.viralreads.sam | samtools view -Sb - > bams/${SAMPLE}.markedsorted_with_hits_to_viral.bam"
    cat tmp/${SAMPLE}.markedsorted_ltr_integration_seq_reads.bam.header tmp/${SAMPLE}.markedsorted.viralreads.sam | samtools view -Sb - > bams/${SAMPLE}.markedsorted_with_hits_to_viral.bam
done

exit
```

**NOTE**: It is possible that the above approach of limited to reads with a viral alignment could be too strict.
A read may correspond to an integration event, have the characteristic LTR sequence, but not produce an alignment to the virus genome 
We should try the analysis, with and without this requirement and gauge impact

Use bedtools (v2.25.0) to create bed representations of the BAM alignments to facilitate integration site counting.
At the same time apply filters to: require alignment, remove duplicates, prevent counting on the virus seq itself

Do this two ways: (1) with the marked-duplicate BAM, (2) with the BAM created from marked-duplicate BAM that also limits to viral hit reads produced above

##### (1) with the marked-duplicate BAM

```bash
isub -m 32 -q general-interactive
source $WORKING_DIR/git/htlv_integration_sites/envs.txt

cd $WORKING_DIR
mkdir beds
mkdir counts

rm -f tmp/*
for FASTQ_NAME in "${FASTQ_NAMES[@]}"; do
    SAMPLE=$(echo $FASTQ_NAME | awk -F_ '{print $1}')
    echo -e "\nProducing integration site counts $SAMPLE"
    echo "samtools view -H bams/${SAMPLE}.markedsorted_ltr_integration_seq_reads.bam > tmp/${SAMPLE}.markedsorted_ltr_integration_seq_reads.bam.header"
    samtools view -H bams/${SAMPLE}.markedsorted_ltr_integration_seq_reads.bam > tmp/${SAMPLE}.markedsorted_ltr_integration_seq_reads.bam.header
    echo "samtools view -f 1 -F 1024 -q 20 bams/${SAMPLE}.markedsorted_ltr_integration_seq_reads.bam > tmp/${SAMPLE}.markedsorted_filtered.sam"
    samtools view -f 1 -F 1024 -q 20 bams/${SAMPLE}.markedsorted_ltr_integration_seq_reads.bam > tmp/${SAMPLE}.markedsorted_filtered.sam
    echo "cat tmp/${SAMPLE}.markedsorted_ltr_integration_seq_reads.bam.header tmp/${SAMPLE}.markedsorted_filtered.sam | samtools view -Sb - > tmp/${SAMPLE}.markedsorted_filtered.bam"
    cat tmp/${SAMPLE}.markedsorted_ltr_integration_seq_reads.bam.header tmp/${SAMPLE}.markedsorted_filtered.sam | samtools view -Sb - > tmp/${SAMPLE}.markedsorted_filtered.bam
    echo "samtools sort tmp/${SAMPLE}.markedsorted_filtered.bam -o bams/${SAMPLE}.markedsorted_filtered.bam"
    samtools sort tmp/${SAMPLE}.markedsorted_filtered.bam -o bams/${SAMPLE}.markedsorted_filtered.bam
    echo "samtools index bams/${SAMPLE}.markedsorted_filtered.bam"
    samtools index bams/${SAMPLE}.markedsorted_filtered.bam
    echo "bedtools bamtobed -i bams/${SAMPLE}.markedsorted_filtered.bam > beds/${SAMPLE}.markedsorted_filtered.bed"
    bedtools bamtobed -i bams/${SAMPLE}.markedsorted_filtered.bam > beds/${SAMPLE}.markedsorted_filtered.bed
    echo "bedtools merge -i beds/${SAMPLE}.markedsorted_filtered.bed -c 1 -o count | grep -v 'NC_001436.1' > beds/${SAMPLE}.markedsorted_filtered_merged.bed"
    bedtools merge -i beds/${SAMPLE}.markedsorted_filtered.bed -c 1 -o count | grep -v 'NC_001436.1' > beds/${SAMPLE}.markedsorted_filtered_merged.bed
    echo "cp beds/${SAMPLE}.markedsorted_filtered_merged.bed counts/${SAMPLE}.markedsorted_filtered_merged.bed.tsv"
    cp beds/${SAMPLE}.markedsorted_filtered_merged.bed counts/${SAMPLE}.markedsorted_filtered_merged.bed.tsv
done

exit
```

##### (2) with the BAM created from marked-duplicate BAM that also limits to viral hit reads produced above

```bash
isub -m 32 -q general-interactive
source $WORKING_DIR/git/htlv_integration_sites/envs.txt

cd $WORKING_DIR

rm -f tmp/*

for FASTQ_NAME in "${FASTQ_NAMES[@]}"; do
    SAMPLE=$(echo $FASTQ_NAME | awk -F_ '{print $1}')
    echo -e "\nProducing integration site counts $SAMPLE"
    echo "samtools view -H bams/${SAMPLE}.markedsorted_with_hits_to_viral.bam > tmp/${SAMPLE}.markedsorted_with_hits_to_viral.bam.header"
    samtools view -H bams/${SAMPLE}.markedsorted_with_hits_to_viral.bam > tmp/${SAMPLE}.markedsorted_with_hits_to_viral.bam.header
    echo "samtools view -f 1 -F 1024 -q 20 bams/${SAMPLE}.markedsorted_with_hits_to_viral.bam > tmp/${SAMPLE}.markedsorted_with_hits_to_viral_filtered.sam"
    samtools view -f 1 -F 1024 -q 20 bams/${SAMPLE}.markedsorted_with_hits_to_viral.bam > tmp/${SAMPLE}.markedsorted_with_hits_to_viral_filtered.sam
    echo "cat tmp/${SAMPLE}.markedsorted_with_hits_to_viral.bam.header tmp/${SAMPLE}.markedsorted_with_hits_to_viral_filtered.sam | samtools view -Sb - > tmp/${SAMPLE}.markedsorted_with_hits_to_viral_filtered.bam"
    cat tmp/${SAMPLE}.markedsorted_with_hits_to_viral.bam.header tmp/${SAMPLE}.markedsorted_with_hits_to_viral_filtered.sam | samtools view -Sb - > tmp/${SAMPLE}.markedsorted_with_hits_to_viral_filtered.bam
    echo "samtools sort tmp/${SAMPLE}.markedsorted_with_hits_to_viral_filtered.bam -o bams/${SAMPLE}.markedsorted_with_hits_to_viral_filtered.bam"
    samtools sort tmp/${SAMPLE}.markedsorted_with_hits_to_viral_filtered.bam -o bams/${SAMPLE}.markedsorted_with_hits_to_viral_filtered.bam
    echo "samtools index bams/${SAMPLE}.markedsorted_with_hits_to_viral_filtered.bam"
    samtools index bams/${SAMPLE}.markedsorted_with_hits_to_viral_filtered.bam
    echo "bedtools bamtobed -i bams/${SAMPLE}.markedsorted_with_hits_to_viral_filtered.bam > beds/${SAMPLE}.markedsorted_with_hits_to_viral_filtered.bed"
    bedtools bamtobed -i bams/${SAMPLE}.markedsorted_with_hits_to_viral_filtered.bam > beds/${SAMPLE}.markedsorted_with_hits_to_viral_filtered.bed
    echo "bedtools merge -i beds/${SAMPLE}.markedsorted_with_hits_to_viral_filtered.bed -c 1 -o count | grep -v 'NC_001436.1' > beds/${SAMPLE}.markedsorted_with_hits_to_viral_filtered_merged.bed"
    bedtools merge -i beds/${SAMPLE}.markedsorted_with_hits_to_viral_filtered.bed -c 1 -o count | grep -v 'NC_001436.1' > beds/${SAMPLE}.markedsorted_with_hits_to_viral_filtered_merged.bed
    echo "cp beds/${SAMPLE}.markedsorted_with_hits_to_viral_filtered_merged.bed counts/${SAMPLE}.markedsorted_with_hits_to_viral_filtered_merged.bed.tsv"
    cp beds/${SAMPLE}.markedsorted_with_hits_to_viral_filtered_merged.bed counts/${SAMPLE}.markedsorted_with_hits_to_viral_filtered_merged.bed.tsv
done

exit
```

#### Create single file with all counts for all samples to facilitate creation of visualizations

Using just the mark duplicate results
```bash
isub -m 32 -q general-interactive
source $WORKING_DIR/git/htlv_integration_sites/envs.txt

cd $WORKING_DIR

rm -f tmp/*

for FASTQ_NAME in "${FASTQ_NAMES[@]}"; do
    SAMPLE=$(echo $FASTQ_NAME | awk -F_ '{print $1}')
    awk -v sample="$SAMPLE" '{print $0 "\t" sample}' counts/${SAMPLE}.markedsorted_filtered_merged.bed.tsv > tmp/${SAMPLE}.markedsorted_filtered_merged.bed.tsv
done
echo -e "chromosome\tstart_pos\tend_pos\tcount\tsample" > tmp/header.tsv
cat tmp/header.tsv tmp/*markedsorted_filtered_merged.bed.tsv > counts/ALL.markedsorted_filtered_merged.bed.tsv

exit
```


Using reads with hits to viral genome
```bash
isub -m 32 -q general-interactive
source $WORKING_DIR/git/htlv_integration_sites/envs.txt

cd $WORKING_DIR

rm -f tmp/*

for FASTQ_NAME in "${FASTQ_NAMES[@]}"; do
    SAMPLE=$(echo $FASTQ_NAME | awk -F_ '{print $1}')
    awk -v sample="$SAMPLE" '{print $0 "\t" sample}' counts/${SAMPLE}.markedsorted_with_hits_to_viral_filtered_merged.bed.tsv > tmp/${SAMPLE}.markedsorted_with_hits_to_viral_filtered_merged.bed.tsv
done
echo -e "chromosome\tstart_pos\tend_pos\tcount\tsample" > tmp/header.tsv
cat tmp/header.tsv tmp/*markedsorted_with_hits_to_viral_filtered_merged.bed.tsv > counts/ALL.markedsorted_with_hits_to_viral_filtered_merged.bed.tsv

exit
```


